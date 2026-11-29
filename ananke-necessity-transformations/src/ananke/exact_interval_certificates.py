"""Exact arbitrary-precision Decimal interval verifiers for ANANKE v4/v5 (Target 2C).

Eliminates ALL float64 rounding assumptions from:
  1. Theorem 2 & Theorem 5 support-envelope branch-and-bound certificates
     (``verify_support_envelope_proof_tree_exact_interval`` and
     ``certify_support_envelope_lower_bound_exact_interval``):
     Replays the entire spatial partition tree, hyperbola + dynamical propagation,
     and leaf LP-weak-duality / secant cuts strictly in outward-rounded arbitrary-
     precision ``Decimal`` / ``Interval`` arithmetic (``src/ananke/interval.py``).
  2. Theorem 4 unconditional spectral rank certificates
     (``certify_singular_values_exact_interval``,
     ``certify_unconditional_hankel_rank_exact_interval_noiseless``, and
     ``certify_unconditional_hankel_rank_exact_interval_finite_shot``):
     Replaces the heuristic float64 ``_svd_numerical_guard`` with a 100% proved
     Weyl--Polar--Frobenius singular-value perturbation bound computed from exact
     outward-rounded ``Decimal`` matrix residuals ||H - U Sigma V^T||_F,
     ||U^T U - I||_F, and ||V^T V - I||_F, plus exact ``Decimal`` Hankel Matrix
     Hoeffding and epsilon-padding thresholds.

Decimal hygiene:
  NEVER uses bare Python ``+``, ``-``, ``*``, ``/``, or ``abs()`` on high-precision
  ``Decimal`` objects. Every operation uses explicit ``ROUND_FLOOR`` / ``ROUND_CEILING``
  contexts, ``copy_abs()``, ``copy_negate()``, and ``Interval`` methods from
  ``ananke.interval``.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import math
from math import isfinite, isnan
import sys
from typing import Sequence

import numpy as np
from numpy.typing import NDArray

from .dynamical_obstructions import (
    ProofNode,
    SupportEnvelopeProofTree,
    certify_dynamical_support_envelope_lower_bound,
)
from .interval import Interval, log_interval
from .observations import ShotDataset
from .words import words_upto

FloatArray = NDArray[np.float64]

_ZERO = Decimal(0)
_ONE = Decimal(1)
_TWO = Decimal(2)


def _to_exact_decimal(value: float | int | Decimal) -> Decimal:
    if isinstance(value, Decimal):
        if value.is_nan():
            raise ValueError("Decimal value must not be NaN")
        return value
    if isinstance(value, int):
        return Decimal(value)
    fv = float(value)
    if isnan(fv):
        raise ValueError("Float value must not be NaN")
    return Decimal.from_float(fv)


# ---------------------------------------------------------------------------
# Part 1: Exact Arbitrary-Precision Decimal Interval Support-Envelope Verifier
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ExactIntervalEnvelopeCertificate:
    """Zero-float64-trust exact Decimal interval certificate for Theorem 2 / Theorem 5."""

    certified_sup_upper_bound_decimal: str
    certified_sup_upper_bound: float
    continuous_state_lower_bound_decimal: str
    continuous_state_lower_bound: float
    certified_classical_state_lower_bound: int
    active_prefix_count: int
    suffix_count: int
    verified_leaf_count: int
    verified_pruned_count: int
    verified_split_count: int
    unverified_prune_fallbacks: int
    used_dynamical_locking: bool
    shift_words: tuple[str, ...]
    decimal_precision: int
    max_length: int | None
    target_epsilon: float
    alpha: float | None
    total_shots: int | None
    unique_word_count: int | None

    def to_dict(self) -> dict[str, object]:
        return {
            "certified_sup_upper_bound_decimal": self.certified_sup_upper_bound_decimal,
            "certified_sup_upper_bound": self.certified_sup_upper_bound,
            "continuous_state_lower_bound_decimal": self.continuous_state_lower_bound_decimal,
            "continuous_state_lower_bound": self.continuous_state_lower_bound,
            "certified_classical_state_lower_bound": self.certified_classical_state_lower_bound,
            "active_prefix_count": self.active_prefix_count,
            "suffix_count": self.suffix_count,
            "verified_leaf_count": self.verified_leaf_count,
            "verified_pruned_count": self.verified_pruned_count,
            "verified_split_count": self.verified_split_count,
            "unverified_prune_fallbacks": self.unverified_prune_fallbacks,
            "used_dynamical_locking": self.used_dynamical_locking,
            "shift_words": list(self.shift_words),
            "decimal_precision": self.decimal_precision,
            "max_length": self.max_length,
            "target_epsilon": self.target_epsilon,
            "alpha": self.alpha,
            "confidence_level": None if self.alpha is None else 1.0 - self.alpha,
            "total_shots": self.total_shots,
            "unique_word_count": self.unique_word_count,
            "epistemic_status": (
                "PROVED & EXACT-DECIMAL-INTERVAL-CERTIFIED rank-unrestricted lower bound on "
                "C_classical(f; eps, W) with ZERO float64 rounding assumptions (verified via "
                "outward-rounded Decimal interval arithmetic in ananke.interval)."
            ),
        }


def verify_support_envelope_proof_tree_exact_interval(
    proof_tree: SupportEnvelopeProofTree,
    u_mat: FloatArray,
    v_mat: FloatArray,
    weights: Sequence[float | Decimal] | None = None,
    *,
    prefixes: Sequence[str] | None = None,
    suffixes: Sequence[str] | None = None,
    prec: int = 32,
    max_length: int | None = None,
    target_epsilon: float = 0.0,
    alpha: float | None = None,
    total_shots: int | None = None,
    unique_word_count: int | None = None,
) -> ExactIntervalEnvelopeCertificate:
    """Independently verify a ``SupportEnvelopeProofTree`` in pure outward-rounded Decimal arithmetic.

    Guarantees:
      - Verifies complete coverage of [0, 1]^m across all symmetry sectors i_star in {0..m-1}
        and contiguous alpha bins starting at exact 0 and ending at exact 1.
      - Verifies that NO strictly positive weight entry was omitted from ``active_indices``.
      - Re-derives EVERY box propagation bound (static hyperbolas and, when enabled, Theorem 5
        dynamical self-transition bounds) strictly in outward-rounded Decimal arithmetic.
      - Never trusts a float64 prune decision: if a node marked ``"pruned"`` is not strictly
        empty in exact Decimal arithmetic, falls back safely to its raw box upper bound.
      - Verifies every leaf LP-weak-duality bound in exact Decimal ``ROUND_CEILING`` arithmetic,
        dropping any cut whose exact Decimal coefficients fail positivity.
    """
    if prec < 16:
        raise ValueError("decimal precision must be at least 16")
    u_arr = np.asarray(u_mat, dtype=float)
    v_arr = np.asarray(v_mat, dtype=float)
    if u_arr.shape != v_arr.shape or u_arr.ndim != 2:
        raise ValueError("u_mat and v_mat must be 2D arrays of identical shape")
    if np.any(np.isnan(u_arr)) or np.any(np.isnan(v_arr)):
        raise ValueError("u_mat and v_mat must not contain NaN")
    if np.any(u_arr < 0.0) or np.any(v_arr < 0.0):
        raise ValueError("u_mat and v_mat entries must be non-negative")
    m_full, n = u_arr.shape
    if m_full == 0:
        raise ValueError("u_mat must have at least one row")

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)

    # Exact lossless Decimal conversion of weights (handles huge weights like 1e308 without overflow!)
    if weights is None:
        w_full = [_ONE] * m_full
    else:
        if len(weights) != m_full:
            raise ValueError("weights length must match u_mat rows")
        w_full = []
        for wv in weights:
            d = _to_exact_decimal(wv)
            if not d.is_finite() or d < _ZERO:
                raise ValueError("weights must be finite and non-negative")
            w_full.append(d)

    # Verify active_indices contains ALL strictly positive weights!
    active = tuple(int(i) for i in proof_tree.active_indices)
    if len(set(active)) != len(active):
        raise ValueError("proof_tree.active_indices must not contain duplicates")
    active_set = set(active)
    for i in range(m_full):
        if w_full[i] > _ZERO and i not in active_set:
            raise ValueError(f"proof_tree omitted strictly positive weight at row {i}")
    m = len(active)
    if m == 0:
        raise ValueError("proof_tree must have at least one active index")

    w_act = [w_full[i] for i in active]
    total_lo = _ZERO
    total_hi = _ZERO
    for wd in w_act:
        total_lo = f_ctx.add(total_lo, wd)
        total_hi = c_ctx.add(total_hi, wd)
    if total_lo <= _ZERO:
        raise ValueError("active weights must have strictly positive sum")

    mu_lo = [f_ctx.divide(wd, total_hi) for wd in w_act]
    mu_hi = [c_ctx.divide(wd, total_lo) for wd in w_act]

    # Convert active (U, V) rows losslessly to Decimal (None denotes +inf / unobserved)
    u_dec: list[list[Decimal | None]] = [
        [Decimal.from_float(float(u_arr[r, j])) if isfinite(float(u_arr[r, j])) else None for j in range(n)]
        for r in active
    ]
    v_dec: list[list[Decimal | None]] = [
        [Decimal.from_float(float(v_arr[r, j])) if isfinite(float(v_arr[r, j])) else None for j in range(n)]
        for r in active
    ]

    # Verify dynamical transition structure if used
    use_dyn = bool(proof_tree.use_dynamical)
    shift_words = tuple(str(w) for w in proof_tree.shift_words)
    pref_pairs: list[list[tuple[int, int]]] = []
    suff_pairs: list[list[tuple[int, int]]] = []
    if use_dyn:
        if prefixes is None or suffixes is None:
            raise ValueError("prefixes and suffixes are required to verify a dynamical proof tree")
        if len(prefixes) != m_full or len(suffixes) != n:
            raise ValueError("prefixes and suffixes lengths must match u_mat shape")
        active_prefs = [str(prefixes[i]) for i in active]
        p_idx = {w: i for i, w in enumerate(active_prefs)}
        s_idx = {str(w): j for j, w in enumerate(suffixes)}
        for sw in shift_words:
            if not sw:
                raise ValueError("shift_words must be non-empty strings")
            pp = [(p_idx[pw], p_idx[pw + sw]) for pw in active_prefs if (pw + sw) in p_idx]
            sp = [(s_idx[str(sv)], s_idx[sw + str(sv)]) for sv in suffixes if (sw + str(sv)) in s_idx]
            pref_pairs.append(pp)
            suff_pairs.append(sp)

    # Verify alpha grid covers [0, 1] contiguously with exact endpoints 0 and 1
    alphas_dec = [_to_exact_decimal(a) for a in proof_tree.alphas]
    if len(alphas_dec) < 2 or alphas_dec[0] != _ZERO or alphas_dec[-1] != _ONE:
        raise ValueError("proof_tree.alphas must start at exact 0 and end at exact 1")
    for k in range(len(alphas_dec) - 1):
        if alphas_dec[k] >= alphas_dec[k + 1]:
            raise ValueError("proof_tree.alphas must be strictly increasing")

    # Verify root coverage of ALL (i_star, alpha_bin) pairs!
    root_map: dict[tuple[int, int], int] = {}
    for i_star, ka, nid in proof_tree.root_nodes:
        root_map[(int(i_star), int(ka))] = int(nid)
    for i_star in range(m):
        for ka in range(len(alphas_dec) - 1):
            if (i_star, ka) not in root_map:
                raise ValueError(f"proof_tree missing root sector (i_star={i_star}, bin={ka})")

    def _propagate_exact(
        low_in: list[Decimal],
        high_in: list[Decimal],
    ) -> tuple[list[Decimal], list[Decimal], list[tuple[Decimal, Decimal]]] | None:
        low = list(low_in)
        high = list(high_in)
        q_lo = [_ZERO] * n
        q_hi = [_ONE] * n
        lam_lo = [_ZERO] * len(shift_words)
        lam_hi = [_ONE] * len(shift_words)

        changed = True
        iters = 0
        while changed and iters < 25:
            changed = False
            iters += 1
            for p in range(m):
                lp = low[p]
                if lp > _ZERO:
                    up_row = u_dec[p]
                    vp_row = v_dec[p]
                    for j in range(n):
                        u_pj = up_row[j]
                        if u_pj is not None:
                            qh = c_ctx.divide(u_pj, lp)
                            if qh < q_hi[j]:
                                q_hi[j] = qh
                        v_pj = vp_row[j]
                        if v_pj is not None:
                            ql = f_ctx.subtract(_ONE, c_ctx.divide(v_pj, lp))
                            if ql > q_lo[j]:
                                q_lo[j] = ql
            for j in range(n):
                if q_lo[j] > q_hi[j]:
                    return None

            # Tighten high[i] from q_lo[j] > 0 and q_hi[j] < 1
            for j in range(n):
                qlj = q_lo[j]
                if qlj > _ZERO:
                    for i in range(m):
                        u_ij = u_dec[i][j]
                        if u_ij is not None:
                            nb = c_ctx.divide(u_ij, qlj)
                            if nb < high[i]:
                                high[i] = nb
                                changed = True
                qhj = q_hi[j]
                if qhj < _ONE:
                    omq_lo = f_ctx.subtract(_ONE, qhj)
                    if omq_lo > _ZERO:
                        for i in range(m):
                            v_ij = v_dec[i][j]
                            if v_ij is not None:
                                nb = c_ctx.divide(v_ij, omq_lo)
                                if nb < high[i]:
                                    high[i] = nb
                                    changed = True

            for i in range(m):
                if low[i] > high[i]:
                    return None

            if use_dyn:
                for sw_i in range(len(shift_words)):
                    llo = lam_lo[sw_i]
                    lhi = lam_hi[sw_i]
                    pp = pref_pairs[sw_i]
                    sp = suff_pairs[sw_i]
                    for iu, iuw in pp:
                        lu = low[iu]
                        luw = low[iuw]
                        buw = high[iuw]
                        if lu > _ZERO:
                            # lam >= 1 - (1 - a_uw) / a_u
                            rem_hi = c_ctx.subtract(_ONE, luw)
                            c_lo = f_ctx.subtract(_ONE, c_ctx.divide(rem_hi, lu))
                            if c_lo > llo:
                                llo = min(_ONE, c_lo)
                                changed = True
                            # lam <= a_uw / a_u
                            c_hi = c_ctx.divide(buw, lu)
                            if c_hi < lhi:
                                lhi = max(_ZERO, c_hi)
                                changed = True
                    for jv, jwv in sp:
                        qlv = q_lo[jv]
                        qhv = q_hi[jv]
                        qlwv = q_lo[jwv]
                        qhwv = q_hi[jwv]
                        if qlv > _ZERO and qhwv < qlv:
                            c_hi = c_ctx.divide(qhwv, qlv)
                            if c_hi < lhi:
                                lhi = max(_ZERO, c_hi)
                                changed = True
                        if qhv < _ONE:
                            den_lo = f_ctx.subtract(_ONE, qhv)
                            if den_lo > _ZERO:
                                num_hi = c_ctx.subtract(_ONE, qlwv)
                                c_hi = c_ctx.divide(num_hi, den_lo)
                                if c_hi < lhi:
                                    lhi = max(_ZERO, c_hi)
                                    changed = True
                    lam_lo[sw_i] = llo
                    lam_hi[sw_i] = lhi
                    if llo > lhi:
                        return None

                    if llo > _ZERO:
                        for iu, iuw in pp:
                            nl = f_ctx.multiply(llo, low[iu])
                            if nl > low[iuw]:
                                low[iuw] = min(_ONE, nl)
                                changed = True
                            nb = c_ctx.divide(high[iuw], llo)
                            if nb < high[iu]:
                                high[iu] = min(_ONE, nb)
                                changed = True
                        for jv, jwv in sp:
                            nq_lo = f_ctx.multiply(llo, q_lo[jv])
                            if nq_lo > q_lo[jwv]:
                                q_lo[jwv] = min(_ONE, nq_lo)
                                changed = True
                            omq_lo = f_ctx.subtract(_ONE, q_hi[jv])
                            nq_hi = c_ctx.subtract(_ONE, f_ctx.multiply(llo, omq_lo))
                            if nq_hi < q_hi[jwv]:
                                q_hi[jwv] = max(_ZERO, nq_hi)
                                changed = True
                            nv_hi = c_ctx.divide(q_hi[jwv], llo)
                            if nv_hi < q_hi[jv]:
                                q_hi[jv] = min(_ONE, nv_hi)
                                changed = True
                            nv_lo = f_ctx.subtract(_ONE, c_ctx.divide(c_ctx.subtract(_ONE, q_lo[jwv]), llo))
                            if nv_lo > q_lo[jv]:
                                q_lo[jv] = max(_ZERO, nv_lo)
                                changed = True

                    if lhi < _ONE:
                        oml_lo = f_ctx.subtract(_ONE, lhi)
                        if oml_lo > _ZERO:
                            for iu, iuw in pp:
                                if low[iu] > _ZERO:
                                    nb_uw = c_ctx.subtract(_ONE, f_ctx.multiply(oml_lo, low[iu]))
                                    if nb_uw < high[iuw]:
                                        high[iuw] = max(_ZERO, nb_uw)
                                        changed = True
                                if low[iuw] > _ZERO:
                                    nb_u = c_ctx.divide(c_ctx.subtract(_ONE, low[iuw]), oml_lo)
                                    if nb_u < high[iu]:
                                        high[iu] = min(_ONE, nb_u)
                                        changed = True

                for i in range(m):
                    if low[i] > high[i]:
                        return None
                for j in range(n):
                    if q_lo[j] > q_hi[j]:
                        return None

        return low, high, list(zip(lam_lo, lam_hi))

    def _leaf_ub_exact(
        low: list[Decimal],
        high: list[Decimal],
        lam_bounds: list[tuple[Decimal, Decimal]],
        node: ProofNode,
    ) -> Decimal:
        raw_hi = _ZERO
        for i in range(m):
            raw_hi = c_ctx.add(raw_hi, c_ctx.multiply(mu_hi[i], high[i]))
        best_hi = min(_ONE, raw_hi)

        n_sec = len(node.secant_cuts)
        n_dyn = len(node.dyn_cuts)
        if len(node.dual_multipliers) != n_sec + n_dyn or (n_sec + n_dyn) == 0:
            return best_hi

        yd_hi = _ZERO
        r_hi = list(mu_hi)

        # Verify every secant cut in exact Decimal arithmetic
        for k_idx, (p, q, j) in enumerate(node.secant_cuts):
            yk = _to_exact_decimal(node.dual_multipliers[k_idx])
            if not yk.is_finite() or yk <= _ZERO:
                continue
            if not (0 <= p < m and 0 <= q < m and 0 <= j < n):
                continue
            u_pj = u_dec[p][j]
            v_qj = v_dec[q][j]
            if u_pj is None or v_qj is None:
                continue
            c1_lo = f_ctx.subtract(high[q], v_qj)
            c2_lo = f_ctx.subtract(high[p], u_pj)
            if c1_lo <= _ZERO or c2_lo <= _ZERO:
                # Safe fallback: skip borderline invalid cut (weak duality still 100% sound!)
                continue
            d_hi = c_ctx.multiply(high[p], high[q])
            yd_hi = c_ctx.add(yd_hi, c_ctx.multiply(yk, d_hi))
            r_hi[p] = c_ctx.subtract(r_hi[p], f_ctx.multiply(yk, c1_lo))
            r_hi[q] = c_ctx.subtract(r_hi[q], f_ctx.multiply(yk, c2_lo))

        # Verify every dynamical cut in exact Decimal arithmetic
        if use_dyn:
            for d_idx, (mode, sw_i, iu, iuw) in enumerate(node.dyn_cuts):
                yk = _to_exact_decimal(node.dual_multipliers[n_sec + d_idx])
                if not yk.is_finite() or yk <= _ZERO:
                    continue
                if not (0 <= sw_i < len(shift_words) and 0 <= iu < m and 0 <= iuw < m):
                    continue
                if (iu, iuw) not in pref_pairs[sw_i]:
                    continue
                llo, lhi = lam_bounds[sw_i]
                if mode == 0 and llo > _ZERO:
                    # llo * a_iu - a_iuw <= 0
                    r_hi[iu] = c_ctx.subtract(r_hi[iu], f_ctx.multiply(yk, llo))
                    r_hi[iuw] = c_ctx.add(r_hi[iuw], yk)
                elif mode == 1 and lhi < _ONE:
                    oml_lo = f_ctx.subtract(_ONE, lhi)
                    if oml_lo > _ZERO:
                        # oml_lo * a_iu + a_iuw <= 1
                        yd_hi = c_ctx.add(yd_hi, yk)
                        r_hi[iu] = c_ctx.subtract(r_hi[iu], f_ctx.multiply(yk, oml_lo))
                        r_hi[iuw] = c_ctx.subtract(r_hi[iuw], yk)

        for i in range(m):
            ri = r_hi[i]
            if ri >= _ZERO:
                yd_hi = c_ctx.add(yd_hi, c_ctx.multiply(ri, high[i]))
            else:
                # ri < 0 and low[i] >= 0: ROUND_CEILING rounds negative product upward (toward 0)
                yd_hi = c_ctx.add(yd_hi, c_ctx.multiply(ri, low[i]))

        if yd_hi < best_hi:
            best_hi = yd_hi
        return best_hi

    global_ub_hi = _ZERO
    verified_leaves = 0
    verified_pruned = 0
    verified_splits = 0
    unverified_prune_fallbacks = 0

    # Iterative DFS traversal of EVERY root box so recursion depth never overflows
    stack: list[tuple[int, int, list[Decimal], list[Decimal]]] = []
    for i_star in range(m):
        for ka in range(len(alphas_dec) - 1):
            l0 = [_ZERO] * m
            b0 = [alphas_dec[ka + 1]] * m
            l0[i_star] = alphas_dec[ka]
            stack.append((root_map[(i_star, ka)], i_star, l0, b0))

    visited: set[int] = set()
    while stack:
        nid, i_star, low_in, high_in = stack.pop()
        if nid in visited:
            raise ValueError(f"proof_tree contains cycle or shared node {nid}")
        visited.add(nid)
        if nid not in proof_tree.nodes:
            raise ValueError(f"proof_tree missing node {nid}")
        node = proof_tree.nodes[nid]

        pr = _propagate_exact(low_in, high_in)
        if pr is None:
            verified_pruned += 1
            continue
        low, high, lam_bounds = pr

        if node.kind == "pruned":
            # Float solver pruned, but exact Decimal propagation did NOT prove empty:
            # NEVER trust the float prune — fall back conservatively to raw box UB!
            unverified_prune_fallbacks += 1
            raw_hi = _ZERO
            for i in range(m):
                raw_hi = c_ctx.add(raw_hi, c_ctx.multiply(mu_hi[i], high[i]))
            raw_hi = min(_ONE, raw_hi)
            if raw_hi > global_ub_hi:
                global_ub_hi = raw_hi
            verified_leaves += 1
            continue

        if node.kind == "leaf":
            leaf_hi = _leaf_ub_exact(low, high, lam_bounds, node)
            if leaf_hi > global_ub_hi:
                global_ub_hi = leaf_hi
            verified_leaves += 1
            continue

        if node.kind == "split":
            if (
                node.branch_var is None
                or node.split_mid is None
                or node.left_child is None
                or node.right_child is None
            ):
                raise ValueError(f"split node {nid} missing split metadata")
            br = int(node.branch_var)
            if not 0 <= br < m:
                raise ValueError(f"split node {nid} has out-of-range branch_var {br}")
            mid = _to_exact_decimal(node.split_mid)
            if not mid.is_finite():
                raise ValueError(f"split node {nid} has non-finite split_mid")
            if not (low[br] <= mid <= high[br]):
                # Even if exact propagation narrowed [low[br], high[br]] past mid,
                # clipping mid into [low[br], high[br]] preserves exact partition coverage!
                mid = max(low[br], min(high[br], mid))

            verified_splits += 1

            # Left child: a[br] <= mid (and if br == i_star, a_i <= a_{i_star} <= mid for all i!)
            b_left = list(high)
            b_left[br] = mid
            if br == i_star:
                b_left = [min(bi, mid) for bi in b_left]
            stack.append((int(node.left_child), i_star, list(low), b_left))

            # Right child: a[br] >= mid
            l_right = list(low)
            l_right[br] = mid
            stack.append((int(node.right_child), i_star, l_right, list(high)))
            continue

        raise ValueError(f"unknown proof node kind {node.kind!r} at node {nid}")

    global_ub_hi = min(_ONE, global_ub_hi)
    if global_ub_hi <= _ZERO:
        raise RuntimeError("Verified upper bound is non-positive (infeasible envelope)")

    # Rigorous lower bound on 1 / global_ub_hi rounded DOWN, then exact integer ceiling!
    inv_lo = f_ctx.divide(_ONE, global_ub_hi)
    int_lb = max(1, int(c_ctx.to_integral_value(inv_lo)))

    return ExactIntervalEnvelopeCertificate(
        certified_sup_upper_bound_decimal=str(global_ub_hi),
        certified_sup_upper_bound=float(global_ub_hi),
        continuous_state_lower_bound_decimal=str(inv_lo),
        continuous_state_lower_bound=float(inv_lo),
        certified_classical_state_lower_bound=int_lb,
        active_prefix_count=m,
        suffix_count=n,
        verified_leaf_count=verified_leaves,
        verified_pruned_count=verified_pruned,
        verified_split_count=verified_splits,
        unverified_prune_fallbacks=unverified_prune_fallbacks,
        used_dynamical_locking=use_dyn,
        shift_words=shift_words,
        decimal_precision=int(prec),
        max_length=max_length,
        target_epsilon=float(target_epsilon),
        alpha=alpha,
        total_shots=total_shots,
        unique_word_count=unique_word_count,
    )


def certify_support_envelope_lower_bound_exact_interval(
    u_mat: FloatArray,
    v_mat: FloatArray,
    weights: Sequence[float] | None = None,
    *,
    prefixes: Sequence[str] | None = None,
    suffixes: Sequence[str] | None = None,
    shift_words: Sequence[str] = ("x", "z", "xx", "xz", "zx", "zz"),
    use_dynamical: bool = False,
    tol: float = 1.5e-3,
    max_total_nodes: int = 2500,
    top_k_cuts_per_pair: int = 2,
    prec: int = 32,
    max_length: int | None = None,
    target_epsilon: float = 0.0,
    alpha: float | None = None,
    total_shots: int | None = None,
    unique_word_count: int | None = None,
) -> ExactIntervalEnvelopeCertificate:
    """End-to-end exact arbitrary-precision Decimal interval certification for Theorem 2 / Theorem 5.

    Phase 1: Runs global best-first LP-Secant (+ optional Theorem 5 dynamical locking) B&B
             to construct a compact ``SupportEnvelopeProofTree``.
    Phase 2: Replays and independently verifies the ENTIRE proof tree from scratch in pure
             outward-rounded ``Decimal`` / ``Interval`` arithmetic with ZERO float64 trust.
    """
    raw_cert = certify_dynamical_support_envelope_lower_bound(
        u_mat,
        v_mat,
        weights,
        prefixes=prefixes,
        suffixes=suffixes,
        shift_words=shift_words,
        use_dynamical=use_dynamical,
        tol=tol,
        max_total_nodes=max_total_nodes,
        top_k_cuts_per_pair=top_k_cuts_per_pair,
        record_proof_tree=True,
        max_length=max_length,
        target_epsilon=target_epsilon,
        alpha=alpha,
        total_shots=total_shots,
        unique_word_count=unique_word_count,
    )
    assert raw_cert.proof_tree is not None
    return verify_support_envelope_proof_tree_exact_interval(
        raw_cert.proof_tree,
        u_mat,
        v_mat,
        weights,
        prefixes=prefixes,
        suffixes=suffixes,
        prec=prec,
        max_length=max_length,
        target_epsilon=target_epsilon,
        alpha=alpha,
        total_shots=total_shots,
        unique_word_count=unique_word_count,
    )


# ---------------------------------------------------------------------------
# Part 2: Exact Weyl--Polar--Frobenius Certified SVD Residual Lower Bound
#         (Replacing Heuristic _svd_numerical_guard in Theorem 4!)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CertifiedSVDResult:
    """Zero-heuristic exact Decimal singular-value enclosures via Weyl--Polar--Frobenius."""

    matrix_shape: tuple[int, int]
    approximate_singular_values: tuple[float, ...]
    certified_lower_bounds_decimal: tuple[str, ...]
    certified_upper_bounds_decimal: tuple[str, ...]
    certified_lower_bounds: tuple[float, ...]
    certified_upper_bounds: tuple[float, ...]
    eta_svd_cert_decimal: str
    eta_svd_cert: float
    residual_frobenius_hi_decimal: str
    ortho_u_frobenius_hi_decimal: str
    ortho_v_frobenius_hi_decimal: str
    decimal_precision: int

    def to_dict(self) -> dict[str, object]:
        return {
            "matrix_shape": list(self.matrix_shape),
            "eta_svd_cert_decimal": self.eta_svd_cert_decimal,
            "eta_svd_cert": self.eta_svd_cert,
            "residual_frobenius_hi_decimal": self.residual_frobenius_hi_decimal,
            "ortho_u_frobenius_hi_decimal": self.ortho_u_frobenius_hi_decimal,
            "ortho_v_frobenius_hi_decimal": self.ortho_v_frobenius_hi_decimal,
            "certified_lower_bounds": list(self.certified_lower_bounds[: min(32, len(self.certified_lower_bounds))]),
            "decimal_precision": self.decimal_precision,
            "epistemic_status": (
                "PROVED & EXACT-DECIMAL-INTERVAL-CERTIFIED singular-value perturbation bound "
                "via Weyl's inequality + exact polar orthogonalization + Decimal Frobenius "
                "matrix residuals (ZERO trust in float64 LAPACK SVD)."
            ),
        }


def certify_singular_values_exact_interval(
    matrix: FloatArray,
    *,
    prec: int = 32,
    approx_svd: tuple[FloatArray, FloatArray, FloatArray] | None = None,
) -> CertifiedSVDResult:
    """Compute 100% rigorous Decimal interval enclosures of ALL singular values of ``matrix``.

    Theorem (Weyl--Polar--Frobenius SVD Perturbation Bound, PROVED):
      Given ANY approximate thin SVD factors (U, s, Vt) with s_1 >= ... >= s_k >= 0,
      define exact residuals:
          R   = H - U diag(s) Vt,
          E_U = U^T U - I_k,
          E_V = V^T V - I_k   (V = Vt^T).
      If delta_U := ||E_U||_F < 1 and delta_V := ||E_V||_F < 1, then the exact polar factors
      U_tilde = U (U^T U)^{-1/2} and V_tilde = V (V^T V)^{-1/2} are strictly orthonormal, so
      U_tilde diag(s) V_tilde^T has EXACT singular values (s_1, ..., s_k), and
          ||U - U_tilde||_2 <= delta_U / (1 + sqrt(1 - delta_U)),
          ||V - V_tilde||_2 <= delta_V / (1 + sqrt(1 - delta_V)),
          ||V||_2           <= sqrt(1 + delta_V).
      Hence by the telescoping identity and Weyl's singular-value inequality:
          max_j |sigma_j(H) - s_j| <= ||R||_F + s_1 * (
              (delta_U / (1 + sqrt(1 - delta_U))) * sqrt(1 + delta_V)
              + delta_V / (1 + sqrt(1 - delta_V))
          ) =: eta_svd_cert.
      All three Frobenius norms and the final perturbation bound are computed purely in
      outward-rounded ``Decimal`` / ``Interval`` arithmetic.
    """
    if prec < 16:
        raise ValueError("decimal precision must be at least 16")
    h = np.asarray(matrix, dtype=float)
    if h.ndim != 2 or h.shape[0] == 0 or h.shape[1] == 0 or not np.all(np.isfinite(h)):
        raise ValueError("matrix must be a non-empty finite 2D array")
    m, n = h.shape
    k = min(m, n)

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)

    scale_exp = 0
    if approx_svd is None:
        max_abs = float(np.max(np.abs(h)))
        if max_abs > 1e150 or (0.0 < max_abs < 1e-150):
            # Power-of-2 scaling avoids float64 SVD overflow/underflow with zero mantissa loss
            _, scale_exp = math.frexp(max_abs)
            u_np, s_np, vt_np = np.linalg.svd(np.ldexp(h, -scale_exp), full_matrices=False)
        else:
            u_np, s_np, vt_np = np.linalg.svd(h, full_matrices=False)
    else:
        u_np, s_np, vt_np = approx_svd
        u_np = np.asarray(u_np, dtype=float)
        s_np = np.asarray(s_np, dtype=float).reshape(-1)
        vt_np = np.asarray(vt_np, dtype=float)
        if u_np.shape != (m, k) or s_np.shape != (k,) or vt_np.shape != (k, n):
            raise ValueError("approx_svd factor shapes do not match thin SVD dimensions")
        if not (np.all(np.isfinite(u_np)) and np.all(np.isfinite(s_np)) and np.all(np.isfinite(vt_np))):
            raise ValueError("approx_svd factors must contain finite entries")

    # Sort singular values descending and clamp tiny negatives to 0
    order = np.argsort(s_np)[::-1]
    u_np = u_np[:, order]
    s_np = np.maximum(0.0, s_np[order])
    vt_np = vt_np[order, :]

    # Lossless conversion of H, U, Vt to exact Decimal; rescale s_d in exact Decimal if needed
    h_d = [[Decimal.from_float(float(h[i, j])) for j in range(n)] for i in range(m)]
    u_d = [[Decimal.from_float(float(u_np[i, r])) for r in range(k)] for i in range(m)]
    vt_d = [[Decimal.from_float(float(vt_np[r, j])) for j in range(n)] for r in range(k)]
    if scale_exp == 0:
        s_d = [Decimal.from_float(float(s_np[r])) for r in range(k)]
        s_approx_float = tuple(float(v) for v in s_np)
    else:
        if scale_exp > 0:
            pow2_d = Decimal(1 << scale_exp)
        else:
            pow2_d = Decimal(5 ** (-scale_exp)).scaleb(scale_exp)
        s_ctx = Context(prec=max(prec + 8, 64))
        s_d = [s_ctx.multiply(Decimal.from_float(float(s_np[r])), pow2_d) for r in range(k)]
        s_approx_float = tuple(float(v) for v in s_d)

    # 1. Exact outward-rounded upper bound on ||U^T U - I_k||_F
    eu_sq_hi = _ZERO
    for a in range(k):
        for b in range(a, k):
            acc_lo = _ZERO
            acc_hi = _ZERO
            for i in range(m):
                ua = u_d[i][a]
                ub = u_d[i][b]
                acc_lo = f_ctx.add(acc_lo, f_ctx.multiply(ua, ub))
                acc_hi = c_ctx.add(acc_hi, c_ctx.multiply(ua, ub))
            if a == b:
                acc_lo = f_ctx.subtract(acc_lo, _ONE)
                acc_hi = c_ctx.subtract(acc_hi, _ONE)
            mag_hi = max(acc_lo.copy_abs(), acc_hi.copy_abs())
            sq_hi = c_ctx.multiply(mag_hi, mag_hi)
            if a != b:
                sq_hi = c_ctx.multiply(_TWO, sq_hi)
            eu_sq_hi = c_ctx.add(eu_sq_hi, sq_hi)
    delta_u_hi = Interval(_ZERO, eu_sq_hi).sqrt(prec).hi

    # 2. Exact outward-rounded upper bound on ||V^T V - I_k||_F (rows of Vt are columns of V)
    ev_sq_hi = _ZERO
    for a in range(k):
        row_a = vt_d[a]
        for b in range(a, k):
            row_b = vt_d[b]
            acc_lo = _ZERO
            acc_hi = _ZERO
            for j in range(n):
                va = row_a[j]
                vb = row_b[j]
                acc_lo = f_ctx.add(acc_lo, f_ctx.multiply(va, vb))
                acc_hi = c_ctx.add(acc_hi, c_ctx.multiply(va, vb))
            if a == b:
                acc_lo = f_ctx.subtract(acc_lo, _ONE)
                acc_hi = c_ctx.subtract(acc_hi, _ONE)
            mag_hi = max(acc_lo.copy_abs(), acc_hi.copy_abs())
            sq_hi = c_ctx.multiply(mag_hi, mag_hi)
            if a != b:
                sq_hi = c_ctx.multiply(_TWO, sq_hi)
            ev_sq_hi = c_ctx.add(ev_sq_hi, sq_hi)
    delta_v_hi = Interval(_ZERO, ev_sq_hi).sqrt(prec).hi

    # 3. Exact outward-rounded upper bound on ||H - U diag(s) Vt||_F
    # Precompute scaled rows svt_lo[r][j], svt_hi[r][j] = s_d[r] * vt_d[r][j]
    svt_lo: list[list[Decimal]] = []
    svt_hi: list[list[Decimal]] = []
    for r in range(k):
        sr = s_d[r]
        row_r = vt_d[r]
        svt_lo.append([f_ctx.multiply(sr, v_rj) for v_rj in row_r])
        svt_hi.append([c_ctx.multiply(sr, v_rj) for v_rj in row_r])

    res_sq_hi = _ZERO
    for i in range(m):
        u_row = u_d[i]
        h_row = h_d[i]
        for j in range(n):
            acc_lo = _ZERO
            acc_hi = _ZERO
            for r in range(k):
                uir = u_row[r]
                if uir >= _ZERO:
                    acc_lo = f_ctx.add(acc_lo, f_ctx.multiply(uir, svt_lo[r][j]))
                    acc_hi = c_ctx.add(acc_hi, c_ctx.multiply(uir, svt_hi[r][j]))
                else:
                    acc_lo = f_ctx.add(acc_lo, f_ctx.multiply(uir, svt_hi[r][j]))
                    acc_hi = c_ctx.add(acc_hi, c_ctx.multiply(uir, svt_lo[r][j]))
            diff_lo = f_ctx.subtract(h_row[j], acc_hi)
            diff_hi = c_ctx.subtract(h_row[j], acc_lo)
            mag_hi = max(diff_lo.copy_abs(), diff_hi.copy_abs())
            res_sq_hi = c_ctx.add(res_sq_hi, c_ctx.multiply(mag_hi, mag_hi))
    res_frob_hi = Interval(_ZERO, res_sq_hi).sqrt(prec).hi

    # 4. Weyl--Polar--Frobenius perturbation bound
    if delta_u_hi >= _ONE or delta_v_hi >= _ONE:
        # Factors are too far from orthonormal for polar bound -> return infinite guard (100% sound!)
        eta_hi = Decimal("Infinity")
        lb_decs = [_ZERO] * k
        ub_decs = [Decimal("Infinity")] * k
    else:
        one_m_du_lo = f_ctx.subtract(_ONE, delta_u_hi)
        one_m_dv_lo = f_ctx.subtract(_ONE, delta_v_hi)
        rt_one_m_du_lo = Interval(one_m_du_lo, one_m_du_lo).sqrt(prec).lo
        rt_one_m_dv_lo = Interval(one_m_dv_lo, one_m_dv_lo).sqrt(prec).lo
        rt_one_p_dv_hi = Interval(c_ctx.add(_ONE, delta_v_hi), c_ctx.add(_ONE, delta_v_hi)).sqrt(prec).hi

        u_err_hi = c_ctx.divide(delta_u_hi, f_ctx.add(_ONE, rt_one_m_du_lo))
        v_err_hi = c_ctx.divide(delta_v_hi, f_ctx.add(_ONE, rt_one_m_dv_lo))
        polar_factor_hi = c_ctx.add(c_ctx.multiply(u_err_hi, rt_one_p_dv_hi), v_err_hi)
        eta_hi = c_ctx.add(res_frob_hi, c_ctx.multiply(s_d[0], polar_factor_hi))

        lb_decs = [max(_ZERO, f_ctx.subtract(s_d[r], eta_hi)) for r in range(k)]
        ub_decs = [c_ctx.add(s_d[r], eta_hi) for r in range(k)]

    def _dec_to_float_down(val: Decimal) -> float:
        if not val.is_finite():
            return float(val)
        f = float(val)
        if not math.isfinite(f):
            return sys.float_info.max if f > 0.0 else f
        while Decimal.from_float(f) > val:
            f = math.nextafter(f, -float("inf"))
        return f

    def _dec_to_float_up(val: Decimal) -> float:
        if not val.is_finite():
            return float(val)
        f = float(val)
        if not math.isfinite(f):
            return f
        while Decimal.from_float(f) < val:
            f = math.nextafter(f, float("inf"))
        return f

    return CertifiedSVDResult(
        matrix_shape=(m, n),
        approximate_singular_values=s_approx_float,
        certified_lower_bounds_decimal=tuple(str(v) for v in lb_decs),
        certified_upper_bounds_decimal=tuple(str(v) for v in ub_decs),
        certified_lower_bounds=tuple(_dec_to_float_down(v) for v in lb_decs),
        certified_upper_bounds=tuple(_dec_to_float_up(v) for v in ub_decs),
        eta_svd_cert_decimal=str(eta_hi),
        eta_svd_cert=_dec_to_float_up(eta_hi),
        residual_frobenius_hi_decimal=str(res_frob_hi),
        ortho_u_frobenius_hi_decimal=str(delta_u_hi),
        ortho_v_frobenius_hi_decimal=str(delta_v_hi),
        decimal_precision=int(prec),
    )


@dataclass(frozen=True)
class ExactIntervalSpectralRankReport:
    """Theorem 4 upgraded with exact Decimal Weyl--Polar--Frobenius SVD & Hoeffding bounds."""

    max_prefix_length: int
    max_suffix_length: int
    max_word_length: int
    unary_shift_register_ceiling: int
    hankel_shape: tuple[int, int]
    unique_word_count: int
    total_shots: int | None
    alpha: float | None
    target_epsilon: float
    hoeffding_operator_radius_decimal: str
    epsilon_operator_padding_decimal: str
    svd_certified_perturbation_decimal: str
    total_threshold_decimal: str
    certified_classical_state_lower_bound: int
    breaks_unary_ceiling: bool
    svd_certificate: CertifiedSVDResult
    decimal_precision: int

    def to_dict(self) -> dict[str, object]:
        return {
            "max_prefix_length": self.max_prefix_length,
            "max_suffix_length": self.max_suffix_length,
            "max_word_length": self.max_word_length,
            "unary_shift_register_ceiling": self.unary_shift_register_ceiling,
            "hankel_shape": list(self.hankel_shape),
            "unique_word_count": self.unique_word_count,
            "total_shots": self.total_shots,
            "alpha": self.alpha,
            "confidence_level": None if self.alpha is None else 1.0 - self.alpha,
            "target_epsilon": self.target_epsilon,
            "hoeffding_operator_radius_decimal": self.hoeffding_operator_radius_decimal,
            "epsilon_operator_padding_decimal": self.epsilon_operator_padding_decimal,
            "svd_certified_perturbation_decimal": self.svd_certified_perturbation_decimal,
            "total_threshold_decimal": self.total_threshold_decimal,
            "certified_classical_state_lower_bound": self.certified_classical_state_lower_bound,
            "breaks_unary_ceiling": self.breaks_unary_ceiling,
            "svd_certificate": self.svd_certificate.to_dict(),
            "decimal_precision": self.decimal_precision,
            "epistemic_status": (
                "PROVED & EXACT-DECIMAL-INTERVAL-CERTIFIED unconditional rank-unrestricted "
                "lower bound on C_classical(f; eps, W_L) via Weyl's inequality, exact Decimal "
                "Weyl--Polar--Frobenius SVD residuals, and exact Decimal Hankel Matrix Hoeffding "
                "(replaces heuristic _svd_numerical_guard completely)."
            ),
        }


def _expected_word_count(length: int, alphabet_size: int) -> int:
    if alphabet_size == 1:
        return int(length) + 1
    return int((alphabet_size ** (int(length) + 1) - 1) // (alphabet_size - 1))


def certify_unconditional_hankel_rank_exact_interval_noiseless(
    hankel_matrix: FloatArray,
    max_prefix_length: int,
    max_suffix_length: int,
    *,
    alphabet_size: int = 2,
    target_epsilon: float = 0.0,
    prec: int = 32,
) -> ExactIntervalSpectralRankReport:
    """Exact Decimal interval upgrade of Theorem 4 (noiseless): ZERO heuristic SVD guard."""
    if target_epsilon < 0.0 or not isfinite(target_epsilon):
        raise ValueError("target_epsilon must be finite and non-negative")
    if max_prefix_length < 0 or max_suffix_length < 0 or alphabet_size < 1:
        raise ValueError("invalid length or alphabet_size")
    h = np.asarray(hankel_matrix, dtype=float)
    if h.ndim != 2 or not np.all(np.isfinite(h)):
        raise ValueError("hankel_matrix must be a finite 2D array")
    m, n = h.shape
    exp_m = _expected_word_count(max_prefix_length, alphabet_size)
    exp_n = _expected_word_count(max_suffix_length, alphabet_size)
    if (m, n) != (exp_m, exp_n):
        raise ValueError(f"hankel_matrix shape {(m, n)} != expected {(exp_m, exp_n)}")

    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)
    svd_cert = certify_singular_values_exact_interval(h, prec=prec)

    eps_d = Decimal.from_float(float(target_epsilon))
    rt_mn_hi = Interval.exact(m * n).sqrt(prec).hi
    eps_pad_hi = c_ctx.multiply(rt_mn_hi, eps_d)

    # Certified count: exact Decimal comparison certified_lower_bound(sigma_r) > eps_pad_hi!
    # Note: certified_lower_bound already subtracted eta_svd_cert!
    lb = sum(
        1 for s_lo_str in svd_cert.certified_lower_bounds_decimal if Decimal(s_lo_str) > eps_pad_hi
    )
    total_thresh_hi = (
        c_ctx.add(eps_pad_hi, Decimal(svd_cert.eta_svd_cert_decimal))
        if Decimal(svd_cert.eta_svd_cert_decimal).is_finite()
        else Decimal("Infinity")
    )

    max_len = int(max_prefix_length + max_suffix_length)
    unary_ceil = max_len + 1
    unique_count = _expected_word_count(max_len, alphabet_size)

    return ExactIntervalSpectralRankReport(
        max_prefix_length=int(max_prefix_length),
        max_suffix_length=int(max_suffix_length),
        max_word_length=max_len,
        unary_shift_register_ceiling=unary_ceil,
        hankel_shape=(m, n),
        unique_word_count=unique_count,
        total_shots=None,
        alpha=None,
        target_epsilon=float(target_epsilon),
        hoeffding_operator_radius_decimal="0",
        epsilon_operator_padding_decimal=str(eps_pad_hi),
        svd_certified_perturbation_decimal=svd_cert.eta_svd_cert_decimal,
        total_threshold_decimal=str(total_thresh_hi),
        certified_classical_state_lower_bound=int(lb),
        breaks_unary_ceiling=int(lb) > unary_ceil,
        svd_certificate=svd_cert,
        decimal_precision=int(prec),
    )


def certify_unconditional_hankel_rank_exact_interval_finite_shot(
    dataset: ShotDataset,
    max_prefix_length: int,
    max_suffix_length: int,
    *,
    target_epsilon: float = 0.0,
    alpha: float = 0.01,
    prec: int = 32,
) -> ExactIntervalSpectralRankReport:
    """Exact Decimal interval upgrade of Theorem 4 (finite-shot): exact SVD + exact Hoeffding!

    Computes BOTH:
      1. Exact outward-rounded Decimal Hankel Matrix Hoeffding radius
             eps_H(alpha) = sqrt(0.5 * sigma_H^2 * ln((m + n) / alpha)),
         where sigma_H^2 = max(max_u sum_v 1/M_{uv}, max_v sum_u 1/M_{uv}),
         plus exact Decimal entry-rounding padding for empirical rates S_w / M_w!
      2. Exact outward-rounded Decimal Weyl--Polar--Frobenius SVD lower bounds on H_hat.
    """
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must lie in (0, 1)")
    if target_epsilon < 0.0 or not isfinite(target_epsilon):
        raise ValueError("target_epsilon must be finite and non-negative")

    prefixes = tuple(words_upto(dataset.alphabet, int(max_prefix_length)))
    suffixes = tuple(words_upto(dataset.alphabet, int(max_suffix_length)))
    unique_words = sorted(
        {u + v for u in prefixes for v in suffixes},
        key=lambda w: (len(w), w),
    )
    dataset.require_words(unique_words)

    m, n = len(prefixes), len(suffixes)
    h_hat = np.array(
        [[dataset.empirical_rate(u + v) for v in suffixes] for u in prefixes],
        dtype=float,
    )

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)

    # Exact Decimal Frobenius distance between float64 h_hat and true rational S_{uv}/M_{uv}!
    # (Eliminates even the 1-ULP rounding of empirical_rate(w) = successes[w] / trials[w]!)
    rate_err_sq_hi = _ZERO
    for i, u in enumerate(prefixes):
        for j, v in enumerate(suffixes):
            w = u + v
            s_iv = Interval.exact(dataset.successes[w]).div(Interval.exact(dataset.trials[w]), prec)
            h_ij = Decimal.from_float(float(h_hat[i, j]))
            d_lo = f_ctx.subtract(h_ij, s_iv.hi)
            d_hi = c_ctx.subtract(h_ij, s_iv.lo)
            mag = max(d_lo.copy_abs(), d_hi.copy_abs())
            rate_err_sq_hi = c_ctx.add(rate_err_sq_hi, c_ctx.multiply(mag, mag))
    rate_frob_hi = Interval(_ZERO, rate_err_sq_hi).sqrt(prec).hi

    # Exact Decimal Hankel Matrix Hoeffding variance proxy sigma_H^2
    row_max_hi = _ZERO
    for u in prefixes:
        s_row = _ZERO
        for v in suffixes:
            s_row = c_ctx.add(s_row, c_ctx.divide(_ONE, Decimal(dataset.trials[u + v])))
        if s_row > row_max_hi:
            row_max_hi = s_row
    col_max_hi = _ZERO
    for v in suffixes:
        s_col = _ZERO
        for u in prefixes:
            s_col = c_ctx.add(s_col, c_ctx.divide(_ONE, Decimal(dataset.trials[u + v])))
        if s_col > col_max_hi:
            col_max_hi = s_col
    sigma2_hi = max(row_max_hi, col_max_hi)

    alpha_iv = Interval.from_float(float(alpha))
    ratio_iv = Interval.exact(m + n).div(alpha_iv, prec)
    ln_iv = log_interval(ratio_iv, prec)
    hoeff_sq_hi = c_ctx.divide(c_ctx.multiply(sigma2_hi, ln_iv.hi), _TWO)
    eps_h_hi = Interval(_ZERO, hoeff_sq_hi).sqrt(prec).hi

    eps_d = Decimal.from_float(float(target_epsilon))
    rt_mn_hi = Interval.exact(m * n).sqrt(prec).hi
    eps_pad_hi = c_ctx.multiply(rt_mn_hi, eps_d)

    # Certified singular values of h_hat
    svd_cert = certify_singular_values_exact_interval(h_hat, prec=prec)
    stat_plus_eps_hi = c_ctx.add(c_ctx.add(eps_h_hi, eps_pad_hi), rate_frob_hi)

    lb = sum(
        1 for s_lo_str in svd_cert.certified_lower_bounds_decimal if Decimal(s_lo_str) > stat_plus_eps_hi
    )
    total_thresh_hi = (
        c_ctx.add(stat_plus_eps_hi, Decimal(svd_cert.eta_svd_cert_decimal))
        if Decimal(svd_cert.eta_svd_cert_decimal).is_finite()
        else Decimal("Infinity")
    )

    max_len = int(max_prefix_length + max_suffix_length)
    unary_ceil = max_len + 1
    total_shots = int(sum(dataset.trials[w] for w in unique_words))

    return ExactIntervalSpectralRankReport(
        max_prefix_length=int(max_prefix_length),
        max_suffix_length=int(max_suffix_length),
        max_word_length=max_len,
        unary_shift_register_ceiling=unary_ceil,
        hankel_shape=(m, n),
        unique_word_count=len(unique_words),
        total_shots=total_shots,
        alpha=float(alpha),
        target_epsilon=float(target_epsilon),
        hoeffding_operator_radius_decimal=str(eps_h_hi),
        epsilon_operator_padding_decimal=str(eps_pad_hi),
        svd_certified_perturbation_decimal=svd_cert.eta_svd_cert_decimal,
        total_threshold_decimal=str(total_thresh_hi),
        certified_classical_state_lower_bound=int(lb),
        breaks_unary_ceiling=int(lb) > unary_ceil,
        svd_certificate=svd_cert,
        decimal_precision=int(prec),
    )
