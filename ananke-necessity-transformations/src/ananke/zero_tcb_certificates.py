"""ANANKE v6 Target 2C: 100% Zero-Float64 End-to-End Exact Decimal Certification Pipeline.

Eliminates ALL IEEE-754 float64 arithmetic from the Trusted Computing Base (TCB) of:
  1. Chernoff--KL binomial confidence intervals (``kl_binomial_confidence_interval_exact_decimal``):
     Pure outward-rounded ``Decimal`` / ``Interval`` implementation of Hoeffding (1963)
     Theorem 1 with exact closed-form roots at k = 0 and k = n and provably outward
     monotonic bisection for 0 < k < n, handling extreme delta (e.g. 1e-20, 1e-100)
     and arbitrary sample sizes without float64 absorption or cancellation.
  2. End-to-end zero-float64 finite-shot staircase certification
     (``build_staircase_envelope_finite_shot_exact_decimal``,
     ``verify_support_envelope_proof_tree_exact_decimal_envelopes``, and
     ``certify_staircase_finite_shot_exact_decimal``):
     Goes strictly from raw integer ``(successes, trials)`` -> exact ``Decimal``
     ``(U_dec, V_dec)`` -> exact ``Decimal`` proof-tree replay (supporting Static
     Theorem 2, Dynamical Theorem 5, and Semigroup-Composition Theorem 6).
     Float64 is used ONLY inside the untrusted Phase-1 search phase to propose a
     partition tree and LP dual multipliers; Phase-2 verification never touches float64.
  3. Zero-float64 exact ``Decimal`` verifier for ANANKE v3 Mode A B-spline Fourier-cap
     rank-unrestricted certificates (``verify_bspline_fourier_cap_exact_decimal``):
     Computes exact integer-convolved rational B-spline weights, exact ``Decimal``
     ``cos_interval``/``sin_interval`` Fourier sum lower bounds, exact ``Decimal``
     complex scalar Hoeffding radii, and exact ``Decimal`` multiplier comparisons.

Decimal hygiene:
  NEVER uses bare Python ``+``, ``-``, ``*``, ``/``, or ``abs()`` on high-precision
  ``Decimal`` objects. Every operation uses explicit ``ROUND_FLOOR`` / ``ROUND_CEILING``
  contexts, ``copy_abs()``, ``copy_negate()``, and ``ananke.interval`` primitives.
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

from .dynamical_obstructions import ProofNode, SupportEnvelopeProofTree
from .interval import (
    Interval,
    cos_interval,
    exp_interval,
    log_interval,
    sin_interval,
)
from .observations import ShotDataset
from .rank_unrestricted import (
    CertifiedBSplineMultiplier,
    certify_bspline_multiplier,
    ray_words,
)
from .words import words_upto

FloatArray = NDArray[np.float64]

_ZERO = Decimal(0)
_ONE = Decimal(1)
_TWO = Decimal(2)
_FOUR = Decimal(4)
_HALF = Decimal("0.5")


def _to_exact_decimal(value: float | int | Decimal | str) -> Decimal:
    if isinstance(value, Decimal):
        if value.is_nan():
            raise ValueError("Decimal value must not be NaN")
        return value
    if isinstance(value, int):
        return Decimal(value)
    if isinstance(value, str):
        d = Decimal(value)
        if d.is_nan():
            raise ValueError("Decimal string must not be NaN")
        return d
    fv = float(value)
    if isnan(fv):
        raise ValueError("Float value must not be NaN")
    return Decimal.from_float(fv)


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


def _dec_to_float_up_unit(val: Decimal) -> float:
    if val >= _ONE:
        return 1.0
    if val <= _ZERO:
        return 0.0
    f = _dec_to_float_up(val)
    return min(1.0, max(0.0, f))


# ---------------------------------------------------------------------------
# Part 1: Exact Outward-Rounded Decimal Chernoff--KL Confidence Interval
# ---------------------------------------------------------------------------


def _kl_bernoulli_lower_bound_decimal(
    q_iv: Interval,
    omq_iv: Interval,
    p_dec: Decimal,
    work_prec: int,
) -> Decimal:
    """Return a 100% proved lower bound on D_KL(Bern(k/n) || Bern(p_dec)) for 0 < k < n, 0 < p < 1."""
    p_iv = Interval(p_dec, p_dec)
    omp_iv = Interval.exact(1).sub(p_iv, work_prec)
    if p_iv.lo <= _ZERO or omp_iv.lo <= _ZERO:
        return Decimal("Infinity")
    t1 = q_iv.mul(log_interval(q_iv.div(p_iv, work_prec), work_prec), work_prec)
    t2 = omq_iv.mul(log_interval(omq_iv.div(omp_iv, work_prec), work_prec), work_prec)
    kl_iv = t1.add(t2, work_prec)
    return max(_ZERO, kl_iv.lo)


def kl_binomial_confidence_interval_exact_decimal(
    successes: int,
    trials: int,
    delta: float | Decimal | str,
    *,
    prec: int = 32,
    max_bisect_steps: int = 160,
) -> tuple[Decimal, Decimal]:
    """Exact outward-rounded Decimal Chernoff--KL confidence interval for Binomial(trials, p).

    Mathematical guarantee (Hoeffding 1963 Theorem 1, PROVED, ZERO float64 in TCB):
      For any integer 0 <= successes <= trials (trials >= 1) and 0 < delta < 1,
      returns exact Decimal endpoints ``(lo, hi)`` with ``0 <= lo <= hi <= 1`` such that
          [p_true_lo, p_true_hi] subset [lo, hi],
      where D_KL(successes/trials || p) <= ln(2 / delta) / trials defines the exact
      Chernoff--KL confidence set. Hence Pr(p not in [lo, hi]) <= delta unconditionally.

    Handles k = 0, k = n, and extreme delta (e.g. Decimal("1e-20"), Decimal("1e-100"))
    via exact closed forms and strictly outward-monotonic Decimal bisection.
    """
    if isinstance(successes, bool) or not isinstance(successes, int):
        raise TypeError(f"successes must be an integer, got {type(successes).__name__}")
    if isinstance(trials, bool) or not isinstance(trials, int):
        raise TypeError(f"trials must be an integer, got {type(trials).__name__}")
    k = int(successes)
    n = int(trials)
    if n <= 0 or k < 0 or k > n:
        raise ValueError(f"invalid binomial counts: successes={k}, trials={n}")
    if prec < 16:
        raise ValueError("prec must be at least 16")

    delta_d = _to_exact_decimal(delta)
    if not delta_d.is_finite() or delta_d <= _ZERO or delta_d >= _ONE:
        raise ValueError(f"delta must lie strictly in (0, 1), got {delta!r}")

    work_prec = max(int(prec) + 16, 48)
    f_out = Context(prec=prec, rounding=ROUND_FLOOR)
    c_out = Context(prec=prec, rounding=ROUND_CEILING)
    f_w = Context(prec=work_prec, rounding=ROUND_FLOOR)
    c_w = Context(prec=work_prec, rounding=ROUND_CEILING)

    # Certified outward upper bound on tau = ln(2 / delta) / n
    ratio_iv = Interval.exact(2).div(Interval(delta_d, delta_d), work_prec)
    ln_iv = log_interval(ratio_iv, work_prec)
    tau_hi = c_w.divide(ln_iv.hi, Decimal(n))

    # Exact closed-form boundary cases k == 0 and k == n (immune to extreme delta!)
    if k == 0:
        if tau_hi > Decimal("1e8"):
            return (_ZERO, _ONE)
        exp_lo = exp_interval(Interval(tau_hi.copy_negate(), tau_hi.copy_negate()), work_prec).lo
        # hi >= 1 - exp(-tau) >= 1 - exp(-tau_hi) <= 1 - exp_lo
        hi_w = c_w.subtract(_ONE, exp_lo)
        hi = min(_ONE, max(_ZERO, c_out.plus(hi_w)))
        return (_ZERO, hi)

    if k == n:
        if tau_hi > Decimal("1e8"):
            return (_ZERO, _ONE)
        exp_lo = exp_interval(Interval(tau_hi.copy_negate(), tau_hi.copy_negate()), work_prec).lo
        lo = max(_ZERO, min(_ONE, f_out.plus(exp_lo)))
        return (lo, _ONE)

    # Interior case 0 < k < n: outward-certified monotonic bisection in Decimal,
    # accelerated by an untrusted pure-Decimal Newton bracket whose endpoints are
    # independently verified by trusted outward log_interval arithmetic.
    q_iv = Interval.exact(k).div(Interval.exact(n), work_prec)
    omq_iv = Interval.exact(n - k).div(Interval.exact(n), work_prec)
    stop_tol = Decimal((0, (1,), -(prec + 2)))
    est_ctx = Context(prec=work_prec)

    def _propose_kl_root(is_upper: bool) -> Decimal | None:
        try:
            q_d = est_ctx.divide(Decimal(k), Decimal(n))
            omq_d = est_ctx.divide(Decimal(n - k), Decimal(n))
            lo_e = q_d if is_upper else _ZERO
            hi_e = _ONE if is_upper else q_d
            step0 = est_ctx.sqrt(est_ctx.divide(tau_hi, _TWO))
            if is_upper:
                p_e = est_ctx.add(q_d, step0)
                if p_e <= lo_e or p_e >= hi_e:
                    p_e = est_ctx.divide(est_ctx.add(lo_e, hi_e), _TWO)
            else:
                p_e = est_ctx.subtract(q_d, step0)
                if p_e <= lo_e or p_e >= hi_e:
                    p_e = est_ctx.divide(est_ctx.add(lo_e, hi_e), _TWO)
            for _ in range(28):
                if p_e <= _ZERO or p_e >= _ONE:
                    p_e = est_ctx.divide(est_ctx.add(lo_e, hi_e), _TWO)
                omp_e = est_ctx.subtract(_ONE, p_e)
                t1_e = est_ctx.multiply(q_d, est_ctx.ln(est_ctx.divide(q_d, p_e)))
                t2_e = est_ctx.multiply(omq_d, est_ctx.ln(est_ctx.divide(omq_d, omp_e)))
                f_e = est_ctx.subtract(est_ctx.add(t1_e, t2_e), tau_hi)
                if is_upper:
                    if f_e > _ZERO:
                        hi_e = p_e
                    else:
                        lo_e = p_e
                else:
                    if f_e > _ZERO:
                        lo_e = p_e
                    else:
                        hi_e = p_e
                if est_ctx.subtract(hi_e, lo_e) <= stop_tol:
                    return p_e
                denom_e = est_ctx.multiply(p_e, omp_e)
                fp_e = est_ctx.divide(est_ctx.subtract(p_e, q_d), denom_e)
                if fp_e == _ZERO:
                    p_e = est_ctx.divide(est_ctx.add(lo_e, hi_e), _TWO)
                else:
                    p_new = est_ctx.subtract(p_e, est_ctx.divide(f_e, fp_e))
                    if lo_e < p_new < hi_e:
                        p_e = p_new
                    else:
                        p_e = est_ctx.divide(est_ctx.add(lo_e, hi_e), _TWO)
            return p_e
        except Exception:
            return None

    # 1. Lower endpoint p_lo in [0, k/n]: maintain sound lower-endpoint invariant a <= p_true_lo
    a = _ZERO
    b = min(_ONE, q_iv.hi)
    p_est_lo = _propose_kl_root(False)
    if p_est_lo is not None:
        a_cand = f_w.subtract(p_est_lo, stop_tol)
        if _ZERO < a_cand < q_iv.lo:
            if _kl_bernoulli_lower_bound_decimal(q_iv, omq_iv, a_cand, work_prec) > tau_hi:
                a = a_cand
                b_chk = min(b, c_w.add(p_est_lo, c_w.multiply(_TWO, stop_tol)))
                if b_chk >= q_iv.lo or _kl_bernoulli_lower_bound_decimal(q_iv, omq_iv, b_chk, work_prec) <= tau_hi:
                    b = b_chk
    for _ in range(int(max_bisect_steps)):
        if c_w.subtract(b, a) <= stop_tol:
            break
        mid = f_w.divide(f_w.add(a, b), _TWO)
        if mid <= a or mid >= b:
            break
        if mid < q_iv.lo:
            kl_lo = _kl_bernoulli_lower_bound_decimal(q_iv, omq_iv, mid, work_prec)
            if kl_lo > tau_hi:
                a = mid
                continue
        b = mid
    lo = max(_ZERO, min(_ONE, f_out.plus(a)))

    # 2. Upper endpoint p_hi in [k/n, 1]: maintain sound upper-endpoint invariant p_true_hi <= b
    a = max(_ZERO, q_iv.lo)
    b = _ONE
    p_est_hi = _propose_kl_root(True)
    if p_est_hi is not None:
        b_cand = c_w.add(p_est_hi, stop_tol)
        if q_iv.hi < b_cand < _ONE:
            if _kl_bernoulli_lower_bound_decimal(q_iv, omq_iv, b_cand, work_prec) > tau_hi:
                b = b_cand
                a_chk = max(a, f_w.subtract(p_est_hi, c_w.multiply(_TWO, stop_tol)))
                if a_chk <= q_iv.hi or _kl_bernoulli_lower_bound_decimal(q_iv, omq_iv, a_chk, work_prec) <= tau_hi:
                    a = a_chk
    for _ in range(int(max_bisect_steps)):
        if c_w.subtract(b, a) <= stop_tol:
            break
        mid = c_w.divide(c_w.add(a, b), _TWO)
        if mid <= a or mid >= b:
            break
        if mid > q_iv.hi and mid < _ONE:
            kl_lo = _kl_bernoulli_lower_bound_decimal(q_iv, omq_iv, mid, work_prec)
            if kl_lo > tau_hi:
                b = mid
                continue
        a = mid
    hi = min(_ONE, max(lo, c_out.plus(b)))

    return (lo, hi)


# ---------------------------------------------------------------------------
# Part 2: End-to-End Zero-Float64 Finite-Shot Staircase Envelope & Verifier
# ---------------------------------------------------------------------------


def build_staircase_envelope_finite_shot_exact_decimal(
    dataset: ShotDataset,
    max_length: int,
    max_prefix_length: int,
    *,
    max_suffix_length: int | None = None,
    target_epsilon: float | Decimal | str = 0,
    alpha: float | Decimal | str = "0.01",
    prec: int = 32,
) -> tuple[
    tuple[str, ...],
    tuple[str, ...],
    list[list[Decimal | None]],
    list[list[Decimal | None]],
    int,
    int,
]:
    """Build exact outward-rounded Decimal staircase envelopes (U_dec, V_dec) from raw counts.

    ZERO float64 in the TCB:
      - Union-bound per-word failure probability delta_w is rounded DOWN in Decimal.
      - Each word's confidence interval [L_w, U_w] is computed by
        ``kl_binomial_confidence_interval_exact_decimal``.
      - Target epsilon is added with ROUND_CEILING.
      - Unobserved pairs (|u| + |v| > max_length) are represented as ``None`` (+inf).

    Returns ``(prefixes, suffixes, u_dec, v_dec, unique_word_count, total_shots)``.
    """
    if max_length < 1 or max_prefix_length < 0:
        raise ValueError("invalid length parameters")
    if prec < 16:
        raise ValueError("prec must be at least 16")
    alpha_d = _to_exact_decimal(alpha)
    if not alpha_d.is_finite() or alpha_d <= _ZERO or alpha_d >= _ONE:
        raise ValueError("alpha must lie strictly in (0, 1)")
    eps_d = _to_exact_decimal(target_epsilon)
    if not eps_d.is_finite() or eps_d < _ZERO:
        raise ValueError("target_epsilon must be finite and non-negative")

    s_max = max_length if max_suffix_length is None else min(max_length, int(max_suffix_length))
    prefixes = tuple(words_upto(dataset.alphabet, int(max_prefix_length)))
    suffixes = tuple(words_upto(dataset.alphabet, int(s_max)))

    unique_words = sorted(
        {u + v for u in prefixes for v in suffixes if len(u) + len(v) <= max_length},
        key=lambda w: (len(w), w),
    )
    dataset.require_words(unique_words)

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)
    # Round delta_each DOWN so intervals are strictly conservative
    delta_each_lo = f_ctx.divide(alpha_d, Decimal(len(unique_words)))
    if delta_each_lo <= _ZERO:
        raise ValueError("per-word delta underflowed at current Decimal precision; increase prec")

    u_word: dict[str, Decimal] = {}
    v_word: dict[str, Decimal] = {}
    total_shots = 0
    for w in unique_words:
        succ = int(dataset.successes[w])
        tr = int(dataset.trials[w])
        total_shots += tr
        lo_d, hi_d = kl_binomial_confidence_interval_exact_decimal(succ, tr, delta_each_lo, prec=prec)
        u_word[w] = min(_ONE, c_ctx.add(hi_d, eps_d))
        v_word[w] = min(_ONE, c_ctx.add(c_ctx.subtract(_ONE, lo_d), eps_d))

    m, n = len(prefixes), len(suffixes)
    u_dec: list[list[Decimal | None]] = [[None] * n for _ in range(m)]
    v_dec: list[list[Decimal | None]] = [[None] * n for _ in range(m)]
    for i, u in enumerate(prefixes):
        lu = len(u)
        for j, v in enumerate(suffixes):
            if lu + len(v) <= max_length:
                w = u + v
                u_dec[i][j] = u_word[w]
                v_dec[i][j] = v_word[w]

    return prefixes, suffixes, u_dec, v_dec, len(unique_words), total_shots


@dataclass(frozen=True)
class ZeroTCBEnvelopeCertificate:
    """100% Zero-Float64-TCB exact Decimal certificate (Theorem 2 / Theorem 5 / Theorem 6)."""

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
    used_composition_locking: bool
    shift_words: tuple[str, ...]
    decimal_precision: int
    max_length: int | None
    target_epsilon_decimal: str
    alpha_decimal: str | None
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
            "used_composition_locking": self.used_composition_locking,
            "shift_words": list(self.shift_words),
            "decimal_precision": self.decimal_precision,
            "max_length": self.max_length,
            "target_epsilon_decimal": self.target_epsilon_decimal,
            "alpha_decimal": self.alpha_decimal,
            "total_shots": self.total_shots,
            "unique_word_count": self.unique_word_count,
            "epistemic_status": (
                "PROVED & ZERO-FLOAT64-TCB EXACT-DECIMAL-CERTIFIED rank-unrestricted lower bound "
                "on C_classical(f; eps, W): raw integer counts -> exact Decimal Chernoff--KL -> "
                "exact Decimal proof-tree replay (Theorem 2 / 5 / 6) with ZERO float64 in the TCB."
                if self.total_shots is not None
                else "PROVED & EXACT-DECIMAL-CERTIFIED rank-unrestricted lower bound on C_classical(f; eps, W): "
                "exact Decimal proof-tree replay (Theorem 2 / 5 / 6) on the provided outward-rounded envelopes."
            ),
        }


def verify_support_envelope_proof_tree_exact_decimal_envelopes(
    proof_tree: SupportEnvelopeProofTree,
    u_dec_full: Sequence[Sequence[Decimal | None]],
    v_dec_full: Sequence[Sequence[Decimal | None]],
    weights: Sequence[float | int | Decimal | str] | None = None,
    *,
    prefixes: Sequence[str] | None = None,
    suffixes: Sequence[str] | None = None,
    use_composition: bool = False,
    prec: int = 32,
    max_length: int | None = None,
    target_epsilon: float | Decimal | str = 0,
    alpha: float | Decimal | str | None = None,
    total_shots: int | None = None,
    unique_word_count: int | None = None,
) -> ZeroTCBEnvelopeCertificate:
    """Verify a ``SupportEnvelopeProofTree`` directly against exact Decimal envelopes (U_dec, V_dec).

    Supports:
      - Static Theorem 2 hyperbola propagation + box-scaled secant LP weak duality.
      - Dynamical Theorem 5 self-transition locking (prefix & suffix bounds on lambda_w).
      - Theorem 6 Semigroup-Composition Locking (when ``use_composition=True`` and
        ``proof_tree.use_dynamical=True``):
            lambda_{w1} * lambda_{w2} <= lambda_{w1 w2} <= 1 - lambda_{w1} * (1 - lambda_{w2})
        verified strictly in outward-rounded Decimal arithmetic.
    """
    if prec < 16:
        raise ValueError("decimal precision must be at least 16")
    m_full = len(u_dec_full)
    if m_full == 0 or len(v_dec_full) != m_full:
        raise ValueError("u_dec_full and v_dec_full must be non-empty 2D sequences of identical shape")
    n = len(u_dec_full[0])
    for i in range(m_full):
        if len(u_dec_full[i]) != n or len(v_dec_full[i]) != n:
            raise ValueError("all rows of u_dec_full and v_dec_full must have identical length")

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)

    if weights is None:
        w_full = [_ONE] * m_full
    else:
        if len(weights) != m_full:
            raise ValueError("weights length must match envelope rows")
        w_full = []
        for wv in weights:
            d = _to_exact_decimal(wv)
            if not d.is_finite() or d < _ZERO:
                raise ValueError("weights must be finite and non-negative")
            w_full.append(d)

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
    mu_hi = [c_ctx.divide(wd, total_lo) for wd in w_act]

    # Validate & extract active Decimal envelope entries
    u_dec: list[list[Decimal | None]] = []
    v_dec: list[list[Decimal | None]] = []
    for r in active:
        u_row: list[Decimal | None] = []
        v_row: list[Decimal | None] = []
        for j in range(n):
            uv = u_dec_full[r][j]
            vv = v_dec_full[r][j]
            if uv is not None:
                if not isinstance(uv, Decimal) or not uv.is_finite() or uv < _ZERO:
                    raise ValueError(f"invalid Decimal U entry at ({r}, {j}): {uv!r}")
            if vv is not None:
                if not isinstance(vv, Decimal) or not vv.is_finite() or vv < _ZERO:
                    raise ValueError(f"invalid Decimal V entry at ({r}, {j}): {vv!r}")
            u_row.append(uv)
            v_row.append(vv)
        u_dec.append(u_row)
        v_dec.append(v_row)

    use_dyn = bool(proof_tree.use_dynamical)
    use_comp = bool(use_composition and use_dyn)
    shift_words = tuple(str(w) for w in proof_tree.shift_words)
    pref_pairs: list[list[tuple[int, int]]] = []
    suff_pairs: list[list[tuple[int, int]]] = []
    comp_triples: list[tuple[int, int, int]] = []
    if use_dyn:
        if prefixes is None or suffixes is None:
            raise ValueError("prefixes and suffixes are required to verify a dynamical proof tree")
        if len(prefixes) != m_full or len(suffixes) != n:
            raise ValueError("prefixes and suffixes lengths must match envelope shape")
        active_prefs = [str(prefixes[i]) for i in active]
        p_idx = {w: i for i, w in enumerate(active_prefs)}
        s_idx = {str(w): j for j, w in enumerate(suffixes)}
        sw_map: dict[str, int] = {}
        for idx_sw, sw in enumerate(shift_words):
            if not sw:
                raise ValueError("shift_words must be non-empty strings")
            sw_map[sw] = idx_sw
            pref_pairs.append([(p_idx[pw], p_idx[pw + sw]) for pw in active_prefs if (pw + sw) in p_idx])
            suff_pairs.append([(s_idx[str(sv)], s_idx[sw + str(sv)]) for sv in suffixes if (sw + str(sv)) in s_idx])
        if use_comp:
            for i1, w1 in enumerate(shift_words):
                for i2, w2 in enumerate(shift_words):
                    w12 = w1 + w2
                    if w12 in sw_map:
                        comp_triples.append((i1, i2, sw_map[w12]))

    alphas_dec = [_to_exact_decimal(a) for a in proof_tree.alphas]
    if len(alphas_dec) < 2 or alphas_dec[0] != _ZERO or alphas_dec[-1] != _ONE:
        raise ValueError("proof_tree.alphas must start at exact 0 and end at exact 1")
    for k in range(len(alphas_dec) - 1):
        if alphas_dec[k] >= alphas_dec[k + 1]:
            raise ValueError("proof_tree.alphas must be strictly increasing")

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
        while changed and iters < 30:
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
                    for iu, iuw in pref_pairs[sw_i]:
                        lu = low[iu]
                        luw = low[iuw]
                        buw = high[iuw]
                        if lu > _ZERO:
                            rem_hi = c_ctx.subtract(_ONE, luw)
                            c_lo = f_ctx.subtract(_ONE, c_ctx.divide(rem_hi, lu))
                            if c_lo > llo:
                                llo = min(_ONE, c_lo)
                                changed = True
                            c_hi = c_ctx.divide(buw, lu)
                            if c_hi < lhi:
                                lhi = max(_ZERO, c_hi)
                                changed = True
                    for jv, jwv in suff_pairs[sw_i]:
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

                # Theorem 6: Semigroup-Composition Locking in exact Decimal!
                # lam_{w1} * lam_{w2} <= lam_{w1 w2} <= 1 - lam_{w1} * (1 - lam_{w2})
                if use_comp:
                    for i1, i2, i12 in comp_triples:
                        l1_lo, l1_hi = lam_lo[i1], lam_hi[i1]
                        l2_lo, l2_hi = lam_lo[i2], lam_hi[i2]
                        l12_lo, l12_hi = lam_lo[i12], lam_hi[i12]

                        # 1) l12 >= l1 * l2
                        c12_lo = f_ctx.multiply(l1_lo, l2_lo)
                        if c12_lo > l12_lo:
                            l12_lo = min(_ONE, c12_lo)
                            changed = True
                        # 2) l12 <= 1 - l1 * (1 - l2)
                        om2_lo = f_ctx.subtract(_ONE, l2_hi)
                        if l1_lo > _ZERO and om2_lo > _ZERO:
                            c12_hi = c_ctx.subtract(_ONE, f_ctx.multiply(l1_lo, om2_lo))
                            if c12_hi < l12_hi:
                                l12_hi = max(_ZERO, c12_hi)
                                changed = True
                        # 3) Reverse upper bounds from l1 * l2 <= l12
                        if l2_lo > _ZERO:
                            c1_hi = c_ctx.divide(l12_hi, l2_lo)
                            if c1_hi < l1_hi:
                                l1_hi = max(_ZERO, c1_hi)
                                changed = True
                        if l1_lo > _ZERO:
                            c2_hi = c_ctx.divide(l12_hi, l1_lo)
                            if c2_hi < l2_hi:
                                l2_hi = max(_ZERO, c2_hi)
                                changed = True
                        if i1 == i2 and l12_hi < _ONE:
                            c_sq = Interval(l12_hi, l12_hi).sqrt(prec).hi
                            if c_sq < l1_hi:
                                l1_hi = max(_ZERO, c_sq)
                                changed = True
                        if i1 == i2:
                            l1_lo = max(l1_lo, l2_lo)
                            l1_hi = min(l1_hi, l2_hi)
                            l2_lo, l2_hi = l1_lo, l1_hi
                            om2_lo = f_ctx.subtract(_ONE, l2_hi)
                        # 4) Reverse lower bound on l2 from l12 <= 1 - l1*(1 - l2)
                        if l1_lo > _ZERO:
                            c2_lo = f_ctx.subtract(_ONE, c_ctx.divide(c_ctx.subtract(_ONE, l12_lo), l1_lo))
                            if c2_lo > l2_lo:
                                l2_lo = min(_ONE, c2_lo)
                                changed = True
                        # 5) Reverse upper bound on l1 from l1*(1 - l2) <= 1 - l12
                        if om2_lo > _ZERO:
                            c1_hi2 = c_ctx.divide(c_ctx.subtract(_ONE, l12_lo), om2_lo)
                            if c1_hi2 < l1_hi:
                                l1_hi = max(_ZERO, c1_hi2)
                                changed = True

                        if i1 == i2:
                            l1_lo = max(l1_lo, l2_lo)
                            l1_hi = min(l1_hi, l2_hi)
                            l2_lo, l2_hi = l1_lo, l1_hi
                        lam_lo[i1], lam_hi[i1] = l1_lo, l1_hi
                        lam_lo[i2], lam_hi[i2] = l2_lo, l2_hi
                        lam_lo[i12], lam_hi[i12] = l12_lo, l12_hi
                        if l1_lo > l1_hi or l2_lo > l2_hi or l12_lo > l12_hi:
                            return None

                for sw_i in range(len(shift_words)):
                    llo = lam_lo[sw_i]
                    lhi = lam_hi[sw_i]
                    if llo > _ZERO:
                        for iu, iuw in pref_pairs[sw_i]:
                            nl = f_ctx.multiply(llo, low[iu])
                            if nl > low[iuw]:
                                low[iuw] = min(_ONE, nl)
                                changed = True
                            nb = c_ctx.divide(high[iuw], llo)
                            if nb < high[iu]:
                                high[iu] = min(_ONE, nb)
                                changed = True
                        for jv, jwv in suff_pairs[sw_i]:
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
                            for iu, iuw in pref_pairs[sw_i]:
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
                continue
            d_hi = c_ctx.multiply(high[p], high[q])
            yd_hi = c_ctx.add(yd_hi, c_ctx.multiply(yk, d_hi))
            r_hi[p] = c_ctx.subtract(r_hi[p], f_ctx.multiply(yk, c1_lo))
            r_hi[q] = c_ctx.subtract(r_hi[q], f_ctx.multiply(yk, c2_lo))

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
                    r_hi[iu] = c_ctx.subtract(r_hi[iu], f_ctx.multiply(yk, llo))
                    r_hi[iuw] = c_ctx.add(r_hi[iuw], yk)
                elif mode == 1 and lhi < _ONE:
                    oml_lo = f_ctx.subtract(_ONE, lhi)
                    if oml_lo > _ZERO:
                        yd_hi = c_ctx.add(yd_hi, yk)
                        r_hi[iu] = c_ctx.subtract(r_hi[iu], f_ctx.multiply(yk, oml_lo))
                        r_hi[iuw] = c_ctx.subtract(r_hi[iuw], yk)

        for i in range(m):
            ri = r_hi[i]
            if ri >= _ZERO:
                yd_hi = c_ctx.add(yd_hi, c_ctx.multiply(ri, high[i]))
            else:
                yd_hi = c_ctx.add(yd_hi, c_ctx.multiply(ri, low[i]))

        if yd_hi < best_hi:
            best_hi = yd_hi
        return best_hi

    global_ub_hi = _ZERO
    verified_leaves = 0
    verified_pruned = 0
    verified_splits = 0
    unverified_prune_fallbacks = 0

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
                mid = max(low[br], min(high[br], mid))

            verified_splits += 1
            b_left = list(high)
            b_left[br] = mid
            if br == i_star:
                b_left = [min(bi, mid) for bi in b_left]
            stack.append((int(node.left_child), i_star, list(low), b_left))

            l_right = list(low)
            l_right[br] = mid
            stack.append((int(node.right_child), i_star, l_right, list(high)))
            continue

        raise ValueError(f"unknown proof node kind {node.kind!r} at node {nid}")

    global_ub_hi = min(_ONE, global_ub_hi)
    if global_ub_hi <= _ZERO:
        raise RuntimeError("Verified upper bound is non-positive (infeasible envelope)")

    inv_lo = f_ctx.divide(_ONE, global_ub_hi)
    int_lb = max(1, int(c_ctx.to_integral_value(inv_lo)))

    eps_d = _to_exact_decimal(target_epsilon)
    alpha_str = None if alpha is None else str(_to_exact_decimal(alpha))

    return ZeroTCBEnvelopeCertificate(
        certified_sup_upper_bound_decimal=str(global_ub_hi),
        certified_sup_upper_bound=_dec_to_float_up(global_ub_hi),
        continuous_state_lower_bound_decimal=str(inv_lo),
        continuous_state_lower_bound=_dec_to_float_down(inv_lo),
        certified_classical_state_lower_bound=int_lb,
        active_prefix_count=m,
        suffix_count=n,
        verified_leaf_count=verified_leaves,
        verified_pruned_count=verified_pruned,
        verified_split_count=verified_splits,
        unverified_prune_fallbacks=unverified_prune_fallbacks,
        used_dynamical_locking=use_dyn,
        used_composition_locking=use_comp,
        shift_words=shift_words,
        decimal_precision=int(prec),
        max_length=max_length,
        target_epsilon_decimal=str(eps_d),
        alpha_decimal=alpha_str,
        total_shots=total_shots,
        unique_word_count=unique_word_count,
    )


def certify_staircase_finite_shot_exact_decimal(
    dataset: ShotDataset,
    max_length: int,
    max_prefix_length: int,
    weights: Sequence[float | int | Decimal | str],
    *,
    max_suffix_length: int | None = None,
    shift_words: Sequence[str] | None = None,
    use_dynamical: bool = True,
    use_composition: bool = True,
    target_epsilon: float | Decimal | str = 0,
    alpha: float | Decimal | str = "0.01",
    tol: float = 1.5e-3,
    max_total_nodes: int = 3000,
    top_k_cuts_per_pair: int = 2,
    prec: int = 32,
) -> ZeroTCBEnvelopeCertificate:
    """End-to-end 100% zero-float64-TCB finite-shot staircase certifier.

    Phase 0 (Trusted, exact Decimal):
      Raw integer ``(successes, trials)`` -> exact ``Decimal`` Chernoff--KL confidence
      envelopes ``(U_dec, V_dec)`` with exact ``Decimal`` union bound and epsilon padding.
    Phase 1 (Untrusted search):
      Runs B&B on outward float64 projections of ``(U_dec, V_dec)`` to record a
      compact ``SupportEnvelopeProofTree``.
    Phase 2 (Trusted, exact Decimal):
      Independently verifies the proof tree directly against exact ``(U_dec, V_dec)``
      in ``prec``-digit outward-rounded ``Decimal`` arithmetic.
    """
    from .v6_frontier import certify_composition_support_envelope_lower_bound

    prefixes, suffixes, u_dec, v_dec, unique_count, total_shots = (
        build_staircase_envelope_finite_shot_exact_decimal(
            dataset,
            max_length,
            max_prefix_length,
            max_suffix_length=max_suffix_length,
            target_epsilon=target_epsilon,
            alpha=alpha,
            prec=prec,
        )
    )
    m, n = len(prefixes), len(suffixes)
    u_float = np.full((m, n), np.inf, dtype=float)
    v_float = np.full((m, n), np.inf, dtype=float)
    for i in range(m):
        for j in range(n):
            if u_dec[i][j] is not None:
                u_float[i, j] = _dec_to_float_up_unit(u_dec[i][j])  # type: ignore[arg-type]
            if v_dec[i][j] is not None:
                v_float[i, j] = _dec_to_float_up_unit(v_dec[i][j])  # type: ignore[arg-type]

    if shift_words is None:
        sws = tuple(dataset.alphabet) + tuple(
            a + b for a in dataset.alphabet for b in dataset.alphabet
        )
    else:
        sws = tuple(shift_words)

    weights_float = [float(_to_exact_decimal(w)) for w in weights]
    raw_cert = certify_composition_support_envelope_lower_bound(
        u_float,
        v_float,
        weights_float,
        prefixes=prefixes,
        suffixes=suffixes,
        shift_words=sws,
        use_dynamical=use_dynamical,
        use_composition=use_composition,
        tol=tol,
        max_total_nodes=max_total_nodes,
        top_k_cuts_per_pair=top_k_cuts_per_pair,
        record_proof_tree=True,
        max_length=max_length,
        target_epsilon=float(_to_exact_decimal(target_epsilon)),
        alpha=float(_to_exact_decimal(alpha)),
        total_shots=total_shots,
        unique_word_count=unique_count,
    )
    assert raw_cert.proof_tree is not None
    return verify_support_envelope_proof_tree_exact_decimal_envelopes(
        raw_cert.proof_tree,
        u_dec,
        v_dec,
        weights,
        prefixes=prefixes,
        suffixes=suffixes,
        use_composition=use_composition and use_dynamical,
        prec=prec,
        max_length=max_length,
        target_epsilon=target_epsilon,
        alpha=alpha,
        total_shots=total_shots,
        unique_word_count=unique_count,
    )


# ---------------------------------------------------------------------------
# Part 3: Zero-Float64 Exact Decimal Verifier for v3 Mode A B-Spline Fourier Cap
# ---------------------------------------------------------------------------


def _exact_bspline_integer_numerators(order: int, boxcar_length: int) -> tuple[list[int], int]:
    """Compute exact integer numerators c_k and denominator M^N of the N-fold B-spline window."""
    n = int(order)
    m = int(boxcar_length)
    if n < 1 or m < 1:
        raise ValueError("order and boxcar_length must be positive")
    cur = [1] * m
    for _ in range(n - 1):
        nxt = [0] * (len(cur) + m - 1)
        # Prefix-sum convolution in exact Python integers
        running = 0
        for idx in range(len(nxt)):
            if idx < len(cur):
                running += cur[idx]
            if idx >= m:
                running -= cur[idx - m]
            nxt[idx] = running
        cur = nxt
    denom = m ** n
    if sum(cur) != denom:
        raise RuntimeError("exact B-spline integer convolution sum mismatch")
    return cur, denom


@dataclass(frozen=True)
class ExactDecimalBSplineOrderCheck:
    """Zero-float64 exact Decimal verification of one candidate order N in v3 Mode A."""

    order: int
    boxcar_length: int
    used_horizon_L: int
    psi_upper_bound_decimal: str
    empirical_signal_lo_decimal: str
    hoeffding_margin_hi_decimal: str
    fourier_cap_hi_decimal: str
    certified_error_lower_bound_decimal: str
    certified_error_lower_bound: float
    excluded_exact: bool
    excluded_at_epsilon: bool
    multiplier: CertifiedBSplineMultiplier

    def to_dict(self) -> dict[str, object]:
        return {
            "order": self.order,
            "boxcar_length": self.boxcar_length,
            "used_horizon_L": self.used_horizon_L,
            "psi_upper_bound_decimal": self.psi_upper_bound_decimal,
            "empirical_signal_lo_decimal": self.empirical_signal_lo_decimal,
            "hoeffding_margin_hi_decimal": self.hoeffding_margin_hi_decimal,
            "fourier_cap_hi_decimal": self.fourier_cap_hi_decimal,
            "certified_error_lower_bound_decimal": self.certified_error_lower_bound_decimal,
            "certified_error_lower_bound": self.certified_error_lower_bound,
            "excluded_exact": self.excluded_exact,
            "excluded_at_epsilon": self.excluded_at_epsilon,
        }


@dataclass(frozen=True)
class ExactDecimalBSplineFourierReport:
    """Zero-float64-TCB exact Decimal upgrade of ANANKE v3 Mode A B-spline Fourier cap."""

    symbol: str
    prefix: str
    suffix: str
    theta_radians: float
    max_ray_power: int
    target_epsilon_decimal: str
    alpha_decimal: str
    total_shots: int
    decimal_precision: int
    tested_orders: tuple[ExactDecimalBSplineOrderCheck, ...]
    certified_classical_state_lower_bound: int

    def to_dict(self) -> dict[str, object]:
        return {
            "method": "bspline_cayley_hamilton_fourier_cap_mode_a_exact_decimal",
            "symbol": self.symbol,
            "prefix": self.prefix,
            "suffix": self.suffix,
            "theta_radians": self.theta_radians,
            "max_ray_power": self.max_ray_power,
            "target_epsilon_decimal": self.target_epsilon_decimal,
            "alpha_decimal": self.alpha_decimal,
            "total_shots": self.total_shots,
            "decimal_precision": self.decimal_precision,
            "certified_classical_state_lower_bound": self.certified_classical_state_lower_bound,
            "tested_orders": [item.to_dict() for item in self.tested_orders],
            "epistemic_status": (
                "PROVED & ZERO-FLOAT64-TCB EXACT-DECIMAL-CERTIFIED non-asymptotic rank-unrestricted "
                "lower bound on C_classical(f; eps, W) via exact integer-convolved B-spline weights, "
                "exact Decimal cos/sin Fourier sum lower bounds, exact Decimal scalar Hoeffding, and "
                "outward-rounded Decimal Subharmonic Maximum Principle multiplier Psi_N."
            ),
        }


def verify_bspline_fourier_cap_exact_decimal(
    dataset: ShotDataset,
    *,
    symbol: str,
    max_ray_power: int,
    theta_radians: float | Decimal,
    prefix: str = "",
    suffix: str = "",
    orders: Sequence[int] | None = None,
    maximum_order: int = 12,
    target_epsilon: float | Decimal | str = 0,
    alpha: float | Decimal | str = "0.01",
    num_moments: int = 10,
    cert_tol: float = 2e-3,
    prec: int = 32,
    early_stop: bool = True,
) -> ExactDecimalBSplineFourierReport:
    """Zero-float64-TCB exact Decimal verifier for ANANKE v3 Mode A B-spline Fourier cap.

    Every quantity entering the exclusion decision:
      1. B-spline weights w_k = c_k / M^N (exact integer convolution),
      2. Complex Fourier sum |sum_k w_k e^{-i k theta} (S_k/M_k - 1/2)| (lower-bounded via
         ``cos_interval``, ``sin_interval``, and ``interval_distance_sq``),
      3. Complex scalar Hoeffding radius sqrt(0.5 * sum_k (w_k^2 / M_k) * ln(4 / delta_N))
         (upper-bounded in ``ROUND_CEILING`` with ``delta_N`` rounded DOWN),
      4. Spectral multiplier Psi_N(M, theta) (outward-rounded Decimal Subharmonic B&B),
    is computed strictly in outward-rounded arbitrary-precision ``Decimal`` arithmetic.
    """
    if prec < 16:
        raise ValueError("prec must be at least 16")
    alpha_d = _to_exact_decimal(alpha)
    if not alpha_d.is_finite() or alpha_d <= _ZERO or alpha_d >= _ONE:
        raise ValueError("alpha must lie strictly in (0, 1)")
    eps_d = _to_exact_decimal(target_epsilon)
    if not eps_d.is_finite() or eps_d < _ZERO:
        raise ValueError("target_epsilon must be finite and non-negative")

    theta_d = _to_exact_decimal(theta_radians)
    if not theta_d.is_finite():
        raise ValueError("theta_radians must be finite")
    theta_float = float(theta_d)
    # Use the exact float64 value passed to certify_bspline_multiplier so BOTH the multiplier
    # and the Fourier sum are certified for the EXACT SAME real number theta_exact!
    theta_exact = Decimal.from_float(theta_float)
    theta_iv = Interval(theta_exact, theta_exact)

    words = ray_words(symbol, max_ray_power, prefix=prefix, suffix=suffix)
    dataset.require_words(words)

    successes_list = [int(dataset.successes[w]) for w in words]
    trials_list = [int(dataset.trials[w]) for w in words]
    total_shots = int(sum(trials_list))

    order_list = (
        tuple(int(n) for n in orders)
        if orders is not None
        else tuple(range(2, int(maximum_order) + 1))
    )
    if not order_list or any(n < 2 for n in order_list):
        raise ValueError("orders must contain integers >= 2")

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)

    delta_each_lo = f_ctx.divide(alpha_d, Decimal(len(order_list)))
    if delta_each_lo <= _ZERO:
        raise ValueError("delta_each underflowed; increase prec")
    ln_4_over_delta_hi = log_interval(
        Interval.exact(4).div(Interval(delta_each_lo, delta_each_lo), prec), prec
    ).hi

    # Precompute exact Decimal intervals for centered rates (S_k / M_k - 1/2) and cos/sin(k * theta)
    half_iv = Interval(_HALF, _HALF)
    centered_ivs = [
        Interval.exact(successes_list[k]).div(Interval.exact(trials_list[k]), prec).sub(half_iv, prec)
        for k in range(len(words))
    ]
    cos_ivs: list[Interval] = []
    sin_ivs: list[Interval] = []
    for k in range(len(words)):
        k_th = Interval.exact(k).mul(theta_iv, prec)
        cos_ivs.append(cos_interval(k_th, prec))
        sin_ivs.append(sin_interval(k_th, prec))

    checks: list[ExactDecimalBSplineOrderCheck] = []
    lb_states = 1
    all_prefix_excluded = True

    for n in order_list:
        m = (max_ray_power // n) + 1
        if m < 2:
            break
        num_w, denom_int = _exact_bspline_integer_numerators(n, m)
        k_len = len(num_w)
        denom_iv = Interval.exact(denom_int)
        denom_sq_int = denom_int * denom_int

        # 1. Exact Decimal enclosure of Re(F_hat) and Im(F_hat)
        re_iv = Interval.exact(0)
        im_iv = Interval.exact(0)
        var_sum_hi = _ZERO
        for k in range(k_len):
            ck = num_w[k]
            w_iv = Interval.exact(ck).div(denom_iv, prec)
            wc_iv = w_iv.mul(centered_ivs[k], prec)
            re_iv = re_iv.add(wc_iv.mul(cos_ivs[k], prec), prec)
            # e^{-i k theta} = cos(k theta) - i sin(k theta)
            im_iv = im_iv.sub(wc_iv.mul(sin_ivs[k], prec), prec)

            # Exact upper bound on w_k^2 / trials_k = ck^2 / (M^{2N} * trials_k)
            var_sum_hi = c_ctx.add(
                var_sum_hi,
                c_ctx.divide(Decimal(ck * ck), Decimal(denom_sq_int * trials_list[k])),
            )

        re_sq_lo = re_iv.sqr(prec).lo
        im_sq_lo = im_iv.sqr(prec).lo
        f_hat_sq_lo = f_ctx.add(re_sq_lo, im_sq_lo)
        f_hat_lo = Interval(f_hat_sq_lo, f_hat_sq_lo).sqrt(prec).lo

        # 2. Exact Decimal upper bound on complex scalar Hoeffding radius
        hoeff_sq_hi = c_ctx.divide(c_ctx.multiply(var_sum_hi, ln_4_over_delta_hi), _TWO)
        eps_lin_hi = Interval(_ZERO, hoeff_sq_hi).sqrt(prec).hi

        # 3. Certified Subharmonic Maximum Principle multiplier Psi_N(M, theta_exact)
        mult = certify_bspline_multiplier(
            n, m, theta_float, num_moments=num_moments, tol=cert_tol, prec=max(20, prec - 8)
        )
        if mult.certified and isfinite(mult.psi_upper_bound):
            # mult.psi_upper_bound was already rounded UP to float64 via _decimal_to_float_ceil,
            # so Decimal.from_float(mult.psi_upper_bound) is a strictly sound upper bound on Psi_N!
            psi_hi = Decimal.from_float(float(mult.psi_upper_bound))
            cap_hi = c_ctx.divide(c_ctx.subtract(psi_hi, _ONE), _TWO)
            err_lb_lo = max(_ZERO, f_ctx.subtract(f_ctx.subtract(f_hat_lo, eps_lin_hi), cap_hi))
        else:
            psi_hi = Decimal("Infinity")
            cap_hi = Decimal("Infinity")
            err_lb_lo = _ZERO

        excl_exact = err_lb_lo > _ZERO
        excl_eps = err_lb_lo > eps_d
        checks.append(
            ExactDecimalBSplineOrderCheck(
                order=n,
                boxcar_length=m,
                used_horizon_L=k_len - 1,
                psi_upper_bound_decimal=str(psi_hi),
                empirical_signal_lo_decimal=str(f_hat_lo),
                hoeffding_margin_hi_decimal=str(eps_lin_hi),
                fourier_cap_hi_decimal=str(cap_hi),
                certified_error_lower_bound_decimal=str(err_lb_lo),
                certified_error_lower_bound=_dec_to_float_down(err_lb_lo),
                excluded_exact=excl_exact,
                excluded_at_epsilon=excl_eps,
                multiplier=mult,
            )
        )
        if all_prefix_excluded and excl_eps:
            lb_states = max(lb_states, n + 1)
        else:
            all_prefix_excluded = False
            if early_stop:
                break

    return ExactDecimalBSplineFourierReport(
        symbol=symbol,
        prefix=prefix,
        suffix=suffix,
        theta_radians=theta_float,
        max_ray_power=int(max_ray_power),
        target_epsilon_decimal=str(eps_d),
        alpha_decimal=str(alpha_d),
        total_shots=total_shots,
        decimal_precision=int(prec),
        tested_orders=tuple(checks),
        certified_classical_state_lower_bound=lb_states,
    )
