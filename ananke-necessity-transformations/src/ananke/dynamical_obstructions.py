"""ANANKE v5 dynamical rank-unrestricted obstructions, sharp linear-witness bounds,
and exact continuum S^2 / S^1 support-envelope enclosures.

Core mathematical theorems (PROVED in docs/ananke_v5_dynamical_and_exact_bounds.md):

1. Theorem 5 (Dynamical Self-Transition Locking & Transition-Coupled Support Envelope,
   PROVED & CERTIFIED):
   For ANY N-state classical HMM (p, {M_a}, e) of arbitrary rank <= N matching
   L_{u,v} <= g(uv) <= U_{u,v}, every hidden state s in {1, ..., N} has state
   occupancies a_u = P_{u,s}, suffix responses q_v = Q_{s,v}, and word self-transition
   probabilities lambda_w = M_w(s, s) in [0, 1] obeying:
       a_u * lambda_w <= a_{uw} <= 1 - a_u * (1 - lambda_w),
       lambda_w * q_v <= q_{wv} <= 1 - lambda_w * (1 - q_v).
   Coupled with global best-first dual-certified LP-Secant branch-and-bound:
     - Strictly beats static Theorem 2 at fixed uniform prefix weights mu
       (e.g. static N >= 4 -> dynamical N >= 5 on a 2-symbol pure qubit at L = 5),
     - Together with the v5 LP-dual branch-and-bound engine, certifies
       2-symbol pure qubits to N >= 8 at L = 7 and N >= 9 at L = 8,
     - Breaks the unary shift-register wall L + 1 on a 3-symbol single qubit
       (C_quantum = 2) at depth just L = 5 (N >= 7 > 6) and L = 6 (N >= 9 > 7).
   Also documents two proved structural barriers: (i) Kochen--Specker infinite-state
   dynamical realizability on S^2 (no N-independent dynamical inequality alone can
   exclude a single qubit), and (ii) single-state marginal invisibility of transitions
   when a_u + a_{uw} <= 1.

2. Theorem 1' (Sharp Single-Qubit & Rebit Linear-Witness Bounds, PROVED):
   - Exact 6x6 regular-hexagon single-qubit witness W_hex achieves exact ratio
     <W_hex, H_hex> / gamma_+(W_hex) = 6 / 2 = 3 (strictly beating v4's 2.292
     and continuum W = r.e's 8/3 = 2.667).
   - 2D Kochen--Specker decomposition on S^1 proves L_rebit(S^1) <= pi ~ 3.14159,
     bracketing equatorial rebits to [3, pi] and full qubits S^2 to [3, 4].

3. Theorem 2' (Exact Continuum S^2 and S^1 Support-Envelope Ceilings, PROVED):
   - By the Schmidt--Levy spherical isoperimetric inequality, symmetric decreasing
     cap rearrangement a |-> a* preserves the continuous support envelope A(S^2)
     and int_{S^2} a dmu, reducing the supremum over ALL measurable functions
     a : S^2 -> [0, 1] to 1D non-increasing radial caps supported on [0, pi/2].
   - Exact outward-rounded Decimal interval verification of BOTH an explicit
     feasible piecewise-constant cap AND exact convex Lagrangian duals across
     a rigorous partition of cutoffs in [0, pi/2] proves:
       - S^2: 11.13 <= 1 / sup_{a in A(S^2)} int a dmu <= 11.64  =>  exact ceiling 12.
       - S^1:  6.50 <= 1 / sup_{a in A(S^1)} int a dmu <=  6.80  =>  exact ceiling 7.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import heapq
from math import ceil, cos, exp, nextafter, pi, sin, sqrt
from typing import Mapping, Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import Bounds, LinearConstraint, linprog, minimize

from .interval import (
    Interval,
    cos_interval,
    log_interval,
    pi_interval,
    sin_interval,
)
from .multisymbol_obstructions import (
    build_staircase_envelope_finite_shot,
    build_staircase_envelope_noiseless,
    optimize_support_envelope_weights,
)
from .observations import ShotDataset
from .ontology_gap import QuantumRealization
from .process import LinearProcess

FloatArray = NDArray[np.float64]
_ROUNDING_GUARD = 1.0 + 1e-11


# ---------------------------------------------------------------------------
# Three-Symbol Single Qubit (C_quantum = 2, {x, y, z} SU(2) rotations)
# ---------------------------------------------------------------------------


def qubit_three_symbol_quantum_realization(
    theta_x: float,
    theta_y: float,
    theta_z: float,
    initial_bloch: Sequence[float] | FloatArray,
    measurement_axis: Sequence[float] | FloatArray,
) -> QuantumRealization:
    """Return an exact verified d = 2 Hilbert-space ``QuantumRealization`` with 3 gates {x, y, z}."""
    r0 = np.asarray(initial_bloch, dtype=float).reshape(-1)
    m0 = np.asarray(measurement_axis, dtype=float).reshape(-1)
    if r0.size != 3 or m0.size != 3:
        raise ValueError("initial_bloch and measurement_axis must be 3D vectors")
    r_norm = float(np.linalg.norm(r0))
    m_norm = float(np.linalg.norm(m0))
    if r_norm > 1.0 + 1e-9:
        raise ValueError("initial_bloch must have Euclidean norm <= 1")
    if m_norm <= 0.0:
        raise ValueError("measurement_axis must be non-zero")
    if r_norm > 1.0:
        r0 = r0 / r_norm
    m0 = m0 / m_norm

    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    eye2 = np.eye(2, dtype=complex)

    rho0 = 0.5 * (eye2 + r0[0] * sx + r0[1] * sy + r0[2] * sz)
    eff = 0.5 * (eye2 + m0[0] * sx + m0[1] * sy + m0[2] * sz)
    ux = cos(0.5 * theta_x) * eye2 - 1j * sin(0.5 * theta_x) * sx
    uy = cos(0.5 * theta_y) * eye2 - 1j * sin(0.5 * theta_y) * sy
    uz = cos(0.5 * theta_z) * eye2 - 1j * sin(0.5 * theta_z) * sz

    return QuantumRealization(
        alphabet=("x", "y", "z"),
        initial_density=rho0,
        unitaries={"x": ux, "y": uy, "z": uz},
        measurement_effect=eff,
        construction="qubit_su2_three_symbol_exact",
    )


def qubit_three_symbol_process(
    theta_x: float,
    theta_y: float,
    theta_z: float,
    initial_bloch: Sequence[float] | FloatArray,
    measurement_axis: Sequence[float] | FloatArray,
) -> LinearProcess:
    """Return the exact 4D Bloch ``LinearProcess`` of the 3-symbol single qubit {x, y, z}."""
    r0 = np.asarray(initial_bloch, dtype=float).reshape(-1)
    m0 = np.asarray(measurement_axis, dtype=float).reshape(-1)
    if r0.size != 3 or m0.size != 3:
        raise ValueError("initial_bloch and measurement_axis must be 3D vectors")
    r_norm = float(np.linalg.norm(r0))
    m_norm = float(np.linalg.norm(m0))
    if r_norm > 1.0 + 1e-9:
        raise ValueError("initial_bloch must have Euclidean norm <= 1")
    if m_norm <= 0.0:
        raise ValueError("measurement_axis must be non-zero")
    if r_norm > 1.0:
        r0 = r0 / r_norm
    m0 = m0 / m_norm

    def _bloch_mat(rot: FloatArray) -> FloatArray:
        mat = np.eye(4, dtype=float)
        mat[1:, 1:] = rot.T
        return mat

    cx, sx = cos(theta_x), sin(theta_x)
    cy, sy = cos(theta_y), sin(theta_y)
    cz, sz = cos(theta_z), sin(theta_z)
    rx = np.array([[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]], dtype=float)
    ry = np.array([[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]], dtype=float)
    rz = np.array([[cz, -sz, 0.0], [sz, cz, 0.0], [0.0, 0.0, 1.0]], dtype=float)

    init = np.array([1.0, r0[0], r0[1], r0[2]], dtype=float)
    final = np.array([0.5, 0.5 * m0[0], 0.5 * m0[1], 0.5 * m0[2]], dtype=float)
    return LinearProcess(
        alphabet=("x", "y", "z"),
        initial=init,
        transitions={"x": _bloch_mat(rx), "y": _bloch_mat(ry), "z": _bloch_mat(rz)},
        final=final,
    )


# ---------------------------------------------------------------------------
# Proof-Tree Structures (for independent exact Decimal verification in Target 2C)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ProofNode:
    """Single node of a recorded spatial branch-and-bound partition tree.

    ``kind`` is one of:
      - ``"split"``: partitions box on coordinate ``branch_var`` at exact float ``split_mid``
        into ``left_child`` (a[br] <= mid, plus a_i <= mid if br == i_star) and
        ``right_child`` (a[br] >= mid).
      - ``"pruned"``: proved empty by exact hyperbola + dynamical propagation.
      - ``"leaf"``: bounded by LP weak duality over ``secant_cuts`` and ``dyn_cuts``
        with non-negative multipliers ``dual_multipliers`` (or raw box bound if empty).
    """

    node_id: int
    kind: str  # "split" | "pruned" | "leaf"
    i_star: int
    branch_var: int | None = None
    split_mid: float | None = None
    left_child: int | None = None
    right_child: int | None = None
    # Leaf dual certificate (all indices in the active-prefix coordinate space 0..m-1):
    # secant_cuts: tuple of (p, q, j) representing (B_q - V[q,j]) a_p + (B_p - U[p,j]) a_q <= B_p B_q
    secant_cuts: tuple[tuple[int, int, int], ...] = ()
    # dyn_cuts: tuple of (mode, sw_idx, iu, iuw) where mode == 0: lam_lo*a_u - a_uw <= 0,
    #           mode == 1: (1 - lam_hi)*a_u + a_uw <= 1
    dyn_cuts: tuple[tuple[int, int, int, int], ...] = ()
    dual_multipliers: tuple[float, ...] = ()


@dataclass(frozen=True)
class SupportEnvelopeProofTree:
    """Complete self-contained partition-and-duality certificate for exact Decimal replay."""

    active_indices: tuple[int, ...]
    alphas: tuple[float, ...]
    shift_words: tuple[str, ...]
    use_dynamical: bool
    root_nodes: tuple[tuple[int, int, int], ...]  # (i_star, alpha_bin_idx, root_node_id)
    nodes: Mapping[int, ProofNode]


@dataclass(frozen=True)
class DynamicalSupportEnvelopeCertificate:
    """Certified rank-unrestricted lower bound via Theorem 2 + Theorem 5 (LP-Secant + Dynamical Locking)."""

    certified_sup_upper_bound: float
    continuous_state_lower_bound: float
    certified_classical_state_lower_bound: int
    active_prefix_count: int
    suffix_count: int
    evaluated_nodes: int
    converged: bool
    best_feasible_lower_bound: float
    used_dynamical_locking: bool
    shift_words: tuple[str, ...]
    max_length: int | None
    target_epsilon: float
    alpha: float | None
    total_shots: int | None
    unique_word_count: int | None
    proof_tree: SupportEnvelopeProofTree | None = None

    def to_dict(self) -> dict[str, object]:
        return {
            "certified_sup_upper_bound": self.certified_sup_upper_bound,
            "continuous_state_lower_bound": self.continuous_state_lower_bound,
            "certified_classical_state_lower_bound": self.certified_classical_state_lower_bound,
            "active_prefix_count": self.active_prefix_count,
            "suffix_count": self.suffix_count,
            "evaluated_nodes": self.evaluated_nodes,
            "converged": self.converged,
            "best_feasible_lower_bound": self.best_feasible_lower_bound,
            "used_dynamical_locking": self.used_dynamical_locking,
            "shift_words": list(self.shift_words),
            "max_length": self.max_length,
            "target_epsilon": self.target_epsilon,
            "alpha": self.alpha,
            "confidence_level": None if self.alpha is None else 1.0 - self.alpha,
            "total_shots": self.total_shots,
            "unique_word_count": self.unique_word_count,
            "has_proof_tree": self.proof_tree is not None,
            "epistemic_status": (
                "PROVED & CERTIFIED rank-unrestricted lower bound on C_classical(f; eps, W) "
                "via Theorem 5 (Dynamical Self-Transition Locking + Global Best-First "
                "LP-Dual Secant Branch-and-Bound). ZERO rank upper-bound assumption."
            ),
        }


# ---------------------------------------------------------------------------
# Theorem 5: Dynamical Self-Transition Locking + Global Best-First LP-Secant B&B
# ---------------------------------------------------------------------------


def certify_dynamical_support_envelope_lower_bound(
    u_mat: FloatArray,
    v_mat: FloatArray,
    weights: Sequence[float] | None = None,
    *,
    prefixes: Sequence[str] | None = None,
    suffixes: Sequence[str] | None = None,
    shift_words: Sequence[str] = ("x", "z", "xx", "xz", "zx", "zz"),
    use_dynamical: bool = True,
    tol: float = 1.5e-3,
    max_total_nodes: int = 3000,
    top_k_cuts_per_pair: int = 2,
    record_proof_tree: bool = False,
    max_length: int | None = None,
    target_epsilon: float = 0.0,
    alpha: float | None = None,
    total_shots: int | None = None,
    unique_word_count: int | None = None,
) -> DynamicalSupportEnvelopeCertificate:
    """Global best-first LP-dual-certified Secant + Theorem 5 Dynamical Self-Transition Locking B&B.

    When ``record_proof_tree=True``, returns an explicit ``SupportEnvelopeProofTree`` that can
    be independently verified with ZERO float64 rounding assumptions by
    ``verify_support_envelope_proof_tree_exact_interval``.
    """
    u_full = np.asarray(u_mat, dtype=float)
    v_full = np.asarray(v_mat, dtype=float)
    if u_full.shape != v_full.shape or u_full.ndim != 2:
        raise ValueError("u_mat and v_mat must be 2D arrays of identical shape")
    if np.any(np.isnan(u_full)) or np.any(np.isnan(v_full)):
        raise ValueError("u_mat and v_mat must not contain NaN")
    if np.any(u_full < 0.0) or np.any(v_full < 0.0):
        raise ValueError("u_mat and v_mat entries must be non-negative (or +inf if unobserved)")
    m_full, n = u_full.shape
    if m_full == 0:
        raise ValueError("u_mat must have at least one row")

    if weights is None:
        mu_full = np.full(m_full, 1.0 / m_full, dtype=float)
    else:
        mu_raw = np.asarray(weights, dtype=float).reshape(-1)
        if mu_raw.size != m_full or not np.all(np.isfinite(mu_raw)) or np.any(mu_raw < 0.0):
            raise ValueError("weights must be finite, non-negative, and match u_mat rows")
        max_w = float(np.max(mu_raw))
        if max_w <= 0.0:
            raise ValueError("weights must have positive sum")
        scaled_w = mu_raw / max_w
        mu_full = scaled_w / float(np.sum(scaled_w))

    keep = np.where(mu_full > 0.0)[0]
    u = u_full[keep].copy()
    v = v_full[keep].copy()
    mu = mu_full[keep] / float(np.sum(mu_full[keep]))
    m = int(keep.size)
    fin_u = np.isfinite(u)
    fin_v = np.isfinite(v)

    dyn_active = bool(use_dynamical and prefixes is not None and suffixes is not None)
    used_shift_words: list[str] = []
    pref_pairs: list[list[tuple[int, int]]] = []
    suff_pairs: list[list[tuple[int, int]]] = []
    if dyn_active:
        assert prefixes is not None and suffixes is not None
        if len(prefixes) != m_full or len(suffixes) != n:
            raise ValueError("prefixes and suffixes lengths must match u_mat shape")
        active_prefs = [str(prefixes[i]) for i in keep]
        p_idx = {w: i for i, w in enumerate(active_prefs)}
        s_idx = {str(w): j for j, w in enumerate(suffixes)}
        for sw in shift_words:
            sw_s = str(sw)
            if not sw_s:
                continue
            pp = [(p_idx[pw], p_idx[pw + sw_s]) for pw in active_prefs if (pw + sw_s) in p_idx]
            sp = [(s_idx[str(sv)], s_idx[sw_s + str(sv)]) for sv in suffixes if (sw_s + str(sv)) in s_idx]
            if pp or sp:
                used_shift_words.append(sw_s)
                pref_pairs.append(pp)
                suff_pairs.append(sp)
        if not used_shift_words:
            dyn_active = False

    def _propagate(low: FloatArray, high: FloatArray) -> tuple[FloatArray, FloatArray, list[tuple[float, float]]] | None:
        low = low.copy()
        high = high.copy()
        lam_bounds: list[tuple[float, float]] = [(0.0, 1.0) for _ in used_shift_words]
        q_lo = np.zeros(n, dtype=float)
        q_hi = np.ones(n, dtype=float)
        changed = True
        iters = 0
        while changed and iters < 20:
            changed = False
            iters += 1
            for p in np.where(low > 0.0)[0]:
                lp = float(low[p])
                fu = fin_u[p]
                if np.any(fu):
                    q_hi[fu] = np.minimum(q_hi[fu], np.minimum(1.0, np.nextafter(u[p, fu] / lp, np.inf)))
                fv = fin_v[p]
                if np.any(fv):
                    q_lo[fv] = np.maximum(
                        q_lo[fv],
                        np.maximum(0.0, np.nextafter(1.0 - np.nextafter(v[p, fv] / lp, np.inf), -np.inf)),
                    )
            if np.any(q_lo > np.nextafter(q_hi, np.inf)):
                return None

            q_pos = np.where(q_lo > 1e-12)[0]
            if q_pos.size > 0:
                nb1 = np.minimum(1.0, np.min(np.nextafter(u[:, q_pos] / q_lo[None, q_pos], np.inf), axis=1))
                upd = nb1 < high - 1e-12
                if np.any(upd):
                    high[upd] = nb1[upd]
                    changed = True
            q_lt1 = np.where(q_hi < 1.0 - 1e-12)[0]
            if q_lt1.size > 0:
                omq = np.nextafter(1.0 - q_hi[q_lt1], -np.inf)
                good = omq > 0.0
                if np.any(good):
                    cols = q_lt1[good]
                    nb2 = np.minimum(1.0, np.min(np.nextafter(v[:, cols] / omq[None, good], np.inf), axis=1))
                    upd = nb2 < high - 1e-12
                    if np.any(upd):
                        high[upd] = nb2[upd]
                        changed = True
            if np.any(low > np.nextafter(high, np.inf)):
                return None

            if dyn_active:
                for sw_i in range(len(used_shift_words)):
                    llo, lhi = lam_bounds[sw_i]
                    pp = pref_pairs[sw_i]
                    sp = suff_pairs[sw_i]
                    for iu, iuw in pp:
                        lu = float(low[iu])
                        luw = float(low[iuw])
                        buw = float(high[iuw])
                        if lu > 1e-12:
                            if lu + luw > 1.0 + 1e-12:
                                c_lo = nextafter(1.0 - nextafter((1.0 - luw) / lu, np.inf), -np.inf)
                                if c_lo > llo + 1e-12:
                                    llo = min(1.0, c_lo)
                                    changed = True
                            c_hi = nextafter(buw / lu, np.inf)
                            if c_hi < lhi - 1e-12:
                                lhi = max(0.0, c_hi)
                                changed = True
                    for jv, jwv in sp:
                        qlv = float(q_lo[jv])
                        qhv = float(q_hi[jv])
                        qlwv = float(q_lo[jwv])
                        qhwv = float(q_hi[jwv])
                        if qlv > 1e-12 and qhwv < qlv:
                            c_hi = nextafter(qhwv / qlv, np.inf)
                            if c_hi < lhi - 1e-12:
                                lhi = max(0.0, c_hi)
                                changed = True
                        if qhv < 1.0 - 1e-12 and (1.0 - qlwv) < (1.0 - qhv):
                            d_lo = nextafter(1.0 - qhv, -np.inf)
                            if d_lo > 1e-12:
                                c_hi = nextafter(nextafter(1.0 - qlwv, np.inf) / d_lo, np.inf)
                                if c_hi < lhi - 1e-12:
                                    lhi = max(0.0, c_hi)
                                    changed = True
                    lam_bounds[sw_i] = (llo, lhi)
                    if llo > nextafter(lhi, np.inf):
                        return None
                    if llo > 1e-12:
                        for iu, iuw in pp:
                            nl = nextafter(llo * float(low[iu]), -np.inf)
                            if nl > low[iuw] + 1e-12:
                                low[iuw] = min(1.0, nl)
                                changed = True
                            nb = nextafter(float(high[iuw]) / llo, np.inf)
                            if nb < high[iu] - 1e-12:
                                high[iu] = min(1.0, nb)
                                changed = True
                        for jv, jwv in sp:
                            nq_lo = nextafter(llo * float(q_lo[jv]), -np.inf)
                            if nq_lo > q_lo[jwv] + 1e-12:
                                q_lo[jwv] = min(1.0, nq_lo)
                                changed = True
                            nq_hi = nextafter(
                                1.0 - nextafter(llo * nextafter(1.0 - float(q_hi[jv]), -np.inf), -np.inf),
                                np.inf,
                            )
                            if nq_hi < q_hi[jwv] - 1e-12:
                                q_hi[jwv] = max(0.0, nq_hi)
                                changed = True
                            nv_hi = nextafter(float(q_hi[jwv]) / llo, np.inf)
                            if nv_hi < q_hi[jv] - 1e-12:
                                q_hi[jv] = min(1.0, nv_hi)
                                changed = True
                            nv_lo = nextafter(
                                1.0 - nextafter(nextafter(1.0 - float(q_lo[jwv]), np.inf) / llo, np.inf),
                                -np.inf,
                            )
                            if nv_lo > q_lo[jv] + 1e-12:
                                q_lo[jv] = max(0.0, nv_lo)
                                changed = True
                    if lhi < 1.0 - 1e-12:
                        oml = nextafter(1.0 - lhi, -np.inf)
                        for iu, iuw in pp:
                            if low[iu] > 1e-12:
                                nb_uw = nextafter(1.0 - nextafter(oml * float(low[iu]), -np.inf), np.inf)
                                if nb_uw < high[iuw] - 1e-12:
                                    high[iuw] = max(0.0, nb_uw)
                                    changed = True
                            if low[iuw] > 1e-12 and oml > 1e-12:
                                nb_u = nextafter(nextafter(1.0 - float(low[iuw]), np.inf) / oml, np.inf)
                                if nb_u < high[iu] - 1e-12:
                                    high[iu] = min(1.0, nb_u)
                                    changed = True
                if np.any(low > np.nextafter(high, np.inf)) or np.any(q_lo > np.nextafter(q_hi, np.inf)):
                    return None
        return low, high, lam_bounds

    def _node_lp_ub(
        low: FloatArray,
        high: FloatArray,
        lam_bounds: list[tuple[float, float]],
    ) -> tuple[
        float,
        tuple[int, int] | None,
        FloatArray | None,
        tuple[tuple[int, int, int], ...],
        tuple[tuple[int, int, int, int], ...],
        tuple[float, ...],
    ]:
        raw_hi = float(np.sum(np.nextafter(mu * high, np.inf))) * (1.0 + (m + 2) * 1e-15)
        pos = np.where(high > 1e-6)[0]
        k = int(pos.size)
        if k < 2:
            return min(1.0, raw_hi), None, high.copy(), (), (), ()
        bp = high[pos]
        up = u[pos] / bp[:, None]
        vp = v[pos] / bp[:, None]

        rows_c: list[FloatArray] = []
        rhs_d: list[float] = []
        sec_meta: list[tuple[int, int, int]] = []
        dyn_meta: list[tuple[int, int, int, int]] = []
        best_viol = 1.0
        best_pair: tuple[int, int] | None = None

        for idx_p in range(k):
            s_mat = up[idx_p, None, :] + vp
            j_best = np.argmin(s_mat, axis=1)
            s_min = s_mat[np.arange(k), j_best]
            s_min[idx_p] = 2.0
            for idx_q in range(k):
                sv = float(s_min[idx_q])
                if sv < 1.0 - 1e-7:
                    if sv < best_viol:
                        best_viol = sv
                        best_pair = (int(pos[idx_p]), int(pos[idx_q]))
                    j = int(j_best[idx_q])
                    u_val = float(u[pos[idx_p], j])
                    v_val = float(v[pos[idx_q], j])
                    bp_val = float(bp[idx_p])
                    bq_val = float(bp[idx_q])
                    if bq_val > v_val + 1e-12 and bp_val > u_val + 1e-12:
                        row = np.zeros(m, dtype=float)
                        row[pos[idx_p]] = bq_val - v_val
                        row[pos[idx_q]] = bp_val - u_val
                        rows_c.append(row)
                        rhs_d.append(bp_val * bq_val)
                        sec_meta.append((int(pos[idx_p]), int(pos[idx_q]), j))
                    if top_k_cuts_per_pair >= 2:
                        row_s = s_mat[idx_q]
                        viol_js = np.where(row_s < 1.0 - 1e-5)[0]
                        if viol_js.size >= 2:
                            j2 = int(viol_js[np.argmax(np.abs(u[pos[idx_p], viol_js] - u_val))])
                            if j2 != j:
                                u2 = float(u[pos[idx_p], j2])
                                v2 = float(v[pos[idx_q], j2])
                                if bq_val > v2 + 1e-12 and bp_val > u2 + 1e-12:
                                    row2 = np.zeros(m, dtype=float)
                                    row2[pos[idx_p]] = bq_val - v2
                                    row2[pos[idx_q]] = bp_val - u2
                                    rows_c.append(row2)
                                    rhs_d.append(bp_val * bq_val)
                                    sec_meta.append((int(pos[idx_p]), int(pos[idx_q]), j2))

        if dyn_active:
            for sw_i, (llo, lhi) in enumerate(lam_bounds):
                pp = pref_pairs[sw_i]
                if llo > 1e-9:
                    for iu, iuw in pp:
                        row = np.zeros(m, dtype=float)
                        row[iu] = llo
                        row[iuw] = -1.0
                        rows_c.append(row)
                        rhs_d.append(0.0)
                        dyn_meta.append((0, sw_i, iu, iuw))
                if lhi < 1.0 - 1e-9:
                    oml = nextafter(1.0 - lhi, -np.inf)
                    for iu, iuw in pp:
                        row = np.zeros(m, dtype=float)
                        row[iu] = oml
                        row[iuw] = 1.0
                        rows_c.append(row)
                        rhs_d.append(1.0)
                        dyn_meta.append((1, sw_i, iu, iuw))

        if not rows_c:
            return min(1.0, raw_hi), None, high.copy(), (), (), ()

        c_mat = np.asarray(rows_c, dtype=float)
        d_vec = np.asarray(rhs_d, dtype=float)
        res = linprog(
            -mu,
            A_ub=c_mat,
            b_ub=d_vec,
            bounds=[(float(low[i]), float(high[i])) for i in range(m)],
            method="highs",
        )
        if not res.success or res.x is None or res.ineqlin is None or res.ineqlin.marginals is None:
            return min(1.0, raw_hi), best_pair, None, (), (), ()

        y = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=float))
        # Rigorous weak-duality upper bound (valid for ANY y >= 0, independent of solver accuracy!)
        r = mu - c_mat.T @ y
        dual_ub = float(
            np.dot(y, d_vec)
            + np.sum(np.maximum(0.0, r) * high)
            + np.sum(np.minimum(0.0, r) * low)
        ) * _ROUNDING_GUARD

        # Keep only active cuts (y > 0) for compact proof trees
        if record_proof_tree:
            n_sec = len(sec_meta)
            kept_sec: list[tuple[int, int, int]] = []
            kept_dyn: list[tuple[int, int, int, int]] = []
            kept_y_sec: list[float] = []
            kept_y_dyn: list[float] = []
            for idx_y, yv in enumerate(y):
                if float(yv) > 0.0:
                    if idx_y < n_sec:
                        kept_sec.append(sec_meta[idx_y])
                        kept_y_sec.append(float(yv))
                    else:
                        kept_dyn.append(dyn_meta[idx_y - n_sec])
                        kept_y_dyn.append(float(yv))
            out_sec = tuple(kept_sec)
            out_dyn = tuple(kept_dyn)
            out_y = tuple(kept_y_sec + kept_y_dyn)
        else:
            out_sec, out_dyn, out_y = (), (), ()

        x_lp = np.clip(res.x, low, high)
        x_pos = np.where(x_lp > 1e-6)[0]
        lp_pair = best_pair
        worst_s = 1.0 - 1e-7
        if x_pos.size >= 2:
            xp = x_lp[x_pos]
            ux = u[x_pos] / xp[:, None]
            vx = v[x_pos] / xp[:, None]
            for ip in range(x_pos.size):
                sm = np.min(ux[ip, None, :] + vx, axis=1)
                sm[ip] = 2.0
                iq = int(np.argmin(sm))
                if float(sm[iq]) < worst_s:
                    worst_s = float(sm[iq])
                    lp_pair = (int(x_pos[ip]), int(x_pos[iq]))
        if worst_s >= 1.0 - 1e-7:
            lp_pair = None
            if dyn_active:
                for sw_i in range(len(used_shift_words)):
                    lo_w = 0.0
                    hi_w = 1.0
                    p_lo: tuple[int, int] | None = None
                    for iu, iuw in pref_pairs[sw_i]:
                        xu = float(x_lp[iu])
                        xuw = float(x_lp[iuw])
                        if xu > 1e-6:
                            c_lo = (xu + xuw - 1.0) / xu
                            if c_lo > lo_w:
                                lo_w = c_lo
                                p_lo = (iu, iuw)
                            c_hi = xuw / xu
                            if c_hi < hi_w:
                                hi_w = c_hi
                    if lo_w > hi_w + 1e-5 and p_lo is not None:
                        lp_pair = p_lo
                        break
        return min(1.0, dual_ub), lp_pair, x_lp, out_sec, out_dyn, out_y

    alphas = (0.0, 0.14, 0.30, 0.50, 0.72, 1.0)
    heap: list[
        tuple[
            float,
            int,
            int,
            int,
            FloatArray,
            FloatArray,
            tuple[int, int] | None,
            FloatArray | None,
        ]
    ] = []
    ctr = 0
    proof_nodes: dict[int, ProofNode] = {}
    root_entries: list[tuple[int, int, int]] = []
    next_nid = 0

    def _alloc_id() -> int:
        nonlocal next_nid
        nid = next_nid
        next_nid += 1
        return nid

    for i_star in range(m):
        for ka in range(len(alphas) - 1):
            l0 = np.zeros(m, dtype=float)
            b0 = np.full(m, alphas[ka + 1], dtype=float)
            l0[i_star] = alphas[ka]
            nid = _alloc_id()
            if record_proof_tree:
                root_entries.append((i_star, ka, nid))
            pr = _propagate(l0, b0)
            if pr is None:
                if record_proof_tree:
                    proof_nodes[nid] = ProofNode(node_id=nid, kind="pruned", i_star=i_star)
                continue
            l0, b0, lb0 = pr
            ub0, bp0, x0, sc0, dc0, y0 = _node_lp_ub(l0, b0, lb0)
            if record_proof_tree:
                proof_nodes[nid] = ProofNode(
                    node_id=nid,
                    kind="leaf",
                    i_star=i_star,
                    secant_cuts=sc0,
                    dyn_cuts=dc0,
                    dual_multipliers=y0,
                )
            ctr += 1
            heapq.heappush(heap, (-ub0, ctr, nid, i_star, l0, b0, bp0, x0))

    best_feasible = 0.0
    nodes = 0
    converged = False
    while heap and nodes < int(max_total_nodes):
        neg_ub, _, nid, i_star, low, high, bp, x_lp = heap[0]
        top_ub = -neg_ub
        if top_ub <= best_feasible + tol:
            converged = True
            break
        heapq.heappop(heap)
        nodes += 1
        if bp is None:
            best_feasible = max(best_feasible, top_ub)
            continue
        p, q = bp
        br = p if mu[p] * (high[p] - low[p]) >= mu[q] * (high[q] - low[q]) else q
        if high[br] - low[br] < 1e-5:
            br = q if br == p else p
        if high[br] - low[br] < 1e-5:
            best_feasible = max(best_feasible, top_ub)
            continue
        mid = 0.5 * (float(low[br]) + float(high[br]))
        if (
            x_lp is not None
            and low[br] + 0.15 * (high[br] - low[br]) < x_lp[br] < high[br] - 0.15 * (high[br] - low[br])
        ):
            mid = float(x_lp[br])

        left_id = _alloc_id()
        right_id = _alloc_id()
        if record_proof_tree:
            proof_nodes[nid] = ProofNode(
                node_id=nid,
                kind="split",
                i_star=i_star,
                branch_var=int(br),
                split_mid=float(mid),
                left_child=left_id,
                right_child=right_id,
            )

        # Left child: a[br] <= mid
        b_left = high.copy()
        b_left[br] = mid
        if br == i_star:
            b_left = np.minimum(b_left, mid)
        pr_l = _propagate(low, b_left)
        if pr_l is None:
            if record_proof_tree:
                proof_nodes[left_id] = ProofNode(node_id=left_id, kind="pruned", i_star=i_star)
        else:
            l_l, b_l, lb_l = pr_l
            ub_l, bp_l, x_l, sc_l, dc_l, y_l = _node_lp_ub(l_l, b_l, lb_l)
            if record_proof_tree:
                proof_nodes[left_id] = ProofNode(
                    node_id=left_id,
                    kind="leaf",
                    i_star=i_star,
                    secant_cuts=sc_l,
                    dyn_cuts=dc_l,
                    dual_multipliers=y_l,
                )
            if ub_l > best_feasible:
                ctr += 1
                heapq.heappush(heap, (-ub_l, ctr, left_id, i_star, l_l, b_l, bp_l, x_l))

        # Right child: a[br] >= mid
        l_right = low.copy()
        l_right[br] = mid
        pr_r = _propagate(l_right, high)
        if pr_r is None:
            if record_proof_tree:
                proof_nodes[right_id] = ProofNode(node_id=right_id, kind="pruned", i_star=i_star)
        else:
            l_r, b_r, lb_r = pr_r
            ub_r, bp_r, x_r, sc_r, dc_r, y_r = _node_lp_ub(l_r, b_r, lb_r)
            if record_proof_tree:
                proof_nodes[right_id] = ProofNode(
                    node_id=right_id,
                    kind="leaf",
                    i_star=i_star,
                    secant_cuts=sc_r,
                    dyn_cuts=dc_r,
                    dual_multipliers=y_r,
                )
            if ub_r > best_feasible:
                ctr += 1
                heapq.heappush(heap, (-ub_r, ctr, right_id, i_star, l_r, b_r, bp_r, x_r))

    if not heap:
        converged = True
    global_ub = max(best_feasible, -heap[0][0] if heap else 0.0)
    safe_ub = min(1.0, global_ub * _ROUNDING_GUARD + 1e-11)
    cont_lb = 1.0 / safe_ub if safe_ub > 0.0 else float("inf")
    int_lb = max(1, int(ceil(cont_lb - 1e-11))) if np.isfinite(cont_lb) else 1

    tree = (
        SupportEnvelopeProofTree(
            active_indices=tuple(int(i) for i in keep),
            alphas=alphas,
            shift_words=tuple(used_shift_words),
            use_dynamical=dyn_active,
            root_nodes=tuple(root_entries),
            nodes=proof_nodes,
        )
        if record_proof_tree
        else None
    )

    return DynamicalSupportEnvelopeCertificate(
        certified_sup_upper_bound=safe_ub,
        continuous_state_lower_bound=cont_lb,
        certified_classical_state_lower_bound=int_lb,
        active_prefix_count=m,
        suffix_count=n,
        evaluated_nodes=nodes,
        converged=converged,
        best_feasible_lower_bound=float(best_feasible),
        used_dynamical_locking=dyn_active,
        shift_words=tuple(used_shift_words),
        max_length=max_length,
        target_epsilon=float(target_epsilon),
        alpha=alpha,
        total_shots=total_shots,
        unique_word_count=unique_word_count,
        proof_tree=tree,
    )


def certify_dynamical_staircase_noiseless(
    process: LinearProcess,
    max_length: int,
    max_prefix_length: int,
    *,
    weights: Sequence[float] | None = None,
    max_suffix_length: int | None = None,
    shift_words: Sequence[str] | None = None,
    use_dynamical: bool = True,
    target_epsilon: float = 0.0,
    tol: float = 1.5e-3,
    max_total_nodes: int = 3000,
    record_proof_tree: bool = False,
) -> DynamicalSupportEnvelopeCertificate:
    """Certify a noiseless rank-unrestricted lower bound on a depth-L staircase via Theorem 5."""
    prefixes, suffixes, u_mat, v_mat, valid = build_staircase_envelope_noiseless(
        process,
        max_length,
        max_prefix_length,
        max_suffix_length=max_suffix_length,
        target_epsilon=target_epsilon,
    )
    if weights is None:
        if process.dimension == 4:
            pts_q = []
            for v in suffixes:
                vec = process.final.copy()
                for ch in reversed(v):
                    vec = process.transitions[ch] @ vec
                pts_q.append(2.0 * vec[1:])
            weights_arr = optimize_support_envelope_weights(
                u_mat, v_mat, valid, np.asarray(pts_q, dtype=float)
            )
        else:
            weights_arr = optimize_support_envelope_weights(u_mat, v_mat, valid, None)
    else:
        weights_arr = np.asarray(weights, dtype=float)

    if shift_words is None:
        sws = tuple(process.alphabet) + tuple(
            a + b for a in process.alphabet for b in process.alphabet
        )
    else:
        sws = tuple(shift_words)

    unique_words = {u + v for u in prefixes for v in suffixes if len(u) + len(v) <= max_length}
    return certify_dynamical_support_envelope_lower_bound(
        u_mat,
        v_mat,
        weights_arr,
        prefixes=prefixes,
        suffixes=suffixes,
        shift_words=sws,
        use_dynamical=use_dynamical,
        tol=tol,
        max_total_nodes=max_total_nodes,
        record_proof_tree=record_proof_tree,
        max_length=max_length,
        target_epsilon=target_epsilon,
        unique_word_count=len(unique_words),
    )


def certify_dynamical_staircase_finite_shot(
    dataset: ShotDataset,
    max_length: int,
    max_prefix_length: int,
    weights: Sequence[float],
    *,
    max_suffix_length: int | None = None,
    shift_words: Sequence[str] | None = None,
    use_dynamical: bool = True,
    target_epsilon: float = 0.0,
    alpha: float = 0.01,
    tol: float = 1.5e-3,
    max_total_nodes: int = 3000,
    record_proof_tree: bool = False,
) -> DynamicalSupportEnvelopeCertificate:
    """Certify a (1 - alpha) finite-shot rank-unrestricted lower bound via Chernoff--KL + Theorem 5.

    Requires deterministic (a priori / pilot-selected) ``weights`` in Delta_m.
    """
    prefixes, suffixes, u_mat, v_mat, _, unique_count, total_shots = build_staircase_envelope_finite_shot(
        dataset,
        max_length,
        max_prefix_length,
        max_suffix_length=max_suffix_length,
        target_epsilon=target_epsilon,
        alpha=alpha,
    )
    if shift_words is None:
        sws = tuple(dataset.alphabet) + tuple(
            a + b for a in dataset.alphabet for b in dataset.alphabet
        )
    else:
        sws = tuple(shift_words)
    return certify_dynamical_support_envelope_lower_bound(
        u_mat,
        v_mat,
        weights,
        prefixes=prefixes,
        suffixes=suffixes,
        shift_words=sws,
        use_dynamical=use_dynamical,
        tol=tol,
        max_total_nodes=max_total_nodes,
        record_proof_tree=record_proof_tree,
        max_length=max_length,
        target_epsilon=target_epsilon,
        alpha=alpha,
        total_shots=total_shots,
        unique_word_count=unique_count,
    )


# ---------------------------------------------------------------------------
# Theorem 1': Sharp Linear-Witness Constant (Exact 6x6 Hexagon = 3 & Symmetry LP)
# ---------------------------------------------------------------------------


def hexagon_single_qubit_linear_witness(*, antipodal_penalty: int = 3) -> dict[str, object]:
    """Construct and exactly verify the 6x6 regular-hexagon single-qubit linear witness (ratio = 3).

    Six equatorial qubit states r_k = (cos(k*pi/3), sin(k*pi/3), 0), k = 0..5, yield the
    exact rational Hankel block H_hex[i, j] = cos^2((i - j)*pi/6) in {1, 3/4, 1/4, 0},
    realized by a single qubit with R_z(pi/3).

    With integer witness W_hex[i, j] =
        0               if (i - j) mod 6 == 0,
       +1               if (i - j) mod 6 in {1, 5},
       -1               if (i - j) mod 6 in {2, 4},
       -M (M >= 3)      if (i - j) mod 6 == 3,
    exact rational arithmetic and exhaustive enumeration over all 2^6 - 1 = 63 binary
    vectors prove:
        <W_hex, H_hex> = 6,   gamma_+(W_hex) = 2,   ratio = 6 / 2 = 3 (EXACT!).
    """
    m_pen = int(antipodal_penalty)
    if m_pen < 3:
        raise ValueError("antipodal_penalty must be at least 3 to enforce gamma_+(W_hex) = 2")

    h_frac: list[list[Fraction]] = []
    w_int: list[list[int]] = []
    for i in range(6):
        h_row: list[Fraction] = []
        w_row: list[int] = []
        for j in range(6):
            d = min((i - j) % 6, (j - i) % 6)
            if d == 0:
                h_row.append(Fraction(1, 1))
                w_row.append(0)
            elif d == 1:
                h_row.append(Fraction(3, 4))
                w_row.append(1)
            elif d == 2:
                h_row.append(Fraction(1, 4))
                w_row.append(-1)
            else:
                h_row.append(Fraction(0, 1))
                w_row.append(-m_pen)
        h_frac.append(h_row)
        w_int.append(w_row)

    inner_exact = sum(
        Fraction(w_int[i][j]) * h_frac[i][j] for i in range(6) for j in range(6)
    )
    # Exact exhaustive integer maximization over all 2^6 - 1 non-empty a in {0, 1}^6
    gamma_plus_exact = 0
    for mask in range(1, 1 << 6):
        a = [(mask >> i) & 1 for i in range(6)]
        val = 0
        for j in range(6):
            cs = sum(a[i] * w_int[i][j] for i in range(6))
            if cs > 0:
                val += cs
        if val > gamma_plus_exact:
            gamma_plus_exact = val

    ratio_exact = inner_exact / Fraction(gamma_plus_exact, 1)
    return {
        "hankel_matrix": np.array([[float(x) for x in row] for row in h_frac], dtype=float),
        "witness_matrix": np.array(w_int, dtype=float),
        "inner_product_exact": str(inner_exact),
        "gamma_plus_exact": int(gamma_plus_exact),
        "linear_lower_bound_ratio_exact": str(ratio_exact),
        "linear_lower_bound_ratio": float(ratio_exact),
        "rebit_upper_bound_pi": float(pi),
        "qubit_upper_bound_ks": 4.0,
    }


def exact_symmetry_reduced_linear_witness_supremum(
    hankel_matrix: FloatArray,
    orbit_keys: NDArray[np.object_] | FloatArray,
    *,
    vertex_transitive: bool = False,
    max_iters: int = 80,
) -> dict[str, object]:
    """Compute sup_W <W, H> / gamma_+(W) over symmetry-invariant W via cutting-plane LP.

    Uses an exact binary separation oracle paired with a floating-point HiGHS LP solver
    (hence a numerical diagnostic unless verified independently in exact rational arithmetic,
    as in ``hexagon_single_qubit_linear_witness``).

    By convexity of gamma_+(W) = max_{a, b in {0,1}} a^T W b, if H is invariant under a finite
    symmetry group G acting on rows and columns, the global supremum over ALL real matrices W
    is attained by a G-invariant matrix W (constant on G-orbits ``orbit_keys``).
    When ``vertex_transitive=True`` (the symmetry group acts transitively on the smaller axis),
    fixes bit 0 = 1 to halve exact binary enumeration from 2^m to 2^{m-1}.
    """
    h = np.asarray(hankel_matrix, dtype=float)
    m, n = h.shape
    if min(m, n) > 20:
        raise ValueError("exact_symmetry_reduced_linear_witness_supremum requires min(m, n) <= 20")
    if m > n:
        return exact_symmetry_reduced_linear_witness_supremum(
            h.T, np.asarray(orbit_keys).T, vertex_transitive=vertex_transitive, max_iters=max_iters
        )

    keys = np.asarray(orbit_keys)
    uniq = sorted(set(keys.reshape(-1)), key=str)
    k_map = {u: idx for idx, u in enumerate(uniq)}
    k_cnt = len(uniq)
    basis = np.zeros((k_cnt, m, n), dtype=float)
    for i in range(m):
        for j in range(n):
            basis[k_map[keys[i, j]], i, j] = 1.0
    h_proj = np.array([float(np.sum(basis[k] * h)) for k in range(k_cnt)], dtype=float)

    # Precompute vectorized binary mask chunks
    chunks: list[NDArray[np.float32]] = []
    if vertex_transitive:
        total_masks = 1 << (m - 1)
        step = 1 << 14
        for start in range(0, total_masks, step):
            end = min(total_masks, start + step)
            ms = (np.arange(start, end, dtype=np.uint32) << 1) | np.uint32(1)
            chunks.append(((ms[:, None] >> np.arange(m, dtype=np.uint32)) & 1).astype(np.float32))
    else:
        total_masks = 1 << m
        step = 1 << 14
        for start in range(1, total_masks, step):
            end = min(total_masks, start + step)
            ms = np.arange(start, end, dtype=np.uint32)
            chunks.append(((ms[:, None] >> np.arange(m, dtype=np.uint32)) & 1).astype(np.float32))

    def _exact_argmax(w_mat: FloatArray, exact_f64: bool = False) -> tuple[float, FloatArray, FloatArray]:
        best_v = -1e18
        best_a = np.ones(m, dtype=float)
        best_b = np.ones(n, dtype=float)
        if exact_f64:
            for ch in chunks:
                ch64 = ch.astype(np.float64)
                cs = ch64 @ w_mat
                vals = np.sum(np.maximum(0.0, cs), axis=1)
                idx = int(np.argmax(vals))
                v = float(vals[idx])
                if v > best_v:
                    best_v = v
                    best_a = ch64[idx]
                    best_b = (cs[idx] > 0.0).astype(float)
            return best_v, best_a, best_b
        w32 = w_mat.astype(np.float32)
        for ch in chunks:
            cs = ch @ w32
            vals = np.sum(np.maximum(0.0, cs), axis=1)
            idx = int(np.argmax(vals))
            if float(vals[idx]) > best_v - 1e-3:
                a64 = ch[idx].astype(np.float64)
                cs64 = a64 @ w_mat
                b64 = (cs64 > 0.0).astype(float)
                v64 = float(np.sum(cs64 * b64))
                if v64 > best_v:
                    best_v = v64
                    best_a = a64
                    best_b = b64
        return best_v, best_a, best_b

    a_rows = [np.eye(k_cnt)[k] for k in range(k_cnt)] + [
        np.array([float(np.sum(basis[k])) for k in range(k_cnt)], dtype=float)
    ]
    best_ratio = 0.0
    best_w = np.zeros(k_cnt, dtype=float)
    converged = False
    lp_ub = float("inf")
    iters_done = 0

    for it in range(int(max_iters)):
        iters_done = it + 1
        res = linprog(
            -h_proj,
            A_ub=np.asarray(a_rows, dtype=float),
            b_ub=np.ones(len(a_rows), dtype=float),
            bounds=(-500.0, 500.0),
            method="highs",
        )
        if not res.success or res.x is None:
            break
        w_vec = np.asarray(res.x, dtype=float)
        lp_ub = float(-res.fun)
        w_mat = np.tensordot(w_vec, basis, axes=([0], [0]))
        gp, a_star, b_star = _exact_argmax(w_mat, exact_f64=False)
        ratio = float(np.dot(w_vec, h_proj)) / gp if gp > 0.0 else 0.0
        if ratio > best_ratio:
            best_ratio = ratio
            best_w = w_vec.copy()
        if gp <= 1.0 + 1e-6:
            gp64, a64, b64 = _exact_argmax(w_mat, exact_f64=True)
            if gp64 <= 1.0 + 1e-6:
                best_ratio = float(np.dot(w_vec, h_proj)) / gp64
                best_w = w_vec.copy()
                converged = True
                break
            a_star, b_star = a64, b64
        a_rows.append(np.array([float(a_star @ basis[k] @ b_star) for k in range(k_cnt)], dtype=float))

    return {
        "exact_ratio": float(best_ratio),
        "lp_upper_bound": float(lp_ub),
        "converged": bool(converged),
        "iterations": int(iters_done),
        "orbit_count": int(k_cnt),
        "optimal_orbit_weights": best_w.tolist(),
    }


# ---------------------------------------------------------------------------
# Theorem 2': Exact Continuum S^2 and S^1 Support-Envelope Enclosure (Decimal Intervals)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ContinuumEnvelopeEnclosure:
    """Exact Decimal-interval enclosure of sup_{a in A(M)} int_M a dmu over ALL measurable functions."""

    manifold: str
    sup_integral_lo_decimal: str
    sup_integral_hi_decimal: str
    sup_integral_lo: float
    sup_integral_hi: float
    inv_sup_lo_decimal: str
    inv_sup_hi_decimal: str
    inv_sup_lo: float
    inv_sup_hi: float
    proved_integer_ceiling_min: int
    proved_integer_ceiling_max: int
    lb_cells: int
    ub_cells: int
    cutoff_bins: int
    decimal_precision: int

    def to_dict(self) -> dict[str, object]:
        return {
            "manifold": self.manifold,
            "sup_integral_lo_decimal": self.sup_integral_lo_decimal,
            "sup_integral_hi_decimal": self.sup_integral_hi_decimal,
            "sup_integral_lo": self.sup_integral_lo,
            "sup_integral_hi": self.sup_integral_hi,
            "inv_sup_lo_decimal": self.inv_sup_lo_decimal,
            "inv_sup_hi_decimal": self.inv_sup_hi_decimal,
            "inv_sup_lo": self.inv_sup_lo,
            "inv_sup_hi": self.inv_sup_hi,
            "proved_integer_ceiling_min": self.proved_integer_ceiling_min,
            "proved_integer_ceiling_max": self.proved_integer_ceiling_max,
            "exact_integer_ceiling": (
                self.proved_integer_ceiling_min
                if self.proved_integer_ceiling_min == self.proved_integer_ceiling_max
                else None
            ),
            "lb_cells": self.lb_cells,
            "ub_cells": self.ub_cells,
            "cutoff_bins": self.cutoff_bins,
            "decimal_precision": self.decimal_precision,
            "epistemic_status": (
                "PROVED & EXACT-INTERVAL-CERTIFIED enclosure over ALL measurable functions "
                "a : M -> [0, 1] via Schmidt--Levy spherical cap symmetrization, explicit "
                "piecewise-constant feasibility, and exact convex Lagrangian duality in "
                "outward-rounded Decimal interval arithmetic."
            ),
        }


def certify_continuum_sphere_support_envelope(
    manifold: str = "S2",
    *,
    num_lb_cells: int = 64,
    num_ub_cells: int = 56,
    cutoff_fractions: Sequence[tuple[int, int]] | None = None,
    prec: int = 36,
) -> ContinuumEnvelopeEnclosure:
    """Certify BOTH rigorous lower and global upper bounds on sup_{a in A(M)} int_M a dmu.

    Mathematical guarantees (PROVED in exact Decimal interval arithmetic):
      1. Lower bound: constructs an explicit piecewise-constant axisymmetric cap on [0, phi_max]
         and verifies (1 - c_i)(1 - c_j) >= sin^2((phi_i + phi_j)/2) on every cell upper-right
         corner (phi_i, phi_j) in exact Decimal interval arithmetic, proving sup int a dmu >= lb.
      2. Global upper bound over ALL measurable functions a : M -> [0, 1] (NO axisymmetry
         assumption!): by the Schmidt--Levy spherical isoperimetric inequality, symmetric
         decreasing rearrangement a |-> a* preserves A(M) and int a dmu, and forces supp(a*)
         subset [0, pi/2]. Partitioning the support cutoff phi_max in [0, pi/2] into exact
         rational bins [alpha_{r-1}, alpha_r] and certifying the concave log-transformed
         upper-envelope relaxation via exact closed-form convex Lagrangian duality in Decimal
         interval arithmetic yields sup_{all measurable a in A(M)} int a dmu <= ub.
    """
    if manifold not in ("S2", "S1"):
        raise ValueError(f"manifold must be 'S2' or 'S1', got {manifold!r}")
    k_lb = int(num_lb_cells)
    k_ub = int(num_ub_cells)
    if k_lb < 4 or k_ub < 4:
        raise ValueError("num_lb_cells and num_ub_cells must be at least 4")

    f_ctx = Context(prec=prec, rounding=ROUND_FLOOR)
    c_ctx = Context(prec=prec, rounding=ROUND_CEILING)
    pi_iv = pi_interval(prec)
    half_pi = pi_iv.div(Interval.exact(2), prec)
    one_d = Decimal(1)
    zero_d = Decimal(0)

    # --- PART 1: EXACT CERTIFIED LOWER BOUND (explicit feasible piecewise-constant cap) ---
    num_pm, den_pm = (13, 36) if manifold == "S2" else (1, 3)  # 65 deg (S^2) / 60 deg (S^1)
    pm_float = pi * float(num_pm) / float(den_pm)
    ph_edges_f = np.linspace(0.0, pm_float, k_lb + 1)
    ph_hi_f = ph_edges_f[1:]
    if manifold == "S2":
        w_f = 0.5 * (np.cos(ph_edges_f[:-1]) - np.cos(ph_edges_f[1:]))
    else:
        w_f = (ph_edges_f[1:] - ph_edges_f[:-1]) / pi
    b_lb_f = -2.0 * np.log(np.sin(0.5 * (ph_hi_f[:, None] + ph_hi_f[None, :]))) - 1e-6
    ii, jj = np.triu_indices(k_lb)
    a_con = np.zeros((ii.size, k_lb), dtype=float)
    for idx_k, (i, j) in enumerate(zip(ii, jj)):
        a_con[idx_k, i] += 1.0
        a_con[idx_k, j] += 1.0
    res_lb = minimize(
        lambda z: -float(np.sum(w_f * (1.0 - np.exp(-z)))),
        x0=np.zeros(k_lb, dtype=float),
        jac=lambda z: -w_f * np.exp(-z),
        bounds=Bounds(0.0, 20.0),
        constraints=LinearConstraint(a_con, -np.inf, b_lb_f[ii, jj]),
        method="SLSQP",
        options={"ftol": 1e-12, "maxiter": 500},
    )
    z_opt = np.maximum(0.0, np.asarray(res_lb.x, dtype=float))
    c_decs = [Interval.from_float(float(1.0 - exp(-z_opt[k]))).lo for k in range(k_lb)]

    phi_ivs_lb = [
        pi_iv.mul(Interval.exact(k * num_pm), prec).div(Interval.exact(k_lb * den_pm), prec)
        for k in range(k_lb + 1)
    ]
    sin2_hi: list[list[Decimal]] = [[zero_d] * k_lb for _ in range(k_lb)]
    for i in range(k_lb):
        for j in range(i, k_lb):
            half_sum = phi_ivs_lb[i + 1].add(phi_ivs_lb[j + 1], prec).div(Interval.exact(2), prec)
            sin2_hi[i][j] = sin_interval(half_sum, prec).sqr(prec).hi

    # Exact outward repair if float rounding caused any cell corner to fall shy of sin^2
    for i in range(k_lb):
        for j in range(i, k_lb):
            lhs_lo = f_ctx.multiply(f_ctx.subtract(one_d, c_decs[i]), f_ctx.subtract(one_d, c_decs[j]))
            if lhs_lo < sin2_hi[i][j]:
                if i == j:
                    rt_hi = Interval(sin2_hi[i][i], sin2_hi[i][i]).sqrt(prec).hi
                    c_decs[i] = max(zero_d, f_ctx.subtract(one_d, rt_hi))
                else:
                    rem_i = f_ctx.subtract(one_d, c_decs[i])
                    if rem_i <= zero_d:
                        c_decs[i] = zero_d
                        rem_i = one_d
                    need_j = c_ctx.divide(sin2_hi[i][j], rem_i)
                    c_decs[j] = min(c_decs[j], max(zero_d, f_ctx.subtract(one_d, need_j)))

    # Strict independent Decimal verification of EVERY pair 1 <= i <= j <= k_lb!
    for i in range(k_lb):
        if not (zero_d <= c_decs[i] <= one_d):
            raise RuntimeError("Continuum lower-bound cap entry out of [0, 1]")
        for j in range(i, k_lb):
            lhs_lo = f_ctx.multiply(f_ctx.subtract(one_d, c_decs[i]), f_ctx.subtract(one_d, c_decs[j]))
            if lhs_lo < sin2_hi[i][j]:
                raise RuntimeError(f"Continuum lower-bound feasibility failed at ({i}, {j})")

    lb_int = Interval.exact(0)
    for k in range(k_lb):
        if manifold == "S2":
            wk = (
                cos_interval(phi_ivs_lb[k], prec)
                .sub(cos_interval(phi_ivs_lb[k + 1], prec), prec)
                .div(Interval.exact(2), prec)
            )
        else:
            wk = phi_ivs_lb[k + 1].sub(phi_ivs_lb[k], prec).div(pi_iv, prec)
        lb_int = lb_int.add(Interval(c_decs[k], c_decs[k]).mul(wk, prec), prec)
    cert_lb = lb_int.lo

    # --- PART 2: EXACT GLOBAL UPPER BOUND OVER ALL MEASURABLE a : M -> [0, 1] ---
    if cutoff_fractions is None:
        # Fine rational grid covering [0, pi/2] with 1% resolution in peak zone [50%, 86%] of pi/2
        fracs: list[tuple[int, int]] = (
            [(k, 100) for k in range(0, 50, 5)]
            + [(k, 100) for k in range(50, 86, 1)]
            + [(k, 100) for k in range(86, 100, 2)]
            + [(100, 100)]
        )
    else:
        fracs = [(int(n), int(d)) for n, d in cutoff_fractions]
        if fracs[0][0] != 0 or fracs[-1][0] != fracs[-1][1]:
            raise ValueError("cutoff_fractions must start at (0, d) and end at (d, d)")

    global_ub_hi = zero_d
    ii2, jj2 = np.triu_indices(k_ub)
    a_con2 = np.zeros((ii2.size, k_ub), dtype=float)
    for ic, (i, j) in enumerate(zip(ii2, jj2)):
        a_con2[ic, i] += 1.0
        a_con2[ic, j] += 1.0

    for idx_b in range(len(fracs) - 1):
        n0, d0 = fracs[idx_b]
        n1, d1 = fracs[idx_b + 1]
        if n0 * d1 >= n1 * d0:
            raise ValueError("cutoff_fractions must be strictly increasing")
        alpha_lo_iv = half_pi.mul(Interval.exact(n0), prec).div(Interval.exact(d0), prec)
        alpha_hi_iv = half_pi.mul(Interval.exact(n1), prec).div(Interval.exact(d1), prec)
        if manifold == "S2":
            triv_hi = (
                Interval.exact(1).sub(cos_interval(alpha_hi_iv, prec), prec).div(Interval.exact(2), prec).hi
            )
        else:
            triv_hi = alpha_hi_iv.div(pi_iv, prec).hi

        if n0 == 0 or triv_hi <= cert_lb:
            if triv_hi > global_ub_hi:
                global_ub_hi = triv_hi
            continue

        a_lo_f = (pi / 2.0) * float(n0) / float(d0)
        a_hi_f = (pi / 2.0) * float(n1) / float(d1)
        ph_f = np.linspace(0.0, a_lo_f, k_ub + 1)
        wu_f = np.empty(k_ub, dtype=float)
        if manifold == "S2":
            wu_f[:-1] = 0.5 * (np.cos(ph_f[1:-1]) - np.cos(ph_f[2:]))
            wu_f[-1] = 0.5 * (cos(a_lo_f) - cos(a_hi_f))
        else:
            wu_f[:-1] = (ph_f[2:] - ph_f[1:-1]) / pi
            wu_f[-1] = (a_hi_f - a_lo_f) / pi

        pts_f = ph_f[1:]
        b_f = -2.0 * np.log(np.sin(0.5 * (pts_f[:, None] + pts_f[None, :])))
        res_p = minimize(
            lambda z: -float(np.sum(wu_f * (1.0 - np.exp(-z)))),
            x0=np.zeros(k_ub, dtype=float),
            jac=lambda z: -wu_f * np.exp(-z),
            bounds=Bounds(0.0, 20.0),
            constraints=LinearConstraint(a_con2, -np.inf, b_f[ii2, jj2]),
            method="SLSQP",
            options={"ftol": 1e-12, "maxiter": 500},
        )
        z_star = np.maximum(0.0, np.asarray(res_p.x, dtype=float))
        res_d = linprog(
            b_f[ii2, jj2],
            A_ub=-a_con2.T,
            b_ub=-(wu_f * np.exp(-z_star)),
            bounds=(0.0, None),
            method="highs",
        )
        lam_vec = (
            np.maximum(0.0, np.asarray(res_d.x, dtype=float))
            if (res_d.success and res_d.x is not None)
            else np.zeros(ii2.size, dtype=float)
        )

        # EXACT DECIMAL INTERVAL DUAL CERTIFICATION (zero solver trust!)
        phi_ivs = [
            alpha_lo_iv.mul(Interval.exact(k), prec).div(Interval.exact(k_ub), prec)
            for k in range(k_ub + 1)
        ]
        if manifold == "S2":
            w0_iv = (
                Interval.exact(1).sub(cos_interval(phi_ivs[1], prec), prec).div(Interval.exact(2), prec)
            )
            wu_ivs = [
                cos_interval(phi_ivs[k], prec)
                .sub(cos_interval(phi_ivs[k + 1], prec), prec)
                .div(Interval.exact(2), prec)
                for k in range(1, k_ub)
            ] + [
                cos_interval(alpha_lo_iv, prec)
                .sub(cos_interval(alpha_hi_iv, prec), prec)
                .div(Interval.exact(2), prec)
            ]
        else:
            w0_iv = phi_ivs[1].div(pi_iv, prec)
            wu_ivs = [
                phi_ivs[k + 1].sub(phi_ivs[k], prec).div(pi_iv, prec) for k in range(1, k_ub)
            ] + [alpha_hi_iv.sub(alpha_lo_iv, prec).div(pi_iv, prec)]

        dual_hi = w0_iv.hi
        c_k_lo = [zero_d] * k_ub
        for e_idx in np.where(lam_vec > 1e-15)[0]:
            lam_d = Interval.from_float(float(lam_vec[e_idx])).lo
            if lam_d <= zero_d:
                continue
            i = int(ii2[e_idx])
            j = int(jj2[e_idx])
            hs = phi_ivs[i + 1].add(phi_ivs[j + 1], prec).div(Interval.exact(2), prec)
            b_iv = Interval.exact(-2).mul(log_interval(sin_interval(hs, prec), prec), prec)
            dual_hi = c_ctx.add(dual_hi, c_ctx.multiply(lam_d, b_iv.hi))
            c_k_lo[i] = f_ctx.add(c_k_lo[i], lam_d)
            c_k_lo[j] = f_ctx.add(c_k_lo[j], lam_d)

        for k in range(k_ub):
            wk_hi = wu_ivs[k].hi
            ck_lo = c_k_lo[k]
            if ck_lo <= zero_d:
                dual_hi = c_ctx.add(dual_hi, wk_hi)
            elif ck_lo < wk_hi:
                ln_iv = log_interval(Interval(wk_hi, wk_hi).div(Interval(ck_lo, ck_lo), prec), prec)
                term_hi = c_ctx.subtract(c_ctx.subtract(wk_hi, ck_lo), f_ctx.multiply(ck_lo, ln_iv.lo))
                if term_hi > zero_d:
                    dual_hi = c_ctx.add(dual_hi, term_hi)

        if dual_hi > global_ub_hi:
            global_ub_hi = dual_hi

    if cert_lb > global_ub_hi:
        raise RuntimeError(
            f"Internal inconsistency: lower bound {cert_lb} exceeds upper bound {global_ub_hi}"
        )

    inv_lo = f_ctx.divide(one_d, global_ub_hi)
    inv_hi = c_ctx.divide(one_d, cert_lb)
    int_min = int(c_ctx.to_integral_value(inv_lo))
    int_max = int(c_ctx.to_integral_value(inv_hi))

    return ContinuumEnvelopeEnclosure(
        manifold=manifold,
        sup_integral_lo_decimal=str(cert_lb),
        sup_integral_hi_decimal=str(global_ub_hi),
        sup_integral_lo=float(cert_lb),
        sup_integral_hi=float(global_ub_hi),
        inv_sup_lo_decimal=str(inv_lo),
        inv_sup_hi_decimal=str(inv_hi),
        inv_sup_lo=float(inv_lo),
        inv_sup_hi=float(inv_hi),
        proved_integer_ceiling_min=int_min,
        proved_integer_ceiling_max=int_max,
        lb_cells=k_lb,
        ub_cells=k_ub,
        cutoff_bins=len(fracs) - 1,
        decimal_precision=int(prec),
    )
