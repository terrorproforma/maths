"""Theorem 7d: Exact Proof that L_qubit > 3 = L_rebit via the 30-Vertex Icosidodecahedron.

Proves — purely in exact algebraic field Q(sqrt(5)) arithmetic, exact SO(3, Q(sqrt(5)))
icosahedral symmetry verification (|I| = 60), exact integer exhaustive enumeration, and
outward-rounded arbitrary-precision Decimal enclosures (ZERO float64 in the TCB, ZERO
bare Decimal arithmetic, ZERO heuristic or MILP solver trust) — that complex single-qubit
quantum mechanics (C^2, Bloch sphere S^2) strictly outperforms real single-rebit quantum
mechanics (R^2, Bloch circle S^1) under linear prepare-and-measure dimension witnesses:

    L_rebit = 3 < (23*sqrt(5) + 15) / 22 (~3.019526)
                < (2503*sqrt(5) - 907) / 1540 (~3.045375)
                <= L_qubit <= 3.749304 < 3.75 < 12/pi < 4.

Two explicit 30x30 I-invariant integer witnesses on the regular icosidodecahedron are proved:
  1. Theorem 7d(a) [antipodal-pair elimination + 3^14 = 4,782,969 exact integer check, ~0.2s]:
     w_1 = (-20, -7, -11, -7, 0, +7, +11, +2, -2) for dot products
           (-1, -phi/2, -1/2, -1/(2*phi), 0, +1/(2*phi), +1/2, +phi/2, +1).
     Since W_1[u, v] + W_1[-u, v] <= 0 for every antipodal pair {u, -u} and every v,
     gamma_+(W_1) is attained on an antipodal-free subset; exact |I| = 60 vertex-transitivity
     reduces the search to 3^14 subsets, yielding gamma_+(W_1) = 330, <W_1, H> = 225 + 345*sqrt(5),
     and exact ratio (23*sqrt(5) + 15) / 22 > 3 (equivalent to 23^2 * 5 = 2645 > 2601 = 51^2).
  2. Theorem 7d(b) [full 2^29 = 536,870,912 exact integer enumeration, ZERO antipodal assumption]:
     w_2 = (-50000, -698, -608, -762, +167, +1000, +499, +43, -332).
     Exact |I| = 60 vertex-transitivity reduces the search to all 2^29 nonempty subsets containing
     v_0, yielding gamma_+(W_2) = 23100, <W_2, H> = -13605 + 37545*sqrt(5), and exact ratio
     (2503*sqrt(5) - 907) / 1540 > 3 (equivalent to 2503^2 * 5 = 31,325,045 > 30,547,729 = 5527^2).
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import isfinite, nextafter
from typing import Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

from .interval import Interval

_ZERO = Decimal(0)
_THREE = Decimal(3)


def _dec_to_float_down(val: Decimal) -> float:
    f = float(val)
    if isfinite(f) and Decimal.from_float(f) > val:
        return nextafter(f, float("-inf"))
    return f


def _require_strict_int(value: object, name: str, *, min_value: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int (not bool), got {type(value).__name__}")
    if min_value is not None and value < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {value}")
    return value


@dataclass(frozen=True)
class QSqrt5:
    """Exact element a + b*sqrt(5) of the quadratic field Q(sqrt(5)), with a, b in Q."""

    a: Fraction
    b: Fraction = Fraction(0)

    def __post_init__(self) -> None:
        if not isinstance(self.a, Fraction) or not isinstance(self.b, Fraction):
            raise TypeError("QSqrt5 components must be exact Fraction instances")

    @classmethod
    def of(cls, a: int | Fraction, b: int | Fraction = 0) -> "QSqrt5":
        return cls(Fraction(a), Fraction(b))

    def __add__(self, other: "QSqrt5") -> "QSqrt5":
        return QSqrt5(self.a + other.a, self.b + other.b)

    def __sub__(self, other: "QSqrt5") -> "QSqrt5":
        return QSqrt5(self.a - other.a, self.b - other.b)

    def __neg__(self) -> "QSqrt5":
        return QSqrt5(-self.a, -self.b)

    def __mul__(self, other: "QSqrt5 | int | Fraction") -> "QSqrt5":
        if isinstance(other, (int, Fraction)):
            f = Fraction(other)
            return QSqrt5(self.a * f, self.b * f)
        return QSqrt5(
            self.a * other.a + 5 * self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    def __truediv__(self, other: int | Fraction) -> "QSqrt5":
        f = Fraction(other)
        if f == 0:
            raise ZeroDivisionError("division by zero in QSqrt5")
        return QSqrt5(self.a / f, self.b / f)

    def strictly_greater_than_rational(self, q: Fraction | int) -> tuple[bool, int, int]:
        """Exact integer proof of (a + b*sqrt(5)) > q via exact squaring (ZERO float/Decimal).

        Returns (is_gt, lhs_int, rhs_int) where for b > 0 and q - a > 0 the inequality
        a + b*sqrt(5) > q is algebraically equivalent to lhs_int > rhs_int.
        """
        qf = Fraction(q)
        diff = self.a - qf  # Need b*sqrt(5) > -diff = qf - a
        rhs = -diff
        if self.b == 0:
            return (self.a > qf, int(self.a.numerator * qf.denominator), int(qf.numerator * self.a.denominator))
        if self.b > 0:
            if rhs <= 0:
                return (True, 1, 0)
            # b*sqrt(5) > rhs > 0  <=>  5*b^2 > rhs^2
            lhs_f = 5 * self.b * self.b
            rhs_f = rhs * rhs
            ratio = lhs_f / rhs_f
            return (ratio > 1, int(ratio.numerator), int(ratio.denominator))
        # b < 0: need (-b)*sqrt(5) < diff
        if diff <= 0:
            return (False, 0, 1)
        lhs_f = diff * diff
        rhs_f = 5 * self.b * self.b
        ratio = lhs_f / rhs_f
        return (ratio > 1, int(ratio.numerator), int(ratio.denominator))

    def to_exact_decimal_interval(self, *, prec: int = 36) -> Interval:
        """Outward-rounded `prec`-digit Decimal enclosure with ZERO bare Decimal arithmetic."""
        prec_i = _require_strict_int(prec, "prec", min_value=16)
        work_prec = prec_i + 12
        sqrt5_iv = Interval.exact(5).sqrt(work_prec)
        a_iv = Interval.exact(int(self.a.numerator)).div(Interval.exact(int(self.a.denominator)), work_prec)
        b_iv = Interval.exact(int(self.b.numerator)).div(Interval.exact(int(self.b.denominator)), work_prec)
        tot = a_iv.add(b_iv.mul(sqrt5_iv, work_prec), work_prec)
        f_ctx = Context(prec=prec_i, rounding=ROUND_FLOOR)
        c_ctx = Context(prec=prec_i, rounding=ROUND_CEILING)
        return Interval(f_ctx.plus(tot.lo), c_ctx.plus(tot.hi))

    def format_exact(self) -> str:
        return f"({self.a}) + ({self.b})*sqrt(5)"


_Q0 = QSqrt5.of(0, 0)
_Q1 = QSqrt5.of(1, 0)
_QHALF = QSqrt5.of(Fraction(1, 2), 0)
_QPHI_HALF = QSqrt5.of(Fraction(1, 4), Fraction(1, 4))  # phi / 2 = (1 + sqrt(5)) / 4
_QIPHI_HALF = QSqrt5.of(Fraction(-1, 4), Fraction(1, 4))  # 1 / (2*phi) = (sqrt(5) - 1) / 4

# Exact ordered 9 Gram dot-product classes on the 30-vertex regular icosidodecahedron:
ICOSIDODECAHEDRON_EXACT_DOT_CLASSES: tuple[QSqrt5, ...] = (
    -_Q1,
    -_QPHI_HALF,
    -_QHALF,
    -_QIPHI_HALF,
    _Q0,
    _QIPHI_HALF,
    _QHALF,
    _QPHI_HALF,
    _Q1,
)

# Theorem 7d(a): antipodal-pair-eliminating 9-value exact integer witness (ratio = (23*sqrt(5)+15)/22)
THEOREM_7D_ANTIPODAL_WEIGHTS: tuple[int, ...] = (-20, -7, -11, -7, 0, 7, 11, 2, -2)

# Theorem 7d(b): unrestricted 9-value exact integer witness (ratio = (2503*sqrt(5)-907)/1540)
THEOREM_7D_UNRESTRICTED_WEIGHTS: tuple[int, ...] = (-50000, -698, -608, -762, 167, 1000, 499, 43, -332)


def _q5_dot(u: tuple[QSqrt5, QSqrt5, QSqrt5], v: tuple[QSqrt5, QSqrt5, QSqrt5]) -> QSqrt5:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def icosidodecahedron_exact_qsqrt5_vertices() -> tuple[tuple[QSqrt5, QSqrt5, QSqrt5], ...]:
    """Return the 30 exact Q(sqrt(5))^3 unit vertices of the regular icosidodecahedron,
    ordered as 15 antipodal pairs: verts[k + 15] == -verts[k] for all k in 0..14.

    Every vertex norm^2 == 1 is verified identically in Q(sqrt(5)).
    """
    raw: list[tuple[QSqrt5, QSqrt5, QSqrt5]] = []
    for ax in range(3):
        for s in (1, -1):
            v = [_Q0, _Q0, _Q0]
            v[ax] = _Q1 * s
            raw.append((v[0], v[1], v[2]))
    for cyc in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for s0 in (1, -1):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    vals = (_QHALF * s0, _QPHI_HALF * s1, _QIPHI_HALF * s2)
                    v = [_Q0, _Q0, _Q0]
                    v[cyc[0]] = vals[0]
                    v[cyc[1]] = vals[1]
                    v[cyc[2]] = vals[2]
                    raw.append((v[0], v[1], v[2]))

    if len(raw) != 30 or len(set(raw)) != 30:
        raise RuntimeError("icosidodecahedron vertex construction failed")
    for v in raw:
        if _q5_dot(v, v) != _Q1:
            raise RuntimeError(f"vertex {v} is not an exact unit vector in Q(sqrt(5))^3")

    # Canonical antipodal-pair ordering: verts[0] = (1, 0, 0), verts[k + 15] = -verts[k]
    idx_of = {v: i for i, v in enumerate(raw)}
    used = [False] * 30
    pos_half: list[tuple[QSqrt5, QSqrt5, QSqrt5]] = []
    neg_half: list[tuple[QSqrt5, QSqrt5, QSqrt5]] = []
    for i, v in enumerate(raw):
        if used[i]:
            continue
        neg_v = (-v[0], -v[1], -v[2])
        j = idx_of[neg_v]
        used[i] = True
        used[j] = True
        pos_half.append(v)
        neg_half.append(neg_v)
    return tuple(pos_half + neg_half)


def verify_icosidodecahedron_vertex_transitivity_qsqrt5(
    verts: Sequence[tuple[QSqrt5, QSqrt5, QSqrt5]] | None = None,
) -> dict[str, object]:
    """Prove exact SO(3, Q(sqrt(5))) icosahedral vertex-transitivity (|I| = 60) on all 30 vertices.

    Explicitly generates the 60-element chiral icosahedral rotation group I in exact Q(sqrt(5))^{3x3},
    checks Q^T Q == I_3, det(Q) == +1, Q(V) == V for every Q in I, and confirms Orbit_I(v_0) == V.
    """
    v_list = tuple(icosidodecahedron_exact_qsqrt5_vertices() if verts is None else verts)
    v_set = set(v_list)
    if len(v_list) != 30 or len(v_set) != 30:
        raise ValueError("expected 30 distinct vertices")

    def _mmul(
        a: tuple[tuple[QSqrt5, ...], ...],
        b: tuple[tuple[QSqrt5, ...], ...],
    ) -> tuple[tuple[QSqrt5, ...], ...]:
        return tuple(
            tuple(a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] for j in range(3))
            for i in range(3)
        )

    def _mvec(
        a: tuple[tuple[QSqrt5, ...], ...],
        v: tuple[QSqrt5, QSqrt5, QSqrt5],
    ) -> tuple[QSqrt5, QSqrt5, QSqrt5]:
        return (
            a[0][0] * v[0] + a[0][1] * v[1] + a[0][2] * v[2],
            a[1][0] * v[0] + a[1][1] * v[1] + a[1][2] * v[2],
            a[2][0] * v[0] + a[2][1] * v[1] + a[2][2] * v[2],
        )

    def _is_so3(a: tuple[tuple[QSqrt5, ...], ...]) -> bool:
        for i in range(3):
            for j in range(3):
                s = a[0][i] * a[0][j] + a[1][i] * a[1][j] + a[2][i] * a[2][j]
                if s != (_Q1 if i == j else _Q0):
                    return False
        det = (
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        )
        return det == _Q1

    i3 = ((_Q1, _Q0, _Q0), (_Q0, _Q1, _Q0), (_Q0, _Q0, _Q1))
    g1 = ((_Q0, _Q1, _Q0), (_Q0, _Q0, _Q1), (_Q1, _Q0, _Q0))
    g2 = ((_Q1, _Q0, _Q0), (_Q0, -_Q1, _Q0), (_Q0, _Q0, -_Q1))
    g3 = (
        (-_QHALF, _QPHI_HALF, _QIPHI_HALF),
        (_QPHI_HALF, _QIPHI_HALF, _QHALF),
        (_QIPHI_HALF, _QHALF, -_QPHI_HALF),
    )

    for gen in (g1, g2, g3):
        if not _is_so3(gen):
            raise RuntimeError("generator is not in SO(3, Q(sqrt(5)))")
        if any(_mvec(gen, v) not in v_set for v in v_list):
            raise RuntimeError("generator does not preserve icosidodecahedron vertices")

    group = {i3}
    queue = [i3]
    while queue:
        cur = queue.pop()
        for gen in (g1, g2, g3):
            nxt = _mmul(cur, gen)
            if nxt not in group:
                if not _is_so3(nxt):
                    raise RuntimeError("group element failed SO(3, Q(sqrt(5))) check")
                group.add(nxt)
                queue.append(nxt)

    if len(group) != 60:
        raise RuntimeError(f"expected chiral icosahedral group |I| = 60, got {len(group)}")

    # Verify every group element maps V into V (hence is a Gram-preserving permutation of V)
    for g in group:
        if any(_mvec(g, v) not in v_set for v in v_list):
            raise RuntimeError("group element failed to preserve V")

    orbit0 = {_mvec(g, v_list[0]) for g in group}
    if orbit0 != v_set:
        raise RuntimeError(f"orbit of v_0 has size {len(orbit0)}, expected 30")

    return {
        "group_order": len(group),
        "all_elements_verified_SO3_Qsqrt5": True,
        "all_elements_preserve_V": True,
        "orbit_of_v0_size": len(orbit0),
        "vertex_transitive_exact": True,
    }


def _build_icosidodecahedron_integer_witness(
    verts: Sequence[tuple[QSqrt5, QSqrt5, QSqrt5]],
    weights_9: Sequence[int],
) -> tuple[NDArray[np.int32], QSqrt5]:
    """Construct exact 30x30 integer witness W_{uv} = w(u . v) and exact Q(sqrt(5)) <W, H>."""
    if len(weights_9) != 9:
        raise ValueError(f"weights_9 must have length 9, got {len(weights_9)}")
    w_clean = tuple(_require_strict_int(w, f"weights_9[{i}]") for i, w in enumerate(weights_9))
    # Check exact Python-int column L1 norm BEFORE casting to int32 (multiplicities are [1,4,4,4,4,4,4,4,1])
    exact_col_l1 = abs(w_clean[0]) + 4 * sum(abs(w) for w in w_clean[1:8]) + abs(w_clean[8])
    if exact_col_l1 >= (1 << 30):
        raise ValueError(f"int32 overflow guard tripped: exact column L1 norm = {exact_col_l1} >= 2^30")
    w_map: Mapping[QSqrt5, int] = dict(zip(ICOSIDODECAHEDRON_EXACT_DOT_CLASSES, w_clean))

    w_mat = np.zeros((30, 30), dtype=np.int32)
    inner = _Q0
    for i, u in enumerate(verts):
        counts = [0] * 9
        for j, v in enumerate(verts):
            dot = _q5_dot(u, v)
            if dot not in w_map:
                raise RuntimeError(f"unexpected Gram entry {dot}")
            cls_idx = ICOSIDODECAHEDRON_EXACT_DOT_CLASSES.index(dot)
            counts[cls_idx] += 1
            w_uv = w_map[dot]
            w_mat[i, j] = w_uv
            h_uv = (_Q1 + dot) * Fraction(1, 2)
            inner = inner + h_uv * w_uv
        if counts != [1, 4, 4, 4, 4, 4, 4, 4, 1]:
            raise RuntimeError(f"vertex {i} had unexpected dot-class multiplicities {counts}")

    if not np.array_equal(w_mat, w_mat.T):
        raise RuntimeError("witness matrix W must be symmetric")
    max_col_l1 = int(np.max(np.sum(np.abs(w_mat.astype(np.int64)), axis=0)))
    if max_col_l1 >= (1 << 30):
        raise ValueError(f"int32 overflow guard tripped: max column L1 norm = {max_col_l1} >= 2^30")
    return w_mat, inner


def _verify_maximizing_subset_python_int(
    w_mat: NDArray[np.int32],
    a_bits: Sequence[int],
    expected_gamma_plus: int,
) -> tuple[int, int]:
    """Independent arbitrary-precision Python int verification of a^T W b*(a) == expected_gamma_plus."""
    if len(a_bits) != 30 or any(b not in (0, 1) for b in a_bits):
        raise ValueError("a_bits must be a 30-element binary sequence")
    total = 0
    b_count = 0
    for j in range(30):
        col_sum = 0
        for i in range(30):
            if a_bits[i]:
                col_sum += int(w_mat[i, j])
        if col_sum > 0:
            total += col_sum
            b_count += 1
    if total != expected_gamma_plus:
        raise RuntimeError(f"independent Python int check mismatch: {total} != {expected_gamma_plus}")
    return sum(a_bits), b_count


def _exact_gamma_plus_antipodal_free_3_14(w_mat: NDArray[np.int32]) -> tuple[int, tuple[int, ...], int]:
    """Exact int32 exhaustive enumeration over all 3^14 = 4,782,969 antipodal-free subsets with a[0]=1, a[15]=0.

    Requires verified antipodal-pair negativity: W[k, j] + W[k + 15, j] <= 0 for all k in 0..14, j in 0..29.
    """
    if not bool(np.all(w_mat[:15, :].astype(np.int64) + w_mat[15:, :].astype(np.int64) <= 0)):
        raise ValueError("antipodal-pair elimination condition W[k] + W[k+15] <= 0 is NOT satisfied")

    def _gen_table(pairs: Sequence[int]) -> NDArray[np.int32]:
        tbl = np.zeros((3 ** len(pairs), 30), dtype=np.int32)
        for idx in range(3 ** len(pairs)):
            tmp = idx
            acc = np.zeros(30, dtype=np.int32)
            for p_idx in pairs:
                d = tmp % 3
                tmp //= 3
                if d == 1:
                    acc += w_mat[p_idx]
                elif d == 2:
                    acc += w_mat[p_idx + 15]
            tbl[idx] = acc
        return tbl

    lo_tbl = _gen_table(range(1, 8))  # 3^7 = 2,187
    hi_tbl = _gen_table(range(8, 15))  # 3^7 = 2,187
    base = w_mat[0].copy()  # a[0] = 1, a[15] = 0

    best = 0
    best_hi = 0
    best_lo = 0
    checked_count = 0
    lo_len = int(len(lo_tbl))
    for h in range(len(hi_tbl)):
        sc = np.sum(np.maximum(0, lo_tbl + (base + hi_tbl[h])), axis=1, dtype=np.int64)
        checked_count += lo_len
        k = int(np.argmax(sc))
        val = int(sc[k])
        if val > best:
            best = val
            best_hi = h
            best_lo = k

    a_bits = [0] * 30
    a_bits[0] = 1
    tmp = best_lo
    for p_idx in range(1, 8):
        d = tmp % 3
        tmp //= 3
        if d == 1:
            a_bits[p_idx] = 1
        elif d == 2:
            a_bits[p_idx + 15] = 1
    tmp = best_hi
    for p_idx in range(8, 15):
        d = tmp % 3
        tmp //= 3
        if d == 1:
            a_bits[p_idx] = 1
        elif d == 2:
            a_bits[p_idx + 15] = 1
    return best, tuple(a_bits), checked_count


def _exact_gamma_plus_full_2_29(w_mat: NDArray[np.int32]) -> tuple[int, tuple[int, ...], int]:
    """Exact int32 exhaustive Gray-code enumeration over ALL 2^29 = 536,870,912 subsets with a[0]=1.

    Uses ONLY exact vertex-transitivity (ZERO antipodal elimination assumption, ZERO pruning).
    """
    m_low = 12  # 2^12 = 4,096 vectorized block
    m_hi = 29 - m_low  # 17 Gray-code bits -> 131,072 iterations * 4,096 = 536,870,912 subsets
    idx_l = np.arange(1 << m_low, dtype=np.uint32)[:, None]
    bits_l = ((idx_l >> np.arange(m_low, dtype=np.uint32)) & 1).astype(np.int32)
    low_sums = bits_l @ w_mat[1 : 1 + m_low]  # (4096, 30)
    w_hi = w_mat[1 + m_low :]  # (17, 30)

    hi_sum = w_mat[0].copy()  # a[0] = 1 fixed by exact vertex-transitivity
    gray_prev = 0
    best = 0
    best_hi_gray = 0
    best_lo_idx = 0
    checked_count = 0
    lo_len = int(len(low_sums))

    for step in range(1 << m_hi):
        if step > 0:
            gray = step ^ (step >> 1)
            diff = gray ^ gray_prev
            bit = diff.bit_length() - 1
            if gray & diff:
                hi_sum += w_hi[bit]
            else:
                hi_sum -= w_hi[bit]
            gray_prev = gray
        sc = np.sum(np.maximum(0, low_sums + hi_sum), axis=1, dtype=np.int64)
        checked_count += lo_len
        k = int(np.argmax(sc))
        val = int(sc[k])
        if val > best:
            best = val
            best_hi_gray = gray_prev
            best_lo_idx = k

    a_bits = [0] * 30
    a_bits[0] = 1
    for i in range(m_low):
        if (best_lo_idx >> i) & 1:
            a_bits[1 + i] = 1
    for i in range(m_hi):
        if (best_hi_gray >> i) & 1:
            a_bits[1 + m_low + i] = 1
    return best, tuple(a_bits), checked_count


@dataclass(frozen=True)
class Theorem7dQubitSeparationCertificate:
    """Exact algebraic + integer-enumerated certificate proving L_qubit > 3 = L_rebit."""

    witness_name: str
    enumeration_method: str
    subsets_exhaustively_checked: int
    weights_9: tuple[int, ...]
    icosahedral_group_order: int
    vertex_transitive_exact: bool
    antipodal_pair_elimination_verified: bool
    inner_product_qsqrt5_a: str
    inner_product_qsqrt5_b: str
    gamma_plus_exact_int: int
    rebit_universal_upper_bound_int: int
    ratio_qsqrt5_a: str
    ratio_qsqrt5_b: str
    ratio_decimal_lo: str
    ratio_decimal_hi: str
    ratio_float_lo: float
    strictly_exceeds_3_exact_algebraic: bool
    exact_integer_inequality_lhs: int
    exact_integer_inequality_rhs: int
    maximizing_subset_a_size: int
    maximizing_subset_b_size: int
    decimal_precision: int

    def to_dict(self) -> dict[str, object]:
        return {
            "witness_name": self.witness_name,
            "enumeration_method": self.enumeration_method,
            "subsets_exhaustively_checked": self.subsets_exhaustively_checked,
            "weights_9": list(self.weights_9),
            "icosahedral_group_order": self.icosahedral_group_order,
            "vertex_transitive_exact": self.vertex_transitive_exact,
            "antipodal_pair_elimination_verified": self.antipodal_pair_elimination_verified,
            "inner_product_qsqrt5_a": self.inner_product_qsqrt5_a,
            "inner_product_qsqrt5_b": self.inner_product_qsqrt5_b,
            "gamma_plus_exact_int": self.gamma_plus_exact_int,
            "rebit_universal_upper_bound_int": self.rebit_universal_upper_bound_int,
            "ratio_qsqrt5_a": self.ratio_qsqrt5_a,
            "ratio_qsqrt5_b": self.ratio_qsqrt5_b,
            "ratio_decimal_lo": self.ratio_decimal_lo,
            "ratio_decimal_hi": self.ratio_decimal_hi,
            "ratio_float_lo": self.ratio_float_lo,
            "strictly_exceeds_3_exact_algebraic": self.strictly_exceeds_3_exact_algebraic,
            "exact_integer_inequality_lhs": self.exact_integer_inequality_lhs,
            "exact_integer_inequality_rhs": self.exact_integer_inequality_rhs,
            "maximizing_subset_a_size": self.maximizing_subset_a_size,
            "maximizing_subset_b_size": self.maximizing_subset_b_size,
            "decimal_precision": self.decimal_precision,
            "epistemic_status": (
                "PROVED (EXACT Q(sqrt(5)) + EXACT INTEGER ENUMERATION, ZERO FLOAT64 IN TCB): "
                "Explicit 30x30 icosidodecahedron single-qubit linear witness proving L_qubit > 3 = L_rebit."
                if self.strictly_exceeds_3_exact_algebraic
                else (
                    "CERTIFIED EXACT RATIO <= 3 (EXACT Q(sqrt(5)) + EXACT INTEGER ENUMERATION): "
                    "Valid 30x30 icosidodecahedron witness, but ratio does NOT exceed L_rebit = 3."
                )
            ),
        }


def _certify_icosidodecahedron_witness(
    witness_name: str,
    weights_9: Sequence[int],
    *,
    use_antipodal_elimination: bool,
    prec: int = 36,
) -> Theorem7dQubitSeparationCertificate:
    prec_i = _require_strict_int(prec, "prec", min_value=16)
    verts = icosidodecahedron_exact_qsqrt5_vertices()
    sym = verify_icosidodecahedron_vertex_transitivity_qsqrt5(verts)
    w_mat, inner_q5 = _build_icosidodecahedron_integer_witness(verts, weights_9)

    antipodal_ok = bool(np.all(w_mat[:15, :].astype(np.int64) + w_mat[15:, :].astype(np.int64) <= 0))
    if use_antipodal_elimination:
        if not antipodal_ok:
            raise ValueError("use_antipodal_elimination=True requires W[k] + W[k+15] <= 0 for all antipodal pairs")
        gamma_plus, a_bits, checked = _exact_gamma_plus_antipodal_free_3_14(w_mat)
        method = "exact_int32_antipodal_free_3_pow_14"
    else:
        gamma_plus, a_bits, checked = _exact_gamma_plus_full_2_29(w_mat)
        method = "exact_int32_full_gray_2_pow_29"

    if gamma_plus <= 0:
        raise RuntimeError("gamma_+(W) must be strictly positive")
    a_sz, b_sz = _verify_maximizing_subset_python_int(w_mat, a_bits, gamma_plus)

    ratio_q5 = inner_q5 / gamma_plus
    gt3, lhs_i, rhs_i = ratio_q5.strictly_greater_than_rational(3)
    ratio_iv = ratio_q5.to_exact_decimal_interval(prec=prec_i)
    if gt3 and not (ratio_iv.lo > _THREE):
        raise RuntimeError("Decimal enclosure precision too coarse to certify ratio > 3")

    return Theorem7dQubitSeparationCertificate(
        witness_name=witness_name,
        enumeration_method=method,
        subsets_exhaustively_checked=checked,
        weights_9=tuple(int(w) for w in weights_9),
        icosahedral_group_order=int(sym["group_order"]),  # type: ignore[arg-type]
        vertex_transitive_exact=bool(sym["vertex_transitive_exact"]),
        antipodal_pair_elimination_verified=antipodal_ok,
        inner_product_qsqrt5_a=str(inner_q5.a),
        inner_product_qsqrt5_b=str(inner_q5.b),
        gamma_plus_exact_int=int(gamma_plus),
        rebit_universal_upper_bound_int=3 * int(gamma_plus),
        ratio_qsqrt5_a=str(ratio_q5.a),
        ratio_qsqrt5_b=str(ratio_q5.b),
        ratio_decimal_lo=str(ratio_iv.lo),
        ratio_decimal_hi=str(ratio_iv.hi),
        ratio_float_lo=_dec_to_float_down(ratio_iv.lo),
        strictly_exceeds_3_exact_algebraic=bool(gt3),
        exact_integer_inequality_lhs=lhs_i,
        exact_integer_inequality_rhs=rhs_i,
        maximizing_subset_a_size=a_sz,
        maximizing_subset_b_size=b_sz,
        decimal_precision=prec_i,
    )


def certify_theorem7d_antipodal_icosidodecahedron(
    *,
    weights_9: Sequence[int] = THEOREM_7D_ANTIPODAL_WEIGHTS,
    prec: int = 36,
) -> Theorem7dQubitSeparationCertificate:
    """Prove Theorem 7d(a): L_qubit >= (23*sqrt(5) + 15)/22 (~3.019526) > 3 = L_rebit (~0.2s)."""
    return _certify_icosidodecahedron_witness(
        "icosidodecahedron_30x30_antipodal_elimination",
        weights_9,
        use_antipodal_elimination=True,
        prec=prec,
    )


def certify_theorem7d_unrestricted_icosidodecahedron(
    *,
    weights_9: Sequence[int] = THEOREM_7D_UNRESTRICTED_WEIGHTS,
    prec: int = 36,
) -> Theorem7dQubitSeparationCertificate:
    """Prove Theorem 7d(b): L_qubit >= (2503*sqrt(5) - 907)/1540 (~3.045375) > 3 = L_rebit (full 2^29)."""
    return _certify_icosidodecahedron_witness(
        "icosidodecahedron_30x30_full_2_pow_29",
        weights_9,
        use_antipodal_elimination=False,
        prec=prec,
    )
