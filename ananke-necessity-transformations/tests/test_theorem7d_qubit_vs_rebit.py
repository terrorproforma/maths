"""Exact algebraic, exhaustive-enumeration, fail-closed, and hostile-context tests for Theorem 7d (L_qubit > 3 = L_rebit)."""

from __future__ import annotations

from decimal import Context, Decimal, ROUND_DOWN, ROUND_UP, localcontext
from fractions import Fraction
import json
from pathlib import Path

import pytest

from ananke import (
    THEOREM_7D_ANTIPODAL_WEIGHTS,
    THEOREM_7D_UNRESTRICTED_WEIGHTS,
    QSqrt5,
    certify_theorem7d_antipodal_icosidodecahedron,
    certify_theorem7d_unrestricted_icosidodecahedron,
    icosidodecahedron_exact_qsqrt5_vertices,
    verify_icosidodecahedron_vertex_transitivity_qsqrt5,
)


def test_icosidodecahedron_exact_qsqrt5_geometry_and_so3_transitivity() -> None:
    """All 30 vertices are exact unit vectors in Q(sqrt(5))^3, paired antipodally, and
    the exact 60-element chiral icosahedral group I subset SO(3, Q(sqrt(5))) acts transitively."""
    verts = icosidodecahedron_exact_qsqrt5_vertices()
    assert len(verts) == 30
    assert len(set(verts)) == 30
    for k in range(15):
        u, nu = verts[k], verts[k + 15]
        assert (u[0] + nu[0], u[1] + nu[1], u[2] + nu[2]) == (QSqrt5.of(0), QSqrt5.of(0), QSqrt5.of(0))

    sym = verify_icosidodecahedron_vertex_transitivity_qsqrt5(verts)
    assert sym["group_order"] == 60
    assert sym["all_elements_verified_SO3_Qsqrt5"] is True
    assert sym["all_elements_preserve_V"] is True
    assert sym["orbit_of_v0_size"] == 30
    assert sym["vertex_transitive_exact"] is True


def test_theorem7d_antipodal_icosidodecahedron_and_hostile_decimal_contexts() -> None:
    """Theorem 7d(a): exact Q(sqrt(5)) + 3^14 antipodal-elimination proof of
    L_qubit >= (23*sqrt(5) + 15)/22 (~3.019526) > 3 = L_rebit, invariant under hostile Decimal contexts."""
    ref = certify_theorem7d_antipodal_icosidodecahedron(prec=36)
    assert ref.subsets_exhaustively_checked == 3**14
    assert ref.icosahedral_group_order == 60
    assert ref.vertex_transitive_exact is True
    assert ref.antipodal_pair_elimination_verified is True
    assert ref.inner_product_qsqrt5_a == "225"
    assert ref.inner_product_qsqrt5_b == "345"
    assert ref.gamma_plus_exact_int == 330
    assert ref.rebit_universal_upper_bound_int == 990
    assert ref.ratio_qsqrt5_a == "15/22"
    assert ref.ratio_qsqrt5_b == "23/22"
    assert ref.strictly_exceeds_3_exact_algebraic is True
    assert ref.exact_integer_inequality_lhs == 2645
    assert ref.exact_integer_inequality_rhs == 2601
    assert Decimal(ref.ratio_decimal_lo) > Decimal("3.0195256")
    assert Decimal(ref.ratio_decimal_hi) < Decimal("3.0195257")
    assert Decimal.from_float(ref.ratio_float_lo) <= Decimal(ref.ratio_decimal_lo)

    # Hostile ambient Decimal contexts (Fable 5.2 standard)
    with localcontext(Context(prec=1, rounding=ROUND_DOWN)):
        h1 = certify_theorem7d_antipodal_icosidodecahedron(prec=36)
    with localcontext(Context(prec=2, Emin=-4, Emax=4)):
        h2 = certify_theorem7d_antipodal_icosidodecahedron(prec=36)
    with localcontext(Context(prec=1, rounding=ROUND_UP)):
        h3 = certify_theorem7d_antipodal_icosidodecahedron(prec=36)
    assert h1 == ref
    assert h2 == ref
    assert h3 == ref


def test_theorem7d_unrestricted_full_2_pow_29_and_antipodal_cross_check() -> None:
    """Theorem 7d(b): exact Q(sqrt(5)) + full 2^29 (=536,870,912) exact integer proof of
    L_qubit >= (2503*sqrt(5) - 907)/1540 (~3.045375) > 3 = L_rebit, plus independent full 2^29
    cross-check of Theorem 7d(a) confirming gamma_+(W_1) == 330 with zero antipodal assumption."""
    cert_b = certify_theorem7d_unrestricted_icosidodecahedron(prec=36)
    assert cert_b.subsets_exhaustively_checked == (1 << 29)
    assert cert_b.icosahedral_group_order == 60
    assert cert_b.vertex_transitive_exact is True
    assert cert_b.inner_product_qsqrt5_a == "-13605"
    assert cert_b.inner_product_qsqrt5_b == "37545"
    assert cert_b.gamma_plus_exact_int == 23100
    assert cert_b.rebit_universal_upper_bound_int == 69300
    assert cert_b.ratio_qsqrt5_a == "-907/1540"
    assert cert_b.ratio_qsqrt5_b == "2503/1540"
    assert cert_b.strictly_exceeds_3_exact_algebraic is True
    assert cert_b.exact_integer_inequality_lhs == 31325045
    assert cert_b.exact_integer_inequality_rhs == 30547729
    assert Decimal(cert_b.ratio_decimal_lo) > Decimal("3.0453754")
    assert Decimal(cert_b.ratio_decimal_hi) < Decimal("3.0453755")

    # Independent full 2^29 cross-check of the antipodal-elimination witness (no antipodal assumption!)
    cross_a = certify_theorem7d_unrestricted_icosidodecahedron(weights_9=THEOREM_7D_ANTIPODAL_WEIGHTS, prec=36)
    assert cross_a.gamma_plus_exact_int == 330
    assert cross_a.ratio_qsqrt5_a == "15/22"
    assert cross_a.ratio_qsqrt5_b == "23/22"

    # Verify committed JSON matches certified 7d(b) & 7d(a) exactly, and 7d(b) Decimal enclosure is hostile-context invariant
    json_path = Path(__file__).resolve().parent.parent / "results" / "certify_theorem7d_qubit_vs_rebit.json"
    saved = json.loads(json_path.read_text(encoding="utf-8"))
    assert saved["theorem_7d_b_unrestricted_2_pow_29"] == cert_b.to_dict()
    assert saved["theorem_7d_a_independent_full_2_pow_29_cross_check"] == cross_a.to_dict()

    ratio_b_q5 = QSqrt5.of(Fraction(-907, 1540), Fraction(2503, 1540))
    ref_iv = ratio_b_q5.to_exact_decimal_interval(prec=36)
    with localcontext(Context(prec=1, rounding=ROUND_DOWN)):
        h1_iv = ratio_b_q5.to_exact_decimal_interval(prec=36)
    with localcontext(Context(prec=2, Emin=-4, Emax=4)):
        h2_iv = ratio_b_q5.to_exact_decimal_interval(prec=36)
    assert ref_iv == h1_iv == h2_iv
    assert str(ref_iv.lo) == cert_b.ratio_decimal_lo
    assert str(ref_iv.hi) == cert_b.ratio_decimal_hi


def test_theorem7d_fail_closed_validation() -> None:
    """Reject non-int parameters, bools, wrong weight lengths, antipodal violations, and non-separating PROVED labels."""
    with pytest.raises(TypeError):
        certify_theorem7d_antipodal_icosidodecahedron(prec=True)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        certify_theorem7d_antipodal_icosidodecahedron(prec=36.0)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        certify_theorem7d_antipodal_icosidodecahedron(weights_9=(1, 2, 3))
    # Violates w(0) + w(0) <= 0 (unrestricted weights have w(0) = +167 > 0)
    with pytest.raises(ValueError, match="antipodal"):
        certify_theorem7d_antipodal_icosidodecahedron(weights_9=THEOREM_7D_UNRESTRICTED_WEIGHTS)
    # Overflow guard (checked in exact Python int before int32 cast!)
    with pytest.raises(ValueError, match="overflow"):
        certify_theorem7d_antipodal_icosidodecahedron(weights_9=(-2 * 10**9, 0, 0, 0, 0, 0, 0, 0, 0))
    with pytest.raises(ValueError, match="overflow"):
        certify_theorem7d_antipodal_icosidodecahedron(weights_9=(-(10**100), 0, 0, 0, 0, 0, 0, 0, 0))
    # Non-separating witness (ratio == 2 <= 3) must NOT emit a "PROVED ... L_qubit > 3" status (Fable 5.2 M1)
    weak = certify_theorem7d_antipodal_icosidodecahedron(weights_9=(-1, 0, 0, 0, 0, 0, 0, 0, 1), prec=36)
    assert weak.strictly_exceeds_3_exact_algebraic is False
    assert weak.ratio_qsqrt5_a == "2" and weak.ratio_qsqrt5_b == "0"
    assert "proving L_qubit > 3" not in str(weak.to_dict()["epistemic_status"])
    assert "does NOT exceed L_rebit = 3" in str(weak.to_dict()["epistemic_status"])
    # QSqrt5 rational comparison edge cases
    assert QSqrt5.of(Fraction(15, 22), Fraction(23, 22)).strictly_greater_than_rational(3) == (True, 2645, 2601)
    assert QSqrt5.of(3, 0).strictly_greater_than_rational(3)[0] is False
