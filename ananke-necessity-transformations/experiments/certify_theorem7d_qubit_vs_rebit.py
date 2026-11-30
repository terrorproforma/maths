"""Reproducible certification runner for Theorem 7d: Exact Proof that L_qubit > 3 = L_rebit.

Generates ``results/certify_theorem7d_qubit_vs_rebit.json`` certifying both:
  1. Theorem 7d(a): 30x30 icosidodecahedron antipodal-elimination witness
     w_1 = (-20, -7, -11, -7, 0, +7, +11, +2, -2) -> exact ratio (23*sqrt(5) + 15) / 22 (~3.019526) > 3
     verified by exact Q(sqrt(5)) arithmetic, exact |I| = 60 vertex-transitivity, and 3^14 enumeration.
  2. Theorem 7d(b): 30x30 icosidodecahedron unrestricted witness
     w_2 = (-50000, -698, -608, -762, +167, +1000, +499, +43, -332) -> exact ratio (2503*sqrt(5) - 907) / 1540 (~3.045375) > 3
     verified by exact Q(sqrt(5)) arithmetic, exact |I| = 60 vertex-transitivity, and full 2^29 enumeration.
  3. Cross-check of Theorem 7d(a) under full 2^29 enumeration (zero antipodal assumption).
"""

from __future__ import annotations

import json
from pathlib import Path
import time

from ananke import (
    THEOREM_7D_ANTIPODAL_WEIGHTS,
    certify_theorem7d_antipodal_icosidodecahedron,
    certify_theorem7d_unrestricted_icosidodecahedron,
)


def main() -> None:
    t_all = time.perf_counter()

    print("[1/3] Certifying Theorem 7d(a) (exact Q(sqrt(5)) + |I|=60 + antipodal-free 3^14)...", flush=True)
    t0 = time.perf_counter()
    c_a = certify_theorem7d_antipodal_icosidodecahedron(prec=36)
    print(
        f"      DONE in {time.perf_counter() - t0:.2f}s | gamma_+={c_a.gamma_plus_exact_int}, "
        f"ratio=({c_a.ratio_qsqrt5_a})+({c_a.ratio_qsqrt5_b})*sqrt(5) in [{c_a.ratio_decimal_lo[:14]}, {c_a.ratio_decimal_hi[:14]}] > 3",
        flush=True,
    )

    print("[2/3] Certifying Theorem 7d(b) (exact Q(sqrt(5)) + |I|=60 + full 2^29 = 536,870,912)...", flush=True)
    t0 = time.perf_counter()
    c_b = certify_theorem7d_unrestricted_icosidodecahedron(prec=36)
    print(
        f"      DONE in {time.perf_counter() - t0:.2f}s | gamma_+={c_b.gamma_plus_exact_int}, "
        f"ratio=({c_b.ratio_qsqrt5_a})+({c_b.ratio_qsqrt5_b})*sqrt(5) in [{c_b.ratio_decimal_lo[:14]}, {c_b.ratio_decimal_hi[:14]}] > 3",
        flush=True,
    )

    print("[3/3] Independent full 2^29 cross-check of Theorem 7d(a) (zero antipodal assumption)...", flush=True)
    t0 = time.perf_counter()
    c_a_full = certify_theorem7d_unrestricted_icosidodecahedron(weights_9=THEOREM_7D_ANTIPODAL_WEIGHTS, prec=36)
    assert c_a_full.gamma_plus_exact_int == c_a.gamma_plus_exact_int == 330
    print(
        f"      DONE in {time.perf_counter() - t0:.2f}s | full 2^29 gamma_+={c_a_full.gamma_plus_exact_int} == 330 [EXACT MATCH]",
        flush=True,
    )

    payload = {
        "theorem_7d_a_antipodal_3_pow_14": c_a.to_dict(),
        "theorem_7d_b_unrestricted_2_pow_29": c_b.to_dict(),
        "theorem_7d_a_independent_full_2_pow_29_cross_check": c_a_full.to_dict(),
        "bracket_summary": {
            "L_rebit_exact": "3",
            "L_qubit_lower_bound_7d_a_exact": "(23*sqrt(5) + 15) / 22",
            "L_qubit_lower_bound_7d_b_exact": "(2503*sqrt(5) - 907) / 1540",
            "L_qubit_lower_bound_decimal_lo": c_b.ratio_decimal_lo,
            "L_qubit_upper_bound_7c_decimal_hi": "3.7493037556",
            "strict_separation_L_qubit_gt_L_rebit_PROVED": True,
        },
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "certify_theorem7d_qubit_vs_rebit.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nALL 3 THEOREM 7d CHECKS PASSED in {time.perf_counter() - t_all:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
