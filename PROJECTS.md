# Project registry

**Repository:** `terrorproforma/maths`  
**Maintainer and principal author:** Angus Muffatti

This file records the canonical project structure. The repository README remains the live top-level index; this registry defines where new work belongs.

## Canonical research roots

### Mathematics

- [`chairman-counterexample/`](chairman-counterexample/) — machine-dependent weighted-chairman counterexample and strengthened lower bounds.
- [`detector-chains/`](detector-chains/) — detector-chain lower bounds, $m^* = 3$, $\kappa_3 \ge 1.221604$, $\kappa_4 \ge 1.292151$ & certified ladder through $\kappa_{12} \ge 1.469711$ ($m=4q \to 1.602247$), all-3-rows-varying $\kappa_3 \le 3/2$ subclasses (Proportional-Pair & online Rank-1-Masked Binary via 24-vertex $Q_{3/2}$), $\kappa \ge 1 + \ln 2$, $\kappa_m \le m - 1$ (BFS-Box Trapping), sign-separated reservoir & partner-ignition $1 + \ln 2$ kills (`frontier_next/`, `frontier_v2/`, `frontier_v3/`, `frontier_v4/`, `frontier_v5/`, `frontier_v6/`).
- [`chairman-small-rows/`](chairman-small-rows/) — machine-dependent chairman assignment with few rows: proof that the bound `D` holds and is optimal for two rows ($\kappa_2 = 1$); search data for three and four rows.
- [`subtree-shuffling-counterexample/`](subtree-shuffling-counterexample/) — fixed-parameter obstruction to the subtree-shuffling conjecture.
- [`planar-cost-lower-bound/`](planar-cost-lower-bound/) — planar cost-preserving unsplittable-flow lower bound and corollaries.
- [`ananke-necessity-transformations/`](ananke-necessity-transformations/) — ANANKE v0–v7+: operational Hankel core, Karpelevič Markov Theorem, exact universal linear constants ($\mathcal{L}_{\mathrm{rebit}} = 3 < 3.045375 \le \mathcal{L}_{\mathrm{qubit}} \le 3.749304 < 3.75 < 12/\pi$, strict complex-vs-real qubit separation via Theorem 7d on the 30-vertex icosidodecahedron + direct 3D Abel inversion Theorem 7c), semigroup-composition locking & Theorem 8 multi-state TV-overlap coupling breaking the half-mass barrier, 36-digit Schmidt–Lévy $S^2/S^1$ enclosures, Newton-accelerated zero-float64-TCB finite-shot single-qubit $N \ge 9$ ($L=7$) & $N \ge 10$ ($L=8$) / B-spline $N \ge 8$, plus interactive visual guide (103/103 tests).

### Physics

- [`chronometric-emergence/`](chronometric-emergence/) — chronometric shear, scale locking, QCD thresholds, cosmology and nonequilibrium transport. Self-contained stages live under `chronometric-emergence/projects/`; the current adversarial evidence layer is `chronometric-emergence/frontier-evidence-v2/`.
- [`theoretical-physics-program/`](theoretical-physics-program/) — the TP-00 through TP-16 programme. Each TP project has its own self-contained directory inside the programme root so the dependency graph remains coherent without scattering one programme across the repository root.
- [`bns-prompt-collapse-jet-replication/`](bns-prompt-collapse-jet-replication/) — reduced-order visual surrogate and full-fidelity GRMHD replication campaign scaffolding (Hayashi et al., PRL 134, 211407, 2025).

## Archived combined packages

- [`2026-rounding-counterexamples/`](2026-rounding-counterexamples/) and [`2026-dgg-and-chairman-counterexamples/`](2026-dgg-and-chairman-counterexamples/) are retained for provenance and are superseded by the per-result folders.
- [`_bootstrap/`](_bootstrap/) is migration staging only and is not a canonical location for new work.

## Rule for new work

A genuinely independent project receives its own stable project directory. A stage that is intrinsically part of an existing programme receives its own self-contained subdirectory inside that programme root. In either case, source, code, data, results, provenance and status must be committed to GitHub before the work is considered durably stored.
