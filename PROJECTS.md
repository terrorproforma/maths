# Project registry

**Repository:** `terrorproforma/maths`  
**Maintainer and principal author:** Angus Muffatti

This file records the canonical project structure. The repository README remains the live top-level index; this registry defines where new work belongs.

## Canonical research roots

### Mathematics

- [`chairman-counterexample/`](chairman-counterexample/) — machine-dependent weighted-chairman counterexample and strengthened lower bounds.
- [`detector-chains/`](detector-chains/) — detector-chain lower bounds, $m^* = 3$, $\kappa_3 \ge 1.221604$, $\kappa_4 \ge 1.292151$ & unified ladder ($\kappa_5, \kappa_7, \kappa_8$), $\kappa_3$ subclass bounds ($\le 1$, $\le 3/2$), $\kappa \ge 1 + \ln 2$, $\kappa_m \le m - 1$ (BFS-Box Trapping), certified $0 \notin \mathrm{conv}(R_n)$ up to $1 + \ln 2$, and two-sided potential $\Psi_*$ (`frontier_next/`, `frontier_v2/`, `frontier_v3/`, `frontier_v4/`, `frontier_v5/`).
- [`chairman-small-rows/`](chairman-small-rows/) — machine-dependent chairman assignment with few rows: proof that the bound `D` holds and is optimal for two rows ($\kappa_2 = 1$); search data for three and four rows.
- [`subtree-shuffling-counterexample/`](subtree-shuffling-counterexample/) — fixed-parameter obstruction to the subtree-shuffling conjecture.
- [`planar-cost-lower-bound/`](planar-cost-lower-bound/) — planar cost-preserving unsplittable-flow lower bound and corollaries.
- [`ananke-necessity-transformations/`](ananke-necessity-transformations/) — ANANKE v0–v6: operational Hankel core, Karpelevič Markov Theorem, exact universal linear constants ($\mathcal{L}_{\mathrm{rebit}} = 3$, $\mathcal{L}_{\mathrm{qubit}} \le 12/\pi < 4$), semigroup-composition locking, 36-digit Schmidt–Lévy $S^2/S^1$ enclosures, short-depth single-qubit $N \ge 10$ ($L=8$) & zero-float64-TCB finite-shot $N \ge 9$ ($L=6$) / B-spline $N \ge 8$, plus interactive visual guide.

### Physics

- [`chronometric-emergence/`](chronometric-emergence/) — chronometric shear, scale locking, QCD thresholds, cosmology and nonequilibrium transport. Self-contained stages live under `chronometric-emergence/projects/`; the current adversarial evidence layer is `chronometric-emergence/frontier-evidence-v2/`.
- [`theoretical-physics-program/`](theoretical-physics-program/) — the TP-00 through TP-16 programme. Each TP project has its own self-contained directory inside the programme root so the dependency graph remains coherent without scattering one programme across the repository root.
- [`bns-prompt-collapse-jet-replication/`](bns-prompt-collapse-jet-replication/) — reduced-order visual surrogate and full-fidelity GRMHD replication campaign scaffolding (Hayashi et al., PRL 134, 211407, 2025).

## Archived combined packages

- [`2026-rounding-counterexamples/`](2026-rounding-counterexamples/) and [`2026-dgg-and-chairman-counterexamples/`](2026-dgg-and-chairman-counterexamples/) are retained for provenance and are superseded by the per-result folders.
- [`_bootstrap/`](_bootstrap/) is migration staging only and is not a canonical location for new work.

## Rule for new work

A genuinely independent project receives its own stable project directory. A stage that is intrinsically part of an existing programme receives its own self-contained subdirectory inside that programme root. In either case, source, code, data, results, provenance and status must be committed to GitHub before the work is considered durably stored.
