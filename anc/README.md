# Reproducing the certificates

The paper is *Chern's conjecture for closed minimal hypersurfaces of the five-sphere* by Yi Yu. The three folders contain the companion gap verifier, the earlier scalar-polynomial checks and the lifted-jet checks. Run the commands from the indicated folder in a shell with the required Python environment active. Keep assertions enabled. The recorded environment used Python 3.12.15, NumPy 2.5.5 and python-flint 0.9.0. The low-range checks also used SymPy 1.14.0. The gap driver needs a C++17 compiler named `c++`. The replay commands use the saved rational witnesses.

## Companion gap $(4,6.4]$

Run in `anc/gap/`.

```sh
unset PYTHONOPTIMIZE
OMP_NUM_THREADS=2 python3 -B check_gap.py
```

`check_gap.py` checks the rational algebra, compiles `check_gap.cpp` and runs the outward-rounded interval search. The expected concluding line is

```text
COVERED cells=9518711 excluded=4592746 empty=166610 depth=38
```

The recorded companion-paper replay took 431.48 seconds. An author-side agent replayed the packaged verifier locally in 426.23 seconds. The C++ source SHA-256 is `639036bb92e8a3dc83977262f5fae6a7d67aff15e2f857e222548102815723db`. The included proof and `REPORT_CODEX_GAP.md` give the four-variable reduction and the meaning of the counts.

## Earlier exact certificates on $[5.7,8.05]$

Run in `anc/low/`.

```sh
sh run_all.sh "$(command -v python3)"
```

The manifest `certificates.json` contains 15 exact witnesses covering $[4.1,8.05]$, with 14 signs per witness. The manuscript uses $[5.7,8.05]$. The driver checks `SHA256SUMS`, compares the outputs with `out/` and ends with `ALL CHECKS PASSED; every output agrees with the recorded one`. The recorded Yu1 run takes two to three minutes. An author-side agent replayed the packaged checks locally in 145.94 seconds.

| Checker | Check |
| --- | --- |
| `check_triangle.py` | Integer Bernstein sign checks on triangles. Prints `ALL 210 CONDITIONS OF 15 CERTIFICATES PROVED (exact integer arithmetic)`. |
| `check_box.py` | Independent tensor-product Bernstein sign checks. Prints `ALL 210 CONDITIONS PROVED (exact integer arithmetic)`. |
| `check_symbolic.py` | Exact identity and polynomial comparisons using `paper_formulas.py`. |
| `check_examples.py` | Exact Clifford and Cartan examples. |
| `check_theorem1.py` | Exact identity checks in the 12 and 16 free variables. |

## Lifted-jet data and environment

The uncompressed high-range replay inputs occupy 152,652,934 bytes. The smaller manifests and all replay checkers are in `anc/high/`. The remaining data are in `high-data.tar.gz` (49,113,727 bytes). `SHA256SUMS` lists the loose inputs, `SHA256SUMS.data` lists every member of the archive, and `SHA256SUMS.archive` gives the archive digest. The archive members retain the names used by the checkers. The identical data are also available in the project sibling folder `chern_s5_hi_exact/` for local verification against `SHA256SUMS.data`.

The top-level `anc/SHA256SUMS` covers this guide. From `anc/high/`, verify and unpack before replaying:

```sh
shasum -a 256 -c SHA256SUMS
shasum -a 256 -c SHA256SUMS.archive
tar -xzf high-data.tar.gz
shasum -a 256 -c SHA256SUMS.data
unset PYTHONOPTIMIZE
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1
```

`exactfam.py` builds the polynomial families used by `check_exact.py`. `window5.py` replays the nearby extensions through the same entry point. `recorded/` contains the original high-range replay logs used for the reported outcomes.

## Closed slabs

From `anc/high/`, run `python3 -B -u check_exact.py --manifest MANIFEST` for each row.

| Manifest | Closed $S$-interval | Prisms | Expected conclusion | Task 6 replay time (s) |
| --- | --- | ---: | --- | ---: |
| `certificate.json` | $[8,71/6]$ | 3387 | `ALL 3387 PIECES CERTIFIED` | 934.8 |
| `certificate3_L.json` | $[71/6,239/20]$ | 2329 | `ALL 2329 PIECES CERTIFIED` | 881.2 |
| `certificate4_L.json` | $[239/20,1199/100]$ | 1192 | `ALL 1192 PIECES CERTIFIED` | 382.5 |
| `certificate5_L.json` | $[1199/100,2876401/239875]$ | 1440 | `EXACT strict L`, 1440 leaves | Not recorded |
| `certificate5_R.json` | $[11536806/960625,1201/100]$ | 1918 | `EXACT strict R`, 1918 leaves | Not recorded |
| `certificate4_R.json` | $[1201/100,302/25]$ | 1839 | `ALL 1839 PIECES CERTIFIED` | 663.0 |
| `certificate2.json` | $[302/25,303/25]$ | 1474 | `ALL 1474 PIECES CERTIFIED` | 380.8 |
| `certificate3_R15.json` | $[303/25,15]$ | 4855 | `ALL 4855 PIECES CERTIFIED` | 1620.7 |
| `certificate3_H.json` | $[15,\infty)$, using $0\leq1/S\leq1/15$ | 729 | `ALL 729 PIECES CERTIFIED` | 230.3 |

The author’s agents ran the recorded slab replays. The total is 19,163 prisms. The two extensions each use one time interval per spatial leaf. The intervals in `certificate5_L.json` and `certificate5_R.json` are also certified independently by the respective one-sided windows. The base manifest also replays `fixed_x_limit.json`, the dual separator at $S=95/8$. `recorded/replay6_prior.log` has the complete run output, including the five sub-slab counts for `certificate.json` (131, 174, 430, 1333 and 1319). REPORT_CODEX2–4 also record standalone replay times of 380.0 seconds for `certificate2.json`, 451.9 for `certificate3_L.json`, 757.2 for `certificate3_R15.json`, 170.4 for `certificate3_H.json`, 297.2 for `certificate4_L.json` and 425.0 for `certificate4_R.json`.

## Cartan endpoint at $S=12$

Run in `anc/high/`.

```sh
python3 -B balanced4.py fiber
python3 -B balanced4.py schur
python3 -B balanced4.py radius
python3 -B cover5.py
python3 -B far4.py --radius 1/4096
python3 -B audit4.py
python3 -B both5.py
```

| Data or checker | Exact check and expected output |
| --- | --- |
| `cartan4_balanced.json`, `balanced4.py fiber` | Eight fibre nullities $(2,0,1,0,0,1,0,0)$ and positive complements. `cartan4.py` builds the fibre and `endpoint4.py` supplies the quadratic-field arithmetic and Cartan jets. |
| `cartan4_balanced_schur.json`, `balanced4.py schur` and `radius` | Enlarged Schur pencils of sizes 21, 12 and 12. The remainder check covers $\lvert y-\sqrt2/2\rvert,z\leq2^{-26}$. Uses `schur4.py` and `radius4.py`. |
| `cartan5_sector0.json` through `cartan5_sector3.json`, `cover5.py` | 529, 562, 135 and 88 rectangles respectively, 1314 in all. Sector fields and congruences use `sector5.py` and `near4.py`. |
| `cartan4_exterior_4096.json`, `far4.py --radius 1/4096`, `audit4.py` | 2944 strict triangles and 11 skips. The audit checks that the skipped region is contained in the sector cover. The exterior code uses matrix routines from `away4.py`. |
| `both5.py` | Replays the exterior and four sectors with the extra $10^{-10}G_3$ term. The output `EXACT whole chamber: original global vector, GK coefficient 1, G3 coefficient 1/10000000000` implies the $c=1$ $G_K$-forcing inequality via positive semidefiniteness of $G_3$. The line `Equal coefficients for G3+GK: 1/10000000000` reports the equal-coefficient consequence. |

The agent reports record the exact outcomes and leaf counts for these checks. An author-side agent locally replayed the fibre, Schur and exterior coverage audit during packaging.

## One-sided transfer and right assembly

Use the same environment in `anc/high/`.

```sh
python3 -B audit6.py
python3 -B check6.py
python3 -B check_right6.py
```

`audit6.py` reports that the rational product audit passed at an interior point and a corner. The left run includes the Cartan fibre and a whole-chamber endpoint replay. The full right run ends with `EXACT full-chamber strict right window 12 < S <= 1201/100`. The following commands replay the right certificate in parts.

```sh
python3 -B check_right6.py --replay-exterior
python3 -B check_right6.py --replay-core
python3 -B check_right6.py --verify-assembly
```

| Manifest or data | Replay and expected counts |
| --- | --- |
| `certificate6_L.json` | `check6.py` concludes `ALL left residual pieces certified for S in [1199/100,12)`. `transfer6_exterior_L.json` has 2962 residual prisms and `transfer6_core_L.json` has 220 residual prism tests on 11 triangles, with multiplier bounds in `cartan6_local_bounds.json`. |
| `right6_outer.json` | `check_right6.py --replay-exterior` reports 3457 strict ordinary prisms and 12 central skips, radius `1/1024`. |
| `certificate6_R_local.json` | `check_right6.py --replay-core` checks 1600 central residual prism tests on 25 triangles via `transfer6_core_R.json` and `cartan6_right_bounds.json`. It reports `EXACT right window on the closed Cartan square of radius 1/1024`. |
| `cartan6_right_sector0.json` through `cartan6_right_sector3.json` | The same central replay checks 1047, 951, 121 and 111 radial-by-angular rectangles. It also checks the fibre, Schur pencils and signed kernel derivative from `cartan6_final_right_fiber.json`, `cartan6_final_right_schur.json` and `cartan6_final_right_slope.json`, using `coeff6_right_bundle3.json`. |
| `certificate6_R.json` | `check_right6.py --verify-assembly` matches the exterior and central radii and global-model digests. It reports `Assembled both exact right-hand pieces for 12 < S <= 1201/100`. |

`transfer6.py` implements the divided-difference residual and prism tests. `local6.py` recomputes the boxes of endpoint multipliers. The right-hand checker uses `right6.py` and `slope5.py` for the repaired coefficients and derivative, `right_outer6.py` for exterior positivity, and `right_sector6.py` for the endpoint square. The author’s agents ran the full left replay and the split right exterior, core and assembly replays. The logs in `recorded/replay6_L.log` and `recorded/replay6_R_*.log` give the successful outcomes and counts. An author-side agent also ran the product audit and right assembly metadata check locally during packaging. An independent local replay of the full `check_right6.py` command returned `EXACT full-chamber strict right window 12 < S <= 1201/100` in 37 minutes 58 seconds on an Apple M-series Mac mini with two threads.
