# Ancillary files

These files belong to the paper "On closed minimal hypersurfaces of the five-sphere with constant scalar curvature" by Yi Yu.

## How to run

    sh run_all.sh /path/to/python

The script checks the SHA-256 checksums, runs the five programs below one after the other, compares each output
with the recorded one in `out/`, and stops with a nonzero status at the first failure. The new outputs are
written to `run_out/`. Every program refuses `python -O`. A full run takes two to three minutes and uses one process.

Needed: Python 3.9 or newer with sympy, numpy and python-flint.
The recorded outputs were made with Python 3.12.15, sympy 1.14.0, numpy 2.5.5 and python-flint 0.9.0.
numpy is used only for arrays of Python integers.

`run_all.sh` starts every program in Python's isolated mode (`python -I`). In this mode the user site-packages
directory and `PYTHONPATH` are ignored, so packages installed with `pip install --user` may not be found.
Install the three packages in a virtual environment and pass its interpreter to the script, for example
`sh run_all.sh /path/to/venv/bin/python`.

## Files

| File | Purpose | Used by the proof |
|---|---|---|
| `certificates.json` | the 15 certificates: exact fractions `p/q` for all coefficients and interval ends | yes (Theorem 4) |
| `check_triangle.py` | exact checker 1: Bernstein coefficients on the triangle x >= y >= z >= 0 | yes, for Theorem 4; one of the two checkers is enough |
| `check_box.py` | exact checker 2: tensor-product Bernstein coefficients on a box. Written by the Claude referee | yes, for Theorem 4; one of the two checkers is enough |
| `paper_formulas.py` | the formulas for s, w, c, t_l and M_d in Section 6 of the paper | no (used by the next two programs) |
| `check_symbolic.py` | exact identities: B1, B2 (terms without second derivatives), the formula for Theta; equality of the 210 polynomials of checker 1, checker 2 and the paper; the failure of the other form of B1 | confirms hand derivations |
| `check_examples.py` | exact test on Cartan's hypersurface and the two Clifford hypersurfaces | no (sanity check) |
| `check_theorem1.py` | exact identities in the proof of Theorem 1, in 12 + 16 variables; it uses no other file | confirms hand derivations |
| `out/` | recorded outputs (without timings) | |

## The certificates

`certificates.json` lists, for every certificate, an interval for S, the degree d, and entries
`[name, p, i, j, "num/den"]`. Such an entry is the coefficient of f3^i K^j in the polynomial `name_p`,
where `name` is a, b, rho or tau (p = 0,...,3) or omega or nu (p = 0). Coefficients that are not listed are 0.

Certificates 3-15 were found as double-precision numbers. Each of them is stored here as the exact rational value
of that double. Only this reading is verified here. Certificates 1 and 2 have denominators that divide 16.
Certificate 3 has the coefficients of the first certificate of our earlier notes, and its interval is larger here
([53/10, 61/10] instead of [57/10, 61/10]). In a small file of fractions there is nothing to round, so the result
does not depend on how a program reads decimal numbers.

Both checkers test exactly that the intervals cover [41/10, 161/20] without gaps. For every certificate, they
prove 14 strict polynomial inequalities with integer Bernstein coefficients and exact subdivision.
Floating-point numbers are not used in any of the programs.

`check_triangle.py` prints `name:triangles/depth` and `check_box.py` prints `name:boxes/depth` for each condition.
Checker 1 numbers the principal curvatures from 1, and checker 2 from 0.
