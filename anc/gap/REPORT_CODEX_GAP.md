# Uniform gap certificate

## Result

**The certified constant is $c=8/5=1.6$.** For every complete minimal hypersurface $M^n\subset S^{n+1}(1)$ without boundary and with constant $S>n$, the result is the strict inequality $S>8n/5$.

The final executable covered the full interval $0\le\tau\le1/3$ at $t_0=3/8$, including both endpoints. Monotonicity of the certified bounds covers all $0<t\le3/8$. This single run handles all integers $n\ge3$. The proof handles $n=1,2$ directly.

~~~text
COVERED cells=9518711 excluded=4592746 empty=166610 depth=38
~~~

The counts give 4,759,356 leaves and satisfy the full binary-tree identity $9{,}518{,}711=2(4{,}592{,}746+166{,}610)-1$. Every leaf was discharged by an infeasibility check or a strict upper bound. The additional exact-algebra checks in the delivered Python driver all passed.

The proof and the integer interval program use $k=7/5$ in $F=S f_4/4-k f_3^2/6$. The pointwise argument applies to complete minimal hypersurfaces of the unit sphere with constant $S>n$, including closed ones. Its only maximum-principle input is the standard Omori–Yau theorem. In dimensions one and two the hypotheses $S>n$ cannot hold.

The four spectral variables in the certificate are a largest absolute normalized principal curvature (oriented to be positive), its spectrum's third and fourth power sums, and $\tau=1/n$. At each box the program chooses a single set of multipliers for the Laplacian and symmetric Hessian bounds. It checks the three-distinct cubic components and all repeated-index components separately. The finite-dimensional trace estimate for the repeated components is (5) in [the proof](PROOF_gap.md). The gradient constraint and the Hankel estimates for the fifth and sixth moments further reduce their allowed size.

## Reproduction

Run in this directory with Python available on PATH.

~~~sh
OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B check_gap.py
~~~

The [Python driver](check_gap.py) checks the Gram contractions, all 15 entries of the degree-two multiplier matrix, the gradient projection for a nonzero cubic row, and the scalar and repeated-triple expansions with exact fractions. It also checks that the three-dimensional Cartan data saturate the two-row projection with both sides equal to $3/8$. It compiles the [interval verifier](check_gap.cpp) with the local C++17 compiler, runs a single-threaded proof, and deletes the temporary build directory.

All interval endpoints are integers in units of $2^{-22}$. Multiplication, division and squaring round outward by integer quotient and remainder. A square root is bracketed by integer square comparisons, with a floating-point initial guess used only to locate the starting integer. The endpoint-range check keeps each magnitude below $2^{31}$ before multiplication, so products fit in signed 64-bit arithmetic. The SHA-256 of the delivered C++ source is `639036bb92e8a3dc83977262f5fae6a7d67aff15e2f857e222548102815723db`. A rebuild of that source was byte-identical to the successful full-run executable on this machine (executable SHA-256 `3787285982fb8aa87ad28d9253ca82d0fe5747f0fa9890c512d8bee9dfc752cb`). A failed box or arithmetic exception gives a nonzero exit. The depth limit cannot produce a passing certificate.

## Scope of the evidence

The written derivation and exhaustive interval calculation establish the stated implication. The gap is strict at its certified endpoint. The calculation does not identify an optimal gap or classify hypersurfaces above it.

The directory supplied the local study and its scripts, but no copy of arXiv:2610.05276v2. The pointwise identities and cubic estimates used here are derived in the proof. No external lookup, installation, code from the paper, or assumption about the precise wording of its numbered lemmas enters the certificate. The saved numerical pseudo-jets were not used to prove exclusion. Independent review of the manuscript and verifier remains outstanding.
