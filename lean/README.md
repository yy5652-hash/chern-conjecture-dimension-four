# Lean confirmation

The case S > 4 of the main theorem was proved in Lean 4 as an independent confirmation; the proof in the paper does not depend on it.

- Theorem: `Chern4.IndiaMain.chern4_main`. Hypotheses: M a nonempty compact Hausdorff smooth 4-manifold without boundary, f : M → S⁵ a smooth minimal immersion, S = tr A² constant equal to s, s > 4. Conclusion: s = 12 and at every point the principal curvatures are, up to order, √2+1, √2−1, 1−√2, −1−√2 (Cartan's spectrum). The identification of the image (Münzner, Takagi) and the cases S ≤ 4 are not formalized.
- Toolchain: Lean 4.36.0 (611c117), Mathlib fc4f59e577feb1a4956671bc04ac18aaaf8cd842.
- Assembled 5 December 2026, 12:41:59 UTC, in a fresh process importing only the final module. The 116,572 build products of the 70,849-module import closure agree under SHA-256 with those of the original build.
- `#print axioms chern4_main`: `propext`, `Classical.choice`, `Quot.sound` and 42,111 auxiliary axioms produced by `native_decide` (each states that one Boolean computation, compiled and executed, returned `true`; trusting them means trusting the Lean compiler and runtime). `sorryAx` does not occur. Counts by family: [`axioms_summary.txt`](axioms_summary.txt); the paper's Appendix A.6 maps each family to the part of Theorem F it checks.
- Sources, final build products, SHA-256 lists of the whole closure and the axiom log: Zenodo, file `chern4-lean-assembly-1205.zip` in [doi:10.5281/zenodo.24865343](https://doi.org/10.5281/zenodo.24865343) (326 MB, too large for GitHub). The complete set of build products (176.5 GB) is available on request.
- Rebuilding needs Lean 4.36.0, Mathlib at the commit above and, on Linux, `vm.max_map_count` ≥ 200,000.
