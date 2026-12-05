# Chern's Conjecture Is True in Dimension Four

**Every closed minimal hypersurface of S⁵ with constant S is isoparametric.** If S > 4, then S = 12 and the hypersurface has Cartan's principal curvatures. The case S > 4 is also confirmed in Lean 4.

📄 **[Read the paper (PDF)](main.pdf)** (version 7, 37 pages) · [Zenodo](https://doi.org/10.5281/zenodo.24865343) · every certificate and checker is in [`anc/`](anc/) and can be replayed by anyone · Lean confirmation: [`lean/`](lean/).

Paper title: *Isoparametricity of closed minimal hypersurfaces of the five-sphere with constant scalar curvature*.

**Yi Yu**, New York University

Zenodo: [doi:10.5281/zenodo.24865343](https://doi.org/10.5281/zenodo.24865343) (paper v7, certificate package v1.0, Lean archive; all versions: [doi:10.5281/zenodo.24704387](https://doi.org/10.5281/zenodo.24704387)). arXiv version in preparation (math.DG).

Let $M^4$ be a closed minimally immersed hypersurface of the unit sphere $\Sph^5$ with constant squared norm $S$ of its second fundamental form. We prove that if $S>4$, then $S=12$ and the immersion has Cartan's isoparametric spectrum. Together with the classical cases $S=0$ and $S=4$, this gives the dimension-four case of Chern's conjecture. The proof is written so that every step can be checked by hand; the computations appear only as a final confirmation. It uses a dimension-independent gap and exact certificates for the remaining values of $S$. The certificates use an integral of a divergence built from $129$ vector fields and a quadratic form on a $94$-dimensional lifted jet space. Bernstein subdivision verifies its sign by exact arithmetic. Near $S=12$, one-sided transfer identities combine a positive semidefinite endpoint form with a positive definite polynomial residual. A separate equality argument at $S=12$ fixes the spectrum. The reciprocal parameter $1/S$ includes every finite $S\geq15$ in one compact verification domain.

**Files**
- `main.pdf` and `main.tex` (single-file source, identical to the arXiv submission)
- `lean/`: what the Lean development proves, its axioms, and where the archive is
- `anc/`: scripts, recorded outputs and SHA-256 checksums; see `anc/README.md` for the replay command.

**AI use.** Anthropic Claude Code (Claude Opus 5.5) and OpenAI Codex (GPT-6.2) were used for derivations, scripts, checks and writing; OpenAI ChatGPT (GPT-6 Pro) for referee reports and literature checks; DeepSeek for applying the agreed referee edits. The author is responsible for the content.

**License.** The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts and data in `anc/`: MIT (see `LICENSE`).
