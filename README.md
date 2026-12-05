# Quantitative Central Limit Theorem for Underdamped Langevin Dynamics on Riemannian Manifolds

Companion repository for papers by **Xuda Ye** (Purdue University), **Yuliang Wang** (Duke University), and **Zhihan Zhang** (Université de Montréal):

1. **Main paper (`Paper/`)**: *Asymptotic Variance and Quantitative Central Limit Theorem for Underdamped Langevin Dynamics on Riemannian Manifolds*
   - Establishes an explicit $L^2(\mu)$ hypocoercive decay rate $\lambda$ under a Poincaré inequality ($m^{-1}$) and a Bakry–Émery curvature lower bound $\mathrm{Ric} + \nabla^2 U \ge -K$ ($K \ge 0$), bounds the normalized asymptotic variance $\mathbb{V}(\gamma)$ and mixing time $t_{\mathrm{mix}}(\gamma)$, and proves a quantitative central limit theorem in Wasserstein-1 distance at rate $t^{-1/2}$.
2. **Pseudo Proofs formalization (`Pseudo-Proofs/`)**:
   - Modular, self-contained Markdown formalization of all definitions, assumptions, lemmas, theorems, and proofs of the main paper in the [Pseudo Proofs](https://github.com/xuda-ye-math/Pseudo-Proofs) format (see [Pseudo-Proofs/README.md](Pseudo-Proofs/README.md)).
3. **Sharp-constant companion paper — two coexisting versions (`Sharp-12/` and `Sharp-82/`)**: *Sharp and Explicit Bound in Central Limit Theorem for Underdamped Langevin Dynamics*
   - Both versions share the same setting, sharpness results for $K = 0$ (matching the algebraic prefactor on $\mathbb{R}^d$ with a quadratic potential in Lemma 1, and proving the necessity of the logarithmic factor on a warped-product manifold in Lemma 2), and formal overdamped limit; they differ only in the quantitative CLT proof and resulting explicit constant:
   - **`Sharp-12/` (computer-assisted proof)**: Proves the sharper explicit universal constant **$C = 12$** for the stationary quantitative CLT (Theorem 1) and **$C = 18$** for nonstationary initial laws with density in $L^{4/3}(\mu)$ (Corollary 1), certified by the Julia interval-arithmetic suite in `QCLT-Codes/julia/`.
   - **`Sharp-82/` (self-contained analytic proof)**: Proves the explicit universal constant **$C = 82$** for the stationary quantitative CLT (Theorem 1) and **$C = 88$** for nonstationary initial laws in $L^{4/3}(\mu)$ (Corollary 1) purely analytically, **requiring no external verification**.
4. **Numerical verification and figures (`QCLT-Codes/`)**:
   - `QCLT-Codes/julia/`: Pure-Julia (standard library only) exact integer fixed-point interval verification (`S = 10^24`) certifying Theorem 2 of `Sharp-12/main.tex` across all `20,083` pieces over `4,467` cells ($0 \le \log\alpha \le 14$) and `53` tail intervals ($\log\alpha > 14$), with global maximum ratio $\le 11.999997780721201 < 12$, zero failures, and zero mismatches. (Not needed for `Sharp-82/`.)
   - `QCLT-Codes/rate/`: Julia grid computations and Python plotting script generating the decay-rate figure (`rate.pdf`) used in `Paper/main.tex`.

---

## Repository Structure

```text
Poisson-QCLT/
├── README.md                  # Repository overview
├── .gitignore                 # Ignores LaTeX aux files while retaining archived Julia logs
├── Paper/                     # Main paper (LaTeX source, bibliography, figure, compiled PDF)
│   ├── main.tex
│   ├── main.pdf
│   ├── references.bib
│   └── figures/rate.pdf
├── Pseudo-Proofs/             # Modular Pseudo Proofs formalization of Paper/ (10 Markdown modules)
│   ├── README.md
│   └── *.md
├── Sharp-12/                  # Sharp-constant paper, C = 12 (computer-assisted proof; source, bib, PDF)
│   ├── main.tex
│   ├── main.pdf
│   └── references.bib
├── Sharp-82/                  # Sharp-constant paper, C = 82 (purely analytic proof, no external verification)
│   ├── main.tex
│   ├── main.pdf
│   └── references.bib
└── QCLT-Codes/                # Julia interval verification suite (for Sharp-12) and decay-rate scripts
    ├── README.md              # Detailed code documentation and verification summary
    ├── julia/                 # Exact interval verification (src/, test/, data/, logs/, run_all.sh)
    └── rate/                  # Decay-rate grids and plot_rate.py
```

---

## Reproducing the Numerical Verification

All verification scripts use **Julia 1.13.4** with the standard library only. To run all five prerequisite unit tests and the full Cases 1–8 verification:

```bash
cd QCLT-Codes
bash julia/run_all.sh
```

`run_all.sh` defaults to `JULIA_WORKERS=16` single-threaded worker processes with `MALLOC_ARENA_MAX=2`, `--heap-size-hint=512M`, and 80-piece worker batch recycling (keeping total RSS flat near `7.5 GiB` and finishing all `20,083` pieces and `53` tail intervals in ~21 minutes). See [QCLT-Codes/README.md](QCLT-Codes/README.md) for individual test commands, verification tables, and SHA-256 checksums (`QCLT-Codes/julia/logs/sha256.txt`).

To regenerate the decay-rate grids and figure for `Paper/`:

```bash
cd QCLT-Codes/rate
julia rate.jl
julia rate_lower.jl
python3 plot_rate.py
```

---

## Pseudo Proofs Formalization and Review Token Usage

`Pseudo-Proofs/` provides a complete modular [Pseudo Proofs](https://github.com/xuda-ye-math/Pseudo-Proofs) version of the main paper (`Paper/main.tex`), organized into an acyclic dependency graph of Markdown modules with typed semantic anchors (`def::`, `as::`, `prop::`, `lem::`, `thm::`, `cor::`) and expanded intermediate proof steps (see [Pseudo-Proofs/README.md](Pseudo-Proofs/README.md)).

To compare LLM proof-verification cost between the monolithic LaTeX source (`Paper/main.tex`) and the modular Pseudo Proofs format (`Pseudo-Proofs/`), two independent mathematical correctness reviews were run in parallel with matched prompts on the same model (`gemini-4-neon-high`), each reading only its assigned target:

| Metric | `Paper/main.tex` (LaTeX source) | `Pseudo-Proofs/` (Pseudo Proofs) | Difference (`Pseudo-Proofs/` vs. `main.tex`) |
| :--- | ---: | ---: | ---: |
| Source size on disk | 187,736 bytes (1 file) | 213,105 bytes (10 files) | +13.5% |
| LLM turns (`read_file` calls) | 8 turns (6 calls) | 4 turns (10 calls) | −50.0% turns |
| Wall-clock time | 641 s (10m 41s) | 544 s (9m 4s) | −15.1% |
| Context size at verification turn | 80,771 | 92,744 | +14.8% |
| Uncached input (`input_tokens`) | 98,254 | 167,539 | +70.5% |
| Cache read (`cache_read_tokens`) | 388,324 | 122,308 | −68.5% |
| Total prompt (`input + cache_read`) | 486,578 | 289,847 | −40.4% |
| Output + thinking (`output_tokens`) | 83,530 | 75,283 | −9.9% |
| **Grand total (`input + cache_read + output`)** | **570,108** | **365,130** | **−36.0%** |

Despite `Pseudo-Proofs/` being 13.5% larger on disk due to explicit intermediate derivations, the modular layout reduced total token consumption by **36.0%** (365k vs. 570k), cut verification thinking/output tokens by **9.9%**, and finished **15.1%** faster.
