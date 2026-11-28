# Quantitative Central Limit Theorem for Underdamped Langevin Dynamics on Riemannian Manifolds

Companion repository for two papers by **Xuda Ye** (Purdue University), **Yuliang Wang** (Duke University), and **Zhihan Zhang** (Université de Montréal):

1. **Main paper (`Paper/`)**: *Asymptotic Variance and Quantitative Central Limit Theorem for Underdamped Langevin Dynamics on Riemannian Manifolds*
   - Establishes an explicit $L^2(\mu)$ hypocoercive decay rate $\lambda$ under a Poincaré inequality ($m^{-1}$) and a Bakry–Émery curvature lower bound $\mathrm{Ric} + \nabla^2 U \ge -K$ ($K \ge 0$), bounds the normalized asymptotic variance $\mathbb{V}(\gamma)$ and mixing time $t_{\mathrm{mix}}(\gamma)$, and proves a quantitative central limit theorem in Wasserstein-1 distance at rate $t^{-1/2}$.
2. **Sharp-constant companion paper (`Sharp/`)**: *Sharp and Explicit Bound in Central Limit Theorem for Underdamped Langevin Dynamics*
   - Proves the explicit universal constant **$C = 12$** for the stationary quantitative CLT (Theorem 1), extends the bound to nonstationary initial laws with density in $L^{4/3}(\mu)$ with constant **$C = 18$** (Corollary 1, deduced analytically from Theorem 1), and establishes sharpness in $\gamma$ and $m$ for $K = 0$—matching the algebraic prefactor on $\mathbb{R}^d$ with a quadratic potential (Lemma 1) and proving the necessity of the logarithmic factor on a warped-product manifold (Lemma 2).
3. **Numerical verification and figures (`QCLT-Codes/`)**:
   - `QCLT-Codes/julia/`: Pure-Julia (standard library only) exact integer fixed-point interval verification (`S = 10^24`) certifying Theorem 2 of `Sharp/main.tex` across all `20,083` pieces over `4,467` cells ($0 \le \log\alpha \le 14$) and `53` tail intervals ($\log\alpha > 14$), with global maximum ratio $\le 11.999997780721201 < 12$, zero failures, and zero mismatches.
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
├── Sharp/                     # Sharp-constant paper (LaTeX source, bibliography, compiled PDF)
│   ├── main.tex
│   ├── main.pdf
│   └── references.bib
└── QCLT-Codes/                # Julia interval verification suite and decay-rate scripts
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
