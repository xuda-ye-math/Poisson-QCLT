# Numerical Verification and Figures for the Quantitative CLT Papers

This directory (`QCLT-Codes/`) contains the companion code for the papers on the quantitative central limit theorem for underdamped Langevin dynamics on complete Riemannian manifolds:

- **`Paper/main.tex`**: Main paper establishing the $L^2(\mu)$ hypocoercive decay rate $\lambda$, asymptotic variance bounds, and quantitative CLT rate. The `rate/` directory computes and plots the decay rate $\lambda(K,\gamma)$ and its explicit lower bound.
- **`Sharp-12/main.tex`**: Companion paper (computer-assisted version) proving the explicit universal constant **$C = 12$** for the stationary quantitative CLT (Theorem 1), the extension to nonstationary initial laws in $L^{4/3}(\mu)$ with constant **$C = 18$** (Corollary 1, deduced analytically from Theorem 1), and sharpness for $K = 0$ (Lemmas 1–2). All mathematical derivations—including the auxiliary bounds used inside the verification scripts—are self-contained in Appendices A–F of `Sharp-12/main.tex`. The `julia/` directory verifies the reduced scalar inequality in Theorem 2 (Appendix F), with variable and function names aligned directly to the paper's notation (`Table~\ref{tab: map}`). (The purely analytic companion version `Sharp-82/main.tex`, with constant $C = 82$, requires no external verification.)

---

## Directory Structure

```text
QCLT-Codes/
├── README.md                              # Overview, directory map, verification summary, and usage
├── julia/                                 # Parallel exact interval verification for Sharp-12 (Theorem 2)
│   ├── run_all.sh                         # One-command runner (JULIA_WORKERS=16, --heap-size-hint=512M, MALLOC_ARENA_MAX=2)
│   ├── src/
│   │   ├── interval.jl                    # Exact integer fixed-point interval arithmetic (S = 10^24, small-int Iv reuse)
│   │   ├── geometry.jl                    # Geometry constants (inv_a, a0, a1, a4, a5, a6) on log(alpha) intervals
│   │   ├── coefficients.jl                # Bound functions (kbar, lbar, qstar, D_cap, M_n, ell_bar, H_bar, L3_bar, Sigma, Upsilon_qg)
│   │   ├── heat.jl                        # Heat-equation envelope (S_eps, kbar7_bound, L_star_bound)
│   │   ├── tail.jl                        # Case 8 (log(alpha) > 14: tail_bounds, tail_envelope, 52 finite intervals + n >= 85)
│   │   └── verify_all.jl                  # 16-worker batch-recycled verifier for Cases 1..8, cover checks, and sha256.txt
│   ├── test/
│   │   ├── test_moment_caps.jl            # Exact Rational{BigInt} check of 49 general + 69 LOCAL moment certificates
│   │   ├── test_kernel_moments.jl         # Exact Rational{BigInt} check of kernel moment polynomials P_2..P_5
│   │   ├── test_tables.jl                 # Exact Iv check of joint_terminal_table.txt (195 entries)
│   │   ├── test_kernel_tables.jl          # Float64 quadrature + explicit error-term check of signed & Gaussian kernel L^1 tables
│   │   └── test_heat.jl                   # Parallel exact Iv check of L_star_bound across all 20,083 pieces
│   ├── data/                              # Certified tables, rational moment certificates, Cases 1..7 pieces, tail.txt
│   └── logs/                              # Archived full-suite logs (unit_tests.log, verify_all.log, verify_all_summary.txt, sha256.txt)
└── rate/                                  # Decay-rate grids and figure generation for Paper (Theorem 1)
    ├── rate.jl                            # Computes lambda(K, gamma) and optimal gamma on a 401 x 401 grid
    ├── rate_lower.jl                      # Computes explicit lower bound on lambda(K, gamma) on the same grid
    ├── plot_rate.py                       # Generates rate.pdf / rate.png from the CSV grids
    ├── axes.csv, lambda_grid.csv, lambda_lower_grid.csv, optimal_gamma.csv, optimal_gamma_lower.csv
    └── rate.pdf, rate.png                 # Rendered decay-rate figures
```

---

## How to Run

### 1. Exact Interval Verification (`julia/`, Julia 1.13.4, Standard Library Only)

> **Long-time memory stability note**: In Julia 1.13.4, heavy `BigInt` churn inflates `Base.gc_live_bytes()` monotonically even across `GC.gc(true)`, which degrades automatic GC triggering over long runs. To guarantee completely flat memory usage over arbitrarily long runs, `verify_all.jl` spawns `JULIA_WORKERS=16` single-threaded worker processes (`MALLOC_ARENA_MAX=2`, `--heap-size-hint=512M`, `GC.gc(true)` + `malloc_trim(0)` every 5 pieces) and recycles each worker process every `JULIA_BATCH_SIZE=80` pieces so the OS reclaims 100% of worker memory. Across the entire 20.6-minute full run (including all 17,742 pieces of Case 4), total RSS stayed flat at **~7.5 GiB** (max single-worker RSS **< 0.75 GiB**).

```bash
# Run all 5 unit tests and full Cases 1..8 verification
bash julia/run_all.sh

# Or run individual components directly:
MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/test/test_moment_caps.jl
MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/test/test_kernel_moments.jl
MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/test/test_tables.jl
MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/test/test_kernel_tables.jl
JULIA_WORKERS=16 MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/test/test_heat.jl
JULIA_WORKERS=16 JULIA_BATCH_SIZE=80 MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/src/verify_all.jl
JULIA_WORKERS=16 JULIA_BATCH_SIZE=80 MALLOC_ARENA_MAX=2 julia -t 1 --heap-size-hint=512M julia/src/verify_all.jl 1 2 8
```

### 2. Decay-Rate Grid and Plot (`rate/`)

```bash
cd rate
julia rate.jl
julia rate_lower.jl
python3 plot_rate.py
```

---

## Verification Summary (`Sharp-12`, Theorem 2)

All scalar evaluations in `src/` and all unit tests except `test_kernel_tables.jl` use exact `BigInt` / `Rational{BigInt}` arithmetic with zero floating-point operations; `test_kernel_tables.jl` checks the three precomputed kernel $L^1$ tables in `Float64` using trapezoid quadrature with explicit analytic error bounds and a per-node rounding allowance of $10^{-9}$ (passing at refinement level 1 with relative margin $\ge 1.52 \times 10^{-4}$). All decimal upper bounds below are exact 15-decimal upward-rounded ceilings of the certified $10^{24}$-scaled fixed-point ratios, matching Tables 2–3 and Theorem 2 of `Sharp-12/main.tex`.

### Prerequisite Unit Tests (`julia/logs/unit_tests.log`)

| Test script | Verified object | Arithmetic | Result |
|---|---|---|---|
| `test_moment_caps.jl` | 49 general and 69 `LOCAL` rational PSD moment certificates | `Rational{BigInt}` | **PASS** |
| `test_kernel_moments.jl` | Kernel moment polynomials $P_2, \dots, P_5$ | `Rational{BigInt}` | **PASS** |
| `test_tables.jl` | `joint_terminal_table.txt` (195 entries) | Exact `Iv` (`BigInt`) | **PASS** |
| `test_kernel_tables.jl` | Signed and Gaussian kernel $L^1$ tables + `TABLE21` + `9817/10000` | `Float64` + error bounds | **PASS** (margin $\ge 1.52 \times 10^{-4}$) |
| `test_heat.jl` | Heat envelope `L_star_bound` across all 20,083 pieces (Cases 1–7) | Exact `Iv` (`BigInt`) | **PASS** (max $\le 11.999997780721201$) |

### Full End-to-End Cases 1–8 Verification (`julia/logs/verify_all.log`, `julia/logs/verify_all_summary.txt`)

Verified end-to-end on 2026-11-28 in **1239.45s** (16 workers, 0 failures, 0 mismatches, all checksums in `julia/logs/sha256.txt` verified):

| Case | $\log\alpha$ range | Cells | Pieces / Intervals | Cover | Wall time | Certified max ratio ($< 12$) |
|---:|---|---:|---:|---|---:|---|
| 1 | $[0, 1/2]$ | 68 | 88 | PASS | 35.20s | `11.993938454125794` |
| 2 | $[1/2, 1]$ | 13 | 13 | PASS | 6.99s | `11.831141008427512` |
| 3 | $[1, 2]$ | 267 | 1,031 | PASS | 62.00s | `11.999953635556820` |
| 4 | $[2, 3]$ | 3,762 | 17,742 | PASS | 1007.09s | `11.999997780721201` |
| 5 | $[3, 4]$ | 288 | 1,060 | PASS | 67.13s | `11.999033045050720` |
| 6 | $[4, 8]$ | 56 | 136 | PASS | 52.01s | `11.960042028071783` |
| 7 | $[8, 14]$ | 13 | 13 | PASS | 8.36s | `11.902514826080873` |
| 8 | $(14, \infty)$ | — | 52 + 1 | Exact | 0.20s | `11.671526467977446` |
| **Total / Max** | $[0, \infty)$ | **4,467** | **20,083 + 53** | **PASS** | **1239.45s** | **`11.999997780721201 < 12`** |

Bisecting the global worst cell (Case 4, piece 16,285) once in $\omega$ lowers its certified ratio below `11.975216812491`, confirming that `11.999998` reflects only the subdivision stopping threshold.
