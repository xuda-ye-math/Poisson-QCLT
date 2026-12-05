# Quantitative Central Limit Theorem for Underdamped Langevin Dynamics on Manifolds — Pseudo Proofs

This repository presents a modular, self-contained Pseudo Proofs (PP) formalization of the main results and complete proofs from *Quantitative Central Limit Theorem for Underdamped Langevin Dynamics on Manifolds*.

Starting from a complete, connected, oriented Riemannian manifold $\mathcal X$ without boundary carrying a smooth potential $U$ satisfying a Bakry–Émery curvature lower bound $\operatorname{Ric} + \nabla^2 U \geqslant -K$ and a Poincaré inequality with spectral gap $m > 0$ and discrete spectrum for $\bar{\mathcal L} = \Delta - \nabla U \cdot \nabla$, we establish:

1. **Hypocoercive $L^2(\mu)$, $L^{4/3}(\mu)$, and $L^4(\mu)$ semigroup decay** with an explicit rate $\lambda(\gamma, m, K)$ via a space-time divergence equation in the eigenbasis of $\bar{\mathcal L}$ ([decay.md](decay.md)).
2. **Poisson equation regularity, sharp asymptotic variance bounds, overdamped comparison, and mean-square error rates** for time averages ([poisson.md](poisson.md)).
3. **Structural properties and exact models of the normalized variance $\mathbb V(\gamma)$**, including monotonicity in $\gamma$, low-friction divergence, the quadratic potential, and the flat torus ([variance.md](variance.md)).
4. **Two-sided equivalence between the $L^2(\mu)$ mixing time $t_{\mathrm{mix}}(\gamma)$ and $\mathbb V(\gamma) + \gamma^{-1}$** via an imaginary-axis resolvent estimate ([mixing.md](mixing.md)).
5. **A quantitative central limit theorem in Wasserstein-1 distance** at rate $t^{-1/2}$ with explicit dependence on $\gamma$, $m$, and $K$ and no dependence on dimension or $\sigma_f^2$ ([qclt.md](qclt.md)).

---

## Module Dependency Graph

The eight mathematical modules form a strictly acyclic dependency DAG (external literature citations live in [references.md](references.md)):

```mermaid
flowchart TD
    manifold["manifold.md"]
    base["base.md"]
    dynamics["dynamics.md"]
    decay["decay.md"]
    poisson["poisson.md"]
    variance["variance.md"]
    mixing["mixing.md"]
    qclt["qclt.md"]

    manifold --> base
    manifold --> dynamics
    base --> dynamics
    dynamics --> decay
    decay --> poisson
    poisson --> variance
    decay --> mixing
    poisson --> mixing
    variance --> mixing
    decay --> qclt
    poisson --> qclt
    variance --> qclt
```

*(Transitive imports of `manifold.md`, `base.md`, and `dynamics.md` into higher modules are declared in each file's YAML frontmatter and omitted above for clarity.)*

---

## File Overview

| File | Namespace | Role & Key Items |
| :--- | :--- | :--- |
| [references.md](references.md) | `references` | External bibliography entries cited across proofs (`ref::Bakry_Emery_1985` through `ref::Wei_2021`). |
| [manifold.md](manifold.md) | `manifold` | Riemannian geometry on $\mathcal X$ and $T\mathcal X$, Boltzmann measure $\mu$, $\bar{\mathcal L}$, Bochner identity, velocity gradients, and Gaussian splitting: `def::riemannian_manifold`, `def::differential_operators`, `def::boltzmann_measure`, `def::overdamped_operator`, `prop::position_ibp`, `prop::bochner_identity`, `def::phase_gradients`, `prop::gaussian_ibp`, `def::velocity_average`, `prop::velocity_splitting`. |
| [base.md](base.md) | `base` | Standing assumptions, generator $\mathcal L = \mathcal A + \mathcal S$, weak/strong Poisson solutions, asymptotic variance, Wasserstein-1 metric: `as::manifold`, `as::curvature`, `as::poincare`, `def::generator`, `prop::generator_form`, `def::weak_poisson`, `def::wasserstein`, `def::universal_constant`. |
| [dynamics.md](dynamics.md) | `dynamics` | Parallel-frame construction of $(Z_t)_{t \geqslant 0}$, well-posedness and $C_c^\infty(T\mathcal X)$ core, domain identities, stationary Itô formula, hypoelliptic smoothness, and velocity-flip reversal symmetry: `def::uld`, `def::mixing_time`, `lem::well_posedness`, `lem::domain`, `def::flip`, `lem::reversal`. |
| [decay.md](decay.md) | `decay` | Eigenbasis of $-\bar{\mathcal L}$ and Hessian bound, single-mode divergence equation, time-window integral, explicit $L^2(\mu)$ decay rate, mixing-time upper bound, and $L^{4/3}/L^4$ interpolation: `def::time_sobolev`, `def::decay_rate`, `prop::root_monotone`, `lem::eigenfunctions`, `lem::mode`, `lem::window`, `thm::decay`, `cor::mixing_upper`, `lem::lp_decay`. |
| [poisson.md](poisson.md) | `poisson` | $L^2/L^4$ resolvent bounds, position Poisson equation, Poisson regularity, asymptotic variance upper/lower bounds, overdamped comparison, and mean-square error bounds: `def::poisson_integral`, `lem::resolvent`, `lem::position_poisson`, `thm::poisson`, `lem::variance_lower`, `cor::variance`, `prop::overdamped_comparison`, `cor::second_moment`. |
| [variance.md](variance.md) | `variance` | Normalized variance $\mathbb V(\gamma)$, Green–Kubo correlation identity, monotonicity and low-friction divergence, and exact formulas on quadratic potentials and flat tori: `def::normalized_variance`, `prop::variance_correlation`, `thm::properties`, `lem::quadratic`, `lem::torus`. |
| [mixing.md](mixing.md) | `mixing` | Complexified imaginary-axis resolvent estimate in terms of $\mathbb V(\gamma)$ and two-sided equivalence of $t_{\mathrm{mix}}(\gamma)$ with $\mathbb V(\gamma) + \gamma^{-1}$: `def::axis_resolvent`, `lem::axis`, `thm::mixing`. |
| [qclt.md](qclt.md) | `qclt` | Moment bounds for $f$ and higher Poisson correctors, block decorrelation of time integrals, cubic-phase KdV smoothing kernels, and the Wasserstein-1 quantitative CLT: `def::clt_quantities`, `prop::scale_bounds`, `def::higher_correctors`, `lem::moments`, `lem::decorrelation`, `def::cubic_kernel`, `lem::kernels`, `thm::clt`. |

---

## Reading Order

1. [manifold.md](manifold.md) — geometric and Gaussian analytical toolkit on $\mathcal X$ and $T\mathcal X$.
2. [base.md](base.md) — standing assumptions, generator $\mathcal L$, Poisson equation, and core metric definitions.
3. [dynamics.md](dynamics.md) — construction of $(Z_t)_{t \geqslant 0}$, generator core, domain calculus, and time-reversal symmetry.
4. [decay.md](decay.md) — explicit hypocoercive decay of $(e^{t\mathcal L})_{t \geqslant 0}$ in $L^2(\mu)$, $L^{4/3}(\mu)$, and $L^4(\mu)$.
5. [poisson.md](poisson.md) — Poisson solution regularity, asymptotic variance estimates, and mean-square error bounds.
6. [variance.md](variance.md) — structural properties and exact models for the normalized variance $\mathbb V(\gamma)$.
7. [mixing.md](mixing.md) and [qclt.md](qclt.md) (independent branches after [variance.md](variance.md)) — mixing-time equivalence and quantitative Wasserstein-1 central limit theorem.

---

## Proof-Review Token Consumption Benchmark

Side-by-side token usage from two independent mathematical correctness reviews run in parallel with matched prompts on the same model (`gemini-4-neon-high`), auditing the monolithic LaTeX source (`../Paper/main.tex`) versus this modular PP directory (`Pseudo-Proofs/`):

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
