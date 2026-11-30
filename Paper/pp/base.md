---
namespace: base
imports:
  - manifold.md
---

# Standing Assumptions, Generator, and Core Metrics

This module states the three standing geometric and functional assumptions used throughout the repository, defines the underdamped Langevin generator $\mathcal L$, formulates weak and strong solutions to the Poisson equation together with the asymptotic variance, and fixes the Wasserstein-1 metric and universal-constant convention.

---

## 1. Standing Assumptions

Throughout all subsequent modules, the following three assumptions hold for the Riemannian manifold $\mathcal X$<sup>[riemannian_manifold](manifold.md#manifold::def::riemannian_manifold)</sup> and potential $U$, with fixed parameters $K \geqslant 0$ and $m > 0$.

<a id="base::as::manifold"></a>`as::manifold` << [manifold::def::riemannian_manifold](manifold.md#manifold::def::riemannian_manifold)

**Assumption (Manifold).**
The manifold $\mathcal X$ is a complete, connected, and oriented Riemannian manifold of dimension $d \geqslant 1$ without boundary.

<a id="base::as::curvature"></a>`as::curvature` << [manifold::def::differential_operators](manifold.md#manifold::def::differential_operators)

**Assumption (Curvature Lower Bound).**
Let $K \geqslant 0$. The potential $U \in C^\infty(\mathcal X)$ is bounded from below and satisfies the Bakry–Émery curvature lower bound (see [Bakry_Emery_1985](references.md#references::ref::Bakry_Emery_1985)):
$$
w \cdot \bigl(\operatorname{Ric} + \nabla^2 U\bigr)(x)\, w \geqslant -K |w|^2, \qquad \forall x \in \mathcal X,\quad w \in T_x\mathcal X.
$$

<a id="base::as::poincare"></a>`as::poincare` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [manifold::def::overdamped_operator](manifold.md#manifold::def::overdamped_operator)

**Assumption (Poincaré Inequality and Discrete Spectrum).**
Let $m > 0$. The function $e^{-U}$ is integrable with respect to the Riemannian volume $\mathrm{d}x$ of $\mathcal X$, so the Boltzmann measure $\mu$ and its marginal $\bar\mu$ are well defined. The Poincaré inequality holds for $\bar\mu$ with constant $m^{-1}$: for every $g \in C^1(\mathcal X) \cap L^2(\bar\mu)$ with $\nabla g \in L^2(\bar\mu)$,
$$
\mu\bigl((g - \mu(g))^2\bigr) \leqslant \frac{1}{m}\,\mu\bigl(|\nabla g|^2\bigr),
$$
where $m^{-1}$ is the smallest such constant. Moreover, the diffusion operator $\bar{\mathcal L}$ has a discrete spectrum in $L^2(\bar\mu)$ (which holds whenever $\mathcal X$ is compact, or on $\mathbb R^d$ when $\frac{1}{4}|\nabla U(x)|^2 - \frac{1}{2}\Delta U(x) \to \infty$ as $|x| \to \infty$; see [Bakry_Gentil_Ledoux_2014](references.md#references::ref::Bakry_Gentil_Ledoux_2014)).

---

## 2. Generator and Bilinear Form

<a id="base::def::generator"></a>`def::generator` << [manifold::def::phase_gradients](manifold.md#manifold::def::phase_gradients)

**Definition (Underdamped Langevin Generator).**
For a damping rate $\gamma > 0$, the differential generator of the underdamped Langevin dynamics on $T\mathcal X$ is
$$
\mathcal L := \mathcal A + \mathcal S,
\qquad
\mathcal A := v \cdot \nabla_x - \nabla U \cdot \nabla_v,
\qquad
\mathcal S := -\gamma v \cdot \nabla_v + \gamma \Delta_v.
$$
Here $\mathcal A$ is the generator of the Hamiltonian flow of the total energy $H(x,v) := U(x) + \frac{1}{2}|v|^2$ on $T\mathcal X$, and $\mathcal S$ is the velocity Ornstein–Uhlenbeck generator in $T_x\mathcal X$ at fixed position $x$. The formal $L^2(\mu)$-adjoint of $\mathcal L$ is $\mathcal L^* := -\mathcal A + \mathcal S$.

<a id="base::prop::generator_form"></a>`prop::generator_form` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::generator](#base::def::generator)

**Proposition (Antisymmetry of $\mathcal A$ and Bilinear Form of $\mathcal L$).**
For every $\psi_1 \in C_c^\infty(T\mathcal X)$ and every $\psi_2 \in C^1(T\mathcal X)$, the Hamiltonian operator $\mathcal A$ is antisymmetric in $L^2(\mu)$ and $\mathcal L$ satisfies
$$
\mu(\psi_1\,\mathcal A\psi_2) + \mu(\psi_2\,\mathcal A\psi_1) = 0,
\qquad
\mu\bigl((-\mathcal L\psi_1)\,\psi_2\bigr) = \mu(\psi_1\,\mathcal A\psi_2) + \gamma\,\mu(\nabla_v\psi_1 \cdot \nabla_v\psi_2).
$$
In particular, $\mu(\psi_1\,\mathcal L\psi_2) = \mu((\mathcal L^*\psi_1)\,\psi_2)$ whenever $\psi_2 \in C^2(T\mathcal X)$.

**Proof.**
The Hamiltonian flow $\Phi_t$ of $H(x,v) = U(x) + \frac{1}{2}|v|^2$ preserves both the energy $H$ and the Liouville volume $\mathrm{d}z = \mathrm{d}x\,\mathrm{d}v$, hence preserves $\mu$. Since $\psi_1$ has compact support, differentiating $\mu((\psi_1\psi_2) \circ \Phi_t) = \mu(\psi_1\psi_2)$ at $t = 0$ gives $\mu(\mathcal A(\psi_1\psi_2)) = 0$, which by the product rule is $\mu(\psi_1\,\mathcal A\psi_2) + \mu(\psi_2\,\mathcal A\psi_1) = 0$.

For the velocity operator, $\mathcal S\psi_1 = -\gamma\,\nabla_v^* \cdot (\nabla_v\psi_1)$<sup>[phase_gradients](manifold.md#manifold::def::phase_gradients)</sup>. Choosing a smooth cutoff $\chi \in C_c^\infty(T\mathcal X)$ equal to $1$ on $\operatorname{supp}(\psi_1)$ and applying [gaussian_ibp](manifold.md#manifold::prop::gaussian_ibp) to $\chi\psi_2$ and $W = \nabla_v\psi_1$ yields
$$
\mu\bigl((-\mathcal S\psi_1)\,\psi_2\bigr) = \gamma\,\mu\bigl((\chi\psi_2)\,\nabla_v^* \cdot (\nabla_v\psi_1)\bigr) = \gamma\,\mu\bigl(\nabla_v(\chi\psi_2) \cdot \nabla_v\psi_1\bigr) = \gamma\,\mu(\nabla_v\psi_1 \cdot \nabla_v\psi_2).
$$
Adding $\mu((-\mathcal A\psi_1)\,\psi_2) = \mu(\psi_1\,\mathcal A\psi_2)$ establishes the bilinear identity. When $\psi_2 \in C^2(T\mathcal X)$, applying [gaussian_ibp](manifold.md#manifold::prop::gaussian_ibp) to $\psi_1$ and $W = \nabla_v\psi_2$ gives $\gamma\,\mu(\nabla_v\psi_1 \cdot \nabla_v\psi_2) = -\mu(\psi_1\,\mathcal S\psi_2)$, and symmetry of the resulting expressions gives $\mu(\psi_1\,\mathcal L\psi_2) = \mu((-\mathcal A\psi_1 + \mathcal S\psi_1)\,\psi_2) = \mu((\mathcal L^*\psi_1)\,\psi_2)$. $\blacksquare$

---

## 3. Poisson Equation and Metric Definitions

<a id="base::def::weak_poisson"></a>`def::weak_poisson` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::generator](#base::def::generator)

**Definition (Weak and Strong Poisson Solutions and Asymptotic Variance).**
Let $f \in L^2(\bar\mu)$. A function $\phi \in L^2(\mu)$ is a **weak solution** to the Poisson equation $-\mathcal L\phi = f - \mu(f)$ if $\phi$ has a weak velocity gradient $\nabla_v\phi \in L^2(\mu)$<sup>[phase_gradients](manifold.md#manifold::def::phase_gradients)</sup> and for every $\psi \in C^1(T\mathcal X)$ with $\psi, \mathcal A\psi, \nabla_v\psi \in L^2(\mu)$,
$$
\mu(\phi\,\mathcal A\psi) + \gamma\,\mu(\nabla_v\phi \cdot \nabla_v\psi) = \mu\bigl((f - \mu(f))\,\psi\bigr).
$$
A smooth function $\phi \in C^\infty(T\mathcal X)$ is a **strong solution** if $-\mathcal L\phi = f - \mu(f)$ holds pointwise on $T\mathcal X$.

Given a weak solution $\phi$ of the Poisson equation for $f$, the **asymptotic variance** of $f$ is defined by
$$
\sigma_f^2 := 2\gamma\,\mu\bigl(|\nabla_v\phi|^2\bigr).
$$

<a id="base::def::wasserstein"></a>`def::wasserstein`

**Definition (Wasserstein-1 Distance).**
For probability distributions $\nu$ and $\nu'$ on $\mathbb R$ with finite first moments, the Wasserstein-1 distance is
$$
\mathcal W_1(\nu, \nu') := \inf\bigl\{\mathbb E|\xi - \xi'| : \mathrm{Law}(\xi) = \nu,\ \mathrm{Law}(\xi') = \nu'\bigr\},
$$
where the infimum ranges over all pairs of real-valued random variables $(\xi, \xi')$ with marginals $\nu$ and $\nu'$.

<a id="base::def::universal_constant"></a>`def::universal_constant`

**Definition (Universal Constant Convention).**
Throughout this repository, $C > 0$ denotes a universal numerical constant that may change from line to line. In particular, $C$ never depends on the dimension $d$, the Poincaré constant $m$, the curvature bound $K$, the damping rate $\gamma$, the test function $f$, the time $t$, or any auxiliary moment exponent $p$.
