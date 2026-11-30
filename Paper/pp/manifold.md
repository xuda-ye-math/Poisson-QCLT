---
namespace: manifold
imports: []
---

# Riemannian Manifold and Tangent Bundle Toolkit

This module collects the geometric definitions, differential operators, Boltzmann measures, and Gaussian velocity calculus on a Riemannian manifold $\mathcal X$ and its tangent bundle $T\mathcal X$.

---

## 1. Riemannian Manifold and Operators on Position

<a id="manifold::def::riemannian_manifold"></a>`def::riemannian_manifold`

**Definition (Riemannian Manifold, Tangent Bundle, and Function Spaces).**
Let $\mathcal X$ be a smooth Riemannian manifold of dimension $d$ without boundary. For each $x \in \mathcal X$, $T_x\mathcal X$ denotes the tangent space at $x$, equipped with the Riemannian inner product $a \cdot b$ and norm $|a| = (a \cdot a)^{1/2}$ for $a, b \in T_x\mathcal X$. The tangent bundle is $T\mathcal X$, with states written $z = (x,v)$ for $x \in \mathcal X$ and $v \in T_x\mathcal X$.

Let $\mathrm{d}x$ denote the Riemannian volume measure on $\mathcal X$, let $\mathrm{d}v$ denote the Lebesgue measure on the Euclidean space $T_x\mathcal X$, and define the phase-space volume measure $\mathrm{d}z := \mathrm{d}x\,\mathrm{d}v$ on $T\mathcal X$. The spaces $C^\infty(\mathcal X)$ and $C^\infty(T\mathcal X)$ consist of smooth real-valued functions on $\mathcal X$ and $T\mathcal X$; $C_c^\infty(\mathcal X)$ and $C_c^\infty(T\mathcal X)$ consist of compactly supported smooth functions; $C^1(\mathcal X)$ and $C^1(T\mathcal X)$ consist of continuously differentiable functions.

<a id="manifold::def::differential_operators"></a>`def::differential_operators` << [def::riemannian_manifold](#manifold::def::riemannian_manifold)

**Definition (Gradient, Hessian, Laplacian, and Ricci Curvature).**
For a smooth function $g$ on $\mathcal X$, $\nabla g$ denotes its Riemannian gradient, $\nabla^2 g$ denotes its Hessian with respect to the Levi-Civita connection, and $\Delta g := \operatorname{tr}(\nabla^2 g)$ denotes its Laplace–Beltrami operator. At each $x \in \mathcal X$, both $\nabla^2 g(x)$ and the Ricci curvature $\operatorname{Ric}(x)$ are symmetric linear maps on $T_x\mathcal X$. For any symmetric linear map $A$ on $T_x\mathcal X$, its Hilbert–Schmidt norm is defined by $|A|^2 := \operatorname{tr}(A^2)$.

<a id="manifold::def::boltzmann_measure"></a>`def::boltzmann_measure` << [def::riemannian_manifold](#manifold::def::riemannian_manifold)

**Definition (Boltzmann Distribution and $L^p$ Spaces).**
Let $U \in C^\infty(\mathcal X)$ be a potential such that $\int_{\mathcal X} e^{-U(x)}\,\mathrm{d}x < \infty$. The Boltzmann probability distribution $\mu$ on $T\mathcal X$ and its position marginal $\bar\mu$ on $\mathcal X$ are defined by
$$
\mu(\mathrm{d}x\,\mathrm{d}v) = \bar\mu(\mathrm{d}x)\,(2\pi)^{-d/2} e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v,
\qquad
\bar\mu(\mathrm{d}x) = \frac{e^{-U(x)}\,\mathrm{d}x}{\int_{\mathcal X} e^{-U(y)}\,\mathrm{d}y}.
$$
Under $\mu$, given the position $x$, the velocity $v$ follows the standard Gaussian distribution on $T_x\mathcal X$.

We denote integration against $\mu$ by $\mu(\psi) := \int_{T\mathcal X} \psi\,\mathrm{d}\mu$. Every function $g$ on $\mathcal X$ is also regarded as the function $(x,v) \mapsto g(x)$ on $T\mathcal X$ with expectation $\mu(g) = \int_{\mathcal X} g\,\mathrm{d}\bar\mu$.

For $p \geqslant 1$, $L^p(\mu)$ is the space of measurable functions or fields $\psi$ on $T\mathcal X$ with finite norm $\|\psi\|_{L^p(\mu)} := \mu(|\psi|^p)^{1/p}$, and $L^p(\bar\mu)$ is the corresponding space on $\mathcal X$ with $\|g\|_{L^p(\bar\mu)} = \|g\|_{L^p(\mu)}$.

<a id="manifold::def::overdamped_operator"></a>`def::overdamped_operator` << [def::differential_operators](#manifold::def::differential_operators), [def::boltzmann_measure](#manifold::def::boltzmann_measure)

**Definition (Elliptic Diffusion Operator on Position).**
The elliptic diffusion operator on $\mathcal X$ associated with $\bar\mu$ is defined on $C^2(\mathcal X)$ by
$$
\bar{\mathcal L} := \Delta - \nabla U \cdot \nabla.
$$

<a id="manifold::prop::position_ibp"></a>`prop::position_ibp` << [def::boltzmann_measure](#manifold::def::boltzmann_measure), [def::overdamped_operator](#manifold::def::overdamped_operator)

**Proposition (Integration by Parts for $\bar{\mathcal L}$).**
For every $g_1 \in C_c^\infty(\mathcal X)$ and $g_2 \in C^1(\mathcal X)$,
$$
\mu\bigl((-\bar{\mathcal L} g_1)\,g_2\bigr) = \mu(\nabla g_1 \cdot \nabla g_2).
$$
In particular, $\mu(\bar{\mathcal L} g_1) = 0$ and $\bar{\mathcal L}$ is symmetric on $C_c^\infty(\mathcal X)$ in $L^2(\bar\mu)$.

**Proof.**
By the product rule for the Riemannian divergence, $\operatorname{div}(e^{-U}\nabla g_1) = e^{-U}(\Delta g_1 - \nabla U \cdot \nabla g_1) = e^{-U}\bar{\mathcal L} g_1$. Since $g_1$ has compact support on the boundaryless manifold $\mathcal X$, the divergence theorem yields
$$
\int_{\mathcal X} (\bar{\mathcal L} g_1)\, g_2\, e^{-U}\,\mathrm{d}x
= \int_{\mathcal X} \operatorname{div}(e^{-U}\nabla g_1)\, g_2\,\mathrm{d}x
= -\int_{\mathcal X} (\nabla g_1 \cdot \nabla g_2)\, e^{-U}\,\mathrm{d}x.
$$
Dividing by $\int_{\mathcal X} e^{-U}\,\mathrm{d}x$ gives $\mu((-\bar{\mathcal L} g_1)g_2) = \mu(\nabla g_1 \cdot \nabla g_2)$. Setting $g_2 = 1$ gives $\mu(\bar{\mathcal L} g_1) = 0$, and symmetry on $C_c^\infty(\mathcal X)$ follows from symmetry of the right-hand side in $g_1$ and $g_2$. $\blacksquare$

<a id="manifold::prop::bochner_identity"></a>`prop::bochner_identity` << [def::differential_operators](#manifold::def::differential_operators), [def::overdamped_operator](#manifold::def::overdamped_operator)

**Proposition (Bochner Formula for $\bar{\mathcal L}$).**
Every $g \in C^\infty(\mathcal X)$ satisfies the Bochner identity
$$
\frac{1}{2}\,\bar{\mathcal L}|\nabla g|^2 = |\nabla^2 g|^2 + \nabla g \cdot \nabla\bar{\mathcal L} g + \nabla g \cdot (\operatorname{Ric} + \nabla^2 U)\,\nabla g.
$$

**Proof.**
This is the classical Bochner–Weitzenböck identity for the weighted Laplacian $\bar{\mathcal L} = \Delta - \nabla U \cdot \nabla$; see Equation (1.16.4) of [Bakry_Gentil_Ledoux_2014](references.md#references::ref::Bakry_Gentil_Ledoux_2014). $\blacksquare$

---

## 2. Horizontal and Vertical Calculus on the Tangent Bundle

<a id="manifold::def::phase_gradients"></a>`def::phase_gradients` << [def::riemannian_manifold](#manifold::def::riemannian_manifold), [def::boltzmann_measure](#manifold::def::boltzmann_measure)

**Definition (Position Gradient, Velocity Gradient, and Gaussian Adjoint Divergence).**
A field $W$ on $T\mathcal X$ assigns to each state $(x,v) \in T\mathcal X$ a tangent vector $W(x,v) \in T_x\mathcal X$. For a differentiable function $\psi$ on $T\mathcal X$:

1. The **velocity gradient** $\nabla_v\psi(x,v) \in T_x\mathcal X$ is the Euclidean gradient of $v \mapsto \psi(x,v)$ on $T_x\mathcal X$, and $\Delta_v\psi(x,v)$ is the Euclidean Laplacian of $v \mapsto \psi(x,v)$.
2. The **position gradient** $\nabla_x\psi(x,v) \in T_x\mathcal X$ is defined for every $w \in T_x\mathcal X$ by
   $$
   w \cdot \nabla_x\psi(x,v) := \left.\frac{\mathrm{d}}{\mathrm{d}s}\,\psi\bigl(\mathfrak c(s), \mathfrak q(s)\bigr)\right|_{s=0},
   $$
   where $\mathfrak c$ is a smooth curve in $\mathcal X$ with $\mathfrak c(0) = x$ and $\mathfrak c'(0) = w$, and $\mathfrak q(s) \in T_{\mathfrak c(s)}\mathcal X$ is the Levi-Civita parallel transport of $v$ along $\mathfrak c$ (Section II.4 of [Sakai_1996](references.md#references::ref::Sakai_1996)). For a function $g$ of position alone, $\nabla_x g = \nabla g$ and $\nabla_v g = 0$; for $\psi(x,v) = v \cdot \nabla g(x)$, $\nabla_x(v \cdot \nabla g) = \nabla^2 g\,v$ and $\nabla_v(v \cdot \nabla g) = \nabla g$.
3. For a field $W$ differentiable in $v$, $\nabla_v \cdot W$ denotes the Euclidean divergence of $W(x,\cdot)$ on $T_x\mathcal X$, and its formal Gaussian adjoint is
   $$
   \nabla_v^* \cdot W := -\nabla_v \cdot W + v \cdot W.
   $$
4. A function $\psi \in L^2(\mu)$ has a **weak velocity gradient** $\nabla_v\psi \in L^2(\mu)$ if $\mu(\psi\,\nabla_v^* \cdot W) = \mu(\nabla_v\psi \cdot W)$ for every smooth compactly supported field $W$ on $T\mathcal X$.

<a id="manifold::prop::gaussian_ibp"></a>`prop::gaussian_ibp` << [def::boltzmann_measure](#manifold::def::boltzmann_measure), [def::phase_gradients](#manifold::def::phase_gradients)

**Proposition (Gaussian Integration by Parts in Velocity).**
For every $\psi \in C_c^1(T\mathcal X)$ and every continuous field $W$ on $T\mathcal X$ that is continuously differentiable in the velocity,
$$
\mu(\psi\,\nabla_v^* \cdot W) = \mu(\nabla_v\psi \cdot W).
$$

**Proof.**
Fix $x \in \mathcal X$. Since $\psi(x,\cdot)$ is continuously differentiable with compact support on the Euclidean space $T_x\mathcal X$, integration by parts against the standard Gaussian density $(2\pi)^{-d/2} e^{-|v|^2/2}\,\mathrm{d}v$ yields
$$
\int_{T_x\mathcal X} \psi(x,v)\,(-\nabla_v \cdot W + v \cdot W)\,e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v
= -\int_{T_x\mathcal X} \psi(x,v)\,\nabla_v \cdot \bigl(e^{-\frac{1}{2}|v|^2} W\bigr)\,\mathrm{d}v
= \int_{T_x\mathcal X} (\nabla_v\psi \cdot W)\,e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v.
$$
Multiplying by $(2\pi)^{-d/2}$ and integrating with respect to $\bar\mu(\mathrm{d}x)$ gives the identity. $\blacksquare$

<a id="manifold::def::velocity_average"></a>`def::velocity_average` << [def::boltzmann_measure](#manifold::def::boltzmann_measure)

**Definition (Velocity Average).**
For $\psi \in L^2(\mu)$, the velocity average of $\psi$ is the function $\langle\psi\rangle \in L^2(\bar\mu)$ of the position defined by
$$
\langle\psi\rangle(x) := (2\pi)^{-d/2} \int_{T_x\mathcal X} \psi(x,v)\, e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v.
$$

<a id="manifold::prop::velocity_splitting"></a>`prop::velocity_splitting` << [def::boltzmann_measure](#manifold::def::boltzmann_measure), [def::phase_gradients](#manifold::def::phase_gradients), [def::velocity_average](#manifold::def::velocity_average)

**Proposition (Velocity Averaging, Orthogonal Splitting, and Gaussian Moments).**
The velocity average and conditional Gaussian velocity measure satisfy:

1. For every $\psi \in L^2(\mu)$ and every $g \in L^2(\bar\mu)$, $\mu(\psi g) = \mu(\langle\psi\rangle g)$.
2. For every $\psi \in L^2(\mu)$,
   $$
   \mu(\psi^2) = \mu\bigl(\langle\psi\rangle^2\bigr) + \mu\bigl((\psi - \langle\psi\rangle)^2\bigr).
   $$
3. For every $x \in \mathcal X$, every $a \in T_x\mathcal X$, and every symmetric linear map $A$ on $T_x\mathcal X$,
   $$
   (2\pi)^{-d/2} \int_{T_x\mathcal X} |a - Av|^2 e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v = |a|^2 + |A|^2.
   $$
4. Every $\psi \in C_c^\infty(T\mathcal X)$ satisfies the Gaussian Poincaré inequality in velocity:
   $$
   \mu\bigl((\psi - \langle\psi\rangle)^2\bigr) \leqslant \mu\bigl(|\nabla_v\psi|^2\bigr).
   $$

**Proof.**

1. **Tower identity.** Since $g$ depends only on $x$, conditioning on $x$ under $\mu$<sup>[boltzmann_measure](#manifold::def::boltzmann_measure)</sup> and integrating over $v \in T_x\mathcal X$ yields $\mu(\psi g) = \mu(\langle\psi\rangle g)$.
2. **Orthogonal decomposition.** Expanding $\psi^2 = \langle\psi\rangle^2 + 2\langle\psi\rangle(\psi - \langle\psi\rangle) + (\psi - \langle\psi\rangle)^2$ and applying part 1 with $g = \langle\psi\rangle$ gives $\mu(\langle\psi\rangle(\psi - \langle\psi\rangle)) = \mu(\langle\psi\rangle(\langle\psi\rangle - \langle\psi\rangle)) = 0$, proving the identity.
3. **Gaussian second moment.** Expand $|a - Av|^2 = |a|^2 - 2 a \cdot (Av) + v \cdot (A^2 v)$. Under the standard Gaussian law on $T_x\mathcal X$, $v$ has mean zero and identity covariance, so the linear term integrates to zero and the quadratic term integrates to $\operatorname{tr}(A^2) = |A|^2$<sup>[differential_operators](#manifold::def::differential_operators)</sup>.
4. **Gaussian Poincaré inequality.** For each fixed $x \in \mathcal X$, applying the standard Gaussian Poincaré inequality on $T_x\mathcal X$ ([Bakry_Gentil_Ledoux_2014](references.md#references::ref::Bakry_Gentil_Ledoux_2014)) to $v \mapsto \psi(x,v)$ gives
   $$
   (2\pi)^{-d/2}\int_{T_x\mathcal X} \bigl(\psi(x,v) - \langle\psi\rangle(x)\bigr)^2 e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v \leqslant (2\pi)^{-d/2}\int_{T_x\mathcal X} |\nabla_v\psi(x,v)|^2 e^{-\frac{1}{2}|v|^2}\,\mathrm{d}v.
   $$
   Integrating against $\bar\mu(\mathrm{d}x)$ yields the claim. $\blacksquare$
