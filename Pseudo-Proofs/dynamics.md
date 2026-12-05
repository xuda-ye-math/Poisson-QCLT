---
namespace: dynamics
imports:
  - manifold.md
  - base.md
---

# Underdamped Langevin Dynamics, Domain Calculus, and Time Reversal

This module constructs the underdamped Langevin dynamics $(Z_t)_{t \geqslant 0}$ on $T\mathcal X$ via a parallel moving frame, proves its global well-posedness and identifies $C_c^\infty(T\mathcal X)$ as a core of its $L^2(\mu)$-generator, extends integration by parts, energy dissipation, Gaussian Poincaré, Itô's formula, and hypoelliptic smoothness to $\mathrm{Dom}(\mathcal L)$, and establishes symmetry under the velocity flip $\iota$.

---

## 1. Construction and Mixing Time

<a id="dynamics::def::uld"></a>`def::uld` << [manifold::def::riemannian_manifold](manifold.md#manifold::def::riemannian_manifold), [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::generator](base.md#base::def::generator)

**Definition (Underdamped Langevin Dynamics and Semigroup).**
For a damping rate $\gamma > 0$, the underdamped Langevin dynamics is the diffusion process $Z_t := (X_t, V_t)$ on $T\mathcal X$ solving
$$
\begin{aligned}
\mathrm{d}X_t &= V_t\,\mathrm{d}t, \\
\mathrm{d}V_t &= -\bigl(\nabla U(X_t) + \gamma V_t\bigr)\,\mathrm{d}t + \sqrt{2\gamma}\,\mathrm{d}B_t,
\end{aligned}
$$
where $X_t \in \mathcal X$ is the position, $V_t \in T_{X_t}\mathcal X$ is the velocity, $(B_t)_{t \geqslant 0}$ is a Brownian motion in the tangent spaces $T_{X_t}\mathcal X$, and $\mathrm{d}V_t$ denotes the covariant differential along $(X_t)_{t \geqslant 0}$.

Precisely, let $\mathfrak e_1(t), \dots, \mathfrak e_d(t)$ be an orthonormal frame of $T_{X_t}\mathcal X$ parallel along $(X_t)_{t \geqslant 0}$, and let $(B_t^1, \dots, B_t^d)_{t \geqslant 0}$ be a standard Brownian motion in $\mathbb R^d$. Define the tangent-space stochastic integral of a field $W$ on $T\mathcal X$ by
$$
\int_0^t W(Z_s) \cdot \mathrm{d}B_s := \sum_{i=1}^d \int_0^t \mathfrak e_i(s) \cdot W(Z_s)\,\mathrm{d}B_s^i.
$$
The velocity components $V_t^i := \mathfrak e_i(t) \cdot V_t$ solve the system of stochastic differential equations
$$
\mathrm{d}V_t^i = -\bigl(\mathfrak e_i(t) \cdot \nabla U(X_t) + \gamma V_t^i\bigr)\,\mathrm{d}t + \sqrt{2\gamma}\,\mathrm{d}B_t^i, \qquad i = 1, \dots, d
$$
(compare [Jorgensen_1978](references.md#references::ref::Jorgensen_1978) for $U = 0$). For any smooth function $\psi \in C^2(T\mathcal X)$, Itô's formula along $(Z_t)_{t \geqslant 0}$ reads
$$
\psi(Z_t) = \psi(Z_0) + \int_0^t \mathcal L\psi(Z_s)\,\mathrm{d}s + \sqrt{2\gamma}\int_0^t \nabla_v\psi(Z_s) \cdot \mathrm{d}B_s.
$$
Let $\mathbb E^z$ denote expectation under the law of $(Z_t)_{t \geqslant 0}$ started at $Z_0 = z \in T\mathcal X$, and let $\mathbb E$ denote expectation under the stationary start $Z_0 \sim \mu$. The associated Markov semigroup is $(e^{t\mathcal L}\psi)(z) := \mathbb E^z[\psi(Z_t)]$, and $\mathrm{Dom}(\mathcal L) \subset L^2(\mu)$ denotes the domain of its infinitesimal generator in $L^2(\mu)$, also denoted $\mathcal L$.

<a id="dynamics::def::mixing_time"></a>`def::mixing_time` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::uld](#dynamics::def::uld)

**Definition ($L^2(\mu)$ Mixing Time).**
For $\gamma > 0$, the $L^2(\mu)$ mixing time of the underdamped Langevin dynamics is
$$
t_{\mathrm{mix}}(\gamma) := \inf\Bigl\{t \geqslant 0 : \|e^{t\mathcal L}\psi\|_{L^2(\mu)} \leqslant e^{-1}\|\psi\|_{L^2(\mu)} \text{ for every } \psi \in L^2(\mu) \text{ with } \mu(\psi) = 0\Bigr\}.
$$

---

## 2. Well-Posedness and Core of the Generator

<a id="dynamics::lem::well_posedness"></a>`lem::well_posedness` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::generator](base.md#base::def::generator), [def::uld](#dynamics::def::uld)

**Lemma (Well-Posedness, Contractivity, and Core of $\mathcal L$).**
Under [manifold](base.md#base::as::manifold), [curvature](base.md#base::as::curvature), and [poincare](base.md#base::as::poincare), the underdamped Langevin dynamics $(Z_t)_{t \geqslant 0}$ satisfies:

1. From every initial state $z \in T\mathcal X$, the solution exists for all times $t \geqslant 0$, is unique in law, and forms a Markov process with invariant probability distribution $\mu$.
2. The semigroup $(e^{t\mathcal L})_{t \geqslant 0}$ is strongly continuous in $L^p(\mu)$ for every $1 \leqslant p < \infty$ and contracts $L^p(\mu)$ for every $p \geqslant 1$, namely $\|e^{t\mathcal L}\psi\|_{L^p(\mu)} \leqslant \|\psi\|_{L^p(\mu)}$ for all $\psi \in L^p(\mu)$ and $t \geqslant 0$.
3. Every $\varrho \in C_c^\infty(T\mathcal X)$ belongs to $\mathrm{Dom}(\mathcal L)$, and the generator maps $\varrho$ to the differential expression $\mathcal L\varrho$<sup>[generator](base.md#base::def::generator)</sup>.
4. The space $C_c^\infty(T\mathcal X)$ is a core of $\mathcal L$: for every $\varrho \in \mathrm{Dom}(\mathcal L)$, there exists a sequence $\varrho_n \in C_c^\infty(T\mathcal X)$ such that $\varrho_n \to \varrho$ and $\mathcal L\varrho_n \to \mathcal L\varrho$ in $L^2(\mu)$ as $n \to \infty$.

**Proof.**

1. **Global existence, uniqueness, and invariance.** Because the coefficients of the parallel-frame SDE<sup>[uld](#dynamics::def::uld)</sup> are smooth, the solution is unique in law and Markovian up to its explosion time. Let $H(x,v) := U(x) + \frac{1}{2}|v|^2$. Since $\nabla_x H = \nabla U$, $\nabla_v H = v$, and $\Delta_v H = d$, we compute directly from [generator](base.md#base::def::generator) that
   $$
   \mathcal A H = v \cdot \nabla U - \nabla U \cdot v = 0,
   \qquad
   \mathcal L H = \mathcal S H = \gamma(-|v|^2 + d) \leqslant \gamma d.
   $$
   Because $\mathcal X$ is complete by [manifold](base.md#base::as::manifold), there exists a smooth exhaustion function $\tilde\rho \in C^\infty(\mathcal X)$ with $\tilde\rho \geqslant 0$, $|\nabla\tilde\rho| \leqslant 1$, and $\tilde\rho(x) \to \infty$ as $x \to \infty$ in $\mathcal X$. Since $U$ is bounded from below by [curvature](base.md#base::as::curvature), the function $V(x,v) := H(x,v) - \inf U + \tilde\rho(x) \geqslant 0$ is smooth and proper on $T\mathcal X$ (i.e., $V(x,v) \to \infty$ as $(x,v) \to \infty$ in $T\mathcal X$), and satisfies
   $$
   \mathcal L V = \mathcal L H + v \cdot \nabla\tilde\rho \leqslant \gamma d + |v| \leqslant \gamma d + \frac{1}{2} + \frac{1}{2}|v|^2 \leqslant \Bigl(\gamma d + \frac{1}{2}\Bigr) + V.
   $$
   By the Lyapunov nonexplosion criterion ([Khasminskii_2012](references.md#references::ref::Khasminskii_2012)), no explosion occurs and $(Z_t)_{t \geqslant 0}$ exists for all $t \geqslant 0$. By [poincare](base.md#base::as::poincare), $e^{-U}$ is integrable so $\mu$ is a probability distribution, and $\mu$ is invariant for $(Z_t)_{t \geqslant 0}$ by [Eberle_Lorler_2026](references.md#references::ref::Eberle_Lorler_2026).

2. **Contractivity and strong continuity.** For any $p \geqslant 1$ and $\psi \in L^p(\mu)$, Jensen's inequality and invariance of $\mu$ yield $\mu(|e^{t\mathcal L}\psi|^p) \leqslant \mu(e^{t\mathcal L}(|\psi|^p)) = \mu(|\psi|^p)$, proving $L^p(\mu)$-contractivity.

   For any $1 \leqslant p < \infty$ and $\psi \in C_c^\infty(T\mathcal X)$, path continuity of $(Z_t)_{t \geqslant 0}$ gives $\psi(Z_t) \to \psi(Z_0)$ as $t \downarrow 0$, so dominated convergence yields $\|e^{t\mathcal L}\psi - \psi\|_{L^p(\mu)} \to 0$. Density of $C_c^\infty(T\mathcal X)$ in $L^p(\mu)$ together with $L^p(\mu)$-contractivity extends strong continuity to all $\psi \in L^p(\mu)$.

3. **Action on compactly supported smooth functions.** Let $\varrho \in C_c^\infty(T\mathcal X)$. Since $\nabla_v\varrho$ is bounded and compactly supported, the stochastic integral $\sqrt{2\gamma}\int_0^t \nabla_v\varrho(Z_s) \cdot \mathrm{d}B_s$ in Itô's formula<sup>[uld](#dynamics::def::uld)</sup> is a square-integrable martingale with mean zero. Taking $\mathbb E^z$ gives
   $$
   (e^{t\mathcal L}\varrho)(z) - \varrho(z) = \int_0^t (e^{s\mathcal L}\mathcal L\varrho)(z)\,\mathrm{d}s.
   $$
   Dividing by $t > 0$ and letting $t \downarrow 0$ via strong continuity of $(e^{s\mathcal L})_{s \geqslant 0}$ in $L^2(\mu)$ shows that $\varrho \in \mathrm{Dom}(\mathcal L)$ and that the $L^2(\mu)$-generator maps $\varrho$ to the differential expression $\mathcal L\varrho$.

4. **Core property of $C_c^\infty(T\mathcal X)$.** We first prove that $\{(1 - \mathcal L)\varrho : \varrho \in C_c^\infty(T\mathcal X)\}$ is dense in $L^2(\mu)$. Suppose $\psi \in L^2(\mu)$ is orthogonal to this subspace:

   <a id="dynamics::eq::orthogonal"></a>`eq::orthogonal`
   $$
   \mu\bigl(\psi\,(\varrho - \mathcal L\varrho)\bigr) = 0, \qquad \forall \varrho \in C_c^\infty(T\mathcal X).
   $$

   By [generator_form](base.md#base::prop::generator_form), $\psi$ solves $(1 + \mathcal A - \mathcal S)\psi = 0$ in the sense of distributions. Because $1 + \mathcal A - \mathcal S$ satisfies Hörmander's bracket condition, Hörmander's hypoellipticity theorem ([Hormander_1967](references.md#references::ref::Hormander_1967)) yields $\psi \in C^\infty(T\mathcal X)$.

   By completeness of $\mathcal X$<sup>[manifold](base.md#base::as::manifold)</sup>, there exist $\eta_n \in C_c^\infty(\mathcal X)$ for $n \geqslant 1$ with $0 \leqslant \eta_n \leqslant 1$, $\|\nabla\eta_n\|_\infty \leqslant n^{-2}$, and $\eta_n \to 1$ pointwise. Fix a smooth cutoff $\vartheta \colon [0,\infty) \to [0,1]$ with $\vartheta = 1$ on $[0,1]$ and $\vartheta = 0$ on $[2,\infty)$, and define
   $$
   \zeta_n(x,v) := \eta_n(x)\,\vartheta\Bigl(\frac{U(x) + \frac{1}{2}|v|^2 - \inf U}{n^2}\Bigr).
   $$
   Then $\zeta_n \in C_c^\infty(T\mathcal X)$, $0 \leqslant \zeta_n \leqslant 1$, and $\zeta_n \to 1$ pointwise. On $\operatorname{supp}(\zeta_n)$, we have $\frac{1}{2}|v|^2 \leqslant U(x) - \inf U + \frac{1}{2}|v|^2 \leqslant 2n^2$, so $|v| \leqslant 2n$. Since $\mathcal A(U + \frac{1}{2}|v|^2) = 0$, the product rule gives $\mathcal A\zeta_n = \vartheta(\cdot)\,(v \cdot \nabla\eta_n)$ and $\nabla_v\zeta_n = \eta_n\,\vartheta'(\cdot)\,\frac{v}{n^2}$, which yield

   <a id="dynamics::ineq::cutoff_bounds"></a>`ineq::cutoff_bounds`
   $$
   |\mathcal A\zeta_n| \leqslant |v|\,\|\nabla\eta_n\|_\infty \leqslant \frac{2n}{n^2} = \frac{2}{n}, \qquad |\nabla_v\zeta_n| \leqslant \|\vartheta'\|_\infty\,\frac{2n}{n^2} \leqslant \frac{C}{n}.
   $$

   Applying [orthogonal](#dynamics::eq::orthogonal) with $\varrho = \zeta_n^2 \psi \in C_c^\infty(T\mathcal X)$ and [generator_form](base.md#base::prop::generator_form) with $\psi_1 = \zeta_n^2\psi$ and $\psi_2 = \psi$ yields
   $$
   0 = \mu(\zeta_n^2 \psi^2) + \mu(\zeta_n^2 \psi\,\mathcal A\psi) + \gamma\,\mu\bigl(\nabla_v(\zeta_n^2\psi) \cdot \nabla_v\psi\bigr).
   $$
   Using $\mathcal A(\zeta_n^2 \psi^2) = 2\zeta_n\psi^2\mathcal A\zeta_n + 2\zeta_n^2\psi\mathcal A\psi$ together with $\mu(\mathcal A(\zeta_n^2\psi^2)) = 0$<sup>[generator_form](base.md#base::prop::generator_form)</sup> gives $\mu(\zeta_n^2\psi\,\mathcal A\psi) = -\mu(\psi^2 \zeta_n\,\mathcal A\zeta_n)$. Meanwhile, completing the square gives
   $$
   \nabla_v(\zeta_n^2\psi) \cdot \nabla_v\psi = \zeta_n^2|\nabla_v\psi|^2 + 2\zeta_n\psi\,\nabla_v\zeta_n \cdot \nabla_v\psi = |\zeta_n \nabla_v\psi + \psi\nabla_v\zeta_n|^2 - \psi^2|\nabla_v\zeta_n|^2 \geqslant -\psi^2|\nabla_v\zeta_n|^2.
   $$
   Substituting these two relations and applying [cutoff_bounds](#dynamics::ineq::cutoff_bounds) gives
   $$
   \mu(\zeta_n^2 \psi^2) \leqslant \mu\bigl(\psi^2\zeta_n|\mathcal A\zeta_n|\bigr) + \gamma\,\mu\bigl(\psi^2|\nabla_v\zeta_n|^2\bigr) \leqslant \Bigl(\frac{2}{n} + \frac{C\gamma}{n^2}\Bigr)\mu(\psi^2) \leqslant \frac{C(1 + \gamma)}{n}\,\mu(\psi^2).
   $$
   Letting $n \to \infty$ via dominated convergence yields $\mu(\psi^2) = 0$, so $\psi = 0$. Hence $\{(1 - \mathcal L)\varrho : \varrho \in C_c^\infty(T\mathcal X)\}$ is dense in $L^2(\mu)$.

   Finally, because $(e^{t\mathcal L})_{t \geqslant 0}$ contracts $L^2(\mu)$, every $\varrho \in \mathrm{Dom}(\mathcal L)$ satisfies $\mu(\varrho\,\mathcal L\varrho) = \lim_{t \downarrow 0} \frac{1}{t}\mu(\varrho(e^{t\mathcal L}\varrho - \varrho)) \leqslant 0$, and thus

   <a id="dynamics::ineq::dissipative"></a>`ineq::dissipative`
   $$
   \|\varrho\|_{L^2(\mu)}^2 \leqslant \|\varrho\|_{L^2(\mu)}^2 - 2\mu(\varrho\,\mathcal L\varrho) + \|\mathcal L\varrho\|_{L^2(\mu)}^2 = \|\varrho - \mathcal L\varrho\|_{L^2(\mu)}^2.
   $$

   Given $\varrho \in \mathrm{Dom}(\mathcal L)$, density produces $\varrho_n \in C_c^\infty(T\mathcal X)$ with $(1 - \mathcal L)\varrho_n \to (1 - \mathcal L)\varrho$ in $L^2(\mu)$. Applying [dissipative](#dynamics::ineq::dissipative) to $\varrho_n - \varrho$ yields $\varrho_n \to \varrho$ in $L^2(\mu)$, and hence $\mathcal L\varrho_n \to \mathcal L\varrho$ in $L^2(\mu)$. $\blacksquare$

---

## 3. Properties on the Generator Domain

<a id="dynamics::lem::domain"></a>`lem::domain` << [manifold::def::phase_gradients](manifold.md#manifold::def::phase_gradients), [manifold::def::velocity_average](manifold.md#manifold::def::velocity_average), [base::def::generator](base.md#base::def::generator), [def::uld](#dynamics::def::uld)

**Lemma (Domain Calculus, Dissipation, Itô Formula, and Smoothness).**
Let $\varrho \in \mathrm{Dom}(\mathcal L)$. Then:

1. $\varrho$ admits a weak velocity gradient $\nabla_v\varrho \in L^2(\mu)$, and every continuous field $W$ on $T\mathcal X$ that is continuously differentiable in the velocity with $W, \nabla_v^* \cdot W \in L^2(\mu)$ satisfies
   $$
   \mu(\varrho\,\nabla_v^* \cdot W) = \mu(\nabla_v\varrho \cdot W).
   $$
2. $\varrho$ satisfies the energy dissipation identity
   $$
   \gamma\,\mu\bigl(|\nabla_v\varrho|^2\bigr) = -\mu(\varrho\,\mathcal L\varrho).
   $$
3. The velocity average $\langle\varrho\rangle$ satisfies the Gaussian Poincaré inequality
   $$
   \mu\bigl((\varrho - \langle\varrho\rangle)^2\bigr) \leqslant \mu\bigl(|\nabla_v\varrho|^2\bigr).
   $$
4. Every $\psi \in C^1(T\mathcal X)$ with $\psi, \mathcal A\psi, \nabla_v\psi \in L^2(\mu)$ satisfies the weak bilinear identity
   $$
   \mu\bigl((-\mathcal L\varrho)\,\psi\bigr) = \mu(\varrho\,\mathcal A\psi) + \gamma\,\mu(\nabla_v\varrho \cdot \nabla_v\psi).
   $$
5. Along the stationary dynamics $(Z_t)_{t \geqslant 0}$ with $Z_0 \sim \mu$, Itô's formula holds for every $t \geqslant 0$ almost surely:
   $$
   \varrho(Z_t) = \varrho(Z_0) + \int_0^t \mathcal L\varrho(Z_s)\,\mathrm{d}s + \sqrt{2\gamma}\int_0^t \nabla_v\varrho(Z_s) \cdot \mathrm{d}B_s,
   $$
   and the right-hand side defines a continuous semimartingale modification of $t \mapsto \varrho(Z_t)$.
6. If $\mathcal L\varrho \in C^\infty(T\mathcal X)$, then $\varrho \in C^\infty(T\mathcal X)$ and $\mathcal L\varrho$ coincides with the differential operator of [generator](base.md#base::def::generator).

**Proof.**
By part 4 of [well_posedness](#dynamics::lem::well_posedness), choose $\varrho_n \in C_c^\infty(T\mathcal X)$ such that $\varrho_n \to \varrho$ and $\mathcal L\varrho_n \to \mathcal L\varrho$ in $L^2(\mu)$.

1. **Velocity gradient and extended Gaussian integration by parts.** Applying [generator_form](base.md#base::prop::generator_form) to $\psi_1 = \psi_2 = \varrho_n - \varrho_j$ gives
   $$
   \gamma\,\mu\bigl(|\nabla_v(\varrho_n - \varrho_j)|^2\bigr) = -\mu\bigl((\varrho_n - \varrho_j)\,\mathcal L(\varrho_n - \varrho_j)\bigr) \to 0 \qquad \text{as } n, j \to \infty.
   $$
   Hence $(\nabla_v\varrho_n)$ is Cauchy in $L^2(\mu)$ and converges to a limit $\nabla_v\varrho \in L^2(\mu)$. For any continuous field $W$ that is $C^1$ in $v$ with $W, \nabla_v^* \cdot W \in L^2(\mu)$, [gaussian_ibp](manifold.md#manifold::prop::gaussian_ibp) gives $\mu(\varrho_n\,\nabla_v^* \cdot W) = \mu(\nabla_v\varrho_n \cdot W)$. Letting $n \to \infty$ in $L^2(\mu)$ establishes the identity and verifies that $\nabla_v\varrho$ is the weak velocity gradient of $\varrho$.

2. **Energy dissipation.** Applying [generator_form](base.md#base::prop::generator_form) to $\psi_1 = \psi_2 = \varrho_n$ gives $\gamma\,\mu(|\nabla_v\varrho_n|^2) = -\mu(\varrho_n\,\mathcal L\varrho_n)$, and passing to $n \to \infty$ gives $\gamma\,\mu(|\nabla_v\varrho|^2) = -\mu(\varrho\,\mathcal L\varrho)$.

3. **Gaussian Poincaré inequality.** By part 4 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), each $\varrho_n$ satisfies $\mu((\varrho_n - \langle\varrho_n\rangle)^2) \leqslant \mu(|\nabla_v\varrho_n|^2)$. By part 2 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), $\|\langle\varrho_n\rangle - \langle\varrho\rangle\|_{L^2(\mu)} \leqslant \|\varrho_n - \varrho\|_{L^2(\mu)} \to 0$, so taking $n \to \infty$ gives the inequality for $\varrho$.

4. **Extended weak bilinear form.** For $\psi \in C^1(T\mathcal X)$ with $\psi, \mathcal A\psi, \nabla_v\psi \in L^2(\mu)$, [generator_form](base.md#base::prop::generator_form) gives $\mu((-\mathcal L\varrho_n)\,\psi) = \mu(\varrho_n\,\mathcal A\psi) + \gamma\,\mu(\nabla_v\varrho_n \cdot \nabla_v\psi)$. Letting $n \to \infty$ in $L^2(\mu)$ yields the identity for $\varrho$.

5. **Stationary Itô formula.** Each $\varrho_n \in C_c^\infty(T\mathcal X)$ satisfies Itô's formula<sup>[uld](#dynamics::def::uld)</sup> along $(Z_t)_{t \geqslant 0}$. Because $Z_s \sim \mu$ for every $s \geqslant 0$, as $n \to \infty$ we have $\varrho_n(Z_t) \to \varrho(Z_t)$ and $\varrho_n(Z_0) \to \varrho(Z_0)$ in $L^2$, $\int_0^t \mathcal L\varrho_n(Z_s)\,\mathrm{d}s \to \int_0^t \mathcal L\varrho(Z_s)\,\mathrm{d}s$ in $L^2$ by Minkowski's integral inequality, and
   $$
   \mathbb E\biggl[\Bigl(\int_0^t \bigl(\nabla_v\varrho_n(Z_s) - \nabla_v\varrho(Z_s)\bigr) \cdot \mathrm{d}B_s\Bigr)^2\biggr] = t\,\mu\bigl(|\nabla_v\varrho_n - \nabla_v\varrho|^2\bigr) \to 0
   $$
   by Itô's isometry. Passing to the $L^2$ limit establishes the formula almost surely for every fixed $t \geqslant 0$. Because both the Lebesgue integral $\int_0^t \mathcal L\varrho(Z_s)\,\mathrm{d}s$ and the stochastic integral $\sqrt{2\gamma}\int_0^t \nabla_v\varrho(Z_s) \cdot \mathrm{d}B_s$ have continuous sample paths in $t \geqslant 0$, the right-hand side provides a continuous semimartingale modification of $t \mapsto \varrho(Z_t)$ that agrees with $\varrho(Z_t)$ almost surely for each $t \geqslant 0$ (and hence for Lebesgue-almost every $s \geqslant 0$, almost surely).

6. **Hypoelliptic smoothness.** Suppose $\mathcal L\varrho \in C^\infty(T\mathcal X)$. For every $\psi \in C_c^\infty(T\mathcal X)$, part 4 and part 1 (with $W = \nabla_v\psi$, noting $\mathcal S\psi = -\gamma\,\nabla_v^* \cdot \nabla_v\psi$) yield
   $$
   \mu(\psi\,\mathcal L\varrho) = \mu\bigl(\varrho\,(-\mathcal A\psi + \mathcal S\psi)\bigr) = \mu(\varrho\,\mathcal L^*\psi).
   $$
   Thus the differential operator $\mathcal L = \mathcal A + \mathcal S$ applied to $\varrho$ in the sense of distributions equals the smooth function $\mathcal L\varrho$. Since $\mathcal L$ satisfies Hörmander's bracket condition, Hörmander's hypoellipticity theorem ([Hormander_1967](references.md#references::ref::Hormander_1967)) implies $\varrho \in C^\infty(T\mathcal X)$, so $\mathcal L\varrho$ coincides with the classical differential expression. $\blacksquare$

---

## 4. Velocity-Flip Reversal Symmetry

<a id="dynamics::def::flip"></a>`def::flip` << [manifold::def::riemannian_manifold](manifold.md#manifold::def::riemannian_manifold)

**Definition (Velocity Flip).**
The velocity flip on $T\mathcal X$ is the involution $\iota \colon T\mathcal X \to T\mathcal X$ defined by $\iota(x,v) := (x, -v)$. Because the standard Gaussian density in $v$ is even, $\iota$ preserves the Boltzmann measure $\mu$.

<a id="dynamics::lem::reversal"></a>`lem::reversal` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::uld](#dynamics::def::uld), [def::flip](#dynamics::def::flip)

**Lemma (Reversal Symmetry of Generator and Semigroup).**
The generator and semigroup of the underdamped Langevin dynamics satisfy the following reversal symmetries under $\iota$:

1. For all $\varrho_1, \varrho_2 \in \mathrm{Dom}(\mathcal L)$,
   $$
   \mu\bigl((\mathcal L\varrho_1)\,(\varrho_2 \circ \iota)\bigr) = \mu\bigl((\varrho_1 \circ \iota)\,\mathcal L\varrho_2\bigr).
   $$
2. For all $\psi_1, \psi_2 \in L^2(\mu)$ and every $t \geqslant 0$,
   $$
   \mu\bigl((e^{t\mathcal L}\psi_1)\,(\psi_2 \circ \iota)\bigr) = \mu\bigl((\psi_1 \circ \iota)\,e^{t\mathcal L}\psi_2\bigr).
   $$

**Proof.**

1. **Generator symmetry.** First let $\varrho_1, \varrho_2 \in C_c^\infty(T\mathcal X)$. Every $\varrho \in C_c^\infty(T\mathcal X)$ satisfies

   <a id="dynamics::eq::flip_derivatives"></a>`eq::flip_derivatives`
   $$
   \mathcal A(\varrho \circ \iota) = -(\mathcal A\varrho) \circ \iota, \qquad \nabla_v(\varrho \circ \iota) = -(\nabla_v\varrho) \circ \iota.
   $$

   Applying [generator_form](base.md#base::prop::generator_form) to $\psi_1 = \varrho_1$ and $\psi_2 = \varrho_2 \circ \iota$ and substituting [flip_derivatives](#dynamics::eq::flip_derivatives) gives

   <a id="dynamics::eq::flip_form"></a>`eq::flip_form`
   $$
   \mu\bigl((\mathcal L\varrho_1)\,(\varrho_2 \circ \iota)\bigr) = \mu\bigl(\varrho_1\,((\mathcal A\varrho_2) \circ \iota)\bigr) + \gamma\,\mu\bigl(\nabla_v\varrho_1 \cdot ((\nabla_v\varrho_2) \circ \iota)\bigr).
   $$

   Because $\iota$ preserves $\mu$ and is an involution, changing variables by $\iota$ and using [flip_derivatives](#dynamics::eq::flip_derivatives) with antisymmetry of $\mathcal A$<sup>[generator_form](base.md#base::prop::generator_form)</sup> yields
   $$
   \mu\bigl(\varrho_1\,((\mathcal A\varrho_2) \circ \iota)\bigr) = \mu\bigl((\varrho_1 \circ \iota)\,\mathcal A\varrho_2\bigr) = -\mu\bigl(\varrho_2\,\mathcal A(\varrho_1 \circ \iota)\bigr) = \mu\bigl(\varrho_2\,((\mathcal A\varrho_1) \circ \iota)\bigr).
   $$
   The second term on the right-hand side of [flip_form](#dynamics::eq::flip_form) is likewise unchanged upon exchanging $\varrho_1$ and $\varrho_2$ by $\iota$-invariance of $\mu$. Therefore the left-hand side of [flip_form](#dynamics::eq::flip_form) is symmetric in $\varrho_1$ and $\varrho_2$, proving the identity on $C_c^\infty(T\mathcal X)$. Since $C_c^\infty(T\mathcal X)$ is a core of $\mathcal L$ by part 4 of [well_posedness](#dynamics::lem::well_posedness), the identity extends to all $\varrho_1, \varrho_2 \in \mathrm{Dom}(\mathcal L)$.

2. **Semigroup symmetry.** First let $\psi_1, \psi_2 \in \mathrm{Dom}(\mathcal L)$ and $t \geqslant 0$. For $s \in [0, t]$, both $e^{s\mathcal L}\psi_1$ and $e^{(t-s)\mathcal L}\psi_2$ lie in $\mathrm{Dom}(\mathcal L)$. Differentiating with respect to $s$ and applying part 1 to $\varrho_1 = e^{s\mathcal L}\psi_1$ and $\varrho_2 = e^{(t-s)\mathcal L}\psi_2$ gives
   $$
   \frac{\mathrm{d}}{\mathrm{d}s}\,\mu\Bigl((e^{s\mathcal L}\psi_1)\,\bigl((e^{(t-s)\mathcal L}\psi_2) \circ \iota\bigr)\Bigr)
   = \mu\Bigl((\mathcal L e^{s\mathcal L}\psi_1)\,\bigl((e^{(t-s)\mathcal L}\psi_2) \circ \iota\bigr)\Bigr) - \mu\Bigl((e^{s\mathcal L}\psi_1)\,\bigl((\mathcal L e^{(t-s)\mathcal L}\psi_2) \circ \iota\bigr)\Bigr) = 0,
   $$
   using $\iota$-invariance of $\mu$ to rewrite the second term as $\mu(((e^{s\mathcal L}\psi_1)\circ\iota)\,\mathcal L e^{(t-s)\mathcal L}\psi_2)$. Equating the values at $s = t$ and $s = 0$ yields the identity on $\mathrm{Dom}(\mathcal L)$, which extends to all $\psi_1, \psi_2 \in L^2(\mu)$ by density and $L^2(\mu)$-contractivity from part 2 of [well_posedness](#dynamics::lem::well_posedness). $\blacksquare$
