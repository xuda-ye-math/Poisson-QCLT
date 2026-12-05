---
namespace: variance
imports:
  - manifold.md
  - base.md
  - dynamics.md
  - poisson.md
---

# Normalized Variance: Structural Properties and Exact Models

This module defines the normalized variance $\mathbb V(\gamma)$, establishes the Green–Kubo correlation representation of $\sigma_f^2$ and basic two-sided bounds for $\mathbb V(\gamma)$, proves monotonicity properties and low-friction divergence of $\mathbb V(\gamma)$ as a function of $\gamma$, and computes $\mathbb V(\gamma)$ explicitly for the quadratic potential on $\mathbb R^d$ and for the flat torus.

---

## 1. Normalized Variance and Correlation Representation

<a id="variance::def::normalized_variance"></a>`def::normalized_variance` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [poisson::def::poisson_integral](poisson.md#poisson::def::poisson_integral)

**Definition (Normalized Variance).**
For $\gamma > 0$, the normalized variance is defined by
$$
\mathbb V(\gamma) := \sup_{f \in L^2(\bar\mu)} \frac{\sigma_f^2}{\mu\bigl((f - \mu(f))^2\bigr)} = \sup_{f \in L^2(\bar\mu)} \frac{2\gamma\,\mu\bigl(|\nabla_v\phi|^2\bigr)}{\mu\bigl((f - \mu(f))^2\bigr)},
$$
where the supremum ranges over all nonconstant functions $f \in L^2(\bar\mu)$, and $\phi$ is the Poisson solution of $f$<sup>[poisson_integral](poisson.md#poisson::def::poisson_integral)</sup>.

<a id="variance::prop::variance_correlation"></a>`prop::variance_correlation` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [def::normalized_variance](#variance::def::normalized_variance)

**Proposition (Green–Kubo Correlation Formula and Basic Bounds for $\mathbb V(\gamma)$).**
Let $\gamma > 0$.

1. For every $f \in L^2(\bar\mu)$ with $\mu(f) = 0$ and Poisson solution $\phi$,
   $$
   \sigma_f^2 = 2\mu(\phi f) = 2\int_0^\infty \mu\bigl(f\,e^{t\mathcal L}f\bigr)\,\mathrm{d}t = 2\int_0^\infty \mathbb E\bigl[f(X_0) f(X_t)\bigr]\,\mathrm{d}t.
   $$
2. The normalized variance satisfies the universal bounds
   $$
   \frac{2\gamma}{m} \leqslant \mathbb V(\gamma) \leqslant \frac{2(\gamma^2 + m + K)}{m\gamma}.
   $$
3. For every $t > 0$, the worst-case mean-square error over unit-variance position observables satisfies
   $$
   \sup_{\|f - \mu(f)\|_{L^2(\bar\mu)} \leqslant 1} \mathbb E\biggl[\Bigl(\frac{1}{t}\int_0^t f(X_s)\,\mathrm{d}s - \mu(f)\Bigr)^2\biggr] \leqslant \Bigl(\frac{1}{t} + \frac{2}{\gamma t^2}\Bigr)\mathbb V(\gamma).
   $$

**Proof.**

1. **Green–Kubo formula.** By part 1 of [poisson](poisson.md#poisson::thm::poisson), $\sigma_f^2 = 2\gamma\mu(|\nabla_v\phi|^2) = 2\mu(\phi f)$, and by part 1 of [resolvent](poisson.md#poisson::lem::resolvent), the Bochner integral $\phi = \int_0^\infty e^{t\mathcal L}f\,\mathrm{d}t$ converges absolutely in $L^2(\mu)$. Taking the inner product with $f$ inside the integral and using the Markov property with $Z_0 \sim \mu$ yields
   $$
   \sigma_f^2 = 2\mu\Bigl(f\int_0^\infty e^{t\mathcal L}f\,\mathrm{d}t\Bigr) = 2\int_0^\infty \mu\bigl(f\,e^{t\mathcal L}f\bigr)\,\mathrm{d}t = 2\int_0^\infty \mathbb E\bigl[f(X_0) f(X_t)\bigr]\,\mathrm{d}t.
   $$

2. **Two-sided bounds on $\mathbb V(\gamma)$.** Taking the supremum of part 2 of [poisson](poisson.md#poisson::thm::poisson) over all nonconstant $f \in L^2(\bar\mu)$ directly gives $\mathbb V(\gamma) \leqslant \frac{2(\gamma^2 + m + K)}{m\gamma}$. Conversely, for every nonconstant $f \in C^1(\mathcal X)$ with $\nabla f \in L^2(\bar\mu)$, part 2 of [variance](poisson.md#poisson::cor::variance) gives
   $$
   \frac{\sigma_f^2}{\mu\bigl((f - \mu(f))^2\bigr)} \geqslant 2\gamma\,\frac{\mu\bigl((f - \mu(f))^2\bigr)}{\mu\bigl(|\nabla f|^2\bigr)}.
   $$
   Taking the supremum over $f$ and using that $m^{-1}$ is the smallest Poincaré constant in [poincare](base.md#base::as::poincare) yields $\mathbb V(\gamma) \geqslant \frac{2\gamma}{m}$.

3. **Mean-square error bound.** For every $f \in L^2(\bar\mu)$ with $\|f - \mu(f)\|_{L^2(\bar\mu)} \leqslant 1$, [normalized_variance](#variance::def::normalized_variance) gives $\sigma_f^2 \leqslant \mathbb V(\gamma)$. Substituting this into the upper bound of [second_moment](poisson.md#poisson::cor::second_moment) and taking the supremum over $f$ yields the bound. $\blacksquare$

---

## 2. Monotonicity and Low-Friction Behavior

<a id="variance::thm::properties"></a>`thm::properties` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::normalized_variance](#variance::def::normalized_variance)

**Theorem (Monotonicity and Low-Friction Divergence of $\mathbb V(\gamma)$).**
The normalized variance $\mathbb V(\gamma)$ has the following properties:

1. The function $\gamma \mapsto \gamma \mathbb V(\gamma)$ is nondecreasing and the function $\gamma \mapsto \gamma^{-1}\mathbb V(\gamma)$ is nonincreasing on $(0, \infty)$.
2. If the potential $U$ is not constant, then there exists a constant $c > 0$ (independent of $\gamma$) such that $\mathbb V(\gamma) \geqslant \frac{c}{\gamma}$ for every $\gamma > 0$.

**Proof.**

1. **Monotonicity in $\gamma$.** Fix $0 < \gamma_1 \leqslant \gamma_2$, and for $i = 1, 2$ let $\mathcal L_i = \mathcal A + \mathcal S_i$ be the generator of the underdamped Langevin dynamics with damping rate $\gamma_i$. For any $\varrho_1, \varrho_2 \in C_c^\infty(T\mathcal X)$, summing the bilinear identity of [generator_form](base.md#base::prop::generator_form) for $\mathcal L_1$ with $(\psi_1, \psi_2) = (\varrho_1, \varrho_2)$ and for $\mathcal L_2$ with $(\psi_1, \psi_2) = (\varrho_2, \varrho_1)$, and canceling $\mu(\varrho_1\,\mathcal A\varrho_2) + \mu(\varrho_2\,\mathcal A\varrho_1) = 0$, yields

   <a id="variance::eq::two_rates"></a>`eq::two_rates`
   $$
   \mu\bigl((-\mathcal L_1\varrho_1)\,\varrho_2\bigr) + \mu\bigl((-\mathcal L_2\varrho_2)\,\varrho_1\bigr) = (\gamma_1 + \gamma_2)\,\mu(\nabla_v\varrho_1 \cdot \nabla_v\varrho_2).
   $$

   By part 4 of [well_posedness](dynamics.md#dynamics::lem::well_posedness) and part 1–2 of [domain](dynamics.md#dynamics::lem::domain), for any $\varrho_1 \in \mathrm{Dom}(\mathcal L_1)$ and $\varrho_2 \in \mathrm{Dom}(\mathcal L_2)$ there exist $\varrho_{1,n}, \varrho_{2,n} \in C_c^\infty(T\mathcal X)$ with $\varrho_{i,n} \to \varrho_i$, $\mathcal L_i\varrho_{i,n} \to \mathcal L_i\varrho_i$, and $\nabla_v\varrho_{i,n} \to \nabla_v\varrho_i$ in $L^2(\mu)$, so [two_rates](#variance::eq::two_rates) extends to all $\varrho_1 \in \mathrm{Dom}(\mathcal L_1)$ and $\varrho_2 \in \mathrm{Dom}(\mathcal L_2)$.

   Now let $f \in L^2(\bar\mu)$ be nonconstant with $\mu(f) = 0$. For $i = 1, 2$, let $\phi_i \in \mathrm{Dom}(\mathcal L_i)$ and $\sigma_i^2$ (with $\sigma_i \geqslant 0$) denote the Poisson solution and asymptotic variance of $f$ at damping rate $\gamma_i$. By part 1 of [resolvent](poisson.md#poisson::lem::resolvent) and part 1 of [variance_correlation](#variance::prop::variance_correlation),
   $$
   \mathcal L_i\phi_i = -f, \qquad \sigma_i^2 = 2\gamma_i\|\nabla_v\phi_i\|_{L^2(\mu)}^2 = 2\mu(f\phi_i).
   $$
   Substituting $(\varrho_1, \varrho_2) = (\phi_1, \phi_2)$ into [two_rates](#variance::eq::two_rates) and applying Cauchy–Schwarz gives
   $$
   \frac{\sigma_1^2 + \sigma_2^2}{2} = \mu(f\phi_2) + \mu(f\phi_1) = (\gamma_1 + \gamma_2)\,\mu(\nabla_v\phi_1 \cdot \nabla_v\phi_2) \leqslant (\gamma_1 + \gamma_2)\|\nabla_v\phi_1\|_{L^2(\mu)}\|\nabla_v\phi_2\|_{L^2(\mu)} = \frac{\gamma_1 + \gamma_2}{2\sqrt{\gamma_1\gamma_2}}\,\sigma_1\sigma_2.
   $$
   Multiplying by $2\sqrt{\gamma_1\gamma_2}$ and rearranging into a product of two linear factors yields
   $$
   \bigl(\sqrt{\gamma_2}\sigma_2 - \sqrt{\gamma_1}\sigma_1\bigr)\bigl(\sqrt{\gamma_2}\sigma_1 - \sqrt{\gamma_1}\sigma_2\bigr) = (\gamma_1 + \gamma_2)\sigma_1\sigma_2 - \sqrt{\gamma_1\gamma_2}(\sigma_1^2 + \sigma_2^2) \geqslant 0.
   $$
   Because $\gamma_2 \geqslant \gamma_1$ and $\sigma_1, \sigma_2 \geqslant 0$, the sum of the two factors is $(\sqrt{\gamma_2} - \sqrt{\gamma_1})(\sigma_1 + \sigma_2) \geqslant 0$. Since two real numbers whose product and sum are both nonnegative must each be nonnegative, we obtain
   $$
   \sqrt{\gamma_2}\sigma_2 \geqslant \sqrt{\gamma_1}\sigma_1 \qquad \text{and} \qquad \sqrt{\gamma_2}\sigma_1 \geqslant \sqrt{\gamma_1}\sigma_2,
   $$
   or equivalently $\gamma_1\sigma_1^2 \leqslant \gamma_2\sigma_2^2$ and $\gamma_2^{-1}\sigma_2^2 \leqslant \gamma_1^{-1}\sigma_1^2$. Dividing by $\mu(f^2)$ and taking the supremum over nonconstant mean-zero $f \in L^2(\bar\mu)$ gives $\gamma_1\mathbb V(\gamma_1) \leqslant \gamma_2\mathbb V(\gamma_2)$ and $\gamma_2^{-1}\mathbb V(\gamma_2) \leqslant \gamma_1^{-1}\mathbb V(\gamma_1)$.

2. **Low-friction lower bound for nonconstant $U$.** Suppose $U$ is not constant, and define $\psi(x,v) := \exp(-U(x) - \frac{1}{2}|v|^2)$. Since $U$ is bounded from below by [curvature](base.md#base::as::curvature), $\psi \in C^1(T\mathcal X)$ is bounded, hence $\psi \in L^2(\mu)$. Because $\psi$ is a function of the total energy $U(x) + \frac{1}{2}|v|^2$, we have $\mathcal A\psi = 0$, while $\nabla_v\psi = -\psi v \in L^2(\mu)$ since $\psi$ is bounded and $|v| \in L^2(\mu)$. Its velocity average<sup>[velocity_average](manifold.md#manifold::def::velocity_average)</sup> is
   $$
   \langle\psi\rangle(x) = (2\pi)^{-d/2}\int_{T_x\mathcal X} e^{-U(x) - |v|^2}\,\mathrm{d}v = 2^{-d/2} e^{-U(x)},
   $$
   which is nonconstant because $U$ is nonconstant. Set $f := \langle\psi\rangle - \mu(\psi) \in L^2(\bar\mu)$, so that $\mu(f) = 0$ and $\mu(f^2) > 0$, and let $\phi$ be the Poisson solution of $f$ at damping rate $\gamma > 0$. By part 1 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting) and the weak Poisson equation of part 1 of [poisson](poisson.md#poisson::thm::poisson) tested against $\psi$,
   $$
   \mu(f^2) = \mu(f\langle\psi\rangle) = \mu(f\psi) = \mu(\phi\,\mathcal A\psi) + \gamma\,\mu(\nabla_v\phi \cdot \nabla_v\psi) = -\gamma\,\mu(\psi\,\nabla_v\phi \cdot v).
   $$
   Applying Cauchy–Schwarz and $\sigma_f^2 = 2\gamma\mu(|\nabla_v\phi|^2)$ gives
   $$
   \mu(f^2)^2 \leqslant \gamma^2\mu\bigl(|\nabla_v\phi|^2\bigr)\,\mu\bigl(|v|^2\psi^2\bigr) = \frac{\gamma\sigma_f^2}{2}\,\mu\bigl(|v|^2\psi^2\bigr).
   $$
   Since $\psi$ is bounded and $|v| \in L^2(\mu)$, $0 < \mu(|v|^2\psi^2) < \infty$, and neither $f$ nor $\psi$ depends on $\gamma$. Therefore, for every $\gamma > 0$,
   $$
   \mathbb V(\gamma) \geqslant \frac{\sigma_f^2}{\mu(f^2)} \geqslant \frac{c}{\gamma}, \qquad c := \frac{2\mu(f^2)}{\mu(|v|^2\psi^2)} > 0. \qquad \blacksquare
   $$

---

## 3. Exact Models: Quadratic Potential and Flat Torus

In the following two lemmas, $I_d$ denotes the $d \times d$ identity matrix on $\mathbb R^d$.

<a id="variance::lem::quadratic"></a>`lem::quadratic` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::normalized_variance](#variance::def::normalized_variance)

**Lemma (Exact Normalized Variance for the Quadratic Potential).**
Let $\mathcal X = \mathbb R^d$ and $U(x) = \frac{m}{2}|x|^2$ with $m > 0$, so that [manifold](base.md#base::as::manifold), [curvature](base.md#base::as::curvature), and [poincare](base.md#base::as::poincare) hold with $K = 0$ and spectral gap $m$. Then:

1. For every $\gamma > 0$,
   $$
   \mathbb V(\gamma) = \max\Bigl(\frac{2\gamma}{m},\ \frac{\gamma}{m} + \frac{1}{\gamma}\Bigr).
   $$
2. The unique minimizer of $\mathbb V(\gamma)$ over $\gamma > 0$ is $\gamma^* = \sqrt m$, with minimum value $\mathbb V(\gamma^*) = \frac{2}{\sqrt m}$.

**Proof.**
Here $\bar\mu = \mathcal N(0, m^{-1} I_d)$ and $\nabla U(x) = m x$.

1. **Exact formula for $\mathbb V(\gamma)$.** We establish matching lower and upper bounds.

   - **Lower bound.** We first show

     <a id="variance::ineq::quadratic_below"></a>`ineq::quadratic_below (?)`
     $$
     \mathbb V(\gamma) \geqslant \max\Bigl(\frac{2\gamma}{m},\ \frac{\gamma}{m} + \frac{1}{\gamma}\Bigr).
     $$

     By part 2 of [variance_correlation](#variance::prop::variance_correlation), $\mathbb V(\gamma) \geqslant \frac{2\gamma}{m}$. To obtain $\frac{\gamma}{m} + \frac{1}{\gamma}$, let $f \in L^2(\bar\mu)$ have $\mu(f) = 0$ with Poisson solution $\phi$, let $x_1, v_1$ be the first coordinates of $x, v$, and let $\partial_{v_1}\phi$ be the first component of $\nabla_v\phi$. Consider the test function $\psi(x,v) := x_1^2 + \frac{v_1^2}{m + \gamma^2} \in C^1(\mathbb R^{2d})$, which has $\psi, \mathcal A\psi, \nabla_v\psi \in L^2(\mu)$ and satisfies
     $$
     \mathcal A\psi = v_1(2x_1) - m x_1\Bigl(\frac{2v_1}{m + \gamma^2}\Bigr) = \frac{2\gamma^2}{m + \gamma^2}\,x_1 v_1,
     \qquad
     \nabla_v\psi = \Bigl(\frac{2v_1}{m + \gamma^2}, 0, \dots, 0\Bigr).
     $$
     For the field $W := (x_1, 0, \dots, 0)$, we have $\nabla_v^* \cdot W = x_1 v_1$, so part 1 of [domain](dynamics.md#dynamics::lem::domain) gives $\mu(\phi\,x_1 v_1) = \mu(x_1\,\partial_{v_1}\phi)$. Substituting $\psi$ into the weak Poisson equation of part 1 of [poisson](poisson.md#poisson::thm::poisson) yields
     $$
     \mu\Bigl(f\Bigl(x_1^2 + \frac{v_1^2}{m + \gamma^2}\Bigr)\Bigr) = \frac{2\gamma^2}{m + \gamma^2}\,\mu(x_1\,\partial_{v_1}\phi) + \frac{2\gamma}{m + \gamma^2}\,\mu(v_1\,\partial_{v_1}\phi) = \frac{2\gamma}{m + \gamma^2}\,\mu\bigl((\gamma x_1 + v_1)\,\partial_{v_1}\phi\bigr).
     $$
     Since $x_1 \sim \mathcal N(0, m^{-1})$ and $v_1 \sim \mathcal N(0, 1)$ are independent under $\mu$, $\mu((\gamma x_1 + v_1)^2) = \frac{\gamma^2}{m} + 1 = \frac{m + \gamma^2}{m}$. Applying Cauchy–Schwarz with $\mu((\partial_{v_1}\phi)^2) \leqslant \mu(|\nabla_v\phi|^2) = \frac{\sigma_f^2}{2\gamma}$ gives
     $$
     \mu\Bigl(f\Bigl(x_1^2 + \frac{v_1^2}{m + \gamma^2}\Bigr)\Bigr)^2 \leqslant \frac{4\gamma^2}{(m + \gamma^2)^2}\cdot\frac{m + \gamma^2}{m}\cdot\frac{\sigma_f^2}{2\gamma} = \frac{2\gamma}{m(m + \gamma^2)}\,\sigma_f^2.
     $$
     Choosing $f(x) := x_1^2 - m^{-1}$, we have $\mu(f) = 0$, $\mu(f v_1^2) = \mu(f)\mu(v_1^2) = 0$, and $\mu(f x_1^2) = \mu(f^2) = \operatorname{Var}(x_1^2) = \frac{2}{m^2}$. Substituting this into the inequality above gives
     $$
     \mathbb V(\gamma) \geqslant \frac{\sigma_f^2}{\mu(f^2)} \geqslant \frac{m(m + \gamma^2)}{2\gamma}\,\mu(f^2) = \frac{m(m + \gamma^2)}{2\gamma}\cdot\frac{2}{m^2} = \frac{\gamma}{m} + \frac{1}{\gamma},
     $$
     which proves [quadratic_below](#variance::ineq::quadratic_below).

   - **Upper bound.** Let $\mathfrak s \colon [0, \infty) \to \mathbb R$ solve the damped harmonic oscillator ODE

     <a id="variance::eq::correlation_ode"></a>`eq::correlation_ode`
     $$
     \mathfrak s'' + \gamma\mathfrak s' + m\mathfrak s = 0, \qquad \mathfrak s(0) = 1,\quad \mathfrak s'(0) = 0.
     $$

     Since the characteristic roots $\frac{1}{2}(-\gamma \pm \sqrt{\gamma^2 - 4m})$ have strictly negative real parts, both $\mathfrak s(t)$ and $\mathfrak s'(t)$ decay exponentially as $t \to \infty$. Because the SDE $\mathrm{d}X_t = V_t\,\mathrm{d}t$, $\mathrm{d}V_t = (-m X_t - \gamma V_t)\,\mathrm{d}t + \sqrt{2\gamma}\,\mathrm{d}B_t$ is linear, the mean position $\bar x(t) := \mathbb E^z[X_t]$ started from $z = (x,v)$ solves $\bar x'' + \gamma\bar x' + m\bar x = 0$ with $\bar x(0) = x$ and $\bar x'(0) = v$. Verifying the initial values of $\mathfrak s(t) x - \frac{\mathfrak s'(t)}{m} v$ via $\mathfrak s''(0) = -m$ gives
     $$
     \mathbb E^z[X_t] = \mathfrak s(t) x - \frac{\mathfrak s'(t)}{m} v.
     $$
     Under the stationary start $Z_0 \sim \mu$, $(X_0, X_t)$ is jointly centered Gaussian in $\mathbb R^{2d}$ with $X_0, X_t \sim \mathcal N(0, m^{-1} I_d)$ and $X_0$ independent of $V_0$. Conditioning on $Z_0$ gives, for coordinates $i, j \in \{1, \dots, d\}$,

     <a id="variance::eq::position_covariance"></a>`eq::position_covariance`
     $$
     \mathbb E[X_0^i X_t^j] = \mathbb E\Bigl[X_0^i\Bigl(\mathfrak s(t) X_0^j - \frac{\mathfrak s'(t)}{m} V_0^j\Bigr)\Bigr] = \frac{\mathfrak s(t)}{m}\mathbf 1_{i = j},
     $$
     and by Cauchy–Schwarz, $\frac{|\mathfrak s(t)|}{m} = |\mathbb E[X_0^1 X_t^1]| \leqslant \mathbb E[(X_0^1)^2]^{1/2}\mathbb E[(X_t^1)^2]^{1/2} = \frac{1}{m}$, so $|\mathfrak s(t)| \leqslant 1$ for all $t \geqslant 0$.

     We compute the three integrals of $\mathfrak s$ directly from [correlation_ode](#variance::eq::correlation_ode) using exponential decay at $\infty$:
     - Integrating [correlation_ode](#variance::eq::correlation_ode) over $(0, \infty)$ gives $-\mathfrak s'(0) - \gamma\mathfrak s(0) + m\int_0^\infty \mathfrak s(t)\,\mathrm{d}t = 0$, so $\int_0^\infty \mathfrak s(t)\,\mathrm{d}t = \frac{\gamma}{m}$.
     - Multiplying [correlation_ode](#variance::eq::correlation_ode) by $\mathfrak s'$ and integrating over $(0, \infty)$ gives $\bigl[\frac{1}{2}(\mathfrak s')^2 + \frac{m}{2}\mathfrak s^2\bigr]_0^\infty + \gamma\int_0^\infty \mathfrak s'(t)^2\,\mathrm{d}t = 0$, so $\int_0^\infty \mathfrak s'(t)^2\,\mathrm{d}t = \frac{m}{2\gamma}$.
     - Multiplying [correlation_ode](#variance::eq::correlation_ode) by $\mathfrak s$ and integrating by parts over $(0, \infty)$ gives $-\int_0^\infty \mathfrak s'(t)^2\,\mathrm{d}t + \frac{\gamma}{2}(0 - \mathfrak s(0)^2) + m\int_0^\infty \mathfrak s(t)^2\,\mathrm{d}t = 0$, so

       <a id="variance::eq::correlation_integrals"></a>`eq::correlation_integrals`
       $$
       \int_0^\infty \mathfrak s(t)\,\mathrm{d}t = \frac{\gamma}{m},
       \qquad
       \int_0^\infty \mathfrak s'(t)^2\,\mathrm{d}t = \frac{m}{2\gamma},
       \qquad
       \int_0^\infty \mathfrak s(t)^2\,\mathrm{d}t = \frac{\gamma}{2m} + \frac{1}{2\gamma}.
       $$

     Now let $f \in L^2(\bar\mu)$ be nonconstant with $\mu(f) = 0$. For each $n \geqslant 1$, let $f_n$ be the orthogonal projection of $f$ in $L^2(\bar\mu)$ onto the span of the multivariate Hermite polynomials of $\sqrt m\,x$ of total degree $n$ ([Bakry_Gentil_Ledoux_2014](references.md#references::ref::Bakry_Gentil_Ledoux_2014)), so that $f = \sum_{n=1}^\infty f_n$ and $\mu(f^2) = \sum_{n=1}^\infty \mu(f_n^2)$.

     Since $\sqrt m\,X_0$ and $\sqrt m\,X_t$ are jointly standard Gaussian with cross-covariance $\mathfrak s(t) I_d$ by [position_covariance](#variance::eq::position_covariance), the Hermite covariance formula ([Nourdin_2013](references.md#references::ref::Nourdin_2013)) together with $|\mathfrak s(t)| \leqslant 1$ (which gives $\mathfrak s(t)^n \leqslant |\mathfrak s(t)|^n \leqslant \mathfrak s(t)^2$ for all $n \geqslant 2$) yields
     $$
     \mathbb E[f(X_0) f(X_t)] = \sum_{n=1}^\infty \mathfrak s(t)^n\,\mu(f_n^2) \leqslant \mathfrak s(t)\,\mu(f_1^2) + \mathfrak s(t)^2\sum_{n=2}^\infty \mu(f_n^2).
     $$
     Integrating over $t \in [0, \infty)$ via part 1 of [variance_correlation](#variance::prop::variance_correlation) and substituting [correlation_integrals](#variance::eq::correlation_integrals) gives
     $$
     \sigma_f^2 \leqslant \frac{2\gamma}{m}\,\mu(f_1^2) + \Bigl(\frac{\gamma}{m} + \frac{1}{\gamma}\Bigr)\sum_{n=2}^\infty \mu(f_n^2) \leqslant \max\Bigl(\frac{2\gamma}{m},\ \frac{\gamma}{m} + \frac{1}{\gamma}\Bigr)\mu(f^2).
     $$
     Taking the supremum over $f$ and combining with [quadratic_below](#variance::ineq::quadratic_below) proves part 1.

2. **Optimal damping rate.** For $\gamma \geqslant \sqrt m$, $\frac{2\gamma}{m} \geqslant \frac{\gamma}{m} + \frac{1}{\gamma}$ and $\frac{2\gamma}{m}$ is strictly increasing; for $0 < \gamma \leqslant \sqrt m$, $\frac{\gamma}{m} + \frac{1}{\gamma} \geqslant \frac{2\gamma}{m}$ and $\frac{\gamma}{m} + \frac{1}{\gamma}$ is strictly decreasing (its derivative $\frac{1}{m} - \frac{1}{\gamma^2} < 0$ on $(0, \sqrt m)$). Hence $\mathbb V(\gamma)$ is uniquely minimized at $\gamma^* = \sqrt m$, where $\mathbb V(\gamma^*) = \frac{2}{\sqrt m}$. $\blacksquare$

<a id="variance::lem::torus"></a>`lem::torus` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [def::normalized_variance](#variance::def::normalized_variance)

**Lemma (Exact Normalized Variance for the Flat Torus).**
Let $\mathcal X = \bigl(\mathbb R / \frac{2\pi}{\sqrt m}\mathbb Z\bigr)^d$ and $U = 0$ with $m > 0$, so that [manifold](base.md#base::as::manifold), [curvature](base.md#base::as::curvature), and [poincare](base.md#base::as::poincare) hold with $K = 0$ and spectral gap $m$. Then for every $\gamma > 0$:

1. The normalized variance has the exact integral representation
   $$
   \mathbb V(\gamma) = \frac{2}{\gamma}\int_0^\infty \exp\Bigl(-\frac{m}{\gamma^2}\bigl(s - 1 + e^{-s}\bigr)\Bigr)\,\mathrm{d}s.
   $$
2. Consequently, $\mathbb V(\gamma)$ satisfies the two-sided bounds
   $$
   \max\Bigl(\frac{2\gamma}{m},\ \sqrt{\frac{2\pi}{m}}\Bigr) \leqslant \mathbb V(\gamma) \leqslant \frac{2\gamma}{m} + \sqrt{\frac{2\pi}{m}}.
   $$

**Proof.**
Here $\bar\mu$ is the uniform probability distribution on $\mathcal X$, and in the coordinates of $\mathbb R^d$ modulo $\frac{2\pi}{\sqrt m}\mathbb Z^d$, the dynamics reads $\mathrm{d}X_t = V_t\,\mathrm{d}t$, $\mathrm{d}V_t = -\gamma V_t\,\mathrm{d}t + \sqrt{2\gamma}\,\mathrm{d}B_t$.

1. **Exact integral representation.** Under the stationary start $Z_0 \sim \mu$, $(V_t)_{t \geqslant 0}$ is a stationary Ornstein–Uhlenbeck process in $\mathbb R^d$ independent of $X_0$, with covariance $\mathbb E[V_s V_{s'}^\top] = e^{-\gamma|s - s'|} I_d$. Hence the displacement $X_t - X_0 = \int_0^t V_s\,\mathrm{d}s$ is centered Gaussian, independent of $X_0$, with covariance matrix
   $$
   \int_0^t \int_0^t e^{-\gamma|s - s'|}\,\mathrm{d}s'\,\mathrm{d}s\,I_d = 2\int_0^t \frac{1 - e^{-\gamma s}}{\gamma}\,\mathrm{d}s\,I_d = \frac{2}{\gamma^2}\bigl(\gamma t - 1 + e^{-\gamma t}\bigr)I_d.
   $$
   Let $f \in L^2(\bar\mu)$ be nonconstant with $\mu(f) = 0$, and define its Fourier coefficients $\hat f(k) := \mu(f\,e^{-\mathrm{i}\sqrt m\,k \cdot x})$ for $k \in \mathbb Z^d$, where $\hat f(0) = \mu(f) = 0$. By Parseval's identity on $\mathcal X$, for every $y \in \mathbb R^d$,
   $$
   \mu\bigl(f\,f(\cdot + y)\bigr) = \int_{\mathcal X} f(x)\,f(x + y)\,\bar\mu(\mathrm{d}x) = \sum_{k \in \mathbb Z^d \setminus \{0\}} |\hat f(k)|^2 e^{\mathrm{i}\sqrt m\,k \cdot y}.
   $$
   Taking expectation at $y = X_t - X_0$ using independence from $X_0 \sim \bar\mu$ and the Gaussian characteristic function $\mathbb E[e^{\mathrm{i}\sqrt m\,k \cdot (X_t - X_0)}] = \exp(-\frac{m|k|^2}{\gamma^2}(\gamma t - 1 + e^{-\gamma t}))$ gives
   $$
   \mathbb E[f(X_0) f(X_t)] = \sum_{k \in \mathbb Z^d \setminus \{0\}} |\hat f(k)|^2 \exp\Bigl(-\frac{m|k|^2}{\gamma^2}\bigl(\gamma t - 1 + e^{-\gamma t}\bigr)\Bigr).
   $$
   Since $|k|^2 \geqslant 1$ for all $k \in \mathbb Z^d \setminus \{0\}$ and $\sum_{k \neq 0} |\hat f(k)|^2 = \mu(f^2)$, substituting into part 1 of [variance_correlation](#variance::prop::variance_correlation) yields
   $$
   \sigma_f^2 \leqslant 2\mu(f^2)\int_0^\infty \exp\Bigl(-\frac{m}{\gamma^2}\bigl(\gamma t - 1 + e^{-\gamma t}\bigr)\Bigr)\,\mathrm{d}t.
   $$
   Equality is attained by $f(x) = \cos(\sqrt m\,x_1)$, whose Fourier coefficients vanish except for $k = \pm(1, 0, \dots, 0)$ (where $|k| = 1$). Taking the supremum over $f$ and changing variables to $s = \gamma t$ gives the stated formula.

2. **Two-sided bounds.** For all $s \geqslant 0$, elementary convexity bounds give $e^{-s} \leqslant 1 - s + \frac{s^2}{2}$ and $e^{-s} \leqslant 1$, hence $s - 1 + e^{-s} \leqslant \min(\frac{s^2}{2}, s)$. Substituting each bound into the integral of part 1 yields
   $$
   \int_0^\infty \exp\Bigl(-\frac{m}{\gamma^2}\bigl(s - 1 + e^{-s}\bigr)\Bigr)\,\mathrm{d}s
   \geqslant \max\Bigl(\int_0^\infty e^{-\frac{m s^2}{2\gamma^2}}\,\mathrm{d}s,\ \int_0^\infty e^{-\frac{m s}{\gamma^2}}\,\mathrm{d}s\Bigr)
   = \max\Bigl(\frac{\gamma}{\sqrt m}\sqrt{\frac{\pi}{2}},\ \frac{\gamma^2}{m}\Bigr).
   $$
   Multiplying by $\frac{2}{\gamma}$ gives the lower bound $\mathbb V(\gamma) \geqslant \max(\frac{2\gamma}{m}, \sqrt{\frac{2\pi}{m}})$.

   For the upper bound, set $r(s) := \sqrt{2(s - 1 + e^{-s})}$ for $s \geqslant 0$. From $s - 1 + e^{-s} \leqslant \frac{s^2}{2}$ we have $r \leqslant s$, and by convexity of $e^s$ we have $s \leqslant e^s - 1$, so $r \leqslant e^s - 1$. Rearranging $r \leqslant e^s - 1$ gives $r e^{-s} \leqslant 1 - e^{-s}$, hence $r \leqslant (1 + r)(1 - e^{-s})$, which for every $s > 0$ reads
   $$
   \frac{\mathrm{d}r}{\mathrm{d}s} = \frac{1 - e^{-s}}{r} \geqslant \frac{1}{1 + r}.
   $$
   Therefore $\mathrm{d}s \leqslant (1 + r)\,\mathrm{d}r$. Changing variables from $s$ to $r \in [0, \infty)$ in part 1 yields
   $$
   \int_0^\infty \exp\Bigl(-\frac{m}{\gamma^2}\bigl(s - 1 + e^{-s}\bigr)\Bigr)\,\mathrm{d}s
   \leqslant \int_0^\infty e^{-\frac{m r^2}{2\gamma^2}}(1 + r)\,\mathrm{d}r
   = \frac{\gamma}{\sqrt m}\sqrt{\frac{\pi}{2}} + \frac{\gamma^2}{m}.
   $$
   Multiplying by $\frac{2}{\gamma}$ yields $\mathbb V(\gamma) \leqslant \frac{2\gamma}{m} + \sqrt{\frac{2\pi}{m}}$. $\blacksquare$
