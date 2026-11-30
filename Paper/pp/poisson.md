---
namespace: poisson
imports:
  - manifold.md
  - base.md
  - dynamics.md
  - decay.md
---

# Poisson Equation Regularity, Asymptotic Variance, and Mean-Square Error

This module constructs the Poisson solution $\Phi = \int_0^\infty e^{t\mathcal L}F\,\mathrm{d}t$ in $L^2(\mu)$ and $L^4(\mu)$, solves the auxiliary position Poisson equation $-\bar{\mathcal L} u = g$, establishes the regularity of the Poisson solution $\phi$ and sharp upper and lower bounds on the asymptotic variance $\sigma_f^2$, compares $\sigma_f^2$ with the overdamped Poisson solution, and proves explicit mean-square error bounds for time averages.

---

## 1. General Poisson Solution and Resolvent Estimates

<a id="poisson::def::poisson_integral"></a>`def::poisson_integral` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [dynamics::def::uld](dynamics.md#dynamics::def::uld)

**Definition (Poisson Integral).**
For $F \in L^2(\mu)$ with $\mu(F) = 0$, the Poisson solution of $F$ is defined as the Bochner integral in $L^2(\mu)$
$$
\Phi := \int_0^\infty e^{t\mathcal L}F\,\mathrm{d}t.
$$
For a test function of position $f \in L^2(\bar\mu)$, its Poisson solution is defined by taking $F = f - \mu(f)$, namely
$$
\phi := \int_0^\infty \bigl(e^{t\mathcal L}f - \mu(f)\bigr)\,\mathrm{d}t.
$$

<a id="poisson::lem::resolvent"></a>`lem::resolvent` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [decay::def::decay_rate](decay.md#decay::def::decay_rate), [def::poisson_integral](#poisson::def::poisson_integral)

**Lemma (Resolvent Estimates in $L^2(\mu)$ and $L^4(\mu)$).**
Let $F \in L^2(\mu)$ with $\mu(F) = 0$. Then:

1. The integral defining $\Phi$ converges absolutely in $L^2(\mu)$, satisfies $\mu(\Phi) = 0$, belongs to $\mathrm{Dom}(\mathcal L)$, solves $\mathcal L\Phi = -F$, and obeys the semigroup integral identity
   $$
   e^{s\mathcal L}\Phi - \Phi = -\int_0^s e^{r\mathcal L}F\,\mathrm{d}r, \qquad \forall s \geqslant 0.
   $$
2. With the rate $\lambda$ of [decay_rate](decay.md#decay::def::decay_rate),
   $$
   \|\Phi\|_{L^2(\mu)} \leqslant \frac{2}{\lambda}\|F\|_{L^2(\mu)},
   \qquad
   \gamma\,\mu\bigl(|\nabla_v\Phi|^2\bigr) = \mu(\Phi F) \leqslant \frac{2}{\lambda}\|F\|_{L^2(\mu)}^2.
   $$
3. If in addition $F \in L^4(\mu)$, then $\Phi \in L^4(\mu)$ and
   $$
   \|\Phi\|_{L^4(\mu)} \leqslant \frac{1}{\lambda}\Bigl(\frac{5}{2} + \log 2\Bigr)\|F\|_{L^4(\mu)}.
   $$

**Proof.**

1. **Convergence, domain membership, and semigroup identity.** By part 1 of [decay](decay.md#decay::thm::decay), $\|e^{t\mathcal L}F\|_{L^2(\mu)} \leqslant e^{1/2 - \lambda t}\|F\|_{L^2(\mu)}$ is integrable on $[0, \infty)$, so by Minkowski's integral inequality the Bochner integral $\Phi = \int_0^\infty e^{t\mathcal L}F\,\mathrm{d}t$ converges in $L^2(\mu)$. Since $\mu(e^{t\mathcal L}F) = \mu(F) = 0$ for every $t \geqslant 0$, continuity of the expectation functional gives $\mu(\Phi) = 0$.

   For any $s \geqslant 0$, applying the bounded linear operator $e^{s\mathcal L}$ inside the Bochner integral and changing variables $r = t + s$ gives
   $$
   e^{s\mathcal L}\Phi - \Phi = \int_0^\infty e^{(t+s)\mathcal L}F\,\mathrm{d}t - \int_0^\infty e^{t\mathcal L}F\,\mathrm{d}t = \int_s^\infty e^{r\mathcal L}F\,\mathrm{d}r - \int_0^\infty e^{r\mathcal L}F\,\mathrm{d}r = -\int_0^s e^{r\mathcal L}F\,\mathrm{d}r.
   $$
   Dividing by $s > 0$ and letting $s \downarrow 0$, strong continuity of $(e^{r\mathcal L})_{r \geqslant 0}$ in $L^2(\mu)$ from part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness) implies $\frac{1}{s}(e^{s\mathcal L}\Phi - \Phi) \to -F$ in $L^2(\mu)$, so $\Phi \in \mathrm{Dom}(\mathcal L)$ and $\mathcal L\Phi = -F$.

2. **$L^2(\mu)$ and dissipation bounds.** Applying Minkowski's integral inequality with part 1 of [lp_decay](decay.md#decay::lem::lp_decay) gives
   $$
   \|\Phi\|_{L^2(\mu)} \leqslant \int_0^\infty \min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)\,\mathrm{d}t\,\|F\|_{L^2(\mu)} = \Bigl(\frac{1}{2\lambda} + \int_{\frac{1}{2\lambda}}^\infty e^{\frac{1}{2} - \lambda t}\,\mathrm{d}t\Bigr)\|F\|_{L^2(\mu)} = \frac{3}{2\lambda}\|F\|_{L^2(\mu)} \leqslant \frac{2}{\lambda}\|F\|_{L^2(\mu)}.
   $$
   Applying part 2 of [domain](dynamics.md#dynamics::lem::domain) to $\varrho = \Phi$ with $\mathcal L\Phi = -F$ gives $\gamma\,\mu(|\nabla_v\Phi|^2) = -\mu(\Phi\,\mathcal L\Phi) = \mu(\Phi F)$, and Cauchy–Schwarz combined with the $L^2(\mu)$ bound yields $\mu(\Phi F) \leqslant \|\Phi\|_{L^2(\mu)}\|F\|_{L^2(\mu)} \leqslant \frac{2}{\lambda}\|F\|_{L^2(\mu)}^2$.

3. **$L^4(\mu)$ bound.** Suppose $F \in L^4(\mu)$. By part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness), $t \mapsto e^{t\mathcal L}F$ is continuous in $L^4(\mu)$ and contracts $L^4(\mu)$, and by part 2 of [lp_decay](decay.md#decay::lem::lp_decay) for $p = 4$ with $\mu(F) = 0$, Minkowski's integral inequality in $L^4(\mu)$ yields
   $$
   \|\Phi\|_{L^4(\mu)} \leqslant \int_0^\infty \min\bigl(1, \sqrt 2\,e^{\frac{1}{4} - \frac{\lambda t}{2}}\bigr)\,\mathrm{d}t\,\|F\|_{L^4(\mu)}.
   $$
   The integrand equals $1$ until $\sqrt 2\,e^{\frac{1}{4} - \frac{\lambda t}{2}} = 1$, that is, $t_* := \frac{1}{\lambda}(\frac{1}{2} + \log 2)$, and equals $e^{-\frac{\lambda}{2}(t - t_*)}$ for $t \geqslant t_*$. Evaluating the integral explicitly gives
   $$
   \int_0^\infty \min\bigl(1, \sqrt 2\,e^{\frac{1}{4} - \frac{\lambda t}{2}}\bigr)\,\mathrm{d}t = t_* + \int_{t_*}^\infty e^{-\frac{\lambda}{2}(t - t_*)}\,\mathrm{d}t = \frac{1}{\lambda}\Bigl(\frac{1}{2} + \log 2\Bigr) + \frac{2}{\lambda} = \frac{1}{\lambda}\Bigl(\frac{5}{2} + \log 2\Bigr),
   $$
   which establishes the $L^4(\mu)$ estimate. $\blacksquare$

---

## 2. Auxiliary Position Poisson Equation

<a id="poisson::lem::position_poisson"></a>`lem::position_poisson` << [manifold::def::differential_operators](manifold.md#manifold::def::differential_operators), [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [manifold::def::overdamped_operator](manifold.md#manifold::def::overdamped_operator)

**Lemma (Smooth Solution and Gradient–Hessian Bounds for $-\bar{\mathcal L} u = g$).**
Let $g \in C^\infty(\mathcal X) \cap L^2(\bar\mu)$ with $\mu(g) = 0$. Then the position Poisson equation $-\bar{\mathcal L} u = g$ admits a smooth solution $u \in C^\infty(\mathcal X)$ with $\mu(u) = 0$ such that:

1. For every function $h$ on $\mathcal X$ with $h, \nabla h \in L^2(\bar\mu)$, $\mu(\nabla u \cdot \nabla h) = \mu(g h)$.
2. The gradient and Hessian of $u$ belong to $L^2(\bar\mu)$ and satisfy
   $$
   \mu\bigl(|\nabla u|^2\bigr) \leqslant \frac{1}{m}\,\mu(g^2),
   \qquad
   \mu\bigl(|\nabla^2 u|^2\bigr) \leqslant \frac{m + K}{m}\,\mu(g^2).
   $$

**Proof.**

1. **Existence, weak form, and smoothness.** Let $\mathcal H := \{h \in L^2(\bar\mu) : \nabla h \in L^2(\bar\mu),\ \mu(h) = 0\}$ be the Sobolev space of mean-zero functions with weak gradient $\nabla h \in L^2(\bar\mu)$, equipped with the Dirichlet inner product $(h_1, h_2)_{\mathcal H} := \mu(\nabla h_1 \cdot \nabla h_2)$.

   By density of $C^1(\mathcal X) \cap \mathcal H$ in $\mathcal H$, [poincare](base.md#base::as::poincare) extends to all $h \in \mathcal H$ and gives $\mu(h^2) \leqslant m^{-1}\mu(|\nabla h|^2)$, so $\mathcal H$ is a Hilbert space and $h \mapsto \mu(gh)$ is a bounded linear functional on $\mathcal H$. By the Riesz representation theorem, there exists a unique $u \in \mathcal H$ such that

   <a id="poisson::eq::position_weak"></a>`eq::position_weak`
   $$
   \mu(\nabla u \cdot \nabla h) = \mu(gh)
   $$

   for every $h \in \mathcal H$. Because adding a constant to $h$ changes neither side of [position_weak](#poisson::eq::position_weak) (since $\mu(g) = 0$), the identity holds for every $h$ with $h, \nabla h \in L^2(\bar\mu)$.

   Restricting to $h \in C_c^\infty(\mathcal X)$, [position_weak](#poisson::eq::position_weak) states precisely that $u$ is a weak solution of the smooth-coefficient divergence-form elliptic equation $-\operatorname{div}(e^{-U}\nabla u) = e^{-U}g$ (equivalently $-\bar{\mathcal L} u = g$ in distributions). Since $g \in C^\infty(\mathcal X)$, interior elliptic regularity ([Gilbarg_Trudinger_2001](references.md#references::ref::Gilbarg_Trudinger_2001)) gives $u \in C^\infty(\mathcal X)$ with $-\bar{\mathcal L} u = g$ pointwise on $\mathcal X$.

2. **Gradient and Hessian estimates.** Testing [position_weak](#poisson::eq::position_weak) with $h = u$ and applying Cauchy–Schwarz and [poincare](base.md#base::as::poincare) gives
   $$
   \mu\bigl(|\nabla u|^2\bigr) = \mu(g u) \leqslant \mu(g^2)^{1/2}\,\mu(u^2)^{1/2} \leqslant \frac{1}{\sqrt m}\,\mu(g^2)^{1/2}\,\mu\bigl(|\nabla u|^2\bigr)^{1/2},
   $$
   and squaring yields $\mu(|\nabla u|^2) \leqslant \frac{1}{m}\mu(g^2)$. Since $u \in C^\infty(\mathcal X)$ with $u \in L^2(\bar\mu)$ and $\bar{\mathcal L} u = -g \in L^2(\bar\mu)$, part 2 of [eigenfunctions](decay.md#decay::lem::eigenfunctions) yields $\nabla^2 u \in L^2(\bar\mu)$ and
   $$
   \mu\bigl(|\nabla^2 u|^2\bigr) \leqslant \mu(g^2) + K\,\mu\bigl(|\nabla u|^2\bigr) \leqslant \Bigl(1 + \frac{K}{m}\Bigr)\mu(g^2) = \frac{m + K}{m}\,\mu(g^2). \qquad \blacksquare
   $$

---

## 3. Regularity of the Poisson Solution and Variance Bounds

<a id="poisson::thm::poisson"></a>`thm::poisson` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [def::poisson_integral](#poisson::def::poisson_integral)

**Theorem (Regularity of the Poisson Solution, Variance Upper Bound, and Martingale Decomposition).**
Let $\gamma > 0$ and $f \in L^2(\bar\mu)$, and let $\phi$ be the Poisson solution of $f$<sup>[poisson_integral](#poisson::def::poisson_integral)</sup>. Then:

1. The integral defining $\phi$ converges in $L^2(\mu)$, $\phi \in \mathrm{Dom}(\mathcal L)$ with $\mu(\phi) = 0$ and $\mathcal L\phi = -(f - \mu(f))$, $\phi$ is a weak solution of the Poisson equation<sup>[weak_poisson](base.md#base::def::weak_poisson)</sup> (and a strong solution if $f \in C^\infty(\mathcal X)$), and the energy identity holds:
   $$
   \gamma\,\mu\bigl(|\nabla_v\phi|^2\bigr) = \mu\bigl(\phi\,(f - \mu(f))\bigr).
   $$
2. The asymptotic variance $\sigma_f^2 = 2\gamma\|\nabla_v\phi\|_{L^2(\mu)}^2$ satisfies
   $$
   \sigma_f^2 \leqslant \frac{2(\gamma^2 + m + K)}{m\gamma}\,\mu\bigl((f - \mu(f))^2\bigr).
   $$
3. The $L^2(\mu)$ norm of $\phi$ is controlled by $\sigma_f^2$:
   $$
   \|\phi\|_{L^2(\mu)}^2 \leqslant \frac{\gamma^2 + 2m + K}{2m\gamma}\,\sigma_f^2.
   $$
4. For every $t \geqslant 0$, along the dynamics $(Z_t)_{t \geqslant 0}$ from $\mu$-almost every initial state, Itô's martingale decomposition holds almost surely:
   $$
   \int_0^t \bigl(f(X_s) - \mu(f)\bigr)\,\mathrm{d}s = \phi(Z_0) - \phi(Z_t) + \sqrt{2\gamma}\int_0^t \nabla_v\phi(Z_s) \cdot \mathrm{d}B_s,
   $$
   and passing to the continuous semimartingale modification of $t \mapsto \phi(Z_t)$ makes the identity hold simultaneously for all $t \geqslant 0$ almost surely from $\mu$-almost every initial state.

**Proof.**
Replacing $f$ by $f - \mu(f)$ leaves $\phi$, $\sigma_f^2$, and all conclusions unchanged, so we assume without loss of generality that $\mu(f) = 0$.

1. **Weak and strong regularity and energy identity.** Applying part 1 and part 2 of [resolvent](#poisson::lem::resolvent) to $F = f$ shows that $\phi$ converges in $L^2(\mu)$, satisfies $\mu(\phi) = 0$, belongs to $\mathrm{Dom}(\mathcal L)$, solves $\mathcal L\phi = -f$, and obeys $\gamma\,\mu(|\nabla_v\phi|^2) = \mu(\phi f)$. By part 1 and part 4 of [domain](dynamics.md#dynamics::lem::domain), $\nabla_v\phi \in L^2(\mu)$ and every $\psi \in C^1(T\mathcal X)$ with $\psi, \mathcal A\psi, \nabla_v\psi \in L^2(\mu)$ satisfies
   $$
   \mu(\phi\,\mathcal A\psi) + \gamma\,\mu(\nabla_v\phi \cdot \nabla_v\psi) = \mu\bigl((-\mathcal L\phi)\,\psi\bigr) = \mu(f\psi),
   $$
   so $\phi$ is a weak solution. If $f \in C^\infty(\mathcal X)$, then $\mathcal L\phi = -f \in C^\infty(T\mathcal X)$, and part 6 of [domain](dynamics.md#dynamics::lem::domain) shows that $\phi \in C^\infty(T\mathcal X)$ is a strong solution.

2. **Upper bound on the asymptotic variance.** Let $g \in C^\infty(\mathcal X) \cap L^2(\bar\mu)$ with $\mu(g) = 0$, and let $u \in C^\infty(\mathcal X)$ be the solution of $-\bar{\mathcal L} u = g$ given by [position_poisson](#poisson::lem::position_poisson). Consider the test function $\psi := v \cdot \nabla u \in C^1(T\mathcal X)$. By [phase_gradients](manifold.md#manifold::def::phase_gradients), $\nabla_v\psi = \nabla u$ and $\nabla_x\psi = \nabla^2 u\,v$, while $\nabla_v^* \cdot (\nabla^2 u\,v) = -\Delta u + v \cdot \nabla^2 u\,v$. Using $\bar{\mathcal L} u = \Delta u - \nabla U \cdot \nabla u = -g$, we compute

   <a id="poisson::eq::transport"></a>`eq::transport`
   $$
   \mathcal A(v \cdot \nabla u) = v \cdot \nabla^2 u\,v - \nabla U \cdot \nabla u = \nabla_v^* \cdot (\nabla^2 u\,v) + \Delta u - \nabla U \cdot \nabla u = \nabla_v^* \cdot (\nabla^2 u\,v) - g.
   $$

   By part 2 of [position_poisson](#poisson::lem::position_poisson) and the finite Gaussian moments of $v$ under $\mu$, both $\psi = v \cdot \nabla u$ and the field $W := \nabla^2 u\,v$ satisfy the $L^2(\mu)$ integrability hypotheses of [weak_poisson](base.md#base::def::weak_poisson) and part 1 of [domain](dynamics.md#dynamics::lem::domain). Because $f$ depends only on $x$ and $v$ is centered Gaussian given $x$, $\mu(f\,v \cdot \nabla u) = 0$. Substituting $\psi = v \cdot \nabla u$ into the weak Poisson equation and applying [transport](#poisson::eq::transport) together with part 1 of [domain](dynamics.md#dynamics::lem::domain) yields
   $$
   0 = \mu\bigl(\phi\,\mathcal A(v \cdot \nabla u)\bigr) + \gamma\,\mu(\nabla_v\phi \cdot \nabla u) = \mu\bigl(\phi\,\nabla_v^* \cdot (\nabla^2 u\,v)\bigr) - \mu(\phi g) + \gamma\,\mu(\nabla_v\phi \cdot \nabla u),
   $$
   and hence

   <a id="poisson::eq::variance_identity"></a>`eq::variance_identity`
   $$
   \mu(\phi g) = \mu\bigl(\nabla_v\phi \cdot (\nabla^2 u\,v + \gamma\nabla u)\bigr).
   $$

   Applying part 3 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting) with $a = \gamma\nabla u$ and $A = -\nabla^2 u$ and inserting part 2 of [position_poisson](#poisson::lem::position_poisson) gives

   <a id="poisson::ineq::variance_position"></a>`ineq::variance_position`
   $$
   \mu\bigl(|\nabla^2 u\,v + \gamma\nabla u|^2\bigr) = \mu\bigl(|\nabla^2 u|^2\bigr) + \gamma^2\mu\bigl(|\nabla u|^2\bigr) \leqslant \frac{\gamma^2 + m + K}{m}\,\mu(g^2).
   $$

   By part 1 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), $\mu(\phi g) = \mu(\langle\phi\rangle g)$. Applying Cauchy–Schwarz to [variance_identity](#poisson::eq::variance_identity) and using [variance_position](#poisson::ineq::variance_position) gives
   $$
   \mu(\langle\phi\rangle g)^2 \leqslant \frac{\gamma^2 + m + K}{m}\,\|\nabla_v\phi\|_{L^2(\mu)}^2\,\mu(g^2).
   $$
   Since $\mu(\langle\phi\rangle) = \mu(\phi) = 0$ and $\{g \in C^\infty(\mathcal X) \cap L^2(\bar\mu) : \mu(g) = 0\}$ is dense in $\{g \in L^2(\bar\mu) : \mu(g) = 0\}$, taking the supremum over unit-norm $g$ yields

   <a id="poisson::ineq::average_bound"></a>`ineq::average_bound`
   $$
   \|\langle\phi\rangle\|_{L^2(\mu)}^2 \leqslant \frac{\gamma^2 + m + K}{m}\,\|\nabla_v\phi\|_{L^2(\mu)}^2.
   $$

   Combining the energy identity of part 1 with part 1 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), Cauchy–Schwarz, and [average_bound](#poisson::ineq::average_bound) yields
   $$
   \gamma\|\nabla_v\phi\|_{L^2(\mu)}^2 = \mu(\phi f) = \mu(\langle\phi\rangle f) \leqslant \|\langle\phi\rangle\|_{L^2(\mu)}\|f\|_{L^2(\mu)} \leqslant \Bigl(\frac{\gamma^2 + m + K}{m}\Bigr)^{1/2}\|\nabla_v\phi\|_{L^2(\mu)}\|f\|_{L^2(\mu)}.
   $$
   Dividing by $\|\nabla_v\phi\|_{L^2(\mu)}$ (the inequality is trivial if $\|\nabla_v\phi\|_{L^2(\mu)} = 0$), squaring, and multiplying by $2/\gamma$ yields $\sigma_f^2 = 2\gamma\|\nabla_v\phi\|_{L^2(\mu)}^2 \leqslant \frac{2(\gamma^2 + m + K)}{m\gamma}\mu(f^2)$.

3. **$L^2(\mu)$ bound on $\phi$.** Combining part 2 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), [average_bound](#poisson::ineq::average_bound), and part 3 of [domain](dynamics.md#dynamics::lem::domain) gives
   $$
   \|\phi\|_{L^2(\mu)}^2 = \|\langle\phi\rangle\|_{L^2(\mu)}^2 + \|\phi - \langle\phi\rangle\|_{L^2(\mu)}^2 \leqslant \Bigl(\frac{\gamma^2 + m + K}{m} + 1\Bigr)\|\nabla_v\phi\|_{L^2(\mu)}^2 = \frac{\gamma^2 + 2m + K}{2m\gamma}\,\sigma_f^2.
   $$

4. **Martingale decomposition.** Applying part 5 of [domain](dynamics.md#dynamics::lem::domain) to $\varrho = \phi \in \mathrm{Dom}(\mathcal L)$ with $\mathcal L\phi = -f$ yields
   $$
   \phi(Z_t) = \phi(Z_0) - \int_0^t f(X_s)\,\mathrm{d}s + \sqrt{2\gamma}\int_0^t \nabla_v\phi(Z_s) \cdot \mathrm{d}B_s
   $$
   almost surely for each $t \geqslant 0$ along the stationary dynamics ($Z_0 \sim \mu$), and hence from $\mu$-almost every initial state $z \in T\mathcal X$. Passing to the continuous semimartingale modification of $t \mapsto \phi(Z_t)$ from part 5 of [domain](dynamics.md#dynamics::lem::domain) yields the simultaneous all-$t$ form, and rearranging gives the claimed decomposition. $\blacksquare$

---

<a id="poisson::lem::variance_lower"></a>`lem::variance_lower` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [def::poisson_integral](#poisson::def::poisson_integral)

**Lemma (Variational Lower Bound on the Asymptotic Variance).**
Let $\gamma > 0$ and $f \in L^2(\bar\mu)$ with $\mu(f) = 0$, and let $\sigma_f^2$ be its asymptotic variance. Then every function $g$ on $\mathcal X$ with $g, \nabla g \in L^2(\bar\mu)$ satisfies
$$
\mu(f g)^2 \leqslant \frac{\sigma_f^2}{2\gamma}\,\mu\bigl(|\nabla g|^2\bigr).
$$

**Proof.**
First let $g \in C^1(\mathcal X)$ with $g, \nabla g \in L^2(\bar\mu)$. Since $g$ depends only on $x$, we have $\nabla_v g = 0$ and
$$
\mathcal A g = v \cdot \nabla g = \nabla_v^* \cdot (\nabla g) \in L^2(\mu).
$$
Let $\phi$ be the Poisson solution of $f$<sup>[poisson_integral](#poisson::def::poisson_integral)</sup>. Testing the weak Poisson equation of part 1 of [poisson](#poisson::thm::poisson) with $\psi = g$ and then applying part 1 of [domain](dynamics.md#dynamics::lem::domain) to $\varrho = \phi$ and $W = \nabla g$ gives
$$
\mu(f g) = \mu(\phi\,\mathcal A g) + \gamma\,\mu(\nabla_v\phi \cdot \nabla_v g) = \mu\bigl(\phi\,\nabla_v^* \cdot (\nabla g)\bigr) = \mu(\nabla_v\phi \cdot \nabla g).
$$
By Cauchy–Schwarz and $\sigma_f^2 = 2\gamma\mu(|\nabla_v\phi|^2)$,
$$
\mu(f g)^2 \leqslant \mu\bigl(|\nabla_v\phi|^2\bigr)\,\mu\bigl(|\nabla g|^2\bigr) = \frac{\sigma_f^2}{2\gamma}\,\mu\bigl(|\nabla g|^2\bigr).
$$
By density of $C^1(\mathcal X) \cap \{g : g, \nabla g \in L^2(\bar\mu)\}$ in $\{g : g, \nabla g \in L^2(\bar\mu)\}$ with respect to the norm $(\mu(g^2) + \mu(|\nabla g|^2))^{1/2}$, the inequality extends to all $g$ with $g, \nabla g \in L^2(\bar\mu)$. $\blacksquare$

---

<a id="poisson::cor::variance"></a>`cor::variance` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [def::poisson_integral](#poisson::def::poisson_integral)

**Corollary ($L^4(\mu)$ Poisson Estimate and Asymptotic Variance Lower Bounds).**
Let $\gamma > 0$ and $f \in L^2(\bar\mu)$, and let $\phi$ be the Poisson solution of $f$ with asymptotic variance $\sigma_f^2$. Then:

1. If $f \in L^4(\bar\mu)$, then
   $$
   \|\phi\|_{L^4(\mu)} \leqslant \frac{12(\gamma + \sqrt m + \sqrt K)^2}{m\gamma}\,\|f - \mu(f)\|_{L^4(\mu)}.
   $$
2. If $\nabla f \in L^2(\bar\mu)$ and $\mu(|\nabla f|^2) > 0$, then
   $$
   \sigma_f^2 \geqslant 2\gamma\,\frac{\mu\bigl((f - \mu(f))^2\bigr)^2}{\mu\bigl(|\nabla f|^2\bigr)}.
   $$
3. Taking the supremum over nonconstant $f \in C^1(\mathcal X)$ with $\nabla f \in L^2(\bar\mu)$ yields
   $$
   \frac{2\gamma}{m^2} \leqslant \sup_{f \in C^1(\mathcal X)} \frac{\sigma_f^2}{\mu\bigl(|\nabla f|^2\bigr)} \leqslant \frac{2(\gamma^2 + m + K)}{m^2\gamma}.
   $$

**Proof.**
Without loss of generality assume $\mu(f) = 0$.

1. **$L^4(\mu)$ bound on $\phi$.** From part 2 of [decay](decay.md#decay::thm::decay), noting that $2\sqrt{\frac{\sqrt 5 - 1}{2}} < 2$ and $\frac{3 + \sqrt 5}{2} < 3$, we have
   $$
   \gamma^2 + 2\sqrt{\frac{\sqrt 5 - 1}{2}}\,\gamma\sqrt m + \frac{3 + \sqrt 5}{2}\,m + K \leqslant 3(\gamma + \sqrt m + \sqrt K)^2,
   $$
   and hence $\frac{1}{\lambda} \leqslant \frac{3(\gamma + \sqrt m + \sqrt K)^2}{m\gamma}$. Substituting this into part 3 of [resolvent](#poisson::lem::resolvent) with $F = f$ and using $3(\frac{5}{2} + \log 2) < 3(2.5 + 0.7) = 9.6 < 12$ yields
   $$
   \|\phi\|_{L^4(\mu)} \leqslant \frac{3(\frac{5}{2} + \log 2)(\gamma + \sqrt m + \sqrt K)^2}{m\gamma}\|f\|_{L^4(\mu)} \leqslant \frac{12(\gamma + \sqrt m + \sqrt K)^2}{m\gamma}\|f\|_{L^4(\mu)}.
   $$

2. **Lower bound on $\sigma_f^2$.** Applying [variance_lower](#poisson::lem::variance_lower) with $g = f$ gives $\mu(f^2)^2 \leqslant \frac{\sigma_f^2}{2\gamma}\mu(|\nabla f|^2)$. Dividing by $\mu(|\nabla f|^2) > 0$ and multiplying by $2\gamma$ gives the stated lower bound.

3. **Two-sided supremum over gradient-normalized observables.** For every $f \in C^1(\mathcal X)$ with $0 < \mu(|\nabla f|^2) < \infty$, part 2 of [poisson](#poisson::thm::poisson) combined with [poincare](base.md#base::as::poincare) gives
   $$
   \frac{\sigma_f^2}{\mu(|\nabla f|^2)} \leqslant \frac{2(\gamma^2 + m + K)}{m\gamma}\cdot\frac{\mu((f - \mu(f))^2)}{\mu(|\nabla f|^2)} \leqslant \frac{2(\gamma^2 + m + K)}{m^2\gamma}.
   $$
   Conversely, part 2 yields $\frac{\sigma_f^2}{\mu(|\nabla f|^2)} \geqslant 2\gamma\bigl(\frac{\mu((f - \mu(f))^2)}{\mu(|\nabla f|^2)}\bigr)^2$. Taking the supremum over $f \in C^1(\mathcal X)$ and using that $m^{-1}$ is the smallest Poincaré constant in [poincare](base.md#base::as::poincare) yields the lower bound $\frac{2\gamma}{m^2}$. $\blacksquare$

---

<a id="poisson::prop::overdamped_comparison"></a>`prop::overdamped_comparison` << [manifold::def::overdamped_operator](manifold.md#manifold::def::overdamped_operator), [base::def::weak_poisson](base.md#base::def::weak_poisson), [def::poisson_integral](#poisson::def::poisson_integral)

**Proposition (Comparison with the Overdamped Poisson Solution).**
Let $\gamma > 0$ and $f \in L^2(\bar\mu)$, and let $\bar\phi$ be the unique mean-zero solution of $-\bar{\mathcal L}\bar\phi = f - \mu(f)$ on $\mathcal X$ (in the domain of the self-adjoint extension of $\bar{\mathcal L}$). Then the asymptotic variance $\sigma_f^2$ of $f$ under the underdamped Langevin dynamics satisfies
$$
2\gamma\,\mu\bigl(|\nabla\bar\phi|^2\bigr) \leqslant \sigma_f^2 \leqslant 2\gamma\,\mu\bigl(|\nabla\bar\phi|^2\bigr) + \frac{2}{\gamma}\,\mu\bigl(|\nabla^2\bar\phi|^2\bigr).
$$

**Proof.**
Assume $\mu(f) = 0$. First suppose $f \in C^\infty(\mathcal X) \cap L^2(\bar\mu)$, so that $\bar\phi$ coincides with the smooth solution $u$ of [position_poisson](#poisson::lem::position_poisson) for $g = f$.

1. **Lower bound.** By part 1 of [position_poisson](#poisson::lem::position_poisson) with $h = \bar\phi$, we have $\mu(f\bar\phi) = \mu(|\nabla\bar\phi|^2)$. Applying [variance_lower](#poisson::lem::variance_lower) with $g = \bar\phi$ gives $\mu(|\nabla\bar\phi|^2)^2 = \mu(f\bar\phi)^2 \leqslant \frac{\sigma_f^2}{2\gamma}\mu(|\nabla\bar\phi|^2)$, whence $2\gamma\mu(|\nabla\bar\phi|^2) \leqslant \sigma_f^2$.
2. **Upper bound.** In the proof of part 2 of [poisson](#poisson::thm::poisson), taking $g = f$ (so $u = \bar\phi$) gives $\gamma\|\nabla_v\phi\|_{L^2(\mu)}^2 = \mu(\phi f) = \mu(\nabla_v\phi \cdot (\nabla^2\bar\phi\,v + \gamma\nabla\bar\phi))$ and $\mu(|\nabla^2\bar\phi\,v + \gamma\nabla\bar\phi|^2) = \mu(|\nabla^2\bar\phi|^2) + \gamma^2\mu(|\nabla\bar\phi|^2)$. Applying Cauchy–Schwarz yields
   $$
   \gamma\|\nabla_v\phi\|_{L^2(\mu)}^2 \leqslant \|\nabla_v\phi\|_{L^2(\mu)}\Bigl(\mu\bigl(|\nabla^2\bar\phi|^2\bigr) + \gamma^2\mu\bigl(|\nabla\bar\phi|^2\bigr)\Bigr)^{1/2},
   $$
   which upon squaring and multiplying by $2/\gamma$ yields $\sigma_f^2 \leqslant 2\gamma\mu(|\nabla\bar\phi|^2) + \frac{2}{\gamma}\mu(|\nabla^2\bar\phi|^2)$.

For general $f \in L^2(\bar\mu)$ with $\mu(f) = 0$, choose $f_n \in C^\infty(\mathcal X) \cap L^2(\bar\mu)$ with $\mu(f_n) = 0$ and $f_n \to f$ in $L^2(\bar\mu)$.

By part 2 of [resolvent](#poisson::lem::resolvent), the corresponding Poisson solutions satisfy $\nabla_v\phi_n \to \nabla_v\phi$ in $L^2(\mu)$ (hence $\sigma_{f_n}^2 \to \sigma_f^2$), and by part 2 of [position_poisson](#poisson::lem::position_poisson), $\nabla\bar\phi_n \to \nabla\bar\phi$ and $\nabla^2\bar\phi_n \to \nabla^2\bar\phi$ in $L^2(\bar\mu)$. Passing to the limit $n \to \infty$ extends both inequalities to all $f \in L^2(\bar\mu)$. $\blacksquare$

---

## 4. Mean-Square Error of Time Averages

<a id="poisson::cor::second_moment"></a>`cor::second_moment` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [dynamics::def::uld](dynamics.md#dynamics::def::uld)

**Corollary (Explicit Mean-Square Error Bounds for Time Averages).**
Let $\gamma > 0$ and $f \in L^2(\bar\mu)$. Along the stationary underdamped Langevin dynamics $(Z_t)_{t \geqslant 0}$ with $Z_0 \sim \mu$, for every $t > 0$,
$$
\Bigl(\frac{1}{t} - \frac{2(\gamma^2 + 2m + K)}{m\gamma t^2}\Bigr)\sigma_f^2 \leqslant \mathbb E\biggl[\Bigl(\frac{1}{t}\int_0^t f(X_s)\,\mathrm{d}s - \mu(f)\Bigr)^2\biggr] \leqslant \Bigl(\frac{1}{t} + \frac{2}{\gamma t^2}\Bigr)\sigma_f^2.
$$

**Proof.**
Without loss of generality assume $\mu(f) = 0$, and let $\phi$ be the Poisson solution of $f$<sup>[poisson_integral](#poisson::def::poisson_integral)</sup>. Since $Z_0 \sim \mu$, the Markov property gives $\mathbb E[f(X_{s'})f(X_s)] = \mu(f\,e^{(s-s')\mathcal L}f)$ for $0 \leqslant s' \leqslant s$. Expanding the square of $\int_0^t f(X_s)\,\mathrm{d}s$, exploiting symmetry in $(s, s')$, changing variables $r = s - s'$, and applying the semigroup integral identity of part 1 of [resolvent](#poisson::lem::resolvent) yields

<a id="poisson::eq::second_moment_double"></a>`eq::second_moment_double`
$$
\mathbb E\biggl[\Bigl(\int_0^t f(X_s)\,\mathrm{d}s\Bigr)^2\biggr]
= 2\int_0^t \int_0^s \mu\bigl(f\,e^{(s-s')\mathcal L}f\bigr)\,\mathrm{d}s'\,\mathrm{d}s
= 2\int_0^t \mu\Bigl(f\int_0^s e^{r\mathcal L}f\,\mathrm{d}r\Bigr)\,\mathrm{d}s
= 2\int_0^t \mu\bigl(f\,(\phi - e^{s\mathcal L}\phi)\bigr)\,\mathrm{d}s.
$$

By part 1 of [poisson](#poisson::thm::poisson), $2\mu(f\phi) = \sigma_f^2$. Because $f$ depends only on position, $f \circ \iota = f$ for the velocity flip $\iota$<sup>[flip](dynamics.md#dynamics::def::flip)</sup>. Applying part 2 of [reversal](dynamics.md#dynamics::lem::reversal) at time $s$ to $\psi_1 = f$ and $\psi_2 = \phi$ gives
$$
\mu(f\,e^{s\mathcal L}\phi) = \mu\bigl((e^{s\mathcal L}f)\,(\phi \circ \iota)\bigr), \qquad \forall s \geqslant 0.
$$
Integrating over $s \in [0, t]$ and applying part 1 of [resolvent](#poisson::lem::resolvent) a second time turns [second_moment_double](#poisson::eq::second_moment_double) into

<a id="poisson::eq::second_moment_integral"></a>`eq::second_moment_integral`
$$
\mathbb E\biggl[\Bigl(\int_0^t f(X_s)\,\mathrm{d}s\Bigr)^2\biggr]
= \sigma_f^2 t - 2\mu\Bigl(\Bigl(\int_0^t e^{s\mathcal L}f\,\mathrm{d}s\Bigr)\,(\phi \circ \iota)\Bigr)
= \sigma_f^2 t - 2\mu\bigl((\phi - e^{t\mathcal L}\phi)\,(\phi \circ \iota)\bigr).
$$

Since $\iota$ preserves $\mu$, $\|\phi \circ \iota\|_{L^2(\mu)} = \|\phi\|_{L^2(\mu)}$, so the polarization identity gives
$$
\mu\bigl(\phi(\phi \circ \iota)\bigr) = \|\phi\|_{L^2(\mu)}^2 - \frac{1}{2}\|\phi - \phi \circ \iota\|_{L^2(\mu)}^2 \leqslant \|\phi\|_{L^2(\mu)}^2,
$$
while Cauchy–Schwarz and $L^2(\mu)$-contractivity from part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness) give $|\mu((e^{t\mathcal L}\phi)(\phi \circ \iota))| \leqslant \|\phi\|_{L^2(\mu)}^2$. Combining both bounds in [second_moment_integral](#poisson::eq::second_moment_integral) yields

<a id="poisson::ineq::second_moment_gap"></a>`ineq::second_moment_gap`
$$
-4\|\phi\|_{L^2(\mu)}^2 \leqslant \mathbb E\biggl[\Bigl(\int_0^t f(X_s)\,\mathrm{d}s\Bigr)^2\biggr] - \sigma_f^2 t \leqslant \|\phi - \phi \circ \iota\|_{L^2(\mu)}^2,
$$
where the upper bound follows from
$$
-2\mu\bigl((\phi - e^{t\mathcal L}\phi)(\phi \circ \iota)\bigr) \leqslant -2\Bigl(\|\phi\|_{L^2(\mu)}^2 - \frac{1}{2}\|\phi - \phi \circ \iota\|_{L^2(\mu)}^2\Bigr) + 2\|\phi\|_{L^2(\mu)}^2 = \|\phi - \phi \circ \iota\|_{L^2(\mu)}^2.
$$

Dividing [second_moment_gap](#poisson::ineq::second_moment_gap) by $t^2$ and inserting part 3 of [poisson](#poisson::thm::poisson) gives the lower bound:
$$
\mathbb E\biggl[\Bigl(\frac{1}{t}\int_0^t f(X_s)\,\mathrm{d}s\Bigr)^2\biggr] \geqslant \frac{\sigma_f^2}{t} - \frac{4\|\phi\|_{L^2(\mu)}^2}{t^2} \geqslant \Bigl(\frac{1}{t} - \frac{2(\gamma^2 + 2m + K)}{m\gamma t^2}\Bigr)\sigma_f^2.
$$
For the upper bound, since the velocity average $\langle\phi\rangle$ satisfies $\langle\phi\rangle \circ \iota = \langle\phi\rangle$, the triangle inequality, $\iota$-invariance of $\mu$, and part 3 of [domain](dynamics.md#dynamics::lem::domain) yield
$$
\|\phi - \phi \circ \iota\|_{L^2(\mu)}^2 = \|(\phi - \langle\phi\rangle) - (\phi - \langle\phi\rangle) \circ \iota\|_{L^2(\mu)}^2 \leqslant 4\|\phi - \langle\phi\rangle\|_{L^2(\mu)}^2 \leqslant 4\|\nabla_v\phi\|_{L^2(\mu)}^2 = \frac{2}{\gamma}\sigma_f^2.
$$
Substituting this into the upper bound of [second_moment_gap](#poisson::ineq::second_moment_gap) and dividing by $t^2$ completes the proof. $\blacksquare$
