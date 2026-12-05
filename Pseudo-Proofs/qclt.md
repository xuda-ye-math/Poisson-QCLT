---
namespace: qclt
imports:
  - manifold.md
  - base.md
  - dynamics.md
  - decay.md
  - poisson.md
  - variance.md
---

# Quantitative Central Limit Theorem in Wasserstein-1 Distance

This module proves the quantitative central limit theorem for time averages of position observables $f \in C^1(\mathcal X)$ with bounded gradient $\|\nabla f\|_\infty < \infty$ along the stationary underdamped Langevin dynamics, achieving the optimal $t^{-1/2}$ rate in Wasserstein-1 distance with explicit dependence on $\gamma$, $m$, and $K$ and no dependence on the dimension $d$ or on $\sigma_f^2$.

---

## 1. Scaling Parameters and Higher Poisson Correctors

<a id="qclt::def::clt_quantities"></a>`def::clt_quantities` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::weak_poisson](base.md#base::def::weak_poisson), [base::def::wasserstein](base.md#base::def::wasserstein), [dynamics::def::uld](dynamics.md#dynamics::def::uld)

**Definition (CLT Scaling Parameters and Wasserstein-1 Error).**
For $\gamma > 0$, $m > 0$, and $K \geqslant 0$, define the dimensionless ratio and reference decay rate
$$
\alpha := \frac{\gamma + \sqrt m + \sqrt K}{\gamma} \geqslant 1,
\qquad
\lambda_0 := \frac{m\gamma}{(\gamma + \sqrt m + \sqrt K)^2} = \frac{m}{\gamma\alpha^2}.
$$
For $f \in C^1(\mathcal X)$ with $\|\nabla f\|_\infty < \infty$ and $t > 0$, define the centered time integral (when $\mu(f) = 0$) and Wasserstein-1 CLT error by
$$
S_t := \int_0^t f(X_s)\,\mathrm{d}s,
\qquad
\mathbb W(f, t) := \mathcal W_1\biggl(\mathrm{Law}\Bigl(\frac{1}{\sqrt t}\int_0^t \bigl(f(X_s) - \mu(f)\bigr)\,\mathrm{d}s\Bigr),\ \mathcal N(0, \sigma_f^2)\biggr).
$$
When $f$ is nonconstant, define the distance scale $\mathfrak D_0$, the normalized asymptotic variance ratio $c_0$, and (for an even integer $p \geqslant 6$) the moment factor $M$ by
$$
\mathfrak D_0 := \frac{\|\nabla f\|_\infty}{\lambda_0\sqrt m} = \frac{\gamma\alpha^2}{m^{3/2}}\,\|\nabla f\|_\infty,
\qquad
c_0 := \frac{\sigma_f^2}{\lambda_0\mathfrak D_0^2},
\qquad
M := p\,\alpha^{4/p}.
$$

<a id="qclt::prop::scale_bounds"></a>`prop::scale_bounds` << [decay::def::decay_rate](decay.md#decay::def::decay_rate), [poisson::def::poisson_integral](poisson.md#poisson::def::poisson_integral), [def::clt_quantities](#qclt::def::clt_quantities)

**Proposition (Elementary Scaling Inequalities).**
Let $\gamma > 0$ and let $f \in C^1(\mathcal X)$ be nonconstant with $\|\nabla f\|_\infty < \infty$ and $\mu(f) = 0$, with Poisson solution $\phi$ and asymptotic variance $\sigma_f^2$. Then:

1. $\sigma_f^2 > 0$, $\frac{\|\nabla f\|_\infty^2}{m} = (\lambda_0\mathfrak D_0)^2$, and $\frac{m}{\gamma} = \alpha^2\lambda_0$.
2. With the decay rate $\lambda$ of [decay_rate](decay.md#decay::def::decay_rate), $\lambda_0 \leqslant 3\lambda$ and $\lambda_0 \leqslant \gamma$.
3. The normalized variance parameter $c_0$ and $L^2(\mu)$ norm of $\phi$ satisfy
   $$
   c_0 \leqslant 2,
   \qquad
   \|\phi\|_{L^2(\mu)} \leqslant \frac{\sigma_f}{\sqrt{\lambda_0}} = \sqrt{c_0}\,\mathfrak D_0.
   $$

**Proof.**

1. **Positivity and algebraic identities.** Since $f$ is nonconstant with $\|\nabla f\|_\infty < \infty$, [poincare](base.md#base::as::poincare) gives $0 < \mu(f^2) \leqslant m^{-1}\mu(|\nabla f|^2) < \infty$, so part 2 of [variance](poisson.md#poisson::cor::variance) yields $\sigma_f^2 > 0$. From [clt_quantities](#qclt::def::clt_quantities), $\lambda_0\mathfrak D_0 = \|\nabla f\|_\infty / \sqrt m$ and $\alpha^2\lambda_0 = m/\gamma$.
2. **Comparison of $\lambda_0$ with $\lambda$ and $\gamma$.** From the proof of part 1 of [variance](poisson.md#poisson::cor::variance) (via part 2 of [decay](decay.md#decay::thm::decay)), $\lambda^{-1} \leqslant 3\lambda_0^{-1}$, so $\lambda_0 \leqslant 3\lambda$. Since $\sqrt m \leqslant \gamma + \sqrt m + \sqrt K = \gamma\alpha$, squaring gives $m \leqslant \gamma^2\alpha^2$, hence $\lambda_0 = \frac{m}{\gamma\alpha^2} \leqslant \gamma$.
3. **Bounds on $c_0$ and $\|\phi\|_{L^2(\mu)}$.** Using $\gamma^2 + m + K \leqslant (\gamma + \sqrt m + \sqrt K)^2 = \gamma^2\alpha^2$ in part 3 of [variance](poisson.md#poisson::cor::variance) yields
   $$
   \sigma_f^2 \leqslant \frac{2(\gamma^2 + m + K)}{m^2\gamma}\,\mu\bigl(|\nabla f|^2\bigr) \leqslant \frac{2\gamma\alpha^2}{m^2}\,\|\nabla f\|_\infty^2 = 2\lambda_0\mathfrak D_0^2,
   $$
   so $c_0 = \frac{\sigma_f^2}{\lambda_0\mathfrak D_0^2} \leqslant 2$. Likewise, $\gamma^2 + 2m + K \leqslant 2(\gamma + \sqrt m + \sqrt K)^2 = 2\gamma^2\alpha^2$ in part 3 of [poisson](poisson.md#poisson::thm::poisson) gives
   $$
   \|\phi\|_{L^2(\mu)}^2 \leqslant \frac{\gamma^2 + 2m + K}{2m\gamma}\,\sigma_f^2 \leqslant \frac{\gamma\alpha^2}{m}\,\sigma_f^2 = \frac{\sigma_f^2}{\lambda_0} = c_0\mathfrak D_0^2.
   $$
   Taking square roots finishes the proof. $\blacksquare$

<a id="qclt::def::higher_correctors"></a>`def::higher_correctors` << [poisson::def::poisson_integral](poisson.md#poisson::def::poisson_integral), [def::clt_quantities](#qclt::def::clt_quantities)

**Definition (Second Poisson Corrector $\Phi_2$ and Third-Order Coefficient $F_2$).**
Let $f \in C^1(\mathcal X)$ be nonconstant with $\|\nabla f\|_\infty < \infty$ and $\mu(f) = 0$, and let $\phi$ be its Poisson solution. Whenever $\phi f \in L^2(\mu)$, part 1 of [variance_correlation](variance.md#variance::prop::variance_correlation) gives $\mu(2\phi f - \sigma_f^2) = 0$, and we define the second Poisson corrector $\Phi_2$ and third-order coefficient $F_2$ by
$$
\Phi_2 := \int_0^\infty e^{r\mathcal L}(2\phi f - \sigma_f^2)\,\mathrm{d}r,
\qquad
F_2 := \Phi_2 f - \sigma_f^2\phi.
$$
By part 1 of [resolvent](poisson.md#poisson::lem::resolvent), $\phi, \Phi_2 \in \mathrm{Dom}(\mathcal L)$ satisfy
$$
\mathcal L\phi = -f,
\qquad
\mathcal L\Phi_2 = \sigma_f^2 - 2\phi f,
\qquad
\mu(\phi) = \mu(\Phi_2) = 0.
$$

---

## 2. Moments of the Test Function and Poisson Correctors

<a id="qclt::lem::moments"></a>`lem::moments` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::universal_constant](base.md#base::def::universal_constant), [def::clt_quantities](#qclt::def::clt_quantities), [def::higher_correctors](#qclt::def::higher_correctors)

**Lemma (Moment Bounds for $f$, $\phi f$, $\Phi_2$, and $F_2$).**
Let $p \geqslant 6$ be an even integer, and let $f \in C^1(\mathcal X)$ be nonconstant with $\|\nabla f\|_\infty < \infty$ and $\mu(f) = 0$. Then:

1. The fourth and $p$-th moments of $f$ satisfy
   $$
   \mu(f^4) \leqslant C\alpha^2 c_0(\lambda_0\mathfrak D_0)^4,
   \qquad
   \|f\|_{L^p(\mu)} \leqslant C p\,\alpha^{2/p} c_0^{1/p}\lambda_0\mathfrak D_0.
   $$
2. The product $\phi f$ belongs to $L^2(\mu)$ with $\|\phi f\|_{L^2(\mu)} \leqslant C M\sqrt{c_0}\,\lambda_0\mathfrak D_0^2$. Consequently, $\Phi_2$ and $F_2$ of [higher_correctors](#qclt::def::higher_correctors) are well defined and satisfy
   $$
   \|\Phi_2\|_{L^2(\mu)} \leqslant C M\sqrt{c_0}\,\mathfrak D_0^2,
   \qquad
   |\mu(F_2)| \leqslant C M\sigma_f^2\mathfrak D_0.
   $$

**Proof.**

1. **Fourth and $p$-th moments of $f$.** We first verify $f \in L^{2j}(\bar\mu)$ for every integer $j \geqslant 1$. For each $R > 0$, choose a smooth odd truncation $\chi_R \in C^\infty(\mathbb R)$ with $|\chi_R(y)| \leqslant \min(|y|, R)$, $0 \leqslant \chi_R'(y) \leqslant 1$, and $\chi_R(y) = y$ for $|y| \leqslant R/2$, and set $g_R := \chi_R(f) \in C^1(\mathcal X) \cap L^\infty(\bar\mu)$. Then $|\nabla g_R| \leqslant |\nabla f| \leqslant \|\nabla f\|_\infty$ and $g_R \to f$ pointwise as $R \to \infty$.

   Applying [poincare](base.md#base::as::poincare) iteratively to $g_R^j$ for $j = 1, 2, \dots$ gives $\mu(g_R^{2j}) = \mu(g_R^j)^2 + \mu((g_R^j - \mu(g_R^j))^2)$ with $\mu(g_R^j)^2 \leqslant \mu(g_R^2)\mu(g_R^{2j-2})$ for $j \geqslant 2$ and $\mu(g_R^2) \leqslant \mu(f^2) \leqslant m^{-1}\|\nabla f\|_\infty^2$.

   This yields uniform-in-$R$ bounds on $\mu(g_R^{2j})$, so Fatou's lemma as $R \to \infty$ gives $f \in L^{2j}(\bar\mu)$ for every $j \geqslant 1$. In particular, $f^3$ and $\nabla(f^3) = 3f^2\nabla f$ belong to $L^2(\bar\mu)$.

   Applying [variance_lower](poisson.md#poisson::lem::variance_lower) to $g = f^3$, noting $\mu(|\nabla(f^3)|^2) \leqslant 9\|\nabla f\|_\infty^2 \mu(f^4)$, yields
   $$
   \mu(f^4)^2 = \mu(f \cdot f^3)^2 \leqslant \frac{\sigma_f^2}{2\gamma}\cdot 9\|\nabla f\|_\infty^2 \mu(f^4).
   $$
   Dividing by $\mu(f^4) > 0$ and substituting $\frac{\|\nabla f\|_\infty^2}{m} = (\lambda_0\mathfrak D_0)^2$, $\frac{m}{\gamma} = \alpha^2\lambda_0$ from part 1 of [scale_bounds](#qclt::prop::scale_bounds), and $\sigma_f^2 = c_0\lambda_0\mathfrak D_0^2$ gives
   $$
   \mu(f^4) \leqslant \frac{9\sigma_f^2}{2\gamma}\|\nabla f\|_\infty^2 = \frac{9}{2}\cdot\frac{m}{\gamma}\cdot\frac{\|\nabla f\|_\infty^2}{m}\cdot\sigma_f^2 = \frac{9}{2}\alpha^2 c_0(\lambda_0\mathfrak D_0)^4.
   $$
   Next, for any integer $j \geqslant 3$, [poincare](base.md#base::as::poincare) applied to $f^j$ gives
   $$
   \mu(f^{2j}) = \mu(f^j)^2 + \mu\bigl((f^j - \mu(f^j))^2\bigr) \leqslant \mu(f^j)^2 + \frac{j^2}{m}\|\nabla f\|_\infty^2\,\mu(f^{2j-2}).
   $$
   By Cauchy–Schwarz and [poincare](base.md#base::as::poincare) applied to $f$ (with $\mu(f) = 0$),
   $$
   \mu(f^j)^2 = \mu(f \cdot f^{j-1})^2 \leqslant \mu(f^2)\,\mu(f^{2j-2}) \leqslant \frac{1}{m}\|\nabla f\|_\infty^2\,\mu(f^{2j-2}).
   $$
   Using $\frac{1}{m}\|\nabla f\|_\infty^2 = (\lambda_0\mathfrak D_0)^2$ and $1 + j^2 \leqslant p^2$ for every $3 \leqslant j \leqslant p/2$ yields
   $$
   \mu(f^{2j}) \leqslant (1 + j^2)(\lambda_0\mathfrak D_0)^2\mu(f^{2j-2}) \leqslant (p\lambda_0\mathfrak D_0)^2\mu(f^{2j-2}).
   $$
   Iterating from $j = 3$ up to $j = p/2$ gives $\mu(f^p) \leqslant (p\lambda_0\mathfrak D_0)^{p-4}\mu(f^4) \leqslant \frac{9}{2}p^{p-4}\alpha^2 c_0(\lambda_0\mathfrak D_0)^p$. Taking the $p$-th root and noting $(\frac{9}{2})^{1/p} p^{-4/p} \leqslant C$ yields $\|f\|_{L^p(\mu)} \leqslant C p\,\alpha^{2/p} c_0^{1/p}\lambda_0\mathfrak D_0$.

2. **Bounds on $\phi f$, $\Phi_2$, and $\mu(F_2)$.** Since $p \geqslant 6$, we have $2 < \frac{2p}{p-2} \leqslant 3 < 4$, with $\frac{1}{2} = \frac{p-2}{2p} + \frac{1}{p}$ and $\frac{p-2}{2p} = (1 - \frac{4}{p})\frac{1}{2} + \frac{4}{p}\cdot\frac{1}{4}$. Applying Hölder's inequality twice gives
   $$
   \|\phi f\|_{L^2(\mu)} \leqslant \|\phi\|_{L^{\frac{2p}{p-2}}(\mu)}\|f\|_{L^p(\mu)} \leqslant \|\phi\|_{L^2(\mu)}^{1 - \frac{4}{p}}\|\phi\|_{L^4(\mu)}^{\frac{4}{p}}\|f\|_{L^p(\mu)}.
   $$
   By part 1 of [variance](poisson.md#poisson::cor::variance) and part 1 above,
   $$
   \|\phi\|_{L^4(\mu)} \leqslant \frac{12}{\lambda_0}\|f\|_{L^4(\mu)} \leqslant \frac{12}{\lambda_0}\Bigl(C\alpha^2 c_0(\lambda_0\mathfrak D_0)^4\Bigr)^{1/4} = C\sqrt\alpha\,c_0^{1/4}\mathfrak D_0.
   $$
   Combining this with $\|\phi\|_{L^2(\mu)} \leqslant \sqrt{c_0}\,\mathfrak D_0$ from part 3 of [scale_bounds](#qclt::prop::scale_bounds) and $\|f\|_{L^p(\mu)}$ from part 1 gives

   <a id="qclt::ineq::source_bounds"></a>`ineq::source_bounds`
   $$
   \|\phi f\|_{L^2(\mu)} \leqslant (\sqrt{c_0}\,\mathfrak D_0)^{1 - \frac{4}{p}}\bigl(C\sqrt\alpha\,c_0^{1/4}\mathfrak D_0\bigr)^{\frac{4}{p}}\cdot C p\,\alpha^{2/p} c_0^{1/p}\lambda_0\mathfrak D_0 \leqslant C p\,\alpha^{4/p}\sqrt{c_0}\,\lambda_0\mathfrak D_0^2 = C M\sqrt{c_0}\,\lambda_0\mathfrak D_0^2,
   $$
   where the powers of $c_0$ combine as $\frac{1}{2}(1 - \frac{4}{p}) + \frac{1}{p} + \frac{1}{p} = \frac{1}{2}$.

   Since $2\mu(\phi f) = \sigma_f^2$ by part 1 of [variance_correlation](variance.md#variance::prop::variance_correlation), orthogonality to constants gives $\|2\phi f - \sigma_f^2\|_{L^2(\mu)} \leqslant 2\|\phi f\|_{L^2(\mu)}$. Applying part 2 of [resolvent](poisson.md#poisson::lem::resolvent) to $F = 2\phi f - \sigma_f^2$, together with $\lambda^{-1} \leqslant 3\lambda_0^{-1}$ from part 2 of [scale_bounds](#qclt::prop::scale_bounds) and [source_bounds](#qclt::ineq::source_bounds), yields
   $$
   \|\Phi_2\|_{L^2(\mu)} \leqslant \frac{2}{\lambda}\|2\phi f - \sigma_f^2\|_{L^2(\mu)} \leqslant \frac{12}{\lambda_0}\|\phi f\|_{L^2(\mu)} \leqslant C M\sqrt{c_0}\,\mathfrak D_0^2.
   $$
   Finally, using $\mu(\phi) = 0$, $f \circ \iota = f$, $\mathcal L\phi = -f$, $\mathcal L\Phi_2 = \sigma_f^2 - 2\phi f$, and part 1 of [reversal](dynamics.md#dynamics::lem::reversal) with $\varrho_1 = \Phi_2$ and $\varrho_2 = \phi$ gives
   $$
   \mu(F_2) = \mu(\Phi_2 f) = -\mu\bigl(\Phi_2\,(\mathcal L\phi \circ \iota)\bigr) = -\mu\bigl((\mathcal L\Phi_2)\,(\phi \circ \iota)\bigr) = \mu\bigl((2\phi f - \sigma_f^2)(\phi \circ \iota)\bigr) = 2\mu\bigl(\phi f\,(\phi \circ \iota)\bigr),
   $$
   since $\mu(\phi \circ \iota) = \mu(\phi) = 0$. By Cauchy–Schwarz, $\iota$-invariance of $\mu$, [source_bounds](#qclt::ineq::source_bounds), and part 3 of [scale_bounds](#qclt::prop::scale_bounds),
   $$
   |\mu(F_2)| \leqslant 2\|\phi f\|_{L^2(\mu)}\|\phi\|_{L^2(\mu)} \leqslant C M c_0\lambda_0\mathfrak D_0^3 = C M\sigma_f^2\mathfrak D_0. \qquad \blacksquare
   $$

---

## 3. Block Decorrelation of the Time Integral and State

<a id="qclt::lem::decorrelation"></a>`lem::decorrelation` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::universal_constant](base.md#base::def::universal_constant), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [def::clt_quantities](#qclt::def::clt_quantities)

**Lemma (Time-Integral / State Decorrelation Bound).**
Let $G \colon \mathbb R \to \mathbb R$ have Lipschitz constant at most $1$, let $s \geqslant 0$, let $p \geqslant 6$ be an even integer, and let $f \in C^1(\mathcal X)$ be nonconstant with $\|\nabla f\|_\infty < \infty$ and $\mu(f) = 0$. Then every $\psi \in L^{\frac{2p}{p+2}}(\mu)$ satisfies
$$
\bigl|\mathbb E\bigl[G(S_s)\bigl(\psi(Z_s) - \mu(\psi)\bigr)\bigr]\bigr| \leqslant C\alpha^{2/p} c_0^{\frac{1}{2} - \frac{1}{p}}\mathfrak D_0\,\|\psi\|_{L^{\frac{2p}{p+2}}(\mu)}.
$$

**Proof.**
Let $n \geqslant 0$ be the smallest integer with $n \geqslant \lambda s$, where $\lambda$ is the decay rate of [decay_rate](decay.md#decay::def::decay_rate). If $s = 0$, then $S_0 = 0$ is deterministic and $\mathbb E[G(0)(\psi(Z_0) - \mu(\psi))] = 0$, so assume $s > 0$ (hence $n \geqslant 1$). Define the partition
$$
r_j := \max\Bigl(s - \frac{n - j}{\lambda},\ 0\Bigr), \qquad j = 0, 1, \dots, n,
$$
so that $r_0 = 0$, $r_n = s$, $0 \leqslant r_j - r_{j-1} \leqslant \lambda^{-1}$ for every $j = 1, \dots, n$, and $s - r_j = \frac{n - j}{\lambda}$ for every $j \geqslant 1$.

Because $S_0 = 0$ and $\mathbb E[\psi(Z_s) - \mu(\psi)] = 0$, telescoping $G(S_s) - G(S_0) = \sum_{j=1}^n (G(S_{r_j}) - G(S_{r_{j-1}}))$ and conditioning each $j$-th summand on the $\sigma$-algebra generated by $(Z_r)_{0 \leqslant r \leqslant r_j}$ via the Markov property yields

<a id="qclt::eq::decorrelation_sum"></a>`eq::decorrelation_sum`
$$
\mathbb E\bigl[G(S_s)\bigl(\psi(Z_s) - \mu(\psi)\bigr)\bigr] = \sum_{j=1}^n \mathbb E\Bigl[\bigl(G(S_{r_j}) - G(S_{r_{j-1}})\bigr)\bigl(e^{(s - r_j)\mathcal L}\psi - \mu(\psi)\bigr)(Z_{r_j})\Bigr].
$$

For each $j \in \{1, \dots, n\}$, set $\Delta_j := S_{r_j} - S_{r_{j-1}} = \int_{r_{j-1}}^{r_j} f(X_r)\,\mathrm{d}r$, whose length is $\delta_j := r_j - r_{j-1} \leqslant \lambda^{-1}$. By stationarity, the upper bound of [second_moment](poisson.md#poisson::cor::second_moment), Minkowski's integral inequality, and part 2 of [scale_bounds](#qclt::prop::scale_bounds) ($\lambda^{-1} \leqslant 3\lambda_0^{-1}$ and $\gamma^{-1} \leqslant \lambda_0^{-1}$),
$$
\mathbb E|\Delta_j|^2 \leqslant \sigma_f^2\Bigl(\delta_j + \frac{2}{\gamma}\Bigr) \leqslant \sigma_f^2\Bigl(\frac{1}{\lambda} + \frac{2}{\gamma}\Bigr) \leqslant \frac{5\sigma_f^2}{\lambda_0},
\qquad
\bigl(\mathbb E|\Delta_j|^4\bigr)^{1/4} \leqslant \delta_j\|f\|_{L^4(\mu)} \leqslant \frac{1}{\lambda}\|f\|_{L^4(\mu)} \leqslant \frac{3}{\lambda_0}\|f\|_{L^4(\mu)}.
$$
Since $p \geqslant 6$, we have $2 < \frac{2p}{p-2} \leqslant 3 < 4$ with $\frac{p-2}{2p} = (1 - \frac{4}{p})\frac{1}{2} + \frac{4}{p}\cdot\frac{1}{4}$. Interpolating the $L^2$ and $L^4$ bounds via Hölder's inequality and inserting $\frac{\sigma_f^2}{\lambda_0} = c_0\mathfrak D_0^2$ and part 1 of [moments](#qclt::lem::moments) gives

<a id="qclt::ineq::block_increment"></a>`ineq::block_increment`
$$
\bigl(\mathbb E|\Delta_j|^{\frac{2p}{p-2}}\bigr)^{\frac{p-2}{2p}}
\leqslant \bigl(\mathbb E|\Delta_j|^2\bigr)^{\frac{1}{2} - \frac{2}{p}}\bigl(\mathbb E|\Delta_j|^4\bigr)^{\frac{1}{p}}
\leqslant C\Bigl(\frac{\sigma_f^2}{\lambda_0}\Bigr)^{\frac{1}{2} - \frac{2}{p}}\Bigl(\frac{\|f\|_{L^4(\mu)}}{\lambda_0}\Bigr)^{\frac{4}{p}}
\leqslant C\alpha^{2/p} c_0^{\frac{1}{2} - \frac{1}{p}}\mathfrak D_0,
$$
where the exponent of $c_0$ is $(\frac{1}{2} - \frac{2}{p}) + \frac{1}{p} = \frac{1}{2} - \frac{1}{p}$.

Meanwhile, since $\frac{p+2}{2p} = \frac{4}{p}\cdot\frac{3}{4} + (1 - \frac{4}{p})\frac{1}{2}$ and the complexification of $T_t\psi = e^{t\mathcal L}\psi - \mu(\psi)$ inherits the $L^{4/3}(\mu)$ and $L^2(\mu)$ bounds of [lp_decay](decay.md#decay::lem::lp_decay), applying the Riesz–Thorin interpolation theorem ([Bergh_Lofstrom_1976](references.md#references::ref::Bergh_Lofstrom_1976)) between part 2 of [lp_decay](decay.md#decay::lem::lp_decay) in $L^{4/3}(\mu)$ (weight $\frac{4}{p}$) and part 1 of [lp_decay](decay.md#decay::lem::lp_decay) in $L^2(\mu)$ (weight $1 - \frac{4}{p}$) yields, for every $t \geqslant 0$,

<a id="qclt::ineq::lu_decay"></a>`ineq::lu_decay`
$$
\begin{aligned}
\|e^{t\mathcal L}\psi - \mu(\psi)\|_{L^{\frac{2p}{p+2}}(\mu)}
&\leqslant \Bigl(\sqrt 2\,\min\bigl(1, e^{\frac{1}{4} - \frac{\lambda t}{2}}\bigr)\Bigr)^{\frac{4}{p}}\Bigl(\min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)\Bigr)^{1 - \frac{4}{p}}\|\psi\|_{L^{\frac{2p}{p+2}}(\mu)} \\
&= 2^{2/p}\,\min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)^{1 - \frac{2}{p}}\|\psi\|_{L^{\frac{2p}{p+2}}(\mu)}.
\end{aligned}
$$

Using the 1-Lipschitz bound $|G(S_{r_j}) - G(S_{r_{j-1}})| \leqslant |\Delta_j|$ and applying Hölder's inequality with conjugate exponents $\frac{2p}{p-2}$ and $\frac{2p}{p+2}$ to each summand of [decorrelation_sum](#qclt::eq::decorrelation_sum), using $Z_{r_j} \sim \mu$, [block_increment](#qclt::ineq::block_increment), and [lu_decay](#qclt::ineq::lu_decay) at $t = s - r_j = \frac{n - j}{\lambda}$ (noting $1 - \frac{2}{p} \geqslant \frac{2}{3}$ and $2^{2/p} e^{\frac{1}{2}(1 - \frac{2}{p})} \leqslant C$) gives
$$
\Bigl|\mathbb E\Bigl[\bigl(G(S_{r_j}) - G(S_{r_{j-1}})\bigr)\bigl(e^{(s - r_j)\mathcal L}\psi - \mu(\psi)\bigr)(Z_{r_j})\Bigr]\Bigr| \leqslant C\alpha^{2/p} c_0^{\frac{1}{2} - \frac{1}{p}}\mathfrak D_0\,e^{-\frac{2}{3}(n - j)}\|\psi\|_{L^{\frac{2p}{p+2}}(\mu)}.
$$
Summing over $j = 1, \dots, n$ in [decorrelation_sum](#qclt::eq::decorrelation_sum) and using $\sum_{j=1}^n e^{-\frac{2}{3}(n - j)} \leqslant \frac{1}{1 - e^{-2/3}} \leqslant C$ completes the proof. $\blacksquare$

---

## 4. Cubic-Phase Smoothing Kernels

<a id="qclt::def::cubic_kernel"></a>`def::cubic_kernel`

**Definition (Cubic-Phase Kernel and Derivative $L^1$ Norms).**
For $\tau \in \mathbb R$ and $y \in \mathbb R$, define the Schwartz kernel
$$
\mathfrak p_\tau(y) := \frac{1}{2\pi}\int_{\mathbb R} \exp\Bigl(\mathrm{i} y\xi - \frac{\xi^2}{2} - \mathrm{i}\tau\xi^3\Bigr)\,\mathrm{d}\xi.
$$
For every $\tau \in \mathbb R$, $\mathfrak p_\tau$ is real valued (since the integrand is conjugate-symmetric in $\xi$), smooth, and rapidly decaying with all its derivatives, and $\mathfrak p_0(y) = (2\pi)^{-1/2} e^{-y^2/2}$ is the standard Gaussian density. Differentiating under the integral sign gives the linearized Korteweg–de Vries equation
$$
\partial_\tau \mathfrak p_\tau(y) = \frac{1}{2\pi}\int_{\mathbb R} (-\mathrm{i}\xi^3)\exp\Bigl(\mathrm{i} y\xi - \frac{\xi^2}{2} - \mathrm{i}\tau\xi^3\Bigr)\,\mathrm{d}\xi = \partial_y^3 \mathfrak p_\tau(y).
$$
For each integer $j \geqslant 1$ and $\tau \in \mathbb R$, define
$$
\mathfrak N_j(\tau) := \int_{\mathbb R} \bigl|\partial_y^j \mathfrak p_\tau(y)\bigr|\,\mathrm{d}y.
$$

<a id="qclt::lem::kernels"></a>`lem::kernels` << [base::def::universal_constant](base.md#base::def::universal_constant), [def::cubic_kernel](#qclt::def::cubic_kernel)

**Lemma ($L^1$ Derivative Bounds for Cubic-Phase Kernels).**
For $j \in \{1, 2, 3, 4, 5\}$ and every $\tau \in \mathbb R$,
$$
\mathfrak N_j(\tau) \leqslant C(1 + |\tau|).
$$

**Proof.**
By Cauchy–Schwarz with the weight $(1 + y^2)^{-1/2}$ (whose square integrates to $\int_{\mathbb R} (1 + y^2)^{-1}\,\mathrm{d}y = \pi$),

<a id="qclt::ineq::kernel_weights"></a>`ineq::kernel_weights`
$$
\mathfrak N_j(\tau)^2 \leqslant \pi\int_{\mathbb R} (1 + y^2)\,\bigl|\partial_y^j \mathfrak p_\tau(y)\bigr|^2\,\mathrm{d}y.
$$

Define the Fourier transform $\widehat g(\xi) := \int_{\mathbb R} g(y) e^{-\mathrm{i}y\xi}\,\mathrm{d}y$, so Plancherel's identity reads $\int_{\mathbb R} |g(y)|^2\,\mathrm{d}y = \frac{1}{2\pi}\int_{\mathbb R} |\widehat g(\xi)|^2\,\mathrm{d}\xi$. From [cubic_kernel](#qclt::def::cubic_kernel), the Fourier transform of $\partial_y^j \mathfrak p_\tau$ is $\widehat{\partial_y^j \mathfrak p_\tau}(\xi) = (\mathrm{i}\xi)^j \exp(-\frac{\xi^2}{2} - \mathrm{i}\tau\xi^3)$, and the Fourier transform of $y\,\partial_y^j\mathfrak p_\tau(y)$ is
$$
\mathrm{i}\,\partial_\xi\widehat{\partial_y^j \mathfrak p_\tau}(\xi) = \mathrm{i}\,(\mathrm{i}\xi)^j \exp\Bigl(-\frac{\xi^2}{2} - \mathrm{i}\tau\xi^3\Bigr)\Bigl(\frac{j}{\xi} - \xi - 3\mathrm{i}\tau\xi^2\Bigr).
$$
Taking the modulus squared gives $|\mathrm{i}\,\partial_\xi\widehat{\partial_y^j \mathfrak p_\tau}(\xi)|^2 = \xi^{2j} e^{-\xi^2}\bigl((\frac{j}{\xi} - \xi)^2 + 9\tau^2\xi^4\bigr)$. Applying Plancherel's identity yields
$$
\int_{\mathbb R} (1 + y^2)\,\bigl|\partial_y^j \mathfrak p_\tau(y)\bigr|^2\,\mathrm{d}y = \frac{1}{2\pi}\int_{\mathbb R} \xi^{2j} e^{-\xi^2}\Bigl(1 + \Bigl(\frac{j}{\xi} - \xi\Bigr)^2 + 9\tau^2\xi^4\Bigr)\,\mathrm{d}\xi \leqslant C(1 + \tau^2)
$$
for $j \in \{1, \dots, 5\}$, since all Gaussian polynomial moments of degree up to $2j + 4 \leqslant 14$ are bounded by universal constants. Substituting into [kernel_weights](#qclt::ineq::kernel_weights) and taking square roots gives $\mathfrak N_j(\tau) \leqslant C(1 + |\tau|)$. $\blacksquare$

---

## 5. Proof of the Quantitative Central Limit Theorem

<a id="qclt::thm::clt"></a>`thm::clt` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [base::def::universal_constant](base.md#base::def::universal_constant), [def::clt_quantities](#qclt::def::clt_quantities)

**Theorem (Quantitative Central Limit Theorem in Wasserstein-1 Distance).**
Let $\gamma > 0$ and $f \in C^1(\mathcal X)$ with $\|\nabla f\|_\infty < \infty$. With $\alpha = \frac{\gamma + \sqrt m + \sqrt K}{\gamma}$, the stationary underdamped Langevin dynamics satisfies
$$
\mathbb W(f, t) \leqslant \frac{C\gamma\alpha^2}{m^{3/2}}\,(1 + \log\alpha)\,\frac{\|\nabla f\|_\infty}{\sqrt t}, \qquad \forall t > 0.
$$

**Proof.**
Replacing $f$ by $f - \mu(f)$ leaves $\mathbb W(f, t)$ and $\|\nabla f\|_\infty$ unchanged, and if $f$ is constant then $\sigma_f^2 = 0$ and both distributions in $\mathbb W(f, t)$ are the point mass at $0$, so the bound is trivial. Hence assume $\mu(f) = 0$ and $f$ is nonconstant, so $\sigma_f^2 > 0$ by part 1 of [scale_bounds](#qclt::prop::scale_bounds), and let $\sigma_f > 0$ be its positive square root.

Let $\chi \sim \mathcal N(0, 1)$. By homogeneity of $\mathcal W_1$<sup>[wasserstein](base.md#base::def::wasserstein)</sup> and Kantorovich–Rubinstein duality ([Villani_2003](references.md#references::ref::Villani_2003)),

<a id="qclt::eq::distance"></a>`eq::distance`
$$
\sqrt t\,\mathbb W(f, t) = \mathcal W_1\bigl(\mathrm{Law}(S_t),\ \mathcal N(0, \sigma_f^2 t)\bigr) = \sup_\ell \Bigl(\mathbb E[\ell(S_t)] - \mathbb E\bigl[\ell(\sigma_f\sqrt t\,\chi)\bigr]\Bigr),
$$
where the supremum runs over all functions $\ell \colon \mathbb R \to \mathbb R$ with Lipschitz constant at most $1$.

Fix an even integer $p \geqslant 6$, with moment factor $M = p\alpha^{4/p} \geqslant 6$. We first establish the $p$-dependent bound

<a id="qclt::ineq::distance_scalar"></a>`ineq::distance_scalar (?)`
$$
\sqrt t\,\mathbb W(f, t) \leqslant C M\mathfrak D_0, \qquad \forall t > 0.
$$

**Step 1: Decorrelation bounds for $\phi$, $\Phi_2$, and $F_2$.**
Let $s \geqslant 0$ and let $G \colon \mathbb R \to \mathbb R$ have Lipschitz constant at most $1$. Note that $\alpha^{2/p} \leqslant M$, $c_0 \leqslant 2$ by part 3 of [scale_bounds](#qclt::prop::scale_bounds), and $\|\psi\|_{L^{\frac{2p}{p+2}}(\mu)} \leqslant \|\psi\|_{L^2(\mu)}$ since $\frac{2p}{p+2} < 2$. Since $\mu(\phi) = \mu(\Phi_2) = 0$<sup>[higher_correctors](#qclt::def::higher_correctors)</sup>, applying [decorrelation](#qclt::lem::decorrelation) to $\psi = \phi$ (using $\|\phi\|_{L^2(\mu)} \leqslant \sqrt{c_0}\,\mathfrak D_0$ from part 3 of [scale_bounds](#qclt::prop::scale_bounds)) and to $\psi = \Phi_2$ (using part 2 of [moments](#qclt::lem::moments)) gives

<a id="qclt::ineq::corrector_correlation"></a>`ineq::corrector_correlation`
$$
\bigl|\mathbb E\bigl[G(S_s)\,\phi(Z_s)\bigr]\bigr| \leqslant C M\mathfrak D_0^2,
\qquad
\bigl|\mathbb E\bigl[G(S_s)\,\Phi_2(Z_s)\bigr]\bigr| \leqslant C M^2\mathfrak D_0^3.
$$

For $\Phi_2 f$, Hölder's inequality with exponents $2$ and $p$ (since $\frac{p+2}{2p} = \frac{1}{2} + \frac{1}{p}$) together with [moments](#qclt::lem::moments) gives
$$
\|\Phi_2 f\|_{L^{\frac{2p}{p+2}}(\mu)} \leqslant \|\Phi_2\|_{L^2(\mu)}\|f\|_{L^p(\mu)} \leqslant C M p\,\alpha^{2/p} c_0^{\frac{1}{2} + \frac{1}{p}}\lambda_0\mathfrak D_0^3.
$$
Applying [decorrelation](#qclt::lem::decorrelation) to $\psi = \Phi_2 f$ yields
$$
\bigl|\mathbb E\bigl[G(S_s)\bigl(\Phi_2(Z_s) f(X_s) - \mu(\Phi_2 f)\bigr)\bigr]\bigr| \leqslant C M\bigl(p\,\alpha^{4/p}\bigr) c_0\lambda_0\mathfrak D_0^4 = C M^2\sigma_f^2\mathfrak D_0^2,
$$
using $p\alpha^{4/p} = M$ and $c_0\lambda_0\mathfrak D_0^2 = \sigma_f^2$. Combining this with $\sigma_f^2|\mathbb E[G(S_s)\phi(Z_s)]| \leqslant C M\sigma_f^2\mathfrak D_0^2 \leqslant C M^2\sigma_f^2\mathfrak D_0^2$ from [corrector_correlation](#qclt::ineq::corrector_correlation) gives, for $F_2 = \Phi_2 f - \sigma_f^2\phi$,

<a id="qclt::ineq::third_correlation"></a>`ineq::third_correlation`
$$
\bigl|\mathbb E\bigl[G(S_s)\bigl(F_2(Z_s) - \mu(F_2)\bigr)\bigr]\bigr| \leqslant C M^2\sigma_f^2\mathfrak D_0^2.
$$

**Step 2: Third-order smoothing PDE and Itô cancellation identity.**
Fix $t > 0$ and a 1-Lipschitz function $\ell \colon \mathbb R \to \mathbb R$. For $s \in [0, t]$ and $y \in \mathbb R$, set

<a id="qclt::eq::cubic_function"></a>`eq::cubic_function`
$$
r_s := \bigl(\sigma_f^2(t - s) + M^2\mathfrak D_0^2\bigr)^{1/2},
\qquad
\tau_s := \frac{\mu(F_2)(t - s)}{2 r_s^3},
\qquad
\Psi(s, y) := \int_{\mathbb R} \ell(y - r_s y')\,\mathfrak p_{\tau_s}(y')\,\mathrm{d}y'.
$$

By changing variables $w = r_s y'$, $\Psi(s, \cdot) = \ell * K_s$ is the convolution of $\ell$ with the Schwartz kernel $K_s(w) := r_s^{-1}\mathfrak p_{\tau_s}(w / r_s)$, whose Fourier transform is
$$
\widehat{K_s}(\xi) = \widehat{\mathfrak p_{\tau_s}}(r_s\xi) = \exp\Bigl(-\frac{1}{2}r_s^2\xi^2 - \mathrm{i}\tau_s r_s^3\xi^3\Bigr) = \exp\Bigl(-\frac{1}{2}\bigl(\sigma_f^2(t - s) + M^2\mathfrak D_0^2\bigr)\xi^2 - \frac{\mathrm{i}}{2}\mu(F_2)(t - s)\xi^3\Bigr).
$$
Differentiating $\widehat{K_s}(\xi)$ with respect to $s$ gives $\partial_s \widehat{K_s}(\xi) = \bigl(\frac{1}{2}\sigma_f^2\xi^2 + \frac{\mathrm{i}}{2}\mu(F_2)\xi^3\bigr)\widehat{K_s}(\xi)$, which in physical space reads $\partial_s K_s + \frac{\sigma_f^2}{2}\partial_y^2 K_s + \frac{\mu(F_2)}{2}\partial_y^3 K_s = 0$ (since $\widehat{\partial_y^k K_s}(\xi) = (\mathrm{i}\xi)^k \widehat{K_s}(\xi)$). Convolving with $\ell$ shows that $\Psi \in C^\infty([0, t] \times \mathbb R)$ solves the backward third-order parabolic equation

<a id="qclt::eq::cubic_equation"></a>`eq::cubic_equation`
$$
\partial_s\Psi + \frac{\sigma_f^2}{2}\,\partial_y^2\Psi + \frac{\mu(F_2)}{2}\,\partial_y^3\Psi = 0.
$$

Furthermore, differentiating [cubic_function](#qclt::eq::cubic_function) by passing derivatives onto $K_s$ shows that for every $k \geqslant 1$, $\partial_y^k\Psi(s, y)$ is uniformly bounded on $[0, t] \times \mathbb R$. Because $S_s = \int_0^s f(X_r)\,\mathrm{d}r$ has continuous paths of finite variation ($\mathrm{d}S_s = f(X_s)\,\mathrm{d}s$), it has zero quadratic covariation with any continuous semimartingale.

Working with the continuous semimartingale modifications of $s \mapsto \phi(Z_s)$ and $s \mapsto \Phi_2(Z_s)$ from part 5 of [domain](dynamics.md#dynamics::lem::domain) (with $\mathcal L\phi = -f$ and $\mathcal L\Phi_2 = \sigma_f^2 - 2\phi f$) and applying Itô's product rule together with [cubic_equation](#qclt::eq::cubic_equation) gives:
- For $\Psi(s, S_s)$:
  $$
  \mathrm{d}\Psi(s, S_s) = \Bigl(\partial_s\Psi + f\,\partial_y\Psi\Bigr)\,\mathrm{d}s = \Bigl(f\,\partial_y\Psi - \frac{\sigma_f^2}{2}\,\partial_y^2\Psi - \frac{\mu(F_2)}{2}\,\partial_y^3\Psi\Bigr)\,\mathrm{d}s.
  $$
- For $\phi(Z_s)\,\partial_y\Psi(s, S_s)$:
  $$
  \mathrm{d}\bigl(\phi(Z_s)\,\partial_y\Psi(s, S_s)\bigr) = \Bigl(-f\,\partial_y\Psi + \phi f\,\partial_y^2\Psi - \frac{\sigma_f^2}{2}\,\phi\,\partial_y^3\Psi - \frac{\mu(F_2)}{2}\,\phi\,\partial_y^4\Psi\Bigr)\,\mathrm{d}s + \sqrt{2\gamma}\,\partial_y\Psi(s, S_s)\,\nabla_v\phi(Z_s) \cdot \mathrm{d}B_s.
  $$
- For $\Phi_2(Z_s)\,\partial_y^2\Psi(s, S_s)$:
  $$
  \mathrm{d}\bigl(\Phi_2(Z_s)\,\partial_y^2\Psi(s, S_s)\bigr) = \Bigl((\sigma_f^2 - 2\phi f)\,\partial_y^2\Psi + \Phi_2 f\,\partial_y^3\Psi - \frac{\sigma_f^2}{2}\,\Phi_2\,\partial_y^4\Psi - \frac{\mu(F_2)}{2}\,\Phi_2\,\partial_y^5\Psi\Bigr)\,\mathrm{d}s + \sqrt{2\gamma}\,\partial_y^2\Psi(s, S_s)\,\nabla_v\Phi_2(Z_s) \cdot \mathrm{d}B_s.
  $$

Because $\partial_y\Psi$ and $\partial_y^2\Psi$ are uniformly bounded and $\nabla_v\phi, \nabla_v\Phi_2 \in L^2(\mu)$, both stochastic integrals are square-integrable martingales with expectation zero. Moreover, at $s = 0$, $S_0 = 0$ is deterministic and $\mu(\phi) = \mu(\Phi_2) = 0$, so $\mathbb E[\phi(Z_0)\,\partial_y\Psi(0, 0)] = 0$ and $\mathbb E[\Phi_2(Z_0)\,\partial_y^2\Psi(0, 0)] = 0$.

Integrating from $0$ to $t$, taking expectations, and adding the first identity, the second identity, and half of the third identity cancels $f\,\partial_y\Psi$, $\frac{\sigma_f^2}{2}\,\partial_y^2\Psi$, and $\phi f\,\partial_y^2\Psi$ identically and combines the $\partial_y^3\Psi$ coefficient into $\frac{1}{2}(\Phi_2 f - \sigma_f^2\phi - \mu(F_2)) = \frac{1}{2}(F_2 - \mu(F_2))$, yielding

<a id="qclt::eq::heat_identity"></a>`eq::heat_identity`
$$
\begin{aligned}
\mathbb E[\Psi(t, S_t)] - \Psi(0, 0)
&= -\mathbb E\bigl[\phi(Z_t)\,\partial_y\Psi(t, S_t)\bigr] - \frac{1}{2}\mathbb E\bigl[\Phi_2(Z_t)\,\partial_y^2\Psi(t, S_t)\bigr] \\
&\quad + \frac{1}{2}\int_0^t \mathbb E\bigl[\bigl(F_2(Z_s) - \mu(F_2)\bigr)\,\partial_y^3\Psi(s, S_s)\bigr]\,\mathrm{d}s \\
&\quad - \int_0^t \mathbb E\Bigl[\Bigl(\frac{\sigma_f^2}{4}\,\Phi_2(Z_s) + \frac{\mu(F_2)}{2}\,\phi(Z_s)\Bigr)\,\partial_y^4\Psi(s, S_s)\Bigr]\,\mathrm{d}s \\
&\quad - \frac{\mu(F_2)}{4}\int_0^t \mathbb E\bigl[\Phi_2(Z_s)\,\partial_y^5\Psi(s, S_s)\bigr]\,\mathrm{d}s.
\end{aligned}
$$

**Step 3: Estimating the terms of the cancellation identity.**
From [cubic_function](#qclt::eq::cubic_function), we have $r_s \geqslant r_t = M\mathfrak D_0$ and $\sigma_f^2(t - s) \leqslant r_s^2$ for all $s \in [0, t]$. Using part 2 of [moments](#qclt::lem::moments) ($|\mu(F_2)| \leqslant C M\sigma_f^2\mathfrak D_0$) gives
$$
|\tau_s| = \frac{|\mu(F_2)|(t - s)}{2 r_s^3} \leqslant \frac{|\mu(F_2)|}{2\sigma_f^2 r_s} \leqslant \frac{|\mu(F_2)|}{2\sigma_f^2 r_t} \leqslant C.
$$
Moreover, for each $j \in \{3, 4, 5\}$, substituting $u = r_s^2 = \sigma_f^2(t - s) + r_t^2$ (so $\mathrm{d}s = -\sigma_f^{-2}\,\mathrm{d}u$) yields

<a id="qclt::ineq::cubic_variable"></a>`ineq::cubic_variable`
$$
|\tau_s| \leqslant C,
\qquad
\int_0^t r_s^{-j}\,\mathrm{d}s = \frac{1}{\sigma_f^2}\int_{r_t^2}^{r_0^2} u^{-j/2}\,\mathrm{d}u \leqslant \frac{2}{(j - 2)\sigma_f^2\,r_t^{j-2}} \leqslant \frac{2}{\sigma_f^2\,r_t^{j-2}}, \quad j \in \{3, 4, 5\}.
$$

Because $\ell$ has Lipschitz constant at most $1$ (so $|\ell'| \leqslant 1$ a.e.), writing $\partial_y^{j+1}\Psi(s, y) = \int_{\mathbb R} \ell'(y - w)\,\partial_w^j K_s(w)\,\mathrm{d}w$ and changing variables $y' = w / r_s$ yields, via [kernels](#qclt::lem::kernels) and $|\tau_s| \leqslant C$,

<a id="qclt::ineq::cubic_lipschitz"></a>`ineq::cubic_lipschitz`
$$
\bigl|\partial_y^{j+1}\Psi(s, y)\bigr| \leqslant \int_{\mathbb R} \bigl|\partial_w^j K_s(w)\bigr|\,\mathrm{d}w = \mathfrak N_j(\tau_s)\,r_s^{-j} \leqslant C r_s^{-j}, \qquad j \in \{1, 2, 3, 4, 5\}.
$$

In particular, the Lipschitz constant of $y \mapsto \partial_y^j\Psi(s, y)$ is at most $C r_s^{-j}$. Applying [corrector_correlation](#qclt::ineq::corrector_correlation) at $s = t$ (with $r_t = M\mathfrak D_0$) bounds the terminal correctors:

<a id="qclt::ineq::terminal_correctors"></a>`ineq::terminal_correctors`
$$
\bigl|\mathbb E\bigl[\phi(Z_t)\,\partial_y\Psi(t, S_t)\bigr]\bigr| + \frac{1}{2}\bigl|\mathbb E\bigl[\Phi_2(Z_t)\,\partial_y^2\Psi(t, S_t)\bigr]\bigr| \leqslant C r_t^{-1}(M\mathfrak D_0^2) + C r_t^{-2}(M^2\mathfrak D_0^3) \leqslant C\mathfrak D_0.
$$

Likewise, applying [third_correlation](#qclt::ineq::third_correlation), [corrector_correlation](#qclt::ineq::corrector_correlation), part 2 of [moments](#qclt::lem::moments), [cubic_lipschitz](#qclt::ineq::cubic_lipschitz), and [cubic_variable](#qclt::ineq::cubic_variable) (with $r_t = M\mathfrak D_0$) bounds each of the three time integrals in [heat_identity](#qclt::eq::heat_identity):

<a id="qclt::ineq::cubic_integrals"></a>`ineq::cubic_integrals`
$$
\begin{aligned}
\frac{1}{2}\int_0^t \bigl|\mathbb E\bigl[(F_2(Z_s) - \mu(F_2))\,\partial_y^3\Psi(s, S_s)\bigr]\bigr|\,\mathrm{d}s
&\leqslant C M^2\sigma_f^2\mathfrak D_0^2 \int_0^t r_s^{-3}\,\mathrm{d}s \leqslant \frac{C M^2\mathfrak D_0^2}{r_t} = C M\mathfrak D_0, \\
\int_0^t \Bigl|\mathbb E\Bigl[\Bigl(\frac{\sigma_f^2}{4}\Phi_2(Z_s) + \frac{\mu(F_2)}{2}\phi(Z_s)\Bigr)\partial_y^4\Psi(s, S_s)\Bigr]\Bigr|\,\mathrm{d}s
&\leqslant C M^2\sigma_f^2\mathfrak D_0^3 \int_0^t r_s^{-4}\,\mathrm{d}s \leqslant \frac{C M^2\mathfrak D_0^3}{r_t^2} = C\mathfrak D_0, \\
\frac{|\mu(F_2)|}{4}\int_0^t \bigl|\mathbb E\bigl[\Phi_2(Z_s)\,\partial_y^5\Psi(s, S_s)\bigr]\bigr|\,\mathrm{d}s
&\leqslant C M^3\sigma_f^2\mathfrak D_0^4 \int_0^t r_s^{-5}\,\mathrm{d}s \leqslant \frac{C M^3\mathfrak D_0^4}{r_t^3} = C\mathfrak D_0.
\end{aligned}
$$

**Step 4: Endpoint comparisons and optimization in $p$.**
At $s = t$, [cubic_function](#qclt::eq::cubic_function) gives $\tau_t = 0$, so $\mathfrak p_{\tau_t} = \mathfrak p_0$ is the standard Gaussian density and $\Psi(t, y) = \mathbb E[\ell(y - r_t\chi)]$. Because $\ell$ is 1-Lipschitz and $\mathbb E|\chi| \leqslant 1$,

<a id="qclt::ineq::end_comparison"></a>`ineq::end_comparison`
$$
\bigl|\mathbb E[\ell(S_t)] - \mathbb E[\Psi(t, S_t)]\bigr| \leqslant r_t\,\mathbb E|\chi| \leqslant M\mathfrak D_0.
$$

At $s = 0$, define $h(\tau) := \int_{\mathbb R} \ell(-r_0 y')\,\mathfrak p_\tau(y')\,\mathrm{d}y'$, so $h(0) = \mathbb E[\ell(r_0\chi)]$ (by symmetry of $\chi$) and $h(\tau_0) = \Psi(0, 0)$. Using $\partial_\tau\mathfrak p_\tau = \partial_y^3\mathfrak p_\tau$<sup>[cubic_kernel](#qclt::def::cubic_kernel)</sup> and integrating by parts once (noting $\frac{\mathrm{d}}{\mathrm{d}y'}\ell(-r_0 y') = -r_0\ell'(-r_0 y')$ has magnitude at most $r_0$),
$$
\bigl|h'(\tau)\bigr| = \Bigl|\int_{\mathbb R} \ell(-r_0 y')\,\partial_{y'}^3\mathfrak p_\tau(y')\,\mathrm{d}y'\Bigr| = \Bigl|\int_{\mathbb R} r_0\ell'(-r_0 y')\,\partial_{y'}^2\mathfrak p_\tau(y')\,\mathrm{d}y'\Bigr| \leqslant r_0\,\mathfrak N_2(\tau).
$$
Since $|\tau_0| \leqslant C$ by [cubic_variable](#qclt::ineq::cubic_variable), [kernels](#qclt::lem::kernels) gives $|h'(\tau)| \leqslant C r_0$ for all $\tau$ between $0$ and $\tau_0$. Together with $r_0^2 \geqslant \sigma_f^2 t$ and part 2 of [moments](#qclt::lem::moments), this yields

<a id="qclt::ineq::start_comparison"></a>`ineq::start_comparison`
$$
\bigl|\Psi(0, 0) - \mathbb E[\ell(r_0\chi)]\bigr| \leqslant C r_0|\tau_0| = \frac{C|\mu(F_2)|\,t}{2 r_0^2} \leqslant \frac{C|\mu(F_2)|}{\sigma_f^2} \leqslant C M\mathfrak D_0.
$$

Finally, $r_0^2 = \sigma_f^2 t + r_t^2$ implies $0 \leqslant r_0 - \sigma_f\sqrt t = \frac{r_t^2}{r_0 + \sigma_f\sqrt t} \leqslant r_t = M\mathfrak D_0$, so the 1-Lipschitz property of $\ell$ gives

<a id="qclt::ineq::variance_comparison"></a>`ineq::variance_comparison`
$$
\bigl|\mathbb E[\ell(r_0\chi)] - \mathbb E[\ell(\sigma_f\sqrt t\,\chi)]\bigr| \leqslant (r_0 - \sigma_f\sqrt t)\,\mathbb E|\chi| \leqslant M\mathfrak D_0.
$$

Since $M \geqslant 1$, combining [heat_identity](#qclt::eq::heat_identity) with [terminal_correctors](#qclt::ineq::terminal_correctors), [cubic_integrals](#qclt::ineq::cubic_integrals), [end_comparison](#qclt::ineq::end_comparison), [start_comparison](#qclt::ineq::start_comparison), and [variance_comparison](#qclt::ineq::variance_comparison) via the triangle inequality gives
$$
\mathbb E[\ell(S_t)] - \mathbb E\bigl[\ell(\sigma_f\sqrt t\,\chi)\bigr] \leqslant C M\mathfrak D_0.
$$
Taking the supremum over all 1-Lipschitz $\ell$ in [distance](#qclt::eq::distance) proves [distance_scalar](#qclt::ineq::distance_scalar).

To finish, choose $p$ to be the smallest even integer satisfying $p \geqslant 6$ and $p \geqslant 4\log\alpha$. Then $p \geqslant 4\log\alpha$ gives $\alpha^{4/p} \leqslant e$, while minimality of the even integer $p$ gives $p \leqslant \max(6, 4\log\alpha + 2) \leqslant 6 + 4\log\alpha \leqslant 6(1 + \log\alpha)$. Hence $M = p\alpha^{4/p} \leqslant C(1 + \log\alpha)$, and substituting into [distance_scalar](#qclt::ineq::distance_scalar) with $\mathfrak D_0 = \frac{\gamma\alpha^2}{m^{3/2}}\|\nabla f\|_\infty$ yields
$$
\mathbb W(f, t) \leqslant \frac{C\gamma\alpha^2}{m^{3/2}}\,(1 + \log\alpha)\,\frac{\|\nabla f\|_\infty}{\sqrt t}. \qquad \blacksquare
$$
