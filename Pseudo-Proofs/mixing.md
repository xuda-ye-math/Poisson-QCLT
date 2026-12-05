---
namespace: mixing
imports:
  - manifold.md
  - base.md
  - dynamics.md
  - decay.md
  - poisson.md
  - variance.md
---

# Mixing Time and Normalized Variance Equivalence

This module bounds the resolvent $(\mathrm{i}\omega - \mathcal L)^{-1}$ on the imaginary axis in terms of the normalized variance $\mathbb V(\gamma)$ and damping rate $\gamma$, and deduces that the $L^2(\mu)$ mixing time $t_{\mathrm{mix}}(\gamma)$ is equivalent to $\mathbb V(\gamma) + \gamma^{-1}$ up to universal constants.

---

## 1. Resolvent of the Generator on the Imaginary Axis

In this section, functions in $L^2(\mu)$ are complex valued, $\mathrm{i}$ denotes the imaginary unit, $\overline\psi$ denotes the complex conjugate of $\psi$, and $\|\psi\|_{L^2(\mu)}^2 = \mu(\psi\overline\psi)$. The semigroup $(e^{t\mathcal L})_{t \geqslant 0}$, generator $\mathcal L$, and velocity average $\langle\psi\rangle$<sup>[velocity_average](manifold.md#manifold::def::velocity_average)</sup> act componentwise on real and imaginary parts.

<a id="mixing::def::axis_resolvent"></a>`def::axis_resolvent` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [dynamics::def::uld](dynamics.md#dynamics::def::uld)

**Definition (Imaginary-Axis Resolvent of $\mathcal L$).**
For $\omega \in \mathbb R$ and a complex-valued function $\zeta \in L^2(\mu)$ with $\mu(\zeta) = 0$, the resolvent of $\mathcal L$ at $\mathrm{i}\omega$ is defined by the Bochner integral
$$
(\mathrm{i}\omega - \mathcal L)^{-1}\zeta := \int_0^\infty e^{-\mathrm{i}\omega t}\,e^{t\mathcal L}\zeta\,\mathrm{d}t.
$$
By part 1 of [decay](decay.md#decay::thm::decay) applied to $\operatorname{Re}\zeta$ and $\operatorname{Im}\zeta$, this integral converges absolutely in $L^2(\mu)$. Setting $\varphi := (\mathrm{i}\omega - \mathcal L)^{-1}\zeta$, the same semigroup differentiation argument as in part 1 of [resolvent](poisson.md#poisson::lem::resolvent) shows that $\mu(\varphi) = 0$, $\operatorname{Re}\varphi, \operatorname{Im}\varphi \in \mathrm{Dom}(\mathcal L)$, and $\mathrm{i}\omega\varphi - \mathcal L\varphi = \zeta$.

Moreover, $\varphi$ is the unique mean-zero solution of $\mathrm{i}\omega\varphi - \mathcal L\varphi = \zeta$: if $\varrho$ has $\mu(\varrho) = 0$, $\operatorname{Re}\varrho, \operatorname{Im}\varrho \in \mathrm{Dom}(\mathcal L)$, and $\mathcal L\varrho = \mathrm{i}\omega\varrho$, then $\frac{\mathrm{d}}{\mathrm{d}t}(e^{-\mathrm{i}\omega t} e^{t\mathcal L}\varrho) = 0$ gives $e^{t\mathcal L}\varrho = e^{\mathrm{i}\omega t}\varrho$, so $\|\varrho\|_{L^2(\mu)} = \|e^{t\mathcal L}\varrho\|_{L^2(\mu)} \to 0$ as $t \to \infty$ by part 1 of [decay](decay.md#decay::thm::decay), forcing $\varrho = 0$.

At $\omega = 0$, $(-\mathcal L)^{-1}\zeta$ agrees with the Poisson solution of $\zeta$<sup>[poisson_integral](poisson.md#poisson::def::poisson_integral)</sup>.

<a id="mixing::lem::axis"></a>`lem::axis` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [variance::def::normalized_variance](variance.md#variance::def::normalized_variance), [def::axis_resolvent](#mixing::def::axis_resolvent)

**Lemma (Resolvent Bounds on the Imaginary Axis via $\mathbb V(\gamma)$).**
Let $\gamma > 0$. For every complex-valued $\zeta \in L^2(\mu)$ with $\mu(\zeta) = 0$:

1. At $\omega = 0$,
   $$
   \|(-\mathcal L)^{-1}\zeta\|_{L^2(\mu)} \leqslant \Bigl(\frac{1}{2}\mathbb V(\gamma) + \frac{1}{\gamma}\Bigr)\|\zeta\|_{L^2(\mu)}.
   $$
2. For every $\omega \in \mathbb R$,
   $$
   \|(\mathrm{i}\omega - \mathcal L)^{-1}\zeta\|_{L^2(\mu)} \leqslant \Bigl(\mathbb V(\gamma) + \frac{3}{\gamma}\Bigr)\|\zeta\|_{L^2(\mu)}.
   $$

**Proof.**
Fix $\omega \in \mathbb R$ and a complex-valued $\zeta \in L^2(\mu)$ with $\mu(\zeta) = 0$, and write $\varphi := (\mathrm{i}\omega - \mathcal L)^{-1}\zeta$, so that $\mathrm{i}\omega\varphi - \mathcal L\varphi = \zeta$. We first establish a general block bound in terms of the position-to-position operator norm $\mathfrak k(\omega)$.

Multiplying $\mathrm{i}\omega\varphi - \mathcal L\varphi = \zeta$ by $\overline\varphi$, taking the real part of the expectation, and applying part 2 and part 3 of [domain](dynamics.md#dynamics::lem::domain) to $\operatorname{Re}\varphi$ and $\operatorname{Im}\varphi$ (noting that $\operatorname{Re}(\mathrm{i}\omega\mu(\varphi\overline\varphi)) = 0$) yields

<a id="mixing::ineq::axis_dissipation"></a>`ineq::axis_dissipation`
$$
\operatorname{Re}\bigl\{\mu(\zeta\overline\varphi)\bigr\} = \operatorname{Re}\bigl\{\mu((-\mathcal L\varphi)\overline\varphi)\bigr\} = \gamma\,\mu\bigl(|\nabla_v\varphi|^2\bigr) \geqslant \gamma\|\varphi - \langle\varphi\rangle\|_{L^2(\mu)}^2.
$$

Define the operator norm of the projected resolvent $f \mapsto \langle(\mathrm{i}\omega - \mathcal L)^{-1}f\rangle$ on mean-zero complex-valued functions of position:
$$
\mathfrak k(\omega) := \sup\Bigl\{\frac{\|\langle(\mathrm{i}\omega - \mathcal L)^{-1}f\rangle\|_{L^2(\mu)}}{\|f\|_{L^2(\mu)}} : f \in L^2(\bar\mu),\ \mu(f) = 0,\ f \neq 0\Bigr\}.
$$
For any mean-zero $f \in L^2(\bar\mu)$ and $\varphi = (\mathrm{i}\omega - \mathcal L)^{-1}f$, part 1 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting) gives $\mu(f\overline\varphi) = \mu(f\,\overline{\langle\varphi\rangle})$, so [axis_dissipation](#mixing::ineq::axis_dissipation) and Cauchy–Schwarz yield

<a id="mixing::ineq::axis_cross"></a>`ineq::axis_cross`
$$
\|\varphi - \langle\varphi\rangle\|_{L^2(\mu)}^2 \leqslant \frac{1}{\gamma}\operatorname{Re}\bigl\{\mu\bigl(f\,\overline{\langle\varphi\rangle}\bigr)\bigr\} \leqslant \frac{\mathfrak k(\omega)}{\gamma}\|f\|_{L^2(\mu)}^2.
$$

Now split $\zeta = \langle\zeta\rangle + (\zeta - \langle\zeta\rangle)$ and set $\varphi_1 := (\mathrm{i}\omega - \mathcal L)^{-1}\langle\zeta\rangle$ and $\varphi_2 := (\mathrm{i}\omega - \mathcal L)^{-1}(\zeta - \langle\zeta\rangle)$, so that $\varphi = \varphi_1 + \varphi_2$. By the definition of $\mathfrak k(\omega)$ and [axis_cross](#mixing::ineq::axis_cross) applied to $f = \langle\zeta\rangle$,

<a id="mixing::ineq::axis_position_source"></a>`ineq::axis_position_source`
$$
\|\langle\varphi_1\rangle\|_{L^2(\mu)} \leqslant \mathfrak k(\omega)\|\langle\zeta\rangle\|_{L^2(\mu)},
\qquad
\|\varphi_1 - \langle\varphi_1\rangle\|_{L^2(\mu)} \leqslant \Bigl(\frac{\mathfrak k(\omega)}{\gamma}\Bigr)^{1/2}\|\langle\zeta\rangle\|_{L^2(\mu)}.
$$

For $\varphi_2$, since $\langle\zeta - \langle\zeta\rangle\rangle = 0$, applying [axis_dissipation](#mixing::ineq::axis_dissipation) to $\zeta - \langle\zeta\rangle$ and using part 1 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting) to replace $\overline{\varphi_2}$ by $\overline{\varphi_2 - \langle\varphi_2\rangle}$ gives
$$
\gamma\|\varphi_2 - \langle\varphi_2\rangle\|_{L^2(\mu)}^2 \leqslant \operatorname{Re}\bigl\{\mu\bigl((\zeta - \langle\zeta\rangle)\,\overline{\varphi_2 - \langle\varphi_2\rangle}\bigr)\bigr\} \leqslant \|\zeta - \langle\zeta\rangle\|_{L^2(\mu)}\|\varphi_2 - \langle\varphi_2\rangle\|_{L^2(\mu)},
$$
whence $\|\varphi_2 - \langle\varphi_2\rangle\|_{L^2(\mu)} \leqslant \gamma^{-1}\|\zeta - \langle\zeta\rangle\|_{L^2(\mu)}$. To bound $\langle\varphi_2\rangle$, let $f \in L^2(\bar\mu)$ with $\mu(f) = 0$. Since $f \circ \iota = f$ for the velocity flip $\iota$<sup>[flip](dynamics.md#dynamics::def::flip)</sup>, multiplying part 2 of [reversal](dynamics.md#dynamics::lem::reversal) (with $\psi_1 = f$, $\psi_2 = \zeta - \langle\zeta\rangle$) by $e^{-\mathrm{i}\omega t}$ and integrating over $t \geqslant 0$ gives
$$
\mu(f\varphi_2) = \mu\Bigl(\bigl((\mathrm{i}\omega - \mathcal L)^{-1}f\bigr)\,\bigl((\zeta - \langle\zeta\rangle) \circ \iota\bigr)\Bigr).
$$
Because $\langle(\zeta - \langle\zeta\rangle) \circ \iota\rangle = 0$, subtracting $\langle(\mathrm{i}\omega - \mathcal L)^{-1}f\rangle$ from the first factor does not change the integral. Choosing $f = \overline{\langle\varphi_2\rangle}$ and applying Cauchy–Schwarz, $\iota$-invariance of $\mu$, and [axis_cross](#mixing::ineq::axis_cross) gives
$$
\|\langle\varphi_2\rangle\|_{L^2(\mu)}^2 = \mu\bigl(\overline{\langle\varphi_2\rangle}\,\varphi_2\bigr) \leqslant \Bigl(\frac{\mathfrak k(\omega)}{\gamma}\Bigr)^{1/2}\|\langle\varphi_2\rangle\|_{L^2(\mu)}\|\zeta - \langle\zeta\rangle\|_{L^2(\mu)}.
$$
Combining the two bounds for $\varphi_2$ gives

<a id="mixing::ineq::axis_velocity_source"></a>`ineq::axis_velocity_source`
$$
\|\langle\varphi_2\rangle\|_{L^2(\mu)} \leqslant \Bigl(\frac{\mathfrak k(\omega)}{\gamma}\Bigr)^{1/2}\|\zeta - \langle\zeta\rangle\|_{L^2(\mu)},
\qquad
\|\varphi_2 - \langle\varphi_2\rangle\|_{L^2(\mu)} \leqslant \frac{1}{\gamma}\|\zeta - \langle\zeta\rangle\|_{L^2(\mu)}.
$$

Write $a := \|\langle\zeta\rangle\|_{L^2(\mu)}$ and $b := \|\zeta - \langle\zeta\rangle\|_{L^2(\mu)}$, so $a^2 + b^2 = \|\zeta\|_{L^2(\mu)}^2$ by part 2 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting). By part 2 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), the triangle inequality, [axis_position_source](#mixing::ineq::axis_position_source), and [axis_velocity_source](#mixing::ineq::axis_velocity_source),
$$
\begin{aligned}
\|\varphi\|_{L^2(\mu)}^2
&= \|\langle\varphi_1\rangle + \langle\varphi_2\rangle\|_{L^2(\mu)}^2 + \|(\varphi_1 - \langle\varphi_1\rangle) + (\varphi_2 - \langle\varphi_2\rangle)\|_{L^2(\mu)}^2 \\
&\leqslant \Bigl(\mathfrak k(\omega)a + \Bigl(\frac{\mathfrak k(\omega)}{\gamma}\Bigr)^{1/2}b\Bigr)^2 + \Bigl(\Bigl(\frac{\mathfrak k(\omega)}{\gamma}\Bigr)^{1/2}a + \frac{1}{\gamma}b\Bigr)^2 \\
&= \Bigl(\mathfrak k(\omega) + \frac{1}{\gamma}\Bigr)\Bigl(\mathfrak k(\omega)^{1/2}a + \gamma^{-1/2}b\Bigr)^2 \\
&\leqslant \Bigl(\mathfrak k(\omega) + \frac{1}{\gamma}\Bigr)^2(a^2 + b^2),
\end{aligned}
$$
where the last step applies Cauchy–Schwarz to $(\mathfrak k(\omega)^{1/2}, \gamma^{-1/2}) \cdot (a, b)$. Taking square roots yields

<a id="mixing::ineq::axis_blocks"></a>`ineq::axis_blocks`
$$
\|(\mathrm{i}\omega - \mathcal L)^{-1}\zeta\|_{L^2(\mu)} \leqslant \Bigl(\mathfrak k(\omega) + \frac{1}{\gamma}\Bigr)\|\zeta\|_{L^2(\mu)}.
$$

1. **Bound at $\omega = 0$.**
   Let $f_1, f_2 \in L^2(\bar\mu)$ be real valued with $\mu(f_1) = \mu(f_2) = 0$, and let $\phi_1 := (-\mathcal L)^{-1}f_1$ and $\phi_2 := (-\mathcal L)^{-1}f_2$. Integrating part 2 of [reversal](dynamics.md#dynamics::lem::reversal) (with $\psi_1 = f_1$, $\psi_2 = f_2$, using $f_i \circ \iota = f_i$) over $t \in [0, \infty)$ gives $\mu(\phi_1 f_2) = \mu(f_1 \phi_2)$. By part 1 of [variance_correlation](variance.md#variance::prop::variance_correlation) and [normalized_variance](variance.md#variance::def::normalized_variance),
   $$
   0 \leqslant \mu(\phi_1 f_1) = \frac{1}{2}\sigma_{f_1}^2 \leqslant \frac{1}{2}\mathbb V(\gamma)\,\mu(f_1^2).
   $$
   Thus $(f_1, f_2) \mapsto \mu(\phi_1 f_2)$ is a symmetric positive semidefinite bilinear form on mean-zero real functions in $L^2(\bar\mu)$. Applying its Cauchy–Schwarz inequality to $f_1$ and $f_2 = \langle\phi_1\rangle$ gives
   $$
   \|\langle\phi_1\rangle\|_{L^2(\mu)}^2 = \mu(\phi_1\langle\phi_1\rangle) \leqslant \mu(\phi_1 f_1)^{1/2}\,\mu\bigl(((-\mathcal L)^{-1}\langle\phi_1\rangle)\langle\phi_1\rangle\bigr)^{1/2} \leqslant \frac{1}{2}\mathbb V(\gamma)\|f_1\|_{L^2(\mu)}\|\langle\phi_1\rangle\|_{L^2(\mu)},
   $$
   and therefore $\|\langle\phi_1\rangle\|_{L^2(\mu)} \leqslant \frac{1}{2}\mathbb V(\gamma)\|f_1\|_{L^2(\mu)}$. Applying this separately to $\operatorname{Re}f$ and $\operatorname{Im}f$ for any complex-valued mean-zero $f \in L^2(\bar\mu)$ yields $\mathfrak k(0) \leqslant \frac{1}{2}\mathbb V(\gamma)$. Substituting into [axis_blocks](#mixing::ineq::axis_blocks) at $\omega = 0$ establishes

   <a id="mixing::ineq::axis_zero_bound"></a>`ineq::axis_zero_bound`
   $$
   \|(-\mathcal L)^{-1}\zeta\|_{L^2(\mu)} \leqslant \Bigl(\frac{1}{2}\mathbb V(\gamma) + \frac{1}{\gamma}\Bigr)\|\zeta\|_{L^2(\mu)}.
   $$

2. **Bound for all $\omega \in \mathbb R$.**
   We first bound $\mathfrak k(\omega)$ for $\omega \neq 0$. Let $f \in L^2(\bar\mu)$ be complex valued with $\mu(f) = 0$ and $\varphi := (\mathrm{i}\omega - \mathcal L)^{-1}f$. Write $\varphi = u + \mathrm{i}w$ with $u, w \in \mathrm{Dom}(\mathcal L)$ real valued. By part 1 of [reversal](dynamics.md#dynamics::lem::reversal), $\mu((\mathcal L w)(u \circ \iota)) = \mu((w \circ \iota)\mathcal L u) = \mu((\mathcal L u)(w \circ \iota))$, so $\mu((\mathcal L\varphi)(\overline\varphi \circ \iota))$ is real; likewise $\mu(\varphi(\overline\varphi \circ \iota))$ is real by $\iota$-invariance of $\mu$.

   Multiplying $\mathrm{i}\omega\varphi - \mathcal L\varphi = f$ by $\overline\varphi \circ \iota$, taking the imaginary part of the expectation, and using $f \circ \iota = f$ and $\langle\varphi \circ \iota\rangle = \langle\varphi\rangle$ gives
   $$
   \operatorname{Im}\bigl\{\mu\bigl(f\,\overline{\langle\varphi\rangle}\bigr)\bigr\} = \omega\,\mu\bigl(\varphi(\overline\varphi \circ \iota)\bigr) = \omega\Bigl(\|\langle\varphi\rangle\|_{L^2(\mu)}^2 + \mu\bigl((\varphi - \langle\varphi\rangle)(\overline{\varphi - \langle\varphi\rangle} \circ \iota)\bigr)\Bigr).
   $$
   By Cauchy–Schwarz, $\iota$-invariance of $\mu$, and the first inequality of [axis_cross](#mixing::ineq::axis_cross),
   $$
   \bigl|\mu\bigl((\varphi - \langle\varphi\rangle)(\overline{\varphi - \langle\varphi\rangle} \circ \iota)\bigr)\bigr| \leqslant \|\varphi - \langle\varphi\rangle\|_{L^2(\mu)}^2 \leqslant \frac{1}{\gamma}\operatorname{Re}\bigl\{\mu\bigl(f\,\overline{\langle\varphi\rangle}\bigr)\bigr\}.
   $$
   Combining these two displays and applying Cauchy–Schwarz in $\mathbb R^2$ to $(1, |\omega|/\gamma)$ and $(|\operatorname{Im}\mu(f\overline{\langle\varphi\rangle})|, \operatorname{Re}\mu(f\overline{\langle\varphi\rangle}))$ yields
   $$
   \begin{aligned}
   |\omega|\,\|\langle\varphi\rangle\|_{L^2(\mu)}^2
   & \leqslant \bigl|\operatorname{Im}\bigl\{\mu\bigl(f\,\overline{\langle\varphi\rangle}\bigr)\bigr\}\bigr| + \frac{|\omega|}{\gamma}\operatorname{Re}\bigl\{\mu\bigl(f\,\overline{\langle\varphi\rangle}\bigr)\bigr\} \\
   & \leqslant \Bigl(1 + \frac{\omega^2}{\gamma^2}\Bigr)^{1/2}\bigl|\mu\bigl(f\,\overline{\langle\varphi\rangle}\bigr)\bigr|
   \leqslant \Bigl(1 + \frac{\omega^2}{\gamma^2}\Bigr)^{1/2}\|f\|_{L^2(\mu)}\|\langle\varphi\rangle\|_{L^2(\mu)}.
   \end{aligned}
   $$
   Dividing by $|\omega|\|\langle\varphi\rangle\|_{L^2(\mu)}$ and taking the supremum over $f$ gives

   <a id="mixing::ineq::axis_frequency"></a>`ineq::axis_frequency`
   $$
   \mathfrak k(\omega) \leqslant \Bigl(\frac{1}{\omega^2} + \frac{1}{\gamma^2}\Bigr)^{1/2}, \qquad \forall \omega \neq 0.
   $$

   Now let $\zeta \in L^2(\mu)$ be any mean-zero complex-valued function and $\varphi = (\mathrm{i}\omega - \mathcal L)^{-1}\zeta$. We consider two frequency regimes:

   - **Low frequencies:** $|\omega|(\mathbb V(\gamma) + \frac{3}{2\gamma}) \leqslant 1$. Since $-\mathcal L\varphi = \zeta - \mathrm{i}\omega\varphi$, uniqueness of the mean-zero solution in [axis_resolvent](#mixing::def::axis_resolvent) at $\omega = 0$ gives $\varphi = (-\mathcal L)^{-1}(\zeta - \mathrm{i}\omega\varphi)$. Applying [axis_zero_bound](#mixing::ineq::axis_zero_bound) gives
     $$
     \|\varphi\|_{L^2(\mu)} \leqslant A\bigl(\|\zeta\|_{L^2(\mu)} + |\omega|\|\varphi\|_{L^2(\mu)}\bigr), \qquad A := \frac{1}{2}\mathbb V(\gamma) + \frac{1}{\gamma}.
     $$
     Set $B := \mathbb V(\gamma) + \frac{3}{\gamma}$, so $B - A = \frac{1}{2}\mathbb V(\gamma) + \frac{2}{\gamma}$. Direct expansion gives
     $$
     \Bigl(\mathbb V(\gamma) + \frac{3}{2\gamma}\Bigr)(B - A) - A B = \frac{\mathbb V(\gamma)}{4\gamma} \geqslant 0,
     $$
     so $|\omega|A \leqslant \frac{A}{\mathbb V(\gamma) + \frac{3}{2\gamma}} \leqslant \frac{B - A}{B} = 1 - \frac{A}{B}$, and therefore $1 - |\omega|A \geqslant \frac{A}{B} > 0$. Rearranging $\|\varphi\|_{L^2(\mu)} \leqslant A(\|\zeta\|_{L^2(\mu)} + |\omega|\|\varphi\|_{L^2(\mu)})$ gives $\|\varphi\|_{L^2(\mu)} \leqslant \frac{A}{1 - |\omega|A}\|\zeta\|_{L^2(\mu)} \leqslant B\|\zeta\|_{L^2(\mu)}$.

   - **High frequencies:** $|\omega|(\mathbb V(\gamma) + \frac{3}{2\gamma}) > 1$. Then $x := \gamma\mathbb V(\gamma) + \frac{3}{2} > \frac{\gamma}{|\omega|}$. Since $x \geqslant \frac{3}{2}$, we have $(x + \frac{1}{2})^2 - (1 + x^2) = x - \frac{3}{4} > 0$, so $\sqrt{1 + x^2} < x + \frac{1}{2}$. Combining [axis_blocks](#mixing::ineq::axis_blocks) and [axis_frequency](#mixing::ineq::axis_frequency) gives
     $$
     \gamma\|\varphi\|_{L^2(\mu)} \leqslant \Bigl(1 + \Bigl(1 + \frac{\gamma^2}{\omega^2}\Bigr)^{1/2}\Bigr)\|\zeta\|_{L^2(\mu)} \leqslant \bigl(1 + \sqrt{1 + x^2}\bigr)\|\zeta\|_{L^2(\mu)} \leqslant \Bigl(x + \frac{3}{2}\Bigr)\|\zeta\|_{L^2(\mu)} = (\gamma\mathbb V(\gamma) + 3)\|\zeta\|_{L^2(\mu)}.
     $$
     Dividing by $\gamma$ establishes the bound in this regime as well. $\blacksquare$

---

## 2. Two-Sided Equivalence with the Mixing Time

<a id="mixing::thm::mixing"></a>`thm::mixing` << [dynamics::def::mixing_time](dynamics.md#dynamics::def::mixing_time), [variance::def::normalized_variance](variance.md#variance::def::normalized_variance)

**Theorem (Equivalence of $t_{\mathrm{mix}}(\gamma)$ and $\mathbb V(\gamma) + \gamma^{-1}$).**
For every $\gamma > 0$, the $L^2(\mu)$ mixing time $t_{\mathrm{mix}}(\gamma)$ satisfies:

1. Two-sided equivalence in terms of $\mathbb V(\gamma)$ and $\gamma$:
   $$
   \frac{1 - e^{-1}}{2}\max\Bigl(\mathbb V(\gamma),\ \frac{1}{\gamma}\Bigr) \leqslant t_{\mathrm{mix}}(\gamma) \leqslant \Bigl(1 + \frac{\pi}{2}\Bigr)\Bigl(\mathbb V(\gamma) + \frac{3}{\gamma}\Bigr).
   $$
2. Explicit lower bound in terms of $m$ and $\gamma$:
   $$
   t_{\mathrm{mix}}(\gamma) \geqslant (1 - e^{-1})\max\Bigl(\frac{\gamma}{m},\ \frac{1}{2\gamma}\Bigr).
   $$

**Proof.**

1. **Two-sided equivalence with $\mathbb V(\gamma) + \gamma^{-1}$.** By [mixing_time](dynamics.md#dynamics::def::mixing_time), the semigroup property, and $L^2(\mu)$-contractivity from part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness), every integer $k \geqslant 0$, every $t \geqslant k\,t_{\mathrm{mix}}(\gamma)$, and every $\psi \in L^2(\mu)$ with $\mu(\psi) = 0$ satisfy

   <a id="mixing::ineq::mixing_powers"></a>`ineq::mixing_powers`
   $$
   \|e^{t\mathcal L}\psi\|_{L^2(\mu)} \leqslant e^{-k}\|\psi\|_{L^2(\mu)}.
   $$

   - **Lower bound $t_{\mathrm{mix}}(\gamma) \geqslant \frac{1 - e^{-1}}{2}\mathbb V(\gamma)$.** Let $f \in L^2(\bar\mu)$ be nonconstant with $\mu(f) = 0$. By Cauchy–Schwarz and [mixing_powers](#mixing::ineq::mixing_powers), $\mu(f\,e^{t\mathcal L}f) \leqslant e^{-k}\mu(f^2)$ whenever $t \in [k\,t_{\mathrm{mix}}(\gamma), (k+1)\,t_{\mathrm{mix}}(\gamma))$. Integrating over $t \in [0, \infty)$ via part 1 of [variance_correlation](variance.md#variance::prop::variance_correlation) yields
     $$
     \frac{\sigma_f^2}{2} = \int_0^\infty \mu(f\,e^{t\mathcal L}f)\,\mathrm{d}t \leqslant \sum_{k=0}^\infty e^{-k} t_{\mathrm{mix}}(\gamma)\,\mu(f^2) = \frac{t_{\mathrm{mix}}(\gamma)}{1 - e^{-1}}\,\mu(f^2).
     $$
     Dividing by $\mu(f^2)$ and taking the supremum over $f$ gives $t_{\mathrm{mix}}(\gamma) \geqslant \frac{1 - e^{-1}}{2}\mathbb V(\gamma)$.

   - **Lower bound $t_{\mathrm{mix}}(\gamma) \geqslant \frac{1 - e^{-1}}{2\gamma}$.** We first prove that $U \in L^2(\bar\mu)$. Note that $t_{\mathrm{mix}}(\gamma) < \infty$ by [mixing_upper](decay.md#decay::cor::mixing_upper). For each integer $n \geqslant 1$, set $F_n := \exp(-\frac{1}{n}(U + \frac{1}{2}|v|^2))$, which is uniformly bounded in $n$ because $U$ is bounded from below by [curvature](base.md#base::as::curvature). Let $\Phi_n \in \mathrm{Dom}(\mathcal L)$ be the Poisson solution of $F_n - \mu(F_n)$ from part 1 of [resolvent](poisson.md#poisson::lem::resolvent), so $\mathcal L\Phi_n = \mu(F_n) - F_n$. Since $F_n$ is a function of $U + \frac{1}{2}|v|^2$, we have $\mathcal A F_n = 0$ and $\nabla_v F_n = -\frac{1}{n} F_n v$, while
     $$
     \nabla_v^* \cdot (F_n v) = -\nabla_v \cdot (F_n v) + F_n|v|^2 = F_n\Bigl(\Bigl(1 + \frac{1}{n}\Bigr)|v|^2 - d\Bigr).
     $$
     Applying part 4 of [domain](dynamics.md#dynamics::lem::domain) with $\varrho = \Phi_n$, $\psi = F_n$, and then part 1 of [domain](dynamics.md#dynamics::lem::domain) with $W = F_n v$ yields
     $$
     \mu\bigl((F_n - \mu(F_n))^2\bigr) = \mu\bigl((-\mathcal L\Phi_n)\,F_n\bigr) = -\frac{\gamma}{n}\,\mu(\nabla_v\Phi_n \cdot F_n v) = -\frac{\gamma}{n}\,\mu\Bigl(\Phi_n\,F_n\Bigl(\Bigl(1 + \frac{1}{n}\Bigr)|v|^2 - d\Bigr)\Bigr).
     $$
     On the other hand, Minkowski's integral inequality applied to $\Phi_n = \int_0^\infty e^{t\mathcal L}(F_n - \mu(F_n))\,\mathrm{d}t$ with [mixing_powers](#mixing::ineq::mixing_powers) gives
     $$
     \|\Phi_n\|_{L^2(\mu)} \leqslant \sum_{k=0}^\infty e^{-k} t_{\mathrm{mix}}(\gamma)\|F_n - \mu(F_n)\|_{L^2(\mu)} = \frac{t_{\mathrm{mix}}(\gamma)}{1 - e^{-1}}\|F_n - \mu(F_n)\|_{L^2(\mu)}.
     $$
     Applying Cauchy–Schwarz to the previous identity and canceling $\|F_n - \mu(F_n)\|_{L^2(\mu)}$ gives
     $$
     n\|F_n - \mu(F_n)\|_{L^2(\mu)} \leqslant \frac{\gamma\,t_{\mathrm{mix}}(\gamma)}{1 - e^{-1}}\Bigl\|F_n\Bigl(\Bigl(1 + \frac{1}{n}\Bigr)|v|^2 - d\Bigr)\Bigr\|_{L^2(\mu)}.
     $$
     The right-hand side is uniformly bounded in $n$ because $0 \leqslant F_n \leqslant e^{-\frac{1}{n}\inf U}$ and $|v|^2 \in L^2(\mu)$. After shifting $U$ by a constant so $\inf U = 0$, set $G_n := n(1 - F_n)$, so the left-hand side equals $\|G_n - \mu(G_n)\|_{L^2(\mu)}$.

     Taking an independent copy $Z' \sim \mu$ of $Z \sim \mu$, we have $2\|G_n - \mu(G_n)\|_{L^2(\mu)}^2 = \mathbb E[(G_n(Z) - G_n(Z'))^2]$. As $n \to \infty$, $G_n$ increases pointwise to $H := U + \frac{1}{2}|v|^2 \geqslant 0$, so Fatou's lemma yields $\mathbb E[(H(Z) - H(Z'))^2] < \infty$, whence $H \in L^2(\mu)$ and therefore $U \in L^2(\bar\mu)$.

     Now define $F := U + \frac{1}{2}|v|^2 - \mu(U) - \frac{d}{2} \in L^2(\mu)$, which has $\mu(F) = 0$, $\mathcal A F = 0$, and $\nabla_v F = v$, and let $\Phi \in \mathrm{Dom}(\mathcal L)$ be its Poisson solution from part 1 of [resolvent](poisson.md#poisson::lem::resolvent). Applying part 4 and part 1 of [domain](dynamics.md#dynamics::lem::domain) (with $\psi = F$ and $W = v$, using $\nabla_v^* \cdot v = |v|^2 - d$) gives
     $$
     \mu(F^2) = \gamma\,\mu(\nabla_v\Phi \cdot v) = \gamma\,\mu\bigl(\Phi\,(|v|^2 - d)\bigr).
     $$
     Since $v$ is standard Gaussian in $\mathbb R^d$ independent of $x$ under $\mu$, $\mu((|v|^2 - d)^2) = 2d$ and $\mu(F^2) = \mu((U - \mu(U))^2) + \frac{d}{2} \geqslant \frac{d}{2}$. Combining Cauchy–Schwarz with $\|\Phi\|_{L^2(\mu)} \leqslant \frac{t_{\mathrm{mix}}(\gamma)}{1 - e^{-1}}\|F\|_{L^2(\mu)}$ (from [mixing_powers](#mixing::ineq::mixing_powers)) gives
     $$
     \sqrt{\frac{d}{2}}\,\|F\|_{L^2(\mu)} \leqslant \mu(F^2) \leqslant \gamma\sqrt{2d}\,\|\Phi\|_{L^2(\mu)} \leqslant \frac{\gamma\sqrt{2d}}{1 - e^{-1}}\,t_{\mathrm{mix}}(\gamma)\,\|F\|_{L^2(\mu)}.
     $$
     Dividing by $\sqrt{2d}\,\|F\|_{L^2(\mu)} > 0$ yields $t_{\mathrm{mix}}(\gamma) \geqslant \frac{1 - e^{-1}}{2\gamma}$.

   - **Upper bound $t_{\mathrm{mix}}(\gamma) \leqslant (1 + \frac{\pi}{2})(\mathbb V(\gamma) + \frac{3}{\gamma})$.** Work on the complex Hilbert space $H_0 := \{\psi \in L^2(\mu) : \mu(\psi) = 0\}$. By part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness), $(e^{t\mathcal L})_{t \geqslant 0}$ is a strongly continuous contraction semigroup on $H_0$, so $-\mathcal L$ on $H_0$ is m-accretive. By uniqueness in [axis_resolvent](#mixing::def::axis_resolvent) and part 2 of [axis](#mixing::lem::axis) applied to $\zeta = \mathrm{i}\omega\varphi - \mathcal L\varphi$, every $\omega \in \mathbb R$ and every $\varphi \in H_0$ with $\operatorname{Re}\varphi, \operatorname{Im}\varphi \in \mathrm{Dom}(\mathcal L)$ satisfy
     $$
     \|\varphi\|_{L^2(\mu)} \leqslant \Bigl(\mathbb V(\gamma) + \frac{3}{\gamma}\Bigr)\|\mathrm{i}\omega\varphi - \mathcal L\varphi\|_{L^2(\mu)}.
     $$
     By the Gearhart–Prüss-type resolvent-to-semigroup bound of [Wei_2021](references.md#references::ref::Wei_2021), it follows that for every $\psi \in H_0$ and every $t \geqslant 0$,
     $$
     \|e^{t\mathcal L}\psi\|_{L^2(\mu)} \leqslant \exp\Bigl(\frac{\pi}{2} - \frac{t}{\mathbb V(\gamma) + \frac{3}{\gamma}}\Bigr)\|\psi\|_{L^2(\mu)}.
     $$
     At $t = (1 + \frac{\pi}{2})(\mathbb V(\gamma) + \frac{3}{\gamma})$, the prefactor equals $e^{-1}$, so [mixing_time](dynamics.md#dynamics::def::mixing_time) gives $t_{\mathrm{mix}}(\gamma) \leqslant (1 + \frac{\pi}{2})(\mathbb V(\gamma) + \frac{3}{\gamma})$.

2. **Explicit lower bound in terms of $m$ and $\gamma$.** Combining the lower bound of part 1 with $\mathbb V(\gamma) \geqslant \frac{2\gamma}{m}$ from part 2 of [variance_correlation](variance.md#variance::prop::variance_correlation) immediately yields
   $$
   t_{\mathrm{mix}}(\gamma) \geqslant \frac{1 - e^{-1}}{2}\max\Bigl(\frac{2\gamma}{m},\ \frac{1}{\gamma}\Bigr) = (1 - e^{-1})\max\Bigl(\frac{\gamma}{m},\ \frac{1}{2\gamma}\Bigr). \qquad \blacksquare
   $$
