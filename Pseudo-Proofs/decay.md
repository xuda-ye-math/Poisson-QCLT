---
namespace: decay
imports:
  - manifold.md
  - base.md
  - dynamics.md
---

# Hypocoercive Semigroup Decay in $L^2(\mu)$, $L^{4/3}(\mu)$, and $L^4(\mu)$

This module establishes the explicit $L^2(\mu)$ decay rate $\lambda(\gamma, m, K)$ of the underdamped Langevin semigroup $(e^{t\mathcal L})_{t \geqslant 0}$ via the space-time divergence method in the eigenbasis of $\bar{\mathcal L}$, deduces an explicit upper bound on the mixing time $t_{\mathrm{mix}}(\gamma)$, and extends the decay to $L^{4/3}(\mu)$ and $L^4(\mu)$ by Riesz–Thorin interpolation.

---

## 1. Time-Interval Sobolev Spaces and Decay Rate

<a id="decay::def::time_sobolev"></a>`def::time_sobolev`

**Definition (Time-Interval Sobolev Spaces).**
For $T > 0$, let $L^2(0,T)$ denote the space of square-integrable real-valued functions on $(0,T)$ with norm
$$
\|\mathfrak a\|_{L^2(0,T)} := \Bigl(\int_0^T \mathfrak a(s)^2\,\mathrm{d}s\Bigr)^{1/2}.
$$
Let $H^1(0,T)$ denote the Sobolev space of functions $\mathfrak y$ on $[0,T]$ with weak derivative $\mathfrak y' \in L^2(0,T)$, let $H^2(0,T)$ denote the space of functions $\mathfrak y$ with $\mathfrak y', \mathfrak y'' \in L^2(0,T)$, and let $H_0^1(0,T) := \{\mathfrak y \in H^1(0,T) : \mathfrak y(0) = \mathfrak y(T) = 0\}$.

<a id="decay::def::decay_rate"></a>`def::decay_rate`

**Definition (Explicit Hypocoercive Decay Rate $\lambda$).**
For $\gamma > 0$, $m > 0$, and $K \geqslant 0$, let $\beta = \beta(\gamma, m, K) > 0$ be the unique positive root of the quartic equation
$$
\beta^2 \Bigl(1 + \frac{K}{m} + \Bigl(\frac{\gamma}{\sqrt m} + \beta\Bigr)^2\Bigr) = 1.
$$
More generally, for any $\omega > 0$, define $\beta_\omega := \beta(\gamma, \omega^2, K) > 0$ as the unique positive root of
$$
\beta_\omega^2 \Bigl(1 + \frac{K}{\omega^2} + \Bigl(\frac{\gamma}{\omega} + \beta_\omega\Bigr)^2\Bigr) = 1,
$$
so that $\beta_{\sqrt m} = \beta(\gamma, m, K)$. The explicit $L^2(\mu)$ decay rate is defined by
$$
\lambda := \frac{\gamma\beta^2}{1 + \beta^2}.
$$

<a id="decay::prop::root_monotone"></a>`prop::root_monotone` << [def::decay_rate](#decay::def::decay_rate)

**Proposition (Properties and Monotonicity of $\beta_\omega$).**
For fixed $\gamma > 0$ and $K \geqslant 0$:

1. For every $\omega > 0$, the equation defining $\beta_\omega$ admits a unique positive root $\beta_\omega > 0$, and it satisfies $\beta_\omega^2 \leqslant \frac{\sqrt 5 - 1}{2}$ and $\beta_\omega(\gamma + \omega\beta_\omega) < \omega$.
2. The map $\omega \mapsto \beta_\omega$ is nondecreasing on $(0, \infty)$; in particular, $\beta_\omega \geqslant \beta(\gamma, m, K)$ for every $\omega \geqslant \sqrt m$.

**Proof.**

1. **Existence, uniqueness, and bounds.** For fixed $\omega > 0$, define
   $$
   \Phi_\omega(b) := b^2 \Bigl(1 + \frac{K}{\omega^2} + \Bigl(\frac{\gamma}{\omega} + b\Bigr)^2\Bigr), \qquad b \geqslant 0.
   $$
   Then $\Phi_\omega$ is continuous and strictly increasing on $[0, \infty)$ with $\Phi_\omega(0) = 0$ and $\lim_{b \to \infty} \Phi_\omega(b) = \infty$, so $\Phi_\omega(b) = 1$ has a unique positive root $b = \beta_\omega$.

   Since $K \geqslant 0$ and $\gamma > 0$, we have $1 = \Phi_\omega(\beta_\omega) > \beta_\omega^2(1 + \beta_\omega^2)$, which rearranges to $(\beta_\omega^2 + \frac{1}{2})^2 < \frac{5}{4}$, giving $\beta_\omega^2 < \frac{\sqrt 5 - 1}{2}$. Dropping the positive term $1 + K/\omega^2$ from $\Phi_\omega(\beta_\omega) = 1$ gives $\beta_\omega^2(\frac{\gamma}{\omega} + \beta_\omega)^2 < 1$, and taking positive square roots yields $\beta_\omega(\gamma + \omega\beta_\omega) < \omega$.

2. **Monotonicity in $\omega$.** For each fixed $b > 0$, both $K/\omega^2$ and $\gamma/\omega$ are nonincreasing in $\omega > 0$, so $\omega \mapsto \Phi_\omega(b)$ is nonincreasing. Thus if $0 < \omega_1 \leqslant \omega_2$, then $\Phi_{\omega_2}(\beta_{\omega_1}) \leqslant \Phi_{\omega_1}(\beta_{\omega_1}) = 1 = \Phi_{\omega_2}(\beta_{\omega_2})$, and strict monotonicity of $\Phi_{\omega_2}$ gives $\beta_{\omega_1} \leqslant \beta_{\omega_2}$. Setting $\omega_1 = \sqrt m$ and $\omega_2 = \omega$ yields $\beta_\omega \geqslant \beta_{\sqrt m} = \beta(\gamma, m, K)$. $\blacksquare$

---

## 2. Eigenbasis of the Diffusion Operator

<a id="decay::lem::eigenfunctions"></a>`lem::eigenfunctions` << [manifold::def::differential_operators](manifold.md#manifold::def::differential_operators), [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [manifold::def::overdamped_operator](manifold.md#manifold::def::overdamped_operator)

**Lemma (Eigenbasis of $-\bar{\mathcal L}$ and Integrated Hessian Bound).**
Under [manifold](base.md#base::as::manifold), [curvature](base.md#base::as::curvature), and [poincare](base.md#base::as::poincare):

1. There exist smooth functions $\mathfrak b_k \in C^\infty(\mathcal X)$ and numbers $\omega_k \geqslant \sqrt m$ for $k \geqslant 1$ such that $\{1\} \cup \{\mathfrak b_k : k \geqslant 1\}$ is an orthonormal basis of $L^2(\bar\mu)$ and, for all $j, k \geqslant 1$,
   $$
   -\bar{\mathcal L}\mathfrak b_k = \omega_k^2 \mathfrak b_k, \qquad \mu(\nabla\mathfrak b_j \cdot \nabla\mathfrak b_k) = \omega_k^2 \mathbf 1_{j = k}.
   $$
2. Every $g \in C^\infty(\mathcal X)$ with $g, \bar{\mathcal L} g \in L^2(\bar\mu)$ has $\nabla g, \nabla^2 g \in L^2(\bar\mu)$ and satisfies the integrated Bochner Hessian bound
   $$
   \mu\bigl(|\nabla^2 g|^2\bigr) \leqslant \mu\bigl((\bar{\mathcal L} g)^2\bigr) + K\,\mu\bigl(|\nabla g|^2\bigr).
   $$

**Proof.**

1. **Orthonormal eigenbasis.** Because $\mathcal X$ is complete by [manifold](base.md#base::as::manifold) and satisfies [curvature](base.md#base::as::curvature) and [poincare](base.md#base::as::poincare), the symmetric operator $\bar{\mathcal L}$ on $C_c^\infty(\mathcal X)$ is essentially self-adjoint in $L^2(\bar\mu)$ by [Eberle_Lorler_2026](references.md#references::ref::Eberle_Lorler_2026). Let $\mathrm{Dom}(\bar{\mathcal L})$ denote the domain of its unique self-adjoint extension. By the same result, every $g \in \mathrm{Dom}(\bar{\mathcal L})$ satisfies $\nabla g, \nabla^2 g \in L^2(\bar\mu)$ and the Hessian bound
   $$
   \mu\bigl(|\nabla^2 g|^2\bigr) \leqslant \mu\bigl((\bar{\mathcal L} g)^2\bigr) + K\,\mu\bigl(|\nabla g|^2\bigr)
   $$
   (obtained by integrating [bochner_identity](manifold.md#manifold::prop::bochner_identity) against $\bar\mu$ using [curvature](base.md#base::as::curvature) and [position_ibp](manifold.md#manifold::prop::position_ibp), then extending from $C_c^\infty(\mathcal X)$ to $\mathrm{Dom}(\bar{\mathcal L})$). Likewise, [position_ibp](manifold.md#manifold::prop::position_ibp) extends by density in the graph norm of $\bar{\mathcal L}$ to all $g_1, g_2 \in \mathrm{Dom}(\bar{\mathcal L})$:

   <a id="decay::eq::extended_position_ibp"></a>`eq::extended_position_ibp`
   $$
   \mu\bigl((-\bar{\mathcal L} g_1)\,g_2\bigr) = \mu(\nabla g_1 \cdot \nabla g_2).
   $$

   By [poincare](base.md#base::as::poincare), $-\bar{\mathcal L}$ has discrete spectrum in $L^2(\bar\mu)$. Since $\mathcal X$ is connected, its kernel consists precisely of the constant functions, so $L^2(\bar\mu)$ admits an orthonormal basis consisting of $1$ and eigenfunctions $\mathfrak b_k \in \mathrm{Dom}(\bar{\mathcal L})$ with $-\bar{\mathcal L}\mathfrak b_k = \omega_k^2 \mathfrak b_k$ and $\omega_k > 0$ ([Eberle_Lorler_2026](references.md#references::ref::Eberle_Lorler_2026)).

   Because $\bar{\mathcal L}$ is a second-order elliptic operator with smooth coefficients, interior elliptic regularity ([Gilbarg_Trudinger_2001](references.md#references::ref::Gilbarg_Trudinger_2001)) implies $\mathfrak b_k \in C^\infty(\mathcal X)$. Applying [extended_position_ibp](#decay::eq::extended_position_ibp) to $g_1 = \mathfrak b_j$ and $g_2 = \mathfrak b_k$ gives $\mu(\nabla\mathfrak b_j \cdot \nabla\mathfrak b_k) = \omega_k^2 \mu(\mathfrak b_j \mathfrak b_k) = \omega_k^2 \mathbf 1_{j = k}$. Since $\mu(\mathfrak b_k) = 0$ and $\mu(\mathfrak b_k^2) = 1$, [poincare](base.md#base::as::poincare) applied to $\mathfrak b_k$ yields $1 \leqslant m^{-1}\mu(|\nabla\mathfrak b_k|^2) = m^{-1}\omega_k^2$, so $\omega_k \geqslant \sqrt m$.

2. **Hessian bound for smooth functions.** Let $g \in C^\infty(\mathcal X)$ with $g, \bar{\mathcal L} g \in L^2(\bar\mu)$. For every $h \in C_c^\infty(\mathcal X)$, choose a cutoff $\chi \in C_c^\infty(\mathcal X)$ equal to $1$ on $\operatorname{supp}(h)$. Applying [position_ibp](manifold.md#manifold::prop::position_ibp) first to $(h, g)$ and then to $(\chi g, h)$ gives $\mu(g\,\bar{\mathcal L} h) = -\mu(\nabla g \cdot \nabla h) = -\mu(\nabla(\chi g) \cdot \nabla h) = \mu(h\,\bar{\mathcal L}(\chi g)) = \mu(h\,\bar{\mathcal L} g)$.

   Thus $g$ lies in the domain of the adjoint of $(\bar{\mathcal L}, C_c^\infty(\mathcal X))$, which coincides with $\mathrm{Dom}(\bar{\mathcal L})$ by essential self-adjointness. Applying the integrated Bochner Hessian bound of [Eberle_Lorler_2026](references.md#references::ref::Eberle_Lorler_2026) directly yields the estimate. $\blacksquare$

---

## 3. Single-Mode Space-Time Divergence Equation

<a id="decay::lem::mode"></a>`lem::mode` << [def::time_sobolev](#decay::def::time_sobolev), [def::decay_rate](#decay::def::decay_rate)

**Lemma (Single-Mode Space-Time Divergence Solution).**
Let $\omega > 0$, let $\beta_\omega$ be the root of [decay_rate](#decay::def::decay_rate), and let $\varepsilon \in (0, \beta_\omega^2)$. Then there exists $T_0 > 0$ such that for every $T \geqslant T_0$ and every $\mathfrak a \in L^2(0,T)$, there exist $\mathfrak h, \mathfrak g \in H_0^1(0,T)$ satisfying
$$
\mathfrak h'(s) + \omega^2 \mathfrak g(s) = \mathfrak a(s) \qquad \text{for almost every } s \in (0,T)
$$
and the energy bound
$$
\omega^2 \|\mathfrak g' - \mathfrak h - \gamma \mathfrak g\|_{L^2(0,T)}^2 + (\omega^4 + K\omega^2)\|\mathfrak g\|_{L^2(0,T)}^2 \leqslant \frac{1}{\beta_\omega^2 - \varepsilon}\|\mathfrak a\|_{L^2(0,T)}^2.
$$

**Proof.**
We first prove a coercivity estimate on $H^2(0,T)$ for sufficiently large $T$, and then construct $(\mathfrak h, \mathfrak g)$ via a variational minimizer.

**Step 1: Coercivity in $H^2(0,T)$.** We claim that there exists $T_0 > 0$ such that for every $T \geqslant T_0$ and every $\mathfrak y \in H^2(0,T)$,

<a id="decay::ineq::mode_coercivity"></a>`ineq::mode_coercivity (?)`
$$
\|\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y\|_{L^2(0,T)}^2 + (\omega^2 + K)\|\mathfrak y'\|_{L^2(0,T)}^2 \geqslant (\beta_\omega^2 - \varepsilon)\,\omega^2(\omega^2 + K)\|\mathfrak y\|_{L^2(0,T)}^2.
$$

Set $c := \omega\beta_\omega(\gamma + \omega\beta_\omega)$ and define the affine weight on $[0,T]$ by

<a id="decay::eq::mode_weight"></a>`eq::mode_weight`
$$
\mathfrak w(s) := \frac{\omega(1 - \beta_\omega^2)}{\beta_\omega}\Bigl(1 - \frac{2s}{T}\Bigr), \qquad s \in [0,T].
$$

Multiplying the defining root equation of $\beta_\omega$<sup>[decay_rate](#decay::def::decay_rate)</sup> by $\omega^2/\beta_\omega^2$ yields
$$
\omega^2 + K + (\gamma + \omega\beta_\omega)^2 = \frac{\omega^2}{\beta_\omega^2}.
$$
From this identity, we compute two key algebraic combinations:

<a id="decay::eq::mode_algebra"></a>`eq::mode_algebra`
$$
\omega^2 + K + \gamma^2 - 2\omega^2 + 2c = \omega^2 + K + (\gamma + \omega\beta_\omega)^2 - 2\omega^2 + \omega^2\beta_\omega^2 = \frac{\omega^2(1 - \beta_\omega^2)^2}{\beta_\omega^2} = \mathfrak w(0)^2,
$$

and, similarly,

<a id="decay::eq::mode_algebra_two"></a>`eq::mode_algebra_two`
$$
\omega^4 - c^2 = \omega^2\Bigl(\omega^2 - \beta_\omega^2(\gamma + \omega\beta_\omega)^2\Bigr) = \omega^2\beta_\omega^2(\omega^2 + K).
$$

Now expand the difference of squares for any $\mathfrak y \in H^2(0,T)$:
$$
\begin{aligned}
& (\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y)^2 + (\omega^2 + K)(\mathfrak y')^2 - (\mathfrak y'' + \mathfrak w\mathfrak y' + c\mathfrak y)^2 \\
& \qquad = 2(\gamma - \mathfrak w)\mathfrak y''\mathfrak y' + 2(\omega^2 - c)\mathfrak y''\mathfrak y + (\omega^2 + K + \gamma^2 - \mathfrak w^2)(\mathfrak y')^2 + 2(\gamma\omega^2 - c\mathfrak w)\mathfrak y'\mathfrak y + (\omega^4 - c^2)\mathfrak y^2.
\end{aligned}
$$
We integrate each cross term over $[0,T]$ by parts using the identities
$$
\begin{aligned}
2(\gamma - \mathfrak w)\mathfrak y''\mathfrak y' &= \bigl((\gamma - \mathfrak w)(\mathfrak y')^2\bigr)' + \mathfrak w'(\mathfrak y')^2, \\
2(\omega^2 - c)\mathfrak y''\mathfrak y &= \bigl(2(\omega^2 - c)\mathfrak y\mathfrak y'\bigr)' - 2(\omega^2 - c)(\mathfrak y')^2, \\
2(\gamma\omega^2 - c\mathfrak w)\mathfrak y'\mathfrak y &= \bigl((\gamma\omega^2 - c\mathfrak w)\mathfrak y^2\bigr)' + c\mathfrak w'\mathfrak y^2.
\end{aligned}
$$
Collecting the bulk $(\mathfrak y')^2$ coefficient via [mode_algebra](#decay::eq::mode_algebra) gives $\omega^2 + K + \gamma^2 - \mathfrak w^2 - 2(\omega^2 - c) + \mathfrak w' = \mathfrak w(0)^2 - \mathfrak w^2 + \mathfrak w'$, and substituting [mode_algebra_two](#decay::eq::mode_algebra_two) for $\omega^4 - c^2$ yields the exact identity

<a id="decay::eq::mode_identity"></a>`eq::mode_identity`
$$
\begin{aligned}
& \|\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y\|_{L^2(0,T)}^2 + (\omega^2 + K)\|\mathfrak y'\|_{L^2(0,T)}^2 - \|\mathfrak y'' + \mathfrak w\mathfrak y' + c\mathfrak y\|_{L^2(0,T)}^2 \\
& \qquad = \int_0^T \bigl(\mathfrak w(0)^2 - \mathfrak w^2 + \mathfrak w'\bigr)(\mathfrak y')^2\,\mathrm{d}s + \int_0^T \bigl(\beta_\omega^2\omega^2(\omega^2 + K) + c\mathfrak w'\bigr)\mathfrak y^2\,\mathrm{d}s \\
& \qquad \quad + \Bigl[2(\omega^2 - c)\mathfrak y\mathfrak y' + (\gamma - \mathfrak w)(\mathfrak y')^2 + (\gamma\omega^2 - c\mathfrak w)\mathfrak y^2\Bigr]_{s=0}^{s=T}.
\end{aligned}
$$

To verify that the boundary bracket in [mode_identity](#decay::eq::mode_identity) is nonnegative, recall from part 1 of [root_monotone](#decay::prop::root_monotone) that $\beta_\omega(\gamma + \omega\beta_\omega) < \omega$. Using [mode_weight](#decay::eq::mode_weight), we have $\mathfrak w(T) = -\mathfrak w(0)$ and
$$
\mathfrak w(0) - \gamma = \frac{\omega - \beta_\omega(\gamma + \omega\beta_\omega)}{\beta_\omega} > 0,
\qquad
\omega^2 - c = \omega\beta_\omega\bigl(\mathfrak w(0) - \gamma\bigr),
$$
as well as
$$
c\mathfrak w(0) - \gamma\omega^2 = \omega\beta_\omega(\gamma + \omega\beta_\omega)\frac{\omega(1 - \beta_\omega^2)}{\beta_\omega} - \gamma\omega^2 = \omega^2\beta_\omega\bigl(\omega - \beta_\omega(\gamma + \omega\beta_\omega)\bigr) = \omega^2\beta_\omega^2\bigl(\mathfrak w(0) - \gamma\bigr).
$$
Substituting $\mathfrak w(T) = -\mathfrak w(0)$ at $s = T$ gives
$$
\begin{aligned}
& 2(\omega^2 - c)\mathfrak y(T)\mathfrak y'(T) + (\gamma + \mathfrak w(0))\mathfrak y'(T)^2 + (\gamma\omega^2 + c\mathfrak w(0))\mathfrak y(T)^2 \\
& \qquad = \bigl(\mathfrak w(0) - \gamma\bigr)\bigl(\mathfrak y'(T) + \omega\beta_\omega\mathfrak y(T)\bigr)^2 + 2\gamma\bigl(\mathfrak y'(T)^2 + \omega^2\mathfrak y(T)^2\bigr),
\end{aligned}
$$
and subtracting the value at $s = 0$ gives
$$
-\Bigl[2(\omega^2 - c)\mathfrak y(0)\mathfrak y'(0) + (\gamma - \mathfrak w(0))\mathfrak y'(0)^2 + (\gamma\omega^2 - c\mathfrak w(0))\mathfrak y(0)^2\Bigr] = \bigl(\mathfrak w(0) - \gamma\bigr)\bigl(\mathfrak y'(0) - \omega\beta_\omega\mathfrak y(0)\bigr)^2.
$$
Hence the entire boundary bracket in [mode_identity](#decay::eq::mode_identity) equals
$$
\bigl(\mathfrak w(0) - \gamma\bigr)\bigl(\mathfrak y'(T) + \omega\beta_\omega\mathfrak y(T)\bigr)^2 + 2\gamma\bigl(\mathfrak y'(T)^2 + \omega^2\mathfrak y(T)^2\bigr) + \bigl(\mathfrak w(0) - \gamma\bigr)\bigl(\mathfrak y'(0) - \omega\beta_\omega\mathfrak y(0)\bigr)^2 \geqslant 0.
$$

Next, since $\mathfrak w(s)^2 \leqslant \mathfrak w(0)^2$ and $\mathfrak w'(s) = -\frac{2\mathfrak w(0)}{T}$ on $[0,T]$, dropping the nonnegative term $\|\mathfrak y'' + \mathfrak w\mathfrak y' + c\mathfrak y\|_{L^2(0,T)}^2$ and the nonnegative boundary bracket in [mode_identity](#decay::eq::mode_identity) yields
$$
\|\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y\|_{L^2(0,T)}^2 + \Bigl(\omega^2 + K + \frac{2\mathfrak w(0)}{T}\Bigr)\|\mathfrak y'\|_{L^2(0,T)}^2
\geqslant \Bigl(\beta_\omega^2\omega^2(\omega^2 + K) - \frac{2c\mathfrak w(0)}{T}\Bigr)\|\mathfrak y\|_{L^2(0,T)}^2.
$$
Multiplying the first term on the left by $1 + \frac{2\mathfrak w(0)}{(\omega^2 + K)T} \geqslant 1$ gives
$$
\Bigl(1 + \frac{2\mathfrak w(0)}{(\omega^2 + K)T}\Bigr)\Bigl(\|\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y\|_{L^2(0,T)}^2 + (\omega^2 + K)\|\mathfrak y'\|_{L^2(0,T)}^2\Bigr) \geqslant \Bigl(\beta_\omega^2\omega^2(\omega^2 + K) - \frac{2c\mathfrak w(0)}{T}\Bigr)\|\mathfrak y\|_{L^2(0,T)}^2.
$$
Because $\mathfrak w(0)$ and $c$ are independent of $T$, dividing by $1 + \frac{2\mathfrak w(0)}{(\omega^2 + K)T}$ shows that the ratio on the right converges to $\beta_\omega^2\omega^2(\omega^2 + K)$ as $T \to \infty$. Therefore there exists $T_0 > 0$ such that [mode_coercivity](#decay::ineq::mode_coercivity) holds for all $T \geqslant T_0$.

**Step 2: Variational construction of $\mathfrak h$ and $\mathfrak g$.** Fix $T \geqslant T_0$ and $\mathfrak a \in L^2(0,T)$. Consider the symmetric bilinear form on $H^2(0,T)$ defined by
$$
B(\mathfrak u, \mathfrak y) := \int_0^T \Bigl((\mathfrak u'' + \gamma\mathfrak u' + \omega^2\mathfrak u)(\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y) + (\omega^2 + K)\mathfrak u'\mathfrak y'\Bigr)\,\mathrm{d}s.
$$
By [mode_coercivity](#decay::ineq::mode_coercivity), $B(\mathfrak y, \mathfrak y)$ controls $\|\mathfrak y\|_{L^2(0,T)}^2$, $\|\mathfrak y'\|_{L^2(0,T)}^2$, and $\|\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y\|_{L^2(0,T)}^2$, hence also $\|\mathfrak y''\|_{L^2(0,T)}^2$ by the triangle inequality. Thus $B(\cdot, \cdot)$ defines an equivalent inner product on the Hilbert space $H^2(0,T)$.

By the Riesz representation theorem (equivalently, minimizing the strictly convex quadratic functional $\frac{1}{2}B(\mathfrak y, \mathfrak y) - (\omega^2 + K)\int_0^T \mathfrak a\mathfrak y\,\mathrm{d}s$), there exists a unique $\mathfrak u \in H^2(0,T)$ such that for every $\mathfrak y \in H^2(0,T)$,

<a id="decay::eq::mode_minimizer"></a>`eq::mode_minimizer`
$$
\int_0^T \Bigl((\mathfrak u'' + \gamma\mathfrak u' + \omega^2\mathfrak u)(\mathfrak y'' + \gamma\mathfrak y' + \omega^2\mathfrak y) + (\omega^2 + K)\mathfrak u'\mathfrak y'\Bigr)\,\mathrm{d}s = (\omega^2 + K)\int_0^T \mathfrak a\mathfrak y\,\mathrm{d}s.
$$

Define $\mathfrak g \in L^2(0,T)$ and $\mathfrak h \in H^1(0,T)$ by
$$
\mathfrak g(s) := \frac{\mathfrak u''(s) + \gamma\mathfrak u'(s) + \omega^2\mathfrak u(s)}{\omega^2 + K},
\qquad
\mathfrak h(s) := \int_0^s \bigl(\mathfrak a(r) - \omega^2\mathfrak g(r)\bigr)\,\mathrm{d}r.
$$
By construction, $\mathfrak h(0) = 0$ and $\mathfrak h'(s) + \omega^2\mathfrak g(s) = \mathfrak a(s)$ for almost every $s \in (0,T)$. Dividing [mode_minimizer](#decay::eq::mode_minimizer) by $\omega^2 + K$ and rearranging the $\omega^2\mathfrak g\mathfrak y$ term to the right-hand side gives
$$
\int_0^T \bigl(\mathfrak g\mathfrak y'' + (\gamma\mathfrak g + \mathfrak u')\mathfrak y'\bigr)\,\mathrm{d}s = \int_0^T (\mathfrak a - \omega^2\mathfrak g)\mathfrak y\,\mathrm{d}s = \int_0^T \mathfrak h'\mathfrak y\,\mathrm{d}s.
$$
Integrating $\int_0^T \mathfrak h'\mathfrak y\,\mathrm{d}s = \mathfrak h(T)\mathfrak y(T) - \int_0^T \mathfrak h\mathfrak y'\,\mathrm{d}s$ by parts (using $\mathfrak h(0) = 0$) turns [mode_minimizer](#decay::eq::mode_minimizer) into

<a id="decay::eq::mode_weak"></a>`eq::mode_weak`
$$
\int_0^T \bigl(\mathfrak g\mathfrak y'' + (\gamma\mathfrak g + \mathfrak h + \mathfrak u')\mathfrak y'\bigr)\,\mathrm{d}s = \mathfrak h(T)\mathfrak y(T), \qquad \forall \mathfrak y \in H^2(0,T).
$$

Testing [mode_weak](#decay::eq::mode_weak) with the constant function $\mathfrak y \equiv 1$ gives $\mathfrak h(T) = 0$, so $\mathfrak h \in H_0^1(0,T)$. With $\mathfrak h(T) = 0$, setting $\mathfrak z := \mathfrak y'$ lets $\mathfrak z$ range over all of $H^1(0,T)$, and [mode_weak](#decay::eq::mode_weak) becomes
$$
\int_0^T \mathfrak g\,\mathfrak z'\,\mathrm{d}s = -\int_0^T (\gamma\mathfrak g + \mathfrak h + \mathfrak u')\mathfrak z\,\mathrm{d}s, \qquad \forall \mathfrak z \in H^1(0,T).
$$
Restricting first to $\mathfrak z \in C_c^\infty(0,T)$ shows that $\mathfrak g$ has weak derivative $\mathfrak g' = \gamma\mathfrak g + \mathfrak h + \mathfrak u' \in L^2(0,T)$, so $\mathfrak g \in H^1(0,T)$. Integrating the left-hand side by parts for general $\mathfrak z \in H^1(0,T)$ then gives $\mathfrak g(T)\mathfrak z(T) - \mathfrak g(0)\mathfrak z(0) = 0$ for all $\mathfrak z \in H^1(0,T)$, forcing $\mathfrak g(0) = \mathfrak g(T) = 0$, hence $\mathfrak g \in H_0^1(0,T)$ with $\mathfrak g' - \mathfrak h - \gamma\mathfrak g = \mathfrak u'$.

Finally, substituting $\mathfrak y = \mathfrak u$ in [mode_minimizer](#decay::eq::mode_minimizer), multiplying by $\frac{\omega^2}{\omega^2 + K}$, and expressing the left-hand side in terms of $\mathfrak g$ and $\mathfrak u' = \mathfrak g' - \mathfrak h - \gamma\mathfrak g$ gives
$$
\begin{aligned}
& \omega^2\|\mathfrak g' - \mathfrak h - \gamma\mathfrak g\|_{L^2(0,T)}^2 + (\omega^4 + K\omega^2)\|\mathfrak g\|_{L^2(0,T)}^2 \\
& \qquad = \frac{\omega^2}{\omega^2 + K}\Bigl(\|\mathfrak u'' + \gamma\mathfrak u' + \omega^2\mathfrak u\|_{L^2(0,T)}^2 + (\omega^2 + K)\|\mathfrak u'\|_{L^2(0,T)}^2\Bigr) = \omega^2 \int_0^T \mathfrak a\mathfrak u\,\mathrm{d}s.
\end{aligned}
$$
Applying Cauchy–Schwarz on the right and bounding $\|\mathfrak u\|_{L^2(0,T)}$ via [mode_coercivity](#decay::ineq::mode_coercivity) gives
$$
\begin{aligned}
\omega^2\int_0^T \mathfrak a\mathfrak u\,\mathrm{d}s
& \leqslant \omega^2\|\mathfrak a\|_{L^2(0,T)}\|\mathfrak u\|_{L^2(0,T)} \\
& \leqslant \frac{\|\mathfrak a\|_{L^2(0,T)}}{(\beta_\omega^2 - \varepsilon)^{1/2}}\Bigl(\omega^2\|\mathfrak g' - \mathfrak h - \gamma\mathfrak g\|_{L^2(0,T)}^2 + (\omega^4 + K\omega^2)\|\mathfrak g\|_{L^2(0,T)}^2\Bigr)^{1/2}.
\end{aligned}
$$
Squaring and canceling the nonnegative energy factor yields the desired bound. $\blacksquare$

---

## 4. Time-Window Integral and Explicit $L^2(\mu)$ Decay

<a id="decay::lem::window"></a>`lem::window` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [def::decay_rate](#decay::def::decay_rate)

**Lemma (Time Integral of the Squared Semigroup Norm).**
Every $\psi \in \mathrm{Dom}(\mathcal L)$ with $\mu(\psi) = 0$ satisfies
$$
\int_0^\infty \mu\bigl((e^{s\mathcal L}\psi)^2\bigr)\,\mathrm{d}s \leqslant \frac{\mu(\psi^2)}{2\lambda}.
$$

**Proof.**
Fix $\psi \in \mathrm{Dom}(\mathcal L)$ with $\mu(\psi) = 0$. For every $s \geqslant 0$, we have $e^{s\mathcal L}\psi \in \mathrm{Dom}(\mathcal L)$, $\mu(e^{s\mathcal L}\psi) = 0$ by invariance of $\mu$<sup>[well_posedness](dynamics.md#dynamics::lem::well_posedness)</sup>, and

<a id="decay::eq::semigroup_pde"></a>`eq::semigroup_pde`
$$
\partial_s(e^{s\mathcal L}\psi) = \mathcal L(e^{s\mathcal L}\psi) \qquad \text{in } L^2(\mu).
$$

Differentiating $s \mapsto \mu((e^{s\mathcal L}\psi)^2)$ via [semigroup_pde](#decay::eq::semigroup_pde) and applying part 2 of [domain](dynamics.md#dynamics::lem::domain) gives

<a id="decay::eq::energy_derivative"></a>`eq::energy_derivative`
$$
\frac{\mathrm{d}}{\mathrm{d}s}\,\mu\bigl((e^{s\mathcal L}\psi)^2\bigr) = 2\mu\bigl(e^{s\mathcal L}\psi\,\mathcal L(e^{s\mathcal L}\psi)\bigr) = -2\gamma\,\mu\bigl(|\nabla_v(e^{s\mathcal L}\psi)|^2\bigr).
$$

Integrating [energy_derivative](#decay::eq::energy_derivative) over $[0,T]$ gives, for every $T > 0$,

<a id="decay::ineq::dissipation_integral"></a>`ineq::dissipation_integral`
$$
2\gamma\int_0^T \mu\bigl(|\nabla_v(e^{s\mathcal L}\psi)|^2\bigr)\,\mathrm{d}s = \mu(\psi^2) - \mu\bigl((e^{T\mathcal L}\psi)^2\bigr) \leqslant \mu(\psi^2).
$$

Let $\{\mathfrak b_k\}_{k \geqslant 1}$ and $\{\omega_k\}_{k \geqslant 1}$ be the orthonormal eigenbasis and frequencies of part 1 of [eigenfunctions](#decay::lem::eigenfunctions), and define the Fourier coefficients

<a id="decay::eq::coefficients"></a>`eq::coefficients`
$$
\mathfrak a_k(s) := \mu(\mathfrak b_k\,e^{s\mathcal L}\psi), \qquad k \geqslant 1,\quad s \geqslant 0.
$$

By part 1 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting), $\mu(\langle e^{s\mathcal L}\psi\rangle) = \mu(e^{s\mathcal L}\psi) = 0$ and $\mu(\mathfrak b_k \langle e^{s\mathcal L}\psi\rangle) = \mathfrak a_k(s)$, so Parseval's identity in $L^2(\bar\mu)$ yields $\mu(\langle e^{s\mathcal L}\psi\rangle^2) = \sum_{k=1}^\infty \mathfrak a_k(s)^2$. Combining part 2 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting) with part 3 of [domain](dynamics.md#dynamics::lem::domain) gives

<a id="decay::ineq::split"></a>`ineq::split`
$$
\mu\bigl((e^{s\mathcal L}\psi)^2\bigr) = \mu\bigl(\langle e^{s\mathcal L}\psi\rangle^2\bigr) + \mu\bigl((e^{s\mathcal L}\psi - \langle e^{s\mathcal L}\psi\rangle)^2\bigr) \leqslant \sum_{k=1}^\infty \mathfrak a_k(s)^2 + \mu\bigl(|\nabla_v(e^{s\mathcal L}\psi)|^2\bigr).
$$

Fix an integer $n \geqslant 1$ and $\varepsilon \in (0, \beta(\gamma, m, K)^2)$. Since $\omega_k \geqslant \sqrt m$ for every $k$, part 2 of [root_monotone](#decay::prop::root_monotone) ensures $\varepsilon < \beta_{\omega_k}^2$ for all $k = 1, \dots, n$. Applying [mode](#decay::lem::mode) to each $\omega_k$ ($k = 1, \dots, n$) and taking the maximum of the resulting thresholds yields a common $T_0 > 0$ such that for every $T \geqslant T_0$ and each $k \in \{1, \dots, n\}$, there exist $\mathfrak h_k, \mathfrak g_k \in H_0^1(0,T)$ satisfying $\mathfrak h_k' + \omega_k^2 \mathfrak g_k = \mathfrak a_k$ a.e. on $(0,T)$ and

<a id="decay::ineq::mode_k"></a>`ineq::mode_k`
$$
\omega_k^2\|\mathfrak g_k' - \mathfrak h_k - \gamma\mathfrak g_k\|_{L^2(0,T)}^2 + (\omega_k^4 + K\omega_k^2)\|\mathfrak g_k\|_{L^2(0,T)}^2 \leqslant \frac{1}{\beta_{\omega_k}^2 - \varepsilon}\|\mathfrak a_k\|_{L^2(0,T)}^2.
$$

Fix $T \geqslant T_0$ and form the finite Galerkin test functions
$$
\mathfrak h(s,x) := \sum_{k=1}^n \mathfrak h_k(s)\mathfrak b_k(x), \qquad \mathfrak g(s,x) := \sum_{k=1}^n \mathfrak g_k(s)\mathfrak b_k(x).
$$
Using $-\bar{\mathcal L}\mathfrak b_k = \omega_k^2\mathfrak b_k$ from part 1 of [eigenfunctions](#decay::lem::eigenfunctions) and $\mathfrak h_k' + \omega_k^2\mathfrak g_k = \mathfrak a_k$, we obtain the space-time divergence equation
$$
\partial_s\mathfrak h - \bar{\mathcal L}\mathfrak g = \sum_{k=1}^n (\mathfrak h_k'(s) + \omega_k^2\mathfrak g_k(s))\mathfrak b_k = \sum_{k=1}^n \mathfrak a_k(s)\mathfrak b_k.
$$
By [phase_gradients](manifold.md#manifold::def::phase_gradients) and [generator](base.md#base::def::generator), $\nabla_x(v \cdot \nabla\mathfrak g) = \nabla^2\mathfrak g\,v$ and $\nabla_v(v \cdot \nabla\mathfrak g) = \nabla\mathfrak g$, so
$$
\mathcal A(\mathfrak h + v \cdot \nabla\mathfrak g) = v \cdot \nabla\mathfrak h + v \cdot \nabla^2\mathfrak g\,v - \nabla U \cdot \nabla\mathfrak g.
$$
Introduce the vector field

<a id="decay::eq::window_field"></a>`eq::window_field`
$$
W := \partial_s\nabla\mathfrak g - \nabla\mathfrak h - \nabla^2\mathfrak g\,v.
$$

Since $\nabla_v \cdot (\nabla^2\mathfrak g\,v) = \operatorname{tr}(\nabla^2\mathfrak g) = \Delta\mathfrak g$ and $\nabla_v \cdot (\partial_s\nabla\mathfrak g - \nabla\mathfrak h) = 0$, the Gaussian adjoint divergence<sup>[phase_gradients](manifold.md#manifold::def::phase_gradients)</sup> of $W$ is
$$
\nabla_v^* \cdot W = -\nabla_v \cdot W + v \cdot W = \Delta\mathfrak g + v \cdot (\partial_s\nabla\mathfrak g - \nabla\mathfrak h) - v \cdot \nabla^2\mathfrak g\,v.
$$
Adding this to $\partial_s\mathfrak h - \bar{\mathcal L}\mathfrak g = \sum_{k=1}^n \mathfrak a_k\mathfrak b_k$ and recalling $\bar{\mathcal L}\mathfrak g = \Delta\mathfrak g - \nabla U \cdot \nabla\mathfrak g$ gives

<a id="decay::eq::test_identity"></a>`eq::test_identity`
$$
(\partial_s - \mathcal A)(\mathfrak h + v \cdot \nabla\mathfrak g) = \sum_{k=1}^n \mathfrak a_k(s)\mathfrak b_k + \nabla_v^* \cdot W.
$$

Because each $\mathfrak b_k \in C^\infty(\mathcal X)$ has $\mathfrak b_k, \nabla\mathfrak b_k, \nabla^2\mathfrak b_k, \bar{\mathcal L}\mathfrak b_k \in L^2(\bar\mu)$ by [eigenfunctions](#decay::lem::eigenfunctions), and because the Gaussian velocity $v$ has finite moments of all orders under $\mu$, for almost every $s \in (0,T)$ the test function $\mathfrak h + v \cdot \nabla\mathfrak g \in C^\infty(T\mathcal X)$ satisfies the integrability assumptions of part 4 of [domain](dynamics.md#dynamics::lem::domain) and the field $W$ satisfies those of part 1 of [domain](dynamics.md#dynamics::lem::domain).

Multiply [test_identity](#decay::eq::test_identity) by $e^{s\mathcal L}\psi$ and integrate over $T\mathcal X \times [0,T]$. Since $\mathfrak h_k(0) = \mathfrak h_k(T) = 0$ and $\mathfrak g_k(0) = \mathfrak g_k(T) = 0$, integrating by parts in $s$ and applying [semigroup_pde](#decay::eq::semigroup_pde) followed by part 4 of [domain](dynamics.md#dynamics::lem::domain) with $\varrho = e^{s\mathcal L}\psi$ gives
$$
\begin{aligned}
& \int_0^T \mu\bigl(e^{s\mathcal L}\psi\,(\partial_s - \mathcal A)(\mathfrak h + v \cdot \nabla\mathfrak g)\bigr)\,\mathrm{d}s \\
& \qquad = \int_0^T \Bigl(\mu\bigl((-\mathcal L(e^{s\mathcal L}\psi))(\mathfrak h + v \cdot \nabla\mathfrak g)\bigr) - \mu\bigl(e^{s\mathcal L}\psi\,\mathcal A(\mathfrak h + v \cdot \nabla\mathfrak g)\bigr)\Bigr)\,\mathrm{d}s \\
& \qquad = \gamma\int_0^T \mu\bigl(\nabla_v(e^{s\mathcal L}\psi) \cdot \nabla\mathfrak g\bigr)\,\mathrm{d}s.
\end{aligned}
$$
On the right-hand side of [test_identity](#decay::eq::test_identity), [coefficients](#decay::eq::coefficients) and part 1 of [domain](dynamics.md#dynamics::lem::domain) yield
$$
\int_0^T \mu\Bigl(e^{s\mathcal L}\psi\,\Bigl(\sum_{k=1}^n \mathfrak a_k(s)\mathfrak b_k + \nabla_v^* \cdot W\Bigr)\Bigr)\,\mathrm{d}s = \sum_{k=1}^n \|\mathfrak a_k\|_{L^2(0,T)}^2 + \int_0^T \mu\bigl(\nabla_v(e^{s\mathcal L}\psi) \cdot W\bigr)\,\mathrm{d}s.
$$
Equating the two sides gives the duality identity

<a id="decay::eq::window_duality"></a>`eq::window_duality`
$$
\sum_{k=1}^n \|\mathfrak a_k\|_{L^2(0,T)}^2 = \int_0^T \mu\bigl(\nabla_v(e^{s\mathcal L}\psi) \cdot (\gamma\nabla\mathfrak g - W)\bigr)\,\mathrm{d}s.
$$

From [window_field](#decay::eq::window_field), $\gamma\nabla\mathfrak g - W = \nabla^2\mathfrak g\,v - (\partial_s\nabla\mathfrak g - \nabla\mathfrak h - \gamma\nabla\mathfrak g)$. Applying part 3 of [velocity_splitting](manifold.md#manifold::prop::velocity_splitting) pointwise in $x$ and integrating against $\bar\mu$, then applying part 2 of [eigenfunctions](#decay::lem::eigenfunctions) to $g = \mathfrak g(s, \cdot)$, yields
$$
\begin{aligned}
\mu\bigl(|\gamma\nabla\mathfrak g - W|^2\bigr)
&= \mu\bigl(|\partial_s\nabla\mathfrak g - \nabla\mathfrak h - \gamma\nabla\mathfrak g|^2\bigr) + \mu\bigl(|\nabla^2\mathfrak g|^2\bigr) \\
&\leqslant \mu\bigl(|\partial_s\nabla\mathfrak g - \nabla\mathfrak h - \gamma\nabla\mathfrak g|^2\bigr) + \mu\bigl((\bar{\mathcal L}\mathfrak g)^2\bigr) + K\,\mu\bigl(|\nabla\mathfrak g|^2\bigr).
\end{aligned}
$$
By the orthogonality relations of part 1 of [eigenfunctions](#decay::lem::eigenfunctions), integrating over $s \in [0,T]$ and applying [mode_k](#decay::ineq::mode_k) together with part 2 of [root_monotone](#decay::prop::root_monotone) yields

<a id="decay::ineq::field_norm"></a>`ineq::field_norm`
$$
\begin{aligned}
\int_0^T \mu\bigl(|\gamma\nabla\mathfrak g - W|^2\bigr)\,\mathrm{d}s
& \leqslant \sum_{k=1}^n \Bigl(\omega_k^2\|\mathfrak g_k' - \mathfrak h_k - \gamma\mathfrak g_k\|_{L^2(0,T)}^2 + (\omega_k^4 + K\omega_k^2)\|\mathfrak g_k\|_{L^2(0,T)}^2\Bigr) \\
& \leqslant \frac{1}{\beta(\gamma, m, K)^2 - \varepsilon}\sum_{k=1}^n \|\mathfrak a_k\|_{L^2(0,T)}^2.
\end{aligned}
$$

Applying Cauchy–Schwarz to [window_duality](#decay::eq::window_duality), inserting [field_norm](#decay::ineq::field_norm), canceling $(\sum_{k=1}^n \|\mathfrak a_k\|_{L^2(0,T)}^2)^{1/2}$, and then applying [dissipation_integral](#decay::ineq::dissipation_integral) gives
$$
\sum_{k=1}^n \int_0^T \mathfrak a_k(s)^2\,\mathrm{d}s \leqslant \frac{1}{\beta(\gamma, m, K)^2 - \varepsilon}\int_0^T \mu\bigl(|\nabla_v(e^{s\mathcal L}\psi)|^2\bigr)\,\mathrm{d}s \leqslant \frac{\mu(\psi^2)}{2\gamma\bigl(\beta(\gamma, m, K)^2 - \varepsilon\bigr)}.
$$
Taking $T \to \infty$ (by monotone convergence), then $\varepsilon \downarrow 0$, and finally $n \to \infty$ (by monotone convergence) yields
$$
\int_0^\infty \sum_{k=1}^\infty \mathfrak a_k(s)^2\,\mathrm{d}s \leqslant \frac{\mu(\psi^2)}{2\gamma\,\beta(\gamma, m, K)^2}.
$$
Integrating [split](#decay::ineq::split) over $s \in [0,\infty)$ and combining with [dissipation_integral](#decay::ineq::dissipation_integral) and the definition of $\lambda$<sup>[decay_rate](#decay::def::decay_rate)</sup> gives
$$
\int_0^\infty \mu\bigl((e^{s\mathcal L}\psi)^2\bigr)\,\mathrm{d}s \leqslant \Bigl(\frac{1}{\beta(\gamma, m, K)^2} + 1\Bigr)\frac{\mu(\psi^2)}{2\gamma} = \frac{\mu(\psi^2)}{2\lambda}. \qquad \blacksquare
$$

---

<a id="decay::thm::decay"></a>`thm::decay` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [def::decay_rate](#decay::def::decay_rate)

**Theorem (Hypocoercive $L^2(\mu)$ Decay of the Semigroup).**
Let $\gamma > 0$, and let $\beta = \beta(\gamma, m, K)$ and $\lambda = \frac{\gamma\beta^2}{1 + \beta^2}$ be as in [decay_rate](#decay::def::decay_rate). Then:

1. Every $\psi \in L^2(\mu)$ with $\mu(\psi) = 0$ and every $t \geqslant 0$ satisfy
   $$
   \mu\bigl((e^{t\mathcal L}\psi)^2\bigr) \leqslant e^{1 - 2\lambda t}\,\mu(\psi^2),
   \qquad \text{equivalently} \qquad
   \|e^{t\mathcal L}\psi\|_{L^2(\mu)} \leqslant e^{\frac{1}{2} - \lambda t}\|\psi\|_{L^2(\mu)}.
   $$
2. The rate $\lambda$ satisfies the explicit lower bound
   $$
   \lambda \geqslant \frac{m\gamma}{\gamma^2 + 2\sqrt{\frac{\sqrt 5 - 1}{2}}\,\gamma\sqrt m + \frac{3 + \sqrt 5}{2}\,m + K}.
   $$

**Proof.**

1. **Exponential decay in $L^2(\mu)$.** First let $\psi \in \mathrm{Dom}(\mathcal L)$ with $\mu(\psi) = 0$, and define $I(t) := \int_t^\infty \mu((e^{s\mathcal L}\psi)^2)\,\mathrm{d}s$ for $t \geqslant 0$. By [window](#decay::lem::window) applied to $e^{t\mathcal L}\psi \in \mathrm{Dom}(\mathcal L)$ (which also has mean zero),
   $$
   I'(t) = -\mu\bigl((e^{t\mathcal L}\psi)^2\bigr) \leqslant -2\lambda \int_t^\infty \mu\bigl((e^{s\mathcal L}\psi)^2\bigr)\,\mathrm{d}s = -2\lambda I(t).
   $$
   By Grönwall's inequality and [window](#decay::lem::window) at $t = 0$,

   <a id="decay::ineq::window_decay"></a>`ineq::window_decay`
   $$
   \int_t^\infty \mu\bigl((e^{s\mathcal L}\psi)^2\bigr)\,\mathrm{d}s \leqslant e^{-2\lambda t} I(0) \leqslant \frac{e^{-2\lambda t}}{2\lambda}\,\mu(\psi^2), \qquad \forall t \geqslant 0.
   $$

   Since $s \mapsto \mu((e^{s\mathcal L}\psi)^2)$ is nonincreasing by part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness) (and part 2 of [domain](dynamics.md#dynamics::lem::domain)), for every $t \geqslant \frac{1}{2\lambda}$, applying [window_decay](#decay::ineq::window_decay) at time $t - \frac{1}{2\lambda}$ gives
   $$
   \mu\bigl((e^{t\mathcal L}\psi)^2\bigr) \leqslant 2\lambda \int_{t - \frac{1}{2\lambda}}^t \mu\bigl((e^{s\mathcal L}\psi)^2\bigr)\,\mathrm{d}s \leqslant 2\lambda \cdot \frac{e^{-2\lambda(t - \frac{1}{2\lambda})}}{2\lambda}\,\mu(\psi^2) = e^{1 - 2\lambda t}\,\mu(\psi^2).
   $$
   For $0 \leqslant t < \frac{1}{2\lambda}$, we have $e^{1 - 2\lambda t} \geqslant 1$, so the estimate holds trivially by $L^2(\mu)$-contractivity from part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness). Since $\mathrm{Dom}(\mathcal L)$ is dense in $L^2(\mu)$ and subtracting $\mu(\cdot)$ is a continuous projection onto mean-zero functions, the bound extends to every $\psi \in L^2(\mu)$ with $\mu(\psi) = 0$.

2. **Explicit lower bound on $\lambda$.** Rearranging the defining equation of $\beta$<sup>[decay_rate](#decay::def::decay_rate)</sup> gives
   $$
   \frac{m}{\beta^2} = m + K + (\gamma + \sqrt m\,\beta)^2.
   $$
   Substituting this into $\lambda = \frac{\gamma}{1 + \beta^{-2}}$ yields
   $$
   \lambda = \frac{m\gamma}{m + \frac{m}{\beta^2}} = \frac{m\gamma}{(\gamma + \sqrt m\,\beta)^2 + 2m + K} = \frac{m\gamma}{\gamma^2 + 2\beta\gamma\sqrt m + (2 + \beta^2)m + K}.
   $$
   By part 1 of [root_monotone](#decay::prop::root_monotone), $\beta^2 \leqslant \frac{\sqrt 5 - 1}{2}$, so $\beta \leqslant \sqrt{\frac{\sqrt 5 - 1}{2}}$ and $2 + \beta^2 \leqslant \frac{3 + \sqrt 5}{2}$, yielding the stated lower bound. $\blacksquare$

---

<a id="decay::cor::mixing_upper"></a>`cor::mixing_upper` << [dynamics::def::mixing_time](dynamics.md#dynamics::def::mixing_time), [def::decay_rate](#decay::def::decay_rate)

**Corollary (Explicit Upper Bound on the Mixing Time).**
For every $\gamma > 0$, the $L^2(\mu)$ mixing time satisfies
$$
t_{\mathrm{mix}}(\gamma) \leqslant \frac{3}{2\lambda} \leqslant \frac{3\Bigl(\gamma^2 + 2\sqrt{\frac{\sqrt 5 - 1}{2}}\,\gamma\sqrt m + \frac{3 + \sqrt 5}{2}\,m + K\Bigr)}{2m\gamma}.
$$

**Proof.**
At $t = \frac{3}{2\lambda}$, part 1 of [decay](#decay::thm::decay) gives $\|e^{t\mathcal L}\psi\|_{L^2(\mu)} \leqslant e^{1/2 - 3/2}\|\psi\|_{L^2(\mu)} = e^{-1}\|\psi\|_{L^2(\mu)}$ for every $\psi \in L^2(\mu)$ with $\mu(\psi) = 0$. Hence $t_{\mathrm{mix}}(\gamma) \leqslant \frac{3}{2\lambda}$ by [mixing_time](dynamics.md#dynamics::def::mixing_time), and part 2 of [decay](#decay::thm::decay) yields the second inequality. $\blacksquare$

---

## 5. Semigroup Decay in $L^{4/3}(\mu)$ and $L^4(\mu)$

<a id="decay::lem::lp_decay"></a>`lem::lp_decay` << [manifold::def::boltzmann_measure](manifold.md#manifold::def::boltzmann_measure), [dynamics::def::uld](dynamics.md#dynamics::def::uld), [def::decay_rate](#decay::def::decay_rate)

**Lemma (Interpolated Semigroup Decay in $L^{4/3}(\mu)$ and $L^4(\mu)$).**
With the rate $\lambda$ of [decay_rate](#decay::def::decay_rate):

1. Every $\psi \in L^2(\mu)$ and every $t \geqslant 0$ satisfy
   $$
   \|e^{t\mathcal L}\psi - \mu(\psi)\|_{L^2(\mu)} \leqslant \min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)\|\psi\|_{L^2(\mu)}.
   $$
2. For $p = \frac{4}{3}$ and $p = 4$, every $\psi \in L^p(\mu)$ and every $t \geqslant 0$ satisfy
   $$
   \|e^{t\mathcal L}\psi - \mu(\psi)\|_{L^p(\mu)} \leqslant \sqrt 2\,\min\bigl(1, e^{\frac{1}{4} - \frac{\lambda t}{2}}\bigr)\|\psi\|_{L^p(\mu)}.
   $$

**Proof.**

1. **$L^2(\mu)$ decay with centering.** Let $\psi \in L^2(\mu)$. Because $\psi - \mu(\psi)$ has mean zero and $\|\psi - \mu(\psi)\|_{L^2(\mu)} \leqslant \|\psi\|_{L^2(\mu)}$ by orthogonality to constants, both $L^2(\mu)$-contractivity from part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness) and part 1 of [decay](#decay::thm::decay) applied to $\psi - \mu(\psi)$ give
   $$
   \|e^{t\mathcal L}\psi - \mu(\psi)\|_{L^2(\mu)} = \|e^{t\mathcal L}(\psi - \mu(\psi))\|_{L^2(\mu)} \leqslant \min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)\|\psi - \mu(\psi)\|_{L^2(\mu)} \leqslant \min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)\|\psi\|_{L^2(\mu)}.
   $$

2. **$L^{4/3}(\mu)$ and $L^4(\mu)$ interpolation.** Consider the linear operator $T_t\psi := e^{t\mathcal L}\psi - \mu(\psi)$. By part 2 of [well_posedness](dynamics.md#dynamics::lem::well_posedness) and $|\mu(\psi)| \leqslant \|\psi\|_{L^1(\mu)}$, $T_t$ satisfies $\|T_t\psi\|_{L^1(\mu)} \leqslant \|e^{t\mathcal L}\psi\|_{L^1(\mu)} + |\mu(\psi)| \leqslant 2\|\psi\|_{L^1(\mu)}$. Since $(e^{t\mathcal L}\psi)(z) = \mathbb E^z[\psi(Z_t)]$, we also have $\sup |e^{t\mathcal L}\psi| \leqslant \sup |\psi|$ for every bounded measurable $\psi$, and hence $\|T_t\psi\|_{L^\infty(\mu)} \leqslant 2\|\psi\|_{L^\infty(\mu)}$.

   Because $T_t$ is a real Markov-centered linear operator, its complexification on complex-valued $L^p(\mu)$ preserves the same $L^1(\mu)$, $L^2(\mu)$, and $L^\infty(\mu)$ operator-norm bounds (by splitting into real and imaginary parts on $L^2(\mu)$ and using $|e^{t\mathcal L}\psi| \leqslant e^{t\mathcal L}|\psi|$ on $L^1(\mu)$ and $L^\infty(\mu)$).

   Applying the Riesz–Thorin interpolation theorem ([Bergh_Lofstrom_1976](references.md#references::ref::Bergh_Lofstrom_1976)) with equal interpolation weights $\theta = \frac{1}{2}$ between $L^1(\mu)$ and $L^2(\mu)$ (where $\frac{1}{p} = \frac{1/2}{1} + \frac{1/2}{2} = \frac{3}{4}$, so $p = \frac{4}{3}$) and between $L^2(\mu)$ and $L^\infty(\mu)$ (where $\frac{1}{p} = \frac{1/2}{2} + \frac{1/2}{\infty} = \frac{1}{4}$, so $p = 4$), and using part 1 on $L^2(\mu)$, gives
   $$
   \|T_t\psi\|_{L^p(\mu)} \leqslant 2^{1/2}\,\min\bigl(1, e^{\frac{1}{2} - \lambda t}\bigr)^{1/2}\|\psi\|_{L^p(\mu)} = \sqrt 2\,\min\bigl(1, e^{\frac{1}{4} - \frac{\lambda t}{2}}\bigr)\|\psi\|_{L^p(\mu)}
   $$
   for both $p = \frac{4}{3}$ and $p = 4$. $\blacksquare$
