// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Do the linearisation, adjoint and backends agree? <operators>

Modern water-wave solvers rarely stop at advancing one scalar grid on a single processor core. They run across multiple threads or graphics cards, provide linearised and adjoint actions for stability and inversion, and supply higher-order Taylor jets for path following and bifurcation analysis. Four focused comparisons test those properties directly on ordinary functions and arrays, without requiring any external library.

== Do different threads and devices give the same wave? <parity>

Floating-point addition is not associative, as stressed by #cite(<Higham2002>,form:"prose",supplement:[pp. 40–41]). Splitting one sum over several threads or moving a kernel from a processor to a graphics card changes the grouping of operations and can shift the last bits, a central obstacle to parallel numerical reproducibility analysed by #cite(<Ahrens2020>,form:"prose",supplement:[pp. 1–3]), or expose a genuine indexing bug on one device. The function #name("check_parity") compares either two field observations (such as host and device outputs) or a sweep of two or more execution configurations (such as thread counts or domain partitions). Every non-`Array` array, including a graphics-card buffer, is copied to host memory in bulk via `collect` before elementwise inspection, so scalar indexing never runs on an accelerator.

Denote the host-materialised fields of configurations $1, …, m$ ($m ⩾ 2$) by $Y_1, …, Y_m$, all finite and sharing the same layout. Unless `same_type = false` is requested for an intentional mixed-precision check, all configurations must also share the same scalar element type. In numeric mode (`bitwise = false`) the comparison measures the largest discrepancy from the first configuration,
$ V = max_(2 ⩽ j ⩽ m) norm(Y_j - Y_1)_∞, $ <parity-norm>
against the budget $ε = "atol" ⩾ 0$. In bitwise mode (`bitwise = true`, requiring $ε = 0$) it counts configurations that fail exact equality under `isequal`,
$ V_"bit" = sum_(j=2)^m bb(1)_(¬ "isequal"(Y_j, Y_1)), $
which distinguishes signed zeros $+0.0$ and $-0.0$ as well as any single-bit rounding drift.

#proposition[If #name("check_parity") passes in numeric mode with budget $ε ⩾ 0$, then every pair of tested configurations $(i, j)$ satisfies $norm(Y_i - Y_j)_∞ ⩽ 2 ε$. Moreover, if the first configuration misses an exact wave $X$ by at most $ε_1$, then every tested configuration misses $X$ by at most $ε_1 + ε$.]
#proof[Because the comparison passed, every index $j in {2, …, m}$ satisfies $norm(Y_j - Y_1)_∞ ⩽ ε$, and the same inequality holds trivially for $j = 1$ since $norm(Y_1 - Y_1)_∞ = 0 ⩽ ε$. For any pair $(i, j)$ in ${1, …, m}$, subtract and add $Y_1$ inside the norm and apply the triangle inequality to obtain
$ norm(Y_i - Y_j)_∞ = norm((Y_i - Y_1) - (Y_j - Y_1))_∞ ⩽ norm(Y_i - Y_1)_∞ + norm(Y_j - Y_1)_∞ ⩽ ε + ε = 2 ε. $
For the second claim, subtract and add $Y_1$ inside $norm(Y_j - X)_∞$ and apply the triangle inequality again:
$ norm(Y_j - X)_∞ = norm((Y_j - Y_1) + (Y_1 - X))_∞ ⩽ norm(Y_j - Y_1)_∞ + norm(Y_1 - X)_∞ ⩽ ε + ε_1. $
This completes both bounds.]

#example("parity")

Summing `1.0`, one hundred copies of $10^(-16)$, and `-1.0` in order drops the small increments against `1.0` in double precision, whereas splitting the array into four chunks adds part of the small increments separately before combining with `-1.0` and shifts the answer by one unit in the last place. Bitwise parity exposes that shift immediately; a fixed canonical reduction order passes with `exact` equal to `true`. As with reversal and symmetry, agreement between two devices never proves either device solves the right equation, so pair parity with #name("check_solution") against a known moving wave.

== Does the adjoint match the linearised operator? <adjoint>

Inverse problems, sensitivity analysis, optimal wavemaker control and discrete tsunami reciprocity rely on an adjoint operator $J^* : Y -> X$ paired with a forward linear operator $J : X -> Y$ under inner products $chevron.l dot, dot chevron.r_Y$ and $chevron.l dot, dot chevron.r_X$, including time-dependent discrete adjoints evaluated with optimal binomial checkpointing as formulated by #cite(<Griewank2000>,form:"prose",supplement:[pp. 19–22]), #cite(<Griewank2003>,form:"prose",supplement:[pp. 350–359]), and #cite(<Farrell2013>,form:"prose",supplement:[pp. C369–C371]). By definition, the exact adjoint satisfies the pairing identity
$ chevron.l J v, w chevron.r_Y = chevron.l v, J^* w chevron.r_X $ <adjoint-id>
for every tangent $v in X$ and cotangent $w in Y$. On a real uniform grid with the Euclidean inner product this reduces to matrix transposition. On a non-uniform finite-volume or finite-element grid carrying positive quadrature weights in a Hermitian positive-definite mass matrix $M$, the physical $L^2$ pairing is $chevron.l a, b chevron.r_M = a^H M b$. On complex non-holomorphic wave equations such as the cubic nonlinear Schrödinger equation, where the linearisation couples $v$ and its complex conjugate $overline(v)$, the operator is real-linear and pairs under the real inner product $"Re" chevron.l a, b chevron.r_M$. In linear shallow-water tsunami modelling, source–receiver symmetry takes the classical dynamic reciprocity integral of #cite(<Korolev2011>,form:"prose",supplement:[p. 3083]), and on a rotating ocean interchanging source and receiver also reverses the Coriolis parameter from $+f$ to $-f$, taking the identical pairing form $chevron.l G_(+f) s, r chevron.r = chevron.l s, G_(-f) r chevron.r$.

Given `apply` (evaluating $J v$), `adjoint` (evaluating $J^* w$), fresh copies of $v$ and $w$, and an inner product (by default the sesquilinear Euclidean pairing $sum_j overline(a_j) b_j$, or a custom function `inner`, or a pair `(inner_out, inner_in)` for distinct domain and codomain metrics), the function #name("check_adjoint") evaluates $L = chevron.l J v, w chevron.r_Y$ and $R = chevron.l v, J^* w chevron.r_X$ and measures
$ Δ = abs(L - R), quad S = max(abs(L), abs(R)). $
If $Δ ⩽ ε$ while $S ⩽ ε$, the comparison returns `:unresolved` rather than `:pass`, so that a zero operator or an orthogonal pair $(v, w)$ cannot pass unnoticed.

#proposition[Let $M_X$ and $M_Y$ be Hermitian positive-definite matrices defining the inner products $chevron.l a, b chevron.r_X = a^H M_X b$ on $CC^n$ and $chevron.l c, d chevron.r_Y = c^H M_Y d$ on $CC^m$. For every linear map $J : CC^n -> CC^m$, the unique operator satisfying @adjoint-id for all $v in CC^n$ and $w in CC^m$ is
$ J^* = M_X^(-1) J^H M_Y. $ <weighted-adj>
Moreover, if #name("check_adjoint") passes on a pair $(v, w)$ with budget $ε ⩾ 0$, then $S > ε$, so neither $J$ nor $J^*$ can vanish identically on both $v$ and $w$; in particular, replacing $J^*$ by $-J^*$ yields the discrepancy $abs(L + R) > ε$ whenever $abs(L) > ε$ and $Δ ⩽ ε / 2$, or strictly exceeds $0$ whenever $ε = 0$.]
#proof[First substitute @weighted-adj into the right-hand side of @adjoint-id:
$ chevron.l v, M_X^(-1) J^H M_Y w chevron.r_X = v^H M_X (M_X^(-1) J^H M_Y w) = v^H J^H M_Y w = (J v)^H M_Y w = chevron.l J v, w chevron.r_Y. $
To see uniqueness, suppose another matrix $K$ also satisfies @adjoint-id for all $v, w$. Subtracting the two identities gives $v^H M_X (J^* - K) w = 0$ for all $v, w$. Choosing $v = (J^* - K) w$ yields $((J^* - K) w)^H M_X ((J^* - K) w) = 0$. Because $M_X$ is positive definite, $(J^* - K) w = 0$ for every $w$, hence $K = J^*$.

For the second statement, a pass requires $Δ ⩽ ε$ and excludes the unresolved branch $Δ ⩽ ε$ with $S ⩽ ε$, so $S = max(abs(L), abs(R)) > ε ⩾ 0$. Therefore at least one of $L$ and $R$ is nonzero, which prevents both $J v$ and $J^* w$ from vanishing. If $J^*$ is replaced by $-J^*$, the new right-hand side is $-R$, and the triangle inequality gives
$ abs(L - (-R)) = abs(2 L - (L - R)) ⩾ 2 abs(L) - abs(L - R) = 2 abs(L) - Δ. $
When $abs(L) > ε$ and $Δ ⩽ ε / 2$, this exceeds $2 ε - ε / 2 = 3 ε / 2 > ε$; when $ε = 0$, we have $Δ = 0$, hence $R = L ≠ 0$ and $abs(L - (-R)) = 2 abs(L) > 0$.]

#example("adjoint")

The default pairing widens integer and complex-integer terms before conjugation, multiplication and addition. A floating-point sum can lose a unit even when both final values are finite. See @trial-operators for a pair that cancels to zero and for a wider `inner` that recovers the discrepancy.

The bare matrix transpose fails the weighted $L^2$ pairing by $1.05$, whereas the mass-weighted adjoint $M^(-1) J^T M$ matches to machine rounding. A zero operator gives zero discrepancy yet returns `:unresolved`, preventing an empty stub from passing. Verify at least two independent random or oscillatory pairs $(v, w)$, because a single pair can still lie in the kernel of a subtle mistake.

== How accurately does the tangent follow the nonlinear map? <derivative>

Checking the adjoint proves that $J^*$ matches $J$, not that $J$ actually differentiates the nonlinear residual $F$. To verify a directional derivative $d = J(u) v$ against $F(u)$, two classical tools complement each other: the Taylor remainder test of #cite(<Farrell2013>,form:"prose",supplement:[p. C383, equations 6.5 and 6.6]), which works for every real or non-holomorphic complex map, and the complex-step approximation introduced by #cite(<Lyness1967>,form:"prose",supplement:[pp. 202–203]) and #cite(<Squire1998>,form:"prose",supplement:[pp. 110–111, equations 2 and 3]), which avoids subtractive cancellation on real-analytic maps.

Consider the dimensionless linear gravity-wave dispersion relation $ω(k) = sqrt(k tanh k)$ in unit gravity and unit depth ($g = 1$, $d = 1$; see #cite(<Whitham1974>,form:"prose",supplement:[pp. 436–438]) and #cite(<Dean1991>,form:"prose",supplement:[pp. 86–87])), whose first derivative $ω'(k) = c_g (k)$ is the group velocity. Writing $f(k) = k tanh k$, $t = tanh k$ and $s = 1 - t^2 = "sech"^2 k$, repeated differentiation gives $f' = t + k s$, $f'' = 2 s (1 - k t)$ and $f''' = 2 s (-3 t - k s + 2 k t^2)$. Differentiating the identity $ω^2 = f$ three times in succession yields
$ ω' = f' / (2 ω), quad ω'' = (f'' - 2 (ω')^2) / (2 ω), quad ω''' = (f''' - 6 ω' ω'') / (2 ω). $ <disp-derivs>
At $k = 1$, @fig-derivative compares forward, centred and complex-step estimates of $ω'(1) = c_g (1)$ on the left, and shows the decay of the first three Taylor remainders $R_p (h) = abs(ω(1 + h) - sum_(m=0)^p h^m ω^((m)) (1) \/ m!)$ on the right.

#drawing("derivative",width:100%,placement:none,caption:[Differentiating $ω(k) = sqrt(k tanh k)$ at $k = 1$ in double precision. Left, forward and centred differences hit cancellation floors near $h = 10^(-8)$ and $h = 10^(-5)$ before climbing as $ε / h$ (with unit roundoff $ε$), whereas the complex step reaches double-precision rounding near $6.4 times 10^(-17)$ and stays flat to $h = 10^(-15)$. Right, exact Taylor jets of orders $p = 1, 2, 3$ give remainder slopes $2, 3, 4$, whereas a one-per-cent bias in $ω'(1)$ bends the $p = 1$ curve onto slope $1$.]) <fig-derivative>

Given `F`, base state `u`, nonzero direction `v` and candidate tangent `dv`, the function #name("check_derivative") operates in two explicit modes. With strictly decreasing positive `steps` $h_1 > h_2 > … > h_m > 0$, it evaluates the first-order Taylor remainders
$ R_1 (h_j) = norm(F(u + h_j v) - F(u) - h_j d)_∞ $ <taylor-rem1>
and requires at least two resolved adjacent slopes above the rounding floor to reach at least $s_min = 9 / 5 = 1.8$, using the 256-bit logarithmic quotients of @slope. With a single positive `step` $h$ and budget `atol`, it compares `dv` directly against the `:complex_step` estimate $"Im"(F(u + i h v)) \/ h$ (default), the `:central` difference $(F(u + h v) - F(u - h v)) \/ (2 h)$, or the `:forward` difference $(F(u + h v) - F(u)) \/ h$.

#proposition[Let $F$ be twice continuously Fréchet differentiable on a neighbourhood of $u$, and let $v ≠ 0$ be a tangent direction with $D^2 F(u)[v, v] ≠ 0$.
(a) In the Taylor remainder @taylor-rem1, if $d ≠ J(u) v$ then $R_1 (h) = h norm(J(u) v - d)_∞ + O(h^2)$ as $h -> 0^+$, so every sufficiently small pair of resolved steps yields slope $1 + O(h) < 1.8$. If $d = J(u) v$ then $R_1 (h) = (h^2 \/ 2) norm(D^2 F(u)[v, v])_∞ + o(h^2)$, so the slope tends to $2$.
(b) If $u$ and $v$ are real and $z mapsto F(u + z v)$ is complex-analytic on a disc $abs(z) < r$ and takes real values for real $z$, then for every real $0 < h < r$,
$ ("Im"(F(u + i h v))) / h = J(u) v - h^2 / 6 D^3 F(u)[v, v, v] + O(h^4). $ <cs-expansion>]
#proof[For part (a), Taylor's theorem with remainder around $h = 0$ gives
$ F(u + h v) - F(u) - h d = h (J(u) v - d) + h^2 / 2 D^2 F(u)[v, v] + o(h^2). $
If $δ = J(u) v - d ≠ 0$, the reverse and direct triangle inequalities yield
$ h norm(δ)_∞ - O(h^2) ⩽ R_1 (h) ⩽ h norm(δ)_∞ + O(h^2), $
so $R_1 (h) = h norm(δ)_∞ (1 + O(h))$. Taking logarithms at two decreasing steps $h_j > h_(j+1)$ gives
$ (log R_1 (h_j) - log R_1 (h_(j+1))) / (log h_j - log h_(j+1)) = 1 + O(h_j) / (log(h_j / h_(j+1))) -> 1 < 1.8. $
If $δ = 0$, the linear term disappears and $R_1 (h) = (h^2 \/ 2) norm(D^2 F(u)[v, v])_∞ (1 + o(1))$, whose logarithmic slope tends to $2 > 1.8$.

For part (b), expand the analytic map $g(z) = F(u + z v)$ in its convergent power series at $z = i h$ for $0 < h < r$:
$ F(u + i h v) = F(u) + i h J(u) v - h^2 / 2 D^2 F(u)[v, v] - i h^3 / 6 D^3 F(u)[v, v, v] + h^4 / 24 D^4 F(u)[v, v, v, v] + O(h^5). $
Because $g$ takes real values on the real axis, every derivative $D^k F(u)[v, …, v]$ is real. Even powers of $i h$ are therefore purely real and odd powers are purely imaginary. Taking the imaginary part cancels $F(u)$ and every even power exactly, leaving
$ "Im"(F(u + i h v)) = h J(u) v - h^3 / 6 D^3 F(u)[v, v, v] + O(h^5). $
Dividing by $h > 0$ yields @cs-expansion with no subtraction of two nearly equal function values.]

#example("derivative")

A direct check requires every requested real and imaginary component of the input perturbation to survive in the chosen arithmetic. For a centred difference both points must move. A vanished or nonfinite component gives `:unresolved`. When doubling a finite step would overflow, the check halves both function values before subtracting and divides by the original step. These checks cannot detect a callback that silently discards an imaginary part.

Notice how a one-per-cent error in the group speed cuts the measured minimum Taylor remainder slope from `1.992` (approaching the asymptotic value $2$) down to `1.252`, failing well below the minimum `1.8`, while the complex step at $h = 10^(-14)$ matches the exact group speed to $1.1 times 10^(-16)$. For a linear map $F$, the second derivative vanishes identically, so every Taylor remainder falls below the rounding floor and Taylor mode returns `:unresolved`; verify linear maps in direct mode using `:forward` at $h = 1$ or `:complex_step`. For non-holomorphic complex wave operators such as cubic nonlinear Schrödinger residuals, use Taylor mode or `:central`, because complex-step arithmetic requires real inputs and analytic operations.

== Do higher-order Taylor jets match the full expansion? <taylor>

Path following by the asymptotic numerical method (reviewed by #cite(<Najah1998>,form:"prose",supplement:[pp. 31–32])) and normal-form bifurcation calculations require higher-order Taylor coefficients $F_0, F_1, …, F_p$ along a ray $U(h) = u + h v$ or along a truncated power series $U(h) = sum_(k=0)^q h^k U_k$, as surveyed by #cite(<Griewank2003>,form:"prose",supplement:[pp. 327–335]). The function #name("check_taylor") checks both forms directly: `check_taylor(F, u, v, jet; steps)` for a ray and `check_taylor(F, series, jet; steps)` for a series.

It evaluates the input series $U(h)$ and the candidate polynomial $P_p (h) = sum_(k=0)^p h^k F_k$ by Horner's rule, checks the zeroth discrepancy $e_0 = norm(F(U_0) - F_0)_∞$, and forms the degree-$p$ remainders
$ R_p (h_j) = norm(F(U(h_j)) - P_p (h_j))_∞. $ <taylor-remp>
In default slope mode (`atol = nothing`), a zeroth error $e_0$ above the rounding floor fails immediately before slopes are computed; otherwise the remainders must decay with order $p + 1$, requiring at least two resolved slopes of at least $s_min = max(0.9 (p + 1), p + 1 / 2)$. When $F compose U$ is an exact polynomial of degree at most $p$ (such as a cubic wave residual evaluated to order three), its $(p + 1)$-th derivative vanishes identically; supplying `atol` switches to exact-degree mode, bounding $max(e_0, max_j R_p (h_j)) ⩽ "atol"$ and requiring at least $p$ positive steps.

#proposition[Let $G(h) = F(U(h))$ and $P_p (h) = sum_(k=0)^p h^k F_k$ with $p ⩾ 1$.
(a) Suppose $G$ is $p + 1$ times continuously differentiable near $h = 0$ with $G^((p+1)) (0) ≠ 0$, and let $Δ_k = G^((k)) (0) \/ k! - F_k$. If $m in {0, …, p}$ is the smallest index with $Δ_m ≠ 0$, then $R_p (h) = h^m norm(Δ_m)_∞ + O(h^(m+1))$ as $h -> 0^+$, so a wrong coefficient at index $m ⩾ 1$ drives the asymptotic slope down to $m ⩽ p < s_min$.
(b) Suppose $G$ is a polynomial of degree at most $p$ in $h$, and let $h_0 = 0$ together with $p$ distinct positive steps $h_1 > h_2 > … > h_p > 0$. If $e_0 ⩽ ε$ and $R_p (h_j) ⩽ ε$ for every $j in {1, …, p}$, then the error polynomial $E(h) = G(h) - P_p (h) = sum_(k=0)^p h^k Δ_k$ satisfies the explicit Lagrange representation
$ E(h) = sum_(j=0)^p E(h_j) product_(l ≠ j) (h - h_l) / (h_j - h_l), $ <lagrange-err>
so $ε = 0$ forces $Δ_k = 0$ for every $k in {0, …, p}$. Conversely, with fewer than $p$ positive steps, a nonzero polynomial error of degree $p$ can vanish at $h = 0$ and at every sampled step.]
#proof[For part (a), subtract $P_p (h)$ from the order-$(p + 1)$ Taylor expansion of $G(h)$ about zero:
$ G(h) - P_p (h) = sum_(k=0)^p h^k Δ_k + h^(p+1) / ((p + 1)!) G^((p+1)) (0) + o(h^(p+1)). $
If $Δ_k = 0$ for every $k < m$ and $Δ_m ≠ 0$, the leading term is $h^m Δ_m$ and the remaining sum is $O(h^(m+1))$, giving $R_p (h) = h^m norm(Δ_m)_∞ (1 + O(h))$ with asymptotic slope $m$. Because $m ⩽ p$ while $s_min = max(0.9 (p + 1), p + 1 / 2) ⩾ p + 1 / 2 > p$, every wrong coefficient at index $1 ⩽ m ⩽ p$ falls strictly below $s_min$.

For part (b), the difference $E(h) = G(h) - P_p (h)$ is a polynomial of degree at most $p$. A polynomial of degree at most $p$ is uniquely determined by its values at the $p + 1$ distinct points $h_0, h_1, …, h_p$, so @lagrange-err holds identically as an algebraic identity. When $ε = 0$, every value $E(h_j)$ vanishes, hence $E(h) ≡ 0$ and every coefficient $Δ_k$ vanishes. With only $r < p$ positive steps $h_1, …, h_r$, the nonzero degree-$p$ polynomial $E(h) = c h^(p - r) product_(j=1)^r (h - h_j)$ with any $c ≠ 0$ vanishes at $h = 0$ and at every $h_j$, hiding its nonzero coefficients completely.]

#pagebreak(weak:true)
#example("taylor")

Here @disp-derivs gives the exact third-order jet of $ω(k)$ at $k = 1$, whose measured minimum slope is `3.833` (clearing $s_min = 3.6$ on its way to the asymptotic slope $4$). Distorting the quadratic coefficient $F_2$ by five per cent drops the measured slope to `2.009` (approaching the asymptotic slope $2$) and fails immediately. When verifying `WaterWaveBase.taylor_jet`, test both the straight-ray form and a curved power series `series = (U₀, U₁, U₂)` so cross-terms in the composition law are exercised too.
