// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What remains unchanged? <motion>

The dimensionless energy of the mode in @mode is $I=(q^2+v^2)/2$. Its time derivative is $q v-v q=0$. Every rotation of the plane preserves the same quadratic invariant (compare the characterization of quadratic-invariant-preserving schemes in #cite(<Hairer2002>,form:"prose",supplement:[p. 101])). A numerical wave can therefore conserve the right energy with the wrong speed.

== Which value is conserved? <energy>

Give #name("check_conservation") an initial value $I_0$ and a final value $I_1$. They may be scalars or identically arranged arrays. The row stores the drift $Δ_I=norm(I_1-I_0)_∞$ in `data.drift`. Without an independent value the verdict tests $Δ_I ⩽ ε$. With `known` equal to $I_"ref"$ the tested value is
$ max(Δ_I, norm(I_0-I_"ref")_∞, norm(I_1-I_"ref")_∞). $ <invariant>

#proposition[A pass with a known value bounds each endpoint error and their difference by the same tolerance $ε$. For $ε>0$ either part alone is weaker.]
#proof[The maximum bounds each entry and is bounded by any common upper bound. Let $ε>0$. The values $I_0=I_1=I_"ref"+2ε$ have no drift despite the offset. Conversely $I_0=I_"ref"-ε$ and $I_1=I_"ref"+ε$ meet both individual bounds and drift by $2ε$. For $ε=0$ the two endpoint errors decide alone, since they force $I_0=I_"ref"=I_1$.]

#example("energy")

The initial energy follows from the prescribed unit amplitude. The first allowance accommodates double precision evaluation of a rotation. In the second experiment both values are exactly representable, so any discrepancy from the target matters. A check of the phase at time one catches the frequency error that even a correct energy cannot see.

For a bed at $z=-d(x)$ the total depth is $H=d+η$. The water volume per unit width is $integral H dif x$ and the signed excess is $integral η dif x$. Their drifts agree for a fixed bed on the same grid with the same weights. Their values differ by $integral d dif x$. Evaluate a known volume independently of the integration routine being tested. Use an absolute tolerance even when the excess is zero.

== How does drift grow? <drift>

We can estimate drift one step at a time along the computed orbit. Use the same norm for the step error and the Lipschitz bound.

#proposition[Let $F_h$ denote the exact flow preserving $I$ and $A_h$ a numerical step. Assume on the visited states that $norm(A_h u-F_h u) ⩽ C h^(p+1)$ and that $I$ is Lipschitz with constant $Λ$ between these two endpoints. In exact arithmetic, after positive steps $h_j$ of total length $T$,
$ abs(I(u_n)-I(u_0)) ⩽ Λ C sum_(j=1)^n h_j^(p+1) ⩽ Λ C T h_"max"^p. $ <bound>
Here $p>0$ and the constants must work for every step.]
#proof[Replace $I(u_(j-1))$ by $I(F_(h_j) u_(j-1))$ in each increment. Sum absolute increments using the two hypotheses. Use $h_j^p ⩽ h_"max"^p$ and $sum_j h_j=T$.]

For $I=(q^2+v^2)/2$ the gradient is $(q,v)$. A ball and a square contain the segment between any two of their points, so that a bound on the gradient there bounds the change of $I$. In a Euclidean ball of radius $B>0$ the Euclidean norm of the gradient is at most $B$, so $Λ=B$ for the Euclidean step error. On the square $max(abs(q),abs(v)) ⩽ B$, its sum of absolute components is at most $2B$. Thus $Λ=2B$ for the maximum norm of @field. Moving from $(B,B)$ to $(B-δ,B-δ)$ with a small $δ>0$ gives the ratio $2B-δ$, which approaches this bound.

*An example with systematic loss.* Multiplication by @factor changes the energy by the exact ratio
$ R(h)=abs(Q(h))^2=(1-h^2/2)^2+(h-h^3/6)^2
  =1-h^4/12+h^6/36. $ <ratio>
The ratio is never below $8\/9$, its value at $h=sqrt(2)$. For $0<h<sqrt(3)$ it is smaller than one, and a wave that is not at rest loses energy at every step. With equal steps the relative loss is $1-R(h)^n$. Taking logarithms as in the proof for the amplitude gives
$ 1-R(h)^(T\/h)=T h^3/12+O(T h^5+T^2 h^6) $
as $h$ tends to zero at fixed $T$. For $h>sqrt(3)$ the same method amplifies the mode. For long times at fixed $0<h<sqrt(3)$ the loss tends to one. Extending the small-loss straight line indefinitely would violate this limit.

*Choosing an allowance.* In a verification of the update at time 64 compare against the exact discrete loss above, allowing for rounding. In a test of physical fidelity, impose the tolerable energy loss before selecting $h$. To keep it below $10^(-3)$ in exact arithmetic it suffices to choose $h=1/32$, since $1-R^n ⩽ n(1-R) ⩽ 64h^3/12$. The larger step $1/16$ already loses about $0.00130$.

== Where does rounding enter? <rounding>

#drawing("drift",width:100%,placement:none,caption:[Absolute relative change of the energy of @mode with the cubic step. Left, drift against time at three fixed steps in double precision. Right, drift at time 64 as the step varies. The dotted line gives $64 h^3/12$. Both axes in each panel use logarithmic scales.]) <fig-drift>

The measurements of @fig-drift start from $Z=1$. Each run constructs one factor in the indicated precision and multiplies by it repeatedly. We compute the final squared modulus in double precision. At $h=1/4096$ the absolute energy change in single precision is about $0.016$ of the initial energy, even though the exact arithmetic prediction for the drift is below $10^(-10)$. Increasing the number of steps has changed the dominant error.

Suppose arithmetic adds a signed error $ξ_j$ to the invariant increment in step $j$. If $abs(ξ_j) ⩽ ξ_max$, add $n ξ_max$ to @bound by the triangle inequality. At fixed time this allowance is $T ξ_max/h$ for equal steps. It can grow while the truncation term falls.

#proposition[Suppose instead that the increments $ξ_j$ have zero mean, second moments at most $σ_ξ^2$ and zero pairwise covariance. The root mean square of their sum is at most $σ_ξ sqrt(n)$.]
#proof[Expand the square of the sum and take expectations. Every cross term vanishes. The diagonal terms sum to at most $n σ_ξ^2$. Take square roots.]

This is a statistical model. Actual rounding is deterministic, as stressed by #cite(<Higham2002>,form:"prose",supplement:[p. 25]), and long-time step recursions accumulate round-off unless compensated or widened, see #cite(<Hairer2002>,form:"prose",supplement:[pp. 322–323]). A factor rounded once and reused can give the same radial bias at every step. Even if all later products were exact, replacing $R$ by $R(1+δ)$ would multiply the energy ratio by $(1+δ)^n$. For $n abs(δ) ≪ 1$ its first correction is $n δ$.

Save intermediate energies and pass the whole sequence `values` to `check_conservation(values; known, atol)`. If the endpoints agree after a large excursion, the two-value endpoint test still passes while the sequence test measures the largest excursion $max_k norm(I_k - I_0)_∞$ and, when `known` is given, also bounds every sample against the independent target $I_"ref"$. A repeated run in higher precision helps distinguish roundoff from truncation.

#example("trajectory")

== Does reversing the velocity bring the wave back? <return>

For the standing mode let $J(q,v)=(q,-v)$. This is complex conjugation on $Z$. The exact advance $F_t Z=e^(-i t) Z$ satisfies
$ J^2="id", quad F_t J F_t=J. $ <reverse>
The first identity means that the operation restores the initial state when applied twice. The second follows by conjugating the first phase factor. The velocity reversal relation for a flow and for a numerical map appears in #cite(<Hairer2003>,form:"prose",supplement:[p. 409, equations 2.2 and 2.3]) and in the systematic treatment of reversible maps in #cite(<Hairer2002>,form:"prose",supplement:[pp. 143–145]). They name Stoffer, in 1988, as the first to stress its importance for numerical methods.

Write $A$ for one complete numerical leg, $O$ for the observation and $u$ for the input. The two contributions to #name("check_reversal") are
$ norm(O(J^2 u)-O(u))_∞, quad norm(O(A J A u)-O(J u))_∞. $
The row compares their maximum with `atol`. Inspect `start`, `twice`, `target` and `finish` in its data. The operations change the supplied copies in place. Both legs advance forward over the same duration. Reversing time as well as the velocity would be a different test.

#proposition[Let $A Z=w Z$, let $J$ conjugate $Z$ and let $O$ return the whole state. The full return error is
$ abs(Z) dot abs(abs(w)^2-1). $
It places no restriction on the phase of $w$.]
#proof[The final state is $w overline(w Z)=abs(w)^2 overline(Z)$. Subtract the conjugated input and take the modulus. The other contribution vanishes because conjugation squares to the identity.]

#example("reverse")

Even the identity advance passes reversal and symmetry. Pair both checks with #name("check_solution") against a moving wave. The allowance $10^(-13)$ here only covers short arithmetic on a unit scale. Let the leg have an error of at most $e$ from its two starting points $u$ and $J A u$. With an isometric reversal and an exact flow of Lipschitz constant $Λ_F$ the whole state returns with an error of at most $(1+Λ_F)e$. Indeed, replacing the last leg by the exact flow costs at most $e$, and the reversal and the exact flow turn the error of the first leg into at most $Λ_F e$.

Check that the model permits reversal. In irrotational inviscid motion the free surface is unchanged and the velocity potential changes sign. Reverse any imposed current as required by the equations. Viscous decay does not obey this experiment.

== Does the solver respect the geometry? <symmetry>

On a uniform periodic grid let $S$ translate the field by an integer number of cells. Under a uniform bed and spatially uniform forcing the physical equations may commute with $S$. A misplaced boundary condition or a filter applied at a fixed cell can break this property. For a nonuniform bed translate the bed as well or choose a transformation preserving it.

The function #name("check_symmetry") computes
$ Δ_S=norm(S A u-A S u)_∞. $
Both arguments are functions returning fields. The first path applies the advance and then the transformation. The other begins by transforming a separate copy of the input. The two observed fields are `data.a` and `data.b`.

#proposition[If $S$ is an isometry of the maximum norm and the exact evolution $F$ commutes with it, a numerical error at most $e$ at both $u$ and $S u$ gives $Δ_S ⩽ 2e$. Conversely a measured defect $Δ_S$ forces at least one error to be at least $Δ_S/2$, assuming exact transformation and comparison.]
#proof[Insert $S F u=F S u$ between the two fields. Isometry bounds the first difference by the error at $u$. The other difference is the error at $S u$. Their sum cannot exceed twice the larger error.]

#example("shift")

Every pair of cyclic shifts commutes. The direction of transport therefore escapes this test. The last check follows a marked profile for one step and catches the sign. The two operations permute small integers exactly, so zero is an appropriate budget. With an interpolated shift add a bound for the interpolation on each path, including amplification of any error introduced before the advance.

*Reflection and reversal answer different questions.* Reflection in the plane $x=0$ sends a scalar surface $η(x,y)$ to $η(-x,y)$ and changes the sign of the velocity across the plane. The velocity along the plane and the vertical one have no extra sign. This reflection can commute with forward evolution. Time reversal instead compares two forward legs through @reverse. A directionally biased update may violate reflection while passing translation. For example a shift by one cell becomes a shift by minus one under reflection. Choose a profile that distinguishes those two shifts and is not itself symmetric.

A single symmetric input can make both paths identical for trivial reasons. A displaced crest and unequal neighbouring troughs are more informative than a spatial constant. Test both a short shift and one that crosses the periodic seam.

*Finite order and continuous symmetry groups.* A discrete symmetry of order $m ⩾ 2$, such as spatial reflection ($m = 2$) or a cyclic cell shift ($m = 3$), must also close to the identity after $m$ applications. Pass `order = m` to #name("check_symmetry") to test $max(norm(S A u - A S u)_∞, norm(S^m u - u)_∞) ⩽ ε$. For a continuous Lie-group action $g(s)$ such as horizontal translation or complex phase rotation, pass `action(u, s)` and two nonzero parameters `(s₁, s₂)` (scalars in one dimension, or pairs `(s_x, s_y)` in two dimensions). The four-argument form tests the transformation-group axioms of identity $norm(g(0) u - u)_∞$ and group composition $norm(g(s_1) g(s_2) u - g(s_1 + s_2) u)_∞$ (see #cite(<Olver1993>,form:"prose",supplement:[pp. 20–21])), together with equivariance $norm(g(s_k) A u - A g(s_k) u)_∞$ for $k = 1, 2$ (as in the equivariant PDE frameworks of #cite(<Budanur2015>,form:"prose",supplement:[p. 1]) and #cite(<Beyn2014a>,form:"prose",supplement:[pp. 89 and 106–107])), in one maximum against $ε$. Passing a zero parameter returns `:unresolved`, because zero tests neither composition nor equivariance.

#proposition[If the four-argument form of #name("check_symmetry") passes with budget $ε ⩾ 0$ at nonzero parameters $(s_1, s_2)$, then the action satisfies the identity, composition and equivariance relations at $u$ each within $ε$. A distorted map $g(θ) u = e^(i θ^2) u$ satisfies both identity and equivariance for a phase rotation yet fails composition whenever $2 s_1 s_2$ is not an integer multiple of $2 π$.]
#proof[The measured value is the maximum of the identity error, the composition error and the two equivariance errors, so a pass bounds every individual term by $ε$. For $g(θ) u = e^(i θ^2) u$, we have $g(0) u = u$ and $g(θ) (e^(i α) u) = e^(i α) g(θ) u$, so both identity and equivariance vanish identically. However, $g(s_1)(g(s_2) u) = e^(i (s_1^2 + s_2^2)) u$ while $g(s_1 + s_2) u = e^(i (s_1 + s_2)^2) u = e^(i (s_1^2 + 2 s_1 s_2 + s_2^2)) u$. Their difference has norm $2 abs(sin(s_1 s_2)) norm(u)_∞$, which is strictly positive whenever $s_1 s_2$ is not an integer multiple of $π$.]

#example("group")
