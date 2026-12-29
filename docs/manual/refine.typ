// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= The useful range of refinement <order>

Hold the physical wave and the final time fixed. For a time study keep the same spatial equations on every run. A reference for those equations isolates the error of integration. A reference for the continuous wave includes a spatial error as well. When the time error falls below it, the slope can drop to zero although the clock still works correctly.

== How far should we halve the step? <range>

Take the mode of @mode to time six in $n$ equal steps of length $h$. The exact factor of one step is $e^(-i h)$. Cut its series after the cube of $h$. One step then multiplies $Z$ by
$ Q(h)=1-i h-h^2/2+i h^3/6, quad h=6/n. $ <factor>

#proposition[For this wave, in exact arithmetic at fixed positive time $T=n h$, the error from unit initial data is $T h^3/24+O(h^5)$ as $h$ tends to zero.]
#proof[The first omitted terms of $e^(-i h)$ are $h^4/24-i h^5/120$. Multiplying $Q$ by $e^(i h)$ gives $1-h^4/24-i h^5/30+O(h^6)$. Take the logarithm near one and multiply by $T/h$. The result is $-T h^3/24-i T h^4/30+O(h^5)$. Exponentiating and subtracting one adds only terms of order $h^6$. The modulus is the error, since the exact multiplier has unit modulus. The imaginary term stands at a right angle to the leading one and changes the modulus by $O(h^5)$.]

#drawing("refine",width:100%,placement:none,caption:[Error after $n$ successive multiplications, compared in double precision with $e^(-6i)$. The dotted line is $54/n^3$. The two precisions agree over a middle range before the errors turn upwards at different counts.]) <fig-refine>

*Too coarse.* The multiplier can even amplify the wave. A slope between two such points says little about small steps. *Resolved decay.* Doubling the count divides the error by almost eight in both precisions. *Rounding.* Repeated multiplication also repeats the error of a stored factor, and the error rises again along a jagged line. The best measured error in single precision here is near $n=1024$. That count belongs to this experiment alone.

== Which slopes decide? <slope>

Estimating convergence order from systematic step refinement traces back to the deferred approach to the limit of #cite(<Richardson1911>,form:"prose",supplement:[pp. 310–311]) and #cite(<Richardson1927>,form:"prose",supplement:[pp. 299–302]), and forms the primary acceptance test for numerical code verification in #cite(<Roy2005a>,form:"prose",supplement:[pp. 134–136]) and #cite(<Oberkampf2010>,form:"prose",supplement:[pp. 183–184]). Give #name("check_order") positive increasing integer counts $n_j$, errors $E_j ⩾ 0$ and a desired order $p>0$. An error is resolved here only if it exceeds the positive floor $f$, keeping observed slopes free of finite-precision rounding interference as stressed by #cite(<Roy2005a>,form:"prose",supplement:[p. 136]). Let $m$ count the initial consecutive resolved entries. A later return above the floor fails the test without a value. Using natural logarithms, compute for the retained entries
$ s_j = frac(log E_j - log E_(j+1),log n_(j+1) - log n_j), quad
  s_min=max(0.9p,p-1/2). $ <slopes>
The function compares the _smallest_ slope with $s_min$. A deficient slope fails even if it is the only one. If none falls short, the result is unresolved for $m<3$ and passes otherwise. The allowance is a convention of this library. It limits the shortfall to ten per cent of the claimed order or half an order, whichever is smaller.

*Close levels.* Neighbouring counts or errors can agree in many digits, and the difference of their logarithms then loses as many. The library takes the quotients $E_j\/E_(j+1)$ and $n_(j+1)\/n_j$ and their logarithms with 256 bits. Let two numbers differ by the factor $1+δ$ with $10^(-16) ⩽ δ ⩽ 1$. The logarithm is at least $δ log 2$, because it is concave in $δ$ and has this value at $δ=0$ and $δ=1$. Rounding multiplies the quotient, or its inverse, by a number $1+ϵ$ with $abs(ϵ) ⩽ 2^(-256)$ and moves its logarithm by $abs(log(1+ϵ)) ⩽ 2 dot 2^(-256)$. Rounding the logarithm adds a relative error of $2^(-256)$. The relative error of the result is then below $10^(-60)$. What remains is the rounding of the errors that you supply. Take the counts $10^8$, $10^8+1$ and $10^8+2$ and for each $E_j$ the double nearest to $n_j^(-2)$. This rounding changes $log E_j$ by about $2^(-53)$ at most. The logarithms of two neighbouring counts differ by about $10^(-8)$, so that two such changes move a slope by about $2.2 times 10^(-8)$ at most. Here the larger of the two misses is $5.8 times 10^(-9)$, and with 256 bits it is $2.4 times 10^(-69)$.

#example("order")

The calculation uses the same update as in @fig-refine. Here we deliberately discard errors below a conservative $10^(-12)$, well above the fluctuations seen in the sweep to a million steps. This choice is suitable for measuring the cubic range. It would be useless for certifying twelve digits. Without `floor` the library uses `64eps(T)`, where `T` is the floating-point type of the supplied errors. This is an absolute allowance on a unit scale. A long or poorly conditioned computation may lose much more.

#proposition[A pass implies $E_j ⩽ E_i (n_i/n_j)^(s_min)$ whenever $1 ⩽ i < j ⩽ m$.]
#proof[Multiply each inequality $s_l ⩾ s_min$ by its positive denominator. Add from $l=i$ through $j-1$. Both logarithmic differences telescope. Exponentiation gives the bound.]

Read `data.levels`, `errors`, `used`, `floor` and `slopes` before drawing a conclusion. An unusually high slope may indicate cancellation. The rule has no upper cutoff. Choose the levels and the floor from a preliminary study, then repeat the test on a second wave with the choices fixed.

== Can a high order hide a mistimed wave? <late>

An order is a statement about ratios. Multiplying all errors by the same constant leaves every slope unchanged while the errors stay above the floor. A second-order solver can therefore be less useful at the available step than an accurate first-order one, because the leading error constant matters alongside the exponent, as emphasized by #cite(<LeVeque2002>,form:"prose",supplement:[p. 150]).

Let the program rotate too far by $3h^3$ at every step. At a time $t$ reached in $n$ steps, the excess angle is $3t^3/n^2$. The numerical wave has unit modulus and its error is
$ E_n (t)=2 abs(sin((3t^3)/(2 n^2))). $
This is a wrong solver for a requested error of $10^(-3)$ at time one on 32 steps, despite its second-order convergence.

#example("size")

The budget can also be used before any trial. The inequality $abs(sin x) ⩽ abs(x)$ gives $E_n (1) ⩽ 3/n^2$. Hence 55 steps suffice in exact arithmetic for this particular bound. An implementation tested only by its slope could use half that many without telling us that the crest will arrive too early.

*How much variation is reasonable?* Suppose that for two levels $n$ and $r n$, $r>1$, one knows
$ E_n=C n^(-p)(1+δ_n), quad C>0, quad abs(δ_n) ⩽ ρ <1 $
with the same bound on the relative remainder at the finer level. Substitution in @slopes yields
$ abs(s-p) ⩽ 1/(log r) log((1+ρ)/(1-ρ)). $
Indeed the extra term is the logarithm of a ratio of two numbers in $[1-ρ,1+ρ]$, divided by $log r$. A narrow spacing between levels magnifies the remainder. With $p=2$ and $r=2$ a five per cent remainder can move a slope by about $0.144$, inside the allowed $0.2$.

In practice estimate the remainder by changing the interval of refinement and the precision. If the expected slope appears only after changing the target order or dropping an inconvenient resolved pair, the original experiment has failed. Keep its result and state separately why a different range is physically appropriate.

== Three solutions and no exact wave <differences>

Compare solutions on a common set of observations. Write $U_h$ for the vector at a fixed time and form
$ D_h=norm(U_h-U_(h\/r))_∞, quad s=1/(log r) log(D_h/D_(h\/r)). $
Three solutions give two differences and one slope. The scalar formula with differences of the same sign is given by #cite(<Roache1997>,form:"prose",supplement:[p. 140, equation 11]), who takes it from a paper of de Vahl Davis of 1983. Taking norms admits vectors but discards the direction of the change.

#proposition[Suppose $U_h=U+C h^p+o(h^p)$ in the maximum norm, with a fixed nonzero vector $C$, $p>0$ and fixed $r>1$. As $h$ tends to zero, $s$ tends to $p$ and the finer error $norm(U_(h/r)-U)_∞$ is asymptotic to $D_h/(r^p - 1)$.]
#proof[Subtraction leaves $C h^p (1-r^(-p))+o(h^p)$. The triangle inequality in both directions bounds the difference between the norm and $norm(C)_∞ h^p (1-r^(-p))$ by $o(h^p)$. The same argument at $h/r$ gives the slope limit. Dividing by $r^p - 1$ gives $norm(C)_∞ (h/r)^p$, the leading finer error.]

#example("bias")

Here the limiting frequency is two instead of one. Every difference discards this common error in the limit. The second call passes because the remaining amplitude defect is proportional to $n^(-2)$. The independent motion test finds an error of about 0.96, far above the allowed thousandth.

The function form of `check_order` needs a common count ratio, which it tests exactly as an equality of fractions, and *four* solutions to pass. It stores copies in `data.states` and the differences in `data.errors`. Apply the floor to differences, allowing for uncertainty in both fields. For spatial grids, transfer four fields to common points yourself and give the three differences and the first three counts to `check_resolution` with `order`. An estimate from the proposition is conditional. Three or even four computed fields cannot prove that its expansion holds.

== What does a spatial order test? <space>

Consider the slope at $x=0$ of a sinusoidal free surface $η(x)=sin x$. On a periodic grid of $N$ distinct points over $2π$, put $Δ_x=2π/N$. A centred difference returns $(sin Δ_x)/Δ_x$. A one-cell displacement of the stencil returns $cos Δ_x (sin Δ_x)/Δ_x$ instead. Both values tend to one.

#proposition[The displaced stencil passes an asymptotic second-order slope test at $x=0$, even though it generally has first-order error as an approximation at the requested point.]
#proof[At $x=0$ the correct estimate is $1-Δ_x^2/6+O(Δ_x^4)$. The displaced one is $1-2Δ_x^2/3+O(Δ_x^4)$. At a general point $x$ the latter is $cos(x+Δ_x) (sin Δ_x)/Δ_x$. Its error against $cos x$ is $-Δ_x sin x+O(Δ_x^2)$. The first-order term vanishes at $x=0$.]

The algebraic form of #name("check_resolution") uses @slopes and exactly the same floor logic. Give it one error per point count, not one solution per grid. When halving a spacing on a periodic box double the number of distinct points. On a closed interval with a point at both ends, give the number of intervals instead, since the spacing is proportional to its reciprocal. The rate belongs to whatever counts you supply.

#example("spacepower")

The last test integrates a constant rate equal to the measured slope for one time unit. An error allowance of $0.002$ resolves the two possibilities. At 64 points the centred error is below $Δ_x^2/6<0.002$, whereas the displaced error is about four times larger. Testing a point of nonzero curvature exposes the displacement even without such a narrow budget.

*Separating space and time.* Repeat the finest spatial run with a shorter time step. Compare that change with the smallest spatial difference being interpreted. If the two are comparable, hold a more accurate time integration fixed and repeat the whole spatial series. Agreement of two time steps alone cannot exclude time error common to both.

== When does an exponential rate make sense? <series>

Suppose a periodic surface is represented by the absolutely convergent series
$ η(x)=sum_(j=1)^∞ 2^(-j) cos(j x). $
An odd grid of $N=2K+1$ points can represent the modes through $K$. Consider the projection that retains their true coefficients. Simply sampling an unresolved series on that grid can fold higher harmonics onto retained ones and gives a different experiment.

#proposition[The maximum error of this projection is $2^(-K)$. The decrease of log error per added point is exactly $(log 2)/2$.]
#proof[The discarded terms sum in absolute value to at most $sum_(j>K) 2^(-j)=2^(-K)$. At zero all their cosines equal one, so this value is attained. Substitute $K=(N-1)/2$ and subtract the logarithms for two grids.]

For `rate` the library replaces the denominator of @slopes by $N_(j+1)-N_j$ and uses the prescribed positive rate itself as the lower bound. The same two-slope and floor requirements apply. As before, summing the inequalities gives the exact consequence of a pass over the retained levels,
$ E_j ⩽ E_i exp(-"rate" (N_j-N_i)). $

#example("spatial")

The threshold $0.34$ lies just below the predicted $0.34657…$. The finest omitted amplitude is $2^(-16)$, below the chosen $2 × 10^(-5)$. The second part advances the retained peak as an oscillator but gives its velocity the opposite sign. Spatial decay at the initial time is insensitive to that sign. Observing the motion detects it.

For a different spectrum, derive a rate from a known tail or measure a range on an independent set of grids. Do not transplant this value to a crest with limited differentiability. As established by the smoothness and spectral-accuracy theorem of #cite(<Trefethen2000>,form:"prose",supplement:[pp. 29–32]), periodic analytic functions enjoy exponential Fourier decay whereas limited smoothness yields only algebraic decay. An algebraic tail $E_N=C N^(-p)$ gives $(p log 2)/N$ per added point on doubling, which tends to zero. Eventually every fixed positive exponential threshold must fail even for an accurate projection of that wave.
