// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Three decisions before trusting a run <tutorials>

Start with the output times, then vary the step and finally inspect the operator inside the solver. Each experiment needs only WaterWaveTestSuite. Run its five blocks in order in one fresh Julia session. An assertion stops the script with an `AssertionError` if the observation contradicts the prediction. A predicted `:fail` verdict lets the script continue.

== When should I sample the wave? <trial-phase>

*Predict the energy.* Take five minutes to choose an extra output time. Use the dimensionless deep-water standing mode of @sampling (following Poisson in 1818, see #cite(<Craik2004>,form:"prose",supplement:[pp. 6–7]) and #cite(<Dean1991>,form:"prose",supplement:[pp. 86–87])). The complex mode `cis(-t)` equals $cos t - i sin t$. Its real and imaginary parts give elevation and scaled upward velocity. The energy divided by the initial energy is the squared modulus. Any rotation keeps it at one.

#example("tut_phase-1")

#drawing("mode_samples", placement:none, width:98%, caption:[The diamonds mark the three saved elevations at the antinode. The trial wave makes a complete extra oscillation between successive measurements.]) <fig-mode_samples>

*Test the saved fields.* The trial phase advances by one extra turn per unit time, illustrating temporal aliasing on a uniform sampling schedule (compare periodic grid aliasing in #cite(<Trefethen2000>,form:"prose",supplement:[pp. 17–19])). By @alias the error for $m$ extra turns is
$ E_m (t) = abs(e^(-i t) (e^(-2 π i m t) - 1)) = 2 abs(sin(π m t)). $
At every integer time this vanishes for every integer $m$.

#example("tut_phase-2")

#animation("phase_turn", placement:none, width:98%, caption:[The radius measures amplitude and the dotted chord measures error. Halfway to the next sample the states are a diameter apart, although both retain unit energy. (Animated on the online tutorial page.)]) <fig-phase_turn>

*Add a measurement halfway.* For $m=1$ the sine has unit magnitude at half time. The error of two is as large as the separation between two points of the unit circle can be. Find the time by matching the largest error to the corresponding observation.

#example("tut_phase-3")

#drawing("tut_phase",width:100%,placement:none,caption:[One extra turn is most visible halfway through the interval. Two extra turns hide there. The markers show quarter intervals.]) <fig-tut_phase>

*Restore the frequency.* Keep the halfway observation and the same tolerance. Recover the exact frequency with the negative sine for the velocity.

#example("tut_phase-4")

*Try two extra turns.* With $m=2$ the halfway error is zero. A quarter sample now gives the maximum error of two. A still faster oscillation can evade that schedule too.

#example("tut_phase-5")

For gauge data, record the time origin in seconds, elevation in metres and upward velocity in metres per second. For amplitude $a$ and angular frequency $ω$, divide the two fields by $a$ and $a ω$ and multiply time by $ω$. Check sensor signs and clock alignment. Choose another reference for a dissipative or multimode wave.

#pagebreak()
== Which refinements still measure order? <trial-floor>

*Predict a ratio.* Choose three consecutive counts from the five below. Write $Z_j$ for the mode after step $j$ of $n$ steps over unit time. The implicit midpoint rule conserves quadratic invariants exactly (see #cite(<Hairer2002>,form:"prose",supplement:[p. 101])) and evaluates the velocity at the average of the two states. For $h=1/n$ it gives
$ Z_(j+1) - Z_j = -i h (Z_j + Z_(j+1))/2, quad
  Z_(j+1)/Z_j = (1 - i h/2)/(1 + i h/2). $
The numerator and denominator are conjugates. Their arguments differ by $-2 arctan(h/2)$. The expansion $arctan x = x - x^3/3 + O(x^5)$ follows by integrating $1/(1+x^2) = 1-x^2+O(x^4)$ from zero. The final phase therefore lags by
$ δ = 1 - 2 n arctan(1/(2n)) = 1/(12 n^2) + O(n^(-4)). $
By the chord formula of @alias the error is $2 abs(sin(δ/2)) = 1/(12 n^2) + O(n^(-4))$. Doubling the count should divide it by nearly four, matching the deferred-limit scaling of #cite(<Richardson1911>,form:"prose",supplement:[pp. 310–311]) and the observed order-of-accuracy criterion of #cite(<Roy2005a>,form:"prose",supplement:[pp. 134–136]). Evaluate the final rotation directly to isolate this effect from repeated multiplication.

#example("tut_floor-1")

#drawing("midpoint_components", placement:none, width:98%, caption:[Each marker gives the numerical value minus the exact value at one of sixteen steps. A phase lag leaves both components too large at unit time.]) <fig-midpoint_components>

*Locate the last useful count.* The default floor of @slope in single precision is $64 dot 2^(-23)$, about $7.63 times 10^(-6)$, separating truncation decay from finite-precision rounding (see #cite(<Higham2002>,form:"prose",supplement:[pp. 37–41]) and #cite(<Roy2005a>,form:"prose",supplement:[p. 136])). The leading term crosses it near $n = 105$. Test the counts on either side.

#example("tut_floor-2")

#animation("midpoint_floor", placement:none, width:98%, caption:[Each curve follows one single precision run. The final circle enters the shaded band when the error falls below the floor. The vertical scale is linear near zero and nearly logarithmic at large ratios. (Animated on the online tutorial page.)]) <fig-midpoint_floor>

*Keep only the finest runs.* The last three counts leave just one resolved error. One point yields no slope. The verdict says how much evidence remains.

#example("tut_floor-3")

#drawing("tut_floor",width:95%,placement:none,caption:[The two precisions give nearly the same errors. Only the first three Float32 points clear the dotted floor and count towards the measured order.]) <fig-tut_floor>

*Change the arithmetic.* In double precision the floor falls below all three errors. Demand two slopes near two on the very same counts.

#example("tut_floor-4")

*Move the reference clock.* Shift only the last reference by $0.001$ time units. The phase mismatch now dominates. A return above the floor invalidates the comparison.

#example("tut_floor-5")

For your solver, fix the physical end time in seconds, the coordinates and the spatial grid. Use the same scaled fields in every run. Estimate a rounding floor independently for other scales. Compare absolute errors as well, since the wrong equation can give the right order.

#pagebreak()
== Which operator is wrong? <trial-operators>

*Predict the pairing.* Take fifteen minutes to test a flux before using its adjoint. Use the dimensionless total depth $H$ and signed velocity $u$ in that order. Differentiating the two components of the smooth one-dimensional shallow-water flux (see #cite(<Whitham1974>,form:"prose",supplement:[p. 460]) and #cite(<LeVeque2002>,form:"prose",supplement:[pp. 254–255])) at $(2,3)$ gives
$ F(H,u) = vec(H u, u^2/2 + H), quad
  J = mat(3,2;1,3), quad J^T = mat(3,1;2,3). $
For $v=(1,2)$ and $w=(2,-1)$ we have $J v=(7,7)$ and $J^T w=(5,1)$. Both Euclidean pairings of @adjoint give seven.

#example("tut_operators-1")

#drawing("flux_parts", placement:none, width:98%, caption:[Each bar gives one component of the flux derivative. Both reach seven. The pairing doubles the first component and subtracts the second, also giving seven.]) <fig-flux_parts>

*Use the forward action twice.* In place of the transpose, use $J w=(4,-1)$. Pairing with $v$ gives two, leaving a gap of five.

#example("tut_operators-2")

*Let both actions share a mistake.* The diagonal matrix with entries three and two is its own transpose. Both pairings equal two. Yet its action on $v$ gives $(3,4)$, which misses $(7,7)$ by four in the maximum norm, illustrating why adjoint verification must be paired with a tangent derivative check as in #cite(<Farrell2013>,form:"prose",supplement:[p. C383]). In the complex-step expansion of @derivative (see #cite(<Squire1998>,form:"prose",supplement:[pp. 110–111]), after #cite(<Lyness1967>,form:"prose",supplement:[pp. 202–203])) the quadratic terms of this polynomial are real at an imaginary step. The imaginary part divided by the step gives the tangent exactly in exact arithmetic.

#example("tut_operators-3")

#drawing("tut_operators",width:100%,placement:none,caption:[Reusing the forward action gives a gap of five. The diagonal model misses the tangent by four. The full pair passes both checks.]) <fig-tut_operators>

*Restore the couplings.* Test the complete tangent against the nonlinear flux and its transpose against that tangent. Use both results.

#example("tut_operators-4")

#animation("flux_recovery", placement:none, width:98%, caption:[The trial matrix moves a fraction s of the way from the diagonal model to the full tangent. Its transpose passes every pairing here. The dotted gap between the tips closes only at full recovery. (Animated on the online tutorial page.)]) <fig-flux_recovery>

*Recover a unit lost to rounding.* The adjacent double precision numbers starting at $q=2^53$ are $q$ and $q+2$. Their midpoint $q+1$ rounds to $q$ under IEEE 754 round-to-nearest ties-to-even arithmetic (see #cite(<Goldberg1991>,form:"prose",supplement:[pp. 16–18]) and #cite(<Higham2002>,form:"prose",supplement:[p. 41])). Two pairings of $q+1$ and $q$ therefore cancel completely on subtraction. At least 54 significant binary digits suffice to retain the unit here. Widen both arguments before the products and the sum.

#example("tut_operators-5")

For a grid, scale depth in metres by a chosen depth $H_0$ and velocity in metres per second by $sqrt(g H_0)$. Specify the positive axis. Match cell weights and boundary terms. Try independent directions and use centred differences for nonanalytic operations. Widen the callbacks themselves if they have already lost significant digits.
