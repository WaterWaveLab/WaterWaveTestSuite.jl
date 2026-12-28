// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= Three decisions before trusting a run <tutorials>

Start with the output times, then vary the step and finally inspect the operator inside the solver. Each experiment needs only WaterWaveTestSuite. Run its five blocks in order in one fresh Julia session. An assertion stops the script with an `AssertionError` if the observation contradicts the prediction. The deliberate failures are part of the experiment.

== When should I sample the wave? <trial-phase>

*Predict the energy.* Take five minutes to choose an extra output time. Use the dimensionless mode of @sampling. Its real and imaginary parts give elevation and scaled upward velocity. The energy divided by the initial energy is the squared modulus. Any rotation keeps it at one.

#example("tut_phase-1")

*Test the saved fields.* The trial phase advances by one extra turn per unit time. By @alias the error for $m$ extra turns is
$ E_m (t) = abs(e^(-i t) (e^(-2 π i m t) - 1)) = 2 abs(sin(π m t)). $
At every integer time this vanishes for every integer $m$.

#example("tut_phase-2")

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

*Predict a ratio.* Spend ten minutes choosing three counts. Evolve the same mode for unit time in $n$ steps. The midpoint rule evaluates the velocity at the average of the two states. For $h=1/n$ it gives
$ Z_(j+1) - Z_j = -i h (Z_j + Z_(j+1))/2, quad
  Z_(j+1)/Z_j = (1 - i h/2)/(1 + i h/2). $
The numerator and denominator are conjugates. Their arguments differ by $-2 arctan(h/2)$. The expansion $arctan x = x - x^3/3 + O(x^5)$ follows by integrating $1/(1+x^2) = 1-x^2+O(x^4)$ from zero. The final phase therefore lags by
$ δ = 1 - 2 n arctan(1/(2n)) = 1/(12 n^2) + O(n^(-4)). $
By the chord formula of @alias the error is $2 abs(sin(δ/2)) = 1/(12 n^2) + O(n^(-4))$. Doubling the count should divide it by nearly four. Evaluate the final rotation directly to isolate this effect from repeated multiplication.

#example("tut_floor-1")

*Locate the last useful count.* The default floor of @slope in single precision is $64 dot 2^(-23)$, about $7.63 times 10^(-6)$. The leading term crosses it near $n = 105$. Test the counts on either side.

#example("tut_floor-2")

*Keep only the finest runs.* The last three counts leave just one resolved error. One point yields no slope. The verdict says how much evidence remains.

#example("tut_floor-3")

#drawing("tut_floor",width:95%,placement:none,caption:[Both sets of mode errors nearly coincide. Only the first three Float32 measurements lie above the dotted floor.]) <fig-tut_floor>

*Change the arithmetic.* In double precision the floor falls below all three errors. Demand two slopes near two on the very same counts.

#example("tut_floor-4")

*Move the reference clock.* Shift only the last reference by $0.001$ time units. The phase mismatch now dominates. A return above the floor invalidates the comparison.

#example("tut_floor-5")

For your solver, fix the physical end time in seconds, the coordinates and the spatial grid. Use the same scaled fields in every run. Estimate a rounding floor independently for other scales. Compare absolute errors as well, since the wrong equation can give the right order.

#pagebreak()
== Which operator is wrong? <trial-operators>

*Predict the pairing.* Take fifteen minutes to test a flux before using its adjoint. Use the dimensionless total depth $H$ and signed velocity $u$ in that order. Differentiating the two components at $(2,3)$ gives
$ F(H,u) = vec(H u, u^2/2 + H), quad
  J = mat(3,2;1,3), quad J^T = mat(3,1;2,3). $
For $v=(1,2)$ and $w=(2,-1)$ we have $J v=(7,7)$ and $J^T w=(5,1)$. Both Euclidean pairings of @adjoint give seven.

#example("tut_operators-1")

*Use the forward action twice.* In place of the transpose, use $J w=(4,-1)$. Pairing with $v$ gives two, leaving a gap of five.

#example("tut_operators-2")

*Let both actions share a mistake.* The diagonal matrix with entries three and two is its own transpose. Both pairings equal two. Yet its action on $v$ gives $(3,4)$, which misses $(7,7)$ by four in the maximum norm. In the expansion of @derivative the quadratic terms of this polynomial are real at an imaginary step. The imaginary part divided by the step gives the tangent exactly in exact arithmetic.

#example("tut_operators-3")

#drawing("tut_operators",width:100%,placement:none,caption:[Reusing the forward action gives a gap of five. The diagonal model misses the tangent by four. The full pair passes both checks.]) <fig-tut_operators>

*Restore the couplings.* Test the complete tangent against the nonlinear flux and its transpose against that tangent. Use both results.

#example("tut_operators-4")

*Recover a unit lost to rounding.* The adjacent double precision numbers starting at $q=2^53$ are $q$ and $q+2$. Their midpoint $q+1$ rounds to $q$ under ties to even. Two pairings of $q+1$ and $q$ therefore cancel completely on subtraction. At least 54 significant binary digits suffice to retain the unit here. Widen both arguments before the products and the sum.

#example("tut_operators-5")

For a grid, scale depth in metres by a chosen depth $H_0$ and velocity in metres per second by $sqrt(g H_0)$. Specify the positive axis. Match cell weights and boundary terms. Try independent directions and use centred differences for nonanalytic operations. Widen the callbacks themselves if they have already lost significant digits.
