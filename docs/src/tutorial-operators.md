<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which operator is wrong?

Separate a wrong adjoint from a wrong tangent by testing a two-field flux against both. This fifteen-minute experiment uses only WaterWaveTestSuite.

Run the five blocks in order in one Julia session with at least 54 bits of BigFloat precision. A failed script prediction raises `AssertionError`. See [trial-operators](@manual) for the calculations.

## Predict the pairing

Use dimensionless total depth and velocity, in that order. The smooth one-dimensional shallow-water flux takes the pair `(H,u)` to `(Hu,u²/2 + H)` (see [Whitham1974](@cite), p. 460, and [LeVeque2002](@cite), pp. 254–255). At the state `(2,3)` the tangent sends `(1,2)` to `(7,7)`. Pairing with `(2,−1)` gives seven. Compare `data.lhs` and `data.rhs`.

[tut_operators-1](@example)

[Each bar gives one component of the flux derivative. Both reach seven. The pairing doubles the first component and subtracts the second, also giving seven.](@drawing:flux_parts)

## Use the forward action twice

Replace the transpose with the original action. Predict the new right pairing of two and check the difference. See [adjoint](@manual) for weighted grids.

[tut_operators-2](@example)

## Let both actions share a mistake

Replace both by the same diagonal matrix. Their pairing agrees, yet the derivative of the flux exposes the missing coupling, as in the tangent and adjoint tests of [Farrell2013](@cite), p. C383. The complex step works here without subtractive cancellation because the flux is a polynomial with real coefficients, following [Lyness1967](@cite), pp. 202–203, and [Squire1998](@cite), pp. 110–111. See [derivative](@manual).

[tut_operators-3](@example)

[Reusing the forward action gives a gap of five. The diagonal model misses the tangent by four. The full pair passes both checks.](@drawing:tut_operators)

The [two measured discrepancies](@data:tut_operators) follow the three cases from left to right.

## Restore the couplings

Verify the tangent against the nonlinear map and the transpose against that tangent. Inspect `data.estimate` when the derivative check fails.

[tut_operators-4](@example)

[The trial matrix moves a fraction s of the way from the diagonal model to the full tangent. Its transpose passes every pairing here. The dotted gap between the tips closes only at full recovery.](@animation:flux_recovery)

## Recover a unit lost to rounding

At `2⁵³` a Float64 sum can absorb a unit under IEEE 754 round-to-nearest ties-to-even arithmetic (see [Goldberg1991](@cite), pp. 16–18, and [Higham2002](@cite), p. 41). Subtracting the two rounded pairings then hides the entire discrepancy. Supply a wider `inner` to form both products and sums at higher precision. See [trial-operators](@manual).

[tut_operators-5](@example)

For solver data, record total depth in metres and positive velocity along the chosen axis in metres per second. Scale by a reference depth and its gravity wave speed. Match cell weights and boundary terms, repeat with independent directions and choose centred differences for nonanalytic operations. A wider sum cannot repair a rounded callback result.

Next [assemble a solver report](tutorial-solver-report.md) or return to [parity and operators](operators.md) for separate input and output metrics.
