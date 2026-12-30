<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which checks complete a solver report?

A wave passes its elevation and velocity test yet comes back almost six per cent too low. Use a solver report to find the missing evidence and catch the loss.

Run these five blocks in order in a fresh Julia session with WaterWaveTestSuite, WaterWaveBase and the usual 256 bits for BigFloat. Allow twenty minutes. A failed prediction raises `AssertionError`. See [trial-solver-report](@manual) for the calculations.

## Predict the return

Combine two of Poisson’s standing modes a quarter wavelength apart ([Craik2004](@cite), pp. 6–7). Take a small gravity wave on deep water with dimensionless gravity one and wavenumber two. Over one wavelength the scaled elevation is `cos(2x − √2 t)` and its time derivative divided by `√2` is `sin(2x − √2 t)`. The period is `2π/√2`. See [Dean1991](@cite), pp. 62–63, 66 and 95–97.

Store elevation and scaled upward velocity in the two rows of a matrix. Its columns give the cosine and sine coefficients. Half the sum of their squares gives energy in units of its initial value, one. Reverse velocity at time three and advance for three more units. Predict zero error against the start with velocity reversed.

Give [`check_solver`](@ref) fresh states, times one and three and an absolute allowance of `0.04` per coefficient. The solver rotates twice through half the requested angle. The reference evaluates the full angle directly. Start with the declarations and the energy diagnostic switched off.

[tut_solver_report-1](@example)

The returned `Report` contains just the state and solution rows. Inspect `sr_min.unchecked` for the eight omissions and their reasons. An undeclared property such as preserving still water can be absent even from this dictionary.

## Require the evidence

Turn on the five flags of `SolverCapabilities`. Supply the independent energy in `known` and give it its own allowance in `budgets`. Energy, reversal and precision now have measurements. The reversal target keeps the first row and negates the second, as in [Hairer2002](@cite), p. 144.

The solver also claims to preserve rest and to be differentiable. Require a spatial shift and an order measurement as well. Predict four unresolved rows before running the block.

[tut_solver_report-2](@example)

An `:unresolved` row means a measurement is missing. It prevents [`passed`](@ref) from returning true. See [required](@manual) for the distinction between declarations and `required`.

## Let the crest leak away

Multiply both fields by `exp(−t/100)` during each leg. Keep every bound. The amplitude loss after three units is less than `0.04`. Energy is quadratic, so the outward energy loss and the return error both equal `1 − exp(−0.06)`. Read each measurement beside its bound.

[tut_solver_report-3](@example)

[The dotted profile marks the start. After velocity reversal at time three the wave clock runs back to zero while elapsed time reaches six. The damped crest returns 5.82 per cent low and has lost 11.31 per cent of its energy.](@animation:report_reversal)

The precision row fails too. More digits cannot remove damping. The energy row compares only the start and the end of the outward leg. Use [`check_conservation`](@ref) on a sequence to catch drift between them.

## Complete the report

Remove damping and tighten the field allowance to `32eps(T)`. Provide the four experiments in `extra`. Evolve zero, vary the initial amplitude and shift the wave by a quarter wavelength. The amplitude derivative equals the unit wave by linearity. Four shifts must restore both fields.

What can have a measured order when the time evolution is exact? Recover the upward speed at the origin at time one from elevations at `1 ± 1/n`. Halving the spacing should quarter this centred difference error ([Richardson1911](@cite), pp. 310–311, and [Roy2005a](@cite), pp. 134–136). The order belongs to the gauge estimate.

[tut_solver_report-4](@example)

[The table follows the nine rows of the full report. Absent rows were never requested. Missing evidence makes a requested row unresolved. Of the three damped errors shown, only the solution error lies below its bound. The dotted line marks equality.](@drawing:report_matrix)

The nine rows pass. Three entries remain in `sr_ok.unchecked`. This single mode has no spatial mesh to refine, no random seed to replay and no public module whose help to inspect. Record those limits alongside the result.

## Find the hidden rounding

Replace `sqrt(T(2))` by `T(sqrt(2.0))` in the solver alone. The latter widens an already rounded frequency. Keep the independent reference in the requested arithmetic ([Higham2002](@cite), pp. 17 and 38).

First jump from Float32 straight to BigFloat. A fixed `1e-12` accepts the remaining error. A bound computed in BigFloat rejects the same numbers. Then restore Float64 between them. Each step must reduce the error at least sixteenfold, so the plateau now fails even with the fixed allowance. Inspect `data.errors` in the precision row.

[tut_solver_report-5](@example)

[The shaded return leg ends at the original height only for the clean wave. The right panel compares the final outward errors without damping. The first two pairs coincide. Only the generic frequency gains the extra digits of BigFloat.](@drawing:report_precision_reversal)

The [precision errors](@data:tut_solver_report) give both paths. See [precision](@manual) for the two tests on these numbers.

For your own solver, fix units, signs, bounds and required rows first. Start afresh at every time and observe every active field. Compare with an independent moving solution and known invariants, then account for each omission in the [report](reports.md). Agreement checks the implementation of the chosen equations. Deciding whether those equations fit the sea is a separate question ([Roache1997](@cite), section on verification and validation, and [Oberkampf2010](@cite), pp. 170–171).
