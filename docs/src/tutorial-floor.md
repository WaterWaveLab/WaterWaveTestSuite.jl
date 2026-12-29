<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Which refinements still measure order?

Decide whether three fine runs support second order, then repeat them at higher precision. This ten-minute experiment uses only WaterWaveTestSuite.

Run all five blocks in one Julia session. The reference is the unit-frequency mode from [the first tutorial](tutorial-phase.md). Time and mode amplitude are dimensionless. A failed script prediction raises `AssertionError`.

## Predict a ratio

The implicit midpoint rule conserves quadratic invariants exactly (see [Hairer2002](@cite), p. 101) and advances the phase by `2 atan(1/(2n))` per step. Evaluate the final rotation directly to isolate phase error from repeated multiplication. The leading error at unit time is `1/(12n²)`, so doubling the count should divide the error by four, matching the classical deferred-limit scaling of [Richardson1911](@cite), pp. 310–311, and the observed order-of-accuracy test of [Roy2005a](@cite), pp. 134–136. See [trial-floor](@manual) for the derivation.

[tut_floor-1](@example)

[Each marker gives the numerical value minus the exact value at one of sixteen steps. A phase lag leaves both components too large at unit time.](@drawing:midpoint_components)

## Locate the last useful count

The default floor is `64eps(T)` for unit-scale observations, keeping observed order estimates well above finite-precision rounding (see [Higham2002](@cite), pp. 37–41, and [Roy2005a](@cite), p. 136). The check needs three consecutive initial errors above it. Inspect `data.floor` and `data.used`. See [slope](@manual) for the full rule.

[tut_floor-2](@example)

[Each curve follows one single precision run. The final circle enters the shaded band when the error falls below the floor. The vertical scale is linear near zero and nearly logarithmic at large ratios.](@animation:midpoint_floor)

## Keep only the finest runs

Predict the number of usable slopes for counts 64, 128 and 256. A verdict of `:unresolved` means that these observations cannot establish the order.

[tut_floor-3](@example)

[The two precisions give nearly the same errors. Only the first three Float32 points clear the dotted floor and count towards the measured order.](@drawing:tut_floor)

The [measured errors and floor](@data:tut_floor) use the same counts as the script.

## Change the arithmetic

Repeat the same comparison in double precision. Inspect both entries in `data.slopes`. A successful comparison bounds the smallest slope, with the threshold in `bound`.

[tut_floor-4](@example)

## Move the reference clock

Shift only the last reference time by 0.001. An error that rises above the floor again must trigger `:fail` even when the early slopes are excellent.

[tut_floor-5](@example)

For a solver run, record the common final time in seconds, keep the spatial grid and coordinates fixed, and compare the same scaled fields. Estimate a floor independently for other scales. Check the absolute error too. A method can converge to the wrong equation.

Next [test the operator behind the solver](tutorial-operators.md).
