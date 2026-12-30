---
name: water-wave-test-suite
description: Check a Julia wave solver against known motion, refinement laws, conservation, adjoint pairings and directional derivatives with WaterWaveTestSuite.
---
<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Check a numerical wave

Use Julia 1.10 or later with WaterWaveTestSuite in the active environment. Establish units, coordinate signs, sample times and absolute budgets before computing a result. Use total depth `H = d + η` with the bed at `z = −d` and positive elevation upwards. Scale fields separately before combining them under one tolerance.

## Start with an independent prediction

```julia
using WaterWaveTestSuite
times = [0.0, 0.5, 1.0]
trial(t) = cis(-(1 + 2π)*t)
row = check_solution(times, trial, t -> cis(-t); atol=1e-12)
@assert row.verdict == :fail
@assert row.data.times[argmax(row.data.errors)] == 0.5
```

This dimensionless wave has the correct energy and a timing error. Replace the trial with fresh solver states, preserve the reference and compare all active fields. Use `check_conservation` with a known value and interior observations as a separate test.

## Choose the next check

Work through [sampling](../src/tutorial-phase.md), [the rounding floor](../src/tutorial-floor.md), [operators](../src/tutorial-operators.md) and [solver reports](../src/tutorial-solver-report.md). Keep the five steps of each lesson together in one session. The operator lesson assumes at least 54 BigFloat bits. The report lesson also needs WaterWaveBase and uses the default 256 BigFloat bits.

Hold the grid and physical end time fixed for `check_order`. Inspect `data.used`, `data.floor` and `data.slopes`. Supply `types` to `check_precision` or `precision_types` to `check_solver`. Every spacing at one must decrease. Establish the precision before launching workers.

Test an adjoint with the actual quadrature weights. For floating vectors, a wider `inner = (a, b) -> sum(conj.(big.(a)) .* big.(b))` can reveal a discrepancy lost to cancellation. Verify the tangent independently against the nonlinear map. A complex step requires a real analytic map that preserves imaginary perturbations.

## Interpret the result

Read `name`, `verdict`, `value`, `bound`, `reason` and `data`. Use `passed(row)` to decide success. A missing measurement leaves the error unknown. The verdict `:unresolved` calls for new evidence. Individual checks capture evaluation exceptions in `data.error` on a failed row. Invalid report arguments may throw `ArgumentError`. Inspect `report.unchecked` and retain the inputs and the measured discrepancy with each result.

See [validation](../../VALIDATION.md) for the test commands and the limits of these comparisons.
