<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# WaterWaveTestSuite.jl

Test whether a numerical wave has the right phase, amplitude and speed between the times when it looks correct. Each comparison answers one question about the observations you supply.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add(["WaterWaveTestSuite", "WaterWaveBase"])
```

Start Julia with `julia --project=@WaterWaveLab` for the examples.

## A wrong wave that passes

A standing wave on deep water (derived from linear surface-wave theory by Poisson in 1818, see [Craik2004](@cite), pp. 6–7, and [Dean1991](@cite), pp. 86–87) makes one extra cycle per unit time. Look at the elevation at one antinode at integer times. Then add a measurement halfway through the first interval.

[The exact and erroneous elevations agree at the three circles. Time and elevation are dimensionless.](@drawing:sample)

[sample](@example)

The program tests the complex amplitude, so it sees velocity as well as elevation. Look for the largest discrepancy in `r.data.errors` and read the time at the same index in `r.data.times`. The derivation and a way to choose the sampling times are in [sampling](@manual).

## Four decisions before trusting a run

Choose [when to sample](tutorial-phase.md) in five minutes. Spend ten minutes finding [which refinements still measure order](tutorial-floor.md). Then take fifteen minutes to [separate a wrong adjoint from a wrong tangent](tutorial-operators.md). Finish with a twenty-minute experiment on [which checks complete a solver report](tutorial-solver-report.md). Run each tutorial in a fresh Julia session. The first three use only WaterWaveTestSuite. The fourth also uses WaterWaveBase.

## Choose the observation before the run

| Suspected mistake | Start here | Independent comparison |
| --- | --- | --- |
| Wrong sign or speed | [Motion](motion.md) | Both fields at interior times |
| Too large a step or too few points | [Refinement](refine.md) | An absolute error budget |
| Spurious growth | [Energy](motion.md) | Drift at intermediate times |
| A rounded constant or a hidden random stream | [Arithmetic and state](practice.md) | Precision ladder or replay |
| A model used outside of its range | [Limits](practice.md) | Waves on both sides of the limit |
| Thread or device drift, wrong adjoint or tangent | [Parity and operators](operators.md) | Parity, adjoint, derivative or Taylor jet |
| A missing physical test | [Solver reports](reports.md) | A required row |

Use previously chosen scales for each field. Give `atol` in the units of the resulting observations. The result holds `name`, `verdict`, `value`, `bound`, `reason` and `data`. Only `:pass` makes [`passed`](@ref) true for a row. A missing measurement gives no evidence of agreement. A single comparison never stops your program. If it refuses an input or meets an error in your solver, the row fails and keeps the error in `data.error`. A solver report stops with an `ArgumentError` when its times, allowances or names do not fit.

The [two waves](models.md) of the examples are derived from linear theory. For the broader distinction between quantitative code verification and physical model validation, see [Roache1997](@cite), pp. 124–125, and [Oberkampf2010](@cite), pp. 170–171. For a complete call see the [public names](reference.md). If the verdict is unexpected, [check what was measured](problems.md).
