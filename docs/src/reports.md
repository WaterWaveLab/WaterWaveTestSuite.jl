<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read a solver report

Decide which checks a solver must pass and identify missing evidence in its report. Use [`check_solver`](@ref) for a [WaterWaveBase solver](https://waterwavelab.org/docs/WaterWaveBase/solver.html) with an independently known motion.

Follow [a wave out and back](tutorial-solver-report.md) to see a passing report omit eight checks, then require the missing evidence.

## What counts

Return a fresh problem and state from `make(T)`. Use at least two distinct increasing positive times. The library adds zero by reading the initial state directly. Test `evolve!` for zero duration separately. Supply `exact(T, t)` in the units and layout of what is observed. This is the surface elevation of an `AbstractWaveState` and the state itself otherwise. Pass `observe(problem, state)` to compare something else. Give the allowed error in `atol`, a number or a function `atol(T)`, and name in `budgets` the invariants that need another one, for example `budgets=(energy=1e-6,)`. Both paths must move farther than the tolerance from their starts.

The report starts afresh for each duration in `evolve!(state, problem, duration)`. Use `check_solution` separately for a lake at rest. For a short unit rotation try `atol = T -> 16eps(T)`. A fixed allowance from double precision can hide a rounded constant in `BigFloat`. Evaluate the reference separately in each requested type.

[report](@example)

The same solver passes when integer times hide its error. For the hierarchy of quantitative code-verification tests, see [Roache1997](@cite), pp. 124–125, [Roy2005a](@cite), pp. 134–136, [Oberkampf2010](@cite), pp. 170–171, and [report](@manual).

## Require the missing evidence

The report checks invariants at the start and the last time only. Test intermediate drift separately. Return finite diagnostics from `conserved_quantities` in a named tuple. Give every result in `extra` its own name, for example `extra=(order=r,)` for an order check. A duplicate key or a conservation check labelled `order` raises an error. Eight declarations of a solver have no comparison of the same name in the library: `well_balanced`, `discrete_reciprocity`, `differentiable`, `gpu_capable`, `variable_bed`, `moving_bed`, `overturning` and `surface_tension`. A solver that makes one of them needs an experiment of yours. Give its result in `extra` under the name of the declaration, for example [`check_parity`](@ref) for `gpu_capable`, [`check_adjoint`](@ref) for `discrete_reciprocity`, [`check_derivative`](@ref) or [`check_taylor`](@ref) for `differentiable`, and [`check_solution`](@ref) for `well_balanced`. Put other indispensable names in `required`. A declared or required row with no measurement is unresolved. See [required](@manual) for the rules.

The report is a vector of comparisons with a dictionary `report.unchecked`, which says why a check is missing. Its names are `conservation`, `reversal`, `precision`, `order`, `resolution`, `symmetry`, `repeatability` and `help`.

An empty named tuple `(;)` suffices when there are no invariants. Otherwise supply independent targets in `known`. Every named quantity gets a row. Declaring conservation of energy or momentum makes the corresponding value compulsory. Use `volume` for integrated total depth and `excess_volume` for integrated elevation. Reversal and higher precision are checked when declared, both for the last time; pass `precision_types` to customize the precision ladder (for example to include `Double64`, see [Bailey2005](@cite), pp. 54–56).

[gate](@example)

A report passes only with a solution row and all returned rows passing. A missing optional comparison can coexist with success. Read [required](@manual) for the automatic rows and their limits.

## A passing transport experiment

The four unit cells have total depths `H = [2, 1, 1, 1]` and still-water depth `d = 1`, discretising the periodic linear transport equation of [Whitham1974](@cite), p. 6, and [LeVeque2002](@cite), pp. 17–18. Compare the pulse location with an independently indexed reference and require the translation check.

[accept](@example)

See [tank](@manual) for the meaning of this pass and the comparisons it leaves open. A report on a nonlinear wave, and one on the same solver with a wrong sign, stand in [a first solver](https://waterwavelab.org/docs/WaterWaveBenchmarks/first-solver.html).
