<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Checking a solver

Start with the physical prediction, its units and the allowed error. Use one
`check_*` function for one question, and read `result.data` before explaining a
failure. An unresolved comparison is missing evidence, never a success. Choose the
required rows before looking at any answer, and never widen a bound to pass.

Use `check_solver` with a fresh problem and state at each time. Give it a changing
independent solution, sampled away from a full period. The still-water depth `d`
is positive, the bed is `z = −d`, the total depth is `H = d + η` and the Fourier
coefficients are `fft(u)/N`. Observe every field that affects the motion.

Use the `horizontal_dimension` keyword of `SolverCapabilities` to count only horizontal axes.
Keep the two invariant keys distinct. The value of `volume` integrates
`H` and that of `excess_volume` integrates `η`. Give independent values in
`known` to detect a constant offset, and pass a sequence of values to
`check_conservation` when interior drift matters. Pass `precision_types`
to `check_solver` or `types` to `check_precision` when testing ladders that include
intermediate types such as `Double64`. Use `check_parity` for thread,
partition and device comparisons without scalar indexing, `check_adjoint`
for weighted inner-product pairing and Coriolis reciprocity, `check_derivative`
for directional tangents and `check_taylor` for higher-order Taylor jets.

## Choose a tutorial

Start with [sampling](docs/src/tutorial-phase.md), then [refinement](docs/src/tutorial-floor.md),
[operator checks](docs/src/tutorial-operators.md) and [solver reports](docs/src/tutorial-solver-report.md).
Run all five blocks of each script in order. The [agent guide](docs/agent/SKILL.md) gives the data
and error conventions. Reproduce the examples with `make tutorials`.

## Changing the library

Keep every call to WaterWaveBase in `src/solver.jl` (apart from the default
`RegimeValidityError` in `check_range`), so that the other comparisons serve
any code. Add to the tests a faulty example and a correct one for each new
comparison. Give each public name a signature, a meaning and a `jldoctest` that
stands alone. Run `julia -t 4 --project=. -e 'using Pkg; Pkg.test()'` here
to include the concurrent precision check. Run `make docs` and `make check`
after editing either edition.
