<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# What the comparisons establish

WaterWaveTestSuite checks specified observations against predictions and explicit tolerances. A passing row applies to the supplied wave, grid, times, precision and diagnostic. Validation against laboratory data additionally needs an independent measurement, calibration and an uncertainty budget.

## Reproduce the checks

Use Julia 1.10 or later. With the dependencies resolved in a clean checkout, run the following commands from the library directory.

```sh
julia --startup-file=no -t 4 --project=. -e 'using Pkg; Pkg.test()'
make tutorials
```

The [test workflow](.github/workflows/ci.yml) also shows how to run the suite with a local development dependency. The [documentation instructions](docs/README.md) cover `make measure`, `make docs` and `make check`.

## Evidence and limits

| Decision | Evidence | What else to check |
| --- | --- | --- |
| Does the wave move correctly? | The [comparison tests](test/comparisons.jl) sample a known mode, deliberately mistime it and expose changes in mean and amplitude. | Sample interior times and all active fields. A preserved energy can hide a phase error. |
| Is the error decreasing? | The same tests compare adjacent slopes, close counts, exact fractions and precision ladders in both directions. | Fix the grid and end time. Choose an independent floor before measuring order. |
| Does the solver meet its claims? | The [solver tests](test/solver.jl) exercise required rows, missing observations and separate volume conventions. | Read `report.unchecked` and choose separate budgets for unlike units. |
| Is the calculation reproducible? | The [parity tests](test/parity.jl) use a device mock that forbids scalar indexing. The [thread test](test/threads.jl) uses four workers at 64-bit BigFloat precision. | Repeat on the target hardware. A mock exercises transfers and comparison logic. |
| Are the derivatives consistent? | The [operator tests](test/operators.jl) include a periodic nonlinear wave, weighted adjoints, integer overflow, lost perturbations and a deliberately wrong derivative. | Try independent directions and widen ill-conditioned pairings. The callbacks must preserve information. |

The [tutorial checks](test/tutorials.jl) verify the five shared steps and figures for each lesson. The [test driver](test/runtests.jl) runs the README examples, doctests and Aqua checks. Rebuild the manual to inspect the numerical experiments and the derivations together.

An unresolved row supplies insufficient evidence. A failed row with `data.error` records an input or evaluation error. Inspect the stored measurements before changing the experiment.
