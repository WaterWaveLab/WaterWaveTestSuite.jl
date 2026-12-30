<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaterWaveTestSuite.jl

How closely does a numerical wave follow the predicted motion? Fifteen
comparisons report a measurement, a bound and a verdict, plus a combined
solver check. Use individual checks with ordinary functions and arrays, start
with the [examples](https://waterwavelab.org/docs/WaterWaveTestSuite/), or read
the [book](https://waterwavelab.org/docs/WaterWaveTestSuite/manual.pdf).

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add(["WaterWaveTestSuite", "WaterWaveBase"])
```

From then on start Julia with `julia --project=@WaterWaveLab`.

## A first check

A rotating wave returns to its start after `2π` time units. A solver that
does nothing agrees there. Check two earlier times, reverse the motion by
conjugation and compare the energy with one half.

```julia
using WaterWaveBase, WaterWaveTestSuite, Test

struct Wave end
WaterWaveBase.capabilities(::Wave) = SolverCapabilities(
    horizontal_dimension = 1, domain_type = PeriodicBoxDomain,
    conserves_energy = true, time_reversible = true)
WaterWaveBase.evolve!(u, ::Wave, t) = (u .*= cis(t))
WaterWaveBase.reverse_flow!(u, ::Wave) = (u .= conj.(u))
WaterWaveBase.conserved_quantities(::Wave, u) = (energy = sum(abs2, u) / 2,)

make(T) = (Wave(), Complex{T}[1])
exact(T, t) = [complex(cos(t), sin(t))]
report = check_solver(make; times = (1//3, 1), exact, atol = 16eps(),
                      known = (energy = 1//2,), required = (:reversal,))
println(report)
@test passed(report)
```

Here `16eps()` allows for rounding in two short rotations of unit amplitude.
Each component needs two products and a sum as well as the trigonometric
functions. Choose a budget before running, including time and grid errors.

## How to read an answer

Each row gives `name`, `verdict`, `value`, `bound`, `reason` and the observations
in `data`. The bound is a minimum for an order or decay rate and a maximum
otherwise. Only `:pass` satisfies `passed`. A verdict of `:unresolved` means
the evidence is insufficient. A report is a vector of results.
Its dictionary `report.unchecked` lists omitted checks and explains why.

| Question | Comparison |
|---|---|
| Does the wave arrive on time? | `check_solution(times, solve, exact; atol)` |
| How fast do errors fall? | `check_order(steps, errors, p)` or `check_resolution(points, errors; rate)` |
| Is energy correct and steady? | `check_conservation(initial, final; known, atol)` or `check_conservation(values; known, atol)` |
| Can motion be reversed? | `check_reversal(u, advance!, reverse!; atol)` |
| Does a symmetry or group commute? | `check_symmetry(u, advance, reflect; order, atol)` or `action, params` |
| Does higher precision help? | `check_precision(solve, reference; types, atol)` along any precision ladder |
| Do equal seeds repeat? | `check_repeatability(path, seed)` for deterministic replay |
| Does observation alter state? | `check_state(make, advance!, diagnose)` for finite, isolated fields |
| Are out-of-range waves refused? | `check_range(solve, inside, outside; error)` |
| Do threads or devices agree? | `check_parity(a, b; atol, same_type, bitwise)` or a configuration sweep |
| Does an adjoint match? | `check_adjoint(forward, adjoint, v, w; inner, atol)` |
| Does a tangent match? | `check_derivative(f, u, v, df; method, steps, atol)` |
| Does a Taylor jet match? | `check_taylor(f, u, coefficients; steps, atol)` along a ray or series |
| Do documented examples run? | `check_help(m; run)` checks docstrings and executes examples |
| Does a whole solver pass? | `check_solver(make; times, exact, atol, precision_types)` |

## What makes a solver pass?

Give `check_solver` a fresh problem and state for each run. Supply an independent
moving solution and at least two increasing positive times. Every returned row must pass.
See [solver reports](https://waterwavelab.org/docs/WaterWaveTestSuite/reports.html)
for required checks and separate budgets.
The [refinement page](https://waterwavelab.org/docs/WaterWaveTestSuite/refine.html)
shows how to measure order without a solver interface.

## Which errors are caught, and which are not?

A zero mean hides its loss. A repeated seed can reproduce the wrong variance.
Choose a wave that exposes the [suspected error](https://waterwavelab.org/docs/WaterWaveTestSuite/problems.html).

Try the four tutorials, from [sampling](https://waterwavelab.org/docs/WaterWaveTestSuite/tutorial-phase.html)
through rounding and adjoints to [a complete solver report](https://waterwavelab.org/docs/WaterWaveTestSuite/tutorial-solver-report.html).
Run `make tutorials` to replay them.
See [validation](VALIDATION.md) and [support](SUPPORT.md).

## Checks and licence

To test this checkout, run the following command from the root of the repository.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

Dr. Denys Dutykh releases WaterWaveTestSuite under the [MIT licence](LICENSE).
