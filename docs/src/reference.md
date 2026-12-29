<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Find the call, arguments and an example for each comparison.

## Where is the evidence?

Read the following fields in `r.data` after a completed comparison. Inspect `r.reason` and any `data.error` first if a call failed.

| Call | Data to inspect | What can escape |
| --- | --- | --- |
| `check_solution(times, solve, exact; atol)` | `times`, `errors`, `fields`, `reference` | An error between samples |
| `check_order(steps, errors, order)` | `levels`, `slopes`, `used`, `floor` | A large absolute error |
| `check_resolution(points, errors; rate)` | `errors`, `slopes`, `rate` | A bias in the observable |
| `check_conservation(a, b; atol)` or `(values; atol)` | `initial`, `final`, `drift`, `worst_index` | A wrong scale without `known` |
| `check_reversal(u, advance!, reverse!; atol)` | `twice`, `target`, `finish` | A wrong frequency |
| `check_symmetry(u, advance, transform; atol)` | `a`, `b`, `closure`, `composition` | An advance that does nothing |
| `check_precision(solve, reference; atol, types)` | `types`, `errors`, `ratios`, `atol` | A common bias |
| `check_repeatability(path, seed)` | `same`, `changed`, `seed` | A wrong distribution |
| `check_state(make, advance!, diagnose)` | `initial`, `final`, `independent` | A buffer hidden in a type that is no array |
| `check_range(solve, inside, outside; error)` | `refused`, `accepted` | A limit in the wrong place |
| `check_parity(ref, cand; atol, bitwise)` | `configurations`, `errors`, `exact` | A shared mistake across devices |
| `check_adjoint(apply, adjoint, v, w; inner, atol)` | `lhs`, `rhs`, `magnitude` | A mistake in the kernel of `(v, w)` |
| `check_derivative(F, u, v, dv; steps)` | `remainders`, `slopes`, `estimate` | A mistake orthogonal to `v` |
| `check_taylor(F, u, v, jet; steps)` | `zero_error`, `remainders`, `slopes` | Higher-order errors past `p` |
| `check_help(m)` | `exports`, `absent`, `executed` | A printed answer that was never tested |

For `check_solver(make; times, atol, exact)`, use a number or `atol(T)`, optionally set `precision_types` for extended-precision ladders, and read the individual rows and `report.unchecked`. The allowance `atol` belongs to the observed field. Give an invariant in other units its own by name, as in `budgets=(energy=1e-6,)`. Reserve part of each allowance for the reference as in [budget](@manual). Every comparison below follows standard numerical verification and floating-point principles, see [Roache1997](@cite), [Higham2002](@cite) and [Oberkampf2010](@cite), with primary sources listed in the bibliography at the end of this page.

## Verdicts and reports

```@docs
WaterWaveTestSuite.WaterWaveTestSuite
passed
check_solver
```

## Motion and refinement

```@docs
check_solution
check_order
check_resolution
check_conservation
check_reversal
check_symmetry
```

## Arithmetic and observation

```@docs
check_precision
check_repeatability
check_state
check_range
check_help
```

## Parity, adjoints and derivatives

```@docs
check_parity
check_adjoint
check_derivative
check_taylor
```
