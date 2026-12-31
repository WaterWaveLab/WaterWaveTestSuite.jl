<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.4

Collect Linux stable test coverage via `Pkg.test(coverage = true)` with Codecov
upload in GitHub Actions and prepare untagged registration for Julia's `General`
registry.

## 0.1.3

- Add a fourth five-act worked tutorial (`tutorial-solver-report`, synchronized between the online documentation and the Typst manual) demonstrating complete solver verification reports with `check_solver`, declared capability gaps, conservation and time-reversal defect detection, precision-ladder rounding traps, two static vector illustrations (`report_matrix` and `report_precision_reversal`), and a synchronized 49-frame animation (`report_reversal`).

## 0.1.2

- Add three new static SVG illustrations (`mode_samples`, `midpoint_components`, and `flux_parts`) and three synchronized animations (`phase_turn`, `midpoint_floor`, and `flux_recovery`) as looping GIFs for the online documentation paired with static multi-panel key-frame SVG montages in the Typst manual across all three tutorials (`tutorial-phase`, `tutorial-floor`, and `tutorial-operators`).

## 0.1.1

- Add verified primary bibliographic citations across all public Julia docstrings (`src/**/*.jl`), online pages, tutorials, model catalogue entries, and the 48-page PDF manual (`refs.bib` expanded from 8 to 31 verified works), linked directly to the permanent sidebar Bibliography.
- Include the standard `TagBot` workflow for Julia General registry releases.

## 0.1.0

- Follow three worked tutorials on sampling times, the rounding floor and testing an adjoint alongside a tangent.
- Preserve exact mixed real errors in solution verdicts, widen integer pairings and reject vanished derivative perturbations.
- Compare precision spacings at their active settings and evaluate refinement slopes without changing the default precision.
- Compare numerical and exact fields at several times with `check_solution`.
- Estimate temporal convergence from errors or successive solutions with `check_order`.
- Test algebraic or exponential convergence under grid refinement with `check_resolution`.
- Compare an invariant at two times or across a recorded trajectory and optionally against a known value with `check_conservation`.
- Test a round trip and a double reversal with `check_reversal`.
- Test whether advancing and a discrete finite-order transformation or a continuous Lie-group action commute with `check_symmetry`.
- Compare any strictly increasing precision ladder against one high-precision solution with `check_precision`.
- Verify exact replay and sensitivity to a change of seed with `check_repeatability`.
- Check for nonfinite fields, shared storage and changes caused by diagnostics with `check_state`.
- Check that a solver accepts the waves inside its range and refuses the others with `check_range`.
- Compare results across threads, partitions, backends or host and device arrays with bulk transfer and optional element-type or bitwise checks with `check_parity`.
- Verify discrete adjoint pairing and linear reciprocity with standard or weighted inner products using `check_adjoint`.
- Check directional derivatives by second-order Taylor remainders or complex-step, centred and forward finite differences with `check_derivative`.
- Verify higher-order Taylor jets along rays and truncated power series in remainder-order or exact-polynomial mode with `check_taylor`.
- Find missing public help and examples and optionally run the examples with `check_help`.
- Collect applicable comparisons and reasons for omissions in one report with `check_solver`, including custom `precision_types`.
- Query the verdict of a comparison or solver report with `passed`.
- Read about the two waves of the examples, the standing wave of a tank and the wave of an advection equation, on the page of models, each with its equation, exact solution and source.
