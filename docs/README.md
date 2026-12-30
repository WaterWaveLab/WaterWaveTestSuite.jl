<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Can I trust this wave?

The printed manual explains what each comparison measures. Short pages use the same examples and plots. Start at `build/index.html`, `build/manual.pdf` or `build/llms.txt` after building.

## Build the two editions

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this library or export `TOOL` with its absolute path. Follow the tool versions in the WaterWaveDocs README. The following commands run in the WaterWaveTestSuite directory with Julia 1.11 or later, Typst 0.15.1, Pandoc 3.7.0.2 and GNU Make available.

```sh
julia --startup-file=no --project="${TOOL:-../WaterWaveDocs}" -e '
  using Pkg
  Pkg.instantiate(; allow_autoprecomp=false)'
julia --startup-file=no --project=. -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.instantiate(; allow_autoprecomp=false)'
make docs
make check
```

The Make targets also work in this folder. The build runs the examples, tests the docstrings and typesets the results. Each program stands alone. For example, from the library directory run `julia --project=. docs/examples/report.jl`. Use trusted sources. The second target checks local links, anchors, shared material and the reading lists.

Run `make tutorials` to execute the four tutorials in separate Julia processes. Read [sampling](src/tutorial-phase.md), [refinement](src/tutorial-floor.md), [operators](src/tutorial-operators.md) and [solver reports](src/tutorial-solver-report.md) in that order. Each script has five blocks separated by `##`. Keep its variables alive across the five blocks. The pages and [manual chapter](manual/tutorials.typ) share these blocks and their printed results.

## Repeat the measurements

Run `make measure` before the two targets to regenerate the data, drawings and animations from the equations of the book. This additional target requires Python 3 with NumPy, Matplotlib and Pillow. Install gifsicle to compress the animations. The data and drawings are included so that a normal build needs neither. The plotting style is supplied with the scripts.

The tutorial scripts supply the phase errors for one and two extra turns in `data/tut_phase.csv`, the mode errors and single precision floor in `data/tut_floor.csv` and the pairing and tangent errors in `data/tut_operators.csv`. The operator cases use the forward action twice, a diagonal pair and the full pair in that order. The solver report in `plots/tutorials.jl` writes the final field errors for each scalar type to `data/tut_solver_report.csv`. Its two columns of errors compare a frequency computed in that type with one rounded first to double precision.

The columns of `data/sample.csv` give time and two dimensionless elevations. The columns of `data/refine.csv` give step count, the errors in single and double precision, and the leading error. The columns of `data/drift.csv` give time, step and absolute relative energy change in double precision. Those of `data/steps.csv` give the step at fixed time 64, the absolute relative changes in single and double precision and the leading prediction. The columns of `data/derivative.csv` give step size and group-speed errors for forward, centred and complex-step estimates of linear gravity-wave dispersion at `k = 1`, and `data/taylor.csv` gives the Taylor remainders for orders one to three and a biased tangent. The figures use dimensionless variables.
