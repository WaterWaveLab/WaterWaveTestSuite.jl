// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which checks must pass? <report>

The function #name("check_solver") uses WaterWaveBase to ask a solver about the motion it implements, assembling the quantitative code-verification checks surveyed by #cite(<Roache1997>,form:"prose",supplement:[pp. 124–125]), #cite(<Roy2005a>,form:"prose",supplement:[pp. 134–136]), and #cite(<Oberkampf2010>,form:"prose",supplement:[pp. 170–171]). Its first argument builds a fresh problem and state in the requested precision. The motion is compared with an independent answer `exact(T,t)`. For a state of type `AbstractWaveState` the report reads the surface elevation, and it takes any other state, such as an array or a tuple of arrays, as it is. To compare something else, pass a function `observe(problem, state)`. Give at least two strictly increasing positive times. The library adds zero and starts afresh at each time. At zero it observes the initial state directly. Test a zero-duration call to `evolve!` separately. Set `atol` to a number or a function `atol(T)` of the precision. Unlike a single comparison, this function stops with an `ArgumentError` when a time or a tolerance in its call is not valid, or when a name in `budgets` or `extra` does not fit the rows of the report. If the states fail their own check, the report ends with that row.

== Can an entire report be deceived? <all>

#example("report")

Here the horizontal dimension counts the single horizontal coordinate of the standing mode. The state holds its complex amplitude. Conjugating the amplitude reverses velocity. The exact solution follows from @mode and its initial energy is one half. The small allowance covers arithmetic at these times. The solver itself uses the wrong frequency on the cover.

For the first schedule the report contains four passing rows. The diagnostic leaves the state alone, the energy has the right value, velocity reversal works and the numerical fields match the reference at the chosen times. Even the safeguard against invisible motion succeeds. The wave at time one differs from its start by $2 sin(1/2)$, much more than the tolerance. A second schedule adds a single time. The solution row now fails, while the other measurements agree.

The program prints only the result of `passed(report)` and the names and verdicts of rows that did not pass. Print the report itself for a table of measured values and bounds. Read each row's `data` for unrounded values. The omitted checks stand in `report.unchecked`, each with the reason.

== What exactly is required? <required>

#proposition[For a report returned by the library, `passed(report)` holds exactly when there is a solution row and every returned row passes. Both the computed observations and the references must have moved by more than the budget from their respective starts.]
#proof[The predicate searches the vector for a solution row and takes the conjunction of all its verdicts. Without a reference that row is unresolved. After a successful comparison the library computes
$ M(X)=max_j norm(X(t_j)-X(0))_∞. $
If the smaller of the two excursions is at most the budget, an unresolved motion row is added. Failure of the initial state check stops the experiment before a solution row is available.]

#example("gate")

This solver does nothing. The first schedule happens to sample complete periods, and only the motion row prevents a pass. The second samples half a period and exposes the missing evolution. Both omit the requested spatial study.

*Automatic comparisons.* The report advances one state to the last time, applies the test of @state and compares the conserved quantities at the two ends. Return them as a named tuple of finite values. The names in this tuple, those in `known` and a declared conservation of energy or momentum each give a row. The row for `volume` is called `conservation.volume`, and so on. A value missing at one of the two ends makes its row unresolved. Check intermediate drift separately with the sequence form of #name("check_conservation"). A declaration of time reversibility requests the check of @return with two legs as long as the last time. A declaration of arbitrary precision requests the check of @precision at that time against a reference of high precision, using `precision_types = (Float32, Float64, BigFloat)` by default or any strictly increasing ladder (such as one including `Double64`, see #cite(<Bailey2005>,form:"prose",supplement:[pp. 54–56])) supplied via `precision_types`. Choose a time that all requested types can represent.

*A sea without a formula.* Return from `exact` the fields of a run with a much smaller step, or of another solver, or add an analytic source term through the Method of Manufactured Solutions so every term in the discrete operator is verified against a known smooth field (see #cite(<Roache2002>,form:"prose",supplement:[pp. 4–5]) and #cite(<Roy2005a>,form:"prose",supplement:[pp. 136–137])). The solution row then measures how far the two runs agree. An error common to both runs stays hidden, and a wrong equation is such an error. Test a wave with a formula first.

*Additional comparisons.* Give each result in `extra` its own name. Passing a conservation result as `order` or duplicating a row raises an error. List indispensable names in `required`. Each of the declarations `well_balanced`, `discrete_reciprocity`, `differentiable`, `gpu_capable`, `variable_bed`, `moving_bed`, `overturning` and `surface_tension` requires a result under its own name in `extra`. The library itself has no comparison with one of these names. Under these eight keys, and only there, you may therefore give the result of any comparison, and its row takes the name of the key: for example #name("check_parity") for `gpu_capable`, #name("check_adjoint") for `discrete_reciprocity`, #name("check_derivative") or #name("check_taylor") for `differentiable`, and #name("check_solution") for `well_balanced`. Choose an experiment that tests the property. A missing required name gives an unresolved row. A supplied failure always counts.

== A complete experiment on four cells <tank>

Consider a periodic channel divided into four unit cells, discretising the one-way linear transport equation of #cite(<Whitham1974>,form:"prose",supplement:[p. 6]) and #cite(<LeVeque2002>,form:"prose",supplement:[pp. 17–18]). In a time unit the water profile is carried exactly one cell to the right. We ask only for integer times. The initial total depth $H$ is two in the first cell and one elsewhere. The excess over the still-water depth $d=1$ is a single unit pulse. Its location gives an independent reference without calling the numerical translation routine.

#example("accept")

The total volume per unit width is five. Its excess over still water is one. Interchanging the two in `known` would fail the volume row even though the numerical transport preserves both perfectly. The first and third times locate the pulse on opposite sides of its starting cell. An advance in the wrong direction would therefore fail. The separate symmetry comparison uses the same solver and an independent copy of the state.

One tolerance serves the depth and the volume here, since the shifts are permutations and the small sums are exact. In general an elevation, a volume and an energy have different units. Let `atol` speak for the field and give an invariant its own allowance by name, as in `budgets=(volume=1e-9, energy=1e-6)`. Such an allowance may be a function of the precision too. Give an allowance only to a quantity that has a row in the report. When one observation joins several fields, divide each by its scale from @budget first. A row supplied through `extra` retains its own budget.

The last line lists what the experiment leaves open. The pass certifies the returned comparisons on this four-cell orbit. It gives no information about transport of a smooth crest between cells, a collision of two pulses or a moving bed. Choose a new initial state and a new observation for each of those questions.
