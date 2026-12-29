// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Can I reproduce the experiment? <practice>

The same equation and nominal step can produce different measurements if a constant was rounded on input, a random generator continued an earlier run, or a diagnostic changed the state. Each possibility calls for a different comparison.

== What improves with precision? <precision>

Give #name("check_precision") a function of the real type to test whether raising arithmetic precision lowers the error as expected when rounding dominates (see #cite(<Higham2002>,form:"prose",supplement:[p. 17])). By default the library runs it on the three-rung ladder `types = (Float32, Float64, BigFloat)`. Supply any strictly increasing ladder of two or more concrete floating-point types through `types`, for example `(Float32, Float64, Double64, BigFloat)` when `DoubleFloats` is loaded, or `(Float16, Float32, Float64)`, combining IEEE 754 binary formats (see #cite(<Goldberg1991>,form:"prose",supplement:[pp. 16–18])) with double-double and arbitrary-precision arithmetic (see #cite(<Bailey2005>,form:"prose",supplement:[pp. 54–56])). The library verifies that the spacing at one decreases strictly along `types` and that the real type of the returned elements matches each requested type. All $m$ fields are compared to the same high-precision reference. Denote their maximum errors in order by $e_1, …, e_m$. For positive denominators the measured value is
$ V = max(16 max_(1 ⩽ j ⩽ m - 1) e_(j+1) / e_j, e_m / ε). $
Read `data.types`, `data.errors` and `data.ratios` before trying to interpret a large value. The printed bound is one. The budget $ε$ belongs to the error at the finest type alone.

#proposition[For a ladder of $m ⩾ 2$ types, a pass implies $e_j > 0$ for every $1 ⩽ j ⩽ m - 1$, $e_m ⩽ 16^(1 - m) e_1$, and $e_m ⩽ ε$. In particular, $e_3 ⩽ e_1 / 256$ on the default three-type ladder and $e_4 ⩽ e_1 / 4096$ on a four-type ladder including `Double64`.]
#proof[For a zero denominator `check_precision` assigns the ratio zero if the numerator is zero and infinity otherwise. This is a scoring rule. Ordinary division by zero is undefined. Even when $V ⩽ 1$, a zero among the first $m - 1$ errors gives an unresolved verdict. In a pass every error $e_1, …, e_(m-1)$ is therefore positive and each successive ratio $e_(j+1) / e_j$ is at most $1 / 16$. Multiplying these $m - 1$ inequalities telescopes the intermediate errors and gives $e_m / e_1 ⩽ 16^(1 - m)$, hence $e_m ⩽ 16^(1 - m) e_1$. The last term in $V$ requires $e_m ⩽ ε$, including zero error for a zero budget.]

#example("precision")

The spacing at one is measured in the arithmetic of each run. With 53 bits, `BigFloat` and `Float64` both have spacing $2^(-52)$. With 32 bits the former has spacing $2^(-31)$, which is larger. Neither setting permits `BigFloat` to follow `Float64`. Fix the precision before computing the reference and leave it unchanged across worker threads.

At a third of a time unit the first mode involves an inexact input and a trigonometric evaluation. The reference uses the same precision as the last run. Agreement to $10^(-60)$ at the usual 256 bits is a demanding consistency test. A zero difference here gives no independent proof of sixty digits. The example solver ignores its second amplitude entirely. Give it a second mode of amplitude $0.1$ and the error is already visible at the start.

The factor sixteen demands four bits of improvement at each change. Choose a short calculation for which a discretisation or modelling error will not mask those bits. Construct fractions and constants in the requested arithmetic. Converting a rounded double to a wider type preserves its earlier error. For a genuine accuracy test compute a reference independently at still higher precision.

== Will the same forcing return? <replay>

In a tank with a prescribed random wavemaker there are two distinct experiments. One repeats a particular signal and follows one trajectory. The other estimates a mean over many signals. Begin with the first. If a supposed repeat uses another signal, even a correct deterministic evolution may look irreproducible.

For #name("check_repeatability") return an array from a fresh run with the supplied seed. The library makes two runs with this seed and one with the next, and saves their results $Y_1$, $Y_2$ and $Y_3$ in this order as `a`, `b` and `c` in `data`. Write $S_"same"$ for equality of $Y_1,Y_2$ under `isequal` with the same type of numbers in each field. Write $S_"new"$ for inequality of $Y_1,Y_3$ with identical axes and types. The count is
$ V=bb(1)_(¬ S_"same") + bb(1)_(¬ S_"new"). $

#proposition[The count is zero exactly when these two runs replay and the next seed produces a distinguishable result of the required form.]
#proof[The two summands are nonnegative and vanish precisely when the respective conditions hold. Their sum vanishes precisely when both do.]

#example("replay")

The desired forcing gives two opposite kicks and so injects no net momentum in this two-cell model. The example adds one to each kick. It is perfectly repeatable, with a sum of two instead of zero. A second check compares the sum with the initial zero momentum. The arithmetic involves two quantities of size at most two. An allowance of $10^(-14)$ comfortably covers their rounding and still detects the imposed offset.

Replay itself has zero allowance. It distinguishes signed zeros and requires finite observations. It does not compare storage bytes or ensure the same stream across Julia versions and devices. Choose enough samples to make accidental equality unlikely. A deterministic or quantised observable may legitimately agree for two seeds even if the hidden streams differ. Use a seed with a representable successor.

*What about the mean?* Suppose independent path observations have common mean $μ$ and variance $σ^2$. Expanding the centred square shows that their average over $m$ paths has variance $σ^2/m$, yielding the classical $O(m^(-1\/2))$ Monte Carlo sampling uncertainty analysed by #cite(<Caflisch1998>,form:"prose",supplement:[pp. 4–5]). Thus even a perfectly reproducible mean can differ appreciably from its expectation. Compare the change upon refining the step with sampling uncertainty, and check a second statistic such as a band energy. Replay tests only the deterministic state transition of a seeded generator and gives no distributional evidence, which calls for dedicated statistical testing as surveyed by @LEcuyer1992.

== Does taking a measurement change the wave? <state>

A measurement can erase a field. Two runs can also share a buffer. The function #name("check_state") tests both hazards with states $u,v$ from the same factory.

At the start and after advancing $u$, copy the observation before and after calling the diagnostic. Denote these pairs by $Y_(j,"before"),Y_(j,"after")$ for $j=0,1$. Let $I_"free"$ mean that the observation of $v$ agrees at both ends and that no array of its first observation overlaps in memory with an array of the first observation of $u$. The diagnostic must return finite numbers, arrays or tuples of them at both ends. Use `(;)` for no diagnostics. The count is
$ V=bb(1)_(¬ I_"free")+sum_(j=0)^1 bb(1)_(Y_(j,"after") ≠ Y_(j,"before")). $
A run from a damaged start, or one that blows up, has nothing more to tell. If the first diagnostic changes the field, or if the field is not finite after the advance, the check therefore stops there and fails with the value one.

#proposition[With stable observations a pass gives finite diagnostic values, $I_"free"$ and equality under `isequal` in both observed pairs.]
#proof[A nonfinite component fails before counting, and so does a check that stops early. Copies of ordinary numeric arrays preserve the earlier readings. Each mismatch adds one to $V$, so a zero count excludes every mismatch.]

#example("state")

The first observation hides the erased component. The second exposes it. The third diagnostic leaves the state intact but returns `NaN` and fails, blocking silent IEEE 754 exception propagation (see #cite(<Goldberg1991>,form:"prose",supplement:[p. 21]) and #cite(<Higham2002>,form:"prose",supplement:[pp. 41–42])). The final comparison catches the mutation independently since both components must grow by $t$. Reading a state must preserve it exactly.

Keep `observe` free of side effects. Let it return finite numbers in a nonempty array, in a slice of an array, or in a tuple of them with or without names. The library compares every array observed in $u$ with every array observed in $v$. It thus finds two overlapping slices even if they stand at different places and nobody has written to them. Two slices of one buffer without a common entry share nothing and pass. A buffer hidden in a type that is no array escapes this test, and is found only when its contents change. A mutation that is undone before the end escapes both comparisons. The two readings stand in `data.initial.values` and, unless the check stopped early, in `data.final.values`. Their physical correctness needs a separate comparison.

== Does the model know its limits? <model-range>

The Korteweg–de Vries equation, introduced by #cite(<Korteweg1895>,form:"prose",supplement:[pp. 422–423]), moves a small wave of wavenumber $k$ in water of depth $d$ at the linear dispersive speed $c=sqrt(g d)(1-(k d)^2\/6)$ (see #cite(<Whitham1974>,form:"prose",supplement:[p. 462])), valid only when both nonlinearity and $k d$ remain small in the shallow-water scaling clarified by #cite(<Ursell1953>,form:"prose",supplement:[pp. 685–686]). At $k d=5\/4$ this is about ten per cent slower than the wave in the tank, and beyond $k d=sqrt(6)$ the wave runs backwards. A program will compute both without a complaint. It should refuse them, and the refusal deserves a test like any other result.

Give #name("check_range") a set $cal(A)$ of inputs inside the range, the limit included, and a set $cal(B)$ outside. Write $cal(R) subset.eq cal(A)$ for the inputs that throw an error and $cal(S) subset.eq cal(B)$ for those that return a value, throw an error of another type or throw one without a word of explanation. The words are those of the field `message` or `msg` of the error or, without such a field, what its type prints when it is thrown. An error that prints only its name and its fields has no words. The type is `RegimeValidityError` of WaterWaveBase unless you name another one. The count is $V=abs(cal(R))+abs(cal(S))$ and its bound is zero. The two sets stand in `data.refused` and `data.accepted`.

#proposition[For nonempty $cal(A),cal(B)$ a pass means that every input of $cal(A)$ returned and every input of $cal(B)$ was refused with an error of the requested type that carries words of explanation. A solver that treats all inputs alike cannot pass.]
#proof[Both terms are nonnegative, so the count vanishes only if $cal(R)$ and $cal(S)$ are empty. A solver that accepts everything has $cal(S)=cal(B)$ and one that refuses everything has $cal(R)=cal(A)$. Neither set is empty.]

#example("range")

The first solver refuses waves above $k d=5\/4$. The second answers for all of them, and its speed at $k d=3$ is negative. The third stops at the right limit, but with the error of a square root, which tells the user nothing about water. Take the inputs outside close to the limit, since a wrong limit hides behind extreme values. The comparison cannot say whether the message helps, whether the limit is wise or whether an answer inside the range is right. A returned value can still be wrong or not a number, so compare a known wave inside the range as well. The #link("https://waterwavelab.org/docs/WaterWaveBase/waves.html")[pages of WaterWaveBase] list the errors of the usual models and help to choose the limit.

== Is the printed example true? <help>

A sign convention is often learned from a two-line example. If the depth of the bed below still water is $d>0$, a surface displacement $η$ gives total depth $H=d+η$. A positive displacement increases the water column. The following example describes that rule correctly while its implementation subtracts the displacement.

#example("help")

For #name("check_help") let $cal(E)$ be the names found by enumerating exports, excluding the module name. An absent name is undefined or has no matching help example. The routine looks for a fenced `jldoctest` block with a Julia prompt or a script followed by a `# output` line as above. For a re-export it also checks the defining module. Write $cal(M)$ for the set of absent names, which stands in `data.absent`.

#proposition[For nonempty $cal(E)$ a pass requires $abs(cal(M))=0$ and, if a runner was supplied, a return value identical to `true`. Together these conditions suffice for a pass.]
#proof[An empty export list is unresolved. Otherwise a runner must finish with `run(m) === true` before the count is tested. With no runner this step is skipped. The upper bound on the number of absent names is zero, so exactly the empty set passes.]

The first call finds the example. The second call returns a failure because the runner returns `nothing`. The third call checks the printed three against the computed one. The last call tests the water column at two levels against the defining formula. Small integers here give an exact comparison. For an approximate field test the unrounded result separately.

For a library, have the runner execute trusted examples in a clean environment. Return literal `true` only after all answers agree. A runner that always returns `true` proves nothing. The field `data.executed`, when present, says only that the runner was called.
