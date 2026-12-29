// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= The wave between samples <sampling>

Consider a small standing wave in deep water, first derived from linear surface-wave theory by Poisson in 1818 (see #cite(<Craik2004>,form:"prose",supplement:[pp. 6–7]) and the textbook treatment in #cite(<Dean1991>,form:"prose",supplement:[pp. 86–87])). Use $1/k$ for length and $1/sqrt(g k)$ for time. The still surface is $z=0$ and $z$ increases upwards. For the mode $cos x$ let the surface displacement be $a q(t) cos x$. A velocity potential $a v(t) e^z cos x$ solves the Laplace equation below the surface and decays with depth. In linear theory the vertical velocity at $z=0$ moves the surface and the pressure condition there gives
$ q'=v, quad v'=-q, quad Z=q+i v, quad Z'=-i Z. $ <mode>
The small amplitude $a$, counted in units of $1/k$ as well, has been divided out of both observations. In these units $v$ is the potential of the surface at the crest of the mode and also its vertical velocity there. A wave released from rest with $q(0)=1$ has $Z(t)=cos t-i sin t$. We can thus test a solver at any time, without using any of its machinery to predict the answer.

== When is a wrong frequency invisible? <alias>

The two waves of @fig-sample agree at every observed time. This happens for a whole family of frequencies.

#proposition[For a mode of angular frequency $ω$ and initial complex amplitude one, a frequency error $δ$ gives an absolute error
$ E(t)=2 abs(sin((δ t)/2)). $
At times $j Δ t$ with integer $j$, any $δ=2π m/(Δ t)$ with integer $m$ is invisible. A halfway sample detects every odd $m$ with error two.]
#proof[Factor the difference of exponentials into a factor of modulus one at their mean phase and the difference $e^(-i δ t/2)-e^(i δ t/2)$. Its modulus gives the formula. Substitution of $t=Δ t/2$ gives $2 abs(sin(m π/2))$.]

#example("sample")

The two curves of @fig-sample are the real parts of these paths. At integer times even the full complex field agrees up to rounding. The allowance $10^(-12)$ is generous for a handful of double precision operations on phases below 15. It is tiny beside the predicted discrepancy of two. The first printed error is rounding alone, since the two exact waves coincide at these times.

An extra midpoint still misses every even $m$. If the largest plausible frequency error is $δ_max$, choose a delay $τ$ with $δ_max τ ⩽ π$. The sine is increasing in magnitude over that range. For any discrepancy of at least $δ_min>0$ the separation is then at least $2 sin(δ_min τ/2)$. Choose the accuracy and the delay together so that this exceeds the combined uncertainty of the two fields.

== Which part of the wave did we compare? <observe>

The function #name("check_solution") compares a numerical observation $Y$ with a reference $X$. Give at least two strictly increasing finite times. Start each integration afresh or supply already stored values. The program evaluates all numerical states before the references. Keep the two paths independent.

For an array write $norm(u)_∞=max_j abs(u_j)$, using the complex modulus for a complex component. For several fields return a tuple in fixed scales. Its norm is the largest norm of a component. For a pair of real fields this and the complex modulus can differ by a factor $sqrt(2)$. The test is
$ E_j=norm(Y(t_j)-X(t_j))_∞, quad max_j E_j ⩽ ε. $ <field>

#proposition[If the check passes and the error of the reference in the observed variables is bounded by $ε_"ref"$ at each sample, the observed numerical error against the true wave is at most $ε+ε_"ref"$ there. If the error as a function of time is Lipschitz with constant $Λ$, the bound between the first and last samples increases by at most $Λ Δ_max/2$, where $Δ_max$ is the largest gap.]
#proof[The largest entry bounds every entry. Add and subtract the reference and use the triangle inequality. Each intermediate time is within $Δ_max/2$ of a sampled time. Apply the assumed bound on variation over that distance.]

Neither $Λ$ nor $ε_"ref"$ is measured by the library. For rounded distances include their evaluation error in the budget. Throughout this book statements about computed inequalities assume finite, faithful arithmetic without overflow. Overflow inside the solver or the reference can still corrupt a sample before the comparison.

*How are two numbers subtracted?* Converting $1\/3$ to double precision before subtracting its nearest double hides the rounding error. Every finite binary floating-point number is a fraction $m dot 2^e$ with integer $m$ and $e$, following the binary IEEE 754 model detailed by #cite(<Goldberg1991>,form:"prose",supplement:[pp. 16–18]) and #cite(<Higham2002>,form:"prose",supplement:[pp. 37–41]). When comparing a real floating-point sample with an integer or rational reference, #name("check_solution") therefore subtracts the fractions exactly. It keeps a rational error whenever conversion to the field type would change it. This also applies when the two roles are reversed. For example, the error between zero and $2^(-1076)$ exceeds a zero budget even though it rounds to zero in double precision.

Other comparisons can round the difference to the field type. A constant such as $π$ paired with a floating-point number first receives 1024 bits. The following bound covers the rounded path. Retaining an exact fraction removes both rounding terms.

#proposition[Let $x$ be a finite floating-point number whose type rounds with a relative error of at most $ε_"round"$, where $2^(-256) ⩽ ε_"round" ⩽ 1$, such as $2^(-53)$ in double precision. Suppose that each difference below is zero or, in magnitude, at least the least normal number of this type. Let `BigFloat` keep its usual 256 bits. For a fraction $y$ the computed difference has a relative error of at most $3 ε_"round"$. For a constant $y$ of the type of $π$ it misses $x-y$ by at most $2^(-1024) abs(y) + 3 ε_"round" abs(x-hat(y))$, where $hat(y)$ is the constant with 1024 bits.] <exact-difference>
#proof[The numbers $x=m dot 2^e$ and $y$ are fractions of integers, and their difference is computed with integers of any length, hence exactly. It is then rounded to 256 bits and to the type of $x$. The two roundings multiply it by a number between $(1-2^(-256))(1-ε_"round")$ and $(1+2^(-256))(1+ε_"round")$, which differs from one by at most $ε_"round" + 2^(-256)(1+ε_"round") ⩽ 2ε_"round"+ε_"round"^2 ⩽ 3ε_"round"$, since $2^(-256) ⩽ ε_"round" ⩽ 1$. A constant is replaced by $hat(y)$ with $abs(hat(y)-y) ⩽ 2^(-1024) abs(y)$. The difference $x-hat(y)$ is again exact up to the two roundings, and the two errors add.]

For the double nearest to $1\/3$ the test thus reports $1.85 times 10^(-17)$, and for the one nearest to $π$ it reports $1.22 times 10^(-16)$. The real and the imaginary part of a complex number are treated separately. Fields with names are compared name by name, in whatever order they stand. A field without entries, or with an entry that is not finite, is refused.

*Complex errors at a boundary.* When one side has integer or rational components, the exact squared error for component differences $a,b$ is $a^2+b^2$. Since the budget $ε$ is nonnegative, comparing this sum with $ε^2$ is equivalent to comparing the norm with $ε$. With $a=1$, $b=2^(-1076)$ and $ε=1$, the squared error exceeds one even if the displayed norm rounds to one. For a largest error with two nonzero components on this path, inspect `data.squared_error`.

#example("hidden")

The erroneous program reverses the sign of the potential. Its elevation is exact at every time. No schedule of observations of the elevation can distinguish the two signs in this example. Adding velocity reveals a discrepancy $2 abs(sin t)$. The zero tolerance is justified for two calls to the same cosine with identical input. The second allowance represents a requested accuracy of one part in a million of the initial amplitude.

Read `r.data.errors` together with `r.data.times`. The same record contains `fields` and `reference`. Knowing which component carries the largest error often helps more than knowing its size. In a surface calculation, inspect both elevation and potential before reducing the time step.

== What would a wrong answer cost? <budget>

Suppose the crest is required to within one millimetre and the velocity to within two millimetres per second. Reserve a quarter of each allowance for uncertainty in the reference. Divide the elevation by one millimetre and the velocity by two millimetres per second. A bound of $0.75$ on the largest scaled discrepancy then meets both requests at the sampled points by @field. Scaling each numerical result by its own peak would conceal an amplitude error.

Use a common physical grid. On a periodic interval of length $L$ with $N$ samples starting at zero we use
$ hat(u)_j = 1/N sum_(l=0)^(N-1) u_l e^(-2π i j l\/N). $
See #link("https://waterwavelab.org/docs/WaterWaveBase/surface.html")[WaterWaveBase] for reconstruction. Two equal samples need not represent equal continuous waves. Adding $sin(2π N x/L)$ changes nothing at those points, illustrating wavenumber aliasing on a periodic grid as analysed by #cite(<Trefethen2000>,form:"prose",supplement:[pp. 17–19]). Check a shifted grid or the coefficients of the interpolant as well. When comparing output on different grids, include the cost in accuracy of the transfer between them.

*Reading a row.* A result has a name, a verdict, a value and a bound. The field `reason` explains the comparison. The measurements are in `data`. A pass satisfies the stated inequality. A single comparison does not stop your program, unless you interrupt it. If it refuses an input, such as a single time or an empty field, or if your solver raises an error, the row fails, its value and its bound are `missing`, and the error stands in `data.error`. An unresolved row says that the evidence needed to decide is missing. Its value is `missing` too, and `data` holds what was measured. Only a pass makes #name("passed") true.

Use Julia 1.10 or later with WaterWaveTestSuite and WaterWaveBase in one environment. Run each program in a fresh session.

@menu names a first measurement for each suspected error and what else to demand, following the quantitative code-verification principles surveyed by #cite(<Roache1997>,form:"prose",supplement:[pp. 124–125]) and #cite(<Oberkampf2010>,form:"prose",supplement:[pp. 170–171]).

#figure(kind:table,placement:none,table(columns:(1fr,1fr,1fr),align:left,
 table.header([*Suspected error*],[*First measurement*],[*What else to demand*]),
 [Wrong speed],[A phase at an interior time],[Velocity as well as elevation],
 [A step too long],[Slopes on several levels],[One absolute error],
 [A filter too wide],[A spatial tail],[A known short wave],
 [Energy drift],[Changes at many times],[An independent initial value],
 [A hidden state],[Repeated observations],[A fresh second state],
 [A rounded constant],[Three precisions],[A separately built reference],
 [A random forcing],[Replay and a new seed],[An ensemble statistic],
 [A motionless solver],[Reversal and symmetry],[A moving reference],
),caption:[Choose a small number of comparisons before seeing the result. The last column changes the information available to the test.]) <menu>
