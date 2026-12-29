# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    check_adjoint(apply, adjoint, v, w; inner = nothing, atol)

Verify the Hilbert-space adjoint pairing identity `⟨J v, w⟩ = ⟨v, J* w⟩` (or
linear wave reciprocity `⟨G(+f) s, r⟩ = ⟨s, G(−f) r⟩`) within `atol`, where
`apply(v)` evaluates `J v` and `adjoint(w)` evaluates `J* w`. Both functions
receive fresh copies of `v` and `w`. The domain field `v` and codomain field
`w` may have different layouts for non-square operators. The same identity
checks transient discrete adjoints built with optimal binomial checkpointing
([Griewank and Walther (2000)](@cite:Griewank2000), pp. 19–22;
[Griewank (2003)](@cite:Griewank2003), pp. 350–359;
[Farrell et al. (2013)](@cite:Farrell2013), pp. C369–C371) as well as linear
shallow-water tsunami reciprocity ([Korolev (2011)](@cite:Korolev2011),
p. 3083).

By default `inner` is the sesquilinear Euclidean pairing `∑ conj(a_j) b_j`
across numbers, arrays, tuples and named tuples. Pass a custom `inner(a, b)`
for weighted mass matrices or real pairings `Re ⟨a, b⟩` on non-holomorphic
complex wave equations, or pass a pair `(inner_out, inner_in)` when domain and
codomain carry different inner products. If both pairings have magnitude at
most `atol` while agreeing within `atol`, the verdict is `:unresolved` so a
zero operator or orthogonal test pair cannot pass unnoticed.

Integer and complex-integer terms are widened before conjugation and summation.
Floating-point products and sums can lose a small residual through rounding or
cancellation under IEEE 754 arithmetic ([Goldberg (1991)](@cite:Goldberg1991),
pp. 16–18; [Higham (2002)](@cite:Higham2002), p. 41), even at zero tolerance.
For vectors of Float64 use, for example,
`inner = (a, b) -> sum(conj.(big.(a)) .* big.(b))` with enough BigFloat bits.
Widen the callbacks too if they lose information before the pairing.

```jldoctest
julia> using WaterWaveTestSuite

julia> passed(check_adjoint(v -> [v[1] + 2v[2], -v[1]], w -> [w[1] - w[2], 2w[1]], [1.0, 3.0], [2.0, -1.0]; atol=1e-14))
true
```
"""
function check_adjoint(apply, adjoint, v, w; inner=nothing, atol)
    attempt(:adjoint) do
        isfinite(atol) && atol >= 0 || throw(ArgumentError("Choose a finite nonnegative bound."))
        v0, w0 = snapshot(v), snapshot(w)
        jv = snapshot(apply(deepcopy(v)))
        jsw = snapshot(adjoint(deepcopy(w)))
        inner_out, inner_in = if isnothing(inner)
            (field_dot, field_dot)
        elseif inner isa Tuple{Any, Any}
            inner
        else
            (inner, inner)
        end
        lhs = inner_out(jv, w0)
        rhs = inner_in(v0, jsw)
        lhs isa Number && rhs isa Number && isfinite(lhs) && isfinite(rhs) ||
            error("Return finite scalar inner products from inner.")
        gap = distance(lhs, rhs)
        magnitude = max(abs(lhs), abs(rhs))
        data = (; lhs, rhs, magnitude, jv, jsw)
        if gap <= atol && magnitude <= atol
            return unresolved(:adjoint,
                "Both pairings are at most the error budget, so choose test vectors with a larger inner product.",
                data, atol)
        end
        measure(:adjoint, gap, atol,
            "Compare ⟨J v, w⟩ with ⟨v, J* w⟩ and check weights, boundary terms and complex conjugation.",
            data)
    end
end

# A surviving change in one coordinate can hide a lost change in another.
function resolved_shift(u::Number, v::Number, moved::Number, imaginary=false)
    isfinite(moved) || return false
    imaginary && return (iszero(v) || !iszero(imag(moved)))
    (iszero(real(v)) || real(moved) != real(u)) &&
        (iszero(imag(v)) || imag(moved) != imag(u))
end
function resolved_shift(u, v, moved, imaginary=false)
    aligned = u isa NamedTuple && v isa NamedTuple ? v[keys(u)] : v
    all(p -> resolved_shift(p..., imaginary), zip(u, aligned, moved))
end

half_field(x::Number) = x / 2
half_field(x::AbstractArray) = x ./ 2
half_field(x::Several) = map(half_field, x)

function central_quotient(fp, fm, h)
    d = h isa Union{Integer, Rational} ? 2 * big(h) : 2 * h
    isfinite(d) && return field_diff_div(fp, fm, d)
    # Scale before subtraction when both 2h and the numerator can overflow.
    field_diff_div(half_field(fp), half_field(fm), h)
end

"""
    check_derivative(F, u, v, dv; steps, floor = nothing)
    check_derivative(F, u, v, dv; step, atol, method = :complex_step)

Verify that `dv` equals the directional Fréchet derivative `J(u) v = d/dh F(u + h v)`
at `h = 0` of `F` at `u` along a nonzero direction `v`.

With strictly decreasing positive `steps`, evaluate the first-order Taylor
remainders `R₁(h) = ‖F(u + h v) − F(u) − h dv‖_∞` and require at least two
resolved adjacent slopes of at least `1.8` (`9/10` of the theoretical order two)
above `floor` (`64 * eps(T)` by default), following the Taylor remainder test
of [Farrell et al. (2013)](@cite:Farrell2013), p. C383, and failing if
remainders rise back above the floor. This mode works for real and
non-holomorphic complex wave maps alike.

With a single positive `step` and error budget `atol`, compare `dv` directly
against the `:complex_step` estimate `Im(F(u + i h v)) / h` (requiring real
fields `u`, `v`, `dv` and an analytic map `F`, free of subtractive
cancellation, see [Lyness and Moler (1967)](@cite:Lyness1967), pp. 202–203,
and [Squire and Trapp (1998)](@cite:Squire1998), pp. 110–111), the `:central`
difference `(F(u + h v) − F(u − h v)) / (2h)`, or the `:forward` difference
`(F(u + h v) − F(u)) / h` (exact for linear maps). The direct checks return
`:unresolved` when any requested component of a perturbation vanishes or
becomes nonfinite. Try another step or more precision.

```jldoctest
julia> using WaterWaveTestSuite

julia> passed(check_derivative(u -> u .^ 3, [2.0], [1.0], [12.0]; steps=[1/4, 1/8, 1/16, 1/32]))
true

julia> passed(check_derivative(u -> sin.(u), [0.5], [1.0], [cos(0.5)]; step=1e-20, atol=1e-15))
true
```
"""
function check_derivative(F, u, v, dv; steps=nothing, step=nothing, atol=nothing,
                          method::Symbol=:complex_step, floor=nothing)
    attempt(:derivative) do
        taylor_mode = !isnothing(steps)
        direct_mode = !isnothing(step)
        taylor_mode != direct_mode ||
            error("Give either steps for a Taylor remainder check, or step and atol for a direct check.")
        u0, v0, dv0 = snapshot(u), snapshot(v), snapshot(dv)
        same_shape(u0, v0) || throw(DimensionMismatch("Give direction v of the same shape as u."))
        field_maxabs(v0) > 0 ||
            return unresolved(:derivative, "Give a nonzero direction v to test the derivative.")
        if taylor_mode
            isnothing(atol) || error("Use floor, not atol, with steps in check_derivative.")
            applicable(iterate, steps) || error("Give strictly decreasing positive finite steps.")
            h = collect(steps)
            !isempty(h) && all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0, h) && decreasing(h) ||
                error("Give strictly decreasing positive finite steps.")
            f0 = snapshot(F(deepcopy(u0)))
            same_shape(f0, dv0) || throw(DimensionMismatch("Give derivative dv of the same shape as F(u)."))
            distance(field_add_scaled(u0, first(h), v0), u0) > 0 ||
                return unresolved(:derivative, "The largest step did not move u in this precision, so choose larger steps.")
            differences = [begin
                fs = snapshot(F(deepcopy(field_add_scaled(u0, s, v0))))
                same_shape(fs, f0) || throw(DimensionMismatch("Return the same shape from F at every step."))
                (distance(fs, f0), distance(fs, field_add_scaled(f0, s, dv0)))
            end for s in h]
            diffs0 = first.(differences)
            remainders = last.(differences)
            quotients = [remainders[i] / h[i] for i in eachindex(h)]
            fit = step_slopes(h, remainders, 2, floor)
            data = (; method=:taylor, steps=h, remainders, differences=diffs0, quotients,
                      slopes=fit.slopes, floor=fit.floor, used=fit.used, order=2)
            any(>(fit.floor), remainders[(fit.used + 1):end]) &&
                return Result(:derivative, :fail, missing, fit.bound,
                    "Remainder rose above the rounding floor again, so inspect the fine steps.", data)
            fit.used < 3 && all(>=(fit.bound), fit.slopes) &&
                return unresolved(:derivative,
                    "Too few remainders exceed the floor, so start with larger steps, raise precision, or use step and atol for a linear map.",
                    data, fit.bound)
            measure(:derivative, minimum(fit.slopes), fit.bound,
                "Compare the least Taylor-remainder slope with $(short(fit.bound)) and inspect data.remainders.",
                data; lower=true)
        else
            isnothing(atol) && error("Supply atol with step in check_derivative.")
            isnothing(floor) || error("Use atol, not floor, with step in check_derivative.")
            step isa Real && !(step isa Bool) && isfinite(step) && step > 0 ||
                error("Give a finite positive step.")
            method in (:complex_step, :central, :forward) ||
                error("Choose method = :complex_step, :central or :forward (got :$method).")
            if method === :complex_step
                field_isreal(u0) && field_isreal(v0) && field_isreal(dv0) ||
                    error("Complex-step differentiation requires real u, v and dv. Use method = :central or steps for complex fields.")
                uc = field_add_complex_step(u0, step, v0)
                resolved_shift(u0, v0, uc, true) ||
                    return unresolved(:derivative, "An imaginary perturbation vanished or overflowed. Change the step or raise precision.")
                wc = snapshot(F(deepcopy(uc)))
                estimate = field_imag_div(wc, step)
                same_shape(estimate, dv0) ||
                    throw(DimensionMismatch("Give derivative dv of the same shape as F(u)."))
                err = distance(estimate, dv0)
                measure(:derivative, err, atol,
                    "Compare the complex-step estimate Im(F(u + i h v)) / h with dv.",
                    (; method, step, estimate, derivative=dv0, error=err))
            elseif method === :central
                # Preserve the callback's input type for ordinary integer steps.
                # An unsigned step needs a signed representation for the minus arm.
                h = step isa Unsigned ? big(step) : step
                up = field_add_scaled(u0, h, v0)
                um = field_add_scaled(u0, -h, v0)
                resolved_shift(u0, v0, up) && resolved_shift(u0, v0, um) ||
                    return unresolved(:derivative, "A centred perturbation vanished or overflowed. Change the step or raise precision.")
                fp = snapshot(F(deepcopy(up)))
                fm = snapshot(F(deepcopy(um)))
                estimate = central_quotient(fp, fm, h)
                same_shape(estimate, dv0) ||
                    throw(DimensionMismatch("Give derivative dv of the same shape as F(u)."))
                err = distance(estimate, dv0)
                measure(:derivative, err, atol,
                    "Compare the centred difference (F(u + h v) − F(u − h v)) / (2h) with dv.",
                    (; method, step, estimate, derivative=dv0, error=err))
            else
                up = field_add_scaled(u0, step, v0)
                resolved_shift(u0, v0, up) ||
                    return unresolved(:derivative, "A forward perturbation vanished or overflowed. Change the step or raise precision.")
                f0 = snapshot(F(deepcopy(u0)))
                fp = snapshot(F(deepcopy(up)))
                estimate = field_diff_div(fp, f0, step)
                same_shape(estimate, dv0) ||
                    throw(DimensionMismatch("Give derivative dv of the same shape as F(u)."))
                err = distance(estimate, dv0)
                measure(:derivative, err, atol,
                    "Compare the forward difference (F(u + h v) − F(u)) / h with dv.",
                    (; method, step, estimate, derivative=dv0, error=err))
            end
        end
    end
end

"""
    check_taylor(F, u, v, jet; steps, floor = nothing, atol = nothing)
    check_taylor(F, series, jet; steps, floor = nothing, atol = nothing)

Verify the Taylor-jet coefficients `jet = (F₀, F₁, …, F_p)` (`p ⩾ 1`) of `F`
along a ray `U(h) = u + h v` or along a truncated power series
`series = (U₀, U₁, …, U_q)`. Such higher-order jets arise in automatic
differentiation of Taylor series ([Griewank (2003)](@cite:Griewank2003),
pp. 327–335) and asymptotic numerical path following
([Najah et al. (1998)](@cite:Najah1998), pp. 31–32).

Check `F₀` against `F(U₀)` and form the remainders
`R_p(h) = ‖F(U(h)) − ∑_{k=0}^p h^k F_k‖_∞` via Horner evaluation across strictly
decreasing positive `steps`. With `atol = nothing` (the default), verify that
`F₀` agrees within `floor` (`64 * eps(T)` by default) and that `R_p(h)` decays
with order `p + 1` (at least two resolved slopes of at least
`max(9/10 * (p + 1), p + 1/2)`). For an exact polynomial map of degree at most
`p`, pass `atol` (with at least `p` positive steps so zero and the steps
determine a degree-`p` polynomial uniquely) to bound `max(‖F₀ − F(U₀)‖_∞, max_j R_p(h_j))`
directly by `atol`.

```jldoctest
julia> using WaterWaveTestSuite

julia> jet = ([exp(1.0)], [exp(1.0)], [exp(1.0)/2]);

julia> passed(check_taylor(u -> exp.(u), [1.0], [1.0], jet; steps=[1/2, 1/4, 1/8, 1/16]))
true

julia> passed(check_taylor(u -> u .^ 3, [2.0], [1.0], ([8.0], [12.0], [6.0], [1.0]); steps=[1.0, 0.5, 0.25], atol=1e-13))
true
```
"""
function check_taylor(F, u, v, jet; steps, floor=nothing, atol=nothing)
    attempt(:taylor) do
        u0, v0 = snapshot(u), snapshot(v)
        same_shape(u0, v0) || throw(DimensionMismatch("Give direction v of the same shape as u."))
        field_maxabs(v0) > 0 ||
            return unresolved(:taylor, "Give a nonzero direction v to test the Taylor jet.")
        taylor_core(F, [u0, v0], jet, steps, floor, atol)
    end
end

function check_taylor(F, series, jet; steps, floor=nothing, atol=nothing)
    attempt(:taylor) do
        applicable(iterate, series) || error("Give series as a tuple or list (U₀, U₁, ...).")
        input_series = [snapshot(c) for c in series]
        length(input_series) >= 2 || error("Give at least two series terms (U₀, U₁, ...) for check_taylor.")
        base = first(input_series)
        all(c -> same_shape(c, base), input_series) ||
            throw(DimensionMismatch("Give series terms of the same shape."))
        any(c -> field_maxabs(c) > 0, input_series[2:end]) ||
            return unresolved(:taylor, "Give at least one nonzero higher series term to test the Taylor jet.")
        taylor_core(F, input_series, jet, steps, floor, atol)
    end
end

function taylor_core(F, input_series, jet, steps, floor, atol)
    isnothing(floor) || isnothing(atol) ||
        error("Give either floor for slope order p + 1, or atol for an exact polynomial jet, not both.")
    applicable(iterate, steps) || error("Give strictly decreasing positive finite steps.")
    h = collect(steps)
    !isempty(h) && all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0, h) && decreasing(h) ||
        error("Give strictly decreasing positive finite steps.")
    applicable(iterate, jet) || error("Give jet as a tuple or list (F₀, F₁, ..., F_p) with p ⩾ 1.")
    coeffs = [snapshot(c) for c in jet]
    length(coeffs) >= 2 || error("Give at least two Taylor coefficients (F₀, F₁, ...) so order p ⩾ 1.")
    all(c -> same_shape(c, first(coeffs)), coeffs) ||
        throw(DimensionMismatch("Give Taylor coefficients of the same shape."))
    p = length(coeffs) - 1
    u0 = first(input_series)
    f0 = snapshot(F(deepcopy(u0)))
    same_shape(f0, first(coeffs)) ||
        throw(DimensionMismatch("Match the shape of the Taylor jet to F(u)."))
    e0 = distance(f0, first(coeffs))
    distance(field_horner(input_series, first(h)), u0) > 0 ||
        return unresolved(:taylor, "The largest step did not move the input state in this precision, so choose larger steps.")
    remainders = [begin
        uh = field_horner(input_series, s)
        fh = snapshot(F(deepcopy(uh)))
        same_shape(fh, f0) || throw(DimensionMismatch("Return the same shape from F at every step."))
        distance(fh, field_horner(coeffs, s))
    end for s in h]
    if !isnothing(atol)
        isfinite(atol) && atol >= 0 || throw(ArgumentError("Choose a finite nonnegative bound."))
        length(h) >= p || return unresolved(:taylor,
            "Supply at least $p positive steps so zero and the steps determine a degree-$p polynomial uniquely.",
            (; steps=h, order=p, zero_error=e0, remainders, atol), atol)
        worst = max(e0, maximum(remainders))
        return measure(:taylor, worst, atol,
            "Compare F₀ with F(u) and the Taylor remainders with the exact-degree budget.",
            (; steps=h, order=p, zero_error=e0, remainders, atol))
    end
    expected = p + 1
    T = float(mapreduce(typeof, promote_type, vcat(e0, remainders)))
    f = isnothing(floor) ? 64 * eps(T) : floor
    isfinite(f) && f > 0 || error("Choose a finite positive rounding floor.")
    bound = max(9//10 * expected, expected - 1//2)
    if e0 > f
        return Result(:taylor, :fail, missing, bound,
            "The zeroth Taylor coefficient differs from F(u) by $(short(e0)), above the floor $(short(f)).",
            (; steps=h, order=p, expected_order=expected, zero_error=e0, remainders,
               slopes=promote_type(T, Float64)[], floor=f, used=0))
    end
    fit = step_slopes(h, remainders, expected, f)
    data = (; steps=h, order=p, expected_order=expected, zero_error=e0, remainders,
              slopes=fit.slopes, floor=fit.floor, used=fit.used)
    any(>(fit.floor), remainders[(fit.used + 1):end]) &&
        return Result(:taylor, :fail, missing, fit.bound,
            "Remainder rose above the rounding floor again, so inspect the fine steps.", data)
    fit.used < 3 && all(>=(fit.bound), fit.slopes) &&
        return unresolved(:taylor,
            "Too few remainders exceed the floor, so start with larger steps, raise precision, or supply atol for a polynomial of degree at most $p.",
            data, fit.bound)
    measure(:taylor, minimum(fit.slopes), fit.bound,
        "Compare the least Taylor-remainder slope with $(short(fit.bound)) for order $expected.",
        data; lower=true)
end
