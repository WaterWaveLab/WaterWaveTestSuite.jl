# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A complex magnitude need not be rational. Compare squared lengths exactly
# for mixed fields and take the square root only for display.
struct ExactNorm
    squared::Rational{BigInt}
end
Base.isfinite(x::ExactNorm) = isfinite(x.squared)
Base.isless(x::ExactNorm, y::ExactNorm) = x.squared < y.squared
Base.isless(x::ExactNorm, y::Real) = y > 0 && x.squared < fraction(y)^2
Base.isless(x::Real, y::ExactNorm) = x < 0 || fraction(x)^2 < y.squared
within(x::ExactNorm, bound) = x.squared <= fraction(bound)^2
reported(x::ExactNorm) = sqrt(wide(x.squared, max(256, precision(BigFloat))))

solution_gap(x, y) = gap(x, y)
solution_gap(x::AbstractFloat, y::Exact) = abs(mixed_difference(x, y; keep_exact=true))
solution_gap(x::Exact, y::AbstractFloat) = solution_gap(y, x)
function solution_gap(x::Complex, y::Union{Real, Complex})
    real(x) isa Exact || real(y) isa Exact || return gap(x, y)
    iszero(imag(x)) && iszero(imag(y)) && return solution_gap(real(x), real(y))
    a = fraction(real(x)) - fraction(real(y))
    b = fraction(imag(x)) - fraction(imag(y))
    iszero(b) && return abs(a)
    iszero(a) && return abs(b)
    ExactNorm(a^2 + b^2)
end
solution_gap(x::Real, y::Complex) = solution_gap(y, x)

"""
    check_solution(times, solve, exact; atol)

Compare `solve(t)` and `exact(t)` at increasing finite times in the maximum norm.
A field is a number, an array or a tuple of fields such as `(η, ψ)`. With names
on both sides, as in `(; η, ψ)`, each field is compared with its namesake. Scale
the fields and give the allowed absolute error including discretisation.
For a real floating-point sample and an integer or rational reference, the
error stays a fraction if rounding it to the field type would change it,
avoiding the binary conversion rounding artefacts analysed in
[Goldberg (1991)](@cite:Goldberg1991), pp. 16–18, and
[Higham (2002)](@cite:Higham2002), pp. 37–41.
For complex fields with integer or rational components on one side, the
comparison uses squared lengths. The reported norm can be rounded.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_solution([0,1], t -> [t*t], t -> [t^2]; atol=0))
true
```
"""
function check_solution(times, solve, exact; atol)
    attempt(:solution) do
        t = collect(times)
        length(t) >= 2 && all(isfinite, t) && increasing(t) ||
            error("Give at least two increasing finite times.")
        fields = [snapshot(solve(s)) for s in t]
        all(x -> shape(x) == shape(first(fields)), fields) || error("Observe each time on the same grid.")
        reference = [snapshot(exact(s)) for s in t]
        gaps = [apart(solution_gap, u, v) for (u, v) in zip(fields, reference)]
        worst, i = findmax(gaps)
        errors = map(reported, gaps)
        data = (; times=t, fields, reference, errors)
        worst isa ExactNorm && (data = (; data..., squared_error=worst.squared))
        measure(:solution, worst, atol,
            "Compare the largest field error with the budget and inspect time $(t[i]).", data)
    end
end

"""
    check_conservation(initial, final; known = nothing, atol)
    check_conservation(values; known = nothing, atol)

Compare two invariant values, or a saved sequence `values` of two or more
observations along a run, and when given compare every observation with `known`
in the same units. Give a number, a tuple of components or an array for each
observation. Passing a sequence catches mid-run excursions even when the
endpoints return to the start, separating truncation drift from deterministic
round-off accumulation over many steps as discussed by
[Higham (2002)](@cite:Higham2002), p. 25, and
[Hairer et al. (2006)](@cite:Hairer2002), pp. 101 and 322–323. Use an absolute
tolerance since the mean can vanish.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_conservation(2, 2; known=1, atol=0))
false

julia> passed(check_conservation([1.0, 1.2, 1.0]; atol=0.05))
false
```
"""
function check_conservation(initial, final; known=nothing, atol)
    attempt(:conservation) do
        initial, final = snapshot(initial), snapshot(final)
        isnothing(known) || (known = snapshot(known))
        drift = distance(initial, final)
        error = isnothing(known) ? drift : max(drift, distance(initial, known), distance(final, known))
        reason = isnothing(known) ? "Check endpoint drift and supply a known value to detect a wrong scale." :
                                  "Compare drift and both values with the target and check normalisation."
        measure(:conservation, error, atol, reason, (; initial, final, known, drift))
    end
end

function check_conservation(values; known=nothing, atol)
    attempt(:conservation) do
        applicable(iterate, values) || error("Give a sequence of at least two invariant values.")
        series = [snapshot(v) for v in values]
        length(series) >= 2 || error("Give at least two invariant values to measure drift.")
        base = first(series)
        all(x -> same_shape(x, base), series) || error("Observe the invariant with the same layout at every sample.")
        isnothing(known) || (known = snapshot(known))
        drifts = [distance(x, base) for x in series]
        drift = maximum(drifts)
        if isnothing(known)
            worst_index = argmax(drifts)
            reason = "Check the largest excursion from the initial value at sample $worst_index and supply a known value to detect a wrong scale."
            measure(:conservation, drift, atol, reason,
                (; initial=base, final=last(series), values=series, known, drift, drifts, worst_index))
        else
            target_errors = [distance(x, known) for x in series]
            err = max(drift, maximum(target_errors))
            worst_index = maximum(target_errors) >= drift ? argmax(target_errors) : argmax(drifts)
            reason = "Compare the largest excursion and every sample against the known target at sample $worst_index."
            measure(:conservation, err, atol, reason,
                (; initial=base, final=last(series), values=series, known, drift, drifts, target_errors, worst_index))
        end
    end
end

"""
    check_reversal(u, advance!, reverse!; observe = identity, atol)

Advance twice with a reversal between legs and compare with the reversed
start. Also reverse twice without advancing to expose spurious gains, testing
the `ρ`-reversibility relation `Φ ∘ ρ ∘ Φ = ρ` of
[Hairer et al. (2003)](@cite:Hairer2003), p. 409, and
[Hairer et al. (2006)](@cite:Hairer2002), pp. 143–145.
Both functions change their argument in place. Use `observe` to scale fields.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_reversal([1.0], u -> (u .+= 1), u -> (u .*= -1); atol=0))
true
```
"""
function check_reversal(u, advance!, reverse!; observe=identity, atol)
    attempt(:reversal) do
        a, b = deepcopy(u), deepcopy(u)
        start = snapshot(observe(b))
        reverse!(b)
        target = snapshot(observe(b))
        reverse!(b)
        twice = snapshot(observe(b))
        advance!(a)
        reverse!(a)
        advance!(a)
        finish = snapshot(observe(a))
        measure(:reversal, max(distance(start, twice), distance(finish, target)), atol,
            "Check the reversed return and verify that reversing twice restores the start.",
            (; start, target, twice, finish))
    end
end

# Helpers for scalar or tuple continuous group parameters (e.g. s or (s_x, s_y)).
valid_param(s::Real) = !(s isa Bool) && isfinite(s)
valid_param(s::Tuple) = !isempty(s) && all(valid_param, s)
valid_param(s) = false
nonzero_param(s::Real) = !iszero(s)
nonzero_param(s::Tuple) = any(!iszero, s)
zero_param(s::Real) = zero(s)
zero_param(s::Tuple) = map(zero, s)
same_param_shape(a::Real, b::Real) = true
same_param_shape(a::Tuple, b::Tuple) = length(a) == length(b)
same_param_shape(a, b) = false
add_param(a::Real, b::Real) = a + b
add_param(a::Tuple, b::Tuple) = ntuple(i -> a[i] + b[i], length(a))

"""
    check_symmetry(u, advance, transform; atol, order = nothing)
    check_symmetry(u, advance, action, parameters; atol)

Compare both orders of advancing and transforming the same initial state.
Both `advance` and `transform` return fields without mutating their input.
Include signs of reflected velocities.

For a discrete symmetry of finite order `m ⩾ 2` (such as an involution with
`order = 2`), pass `order = m` to also check that applying `transform` `m`
times restores the initial state. For a continuous Lie-group action
`action(u, s)` with two nonzero parameters `(s₁, s₂)` (real scalars for a
one-parameter group or tuples such as `(s_x, s_y)` for two-dimensional
translation), pass `parameters = (s₁, s₂)` to check identity `g(0) u = u`,
composition `g(s₁)(g(s₂) u) = g(s₁ + s₂) u` ([Olver (1993)](@cite:Olver1993),
pp. 20–21), and equivariance at both parameters
([Budanur et al. (2015)](@cite:Budanur2015), p. 1;
[Beyn et al. (2014)](@cite:Beyn2014a), pp. 89 and 106–107).

```jldoctest
julia> using WaterWaveTestSuite; passed(check_symmetry([1,2], u -> 2u, reverse; atol=0, order=2))
true

julia> passed(check_symmetry([1.0 + 0.0im], u -> cis(0.4) .* u, (u, θ) -> cis(θ) .* u, (0.3, 0.7); atol=1e-14))
true
```
"""
function check_symmetry(u, advance, transform; atol, order=nothing)
    attempt(:symmetry) do
        a = snapshot(transform(advance(deepcopy(u))))
        b = snapshot(advance(transform(deepcopy(u))))
        commutator = distance(a, b)
        if isnothing(order)
            measure(:symmetry, commutator, atol,
                "Compare the two orders of evolution and transformation and check the component signs.", (; a, b))
        else
            order isa Integer && !(order isa Bool) && order >= 2 ||
                error("Give a discrete symmetry order of at least two (got $order).")
            u0 = snapshot(u)
            w = deepcopy(u)
            for _ in 1:order
                w = snapshot(transform(w))
            end
            closure = distance(w, u0)
            measure(:symmetry, max(commutator, closure), atol,
                "Compare equivariance and verify that applying the symmetry $order times restores the start.",
                (; a, b, commutator, order=Int(order), closure, iterated=w))
        end
    end
end

function check_symmetry(u, advance, action, parameters; atol)
    attempt(:symmetry) do
        applicable(iterate, parameters) || error("Give a pair of nonzero group parameters (s₁, s₂).")
        ps = collect(parameters)
        length(ps) == 2 || error("Give exactly two nonzero group parameters (s₁, s₂).")
        s1, s2 = ps[1], ps[2]
        valid_param(s1) && valid_param(s2) && same_param_shape(s1, s2) ||
            error("Give two finite real parameters of the same shape, such as (0.3, 0.7) or ((0.2, 0.1), (0.5, -0.3)).")
        nonzero_param(s1) && nonzero_param(s2) ||
            return unresolved(:symmetry, "Give two nonzero group parameters so identity, composition and equivariance are all tested.")
        s12 = add_param(s1, s2)
        valid_param(s12) || error("The sum of the two group parameters must be finite.")
        z = zero_param(s1)
        u0 = snapshot(u)
        ident = snapshot(action(deepcopy(u), z))
        identity_error = distance(ident, u0)
        g2 = snapshot(action(deepcopy(u), s2))
        g12_lhs = snapshot(action(deepcopy(g2), s1))
        g12_rhs = snapshot(action(deepcopy(u), s12))
        composition_error = distance(g12_lhs, g12_rhs)
        au = snapshot(advance(deepcopy(u)))
        a1 = snapshot(action(deepcopy(au), s1))
        b1 = snapshot(advance(snapshot(action(deepcopy(u), s1))))
        a2 = snapshot(action(deepcopy(au), s2))
        b2 = snapshot(advance(deepcopy(g2)))
        equivariance_error = max(distance(a1, b1), distance(a2, b2))
        worst = max(identity_error, composition_error, equivariance_error)
        measure(:symmetry, worst, atol,
            "Compare the identity, group composition and equivariance errors for the continuous symmetry.",
            (; parameters=(s1, s2), identity=identity_error, composition=composition_error,
               equivariance=equivariance_error, a=(a1, a2), b=(b1, b2)))
    end
end

ratio_or_zero(x, y) = iszero(y) ? (iszero(x) ? 0 : Inf) : x / y

"""
    check_precision(solve, reference; atol, types = (Float32, Float64, BigFloat))

Compare `solve(T)` across a strictly increasing ladder `types` of concrete
floating-point types (by default `(Float32, Float64, BigFloat)`) with one
high-precision `reference`. Varying arithmetic precision diagnoses rounding
errors and rounded constants ([Higham (2002)](@cite:Higham2002), p. 17;
[Goldberg (1991)](@cite:Goldberg1991), pp. 16–18). Insert extended-precision
types such as `Double64` ([Bailey (2005)](@cite:Bailey2005), pp. 54–56) into
`types` without adding runtime dependencies, for example
`types = (Float32, Float64, Double64, BigFloat)`. Load `GenericFFT` beside
`FFTW` for transforms in `BigFloat`. Require four bits of improvement at every
step (`16 * ratio ⩽ 1`) to separate genuine convergence from small fluctuations,
and bound the error at the finest type independently by `atol`.
The measured value is the largest fraction of either allowance, with limit one.
A zero before the finest type leaves the ratio unresolved.
The spacing `eps(T)` at one must decrease strictly. Set the desired
`BigFloat` precision before calling the check, including for the reference.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_precision(T -> [T(1)/3], [big(1)/3]; atol=0))
true
```
"""
function check_precision(solve, reference; atol, types=(Float32, Float64, BigFloat))
    attempt(:precision) do
        isfinite(atol) && atol >= 0 || error("Supply a nonnegative finite budget for the finest precision.")
        applicable(iterate, types) || error("Give types as a tuple or list of concrete floating-point types.")
        ts = collect(types)
        length(ts) >= 2 && all(T -> T isa Type && isconcretetype(T) && T <: AbstractFloat, ts) ||
            error("Give at least two concrete floating-point types in types.")
        spacings = map(spacing, ts)
        for i in 1:(length(ts) - 1)
            spacings[i] > spacings[i + 1] ||
                error("Order types by strictly increasing precision (failed from $(ts[i]) to $(ts[i + 1])).")
        end
        reference = snapshot(reference)
        fields = Any[]
        for T in ts
            u = snapshot(solve(T))
            in_type(u, T) || error("Return fields in the requested type $T.")
            push!(fields, u)
        end
        errors = map(u -> distance(u, reference), fields)
        ratios = [ratio_or_zero(errors[i + 1], errors[i]) for i in 1:(length(ts) - 1)]
        worst = max(16 * maximum(ratios), ratio_or_zero(last(errors), atol))
        data = (; types=Tuple(ts), fields, reference, errors, ratios, atol)
        worst <= 1 && any(iszero, errors[1:(end - 1)]) && return unresolved(:precision,
            "Zero errors hide improvement, so choose a wave with measurable rounding.", data, 1)
        measure(:precision, worst, 1,
            "Inspect every error ratio and the absolute error at the finest precision for rounded constants.", data)
    end
end

"""
    check_repeatability(path, seed)

Return a comparison that checks whether `path(seed)` repeats exactly and changes when the seed increases by one.
Have `path` return the sampled fields as one array.
Use a path long enough for different seeds to give different observations.
Exact replay verifies seeded deterministic state wiring only; statistical
goodness-of-fit and `O(m⁻¹/²)` Monte Carlo sampling error require separate
ensemble tests ([L'Ecuyer (1992)](@cite:LEcuyer1992);
[Caflisch (1998)](@cite:Caflisch1998), pp. 4–5).

```jldoctest
julia> using WaterWaveTestSuite, Random; passed(check_repeatability(k -> rand(Xoshiro(k), 4), 42))
true
```
"""
function check_repeatability(path, seed)
    attempt(:repeatability) do
        a, b, c = map(k -> snapshot(path(k)), (seed, seed, seed+1))
        same = isequal(a, b) && kind(a) == kind(b)
        changed = !isequal(a, c) && shape(a) == shape(c) && kind(a) == kind(c)
        measure(:repeatability, !same + !changed, 0,
            "Compare repeated and adjacent seeds and keep each random stream with its problem.",
            (; seed, a, b, c, same, changed))
    end
end

# Two states share an array also when it stands at different places in them, or as overlapping slices.
arrays(x) = x isa AbstractArray ? (x,) : ()
arrays(x::Union{Tuple,NamedTuple}) = Iterators.flatten(map(arrays, values(x)))
shared(a, b) = any(x -> any(y -> Base.mightalias(x, y), arrays(b)), arrays(a))
finite_diagnostic(x) = false
finite_diagnostic(x::Number) = isfinite(x)
finite_diagnostic(x::Union{Tuple, NamedTuple, AbstractArray}) = all(finite_diagnostic, x)

"""
    check_state(make, advance!, diagnose; observe = identity)

Return a comparison that checks whether the states are independent and diagnostics leave the observed fields unchanged.
Create two states with `make()`. Check finite nonempty observations and
advance one in place. Diagnostics at both ends and the untouched second
state must preserve every observed value exactly. Return finite numbers,
arrays or tuples of them from `diagnose` to catch silent IEEE 754 `NaN`
propagation ([Goldberg (1991)](@cite:Goldberg1991), p. 21;
[Higham (2002)](@cite:Higham2002), pp. 41–42). Use `(;)` for no diagnostics.
The check stops early with the value one if the first diagnostic changes the
field or if the run blows up.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_state(() -> ones(3), u -> (u .*= 2), sum))
true
```
"""
function check_state(make, advance!, diagnose; observe=identity)
    attempt(:state) do
        u, v = make(), make()
        second = observe(v)
        together = shared(observe(u), second)
        held = snapshot(second)
        function readout()
            field = snapshot(observe(u))
            values = deepcopy(diagnose(u))
            finite_diagnostic(values) || error("Return finite numbers, arrays or tuples from the diagnostic at both ends.")
            (; field, values, unchanged=isequal(field, snapshot(observe(u))))
        end
        initial = readout()
        initial.unchanged || return measure(:state, 1, 0,
            "The diagnostic changed the field before the run. Let it only read the state.", (; initial, held))
        advance!(u)
        finite(observe(u)) || return measure(:state, 1, 0,
            "The field was finite at the start and blew up in the run. Check the update and repeat with smaller steps.", (; initial, held))
        final = readout()
        other = snapshot(observe(v))
        independent = !together && isequal(held, other)
        reason = independent ? "Check that measuring invariants preserves both endpoint states." :
                               "The two problems interfere, so allocate independent fields."
        measure(:state, !initial.unchanged + !final.unchanged + !independent, 0, reason,
            (; initial, final, held, other, independent))
    end
end

"""
    check_range(solve, inside, outside; error = RegimeValidityError)

Call `solve(x)` for every input of `inside`, which must return, and of
`outside`, which must throw an error of type `error` that explains itself. For
a solver of water waves let `x` be the relative depth `kd`, separating valid
shallow-water dispersive regimes ([Korteweg and de Vries (1895)](@cite:Korteweg1895),
pp. 422–423; [Ursell (1953)](@cite:Ursell1953), pp. 685–686;
[Whitham (1974)](@cite:Whitham1974), p. 462) from shorter waves outside the
asymptotic range. The error is that of WaterWaveBase unless you name another
type. Put the limits themselves in `inside` and values just beyond them in
`outside`. Each call receives its own copy of the input.

```jldoctest
julia> using WaterWaveBase, WaterWaveTestSuite

julia> long(kd) = kd <= 1.5 ? kd : throw(RegimeValidityError("Got kd = \$kd, above 1.5."));

julia> passed(check_range(long, [0.1, 1.5], [1.6, Inf]))
true
```
"""
function check_range(solve, inside, outside; error=RegimeValidityError)
    attempt(:range) do
        error isa Type && error <: Exception ||
            throw(ArgumentError("Give error as a type of exception, such as DomainError (got $error)."))
        inside, outside = collect(inside), collect(outside)
        (isempty(inside) || isempty(outside)) && return unresolved(:range, "Give inputs on both sides of the limit.")
        # Nothing for an answer, otherwise what was thrown.
        function complaint(x)
            try
                solve(deepcopy(x))
                nothing
            catch e
                e isa InterruptException && rethrow()
                Some(e)
            end
        end
        explained(e) = something(e) isa error && !isempty(strip(explanation(something(e))))
        refused = filter(x -> !isnothing(complaint(x)), inside)
        accepted = filter(x -> (e = complaint(x); isnothing(e) || !explained(e)), outside)
        measure(:range, length(refused) + length(accepted), 0,
            "Check the inputs refused inside the range and those outside that got an answer or another error.",
            (; inside, outside, refused, accepted))
    end
end
# The words that the author of an error gave it. Without any, Julia prints its type and its fields as for every value.
function explanation(e)
    for name in (:message, :msg)
        hasproperty(e, name) && getproperty(e, name) isa AbstractString && return getproperty(e, name)
    end
    printed = sprint(showerror, e)
    printed == sprint(show, e) ? "" : printed
end

"""
    check_help(m::Module; run = nothing)

Check that every exported name has help with a `jldoctest` example. Give either a
Julia prompt or a script with a `# output` line.
For a re-export, also look in the module that defines the name.
Pass a function `run` that checks trusted examples with Documenter
to verify printed answers as well. Have `run(m)` return `true` only after
the examples succeed. No example runs by default.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_help(WaterWaveTestSuite))
true
```
"""
function check_help(m; run=nothing)
    attempt(:help) do
        exports = filter(n -> n != nameof(m) && (!isdefined(Base, :isexported) || Base.isexported(m, n)), names(m))
        isempty(exports) && return unresolved(:help, "No exports were found, so check the module name.")
        blocks = r"(?ms)^ *```jldoctest(?:[ \t][^\n]*)?\n(.*?)^ *```"
        function example(doc)
            any(eachmatch(blocks, join(doc.text))) do block
                body = strip(something(block[1], ""))
                occursin(r"^julia> +\S", body) || occursin(r"(?ms)\S.*^ *# output *$", body)
            end
        end
        function has_example(mod, binding)
            docs = Base.Docs.meta(mod; autoinit=false)
            return !isnothing(docs) && haskey(docs, binding) &&
                any(example, values(docs[binding].docs))
        end
        absent = filter(exports) do n
            isdefined(m, n) || return true
            binding = Base.Docs.Binding(m, n)
            !has_example(m, binding) && (binding.mod === m || !has_example(binding.mod, binding))
        end
        !isnothing(run) && run(m) !== true &&
            error("Check the printed answers and return true only when all examples pass.")
        measure(:help, length(absent), 0,
            "Check the listed exports for missing help or a missing runnable example.",
            (; exports, absent, executed=!isnothing(run)))
    end
end
