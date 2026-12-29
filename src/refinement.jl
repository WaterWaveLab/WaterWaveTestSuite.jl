# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    check_order(steps, errors, order; floor = nothing)
    check_order(steps, solve, order; floor = nothing)

Estimate time order from each adjacent pair of errors. Without an exact
wave, give `solve(n)` returning the final field for n steps. A constant
refinement ratio r makes successive differences proportional to
`hᵖ(1−r⁻ᵖ)` when the leading error is proportional to `hᵖ`, following the
deferred-limit principle of [Richardson (1911)](@cite:Richardson1911) and
[Richardson and Gaunt (1927)](@cite:Richardson1927), the three-level ratio
formula in [Roache (1997)](@cite:Roache1997), p. 140, and the observed
order-of-accuracy criteria of [Roy (2005)](@cite:Roy2005a) and
[Oberkampf and Roy (2010)](@cite:Oberkampf2010).

Require two slopes to see whether decay persists. Allow ten per cent for
higher terms but at most half an order to separate adjacent integers.
On unit fields the default floor of 64 spacings at one leaves six bits
for accumulated rounding, preventing finite-precision noise from corrupting
fine-step slopes as noted by [Roy (2005)](@cite:Roy2005a), p. 136. Supply a
measured floor for other scales. Fewer than three resolved errors cannot
establish order.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_order([2,4,8,16], n -> [1+1/n^2], 2))
true
```
"""
check_order(steps, errors, order; floor=nothing) =
    refinement(:order, steps, errors, order, nothing, floor)

"""
    check_resolution(points, errors; order, floor = nothing)
    check_resolution(points, errors; rate, floor = nothing)

Return a comparison of the observed decrease in error with the expected algebraic order or exponential rate of spatial convergence.
Give either an algebraic order with the two-slope rule of `check_order`
([Roache (1997)](@cite:Roache1997), pp. 139–140) or the least expected
decrease of log error per added point, `rate`, matching the distinction
between algebraic convergence for finite smoothness and exponential spectral
convergence for periodic analytic fields in [Trefethen (2000)](@cite:Trefethen2000),
pp. 29–32. Use the same rounding floor of 64 spacings for short unit-scale sums.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_resolution([4,8,16], exp.(-[4,8,16]); rate=0.9))
true
```
"""
check_resolution(points, errors; order=nothing, rate=nothing, floor=nothing) =
    refinement(:resolution, points, errors, order, rate, floor)

# Keep the guard digits local to each quotient and logarithm, even when
# another task is computing with a much shorter BigFloat significand.
function refinement_slopes(::Type{T}, levels, errors, m; spectral=false, descending=false) where {T}
    bits = max(256, precision(BigFloat))
    logratio(a, b) = wide_log(wide_div(wide(a, bits), wide(b, bits), bits), bits)
    function slope(i)
        a, b = levels[i], levels[i+1]
        width = spectral ? wide(big(b) - big(a), bits) :
                descending ? logratio(a, b) : logratio(b, a)
        width > 0 || error("Levels coincide at the working precision. Increase precision or separate the levels.")
        wide_div(logratio(errors[i], errors[i+1]), width, bits)
    end
    promote_type(T, Float64)[slope(i) for i in 1:(m - 1)]
end

function step_slopes(steps, errors, expected_order, floor)
    T = isempty(errors) ? Float64 : float(mapreduce(typeof, promote_type, errors))
    f = isnothing(floor) ? 64 * eps(T) : floor
    isfinite(f) && f > 0 || error("Choose a finite positive rounding floor.")
    bound = max(9//10 * expected_order, expected_order - 1//2)
    m = something(findfirst(<=(f), errors), length(errors) + 1) - 1
    slopes = refinement_slopes(T, steps, errors, m; descending=true)
    return (; bound, floor=f, used=m, slopes)
end

function refinement(name, levels, input, p, rate, floor)
    attempt(name) do
        n = collect(levels)
        !isempty(n) && all(k -> k isa Integer && k > 0, n) && increasing(n) ||
            error("Give increasing positive integer counts.")
        isnothing(p) != isnothing(rate) || error("Give either order or rate.")
        spectral = isnothing(p)
        bound = spectral ? rate : max(9//10*p, p-1//2)
        isfinite(bound) && bound > 0 || error("Use a finite positive order or rate.")
        states = nothing
        # Errors come in a list. Whatever cannot be listed is called as the solver.
        if name == :order && !applicable(iterate, input)
            all(i -> n[i+1]//n[i] == n[2]//n[1], 2:length(n)-1) ||
                error("Use a common refinement ratio for successive solutions.")
            states = [snapshot(input(k)) for k in n]
            errors = [distance(states[i], states[i+1]) for i in 1:length(n)-1]
        else
            errors = applicable(iterate, input) ? [e for e in input] : []
            length(n) == length(errors) || error("Supply one error per count.")
        end
        all(e -> isfinite(e) && e >= 0, errors) || error("Give finite nonnegative errors.")
        # The list itself may have no definite type, so ask the errors.
        T = isempty(errors) ? Float64 : float(mapreduce(typeof, promote_type, errors))
        f = isnothing(floor) ? 64eps(T) : floor
        isfinite(f) && f > 0 || error("Choose a finite positive rounding floor.")
        m = something(findfirst(<=(f), errors), length(errors)+1) - 1
        slopes = refinement_slopes(T, n, errors, m; spectral)
        data = (; levels=n, errors, states, slopes, floor=f, used=m, order=p, rate)
        any(>(f), errors[m+1:end]) && return Result(name, :fail, missing, bound,
            "Error rose above the rounding floor again, so inspect the fine levels.", data)
        m < 3 && all(>=(bound), slopes) && return unresolved(name,
            "Too few errors exceed the floor, so start coarser or raise precision.", data, bound)
        measure(name, minimum(slopes), bound,
            "Compare the least adjacent slope with the minimum and inspect the slowest pair.", data; lower=true)
    end
end
