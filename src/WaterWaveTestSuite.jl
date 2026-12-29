# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
Compare numerical waves with known motion, invariants, refinement laws,
device or thread parity, discrete adjoints, directional derivatives and Taylor jets.
The verification checks follow standard quantitative code-verification and
floating-point principles, see [Roache (1997)](@cite:Roache1997),
[Higham (2002)](@cite:Higham2002) and
[Oberkampf and Roy (2010)](@cite:Oberkampf2010).

```jldoctest
julia> using WaterWaveTestSuite; passed(check_order([4,8,16], [1/16,1/64,1/256], 2))
true
```
"""
module WaterWaveTestSuite
using Printf: @sprintf
using WaterWaveBase: RegimeValidityError

export passed, check_solution, check_order, check_resolution, check_conservation,
       check_reversal, check_symmetry, check_precision, check_repeatability,
       check_state, check_range, check_parity, check_adjoint, check_derivative,
       check_taylor, check_help, check_solver

struct Result
    name::Symbol
    verdict::Symbol
    value
    bound
    reason::String
    data::NamedTuple
end

struct Report <: AbstractVector{Result}
    rows::Vector{Result}
    unchecked::Dict{Symbol, String}
    Report(rows::Vector{Result}, unchecked::Dict{Symbol, String}) = new(rows, unchecked)
end
Base.size(r::Report) = size(r.rows)
Base.getindex(r::Report, i::Int) = r.rows[i]

"""
    passed(result)
    passed(report)

Return `true` for a successful comparison or a report with a changing known
solution and all required comparisons passed. Inspect `result.data` for the
measurements or `report.unchecked` for omitted comparisons.

```jldoctest
julia> using WaterWaveTestSuite; passed(check_conservation(1, 2; atol=0))
false
```
"""
passed(r::Result) = r.verdict === :pass
passed(r::Report) = any(x -> x.name == :solution, r) && all(passed, r)

short(x::AbstractFloat) = @sprintf("%.5g", x)
short(x::Rational{BigInt}) = ndigits(denominator(x); base=2) > 64 ? short(wide(x, 256)) : string(x)
short(x) = ismissing(x) ? "?" : string(x)
function Base.show(io::IO, r::Result)
    print(io, rpad(r.name, 24), " ", rpad(r.verdict, 11), lpad(short(r.value), 12),
          " ", lpad(short(r.bound), 12), "  ", r.reason)
end
function Base.show(io::IO, r::Report)
    println(io, "Comparison               Verdict         Measured        Bound  Interpretation")
    join(io, r, '\n')
    for (name, why) in sort!(collect(r.unchecked); by=first)
        print(io, "\n", rpad(name, 24), " unchecked   ", why)
    end
end
Base.show(io::IO, ::MIME"text/plain", r::Report) = show(io, r)

within(value, bound) = value <= bound
reported(value) = value
function measure(name, value, bound, reason, data; lower=false)
    isfinite(bound) && bound >= 0 || throw(ArgumentError("Choose a finite nonnegative bound."))
    ok = isfinite(value) && (lower ? value >= bound : within(value, bound))
    Result(name, ok ? :pass : :fail, reported(value), bound, reason, data)
end
unresolved(name, why, data=(;), bound=missing) = Result(name, :unresolved, missing, bound, why, data)

function attempt(f, name)
    try
        f()
    catch e
        e isa InterruptException && rethrow()
        msg = first(split(sprint(showerror, e), '\n'))
        Result(name, :fail, missing, missing, "Check the inputs for $name ($msg).", (; error=e))
    end
end

# A field is a number, an array or several fields, such as the pair (η, ψ), with or without names.
const Several = Union{Tuple{Any,Vararg}, NamedTuple{<:Any,<:Tuple{Any,Vararg}}}
is_field(x) = x isa Number || x isa AbstractArray || x isa Several

function snapshot(x)
    !isempty(x) && all(isfinite, x) || throw(ArgumentError("Supply nonempty finite fields."))
    copy(x)
end
snapshot(x::Several) = map(snapshot, x)

# Materialize device arrays (such as GPU buffers) to host memory in bulk before elementwise checks.
function to_host(x::Number)
    isfinite(x) || throw(ArgumentError("Supply nonempty finite fields."))
    x
end
to_host(x::Array) = snapshot(x)
to_host(x::AbstractArray) = snapshot(collect(x))
to_host(x::Several) = map(to_host, x)
to_host(x) = snapshot(x)

finite(x) = all(isfinite, x)
finite(x::Several) = all(finite, x)
shape(x) = axes(x)
shape(x::Several) = map(shape, x)

same_keys(a::Tuple{Vararg{Symbol}}, b::Tuple{Vararg{Symbol}}) =
    length(a) == length(b) && all(k -> k in b, a)

same_shape(x::Number, y::Number) = true
same_shape(x::AbstractArray, y::AbstractArray) = axes(x) == axes(y)
same_shape(x::Tuple, y::Tuple) =
    length(x) == length(y) && all(i -> same_shape(x[i], y[i]), eachindex(x))
same_shape(x::NamedTuple, y::NamedTuple) =
    same_keys(keys(x), keys(y)) && all(k -> same_shape(x[k], y[k]), keys(x))
same_shape(x::NamedTuple, y::Tuple) = same_shape(values(x), y)
same_shape(x::Tuple, y::NamedTuple) = same_shape(x, values(y))
same_shape(x, y) = false

# The type of the numbers in each field.
kind(x) = eltype(x)
kind(x::Several) = map(kind, x)

same_kind(x::Number, y::Number) = typeof(x) == typeof(y)
same_kind(x::AbstractArray, y::AbstractArray) = eltype(x) == eltype(y)
same_kind(x::Tuple, y::Tuple) =
    length(x) == length(y) && all(i -> same_kind(x[i], y[i]), eachindex(x))
same_kind(x::NamedTuple, y::NamedTuple) =
    same_keys(keys(x), keys(y)) && all(k -> same_kind(x[k], y[k]), keys(x))
same_kind(x::NamedTuple, y::Tuple) = same_kind(values(x), y)
same_kind(x::Tuple, y::NamedTuple) = same_kind(x, values(y))
same_kind(x, y) = kind(x) == kind(y)

field_isequal(x::NamedTuple, y::NamedTuple) =
    same_keys(keys(x), keys(y)) && all(k -> field_isequal(x[k], y[k]), keys(x))
field_isequal(x::Tuple, y::Tuple) =
    length(x) == length(y) && all(i -> field_isequal(x[i], y[i]), eachindex(x))
field_isequal(x::NamedTuple, y::Tuple) = field_isequal(values(x), y)
field_isequal(x::Tuple, y::NamedTuple) = field_isequal(x, values(y))
field_isequal(x, y) = isequal(x, y)

in_type(x, T) = real(eltype(x)) == T
in_type(x::Several, T) = all(y -> in_type(y, T), x)

field_maxabs(x::Number) = abs(x)
field_maxabs(x::AbstractArray) = maximum(abs, x)
field_maxabs(x::Several) = maximum(field_maxabs, values(x))

field_isreal(x::Number) = x isa Real
field_isreal(x::AbstractArray) = eltype(x) <: Real
field_isreal(x::Several) = all(field_isreal, values(x))

increasing(t) = all(i -> t[i] < t[i+1], 1:length(t)-1)
decreasing(t) = all(i -> t[i] > t[i+1], 1:length(t)-1)

include("wide.jl")

# Measure eps(T) in the caller's arithmetic before converting the spacing.
function spacing(T)
    e = eps(T)
    isfinite(e) && e > 0 || error("The spacing of $T at one must be positive and finite.")
    wide(e, max(256, precision(BigFloat)))
end
eps_gt(T1, T2) = spacing(T1) > spacing(T2)

const Exact = Union{Integer, Rational, AbstractIrrational}
fraction(x) = Rational{BigInt}(x)
function fraction(x::BigFloat)
    # ldexp in Rational{BigInt}(x) can round x to the current precision.
    # Base.decompose reads its stored significand, exponent and sign directly.
    n, e, d = Base.decompose(x)
    e >= 0 ? (n << e) // d : n // (BigInt(d) << -e)
end
fraction(x::AbstractIrrational) = fraction(BigFloat(x; precision=1024))

function mixed_difference(x::T, y::Exact; keep_exact=false) where {T<:AbstractFloat}
    iszero(y) && return x
    q = fraction(x) - fraction(y)
    z = wide(q, max(256, precision(BigFloat)))
    d = T(z)
    # Keep an exactly representable result compact, but never round a
    # solution error across a tolerance or erase a nonzero difference.
    keep_exact && (!isfinite(d) || fraction(d) != q) && return q
    iszero(d) && !iszero(q) ? z : d
end
difference(x, y) = x - y
difference(x::Exact, y::Exact) = big(x) - big(y)
difference(x::Exact, y::AbstractFloat) = -mixed_difference(y, x)
difference(x::AbstractFloat, y::Exact) = mixed_difference(x, y)
difference(x::Union{Real, Complex}, y::Union{Real, Complex}) =
    complex(difference(real(x), real(y)), difference(imag(x), imag(y)))
difference(x::Real, y::Real) = x - y

gap(x, y) = abs(difference(x, y))
# Selecting an operand avoids narrowing a rational error in a mixed field.
larger(x, y) = isless(x, y) ? y : x
distance(x, y) = apart(gap, snapshot(x), snapshot(y))
apart(metric, x::Number, y::Number) = metric(x, y)
function apart(metric, x, y)
    axes(x) == axes(y) || throw(DimensionMismatch("Compare the same grid and fields."))
    mapreduce(p -> apart(metric, first(p), last(p)), larger, zip(x, y))
end
# Two sets of named fields are compared name by name, in whatever order they stand.
function apart(metric, x::NamedTuple, y::NamedTuple)
    same_keys(keys(x), keys(y)) || throw(DimensionMismatch(
        "Compare fields of the same names, here $(join(keys(x), ", ")) with $(join(keys(y), ", "))."))
    apart(metric, values(x), values(y[keys(x)]))
end
apart(metric, x::NamedTuple, y) = apart(metric, values(x), y)
apart(metric, x, y::NamedTuple) = apart(metric, x, values(y))

# Linear combinations, complex perturbations and sesquilinear pairings on general fields.
field_add_scaled(u::Number, h::Number, v::Number) = u + h * v
function field_add_scaled(u::AbstractArray, h::Number, v::AbstractArray)
    axes(u) == axes(v) || throw(DimensionMismatch("Compare the same grid and fields."))
    u .+ h .* v
end
function field_add_scaled(u::Tuple, h::Number, v::Tuple)
    length(u) == length(v) || throw(DimensionMismatch("Compare the same grid and fields."))
    ntuple(i -> field_add_scaled(u[i], h, v[i]), length(u))
end
function field_add_scaled(u::NamedTuple, h::Number, v::NamedTuple)
    same_keys(keys(u), keys(v)) || throw(DimensionMismatch(
        "Compare fields of the same names, here $(join(keys(u), ", ")) with $(join(keys(v), ", "))."))
    NamedTuple{keys(u)}(field_add_scaled(values(u), h, values(v[keys(u)])))
end
field_add_scaled(u::NamedTuple, h::Number, v::Tuple) =
    NamedTuple{keys(u)}(field_add_scaled(values(u), h, v))
field_add_scaled(u::Tuple, h::Number, v::NamedTuple) =
    field_add_scaled(u, h, values(v))

field_add_complex_step(u::Number, h::Real, v::Number) = complex(u, h * v)
function field_add_complex_step(u::AbstractArray, h::Real, v::AbstractArray)
    axes(u) == axes(v) || throw(DimensionMismatch("Compare the same grid and fields."))
    complex.(u, h .* v)
end
function field_add_complex_step(u::Tuple, h::Real, v::Tuple)
    length(u) == length(v) || throw(DimensionMismatch("Compare the same grid and fields."))
    ntuple(i -> field_add_complex_step(u[i], h, v[i]), length(u))
end
function field_add_complex_step(u::NamedTuple, h::Real, v::NamedTuple)
    same_keys(keys(u), keys(v)) || throw(DimensionMismatch(
        "Compare fields of the same names, here $(join(keys(u), ", ")) with $(join(keys(v), ", "))."))
    NamedTuple{keys(u)}(field_add_complex_step(values(u), h, values(v[keys(u)])))
end
field_add_complex_step(u::NamedTuple, h::Real, v::Tuple) =
    NamedTuple{keys(u)}(field_add_complex_step(values(u), h, v))
field_add_complex_step(u::Tuple, h::Real, v::NamedTuple) =
    field_add_complex_step(u, h, values(v))

field_imag_div(w::Number, h::Real) = imag(w) / h
field_imag_div(w::AbstractArray, h::Real) = imag.(w) ./ h
field_imag_div(w::Several, h::Real) = map(x -> field_imag_div(x, h), w)

field_diff_div(a::Number, b::Number, d::Real) = difference(a, b) / d
function field_diff_div(a::AbstractArray, b::AbstractArray, d::Real)
    axes(a) == axes(b) || throw(DimensionMismatch("Compare the same grid and fields."))
    difference.(a, b) ./ d
end
function field_diff_div(a::Tuple, b::Tuple, d::Real)
    length(a) == length(b) || throw(DimensionMismatch("Compare the same grid and fields."))
    ntuple(i -> field_diff_div(a[i], b[i], d), length(a))
end
function field_diff_div(a::NamedTuple, b::NamedTuple, d::Real)
    same_keys(keys(a), keys(b)) || throw(DimensionMismatch(
        "Compare fields of the same names, here $(join(keys(a), ", ")) with $(join(keys(b), ", "))."))
    NamedTuple{keys(a)}(field_diff_div(values(a), values(b[keys(a)]), d))
end
field_diff_div(a::NamedTuple, b::Tuple, d::Real) =
    NamedTuple{keys(a)}(field_diff_div(values(a), b, d))
field_diff_div(a::Tuple, b::NamedTuple, d::Real) =
    field_diff_div(a, values(b), d)

function field_horner(coeffs, h::Number)
    acc = coeffs[end]
    for k in (length(coeffs) - 1):-1:1
        acc = field_add_scaled(coeffs[k], h, acc)
    end
    acc
end

# Widen before conjugation as well as multiplication. Negating the most
# negative imaginary part can overflow even when the multiplier is one.
const IntegerScalar = Union{Integer, Complex{<:Integer}}
field_dot(x::IntegerScalar, y::IntegerScalar) = conj(big(x)) * big(y)
field_dot(x::Number, y::Number) = conj(x isa Complex{<:Integer} ? big(x) : x) * y
function field_dot(x::AbstractArray, y::AbstractArray)
    axes(x) == axes(y) || throw(DimensionMismatch("Compare the same grid and fields."))
    sum(pair -> field_dot(first(pair), last(pair)), zip(x, y))
end
function field_dot(x::Tuple, y::Tuple)
    length(x) == length(y) || throw(DimensionMismatch("Compare the same grid and fields."))
    sum(i -> field_dot(x[i], y[i]), eachindex(x))
end
function field_dot(x::NamedTuple, y::NamedTuple)
    same_keys(keys(x), keys(y)) || throw(DimensionMismatch(
        "Compare fields of the same names, here $(join(keys(x), ", ")) with $(join(keys(y), ", "))."))
    sum(k -> field_dot(x[k], y[k]), keys(x))
end
field_dot(x::NamedTuple, y::Tuple) = field_dot(values(x), y)
field_dot(x::Tuple, y::NamedTuple) = field_dot(x, values(y))

include("refinement.jl")
include("checks.jl")
include("parity.jl")
include("operators.jl")
include("solver.jl")
end
