# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using WaterWaveBase: AbstractWaveState, capabilities, conserved_quantities, evolve!, reverse_flow!, surface_elevation

# An array, or a tuple of arrays, is compared as it is.
elevation_or_state(problem, state) = state
elevation_or_state(problem, state::AbstractWaveState) = surface_elevation(problem, state)

# One finite nonnegative number, or a function that gives one for each precision.
function allowance(a, T, name="atol")
    x = a isa Number ? a : applicable(a, T) ? a(T) : throw(ArgumentError(
        "Give an allowance as one number, also for a pair such as the momentum, or as a function of the precision (got $a)."))
    x isa Real && isfinite(x) && x >= 0 || throw(ArgumentError("Give a finite nonnegative $name (got $x)."))
    x
end

named(r, name) = Result(name, r.verdict, r.value, r.bound, r.reason, r.data)
function conservation!(rows, unchecked, state, caps, known, budgets, atol)
    a, b = state.data.initial.values, state.data.final.values
    names = union(collect(Symbol, keys(a)), keys(b), keys(known))
    caps.conserves_energy && push!(names, :energy)
    caps.conserves_momentum && push!(names, :momentum)
    isempty(names) && (unchecked[:conservation] = "No invariants were given.")
    unknown = setdiff(keys(budgets), names)
    isempty(unknown) || throw(ArgumentError(
        "Name in budgets only quantities that the solver reports. Got $(join(unknown, ", ")) for $(join(unique(names), ", "))."))
    for q in unique(names)
        name = Symbol("conservation.", q)
        if haskey(a, q) && haskey(b, q)
            r = check_conservation(a[q], b[q]; known=get(known, q, nothing), atol=get(budgets, q, atol))
            hint = passed(r) || ismissing(r.value) || haskey(budgets, q) ? "" : " Use budgets if $q needs its own allowance."
            push!(rows, Result(name, r.verdict, r.value, r.bound, r.reason * hint, r.data))
        else
            push!(rows, unresolved(name, "Supply $q at both ends to measure its drift."))
        end
    end
end

"""
    check_solver(make; times, atol, exact = nothing, T = Float64,
                 observe = nothing, known = (;), budgets = (;),
                 precision_types = (Float32, Float64, BigFloat),
                 extra = (;), required = ())

Return a report on `make(T)`, which gives a fresh problem and state. The
report is a vector of comparisons, and its dictionary `report.unchecked` names
the missing ones, assembling the systematic code-verification checks surveyed
by [Roache (1997)](@cite:Roache1997), [Roy (2005)](@cite:Roy2005a) and
[Oberkampf and Roy (2010)](@cite:Oberkampf2010). Give positive times in
increasing order. The initial time is added.
The motion is compared with `exact(T,t)` (an exact wave, a manufactured
solution as in [Roache (2002)](@cite:Roache2002), or a much finer reference
run). For an `AbstractWaveState` this is
the surface elevation, and any other state is taken as it is. To compare
something else, pass `observe(problem, state)`.

The error may reach `atol`, a number or a function `atol(T)`. A conserved
quantity in other units gets its own allowance by name, for example
`budgets=(energy=1e-6, momentum=1e-7)`. Give independent values of these
quantities in `known`. The rows `conservation.volume` and
`conservation.excess_volume` check total water volume and signed excess over
still water separately when supplied. When `arbitrary_precision` is declared,
`precision_types` sets the precision ladder passed to [`check_precision`](@ref)
(allowing extended types such as `Double64`, see [Bailey (2005)](@cite:Bailey2005)).

A report needs observable motion matching a known solution. Add other
results by name in `extra` and list indispensable names in `required`.
Use the comparison name as the key, for example
`extra=(order=check_order([1,2,4], [1,1/4,1/16], 2),)`. Only for a capability
with no built-in comparison, name the experiment after the capability.
The energy row is named `Symbol("conservation.energy")`.

```jldoctest
julia> using WaterWaveTestSuite, WaterWaveBase; struct Decay end

julia> WaterWaveBase.capabilities(::Decay) = SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain);

julia> WaterWaveBase.conserved_quantities(::Decay, u) = (;);

julia> WaterWaveBase.evolve!(u, ::Decay, t) = (u .*= exp(-t));

julia> make(T) = (Decay(), ones(T,4));

julia> passed(check_solver(make; times=[1,2], exact=(T,t) -> fill(exp(-t),4), atol=0))
true
```
"""
function check_solver(make; times, atol, exact=nothing, T=Float64, observe=nothing,
                      known=(;), budgets=(;), precision_types=(Float32, Float64, BigFloat),
                      extra=(;), required=())
    observe = something(observe, elevation_or_state)
    rows, unchecked = Result[], Dict{Symbol, String}()
    report = Report(rows, unchecked)
    tol = allowance(atol, T)
    budgets = Dict{Symbol, Any}(q => allowance(a, T, "budget for $q") for (q, a) in pairs(budgets))
    for (name, r) in pairs(extra)
        r isa Result || throw(ArgumentError("Give in extra the result of one comparison for $name (got $r)."))
        r.name == name || name in only_declared ||
            throw(ArgumentError("Got $(r.name) for $name. Match the key to the comparison name."))
    end
    moments = collect(times)
    t = T[0; moments]
    length(t) >= 3 && all(isfinite, t) && increasing(t) ||
        throw(ArgumentError("Give at least two increasing positive times including an interior time."))
    field(x) = applicable(observe, x...) ? observe(x...) : throw(ArgumentError("Give observe as a function of the problem and the state."))
    advance!(x) = evolve!(last(x), first(x), last(t))
    function diagnose(x)
        q = conserved_quantities(x...)
        q isa NamedTuple || error("Return conserved quantities as a named tuple.")
        q
    end
    state = check_state(() -> make(T), advance!, diagnose; observe=field)
    push!(rows, state)
    if !passed(state)
        unchecked[:solution] = "Correct the invalid states before comparing the motion and capabilities."
        return report
    end
    caps = capabilities(first(make(T)))
    precise = caps.arbitrary_precision && !isnothing(exact)
    pt = applicable(iterate, precision_types) ? collect(precision_types) : Any[]
    valid_last = !isempty(pt) && last(pt) isa Type && isconcretetype(last(pt)) && last(pt) <: AbstractFloat
    finest_type = valid_last ? last(pt) : BigFloat
    finest = precise ? allowance(atol, finest_type) : tol
    conservation!(rows, unchecked, state, caps, known, budgets, tol)
    if caps.time_reversible
        flip!(x) = reverse_flow!(last(x), first(x))
        push!(rows, check_reversal(make(T), advance!, flip!; observe=field, atol=tol))
    else
        unchecked[:reversal] = "Time reversibility was not declared."
    end
    function solve(S, s)
        p, u = make(S)
        iszero(s) || evolve!(u, p, S(s))
        observe(p, u)
    end
    if isnothing(exact)
        push!(rows, unresolved(:solution, "Supply a changing known solution at the sampled times, or a much finer run if no formula is known."))
    else
        r = check_solution(t, s -> solve(T, s), s -> exact(T, s); atol=tol)
        push!(rows, r)
        if passed(r)
            excursion(u) = maximum(x -> distance(x, first(u)), u)
            motion = min(excursion(r.data.fields), excursion(r.data.reference))
            motion > tol || push!(rows, unresolved(:motion,
                "Motion is below the error budget, so choose a changing wave and other times.", (; motion), tol))
        end
    end
    if precise
        push!(rows, attempt(:precision) do
            ref_type = valid_last && eps_gt(BigFloat, finest_type) ? finest_type : BigFloat
            check_precision(S -> solve(S, last(moments)),
                            exact(ref_type, ref_type(last(moments)));
                            atol=finest, types=precision_types)
        end)
    elseif caps.arbitrary_precision
        push!(rows, unresolved(:precision, "Supply a reference for the precision comparison."))
    else
        unchecked[:precision] = "Arbitrary precision was not declared."
    end
    complete!(report, caps, extra, required)
end

# A solver may declare these, and the library has no comparison of such a name.
const only_declared = (:well_balanced, :discrete_reciprocity, :differentiable, :gpu_capable,
                       :variable_bed, :moving_bed, :overturning, :surface_tension)
function complete!(report, caps, extra, required)
    rows, unchecked = report.rows, report.unchecked
    for (name, r) in pairs(extra)
        any(x -> x.name == name, rows) && throw(ArgumentError("Duplicate $name. Give each comparison a distinct name."))
        delete!(unchecked, name)
        push!(rows, named(r, name))
    end
    for name in (:order, :resolution, :symmetry, :repeatability, :help)
        haskey(extra, name) || (unchecked[name] = "Supply a separate $name experiment if applicable.")
    end
    declared = filter(q -> hasproperty(caps, q) && getproperty(caps, q), only_declared)
    for name in union(required, declared)
        any(x -> x.name == name, rows) && continue
        delete!(unchecked, name)
        push!(rows, unresolved(name,"Supply the required $name comparison in extra."))
    end
    report
end
