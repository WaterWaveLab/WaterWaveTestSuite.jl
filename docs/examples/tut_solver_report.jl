# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite, WaterWaveBase
struct Swell{T}
    ω::T
    loss::T
    declare::Bool
end
function sr_make(T; ω=sqrt(T(2)), loss=0, declare=true)
    Swell(ω, T(loss), declare), T[1 0; 0 1]
end
function WaterWaveBase.evolve!(u, p::Swell, t)
    s, c = sincos(p.ω * t / 2)
    R = [c s; -s c]
    u .= exp(-p.loss * t) .* (R * (R * u))
end
WaterWaveBase.reverse_flow!(u, ::Swell) = (u[2, :] .*= -1; u)
WaterWaveBase.capabilities(p::Swell) = SolverCapabilities(
    horizontal_dimension=1, domain_type=PeriodicBoxDomain,
    conserves_energy=p.declare, time_reversible=p.declare,
    arbitrary_precision=p.declare, well_balanced=p.declare,
    differentiable=p.declare)
WaterWaveBase.conserved_quantities(p::Swell, u) =
    p.declare ? (energy=sum(abs2, u)/2,) : (;)
function sr_exact(T, t)
    θ = sqrt(T(2)) * T(t)
    T[cos(θ) sin(θ); -sin(θ) cos(θ)]
end
sr_times = [1, 3]
sr_field = 0.04
sr_min = check_solver(T -> sr_make(T; declare=false);
    times=sr_times, exact=sr_exact, known=(;), atol=sr_field)
@assert passed(sr_min) && length(sr_min) == 2
@assert length(sr_min.unchecked) == 8
@assert all(k -> haskey(sr_min.unchecked, k),
            (:conservation, :reversal, :precision, :symmetry))
sr_period = 2π / sqrt(2.0)
@assert maximum(abs, sr_exact(Float64, sr_period) - [1 0; 0 1]) < 1e-14
println("Period ", round(sr_period; digits=5), ". Passed with ",
        length(sr_min.unchecked), " checks omitted.")
println(sr_min.unchecked[:conservation])
##
sr_row(report, key) = only(r for r in report if r.name == key)
sr_energy = Symbol("conservation.energy")
sr_budget = (energy=T -> 16eps(T),)
sr_need = (:symmetry, :order)
sr_declared(make) = check_solver(make; times=sr_times, exact=sr_exact,
    known=(energy=1,), budgets=sr_budget, atol=sr_field, required=sr_need)
sr_gap = sr_declared(sr_make)
sr_missing = [r.name for r in sr_gap if !passed(r)]
@assert !passed(sr_gap)
sr_gaps = (:well_balanced, :differentiable, sr_need...)
@assert Set(sr_missing) == Set(sr_gaps)
@assert all(k -> sr_row(sr_gap, k).verdict == :unresolved, sr_missing)
@assert sr_row(sr_gap, sr_energy).data.initial == 1
@assert sr_row(sr_gap, :reversal).data.target == [1 0; 0 -1]
@assert sr_row(sr_gap, :reversal).value <= 32eps(Float64)
println("Unresolved rows are ", join(sr_missing, ", "))
##
sr_damped(T) = sr_make(T; loss=1//100)
sr_bad = sr_declared(sr_damped)
@assert !passed(sr_bad) && passed(sr_row(sr_bad, :solution))
@assert sr_row(sr_bad, :precision).verdict == :fail
sr_loss = 1 - exp(-2 * last(sr_times)/100)
for key in (:solution, sr_energy, :reversal)
    r = sr_row(sr_bad, key)
    if key != :solution
        @assert r.verdict == :fail && abs(r.value - sr_loss) < 1e-14
    end
    println(key, " measured ", round(r.value; sigdigits=6),
            " against ", round(r.bound; sigdigits=4))
end
##
sr_tol(T) = 32eps(T)
function sr_evidence(make)
    p, u = make(Float64)
    flow(x, t=1.0) = WaterWaveBase.evolve!(copy(x), p, t)
    shift(x) = [-x[:, 2] x[:, 1]]
    rest = check_solution(sr_times, t -> flow(zero(u), t),
                          t -> zero(u); atol=0)
    tangent = check_derivative(flow, u, u, sr_exact(Float64, 1);
        method=:central, step=0.5, atol=sr_tol(Float64))
    symmetry = check_symmetry(u, flow, shift; order=4,
                              atol=sr_tol(Float64))
    gauge(t) = flow(u, t)[1, 1]
    speed = -sqrt(2.0) * sin(sqrt(2.0))
    err(n) = abs(n * (gauge(1+1/n) - gauge(1-1/n))/2 - speed)
    counts = [8, 16, 32]
    order = check_order(counts, err.(counts), 2)
    (; well_balanced=rest, differentiable=tangent, symmetry, order)
end
sr_types = (Float32, Float64, BigFloat)
sr_full(make, atol; types=sr_types) = check_solver(make;
    times=sr_times, exact=sr_exact, known=(energy=1,), budgets=sr_budget,
    atol, precision_types=types, extra=sr_evidence(make),
    required=sr_need)
sr_ok = sr_full(sr_make, sr_tol)
@assert passed(sr_ok) && length(sr_ok) == 9
sr_open = (:resolution, :repeatability, :help)
@assert Set(keys(sr_ok.unchecked)) == Set(sr_open)
@assert sr_row(sr_ok, :precision).data.types == sr_types
println("Passed ", length(sr_ok), " rows. Still open are ",
        join(sort(collect(keys(sr_ok.unchecked))), ", "))
##
sr_rounded(T) = sr_make(T; ω=T(sqrt(2.0)))
sr_pair = (Float32, BigFloat)
sr_fixed = sr_full(sr_rounded, 1e-12; types=sr_pair)
sr_typed = sr_full(sr_rounded, sr_tol; types=sr_pair)
sr_plateau = sr_full(sr_rounded, 1e-12)
sr_errors(r) = sr_row(r, :precision).data.errors
@assert passed(sr_fixed) && !passed(sr_typed) && !passed(sr_plateau)
@assert sr_errors(sr_fixed) == sr_errors(sr_typed)
@assert sr_row(sr_typed, :precision).verdict == :fail
@assert sr_row(sr_plateau, :precision).verdict == :fail
@assert sr_tol(BigFloat) < last(sr_errors(sr_typed)) < 1e-12
@assert 16 * last(sr_errors(sr_plateau)) > sr_errors(sr_plateau)[2]
@assert last(sr_errors(sr_ok)) <= sr_tol(BigFloat)
for r in (sr_plateau, sr_ok)
    println("Errors with ", sr_row(r, :precision).verdict, " verdict ",
            join(round.(Float64.(sr_errors(r)); sigdigits=3), ", "))
end
