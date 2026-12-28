# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

struct Rotation
    velocity::Int
end
WaterWaveBase.capabilities(::Rotation) = SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain,
    conserves_energy=true, time_reversible=true, arbitrary_precision=true)
WaterWaveBase.evolve!(u, p::Rotation, t) = (u .*= cis(p.velocity*t))
WaterWaveBase.reverse_flow!(u, ::Rotation) = (u .= conj.(u))
WaterWaveBase.conserved_quantities(::Rotation, u) = (energy=sum(abs2, u)/2, )
rotation(T) = (Rotation(1), Complex{T}[1])
# A time loop that executes no steps leaves every observable fixed.
idle(T) = (Rotation(0), Complex{T}[1])
target(T, t) = [complex(cos(t), sin(t))]
row(report, name) = only(x for x in report if x.name == name)

struct Basin
    nan::Bool
end
WaterWaveBase.capabilities(::Basin) = SolverCapabilities(horizontal_dimension=1, domain_type=BoundedBasinDomain,
    conserves_momentum=true, well_balanced=true)
WaterWaveBase.evolve!(u, p::Basin, t) = fill!(u, p.nan ? NaN : t)
WaterWaveBase.conserved_quantities(::Basin, u) = (;)

@testset "Deciding from a report" begin
    options = (;times=(1//3, 1), atol=T -> 256eps(T), known=(energy=1//2, ))
    for T in (Float32, Float64, BigFloat)
        report = check_solver(rotation; T, exact=target, options...)
        @test report isa AbstractVector
        @test passed(report)
        @test all(passed, report)
        @test Set(x.name for x in report) == Set([:state, :solution, :reversal, :precision, Symbol("conservation.energy")])
        @test haskey(report.unchecked, :order)
        @test occursin("unchecked", string(report))
    end
    @test !passed(check_solver(idle; exact=target, options...))
    fixed = check_solver(idle; exact=(T, t) -> Complex{T}[1], options...)
    @test row(fixed, :motion).verdict == :unresolved && !passed(fixed)
    @test !passed(check_solver(rotation; options...))
    no_order = check_solver(rotation;exact=target, required=(:order, ), options...)
    @test row(no_order, :order).verdict == :unresolved && !passed(no_order)
    order = check_order([1, 2, 4], [1, 1/4, 1/16], 2)
    @test passed(check_solver(rotation; exact=target, extra=(; order), required=(:order, ), options...))
    basin(T) = (Basin(false), zeros(T, 1))
    broken(T) = (Basin(true), zeros(T, 1))
    r = check_solver(basin; times=(1, 2), atol=0, exact=(T, t) -> [t])
    @test !passed(r)
    @test row(r, Symbol("conservation.momentum")).verdict == :unresolved
    @test row(r, :well_balanced).verdict == :unresolved
    lake = check_solution([0,1], t -> evolve!([0.], Basin(false), t), t -> [0.]; atol=0)
    experiment = check_solver(basin; times=(1, 2), atol=0, extra=(well_balanced=lake, ))
    @test row(experiment, :well_balanced).verdict == :fail
    @test row(check_solver(broken;times=(1, 2), atol=0), :state).verdict == :fail
    @test occursin(order.reason, sprint(show, order))
    @test count(==('\n'), string(order)) <= 1
end

@testset "Required evidence" begin
    report(extra) = check_solver(rotation; times=(1//3, 1), exact=target, atol=T -> 256eps(T),
                                 required=(:order, ), extra)
    weak = check_order([2, 4, 8], [0, 0, 0], 2)
    slow = check_order([2, 4, 8], [1, 1/2, 1/4], 2)
    @test !passed(report((order=weak, )))
    @test !passed(report((order=slow, )))
    @test_throws ArgumentError report((solution=weak, ))
    unrelated = check_conservation(1, 1; atol=0)
    @test_throws ArgumentError report((order=unrelated, ))
    @test_throws ArgumentError report((other=unrelated, ))
    @test_throws ArgumentError check_solver(rotation;times=(1, ), atol=0)
    for atol in (-1, NaN, T -> -eps(T), T -> (1, 1))
        @test_throws "finite nonnegative atol" check_solver(rotation; times=(1//3, 1), exact=target, atol)
    end
    # A budget, the allowance in high precision and an entry of extra are looked at in the same way.
    call(; options...) = check_solver(rotation; times=(1//3, 1), exact=target, atol=T -> 256eps(T), options...)
    for energy in (-1.0, NaN, Inf, 1 + 0im, T -> -eps(T))
        @test_throws "finite nonnegative budget for energy" call(; budgets=(; energy))
    end
    @test passed(call(; budgets=(energy=T -> 256eps(T), )))
    @test_throws "Name in budgets only" call(; budgets=(mass=1, ))
    @test_throws "finite nonnegative atol" call(; atol=T -> T == BigFloat ? -1 : 256eps(T))
    @test_throws "result of one comparison for order" call(; extra=(order=123, ))
    @test_throws "result of one comparison for order" call(; extra=(order=call(), ))
    @test row(call(; required=(:bogus, )), :bogus).verdict == :unresolved
    # The times may come from an iterator that can be read only once.
    once = check_solver(rotation; times=Iterators.Stateful((1//3, 1)), exact=target, atol=T -> 256eps(T), known=(energy=1//2, ))
    @test passed(once) && row(once, :precision).verdict == :pass
    wrong = check_solver(rotation;times=(1//3, 1), exact=target, atol=T -> 256eps(T), known=(energy=1, ))
    @test !passed(wrong) && row(wrong, Symbol("conservation.energy")).verdict == :fail
end

# Two cells of unit width and still-water depth two exchange water.
struct TwoCells end
WaterWaveBase.capabilities(::TwoCells) = SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain)
WaterWaveBase.evolve!(u, ::TwoCells, t) = (u[1] += t; u[2] -= t; u)
WaterWaveBase.excess_volume(::TwoCells, u) = sum(u)
WaterWaveBase.volume(p::TwoCells, u) = 4 + excess_volume(p, u)
WaterWaveBase.conserved_quantities(p::TwoCells, u) = (; volume=volume(p,u), excess_volume=excess_volume(p,u))

@testset "Total and excess volume have distinct conservation rows" begin
    make(T) = (TwoCells(), T[0, -1//2])
    exact(T, t) = T[t, -1//2-t]
    report = check_solver(make; times=(1//4, 1//2), exact, atol=0, known=(volume=7//2, excess_volume=-1//2))
    @test passed(report)
    @test passed(row(report, Symbol("conservation.volume")))
    @test passed(row(report, Symbol("conservation.excess_volume")))
    wrong = check_solver(make; times=(1//4, 1//2), exact, atol=0, known=(volume=-1//2, excess_volume=-1//2))
    @test row(wrong, Symbol("conservation.volume")).verdict == :fail
    @test passed(row(wrong, Symbol("conservation.excess_volume")))
end

# The height of a hanging mass turns with unit frequency. Its energy is a million times larger than its height.
struct Hanging <: AbstractWaveProblem{1,Float64}
    drift::Float64
end
struct Height{T} <: AbstractWaveState{1,T}
    y::Vector{Complex{T}}
end
struct Bare{T} <: AbstractWaveState{1,T}
    y::Vector{Complex{T}}
end
WaterWaveBase.capabilities(::Hanging) = SolverCapabilities(horizontal_dimension=1, domain_type=PeriodicBoxDomain,
    conserves_energy=true)
WaterWaveBase.evolve!(s, p::Hanging, t) = (s.y .*= cis(t) * (1 + p.drift*t); s)
WaterWaveBase.surface_elevation(s::Height) = real(s.y)
WaterWaveBase.conserved_quantities(::Hanging, s) = (energy=1e6sum(abs2, s.y), )

@testset "What a report compares and with which allowance" begin
    options = (;times=(1//3, 1), exact=(T, t) -> T[cos(t)], atol=T -> 1e6eps(T), known=(energy=1e6, ))
    hang(drift, S=Height) = T -> (Hanging(drift), S(Complex{T}[1]))
    # The state is observed through its surface, and the energy asks for its own allowance.
    single = check_solver(hang(1e-12); options...)
    energy = row(single, Symbol("conservation.energy"))
    @test passed(row(single, :solution)) && energy.verdict == :fail
    @test occursin("budgets", energy.reason)
    for allowance in (1e-4, T -> 1e12eps(T))
        report = check_solver(hang(1e-12); options..., budgets=(energy=allowance, ))
        @test passed(report)
        @test row(report, Symbol("conservation.energy")).bound ≈ (allowance isa Number ? allowance : allowance(Float64))
    end
    lost = row(check_solver(hang(1e-9); options..., budgets=(energy=1e-4, )), Symbol("conservation.energy"))
    @test lost.verdict == :fail && !occursin("budgets", lost.reason)
    @test_throws "Got mass for energy" check_solver(hang(0); options..., budgets=(energy=1, mass=1))
    # Another observation reads the problem as well as the state.
    scaled = check_solver(hang(0); options..., exact=(T, t) -> T[sin(t)], observe=(p, s) -> imag(s.y) .+ p.drift)
    @test passed(scaled)
    hidden = check_solver(hang(0, Bare); options...)
    @test row(hidden, :state).verdict == :fail
    @test occursin("surface_elevation", row(hidden, :state).reason)
    @test_throws "as one number" check_solver(hang(0); options..., budgets=(energy=(1, 1), ))
    @test occursin("the problem and the state", row(check_solver(hang(0); options..., observe=s -> real(s.y)), :state).reason)
end
