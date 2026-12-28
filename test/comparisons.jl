# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function refused(r, name)
    @test r.name == name && r.verdict == :fail
    @test !ismissing(r.value) && !passed(r)
end

@testset "The precision ladder uses the caller's spacing" begin
    for bits in (32, 53, 64, 256)
        setprecision(BigFloat, bits) do
            for types in ((Float64, BigFloat), (BigFloat, Float64), (BigFloat, BigFloat))
                calls = DataType[]
                solve(T) = (push!(calls, T); T[T === first(types) ? 1 : 0])
                r = check_precision(solve, [0]; types, atol=0)
                if eps(first(types)) > eps(last(types))
                    @test passed(r) && Tuple(calls) == types
                else
                    @test r.verdict == :fail && isempty(calls)
                end
            end
            @test precision(BigFloat) == bits
        end
    end
end

@testset "An exact error survives selection of the worst sample" begin
    for (T, exponent) in ((Float32, 152), (Float64, 1076))
        tiny = 1 // big(2)^exponent
        r = check_solution([0, 1], t -> zero(T), t -> tiny; atol=0)
        @test r.verdict == :fail && r.value == tiny
        @test passed(check_solution([0, 1], t -> tiny, t -> zero(T); atol=tiny))
        r = check_solution([0, 1], t -> (a=zero(T), b=T[0, 0]),
                           t -> (b=[1, 1 + t*tiny], a=1); atol=one(T))
        @test r.verdict == :fail && r.value == 1 + tiny
        @test r.data.errors[1] == 1 && r.data.errors[2] > 1
        z = complex(zero(T), zero(T))
        r = check_solution([0, 1], t -> (z, zero(T)),
                           t -> (complex(1, t*tiny), 1); atol=1)
        @test r.verdict == :fail && r.data.squared_error == 1 + tiny^2
        @test occursin("time 1", r.reason)
        @test passed(check_solution([0, 1], t -> complex(3tiny, 4tiny),
                                    t -> z; atol=5tiny))
        @test check_solution([0, 1], t -> z, t -> complex(0, tiny); atol=0).value == tiny
    end
    stored = BigFloat(1 + 1 // big(2)^100; precision=256)
    setprecision(BigFloat, 64) do
        r = check_solution([0, 1], t -> stored, t -> 1; atol=0)
        @test r.verdict == :fail && r.value == 1 // big(2)^100
    end
end

@testset "A travelling wave" begin
    times = [1/3, 1.0]
    compare(f, g) = check_solution(times, f, g; atol=256eps())
    refused(compare(depth, wave), :solution)
    wrong = compare(wrong_wave, wave)
    refused(wrong, :solution)
    @test last(wrong.data.errors) <= wrong.bound
    refused(compare(lost_mean, t -> wave(t; mean=1//4)), :solution)
    refused(compare(t -> filtered(t, 7), t -> wave(t;k=7)), :solution)
    @test passed(compare(t -> filtered(t, 1), wave))
    nodes = 2π*(0:16)/17
    @test passed(check_solution(nodes, between, cos; atol=256eps()))
    refused(check_solution(nodes .+ π/34, between, cos; atol=256eps()), :solution)
    for T in (Float32, Float64, BigFloat), n in (16, 17)
        left(t) = wave(t; c=-1, n)
        reference(t) = [cos(2T(π)*j/n+t) for j in 0:n-1]
        @test passed(check_solution(T[1//3, 1], left, reference; atol=256eps(T)))
    end
    η = wave(0.0;k=6)
    square(f) = check_solution(times, t -> t .* f(η), t -> fill(t/2, 17); atol=256eps())
    refused(square(aliased), :solution)
    @test passed(square(projected))
    for transform in (coefficients, twice, unscaled)
        energy(t) = spectral_energy(transform, wave(t))
        r = check_conservation(energy(0.0), energy(1.0); known=1//4, atol=256eps())
        transform == coefficients ? (@test passed(r)) : refused(r, :conservation)
    end
end

@testset "Nonlinear rotation" begin
    compare(f, a) = check_solution([1/3, 1.0], t -> f(a, t), t -> phase(a, t); atol=256eps())
    refused(compare(factor, 0.5), :solution)
    refused(compare(extra_step, 0.5), :solution)
    @test passed(compare(clipped, 0.5))
    refused(compare(clipped, 1.5), :solution)
    invariant(f) = check_conservation(f(0.5), f(phase(0.5, 1.0)); known=63//2000, atol=256eps())
    @test passed(invariant(energy_value))
    refused(invariant(doubled), :conservation)
    exact = BigFloat(1//2)*cis(BigFloat(251//1000))
    precision_test(f) = check_precision(f, exact; atol=256eps(BigFloat))
    @test passed(precision_test(T -> phase(T(1//2), one(T))))
    rounded = precision_test(literal)
    @test maximum(rounded.data.ratios) < 1//16
    refused(rounded, :precision)
    @test check_precision(T -> one(T), 1;atol=0).verdict == :unresolved
end

# A solver kept as an object with its own data.
struct Halving
    amplitude::Float64
end
(h::Halving)(n) = h.amplitude * (1 + 1/n^2)

@testset "The order of a method" begin
    n = [2, 4, 8, 16, 32]
    angle(f) = check_order(n, abs.(f.(n) .- cis(1.0)), 4)
    @test passed(angle(fourth))
    refused(angle(coefficient), :order)
    m = [1, 2, 4]
    refused(check_order(m, abs.(ninth.(m) .- 1), 10), :order)
    steps = [32, 64, 128, 256]
    @test passed(check_order(steps, n -> forced(n, 1/2), 2))
    refused(check_order(steps, euler, 2), :order)
    @test passed(check_order(steps, Halving(1), 2)) && passed(check_order(steps, Halving(1), 2; floor=1e-9))
    refused(check_order(steps, Halving(1), 3), :order)
    # Errors of any type in any list, as they come from a table that was read.
    for list in (Any[1/16, 1/64, 1/256], AbstractFloat[1f0/16, 1/64, 1/256], (1//16, 1/64, 1/256), (1/k^2 for k in (4, 8, 16)))
        @test check_order([4, 8, 16], list, 2).value == 2
    end
    @test occursin("one error per count", check_resolution(m, one; order=2).reason)
    @test old_time(8, one) == midpoint(8, one)
    quadrature(f) = check_order(n, [abs(f(k, x -> x^2)-1/3) for k in n], 2)
    @test passed(quadrature(midpoint))
    refused(quadrature(old_time), :order)
    for T in (Float32, Float64, BigFloat)
        t = T == BigFloat ? T(2)^(-32) : T(1//1024)
        r = check_order(n, [abs(eighth(t, k)-exp(-t)) for k in n], 8)
        @test r.verdict == :unresolved && !passed(r)
    end
    t = BigFloat(2)^(-22)
    @test passed(check_order(m, [abs(eighth(t, k)-exp(-t)) for k in m], 8))
    @test passed(check_resolution(n, 1 ./ n.^3; order=3))
    # The first slope is near one even though the first counts coincide in Float32.
    close = check_order([2^24, 2^24+1, 2^25], [1f0, prevfloat(1f0), 0.24f0], 2)
    @test !passed(close) && first(close.data.slopes) ≈ 1f0
    refused(check_resolution(n, exp.(-n/4); rate=1//2), :resolution)
    @test check_resolution([8, 16, 32], exp.(-[8, 16, 32]);rate=0.9).verdict == :unresolved
    @test check_order(m, [1, 0, 1], 2).verdict == :fail
end

@testset "Differences that rounding could hide" begin
    # A float is compared with the exact number, not with that number rounded to its type.
    x = Float32(1/3)
    for (value, known) in ((x, 1//3), ([x], [1//3]), (complex(x), 1//3 + 0im), ((x, x), (1//3, 1//3)))
        @test check_conservation(value, value; known, atol=1e-10).value ≈ 1/100663296
        @test passed(check_conservation(value, value; known, atol=1e-8))
    end
    @test check_conservation(Float32(π), Float32(π); known=π, atol=0).verdict == :fail
    # The working precision of BigFloat does not decide.
    third = big(1)/3
    @test check_conservation(third, third; known=1//3, atol=0).verdict == :fail
    setprecision(24) do
        @test check_conservation(x, x; known=1//3, atol=1e-10).verdict == :fail
        @test check_conservation(Float32(π), Float32(π); known=π, atol=0).verdict == :fail
    end
    @test check_conservation(2^53 + 1, 2.0^53; atol=0).value == 1
    # A user reads the error in the type of the field, not in seventy digits.
    @test check_conservation(x, x; known=1//3, atol=1).value isa Float32
    @test check_solution([0, 1], t -> [t/2], t -> [t]; atol=1).value === 0.5
    @test passed(check_conservation(1//3, 1//3; known=1//3, atol=0))
    # Neighbouring counts or errors keep their digits in the quotient of the logarithms.
    near = check_order([4000000, 4000001, 8000000], Float32[0.0010000002, 0.001, 0.00020000004], 2)
    @test near.verdict == :fail && isapprox(near.value, 0.4656613; rtol=1e-6)
    wide = check_order([32768, 65536, 98304], Float16[1, 0.25, 0.24], 2)
    @test wide.verdict == :fail && wide.data.slopes ≈ [2, log(0.25/Float16(0.24))/log(1.5)]
    counts = [10^8, 10^8 + 1, 10^8 + 2]
    miss(list) = maximum(abs, check_order(counts, list, 2; floor=1e-300).data.slopes .- 2)
    @test 5.8e-9 < miss([Float64(1/big(n)^2) for n in counts]) < 5.9e-9
    @test 2.4e-69 < miss([1/big(n)^2 for n in counts]) < 2.5e-69
    # Errors in extended precision give slopes in extended precision.
    @test check_order([1, 2, 4], [1, 1//2 + big(2.0)^-60, 1//4], 10//9; floor=1//100).verdict == :fail
    @test check_resolution([1, 2, 3], exp.(BigFloat[0, -1 + big(2.0)^-60, -2]); rate=1).verdict == :fail
end

@testset "Independent states, symmetries and forcing" begin
    make() = ComplexF64[1, im]
    turn!(u) = (u .*= im)
    norm²(u) = sum(abs2, u)
    @test passed(check_state(make, turn!, norm²))
    refused(check_state(make, turn!, mutation), :state)
    # The diagnostic writes two into the field and the update then divides by zero.
    r = check_state(() -> [1.0], u -> (u .= 1 ./ (u .- 2)), u -> (u .= 2; 0.0))
    @test r.verdict == :fail && occursin("diagnostic changed the field", r.reason)
    refused(check_state(shared(make()), turn!, norm²), :state)
    # The second field of one state is the first field of the other.
    common = [1.0]; pairs = (([0.0], common), (common, [0.0])); count = Ref(0)
    r = check_state(() -> pairs[count[] += 1], u -> (u[1] .+= 1), u -> 0.0)
    @test r.verdict == :fail && !r.data.independent
    r = check_state(make, nonfinite!, norm²)
    @test r.verdict == :fail && occursin("blew up", r.reason) && r.data.initial.field == make()
    r = check_state(() -> ([1.0], [2.0]), u -> (u[2] .= Inf), u -> 0.0)
    @test r.verdict == :fail && occursin("blew up", r.reason)
    r = check_state(() -> [NaN], identity, u -> 0.0)
    @test r.verdict == :fail && occursin("Check the inputs", r.reason)
    @test check_state(() -> Float64[], identity, sum).verdict == :fail
    flip!(u) = (u .= conj.(u))
    @test passed(check_reversal(make(), turn!, flip!;atol=0))
    damp!(u) = (u ./= 2)
    @test boost!(damp!(boost!(damp!(make())))) == make()
    refused(check_reversal(make(), damp!, boost!;atol=0), :reversal)
    @test passed(check_symmetry([1, 2, 3], u -> 2u, reverse;atol=0))
    refused(check_symmetry([1, 2, 3], biased, reverse;atol=0), :symmetry)
    @test passed(check_repeatability(path, 42))
    refused(check_repeatability(ignored, 42), :repeatability)
    # The types of the two fields change places with the seed.
    refused(check_repeatability(k -> k == 42 ? ([1.0], [2f0]) : ([3f0], [4.0]), 42), :repeatability)
    noise(f) = check_solution([1, 4], n -> variance(f, n), n -> 1;atol=0)
    @test passed(noise(kick))
    refused(noise(wrong_noise), :solution)
end

# Two errors without a field for a message. Only the second says in words what is wrong.
struct Silent <: Exception; kd::Float64; end
struct Spoken <: Exception; kd::Float64; end
Base.showerror(io::IO, e::Spoken) = print(io, "These equations hold up to kd = 3, got ", e.kd, ".")

@testset "A model that knows its range" begin
    long(kd) = kd <= 3 ? kd : throw(DomainError(kd, "These equations hold up to kd = 3."))
    check(solve, inside=[0, 1//2, 3], outside=[nextfloat(3.0), 5, Inf]; error=DomainError) =
        check_range(solve, inside, outside; error)
    @test passed(check(long)) && passed(check_range(long, [1], [4]; error=DomainError))
    # A solver that accepts every wave, one that refuses every wave, and one whose limit is open.
    r = check(identity); refused(r, :range); @test r.data.accepted == [nextfloat(3.0), 5, Inf] && isempty(r.data.refused)
    r = check(kd -> long(9)); refused(r, :range); @test r.data.refused == [0, 1//2, 3] && isempty(r.data.accepted)
    r = check(kd -> kd < 3 ? kd : long(9)); refused(r, :range); @test r.data.refused == [3] && r.value == 1
    # Another error, or one without a message, does not tell the user what is wrong.
    refused(check(kd -> kd <= 3 ? kd : sqrt(-kd); error=ArgumentError), :range)
    refused(check(kd -> kd <= 3 ? kd : throw(ErrorException("")); error=ErrorException), :range)
    refused(check(kd -> kd <= 3 ? kd : throw(DomainError(kd, "  "))), :range)
    refused(check(kd -> kd <= 3 ? throw(nothing) : long(9)), :range)
    refused(check(kd -> kd <= 3 ? kd : throw(Silent(kd)); error=Silent), :range)
    @test passed(check(kd -> kd <= 3 ? kd : throw(Spoken(kd)); error=Spoken))
    # The error of the water waves is the default, so that a crash does not pass for a refusal.
    water(kd) = kd <= 3 ? kd : throw(RegimeValidityError("Got kd = $kd, above 3."))
    @test passed(check_range(water, [3], [4])) && !passed(check_range(kd -> sqrt(3 - kd), [3], [4]))
    refused(check_range(kd -> kd <= 3 ? kd : throw(RegimeValidityError("")), [3], [4]), :range)
    # A solver may change its input. The next call must not see it.
    state = [1.0]
    grow(v) = (v .*= 2; v[1] <= 3 ? v : throw(RegimeValidityError("Too high.")))
    @test check_range(grow, [state, state], [[2.0]]).verdict == :pass && state == [1.0]
    @test check(long, Int[]).verdict == check(long, [1], Int[]).verdict == :unresolved
    # A wrong type of error gives a failed row without a value, as for every other comparison.
    for error in (nothing, DomainError(5), Int, "DomainError")
        r = check(long; error)
        @test r.verdict == :fail && ismissing(r.value) && r.data.error isa ArgumentError
    end
    @test_throws InterruptException check(kd -> throw(InterruptException()))
end

@testset "Evidence survives reuse" begin
    @test check_conservation(typemin(Int), 0; atol=0).value == -big(typemin(Int))
    @test passed(check_conservation(UInt8[0], UInt8[1]; atol=1))
    @test passed(check_conservation((-2.,6.), (-2.,6.); atol=0))
    @test !passed(check_solution(UInt[2,1], identity, identity; atol=0))
    @test !passed(check_order(UInt[8,4,2], [1.,4.,16.], 2))
    @test !passed(check_state(() -> [1.], identity, u -> NaN))
    @test !passed(check_state(() -> [1.], identity, u -> (momentum=[1.,Inf],)))
    u = [1.0, 2.0]
    @test check_state(shared(u), identity, sum).verdict == :fail
    r = check_conservation(u, u; known=u, atol=0)
    u .= 0
    @test passed(r) && r.data.initial == r.data.final == r.data.known == [1, 2]
    @test check_conservation([1, 2], [1];atol=0).verdict == :fail
    @test check_order([2, 4, 8], [1.0, 0.25, NaN], 2).verdict == :fail
    @test check_order([1, 2, 3, 4], n -> [1/n], 1).verdict == :fail
    @test check_order([1, 2, 4], [0., 0., 0.], 2).verdict == :unresolved
    @test check_resolution([1, 2, 4], [1, 2, 3];rate=1, order=1).verdict == :fail
    @test check_precision(T -> [1.0], [1];atol=0).verdict == :fail
    @test passed(check_solution([0, 1], n -> [n], n -> [n];atol=0))
    @test check_solution([0, 1], n -> fill(n, n+1), n -> [n];atol=1).verdict == :fail
    @test check_solution([0, 1], n -> ([1], fill(n, n+1)), n -> ([1], [n]);atol=1).verdict == :fail
    @test length(string(check_conservation(big"1.0", big"0.1";atol=eps(BigFloat)))) < 160
end

# A pair of fields in two horizontal directions, advanced by a rotation.
@testset "Two fields on a rectangle" begin
    η, ψ = [(i+2j)/10 for i in 1:3, j in 1:5], [(2i-j)/10 for i in 1:3, j in 1:5]
    turned(t, a=η, b=ψ) = (a.*cos(t) .+ b.*sin(t), b.*cos(t) .- a.*sin(t))
    start() = (copy(η), copy(ψ))
    turn!(u) = foreach(copyto!, u, turned(0.7, u...))
    times = [0, 0.5, 1]
    @test passed(check_solution(times, turned, turned; atol=0))
    refused(check_solution(times, turned, t -> (turned(t)[1], -turned(t)[2]); atol=1e-6), :solution)
    @test check_solution([0, 1], t -> (η, ψ), t -> (η, permutedims(ψ)); atol=1).verdict == :fail
    @test passed(check_reversal(start(), turn!, u -> (u[2] .*= -1); atol=1e-15))
    refused(check_reversal(start(), u -> (u[1] .*= 0.9), u -> (u[2] .*= -1); atol=1e-6), :reversal)
    @test passed(check_symmetry(start(), u -> (turn!(u); u), u -> map(x -> circshift(x, (1, 2)), u); atol=0))
    momentum(u) = (; momentum=(sum(u[1]), sum(u[2])))
    @test passed(check_state(start, turn!, momentum))
    refused(check_state(() -> (copy(η), ψ), u -> (u[1] .+= 1), momentum), :state)
    # Two states may hold separate slices of one array, but not the same slice. Fields may have names.
    slices(M) = view(M, :, :, 1), view(M, :, :, 2)
    @test passed(check_state(() -> slices(cat(η, ψ; dims=3)), turn!, momentum))
    refused(check_state(() -> (η=copy(η), ψ=view(ψ, 1:2, 1:3)), u -> (u.η .+= 1), momentum), :state)
    by_name(t) = NamedTuple{(:η, :ψ)}(turned(t))
    @test passed(check_solution(times, by_name, turned; atol=0))
    # With names on both sides the order does not matter and a namesake is needed.
    @test passed(check_solution(times, by_name, t -> by_name(t)[(:ψ, :η)]; atol=0))
    refused(check_solution([1, 2], t -> (η=[t], ψ=[-t]), t -> (ψ=[t], η=[-t]); atol=1e-6), :solution)
    r = check_solution([1, 2], t -> (η=[t], ψ=[-t]), t -> (η=[t], q=[-t]); atol=1)
    @test r.verdict == :fail && occursin("here η, ψ with η, q", r.reason)
    @test passed(check_precision(T -> (a=T(1)/3, b=[T(2)/3]), (b=[big(2)/3], a=big(1)/3); atol=1e-30))
    @test check_conservation((;), (;); atol=0).verdict == :fail
    refused(check_repeatability(k -> k == 42 ? (η, ψ) : (2ψ', 2η'), 42), :repeatability)
    r = check_solution(times, t -> (η, ψ), t -> (η, ψ); atol=0)
    η[1], kept = 9, η[1]
    @test passed(r) && r.data.fields[1][1][1] == kept
    @test passed(check_order([2, 4, 8, 16], n -> (η .+ 1/n^2, ψ .- 1/n^2), 2))
    thirds(T, S=T) = (fill(T(1)/3, 3, 5), fill(S(2)/3, 3, 5))
    @test passed(check_precision(thirds, thirds(BigFloat); atol=1e-30))
    @test check_precision(T -> thirds(T, Float64), thirds(BigFloat); atol=1e-30).verdict == :fail
end
