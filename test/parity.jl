# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Zero-dependency device array mock: forbids scalar indexing and supports bulk collect.
struct MockDeviceArray{T, N} <: AbstractArray{T, N}
    host::Array{T, N}
end
Base.size(a::MockDeviceArray) = size(a.host)
Base.IndexStyle(::Type{<:MockDeviceArray}) = IndexLinear()
Base.getindex(::MockDeviceArray, ::Int) = error("Scalar indexing is forbidden on a device array.")
Base.getindex(::MockDeviceArray, ::Vararg{Int}) = error("Scalar indexing is forbidden on a device array.")
Base.collect(a::MockDeviceArray) = copy(a.host)
Base.copy(a::MockDeviceArray) = MockDeviceArray(copy(a.host))
Base.deepcopy_internal(a::MockDeviceArray, d::IdDict) = get!(d, a) do
    MockDeviceArray(copy(a.host))
end

# Zero-dependency 106-bit floating-point type modelling Double64 for arbitrary precision ladders.
struct DoubleDouble <: AbstractFloat
    val::BigFloat
    DoubleDouble(x::BigFloat) = new(setprecision(() -> +x, BigFloat, 106))
end
DoubleDouble(x::DoubleDouble) = x
DoubleDouble(x::Rational) = DoubleDouble(setprecision(() -> BigFloat(x), BigFloat, 106))
DoubleDouble(x::AbstractIrrational) = DoubleDouble(setprecision(() -> BigFloat(x), BigFloat, 106))
DoubleDouble(x::Real) = DoubleDouble(setprecision(() -> BigFloat(x), BigFloat, 106))
Base.BigFloat(x::DoubleDouble; precision::Integer=precision(BigFloat)) = BigFloat(x.val; precision)
Base.Float64(x::DoubleDouble) = Float64(x.val)
Base.Rational{BigInt}(x::DoubleDouble) = setprecision(() -> Rational{BigInt}(x.val), BigFloat, 106)
Base.promote_rule(::Type{DoubleDouble}, ::Type{BigFloat}) = BigFloat
Base.promote_rule(::Type{DoubleDouble}, ::Type{<:Union{Integer, Rational, Float16, Float32, Float64}}) = DoubleDouble
Base.one(::Type{DoubleDouble}) = DoubleDouble(setprecision(() -> BigFloat(1), BigFloat, 106))
Base.zero(::Type{DoubleDouble}) = DoubleDouble(setprecision(() -> BigFloat(0), BigFloat, 106))
Base.eps(::Type{DoubleDouble}) = DoubleDouble(setprecision(() -> ldexp(BigFloat(1), -105), BigFloat, 106))
Base.eps(x::DoubleDouble) = DoubleDouble(setprecision(() -> eps(x.val), BigFloat, 106))
Base.isfinite(x::DoubleDouble) = isfinite(x.val)
Base.isnan(x::DoubleDouble) = isnan(x.val)
Base.isinf(x::DoubleDouble) = isinf(x.val)
Base.signbit(x::DoubleDouble) = signbit(x.val)
Base.abs(x::DoubleDouble) = DoubleDouble(abs(x.val))
Base.:-(x::DoubleDouble) = DoubleDouble(-x.val)
Base.:+(a::DoubleDouble, b::DoubleDouble) = DoubleDouble(setprecision(() -> a.val + b.val, BigFloat, 106))
Base.:-(a::DoubleDouble, b::DoubleDouble) = DoubleDouble(setprecision(() -> a.val - b.val, BigFloat, 106))
Base.:*(a::DoubleDouble, b::DoubleDouble) = DoubleDouble(setprecision(() -> a.val * b.val, BigFloat, 106))
Base.:/(a::DoubleDouble, b::DoubleDouble) = DoubleDouble(setprecision(() -> a.val / b.val, BigFloat, 106))
Base.:<(a::DoubleDouble, b::DoubleDouble) = a.val < b.val
Base.:<=(a::DoubleDouble, b::DoubleDouble) = a.val <= b.val
Base.:(==)(a::DoubleDouble, b::DoubleDouble) = a.val == b.val
Base.cos(x::DoubleDouble) = DoubleDouble(setprecision(() -> cos(x.val), BigFloat, 106))
Base.sin(x::DoubleDouble) = DoubleDouble(setprecision(() -> sin(x.val), BigFloat, 106))
Base.sincos(x::DoubleDouble) = (sin(x), cos(x))
Base.exp(x::DoubleDouble) = DoubleDouble(setprecision(() -> exp(x.val), BigFloat, 106))
Base.sqrt(x::DoubleDouble) = DoubleDouble(setprecision(() -> sqrt(x.val), BigFloat, 106))

# A solver that declares GPU support and arbitrary precision.
struct AcceleratedWave
    gpu_bias::Float64
    round_const::Bool
end
WaterWaveBase.capabilities(::AcceleratedWave) = SolverCapabilities(
    horizontal_dimension=1, domain_type=PeriodicBoxDomain,
    conserves_energy=true, arbitrary_precision=true, gpu_capable=true)
function WaterWaveBase.evolve!(u, p::AcceleratedWave, t)
    ω = p.round_const ? oftype(real(u[1]), 1.0 + 0.001) : one(real(u[1])) + one(real(u[1])) / 1000
    u .*= cis(ω * t)
end
WaterWaveBase.conserved_quantities(::AcceleratedWave, u) = (energy=sum(abs2, u) / 2,)

@testset "Precision ladders including Double64-class arithmetic" begin
    exact = BigFloat(1//2) * cis(BigFloat(251//1000))
    solve_exact(T) = phase(T(1//2), one(T))
    # Default 3-rung ladder and 4-rung DoubleDouble ladder both pass.
    r3 = check_precision(solve_exact, exact; atol=256eps(BigFloat))
    @test passed(r3) && r3.data.types == (Float32, Float64, BigFloat)
    ladder4 = (Float32, Float64, DoubleDouble, BigFloat)
    r4 = check_precision(solve_exact, exact; atol=256eps(BigFloat), types=ladder4)
    @test passed(r4) && r4.data.types == ladder4 && length(r4.data.errors) == 4 && length(r4.data.ratios) == 3
    @test r4.data.errors[3] < 1e-30 && r4.data.errors[3] > 1e-35
    # A Float64-rounded constant stalls at DoubleDouble->BigFloat, and a pre-rounded Float64 1/3 stalls immediately at Float64->DoubleDouble.
    r_bad = check_precision(literal, exact; atol=256eps(BigFloat), types=ladder4)
    @test r_bad.verdict == :fail && r_bad.data.ratios[1] < 1//16 && r_bad.data.ratios[3] > 1//2
    r_bad2 = check_precision(T -> [T(Float64(1/3))], [big(1)/3]; atol=256eps(BigFloat), types=ladder4)
    @test r_bad2.verdict == :fail && r_bad2.data.ratios[1] < 1//16 && r_bad2.data.ratios[2] ≈ 1.0
    # Shorter ladders: (Float16, Float32, Float64) and (Float64, DoubleDouble, BigFloat).
    r16 = check_precision(T -> [T(1)/3], [big(1)/3]; atol=256eps(Float64), types=(Float16, Float32, Float64))
    @test passed(r16) && r16.data.types == (Float16, Float32, Float64)
    r_hi = check_precision(solve_exact, exact; atol=256eps(BigFloat), types=(Float64, DoubleDouble, BigFloat))
    @test passed(r_hi)
    # Invalid precision ladders fail cleanly.
    for bad in ((Float64,), (Float64, Float32), (Float64, Float64), (AbstractFloat, Float64),
                (Int, Float64), (Float32, Float64, Float32))
        r = check_precision(T -> [T(1)/3], [big(1)/3]; atol=1e-6, types=bad)
        @test r.verdict == :fail && ismissing(r.value)
    end
    # Solver report using a 4-rung precision ladder including DoubleDouble.
    make_ok(T) = (AcceleratedWave(0.0, false), Complex{T}[1])
    make_bad(T) = (AcceleratedWave(0.0, true), Complex{T}[1])
    ex(T, t) = [cis((one(T) + one(T)/1000) * t)]
    cpu_u = ex(Float64, 1.0)
    gpu_u = MockDeviceArray(copy(cpu_u))
    gpu_check = check_parity(cpu_u, gpu_u; atol=1e-14)
    rep_ok = check_solver(make_ok; times=(1//3, 1), exact=ex, atol=T -> 256eps(T),
                          known=(energy=1//2,), precision_types=ladder4,
                          extra=(gpu_capable=gpu_check,))
    @test passed(rep_ok) && row(rep_ok, :precision).data.types == ladder4
    rep_bad = check_solver(make_bad; times=(1//3, 1), exact=ex, atol=T -> 256eps(T),
                           known=(energy=1//2,), precision_types=ladder4,
                           extra=(gpu_capable=gpu_check,))
    @test !passed(rep_bad) && row(rep_bad, :precision).verdict == :fail
end

@testset "Device and multi-thread parity" begin
    # MockDeviceArray throws on scalar indexing, proving check_parity transfers in bulk.
    host_a = [cos(2π * j / 16) for j in 0:15]
    dev_a = MockDeviceArray(copy(host_a))
    @test_throws ErrorException dev_a[1]
    r_dev = check_parity(host_a, dev_a; atol=0)
    @test passed(r_dev) && r_dev.data.exact && r_dev.value == 0.0
    # Named multi-field device tuples with keys in different order.
    dev_pair = (ψ=MockDeviceArray(2 .* host_a), η=MockDeviceArray(copy(host_a)))
    host_pair = (η=copy(host_a), ψ=2 .* host_a)
    @test passed(check_parity(host_pair, dev_pair; atol=0, bitwise=true))
    # Faulty GPU output fails.
    bad_dev = MockDeviceArray(copy(host_a))
    bad_dev.host[5] += 1e-6
    r_bad_dev = check_parity(host_a, bad_dev; atol=1e-12)
    @test r_bad_dev.verdict == :fail && r_bad_dev.value ≈ 1e-6
    # Mixed precision (Float64 CPU vs Float32 GPU) fails with same_type=true and passes with same_type=false.
    dev32 = MockDeviceArray(Float32.(host_a))
    r_mix_fail = check_parity(host_a, dev32; atol=1e-5)
    @test r_mix_fail.verdict == :fail && occursin("same_type = false", r_mix_fail.reason)
    @test passed(check_parity(host_a, dev32; atol=1e-6, same_type=false))
    @test check_parity(host_a, dev32; atol=1e-12, same_type=false).verdict == :fail
    # Multi-partition reduction: deterministic order passes bitwise=true; reordered sum drifts by ULP.
    terms = [1.0; fill(1e-16, 100); -1.0]
    function deterministic_sum(nparts)
        # Fixed canonical summation regardless of requested partition count.
        s = 0.0
        for x in terms
            s += x
        end
        [s]
    end
    function partitioned_sum(nparts)
        # Chunked reduction changes rounding order across partition counts.
        n = length(terms)
        chunk = cld(n, nparts)
        partials = [sum(terms[i:min(i + chunk - 1, n)]) for i in 1:chunk:n]
        [sum(partials)]
    end
    @test passed(check_parity(deterministic_sum, (1, 2, 4, 8); bitwise=true))
    r_drift_bit = check_parity(partitioned_sum, (1, 2, 4); bitwise=true)
    @test r_drift_bit.verdict == :fail && !r_drift_bit.data.exact && r_drift_bit.value >= 1
    r_drift_zero = check_parity(partitioned_sum, (1, 2, 4); atol=0)
    @test r_drift_zero.verdict == :fail && r_drift_zero.value > 0
    @test passed(check_parity(partitioned_sum, (1, 2, 4); atol=1e-13))
    # Signed-zero distinction: bitwise=false accepts atol=0, bitwise=true rejects -0.0 vs +0.0.
    @test passed(check_parity([0.0], [-0.0]; atol=0))
    r_sz = check_parity([0.0], [-0.0]; atol=0, bitwise=true)
    @test r_sz.verdict == :fail && r_sz.value == 1 && !r_sz.data.exact
    # Edge cases and invalid inputs.
    @test check_parity([1.0], [1.0]; atol=1e-6, bitwise=true).verdict == :fail
    @test check_parity(deterministic_sum, (1,)).verdict == :unresolved
    @test check_parity([1.0, 2.0], [1.0]; atol=0).verdict == :fail
    @test check_parity([1.0], [NaN]; atol=1.0).verdict == :fail
    @test check_parity([1.0], [1.0]; atol=-1).verdict == :fail
    # Caller configuration is copied before run so mutation does not bleed across calls.
    cfg = [1]
    seen = Int[]
    r_copy = check_parity(c -> (c[1] += 10; push!(seen, c[1]); [1.0]), [cfg, cfg]; bitwise=true)
    @test passed(r_copy) && cfg == [1] && seen == [11, 11]
end
