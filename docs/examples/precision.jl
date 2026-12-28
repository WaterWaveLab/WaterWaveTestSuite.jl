# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# A filter discards mode two even when it is present.
filtered(t, a) = [cis(-t), zero(complex(t))]
solve(T) = filtered(one(T)/3, 0)
t = one(BigFloat)/3
reference = [complex(cos(t), -sin(t)), 0im]
r = check_precision(solve, reference; atol=big"1e-60")
println(r.verdict, "  ", round.(Float64.(r.data.errors); sigdigits=3))
both(t) = [cis(-t), cis(-2t)/10]
s = check_solution([0,1/3], t -> filtered(t, 0.1), both; atol=1e-5)
println("Two modes ", s.verdict)
