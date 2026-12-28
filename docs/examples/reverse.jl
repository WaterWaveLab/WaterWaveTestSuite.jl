# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
move!(u) = (u .*= cis(-2.0))
flip!(u) = (u .= conj.(u))
u = ComplexF64[1+im]
r = check_reversal(u, move!, flip!; atol=1e-13)
println("Return ", r.verdict)
wrong(t) = u .* cis(-2t)
exact(t) = u .* cis(-t)
println("Outward leg ",
        check_solution([0,1], wrong, exact; atol=1e-3).verdict)
