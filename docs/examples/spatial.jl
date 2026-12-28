# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# A truncated series with coefficients 2^(-j) for cos(j*x).
peak(n) = sum(2.0^(-j) for j in 1:(n-1)÷2)
points = [9,17,33]
errors = 1 .- peak.(points)
r = check_resolution(points, errors; rate=0.34)
println(r.verdict, "  ", round.(r.data.slopes; digits=5))
wrong(t) = [peak(33)*cos(t), peak(33)*sin(t)]
exact(t) = [cos(t), -sin(t)]
println(check_solution([0,1], wrong, exact; atol=2e-5).verdict)
