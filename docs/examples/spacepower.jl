# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# A difference for the derivative at zero of sin(x).
slope(n) = sinpi(2/n)/(2π/n)
points = [16,32,64]
r = check_resolution(points, 1 .- slope.(points); order=2)
println(r.verdict, "  ", round.(r.data.slopes; digits=4))
# The difference is centred one cell to the right by mistake.
offset(n) = slope(n)*cospi(2/n)
s = check_resolution(points, 1 .- offset.(points); order=2)
println(s.verdict, "  ", round.(s.data.slopes; digits=4))
for f in (slope, offset)
    r1 = check_solution([0,1], t -> [t*f(64)], t -> [t]; atol=0.002)
    println(r1.verdict, "  ", round(r1.value; digits=5))
end
