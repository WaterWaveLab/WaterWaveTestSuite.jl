# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
wrong(n) = [cis(-2)*(1+1/n^2)]
for counts in ([8,16,32], [8,16,32,64])
    r = check_order(counts, wrong, 2)
    println(r.verdict, "  ", round.(r.data.slopes; digits=3))
end
motion(t) = [cis(-2t)*(1+t/64^2)]
r = check_solution([0,1], motion, t -> [cis(-t)]; atol=0.001)
println(r.verdict, " at one time unit")
