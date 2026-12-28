# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# The phase defect scales as h^2 but has a large coefficient.
z(n,t) = cis(-(t+3t^3/n^2))
n = [8,16,32]
e = [abs(z(k,1)-cis(-1)) for k in n]
r = check_order(n, e, 2)
s = check_solution([0,1], t -> [z(32,t)],
                   t -> [cis(-t)]; atol=0.001)
println(r.verdict, "  least slope ", round(r.value; digits=4))
println(s.verdict, "  error ", round(s.value; digits=5))
