# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
target(t) = [cis(-t)]
extra(t) = [cis(-(1+2π)*t)]
for times in ([0,1,2], [0,0.5,1,2])
    r = check_solution(times, extra, target; atol=1e-12)
    println(r.verdict, " at t = ", times[argmax(r.data.errors)],
            " with error ", round(r.value; sigdigits=3))
end
