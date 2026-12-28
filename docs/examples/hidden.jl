# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
truewave(t) = [cos(t), -sin(t)]
backward(t) = [cos(t), sin(t)]
times = [0, 0.4, 1]
crest(f) = t -> f(t)[1:1]
a = check_solution(times, crest(backward), crest(truewave); atol=0)
b = check_solution(times, backward, truewave; atol=1e-6)
println(a.verdict, " on elevation, ", b.verdict, " on both")
println(round.(b.data.errors; digits=5))
