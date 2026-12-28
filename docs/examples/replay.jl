# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite, Random
# An unwanted mean current in a pair of opposite kicks.
function path(seed)
    a = rand(Xoshiro(seed))
    [a+1, -a+1]
end
r = check_repeatability(path, 13)
s = check_conservation(0, sum(r.data.a); atol=1e-14)
println("Replay ", r.verdict, ", zero sum ", s.verdict)
println("Same ", r.data.same, ", changed ", r.data.changed)
