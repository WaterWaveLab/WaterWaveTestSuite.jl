# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
make() = [1.0, 2.0]
advance!(u) = (u .+= 1)
function measure(u)
    e = sum(abs2, u)
    u[2] = 0
    e
end
for see in (u -> u[1:1], identity)
    r = check_state(make, advance!, measure; observe=see)
    println(r.verdict, "  read only ", r.data.initial.unchanged)
end
println(check_state(make, advance!, u -> NaN).verdict)
function solve(t)
    u = make()
    measure(u)
    u .+ t
end
println(check_solution([0,1], solve, t -> make() .+ t; atol=0).verdict)
