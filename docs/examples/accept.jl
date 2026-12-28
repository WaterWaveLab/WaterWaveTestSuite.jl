# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite, WaterWaveBase
struct Tank end
WaterWaveBase.capabilities(::Tank) = SolverCapabilities(
    horizontal_dimension=1, domain_type=PeriodicBoxDomain)
WaterWaveBase.conserved_quantities(::Tank, u) = (volume=sum(u),)
WaterWaveBase.evolve!(u, ::Tank, t) = (u .= circshift(u, Int(t)))
make(T) = (Tank(), T[2,1,1,1])
function exact(T,t)
    H = ones(T,4)
    H[1+mod(Int(t),4)] = 2
    H
end
a = make(Float64)[2]
shift = u -> circshift(u, 2)
function advance(u)
    v = copy(u)
    WaterWaveBase.evolve!(v, Tank(), 1)
    v
end
row = check_symmetry(a, advance, shift; atol=0)
report = check_solver(make; times=[1,3], exact, atol=0,
    known=(volume=5,), extra=(symmetry=row,), required=(:symmetry,))
println(passed(report))
println([r.name for r in report])
println(sort(collect(keys(report.unchecked))))
