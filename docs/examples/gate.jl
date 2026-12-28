# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite, WaterWaveBase
struct Rest end
WaterWaveBase.capabilities(::Rest) = SolverCapabilities(
    horizontal_dimension=1, domain_type=PeriodicBoxDomain)
WaterWaveBase.conserved_quantities(::Rest, u) = (;)
WaterWaveBase.evolve!(u, ::Rest, t) = u
make(T) = (Rest(), ones(T,1))
exact(T,t) = T[cos(t)]
for times in ([2π,4π], [π,2π])
    a = check_solver(make; times, exact, atol=1e-10,
                     required=(:resolution,))
    for r in a
        passed(r) || println(r.name, "  ", r.verdict)
    end
end
