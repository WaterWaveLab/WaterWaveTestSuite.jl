# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite, WaterWaveBase
struct Mode end
WaterWaveBase.capabilities(::Mode) = SolverCapabilities(
    horizontal_dimension=1, domain_type=PeriodicBoxDomain,
    conserves_energy=true, time_reversible=true)
WaterWaveBase.conserved_quantities(::Mode, u) = (energy=abs2(u[1])/2,)
WaterWaveBase.reverse_flow!(u, ::Mode) = (u .= conj.(u))
WaterWaveBase.evolve!(u, ::Mode, t) = (u .*= cis(-(1+2π)*t))
make(T) = (Mode(), Complex{T}[1])
exact(T, t) = [cis(-T(t))]
for times in ([1,2], [0.5,1,2])
    report = check_solver(make; times, exact, atol=1e-12,
                          known=(energy=0.5,))
    println("Passed ", passed(report))
    for r in report
        passed(r) || println(r.name, "  ", r.verdict)
    end
end
