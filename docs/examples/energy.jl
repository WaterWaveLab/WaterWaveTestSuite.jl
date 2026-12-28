# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
wrong(t) = cis(-2t)
energy(t) = abs2(wrong(t))/2
drift = check_conservation(energy(0), energy(1);
                           known=0.5, atol=1e-13)
phase = check_solution([0,1], t -> [wrong(t)],
                       t -> [cis(-t)]; atol=1e-3)
println("Energy ", drift.verdict, ", phase ", phase.verdict)
for target in (nothing, 0.5)
    r = check_conservation(1.0, 1.0; known=target, atol=0)
    println("Twice the energy, target ", target, "  ", r.verdict)
end
