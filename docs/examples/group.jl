# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# A distorted phase map obeys g(0) = id and commutes, yet fails composition.
grp_u = ComplexF64[1.0 + 0.5im]
grp_adv(u) = cis(0.4) .* u
grp_good(u, θ) = cis(θ) .* u
grp_bad(u, θ) = cis(θ^2) .* u
r_g1 = check_symmetry(grp_u, grp_adv, grp_good, (0.3, 0.7); atol=1e-14)
r_g2 = check_symmetry(grp_u, grp_adv, grp_bad, (0.3, 0.7); atol=1e-14)
println("Phase group ", r_g1.verdict, ", distorted map ", r_g2.verdict,
        "  composition ", round(r_g2.data.composition; digits=3))
