# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# Exact third-order Taylor jet of ω(k) = √(k tanh(k)) at k = 1.
function disp_jet(k)
    t, s = tanh(k), 1 - tanh(k)^2
    w0 = sqrt(k * t)
    w1 = (t + k * s) / (2w0)
    w2 = (2s * (1 - k * t) - 2w1^2) / (2w0)
    w3 = (2s * (-3t - k * s + 2k * t^2) - 6w1 * w2) / (2w0)
    (w0, w1, w2 / 2, w3 / 6)
end
jet_ok = disp_jet(1.0)
jet_bad = (jet_ok[1], jet_ok[2], 1.05 * jet_ok[3], jet_ok[4])
h_jet = [1/4, 1/8, 1/16, 1/32]
r_j = check_taylor(k -> sqrt(k * tanh(k)), 1.0, 1.0, jet_ok; steps=h_jet)
r_jb = check_taylor(k -> sqrt(k * tanh(k)), 1.0, 1.0, jet_bad; steps=h_jet)
println("Order-3 jet ", r_j.verdict, "  slope ", round(r_j.value; digits=3))
println("Biased F2 ", r_jb.verdict, "  slope ", round(r_jb.value; digits=3))
