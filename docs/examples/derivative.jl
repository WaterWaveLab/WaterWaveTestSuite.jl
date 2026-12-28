# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# Group velocity c_g = dω/dk of ω(k) = √(k tanh(k)) at k = 1.
disp_w(k) = sqrt(k * tanh(k))
k_ref = 1.0
t_ref = tanh(k_ref)
cg_ref = (t_ref + k_ref * (1 - t_ref^2)) / (2 * disp_w(k_ref))
h_seq = [1/16, 1/32, 1/64, 1/128]
r_ok = check_derivative(disp_w, k_ref, 1.0, cg_ref; steps=h_seq)
r_bad = check_derivative(disp_w, k_ref, 1.0, 1.01 * cg_ref; steps=h_seq)
r_cs = check_derivative(disp_w, k_ref, 1.0, cg_ref; step=1e-14, atol=1e-14)
println("Taylor ok ", r_ok.verdict, "  slope ",
        round(r_ok.value; digits=3))
println("Taylor biased ", r_bad.verdict, "  slope ",
        round(r_bad.value; digits=3))
println("Complex step ", r_cs.verdict, "  error ",
        round(r_cs.value; sigdigits=2))
