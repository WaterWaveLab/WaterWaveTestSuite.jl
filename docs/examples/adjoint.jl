# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# A non-uniform grid with weights dx has adjoint M^(-1) J' M, not J'.
adj_dx = [0.5, 1.5, 2.0]
adj_J = [0.0 1.0 -0.5; -1.0 0.2 0.8; 0.3 -0.4 0.1]
adj_inner(a, b) = sum(adj_dx .* a .* b)
adj_v, adj_w = [1.0, -2.0, 0.5], [0.4, 1.1, -0.8]
adj_good(w) = (transpose(adj_J) * (adj_dx .* w)) ./ adj_dx
adj_bare(w) = transpose(adj_J) * w
for (label, op) in (("Weighted ", adj_good), ("Bare transpose ", adj_bare))
    r = check_adjoint(v -> adj_J * v, op, adj_v, adj_w;
                      inner=adj_inner, atol=1e-14)
    println(label, r.verdict, "  gap ", round(r.value; sigdigits=3))
end
r_zero = check_adjoint(zero, zero, adj_v, adj_w; inner=adj_inner, atol=1e-14)
println("Zero operator ", r_zero.verdict)
