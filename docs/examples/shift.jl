# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
step(u) = circshift(u, -1)
translate(u) = circshift(u, 2)
u = [0, 2, -1, 3, 1]
r = check_symmetry(u, step, translate; atol=0)
println("Translation ", r.verdict)
wrong(t) = circshift(u, -t)
exact(t) = circshift(u, t)
s = check_solution([0,1], wrong, exact; atol=0)
println("Direction ", s.verdict, "  error ", s.value)
