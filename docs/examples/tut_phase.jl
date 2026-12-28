# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
ph_exact(t) = cis(-t)
ph_trial(t) = cis(-(1 + 2π)*t)
ph_times = [0.0, 1.0, 2.0]
ph_tol = 1e-12
ph_energy = check_conservation(abs2.(ph_trial.(ph_times));
                               known=1.0, atol=ph_tol)
@assert passed(ph_energy)
println("Unit energy at the saved times: ", ph_energy.verdict)
##
ph_test(f, times) = check_solution(times, f, ph_exact; atol=ph_tol)
ph_sparse = ph_test(ph_trial, ph_times)
@assert passed(ph_sparse)
println("Complex amplitude at integer times: ", ph_sparse.verdict)
##
ph_extra = [0.0, 0.5, 1.0, 2.0]
ph_bad = ph_test(ph_trial, ph_extra)
ph_peak = ph_bad.data.times[argmax(ph_bad.data.errors)]
@assert ph_bad.verdict == :fail && ph_peak == 0.5
@assert abs(ph_bad.value - 2) < ph_tol
println("At t = ", ph_peak, " the error is ", round(ph_bad.value; digits=6))
##
ph_fixed(t) = complex(cos(t), -sin(t))
ph_good = ph_test(ph_fixed, ph_extra)
@assert passed(ph_good)
println("After restoring the frequency: ", ph_good.verdict)
##
ph_twice(t) = cis(-(1 + 4π)*t)
ph_quarters = collect(0:0.25:2)
ph_again = ph_test(ph_twice, ph_quarters)
@assert passed(ph_test(ph_twice, ph_extra))
@assert ph_again.verdict == :fail && abs(ph_again.value - 2) < ph_tol
@assert passed(ph_test(ph_fixed, ph_quarters))
println("Two extra cycles with quarter samples: ", ph_again.verdict)
