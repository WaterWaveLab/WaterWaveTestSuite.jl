# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
rf_mode(T, n) = cis(-2T(n) * atan(one(T) / (2T(n))))
rf_error(T, n) = abs(rf_mode(T, n) - cis(-one(T)))
rf_counts = [16, 32, 64, 128, 256]
rf_double = rf_error.(Float64, rf_counts)
rf_ratio = rf_double[1] / rf_double[2]
@assert abs(rf_ratio - 4) < 0.01
println("First error ratio: ", round(rf_ratio; digits=3))
##
rf_single = rf_error.(Float32, rf_counts)
rf_all = check_order(rf_counts, rf_single, 2)
@assert passed(rf_all) && rf_all.data.used == 3
@assert rf_single[3] > rf_all.data.floor >= rf_single[4]
println("Last count above the floor: ", rf_counts[rf_all.data.used])
##
rf_fine = rf_counts[3:end]
rf_short = check_order(rf_fine, rf_single[3:end], 2)
@assert rf_short.verdict == :unresolved && rf_short.data.used == 1
println("Fine levels alone in Float32: ", rf_short.verdict)
##
rf_retry = check_order(rf_fine, rf_double[3:end], 2)
@assert passed(rf_retry) && length(rf_retry.data.slopes) == 2
@assert all(s -> abs(s - 2) < 0.001, rf_retry.data.slopes)
println("Same counts in Float64: ", rf_retry.verdict)
##
rf_late = copy(rf_single)
rf_late[end] = abs(rf_mode(Float32, 256) - cis(-1.001f0))
rf_rise = check_order(rf_counts, rf_late, 2)
@assert rf_late[end] > rf_all.data.floor && rf_rise.verdict == :fail
println("A mistimed last observation: ", rf_rise.verdict)
