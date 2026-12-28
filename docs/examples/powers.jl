# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Test, WaterWaveTestSuite

steps = [4, 8, 16, 32]
errors = [0.0625, 0.015625, 0.00390625, 0.0009765625]
r = check_order(steps, errors, 2)
@test passed(r)
@test length(r.data.slopes) == 3
println("Observed orders ", r.data.slopes)
