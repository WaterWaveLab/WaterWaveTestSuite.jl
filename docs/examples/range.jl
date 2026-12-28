# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, WaterWaveTestSuite
speed(kd) = 1 - kd^2/6
function careful(kd)
    kd <= 1.25 && return speed(kd)
    e = wave_regime(kd, 1).speed_errors
    errors = abs.((e.korteweg_de_vries, e.improved_serre))
    a, b = round.(100 .* errors; digits = 1)
    throw(RegimeValidityError("Got kd = $kd, above the limit 1.25. " *
        "The speed would be wrong by $a per cent.\n" *
        "The improved Serre equations miss it by $b per cent."))
end
root(kd) = kd <= 1.25 ? speed(kd) : sqrt(speed(9))
for solve in (careful, speed, root)
    r = check_range(solve, [0.1, 1.25], [1.26, 3.0])
    println(rpad(solve, 8), r.verdict, "  wrong at ", r.data.accepted)
end
println("speed at kd = 3: ", speed(3.0))
try careful(3.0) catch e println(sprint(showerror, e)) end
