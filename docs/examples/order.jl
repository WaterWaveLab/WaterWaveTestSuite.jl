# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
function wave(n)
    h = 6/n
    q = complex(1-h^2/2, -h+h^3/6)
    z = one(q)
    for j in 1:n
        z *= q
    end
    z
end
for steps in ([1,2,4], [16,32,64,128], [32768,65536,131072])
    errors = abs.(wave.(steps) .- cis(-6.0))
    r = check_order(steps, errors, 3; floor=1e-12)
    slopes = round.(r.data.slopes; digits=3)
    println(r.verdict, "  used ", r.data.used, "  slopes ",
            isempty(slopes) ? "none" : slopes)
end
