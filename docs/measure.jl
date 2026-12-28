# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# A standing mode in units in which its frequency and initial amplitude are one.
function record(f, name, columns)
    open(joinpath(@__DIR__, "data", name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((args...) -> println(io, join(args, ",")))
    end
end

factor(h) = complex(1-h^2/2, -h+h^3/6)
function run(h, n)
    q = factor(h)
    z = one(q)
    for _ in 1:n
        z *= q
    end
    z
end

record("sample", "t,exact,wrong") do row
    for t in 0:1/256:2
        row(t, cos(t), cos(t+2π*t))
    end
end

record("refine", "steps,error32,error64,leading") do row
    for n in 2 .^ (0:20)
        error(T) = abs(ComplexF64(run(T(6)/n, n)) - cis(-6.0))
        row(n, error(Float32), error(Float64), 54.0/Float64(n)^3)
    end
end

record("drift", "time,step,error") do row
    for h in (1/8, 1/16, 1/32), t in 1:64
        row(t, h, abs(abs2(run(h, round(Int,t/h)))-1))
    end
end

record("steps", "step,error32,error64,leading") do row
    for m in 2 .^ (2:17)
        drift(T) = abs(abs2(ComplexF64(run(one(T)/m, 64m)))-1)
        row(1/m, drift(Float32), drift(Float64), 64/(12m^3))
    end
end

# Linear gravity-wave dispersion ω(k) = √(k tanh(k)) (unit gravity and unit depth) at k = 1.
omega(k) = sqrt(k * tanh(k))
function omega_derivatives(k)
    t = tanh(k)
    s = 1 - t^2
    w0 = sqrt(k * t)
    f1 = t + k * s
    f2 = 2 * s * (1 - k * t)
    f3 = 2 * s * (-3 * t - k * s + 2 * k * t^2)
    w1 = f1 / (2 * w0)
    w2 = (f2 - 2 * w1^2) / (2 * w0)
    w3 = (f3 - 6 * w1 * w2) / (2 * w0)
    return (w0, w1, w2, w3)
end

w0_big, w1_big, w2_big, w3_big = omega_derivatives(BigFloat(1))
w0_64, w1_64, w2_64, w3_64 = Float64.((w0_big, w1_big, w2_big, w3_big))

record("derivative", "step,forward,central,complex_step") do row
    for p in 1.0:0.5:15.0
        h = 10.0^(-p)
        fwd = (omega(1.0 + h) - omega(1.0)) / h
        cen = (omega(1.0 + h) - omega(1.0 - h)) / (2 * h)
        cs = imag(omega(complex(1.0, h))) / h
        err(x) = Float64(abs(BigFloat(x) - w1_big))
        row(h, err(fwd), err(cen), err(cs))
    end
end

record("taylor", "step,rem1,rem2,rem3,wrong1") do row
    for j in 1:14
        h = 2.0^(-j)
        val = omega(1.0 + h)
        p1 = w0_64 + h * w1_64
        p2 = p1 + (h^2 / 2) * w2_64
        p3 = p2 + (h^3 / 6) * w3_64
        pw = w0_64 + h * (1.01 * w1_64)
        row(h, abs(val - p1), abs(val - p2), abs(val - p3), abs(val - pw))
    end
end

# Use exactly the states, directions and checks readers run in the tutorials.
include("examples/tut_phase.jl")
record("tut_phase", "time,one_extra_cycle,two_extra_cycles") do row
    for t in 0:1/128:1
        row(t, abs(ph_trial(t) - ph_exact(t)), abs(ph_twice(t) - ph_exact(t)))
    end
end

include("examples/tut_floor.jl")
record("tut_floor", "steps,error32,error64,floor32") do row
    for i in eachindex(rf_counts)
        row(rf_counts[i], rf_single[i], rf_double[i], rf_all.data.floor)
    end
end

include("examples/tut_operators.jl")
record("tut_operators", "case,pairing_gap,tangent_error") do row
    row(1, op_wrong.value, op_good.value)
    row(2, op_blind.value, op_bad.value)
    row(3, op_ok.value, op_good.value)
end
