# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Only the drawings persist. Each animation and its printed panels read the same rows.
function record(f, dir, key, columns)
    open(joinpath(dir, key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((args...) -> println(io, join(args, ",")))
    end
end

include("../examples/tut_phase.jl")
include("../examples/tut_floor.jl")
include("../examples/tut_operators.jl")

mktempdir() do dir
    record(dir, "phase", "t,eta,velocity,trial_eta,trial_velocity") do row
        for t in 0:1/240:2
            row(t, reim(ph_exact(t))..., reim(ph_trial(t))...)
        end
    end

    # Use the same closed rotation as rf_mode even at intermediate steps.
    record(dir, "steps", "n,t,eta_error,velocity_error,relative_to_floor") do row
        counts = round.(Int, 2 .^ range(4, 8; length=49))
        @assert all(in(counts), rf_counts)
        for n in counts, j in 0:n
            t = Float32(j) / n
            mode = cis(-2f0 * j * atan(1f0 / (2n)))
            delta = mode - cis(-t)
            if j == n
                @assert abs(delta) == rf_error(Float32, n)
            end
            row(n, t, reim(delta)..., abs(delta) / rf_all.data.floor)
        end
    end

    record(dir, "actions", "s,first,second,pairing_gap,tangent_error") do row
        for s in 0:1/40:1
            tangent(v) = (1-s) * op_diag(v) + s * op_J(v)
            adj(w) = (1-s) * op_diag(w) + s * op_A(w)
            pair, deriv = op_pair(tangent, adj), op_tangent(tangent)
            @assert passed(pair) && isapprox(deriv.value, 4 * (1-s); atol=1e-12)
            row(s, tangent(op_v)..., pair.value, deriv.value)
        end
    end
    record(dir, "parts", "from_depth,from_velocity") do row
        foreach(p -> row(p...), zip(op_J([op_v[1], 0]), op_J([0, op_v[2]])))
    end
    run(`$(only(ARGS)) -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
end
