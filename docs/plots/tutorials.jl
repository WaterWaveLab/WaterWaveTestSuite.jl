# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The animations and their printed panels read the same rows.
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
include("../examples/tut_solver_report.jl")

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
    # The report rows determine the cells and the measured limits in the drawing.
    record(dir, "reports", "check,minimal,damped,full,measured,bound") do row
        for r in sr_ok
            status(a) = begin
                i = findfirst(x -> x.name == r.name, a)
                isnothing(i) ? :omitted : a[i].verdict
            end
            key = r.name
            if key in (:solution, sr_energy, :reversal)
                b = sr_row(sr_bad, key)
                row(key, status(sr_min), status(sr_bad), r.verdict, b.value, b.bound)
            else
                row(key, status(sr_min), status(sr_bad), r.verdict, "", "")
            end
        end
    end
    record(joinpath(@__DIR__, "..", "data"), "tut_solver_report",
           "type,generic_frequency,rounded_frequency") do row
        for point in zip(sr_types, sr_errors(sr_ok), sr_errors(sr_plateau))
            row(point...)
        end
    end

    # Each time starts afresh, with precisely the two forward legs of check_reversal.
    record(dir, "trip", "elapsed,t,qc,qs,loss,damped_qc,damped_qs,damped_loss") do row
        leg = last(sr_times)
        function sample(make, elapsed)
            p, u = make(Float64)
            WaterWaveBase.evolve!(u, p, min(elapsed, leg))
            if elapsed >= leg
                WaterWaveBase.reverse_flow!(u, p)
                WaterWaveBase.evolve!(u, p, elapsed - leg)
            end
            loss = 1 - WaterWaveBase.conserved_quantities(p, u).energy
            (u[1, 1], u[1, 2], loss)
        end
        for s in range(0, 2leg; length=385)
            t = min(s, 2leg - s)
            a, b = sample(sr_make, s), sample(sr_damped, s)
            @assert abs(a[1] - cos(sqrt(2.0)*t)) < 1e-14 && abs(a[3]) < 1e-14
            @assert abs(b[3] - (1 - exp(-2s/100))) < 1e-14
            row(s, t, a..., b...)
        end
        @assert abs(1 - sample(sr_damped, 2leg)[1] - sr_row(sr_bad, :reversal).value) < 1e-14
    end
    run(`$(only(ARGS)) -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
end
