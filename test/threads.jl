# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using WaterWaveTestSuite, Test

function precision_checks()
    n = [2, 4, 8]
    e = [0.25, 0.0625, 0.015625]
    passed(check_order(n, e, 2)) &&
        passed(check_resolution(n, e; rate=0.25)) &&
        passed(check_derivative(abs2, 1.0, 1.0, 2.0; steps=e)) &&
        passed(check_solution([0, 1], t -> 0.5, t -> 1//3; atol=1//5)) &&
        passed(check_precision(T -> T(1)/3, BigFloat(1)/3;
                               types=(Float32, BigFloat), atol=0))
end

Threads.nthreads() >= 4 || error("Run the concurrent precision check with julia -t 4.")
@testset "Four workers preserve 64-bit BigFloat precision" begin
    @test precision(BigFloat) == precision(BigFloat(1))
    # Set the ambient precision once, before starting any concurrent work.
    setprecision(BigFloat, 64) do
        @test precision_checks()
        ready = Threads.Atomic{Int}(0)
        done = Threads.Atomic{Bool}(false)
        observed = zeros(Int, 4)
        good = Ref(true)
        Threads.@threads :static for j in 1:4
            if j == 1
                try
                    while ready[] < 3
                        GC.safepoint()
                    end
                    for _ in 1:500
                        good[] &= precision_checks()
                    end
                finally
                    done[] = true
                end
            else
                Threads.atomic_add!(ready, 1)
                while !done[]
                    bits = precision(BigFloat)
                    if bits != 64
                        observed[j] = bits
                        break
                    end
                    GC.safepoint()
                end
            end
            iszero(observed[j]) && (observed[j] = precision(BigFloat(1)))
        end
        @test good[]
        @test observed == fill(64, 4)
        @test precision(BigFloat) == 64
    end
end
