# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Five shared steps per tutorial" begin
    docs = joinpath(pkgdir(WaterWaveTestSuite), "docs")
    book = read(joinpath(docs, "manual", "tutorials.typ"), String)
    examples = joinpath(docs, "examples")
    tutorials = filter(f -> startswith(f, "tut_") && endswith(f, ".jl"), readdir(examples))
    @test length(tutorials) >= 3
    for file in tutorials
        key = first(splitext(file))
        page = read(joinpath(docs, "src", "tutorial-$(key[5:end]).md"), String)
        script = joinpath(examples, file)
        steps = split(read(script, String), r"(?m)^##\r?$")
        @test length(steps) == 5
        for (i, step) in enumerate(steps)
            @test occursin("@assert ", step) && occursin("println(", step)
            @test count("[$key-$i](@example)", page) == 1
            @test count("#example(\"$key-$i\")", book) == 1
        end
        @test occursin("(@drawing:$key)", page) && occursin("<fig-$key>", book)
        @test occursin("(@data:$key)", page)
        @test isfile(joinpath(docs, "data", "$key.csv"))
        @test isfile(joinpath(docs, "figures", "$key.svg"))
        @test (Base.include(Module(), script); true)
    end
end
