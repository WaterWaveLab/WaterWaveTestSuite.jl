# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Five shared steps per tutorial" begin
    docs = joinpath(pkgdir(WaterWaveTestSuite), "docs")
    book = read(joinpath(docs, "manual", "tutorials.typ"), String)
    examples = joinpath(docs, "examples")
    tutorials = filter(f -> startswith(f, "tut_") && endswith(f, ".jl"), readdir(examples))
    @test "tut_solver_report.jl" in tutorials
    @test length(tutorials) >= 4
    for file in tutorials
        key = first(splitext(file))
        slug = replace(key[5:end], '_' => '-')
        page = read(joinpath(docs, "src", "tutorial-$slug.md"), String)
        script = joinpath(examples, file)
        steps = split(read(script, String), r"(?m)^##\r?$")
        @test length(steps) == 5
        for (i, step) in enumerate(steps)
            @test occursin("@assert ", step) && occursin("println(", step)
            @test count("[$key-$i](@example)", page) == 1
            @test count("#example(\"$key-$i\")", book) == 1
        end
        for (kind, needed) in (("drawing", 2), ("animation", 1))
            links = eachmatch(Regex("\\(@$kind:([\\w-]+)\\)"), page)
            figures = [m[1] for m in links]
            @test length(unique(figures)) >= needed
            for id in figures
                @test occursin("#$kind(\"$id\"", book)
                @test occursin("<fig-$id>", book)
                @test isfile(joinpath(docs, "figures", "$id.svg"))
                if kind == "animation"
                    @test isfile(joinpath(docs, "figures", "$id.gif"))
                end
            end
        end
        @test occursin("(@data:$key)", page)
        @test isfile(joinpath(docs, "data", "$key.csv"))
        @test (Base.include(Module(), script); true)
    end
end
