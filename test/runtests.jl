# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, Random, Aqua, Documenter, WaterWaveTestSuite, WaterWaveBase

module Incomplete
using WaterWaveTestSuite: check_help
export check_help, unknown, silent, bare
bare() = 0
"Give the still-water level."
silent() = 0
end

function examples(m)
    mktempdir() do dir
        mkdir(joinpath(dir,"src"))
        format = Documenter.HTML(edit_link=nothing, disable_git=true)
        Documenter.makedocs(; root=dir, format, sitename="Wave checks", remotes=nothing,
                            doctest=:only, modules=[m])
        true
    end
end

@testset verbose=true "WaterWaveTestSuite" begin
    include("models.jl")
    include("comparisons.jl")
    include("solver.jl")
    include("parity.jl")
    include("operators.jl")
    Threads.nthreads() >= 4 && include("threads.jl")
    include("tutorials.jl")
    @testset "Reading and running the examples" begin
        @test passed(check_help(WaterWaveTestSuite; run=examples))
        @test passed(check_help(WaterWaveBase))
        @test Set(check_help(Incomplete).data.absent) == Set((:unknown, :silent, :bare))
        @test check_help(WaterWaveTestSuite; run=m -> false).verdict == :fail
        @test !passed(check_help(WaterWaveTestSuite; run=m -> nothing))
        readme = read(joinpath(pkgdir(WaterWaveTestSuite),"README.md"), String)
        @test length(split(readme)) <= 700
        for block in eachmatch(r"```(?:julia|sh)\n(.*?)```"s, readme)
            @test all(line -> textwidth(line) <= 80, eachline(IOBuffer(block[1])))
        end
        docs = joinpath(pkgdir(WaterWaveTestSuite), "docs")
        @test occursin("[powers](@example)", read(joinpath(docs, "src", "refine.md"), String))
        path = joinpath(docs, "examples", "powers.jl")
        @test all(line -> textwidth(line) <= 80, eachline(path))
        @test (Base.include_string(Module(), read(path, String), path); true)
        blocks = filter(block -> !occursin("Pkg.", block[1]), collect(eachmatch(r"```julia\n(.*?)```"s, readme)))
        @test !isempty(blocks)
        for block in blocks
            @test (Base.include_string(Module(), block[1],"README.md"); true)
        end
    end
    Aqua.test_all(WaterWaveTestSuite; undocumented_names=true)
end
