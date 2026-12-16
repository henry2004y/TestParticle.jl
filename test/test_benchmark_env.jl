module test_benchmark_env

using Test
using TOML

# AirspeedVelocity.jl copies `benchmark/Project.toml` into an isolated temp directory and
# only rewrites the package under test (`TestParticle`). Any other local `path` entry under
# `[sources]` (such as `BorisPushers = {path = "../lib/BorisPushers"}`) fails to resolve
# in the Benchmarks CI workflow.
@testset "Benchmark Project.toml sources" begin
    let proj_path = joinpath(@__DIR__, "..", "benchmark", "Project.toml")
        if isfile(proj_path)
            proj = TOML.parsefile(proj_path)
            sources = get(proj, "sources", Dict{String, Any}())
            @test !haskey(sources, "BorisPushers")
            @test !haskey(sources, "BorisPushersCore")
            @test all(sources) do (pkg, spec)
                pkg == "TestParticle" || !(spec isa AbstractDict && haskey(spec, "path"))
            end
        end
    end
end

end
