module test_zerovector

using Test
using TestParticle
using StaticArrays: SA
using LinearAlgebra: ×

@testset "ZeroVector" begin
    z = TestParticle.ZeroVector()
    @test length(z) == 3
    @test collect(z) == [0, 0, 0]
    @test z[1] == 0
    @test eltype(TestParticle.ZeroVector) === Int
    @test eltype(z) === Int
    @test z * z === z
    @test z × z === z
    @test TestParticle._promote_ad_type(Float64, Any) === Float64
    @test TestParticle._eval_field(
        Float64, (x, t) -> Any[1.0, 2.0, 3.0], SA[0.0, 0.0, 0.0], 0.0
    ) === SA[1.0, 2.0, 3.0]
end

end # module test_zerovector
