module test_aqua

using Test
using Aqua
using TestParticle
using BorisPushers
using KernelAbstractions

@testset "Aqua.jl" begin
    Aqua.test_all(TestParticle; undocumented_names = true)
end

@testset "Extension ambiguities" begin
    ext_boris = Base.get_extension(TestParticle, :TestParticleBorisPushersExt)
    ext_ka = Base.get_extension(TestParticle, :TestParticleBorisPushersKAExt)
    @test ext_boris !== nothing
    @test ext_ka !== nothing
    @test isempty(Test.detect_ambiguities(ext_boris, ext_ka))
end

end # module test_aqua
