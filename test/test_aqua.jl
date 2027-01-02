module test_aqua

using Test
using Aqua
using TestParticle

@testset "Aqua.jl" begin
    Aqua.test_all(TestParticle)
end

end # module test_aqua
