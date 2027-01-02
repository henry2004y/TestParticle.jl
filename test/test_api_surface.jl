module test_api_surface

using Test
import TestParticle as TP

# Julia accepts `export`/`public` of names that are never defined; users only hit the
# `UndefVarError` on use, e.g. after a rename that misses the declaration.
@testset "Public names are defined" begin
    @test all(name -> isdefined(TP, name), names(TP))
    @test Base.isexported(TP, :OpticalDepthBoris)
    for sym in (
            :AbstractNeutralBackground, :ExosphereBackground, :SpeedCrossSection,
            :SpontaneousTransition, :PhotoionizationTransition, :REACTION_PHOTOIONIZATION,
            :ExosphereRecorder, :sample_photoions,
        )
        @test isdefined(TP, sym)
        @test !Base.isexported(TP, sym)
    end
    for sym in (
            :AbstractNeutralBackground, :ExosphereBackground, :SpeedCrossSection,
            :SpontaneousTransition, :PhotoionizationTransition, :ReactionKind,
            :ExosphereRecorder, :sample_photoions,
        )
        binding = Base.Docs.Binding(TP, sym)
        @test haskey(Base.Docs.meta(TP), binding)
        doc_txt = join(first(values(Base.Docs.meta(TP)[binding].docs)).text, "\n")
        @test !isempty(strip(doc_txt))
    end
end

@testset "Removed deprecations" begin
    for sym in (:prepare_erased, :orbit, :monitor)
        @test !isdefined(TP, sym)
    end
end

end
