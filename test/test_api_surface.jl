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

@testset "Deprecated plotting stubs" begin
    for fn in (TP.orbit, TP.monitor)
        @test Base.isexported(TP, nameof(fn))
        @test_logs (:warn, r"deprecated") try
            fn(nothing)
            @test false
        catch err
            @test err isa ErrorException
        end
    end
end

end
