module WasmDemos

include("common.jl")
include("dipole.jl")
include("exb_drift.jl")
include("curvature_gradb.jl")
include("magnetic_mirror.jl")
include("current_sheet.jl")

const DEMO_MODULES = (
    DipoleDemo,
    ExBDriftDemo,
    CurvatureGradBDemo,
    MagneticMirrorDemo,
    CurrentSheetDemo,
)

function build_all_wasm(
    out_dir::AbstractString;
    only::Union{Nothing, Vector{String}} = nothing,
    force::Bool = false,
)::Vector{String}
    WasmDemoCommon.write_shared_assets(out_dir; force)
    built = String[]
    for mod in DEMO_MODULES
        if only === nothing || mod.SPEC.name in only
            push!(built, mod.build!(out_dir; force))
        end
    end
    return built
end

end # module
