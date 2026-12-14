module TestParticleGUI

using BorisPushers
using JLD2
using LinearAlgebra: norm, ⋅, ×
using StaticArrays: SVector, SA
using Strata
using TestParticle

export AppState, SimParams, CustomConfig, BoundaryConfig, ActiveFieldBundle, TrajectoryData
export run_gui, render_screenshot, run_simulation!, run_custom_simulation!,
    sync_custom_from_preset!
export compile_analytical_fields, preset_field_bundle, load_field_file,
    write_sample_field_jld2, sample_field_slice!

include("physics.jl")
include("fields.jl")
include("viewport3d.jl")
include("app.jl")

end
