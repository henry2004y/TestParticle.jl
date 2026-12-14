module TestParticleGUI

using BorisPushers
using LinearAlgebra: norm, ⋅, ×
using StaticArrays: SVector, SA
using Strata
using TestParticle

export AppState, SimParams, CustomConfig, BoundaryConfig, ActiveFieldBundle, TrajectoryData
export run_gui, render_screenshot, run_simulation!, run_custom_simulation!
export compile_analytical_fields, preset_field_bundle

include("physics.jl")
include("fields.jl")
include("viewport3d.jl")
include("app.jl")

end
