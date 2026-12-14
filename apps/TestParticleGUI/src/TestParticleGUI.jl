module TestParticleGUI

using BorisPushers
using LinearAlgebra: norm, ⋅, ×
using StaticArrays: SVector, SA
using Strata
using TestParticle

export AppState, SimParams, CustomConfig, BoundaryConfig, TrajectoryData
export run_gui, render_screenshot, run_simulation!, run_custom_simulation!

include("physics.jl")
include("viewport3d.jl")
include("app.jl")

end
