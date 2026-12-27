module TestParticleGUI

using BorisPushersCore: update_velocity_boris, update_velocity_higuera_cary,
    update_velocity_multistep, update_velocity_vay
using Inflate: inflate_zlib
using Strata

export AppState, SimParams, CustomConfig, SolverConfig, ParticleSpec, BoundaryConfig,
    FieldModel, ActiveFieldBundle, TrajectoryData, ExitFate, StepMode, FixedDtMode,
    BatchParamKind, Vec3, Vec3f, State6, GCState5
export run_gui, render_screenshot, run_simulation!, run_custom_simulation!,
    run_custom_ensemble!, generate_particle_batch, format_grid_inspector_lines,
    sync_custom_from_preset!, reset_custom_defaults!
export compile_analytical_fields, preset_field_bundle, load_field_file,
    write_vtk, write_sample_field, write_trajectory, write_trajectory_vtp,
    write_trajectory_vtk, sample_field_slice!, compile_expr_program, eval_eb!,
    write_baked_atlas, read_baked_atlas

include("vec3.jl")
include("expr_vm.jl")
include("fields.jl")
include("vtk_io.jl")
include("physics.jl")
include("trajectory_io.jl")
include("viewport3d.jl")
include("json_mini.jl")
include("agent_state.jl")
include("atlas_io.jl")
include("app.jl")
include("agent_tools.jl")
include("mcp_server.jl")

function (@main)(args::Vector{String})::Cint
    return run_gui(; args = args)
end

end
