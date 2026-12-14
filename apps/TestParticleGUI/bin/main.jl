using TestParticleGUI

function (@main)(args::Vector{String})::Cint
    return run_gui(; args = args)
end
