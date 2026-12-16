# BorisPushersCore.jl

**BorisPushersCore** provides zero-dependency, allocation-free local-field velocity-pusher
kernels extracted from [BorisPushers.jl](../BorisPushers/README.md) for particle-in-cell
(PIC) codes and GPU kernels.

## Provided Kernels

- `update_velocity_boris(v, E, B, qdt2m)` / `update_velocity_boris(u, E, B, qdt2m, inv_c2)`
- `update_velocity_vay(u, E, B, qdt2m, inv_c2)`
- `update_velocity_higuera_cary(u, E, B, qdt2m, inv_c2)`
- `update_velocity_multistep(v, E, B, qdt2m, n, Val(N))` / `update_velocity_multistep(u, E, B, qdt2m, inv_c2, n, Val(N))`
- `push_velocity(pusher, ...)` with `BorisPusher()`, `VayPusher()`, `HigueraCaryPusher()`, and `MultistepBorisPusher{N}(; n)`

## Container Support

- **`NTuple{3}`**: Supported natively with zero dependencies and zero allocations.
- **`SVector{3}` / `StaticVector{3}`**: Preserved with zero allocations via a lightweight
  package extension when `StaticArraysCore` / `StaticArrays` is already loaded.
- **`AbstractVector`**: Fallback returning a 3-element `Vector{T}`.
