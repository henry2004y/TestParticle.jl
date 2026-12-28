```@meta
CurrentModule = TestParticle
```

# TestParticle.jl

Test-particle tracing in analytical or numerical fields (via [Meshes.jl](https://github.com/JuliaGeometry/Meshes.jl) and [FastInterpolations.jl](https://projecttorreypines.github.io/FastInterpolations.jl/stable/)) using [SciML](https://docs.sciml.ai/DiffEqDocs/stable/) ODE solvers and native particle pushers. For theoretical background, see [Single-Particle Motions](https://henry2004y.github.io/KeyNotes/contents/single.html).

## Installation

```julia
using Pkg
Pkg.add("TestParticle")
```

Load a solver package (`OrdinaryDiffEqVerner` / `OrdinaryDiffEq` or `BorisPushers`) for integration, and `GLMakie` / `CairoMakie` / `Plots` when plotting trajectories.

## Usage

Trace a proton in a 10 nT uniform magnetic field (SI units by default) using `TraceProblem` with either a SciML ODE solver or native [BorisPushers.jl](https://github.com/henry2004y/TestParticle.jl/tree/master/lib/BorisPushers):

```jldoctest
julia> using TestParticle, OrdinaryDiffEqVerner, BorisPushers, StaticArrays

julia> B(x) = SA[0.0, 0.0, 1.0e-8];

julia> u0 = [1.0, 0.0, 0.0, 0.0, 1.0, 0.1];

julia> tspan = (0.0, 20.0);

julia> param = prepare(; B, species = Proton);

julia> prob = TraceProblem(u0, tspan, param);

julia> sol = solve(prob, Vern7());

julia> dt = 1.0e-2;

julia> sol_boris = solve(prob, Boris(); dt, saveat = 10 * dt);

julia> sol_hyper = solve(prob, MultistepBoris6(; n = 4); dt);

julia> sol_adapt = solve(prob, AdaptiveBoris(; safety = 0.1));

julia> all(s -> s.retcode == TestParticle.ReturnCode.Success, (sol, sol_boris, sol_hyper, sol_adapt))
true
```

Pass a `Vector` `u0` for in-place RHS evaluation or an `SVector` for out-of-place evaluation.

## Models and Solvers

| Model | Setup & Problem | State `u0` | Solvers | Guide |
| :--- | :--- | :--- | :--- | :--- |
| `FullOrbit` (default) | `p = prepare(; E, B, F)`; `TraceProblem(u0, tspan, p)` | `[x..., v...]` | `Boris`, `MultistepBoris6`, `AdaptiveBoris`, SciML ODE | [Boris Pusher](@ref Boris-Pusher) |
| `RelativisticOrbit` | `p = prepare(; E, B, F)`; `TraceProblem{RelativisticOrbit}(u0, tspan, p)` | `[x..., γv...]` | `HigueraCary`, `Vay`, `Boris`, `MultistepBoris6`, `Adaptive*`, SciML ODE | [Numerical Methods](@ref) |
| `GuidingCenter` / `RelativisticGuidingCenter` | `p = prepare(; E, B)`; `TraceGCProblem(u0, tspan, p)` / `TraceProblem{RelativisticGuidingCenter}(u0, tspan, p)` | `[X..., v∥, μ]`, `[X..., γv∥, μ]`, or full-orbit state | SciML ODE (`Vern7`, `RK4`, ...) | [Guiding Center](@ref) |
| Hybrid GC–FO | `p = prepare(; E, B)`; `TraceProblem(u0, tspan, p)` | `[x..., v...]` | `AdaptiveHybrid(; dtmax)` | [Hybrid GC-FO Solver](@ref) |
| `Canonical` / `RelativisticCanonical` | `p = prepare_canonical(; phi, A)`; `TraceCanonicalProblem(u0, tspan, p)` | `[x..., p...]` | SciML ODE / symplectic | [Canonical Tracing Form](@ref) |

- **Numerical grids**: interpolate array fields with [`build_interpolator`](@ref) before [`prepare`](@ref).
- **Ensembles & GPUs**: pass `EnsembleThreads()`, `EnsembleDistributed()`, or a `KernelAbstractions` GPU backend to `solve`.
- **Examples**: browse worked cases under [Examples](@ref examples) or the sidebar sections.
- **Performance & scaling**: see [Performance and Scaling](@ref) for CPU/GPU benchmarks and backend guidelines.
- **Visualization & GUI**: see [Visualization](@ref visualization-guide) for the interactive `TestParticleGUI` desktop app and programmatic plotting with Makie.jl and Plots.jl.

## Presentations

For interactive presentations and educational materials, please check out these Pluto notebooks:

- [TestParticle.jl: A New Tool for An Old Problem](https://henry2004y.github.io/pluto_playground/testparticle_202401.html)
- [基于开源工具链的测试粒子模型 (Test Particle Model Based on Open Source Toolchain)](https://henry2004y.github.io/pluto_playground/testparticle_202212.html)

## Publications

- Zijin Zhang, Anton V. Artemyev, and Vassilis Angelopoulos, 2025, "Quantification of ion scattering by solar-wind current sheets: Pitch-angle diffusion rates", Phys. Rev. E, https://doi.org/10.1103/pkzv-k5t3
- Chi Zhang, Hongyang Zhou, Chuanfei Dong, Yuki Harada, Masatoshi Yamauchi, Shaosui Xu, Hans Nilsson, et al. 2024. “Source of Drift-Dispersed Electrons in Martian Crustal Magnetic Fields”, The Astrophysical Journal, https://doi.org/10.3847/1538-4357/ad64d5.

## Acknowledgement

`TestParticle.jl` is acknowledged by citing the Zenodo DOI: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10149789.svg)](https://doi.org/10.5281/zenodo.10149789).

Nothing can be done such easily without the support of the Julia community. We appreciate all the contributions from developers around the world.
