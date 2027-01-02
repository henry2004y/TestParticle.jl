# TestParticle.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://henry2004y.github.io/TestParticle.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://henry2004y.github.io/TestParticle.jl/dev)
[![Coverage](https://codecov.io/gh/henry2004y/TestParticle.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/henry2004y/TestParticle.jl)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10149789.svg)](https://doi.org/10.5281/zenodo.10149789)
[![Aqua QA](https://juliatesting.github.io/Aqua.jl/dev/assets/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

<img src="https://github.com/henry2004y/TestParticle.jl/blob/master/docs/src/assets/logo.png" align="right" style="padding-left:10px;" width="100"/>

Test-particle tracing in analytical or numerical fields via [SciML](https://docs.sciml.ai/DiffEqDocs/stable/) ODE solvers and native particle pushers.

## Installation

```julia
using Pkg
Pkg.add("TestParticle")
```

Load a solver package (`OrdinaryDiffEqVerner` / `OrdinaryDiffEq` or `BorisPushers`) for integration, and `GLMakie` / `CairoMakie` / `Plots` when plotting trajectories.

## Usage

Trace a proton in a 10 nT uniform magnetic field (SI units by default) using `TraceProblem` with either a SciML ODE solver or native [BorisPushers.jl](lib/BorisPushers):

```julia
using TestParticle, OrdinaryDiffEqVerner, BorisPushers, StaticArrays

B(x) = SA[0.0, 0.0, 1.0e-8]
u0 = [1.0, 0.0, 0.0, 0.0, 1.0, 0.1]
tspan = (0.0, 20.0)

param = prepare(; B, species = Proton)
prob = TraceProblem(u0, tspan, param)

# Adaptive SciML ODE solver
sol = solve(prob, Vern7())

# Native Boris pushers (fixed-step, multistep Hyper-Boris, or gyroperiod-adaptive)
dt = 1.0e-2
sol_boris = solve(prob, Boris(); dt, saveat = 10 * dt)
sol_hyper = solve(prob, MultistepBoris6(; n = 4); dt)
sol_adapt = solve(prob, AdaptiveBoris(; safety = 0.1))
```

Plot the orbit with Makie:

```julia
using GLMakie
plot(sol; idxs = (1, 2, 3))
```

## Models and Solvers

Construct problems with `TraceProblem{Model}(u0, tspan, p)` (default `FullOrbit`), using `TraceGCProblem` and `TraceCanonicalProblem` as aliases for `GuidingCenter` and `Canonical`.

| Model | Parameters `p` | State `u0` | Solvers |
| :--- | :--- | :--- | :--- |
| [Full orbit](https://henry2004y.github.io/TestParticle.jl/dev/tutorial/boris)<br>`FullOrbit` *(default)* | `prepare(; E, B, F)` | `[x..., v...]` | `Boris`, `MultistepBoris6`, `AdaptiveBoris`, SciML ODE |
| [Relativistic orbit](https://henry2004y.github.io/TestParticle.jl/dev/tutorial/numerical_methods)<br>`RelativisticOrbit` | `prepare(; E, B, F)` | `[x..., γv...]` | `HigueraCary`, `Vay`, `Boris`, `MultistepBoris6`, `Adaptive*`, SciML ODE |
| [Guiding center](https://henry2004y.github.io/TestParticle.jl/dev/tutorial/guiding_center)<br>`GuidingCenter`<br>`RelativisticGuidingCenter` | `prepare(; E, B)` | `[X..., v∥, μ]`<br>`[X..., γv∥, μ]`<br>or full-orbit | SciML ODE (`Vern7`, `RK4`, ...) |
| [Hybrid GC–FO](https://henry2004y.github.io/TestParticle.jl/dev/features/demo_hybrid)<br>`FullOrbit` | `prepare(; E, B)` | `[x..., v...]` | `AdaptiveHybrid(; dtmax)` |
| [Canonical](https://henry2004y.github.io/TestParticle.jl/dev/features/demo_canonical)<br>`Canonical`<br>`RelativisticCanonical` | `prepare_canonical(; phi, A)` | `[x..., p...]` | SciML ODE / symplectic |

- **Numerical grids**: interpolate array fields with `build_interpolator(A, grids; bc)` before `prepare`.
- **Ensembles & GPUs**: pass `EnsembleThreads()`, `EnsembleDistributed()`, or a `KernelAbstractions` GPU backend to `solve`.
- **Documentation & Contributing**: see the [Documentation](https://henry2004y.github.io/TestParticle.jl/dev/) and [CONTRIBUTING.md](CONTRIBUTING.md).
