# TestParticleGUI (Strata.jl Prototype)

Interactive desktop GUI prototype for `TestParticle.jl` built with [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/).

## Features

- **4 interactive charged-particle physics scenarios** powered by `TestParticle.jl` and `BorisPushers.jl`:
  1. **Earth Dipole** — Full orbit + Guiding Center (RK4) with Earth wireframe & dipole field lines
  2. **ExB Drift** — Uniform crossed $\mathbf{E} \times \mathbf{B}$ drift + analytical GC overlay
  3. **Reconnection X-Line** — Harris-like magnetic X-line with reconnection electric field $E_y$
  4. **Curvature Drift** — Curved magnetic field + Guiding Center (RK4) overlay
- **Solver & species switching**: `Boris`, `MB4` (`MultistepBoris4`), `MB6` (`MultistepBoris6`), `Proton` / `Electron`
- **Interactive 3D viewport**: drag to orbit, scroll to zoom, playback animation, coordinate triad, and field guides
- **Interactive 2D telemetry plots** (`ui_plot!`): Kinetic Energy vs time, $|B|$ vs time, and $X\text{--}Z$ phase projection with zoom/pan and CSV export
- **Light & dark themes**

## Running

From the `TestParticle.jl` repository root:

```bash
julia --project=apps/TestParticleGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/TestParticleGUI apps/TestParticleGUI/run.jl
```

Optional CLI flags:

- `--scenario=1..4` (initial scenario)
- `--cpu` (software CPU rasterizer instead of OpenGL 3.3)
- `--light` (start in light theme)
- `--headless --frames=N` (headless smoke run)
- `--screenshot=out.png` (render a headless PNG screenshot and exit)
