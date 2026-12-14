# TestParticleGUI (Strata.jl Prototype)

Interactive desktop GUI for `TestParticle.jl` built with [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/).

## Features

- **Preset & Custom Setup modes**:
  - **Preset**: 4 ready-to-explore scenarios (**Earth Dipole**, **ExB Drift**, **Reconnection X-Line**, **Curvature Drift**) with live parameter sliders.
  - **Custom Setup**: Full control over orbit model (`FullOrbit` / `Relativistic`), Boris solver (`Boris`, `MB4`, `MB6`), species (`Proton`, `Electron`, `Positron`, or custom `q`/`m`), initial conditions (`Cartesian` `(x0, y0, z0, vx0, vy0, vz0)` or field-aligned `Pitch/Energy`), duration, and steps per gyroperiod.
- **Boundary Conditions** (`TestParticle.AbstractBoundary`):
  - `Open`, `Absorbing Box`, `Reflecting Box`, `Periodic Box`, `Absorbing Sphere`, and `Absorbing Shell` with 3D wireframe overlays and `ExitFate` reporting.
- **EM Field Tab**:
  - **Preset**: Choose from the built-in analytical fields.
  - **Analytical**: Syntax-highlighted Julia code editor (`ui_code_editor!`) with 4 templates (including time-dependent `B(r, t)` / `E(r, t)`), wrapped in `TestParticle.ErasedField`.
  - **Load File**: Browse and load external `.jl` field scripts or `.jld2` gridded EM datasets via `TestParticle.build_interpolator` (linear or cubic), with one-click **Use Grid Bounds**.
- **Interactive 3D Viewport & Telemetry**:
  - Drag to orbit, scroll to zoom, playback animation, coordinate triad, and field guides.
  - `ui_plot!` charts for `Energy(t)`, `|B|(t)`, and `X-Z Phase` (with zoom/pan and CSV export), plus a 2D **`Field Slice`** heatmap (`ui_heatmap!`) for $|B|$ and $|E|$ across `X-Y`, `X-Z`, and `Y-Z` planes.

## External `.jld2` & `.jl` Field Schema

- **`.jl` script**: Define `B(r)` or `B(r, t)` (and optionally `E(r)` or `E(r, t)`) returning a 3-element vector in SI units (`StaticArrays.SA[...]`, `norm`, `⋅`, `×`, `Rₑ`, `c`, `BMoment_Earth` are available in scope).
- **`.jld2` gridded dataset**:
  - Axes: `x`, `y`, `z` vectors/ranges (1D, 2D, or 3D) or a `grid` tuple.
  - Magnetic field: combined `B` of size `(3, nx[, ny, nz])` or `Array{SVector{3}}`, or separate `Bx`, `By`, `Bz` arrays.
  - Optional electric field: `E` or `Ex`, `Ey`, `Ez` in matching shape.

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
