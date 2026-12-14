# TestParticleGUI (Strata.jl App)

Standalone pure-Julia interactive desktop GUI for charged particle tracing, built on [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/) with zero runtime `eval` or SciML dependencies so the core app is `juliac --trim=safe` friendly.

## Features

- **Preset & Custom Setup modes**:
  - **Preset**: 4 ready-to-explore scenarios (**Earth Dipole**, **ExB Drift**, **Reconnection X-Line**, **Curvature Drift**) with live parameter sliders.
  - **Custom Setup**: Full control over orbit model (`FullOrbit` / `Relativistic`), Boris family solver (`Boris`, `MB4`, `MB6`), species (`Proton`, `Electron`, `Positron`, or custom `q`/`m`), initial conditions (`Cartesian` `(x0, y0, z0, vx0, vy0, vz0)` or field-aligned `Pitch/Energy`), duration, and steps per gyroperiod.
- **Boundary Conditions**:
  - `Open`, `Absorbing Box`, `Reflecting Box`, `Periodic Box`, `Absorbing Sphere`, and `Absorbing Shell` with 3D wireframe overlays and `ExitFate` reporting.
- **EM Field Tab**:
  - **Preset**: Choose from the built-in analytical fields.
  - **Analytical**: Syntax-highlighted expression editor with a sandboxed zero-`eval` bytecode VM and 4 templates (supporting `x, y, z, t, r, rho`, `pi, e, Re, c`, `+ - * / ^`, `sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, exp, log, log10, sqrt, abs, sign, step, hypot, min, max, clamp`).
  - **Load File**: Browse and load external `.tpfield` (binary), `.vtk` (legacy `STRUCTURED_POINTS` / `RECTILINEAR_GRID`, ASCII or binary), or `.field`/`.txt` analytical expression files, with linear or Catmull-Rom cubic interpolation and one-click **Use Grid Bounds**.
- **Interactive 3D Viewport & Telemetry**:
  - Drag to orbit, scroll to zoom, playback animation, coordinate triad, and field guides.
  - `ui_plot!` charts for `Energy(t)`, `|B|(t)`, and `X-Z Phase` (with zoom/pan and CSV export), plus a 2D **`Field Slice`** heatmap (`ui_heatmap!`) for $|B|$ and $|E|$ across `X-Y`, `X-Z`, and `Y-Z` planes.

## External Field Formats

- **`.field` / `.txt` script**: Assign `Bx`, `By`, `Bz` (at least one required) and optional `Ex`, `Ey`, `Ez` in SI units using local helper assignments, `(x, y, z, t, r, rho)`, and math functions.
- **`.tpfield` binary grid**: Little-endian `"TPFD"` header (`UInt32` version `1`, `UInt32` flags where bit `0` indicates `E` present, `Int32` `nx, ny, nz`), followed by `Float64` axes `x[nx]`, `y[ny]`, `z[nz]`, interleaved `B[3, nx, ny, nz]`, and optional `E[3, nx, ny, nz]`. Generate sample files with `TestParticleGUI.write_sample_field(path)`.
- **`.vtk` legacy grid**: `ASCII` or `BINARY` `STRUCTURED_POINTS` or `RECTILINEAR_GRID` with `VECTORS B`/`E` or `SCALARS Bx/By/Bz` (`Ex/Ey/Ez`).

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
