# TestParticleGUI (Strata.jl App)

Standalone pure-Julia interactive desktop GUI for charged particle tracing, built on [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/) with zero runtime `eval` or SciML dependencies so the core app is `juliac --trim=safe` friendly.

## Features

- **Preset & Custom Setup modes**:
  - **Preset**: 4 ready-to-explore scenarios (**Earth Dipole**, **ExB Drift**, **Reconnection X-Line**, **Curvature Drift**) with live parameter sliders.
  - **Custom Setup**: Full control over orbit model (`FullOrbit` / `Relativistic`), multiple particles (editable list with per-particle species, `Cartesian` or field-aligned `Pitch/Energy` initial conditions, and a **Batch Generator** for pitch/energy/phase/position sweeps), and duration.
- **Solver Tab**:
  - Choose pusher (`Boris`, `MB4`, `MB6`), stepping mode (`Fixed` with `Steps/gyro` or `Manual dt`, vs local-gyroperiod `Adaptive` with `Steps/gyro` and optional `dt min`/`dt max` bounds), and stopping criteria (`Max steps` and optional `Ek min` / `Ek max` energy cutoffs) across both Preset and Custom modes.
- **Boundary Conditions**:
  - `Open`, `Absorbing Box`, `Reflecting Box`, `Periodic Box`, `Absorbing Sphere`, and `Absorbing Shell` with 3D wireframe overlays and `ExitFate` reporting.
- **EM Field Tab**:
  - **Preset**: Choose from the built-in analytical fields.
  - **Analytical**: Syntax-highlighted expression editor with a sandboxed zero-`eval` bytecode VM and 4 templates (supporting `x, y, z, t, r, rho`, `pi, e, Re, c`, `+ - * / ^`, `sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, exp, log, log10, sqrt, abs, sign, step, hypot, min, max, clamp`).
  - **Load File**: Browse and load external `.vtk` (legacy `STRUCTURED_POINTS` / `RECTILINEAR_GRID`, ASCII or binary), `.vti` / `.vtr` (VTK XML `ImageData` / `RectilinearGrid`, ASCII/binary/appended, uncompressed or zlib-compressed — directly compatible with `WriteVTK.jl` and ParaView), or `.field`/`.txt` analytical expression files, with linear or Catmull-Rom cubic interpolation, **Save Sample .vtk**, an inline **Loaded Grid Info** inspector, a collapsible **Format Guide**, and one-click **Use Grid Bounds**.
- **Interactive 3D Viewport, Telemetry & Export**:
  - Drag to orbit, scroll to zoom, playback animation, coordinate triad, and field guides.
  - `ui_plot!` charts for `Energy(t)`, `|B|(t)`, and `X-Z Phase` (with zoom/pan and CSV export), plus a 2D **`Field Slice`** heatmap (`ui_heatmap!`) for $|B|$ and $|E|$ across `X-Y`, `X-Z`, and `Y-Z` planes.
  - **VTK Trajectory Export**: Export traced particle orbits (`All` or `Selected` ensemble trajectories, plus an optional Guiding Center companion file `*_gc.vtp` / `*_gc.vtk`) in ParaView-ready VTK PolyData `.vtp` (XML ASCII) or `.vtk` (Legacy binary) format in SI units (`s`, `m`, `m/s`, `eV`, `T`), via the **Display** tab or headless CLI.

## External Field Formats

- **`.field` / `.txt` script**: Assign `Bx`, `By`, `Bz` (at least one required) and optional `Ex`, `Ey`, `Ez` in SI units using local helper assignments, `(x, y, z, t, r, rho)`, and math functions.
- **`.vtk` legacy grid**: `ASCII` or `BINARY` `STRUCTURED_POINTS` or `RECTILINEAR_GRID` with `VECTORS B`/`E` or `SCALARS Bx/By/Bz` (`Ex/Ey/Ez`). Generate a sample `.vtk` file with `TestParticleGUI.write_sample_field(path)` or write custom arrays with `TestParticleGUI.write_vtk(path, xs, ys, zs, bx, by, bz; ex, ey, ez)`.
- **`.vti` / `.vtr` VTK XML grid**: `ImageData` (`.vti`) or `RectilinearGrid` (`.vtr`) in `ascii`, `binary`, or `appended` (`raw` or `base64`) format, uncompressed or `vtkZLibDataCompressor`-compressed, with `B`/`E` vector or `Bx/By/Bz` (`Ex/Ey/Ez`) `PointData` arrays (`Float32`/`Float64`).

## Running & Installing

### For Julia users (`Pkg.Apps`, Julia 1.12+)

Install the standalone `testparticle-gui` command via Julia's package manager (once registered, or directly from GitHub):

```julia
using Pkg
Pkg.Apps.add("TestParticleGUI")
# Or directly from the repository before registration:
Pkg.Apps.add(; url = "https://github.com/henry2004y/TestParticle.jl", subdir = "apps/TestParticleGUI")
```

With `~/.julia/bin` on your `PATH`, launch from any terminal:

```bash
testparticle-gui
```

Or run directly from a `TestParticle.jl` repository checkout:

```bash
julia --project=apps/TestParticleGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/TestParticleGUI apps/TestParticleGUI/run.jl
```

### For non-Julia users (Standalone Bundles)

Prebuilt native bundles (compiled with `JuliaC.jl --trim=safe`, no Julia installation required) are attached to `TestParticleGUI-v*` entries on [GitHub Releases](https://github.com/henry2004y/TestParticle.jl/releases):

- **Windows (`x86_64`)**: extract `testparticle-gui-windows-x86_64.zip` and double-click `TestParticleGUI.exe` (if SmartScreen prompts on first launch, choose **More info → Run anyway**; CLI flags also work via `bin\testparticle-gui.exe`).
- **macOS (`arm64`)**: open `testparticle-gui-macos-aarch64.dmg`, drag `TestParticleGUI.app` to **Applications**, and launch it. Because the release is currently unsigned/unnotarized, click **Open Anyway** in **System Settings → Privacy & Security** or run `xattr -cr /Applications/TestParticleGUI.app` (CLI path: `/Applications/TestParticleGUI.app/Contents/MacOS/testparticle-gui`). To install without browser quarantine prompts, download and copy via Terminal (replace `<TAG>` with a release tag such as `TestParticleGUI-v0.1.0`):

  ```bash
  curl -fLO https://github.com/henry2004y/TestParticle.jl/releases/download/<TAG>/testparticle-gui-macos-aarch64.dmg
  hdiutil attach testparticle-gui-macos-aarch64.dmg
  cp -R /Volumes/TestParticleGUI/TestParticleGUI.app /Applications/
  hdiutil detach /Volumes/TestParticleGUI
  ```

- **Linux (`x86_64`)**: install system SDL2 and FreeType (`sudo apt install libsdl2-2.0-0 libfreetype6`), extract `testparticle-gui-linux-x86_64.tar.gz`, and run `./TestParticleGUI` (run `./TestParticleGUI --install-desktop` to register an application menu entry and icon).

### Building a Standalone Bundle Locally

```bash
julia --startup-file=no --project=apps/TestParticleGUI/scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=apps/TestParticleGUI/scripts apps/TestParticleGUI/scripts/build_bundle.jl --archive
```

The bundle and archive are written to `apps/TestParticleGUI/build/dist/`.

### Optional CLI flags:

- `--scenario=1..4` (initial scenario)
- `--cpu` (software CPU rasterizer instead of OpenGL 3.3)
- `--light` (start in light theme)
- `--headless --frames=N` (headless smoke run)
- `--screenshot=out.png` (render a headless PNG screenshot and exit)
- `--export=out.vtp` (export initial scenario trajectories to `.vtp` or `.vtk` in SI units; runs headlessly when paired with `--headless`)
