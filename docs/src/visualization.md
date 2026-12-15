# [Visualization](@id visualization-guide)

`TestParticle.jl` provides both an interactive desktop GUI application (`TestParticleGUI`, built with [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/)) and programmatic plotting recipes for [Makie.jl](https://docs.makie.org/stable/) and [Plots.jl](https://docs.juliaplots.org/stable/).

## Interactive Desktop GUI (`TestParticleGUI`)

The standalone GUI project under `apps/TestParticleGUI/` lets you configure, integrate, and inspect single-particle orbits interactively with real-time 3D rendering, telemetry charts, and 2D field slices.

![Earth Dipole preset in TestParticleGUI](figures/gui_dipole.png)

![Custom scenario with Analytical EM field editor and 2D Field Slice heatmap](figures/gui_custom_field.png)

### Launching

From the `TestParticle.jl` repository root, instantiate the GUI environment once and launch the desktop window:

```bash
julia --project=apps/TestParticleGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/TestParticleGUI apps/TestParticleGUI/run.jl
```

#### Command-Line Options

| Flag | Description |
| :--- | :--- |
| `--scenario=1..4` | Initial preset (`1`: Earth Dipole, `2`: ExB Drift, `3`: Reconnection X-Line, `4`: Curvature Drift) |
| `--cpu` | Use the software CPU rasterizer instead of OpenGL 3.3 |
| `--light` | Start in the light UI theme |
| `--headless --frames=N` | Run `N` headless frames (defaults to `5` when `--headless` is set) and exit |
| `--screenshot=PATH` | Render a single headless PNG screenshot and exit |

### Building a Standalone Executable

`apps/TestParticleGUI/` depends solely on `Strata.jl` (with no `Core.eval`, `JLD2`, `SciMLBase`, or BLAS) and provides a `@main` entrypoint at `apps/TestParticleGUI/bin/main.jl`, enabling two ways to distribute a standalone executable that runs without Julia installed:

- **Prebuilt downloads**: Precompiled binaries for end users can be linked here from GitHub Releases once shipped.

#### Small Trimmed Binary (`JuliaC.jl` + `--trim=safe`)

Requires Julia `1.12+` with `JuliaC.jl` and a C compiler/linker (`gcc`/`clang` on Linux/macOS, MSVC/Clang on Windows), plus system/runtime `SDL2` and `FreeType2` libraries (`lib_source = "system"` avoids loading JLLs inside trimmed binaries):

```bash
# In an isolated build directory, set [Strata] lib_source = "system" in LocalPreferences.toml,
# develop ./apps/TestParticleGUI, and compile with --trim=safe via JuliaC.jl:
julia --project=/tmp/tpgui_build -e '
    using Pkg, JuliaC
    Pkg.develop(PackageSpec(path = abspath("apps/TestParticleGUI")))
    Pkg.instantiate()
'
```

Bundle the compiled binary together with `libjulia` runtime libraries, system `SDL2`/`FreeType2` shared libraries, and `assets/fonts/` (`DejaVuSans.ttf`, `DejaVuSansMono.ttf`).

#### Self-Contained Bundle (`PackageCompiler.create_app`)

If you prefer a single zero-system-dependency directory (larger download, bundling `SDL2_jll` and `FreeType2_jll` automatically):

```julia
using PackageCompiler
PackageCompiler.create_app("apps/TestParticleGUI", "build/TestParticleGUIApp")
```

### Setup Modes & Parameters

- **Preset**: Explore 4 built-in physical configurations (**Earth Dipole**, **ExB Drift**, **Reconnection X-Line**, **Curvature Drift**) with live parameter sliders, **Boris Solver** selection (`Boris`, `MB4`, `MB6`), and particle species (`Proton` / `Electron`).
- **Custom**: Switch via the header **Scenario** dropdown (`Custom`) or the **Setup** tab segmented toggle to control:
  - **Orbit Model**: `FullOrbit` or `Relativistic` (`TraceProblem{RelativisticOrbit}`).
  - **Boris Solver**: `Boris`, `MB4` (4th-order multistep Boris), or `MB6` (6th-order multistep Boris).
  - **Species**: `Proton`, `Electron`, `Positron`, or `Custom` (`q [C]` and `m [kg]`).
  - **Initial State**: `Cartesian` (`x0`, `y0`, `z0`, `vx0`, `vy0`, `vz0`) or field-aligned `Pitch/Energy` (`Ek [eV]`, `Pitch [deg]`, `Phase [deg]`).
  - **Integration**: Simulation `Time [s]`, `Steps/gyro`, and `Auto` live rerun vs. manual `Run`.
- **Boundary Conditions** (`TestParticle.AbstractBoundary`): Choose `Open`, `Absorbing Box`, `Reflecting Box`, `Periodic Box`, `Absorbing Sphere`, or `Absorbing Shell`, with optional 3D boundary wireframes (`Show Boundary`) and live `ExitFate` reporting in the status bar (`Active`, `Absorbed (Inner)`, `Absorbed (Outer)`, `Outside Domain`).

### EM Field Tab (`Preset`, `Analytical`, `Load File`)

In the **EM Field** sidebar tab, you can supply the electromagnetic field from three sources:

- **Preset**: Reuse any of the 4 built-in scenario EM fields inside `Custom` mode.
- **Analytical**: Edit math expressions assigning `Bx`, `By`, `Bz` (and optional `Ex`, `Ey`, `Ez`) in SI units using coordinates `(x, y, z, t, r, rho)`, constants (`pi`, `e`, `Re`, `c`), local helper assignments, and standard math functions (`sin`, `cos`, `tanh`, `exp`, `log`, `sqrt`, `atan`, `hypot`, `clamp`, `step`, etc.) evaluated by a trim-safe bytecode VM—starting from 4 templates (`Uniform ExB`, `Grad-B`, `Time Wave`, `Mag Bottle`). Switching to **Analytical** or clicking **Compile & Run** automatically switches the active scenario to `Custom` and resets stale preset-synced initial conditions to laboratory defaults (unless already edited in `Custom`).
- **Load File**: Browse or enter a path to a legacy `.vtk` grid (`STRUCTURED_POINTS` or `RECTILINEAR_GRID`, ASCII or binary), a VTK XML `.vti` (`ImageData`) or `.vtr` (`RectilinearGrid`) file (`ascii`, `binary`, or `appended` with `raw` or `base64` encoding, uncompressed or `vtkZLibDataCompressor`-compressed — directly compatible with `WriteVTK.jl` and ParaView), or a `.field`/`.txt` expression script, interpolated with `Linear` or Catmull-Rom `Cubic` order. Activating a file switches the scenario to `Custom`, centers out-of-bounds initial positions inside the grid domain (unless user-edited), and exposes a **Use Grid Bounds** button to fit an `Absorbing Box` to the grid extrema.
  - **VTK schema & helper**: `PointData` accepts 3-component `B`/`E` vectors or `Bx`/`By`/`Bz` (`Ex`/`Ey`/`Ez`) scalar arrays (`Float32` or `Float64`). Call `TestParticleGUI.write_sample_field(path)` or `TestParticleGUI.write_vtk(path, xs, ys, zs, bx, by, bz; ex, ey, ez)` to generate standard binary `.vtk` grids.

### 3D Viewport, Playback & Telemetry

- **3D Viewport**: Drag to rotate, scroll to zoom, click **Reset View**, toggle **Full Orbit**, **Guiding Center**, and **Field Guides**, or scrub/animate the orbit with **Play**, **Full**, and **Progress** in the **Display** tab (alongside solve time, sample count, FPS, `|dE/E0|` energy error when invariant is defined, gyroperiod `T_gyro`, and `ExitFate`).
- **Telemetry & Field Slice**: Inspect interactive plots for `Energy(t)`, `|B|(t)`, and `X-Z Phase` (supporting zoom, pan, **Reset Zoom**, and right-click **Export CSV**), or switch to **`Field Slice`** to view a 2D heatmap of `|B|` or `|E|` across `X-Y`, `X-Z`, and `Y-Z` planes at any slice fraction.

## Plotting Recipes (Makie & Plots.jl)

`TestParticle.jl` wraps types of `AbstractODESolution` from DifferentialEquations.jl. The plotting recipes for Plots.jl and Makie.jl work automatically for the particle tracing solutions.

Before using the plot recipes of `TestParticle.jl`, you need to import a `Makie` backend via `using GLMakie` or `using CairoMakie`, depending on your choice of backend. All interactive/3D plot recipes depend on `Makie.jl`.

### Convention

By convention, we use integers to represent the 7 dimensions in the input argument `idxs` for all plotting methods:

| Component | Meaning |
|:----------|:--------|
| `0`       | time    |
| `1`       | `x`     |
| `2`       | `y`     |
| `3`       | `z`     |
| `4`       | `vx`    |
| `5`       | `vy`    |
| `6`       | `vz`    |

### Basic recipe

The simplest usage is directly calling the `plot` or `lines` function provided by `Makie`. For example,

```julia
plot(sol, idxs = (1, 2, 3))
```

The keyword argument `idxs` selects the variables to be plotted; if not specified, it plots the time series of `x`, `y`, `z`, `vx`, `vy`, `vz`. Please refer to [Choose Variables](https://docs.sciml.ai/DiffEqDocs/stable/basics/plot/#plot_vars) for details.

If you want to plot a function of time, position or velocity, you can first define the function. For example,

```julia
Eₖ(t, vx, vy, vz) = (t, Electron.m * (vx^2 + vy^2 + vz^2) / 2)
lines(sol, idxs = (Eₖ, 0, 4, 5, 6))
```

will plot the kinetic energy as a function of time.

You can choose the plotting time span via the keyword argument `tspan`. For example,

```julia
lines(sol, tspan = (0, 1))
```

The plots can be customized further:

```julia
f = Figure(size = (1200, 800), fontsize = 18)
ax = Axis3(
    f[1, 1],
    title = "Particle trajectory",
    xlabel = "X",
    ylabel = "Y",
    zlabel = "Z",
)

plot!(sol, idxs = (1, 2, 3))
```

Multiple particle trajectories saved as `EnsembleSolution` are also supported by the Makie recipe.

### Advanced recipe

!!! note
    We currently rely on the Makie recipe implemented in DiffEqBase.jl. This recipe depends on an experimental API introduced in [Makie v0.20](https://blog.makie.org/blogposts/v0.20/), which may be unstable and contains [bugs](https://github.com/MakieOrg/Makie.jl/issues/3623). Once it becomes more stabilized with bug fixes, we will recover the interactive widgets support, e.g. `orbit` and `monitor`.

#### `orbit`

![](figures/orbit_example.png)

The slider can control the time span, and the maximum of time span will be displayed on the right of the slider.

The `reset` button can reset the scale of lines when the axis limits change. When you drag the slider, clicking the `reset` button will reset the axis limits to fit the data.

#### `monitor`

```@raw html
<video width="75%" height="auto" controls loop>
<source src="https://raw.githubusercontent.com/TCLiuu/TestParticleResource/master/videos/monitor.mp4?raw=true" type="video/mp4">
</video>
```

![](figures/monitor_example.png)

After the first click of the `run` button, the evolution of the orbit will be displayed from the beginning. For subsequent clicks, it will start from the time set by the time slider. The functionality of the `reset` button is the same as above.

The time slider controls the time span. The speed slider controls the speed of the animation.
