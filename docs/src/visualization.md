# [Visualization](@id visualization-guide)

`TestParticle.jl` provides both an interactive desktop GUI application (`TestParticleGUI`, built with [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/)) and programmatic plotting recipes for [Makie.jl](https://docs.makie.org/stable/) and [Plots.jl](https://docs.juliaplots.org/stable/).

## Interactive Desktop GUI (`TestParticleGUI`)

The standalone GUI project under `apps/TestParticleGUI/` lets you configure, integrate, and inspect single- and multi-particle orbits interactively with real-time 3D rendering, telemetry charts, and 2D field slices.

![Earth Dipole preset in TestParticleGUI](figures/gui_dipole.png)

![Custom scenario with Analytical EM field editor and 2D Field Slice heatmap](figures/gui_custom_field.png)

### Prebuilt Standalone Apps (No Julia Required)

Download the archive for your platform from the latest `TestParticleGUI-v*` entry on [GitHub Releases](https://github.com/henry2004y/TestParticle.jl/releases):

- **macOS (`arm64`)**: open `testparticle-gui-macos-aarch64.dmg`, drag `TestParticleGUI.app` to **Applications**, and launch it. Because the release is currently unsigned/unnotarized, macOS Gatekeeper will prompt on first launch — bypass it via **System Settings → Privacy & Security → Open Anyway**, or run `xattr -cr /Applications/TestParticleGUI.app` in Terminal (CLI flags work via `/Applications/TestParticleGUI.app/Contents/MacOS/testparticle-gui`). To install without browser quarantine prompts, download and copy via Terminal (replace `<TAG>` with the desired `TestParticleGUI-v*` release tag):

  ```bash
  curl -fLO https://github.com/henry2004y/TestParticle.jl/releases/download/<TAG>/testparticle-gui-macos-aarch64.dmg
  hdiutil attach testparticle-gui-macos-aarch64.dmg
  cp -R /Volumes/TestParticleGUI/TestParticleGUI.app /Applications/
  hdiutil detach /Volumes/TestParticleGUI
  ```

- **Windows (`x86_64`)**: extract the entire `testparticle-gui-windows-x86_64.zip` archive and double-click `TestParticleGUI.exe` (if SmartScreen prompts, choose **More info → Run anyway**; CLI flags also work via `bin\testparticle-gui.exe`).
- **Linux (`x86_64`)**: install system SDL2 (`sudo apt install libsdl2-2.0-0`; fonts are pre-baked with no runtime FreeType dependency), extract `testparticle-gui-linux-x86_64.tar.gz`, and run `./TestParticleGUI` (run `./TestParticleGUI --install-desktop` to add a desktop menu entry and icon).

### Installing & Launching (Julia 1.12+)

Install as a `Pkg.Apps` command from the General registry:

```julia
using Pkg
Pkg.Apps.add("TestParticleGUI")
# Or install the latest development version from GitHub:
Pkg.Apps.add(; url = "https://github.com/henry2004y/TestParticle.jl", subdir = "apps/TestParticleGUI")
```

With `~/.julia/bin` on your `PATH`, launch from any terminal:

```bash
testparticle-gui
```

Or run directly from a `TestParticle.jl` checkout:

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
| `--theme=dark\|light\|starship\|high-contrast` | Start with the specified UI theme preset |
| `--density=compact\|standard\|comfortable` | Start with the specified UI layout density |
| `--headless --frames=N` | Run `N` headless frames (defaults to `5` when `--headless` is set) and exit |
| `--screenshot=PATH` | Render a single headless PNG screenshot and exit |
| `--export=PATH` | Export initial scenario trajectories to `.vtp` or `.vtk` in SI units (runs headlessly with `--headless`) |
| `--mcp` | Start with the local MCP Agent Bridge enabled on `127.0.0.1:47321` |
| `--mcp-port=N` | Start with the local MCP Agent Bridge on port `N` (`0` for an ephemeral port) |
| `--mcp-no-auth` | Disable Bearer token verification on localhost `/mcp` |
| `--mcp-stdio` | Run the auto-discovering MCP stdio bridge (attaches live to an open GUI window or runs headlessly) |

### Building a Standalone Bundle Locally

`apps/TestParticleGUI/` depends only on `Strata.jl`, `Inflate.jl`, and zero-dependency `BorisPushersCore.jl` (zero runtime `eval` or SciML dependencies) and defines a package-level `@main` entrypoint in `apps/TestParticleGUI/src/TestParticleGUI.jl`, so it compiles with `JuliaC.jl --trim=safe` into a standalone native bundle:

```bash
julia --startup-file=no --project=apps/TestParticleGUI/scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=apps/TestParticleGUI/scripts apps/TestParticleGUI/scripts/build_bundle.jl --archive
```

The bundle and archive are written to `apps/TestParticleGUI/build/dist/` (`.zip` with top-level `TestParticleGUI.exe` on Windows, `.dmg` containing `TestParticleGUI.app` on macOS, and `.tar.gz` with top-level `./TestParticleGUI` on Linux). The build script compiles in an isolated `lib_source = "system"` stage, bundles the Julia runtime libraries, a pre-baked SDF font atlas (`Strata.bake_atlas`, no runtime FreeType dependency), and `SDL2` on Windows/macOS (Linux uses system `libsdl2-2.0-0`), and runs isolated headless and screenshot smoke tests automatically.

### Key Capabilities

- **Presets, Custom Setup & Solver**: Explore 4 built-in scenarios (**Earth Dipole**, **ExB Drift**, **Reconnection X-Line**, **Curvature Drift**) with live sliders, or switch to **Custom** mode for multi-particle tracing (per-particle species, Cartesian or `Pitch/Energy` initial conditions, and a **Batch Generator** for parameter sweeps), `FullOrbit`/`Relativistic` dynamics, and 3D boundary conditions (`Open`, `Absorbing`/`Reflecting`/`Periodic Box`, `Absorbing Sphere`/`Shell`) with live `ExitFate` reporting. A dedicated **Solver** tab configures `Boris`/`MB4`/`MB6`/`Vay`/`HigueraCary` pushers, `Fixed` vs local-gyroperiod `Adaptive` stepping, `Max steps`, and optional `Ek min`/`Ek max` energy cutoffs.
- **EM Fields**: Choose a preset field, write analytical SI expressions (`Bx`, `By`, `Bz`, optional `E`) evaluated by a trim-safe bytecode VM, or load external `.vtk` (legacy ASCII/binary), `.vti`/`.vtr` (VTK XML, including zlib-compressed `WriteVTK.jl`/ParaView outputs), or `.field`/`.txt` files with `Linear` or `Cubic` interpolation (`TestParticleGUI.write_vtk` and `TestParticleGUI.write_sample_field` helpers included).
- **3D Viewport, Telemetry & Export**: Interactive 3D orbit and guiding-center rendering with playback controls, switchable UI themes and layout density, zoomable `Energy(t)`, `|B|(t)`, and `X-Z Phase` plots (with CSV export), a 2D `Field Slice` heatmap of `|B|` or `|E|` across `X-Y`, `X-Z`, and `Y-Z` planes, a grouped virtual `Ensemble` table (`RichTable`) with `ExitFate` badges and inline Focus/Enable actions, and ParaView-ready VTK PolyData trajectory export (`.vtp` XML ASCII or `.vtk` legacy binary, with optional guiding-center companion files `*_gc.vtp`/`*_gc.vtk`).
- See [apps/TestParticleGUI/README.md](https://github.com/henry2004y/TestParticle.jl/blob/master/apps/TestParticleGUI/README.md) for detailed external field format specifications and the full MCP tool reference.

### Connecting AI Agents (MCP)

`TestParticleGUI` includes a built-in **Model Context Protocol (MCP)** server (`127.0.0.1:47321`) so AI agents such as **Gemini Antigravity** and **Gemini CLI** can set up simulations, analyze trajectories, capture screenshots, and export `.vtp`/`.vtk`/`.csv`/`.png` outputs directly inside a live GUI window:

1. Click **`Agent: Off`** in the top-right header bar and toggle **Enable Local Agent Bridge (MCP)** on (fresh installs start off; once enabled, the preference is remembered across launches).
2. Connect using either:
   - **Streamable HTTP (Live Window):** Click **Copy Antigravity JSON** (paste into `mcp_config.json`, using `"serverUrl"` and the persisted `Authorization: Bearer` token) or **Copy Gemini CLI Cmd** (`gemini mcp add --transport http testparticle-gui http://127.0.0.1:47321/mcp -H "Authorization: Bearer <TOKEN>"`).
   - **Zero-Config Stdio Auto-Bridge (`--mcp-stdio`):** Configure your MCP client with command `testparticle-gui` (or `bin\testparticle-gui.exe` in standalone bundles) and argument `--mcp-stdio`. Each request attaches automatically to an open GUI window if the bridge is enabled, or runs headlessly in-process otherwise.

See [apps/TestParticleGUI/README.md](https://github.com/henry2004y/TestParticle.jl/blob/master/apps/TestParticleGUI/README.md#ai-agent-integration-mcp) for all JSON config variants, example prompts, troubleshooting, and the 11-tool reference.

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
