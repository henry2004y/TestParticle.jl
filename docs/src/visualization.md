# [Visualization](@id visualization-guide)

`TestParticle.jl` offers two visualization workflows: the interactive desktop GUI (`TestParticleGUI`, built with [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/)) and programmatic plotting in Julia with [Makie.jl](https://docs.makie.org/stable/) or [Plots.jl](https://docs.juliaplots.org/stable/) using the standard [SciML plotting recipes](https://docs.sciml.ai/DiffEqDocs/stable/basics/plot/).

## Interactive Desktop GUI (`TestParticleGUI`)

The standalone GUI project under `apps/TestParticleGUI/` lets you configure, integrate, and inspect single- and multi-particle orbits interactively with real-time 3D rendering, telemetry charts, and 2D field slices.

![Earth Dipole preset in TestParticleGUI](figures/gui_dipole.png)

![Custom scenario with Analytical EM field editor and 2D Field Slice heatmap](figures/gui_custom_field.png)

### Prebuilt Standalone Apps (No Julia Required)

Download the latest prebuilt archive directly from the rolling `TestParticleGUI-latest` release, or browse [all versioned `TestParticleGUI-v*` releases](https://github.com/henry2004y/TestParticle.jl/releases?q=TestParticleGUI-v&expanded=true):

- **macOS (`arm64`)**: download [testparticle-gui-macos-aarch64.dmg](https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-macos-aarch64.dmg), drag `TestParticleGUI.app` to **Applications**, and launch it. Because the release is currently unsigned/unnotarized, macOS Gatekeeper will prompt on first launch — bypass it via **System Settings → Privacy & Security → Open Anyway**, or run `xattr -cr /Applications/TestParticleGUI.app` in Terminal (CLI flags work via `/Applications/TestParticleGUI.app/Contents/MacOS/testparticle-gui`). To install without browser quarantine prompts, download and copy via Terminal:

  ```bash
  curl -fLO https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-macos-aarch64.dmg
  hdiutil attach testparticle-gui-macos-aarch64.dmg
  cp -R /Volumes/TestParticleGUI/TestParticleGUI.app /Applications/
  hdiutil detach /Volumes/TestParticleGUI
  ```

- **Windows (`x86_64`)**: download and extract the entire [testparticle-gui-windows-x86_64.zip](https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-windows-x86_64.zip) archive and double-click `TestParticleGUI.exe` (if SmartScreen prompts, choose **More info → Run anyway**; CLI flags also work via `bin\testparticle-gui.exe`).
- **Linux (`x86_64`)**: install system SDL2 (`sudo apt install libsdl2-2.0-0`; fonts are pre-baked with no runtime FreeType dependency), download and extract [testparticle-gui-linux-x86_64.tar.gz](https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-linux-x86_64.tar.gz), and run `./TestParticleGUI` (run `./TestParticleGUI --install-desktop` to add a desktop menu entry and icon).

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

## Programmatic Plotting (Makie.jl & Plots.jl)

`TestParticle.jl` does not define its own plotting recipes. Both SciML ODE solvers (`OrdinaryDiffEq.jl` / `OrdinaryDiffEqVerner.jl`) and native solvers (`BorisPushers.jl`, `AdaptiveHybrid`) return standard `SciMLBase.ODESolution` and `EnsembleSolution` objects, so the plotting recipes implemented in `SciMLBase.jl` (via its Makie extension and `RecipesBase`) work out of the box.

Choose a plotting backend to suit your workflow:

| Backend | Package | Best for |
| :--- | :--- | :--- |
| Interactive 3D | `GLMakie` | Local exploratory windows with pan/zoom/rotate |
| Static / publication | `CairoMakie` | PNG, SVG, and PDF output (used in the documentation examples) |
| Browser / notebook | `WGLMakie` | Interactive WebGL plots in notebooks and web pages |
| `Plots.jl` | `Plots` | Existing `Plots.jl` workflows using the same SciML recipe keywords |

For interactive sliders, playback controls, 2D field slices, and VTK/ParaView export, use [`TestParticleGUI`](#interactive-desktop-gui-testparticlegui) above rather than custom Makie widget recipes.

### State Index Convention (`idxs`)

Use integer indices in `idxs` to select time and phase-space components across all tracing models:

| Component | `FullOrbit` | `RelativisticOrbit` | `Canonical` / `RelativisticCanonical` | `GuidingCenter` / `RelativisticGuidingCenter` |
| :--- | :--- | :--- | :--- | :--- |
| `0` | `t` | `t` | `t` | `t` |
| `1, 2, 3` | `x, y, z` | `x, y, z` | `x, y, z` | `X, Y, Z` |
| `4, 5, 6` | `vx, vy, vz` | `γvx, γvy, γvz` | `px, py, pz` | — |
| `4, 5` | — | — | — | `v∥, μ` / `γv∥, μ` |

### Plotting Single Trajectories (Makie.jl)

Load a Makie backend and pass the solution directly to any point-based Makie plot function (`plot`, `lines`, `scatter`, `scatterlines`):

```julia
using GLMakie # or CairoMakie

# 3D spatial orbit
lines(sol; idxs = (1, 2, 3))

# 2D projection over a time sub-interval
lines(sol; idxs = (1, 2), tspan = (0.0, 5.0))

# All state components vs. time (when idxs is omitted)
plot(sol)
```

For full control over axes, labels, and styling, create a `Figure` and axis first and call the mutating form (`lines!`, `plot!`, etc.):

```julia
f = Figure(size = (1200, 800), fontsize = 18)
ax = Axis3(
    f[1, 1];
    title = "Particle trajectory",
    xlabel = "x [m]",
    ylabel = "y [m]",
    zlabel = "z [m]",
    aspect = :data,
)

lines!(ax, sol; idxs = (1, 2, 3))
f
```

Useful SciML Makie recipe keywords include:

- `idxs`: integer, tuple of indices, or `(f, idx1, ...)` transformation tuple.
- `tspan = (t1, t2)`: restrict the plotted time range.
- `denseplot = false`: plot the saved solver steps directly instead of interpolating (`BorisPushers` solutions use linear interpolation, whereas SciML ODE solvers use high-order dense output when `dense = true`).
- `plotdensity` / `plotat`: control the number or exact locations of dense sample points.

You can transform components on the fly by passing a function as the first element of `idxs` (it receives the selected components and returns a tuple of coordinates to plot). For example, to plot non-relativistic kinetic energy against time:

```julia
Eₖ(t, vx, vy, vz) = (t, Electron.m * (vx^2 + vy^2 + vz^2) / 2)
lines(sol; idxs = (Eₖ, 0, 4, 5, 6))
```

### Derived Diagnostics and Rescaled Coordinates

For physics quantities that depend on the tracing model, particle species, or electromagnetic fields, pair `TestParticle.jl`'s solution helpers directly with Makie or `Plots.jl`:

- `TestParticle.get_energy(sol)`: kinetic energy per unit charge [eV for `|q| = e`], automatically dispatching on `FullOrbit`, `RelativisticOrbit`, `GuidingCenter`, and `RelativisticGuidingCenter`.
- `get_fields(sol)` and `get_work_rates(sol)`: electric/magnetic fields and work-rate terms along the saved states.
- `TestParticle.get_gc(u, param)`: guiding-center position for a full-orbit state `u`.
- Rescaled coordinates: evaluate `sol(ts; idxs = 1) ./ TestParticle.Rₑ` (or `sol[1, :] ./ TestParticle.Rₑ`) when normalizing positions by planetary radii, gyroradii, or other length scales.

```julia
Ek = TestParticle.get_energy(sol)

f = Figure(; fontsize = 18)
ax = Axis(f[1, 1]; xlabel = "t [s]", ylabel = "Energy [eV]")
lines!(ax, sol.t, Ek)
f
```

### Ensemble Solutions

`EnsembleSolution` objects returned by `solve` with `EnsembleSerial`, `EnsembleThreads`, `EnsembleDistributed`, or `EnsembleSplitThreads` are also supported directly by the SciML recipe. Use `trajectories` to select a subset:

```julia
lines(sols; idxs = (1, 2, 3), trajectories = 1:10)
```

When you need per-trajectory colors, labels, or rescaled coordinates, iterate over `sols.u`:

```julia
f = Figure(; fontsize = 18)
ax = Axis3(f[1, 1]; xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]", aspect = :data)
for (i, s) in enumerate(sols.u)
    lines!(ax, s; idxs = (1, 2, 3), label = "Particle $i")
end
axislegend(ax)
f
```

Note that GPU kernel solves with `raw_output = true` return a `NamedTuple` of raw arrays rather than `ODESolution` objects; slice those arrays directly when passing them to `lines!` or `plot!`.

### Plotting with Plots.jl

`Plots.jl` uses the same SciML recipe keywords (`idxs`, `tspan`, `denseplot`, `plotdensity`, `trajectories`):

```julia
using Plots

plot(sol; idxs = (1, 2, 3), xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]")
plot(sols; idxs = (1, 2, 3), trajectories = 1:10)
```

See the [SciML Plotting documentation](https://docs.sciml.ai/DiffEqDocs/stable/basics/plot/) for the full list of recipe options, including `EnsembleSummary` plots.
