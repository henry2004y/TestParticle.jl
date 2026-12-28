# TestParticleGUI (Strata.jl App)

Standalone pure-Julia interactive desktop GUI for charged particle tracing, built on [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/) and zero-dependency `BorisPushersCore.jl` with zero runtime `eval` or SciML dependencies so the core app is `juliac --trim=safe` friendly.

## Features

- **Preset & Custom Setup modes**:
  - **Preset**: 4 ready-to-explore scenarios (**Earth Dipole**, **ExB Drift**, **Reconnection X-Line**, **Curvature Drift**) with live parameter sliders.
  - **Custom Setup**: Full control over orbit model (`FullOrbit` / `Relativistic`), multiple particles (editable list with per-particle species, `Cartesian` or field-aligned `Pitch/Energy` initial conditions, and a **Batch Generator** for pitch/energy/phase/position sweeps), and duration.
- **Solver Tab**:
  - Choose pusher (`Boris`, `MB4`, `MB6`, and relativistic `Vay`, `HigueraCary`), stepping mode (`Fixed` with `Steps/gyro` or `Manual dt`, vs local-gyroperiod `Adaptive` with `Steps/gyro` and optional `dt min`/`dt max` bounds), and stopping criteria (`Max steps` and optional `Ek min` / `Ek max` energy cutoffs) across both Preset and Custom modes.
- **Boundary Conditions**:
  - `Open`, `Absorbing Box`, `Reflecting Box`, `Periodic Box`, `Absorbing Sphere`, and `Absorbing Shell` with 3D wireframe overlays and `ExitFate` reporting.
- **EM Field Tab**:
  - **Preset**: Choose from the built-in analytical fields.
  - **Analytical**: Syntax-highlighted expression editor with a sandboxed zero-`eval` bytecode VM and 4 templates (supporting `x, y, z, t, r, rho`, `pi, e, Re, c`, `+ - * / ^`, `sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, exp, log, log10, sqrt, abs, sign, step, hypot, min, max, clamp`).
  - **Load File**: Browse and load external `.vtk` (legacy `STRUCTURED_POINTS` / `RECTILINEAR_GRID`, ASCII or binary), `.vti` / `.vtr` (VTK XML `ImageData` / `RectilinearGrid`, ASCII/binary/appended, uncompressed or zlib-compressed — directly compatible with `WriteVTK.jl` and ParaView), or `.field`/`.txt` analytical expression files, with linear or Catmull-Rom cubic interpolation, **Save Sample .vtk**, an inline **Loaded Grid Info** inspector, a collapsible **Format Guide**, and one-click **Use Grid Bounds**.
- **Interactive 3D Viewport, Telemetry & Export**:
  - Drag to orbit, scroll to zoom, playback animation, coordinate triad, and field guides.
  - `ui_plot!` charts for `Energy(t)`, `|B|(t)`, and `X-Z Phase` (with zoom/pan and CSV export), a 2D **`Field Slice`** heatmap (`ui_heatmap!`) for $|B|$ and $|E|$ across `X-Y`, `X-Z`, and `Y-Z` planes, and a grouped virtual **`Ensemble`** table (`RichTable`) with pinned particle column, `ExitFate` badges, progress bars, and inline Focus/Enable actions.
  - **VTK Trajectory Export**: Export traced particle orbits (`All` or `Selected` ensemble trajectories, plus an optional Guiding Center companion file `*_gc.vtp` / `*_gc.vtk`) in ParaView-ready VTK PolyData `.vtp` (XML ASCII) or `.vtk` (Legacy binary) format in SI units (`s`, `m`, `m/s`, `eV`, `T`), via the **Display** tab or headless CLI.

## External Field Formats

- **`.field` / `.txt` script**: Assign `Bx`, `By`, `Bz` (at least one required) and optional `Ex`, `Ey`, `Ez` in SI units using local helper assignments, `(x, y, z, t, r, rho)`, and math functions.
- **`.vtk` legacy grid**: `ASCII` or `BINARY` `STRUCTURED_POINTS` or `RECTILINEAR_GRID` with `VECTORS B`/`E` or `SCALARS Bx/By/Bz` (`Ex/Ey/Ez`). Generate a sample `.vtk` file with `TestParticleGUI.write_sample_field(path)` or write custom arrays with `TestParticleGUI.write_vtk(path, xs, ys, zs, bx, by, bz; ex, ey, ez)`.
- **`.vti` / `.vtr` VTK XML grid**: `ImageData` (`.vti`) or `RectilinearGrid` (`.vtr`) in `ascii`, `binary`, or `appended` (`raw` or `base64`) format, uncompressed or `vtkZLibDataCompressor`-compressed, with `B`/`E` vector or `Bx/By/Bz` (`Ex/Ey/Ez`) `PointData` arrays (`Float32`/`Float64`).

## Running & Installing

### For Julia users (`Pkg.Apps`, Julia 1.12+)

Install the standalone `testparticle-gui` command via Julia's package manager:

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

Or run directly from a `TestParticle.jl` repository checkout:

```bash
julia --project=apps/TestParticleGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/TestParticleGUI apps/TestParticleGUI/run.jl
```

### For non-Julia users (Standalone Bundles)

Prebuilt native bundles (compiled with `JuliaC.jl --trim=safe`, no Julia installation required) are published directly under the rolling `TestParticleGUI-latest` release; browse [all versioned `TestParticleGUI-v*` releases](https://github.com/henry2004y/TestParticle.jl/releases?q=TestParticleGUI-v&expanded=true) for release notes and older builds:

- **Windows (`x86_64`)**: download and extract [testparticle-gui-windows-x86_64.zip](https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-windows-x86_64.zip) and double-click `TestParticleGUI.exe` (if SmartScreen prompts on first launch, choose **More info → Run anyway**; CLI flags also work via `bin\testparticle-gui.exe`).
- **macOS (`arm64`)**: download [testparticle-gui-macos-aarch64.dmg](https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-macos-aarch64.dmg), drag `TestParticleGUI.app` to **Applications**, and launch it. Because the release is currently unsigned/unnotarized, click **Open Anyway** in **System Settings → Privacy & Security** or run `xattr -cr /Applications/TestParticleGUI.app` (CLI path: `/Applications/TestParticleGUI.app/Contents/MacOS/testparticle-gui`). To install without browser quarantine prompts, download and copy via Terminal:

  ```bash
  curl -fLO https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-macos-aarch64.dmg
  hdiutil attach testparticle-gui-macos-aarch64.dmg
  cp -R /Volumes/TestParticleGUI/TestParticleGUI.app /Applications/
  hdiutil detach /Volumes/TestParticleGUI
  ```

- **Linux (`x86_64`)**: install system SDL2 (`sudo apt install libsdl2-2.0-0`; fonts are pre-baked via `Strata.bake_atlas` with no runtime FreeType dependency), download and extract [testparticle-gui-linux-x86_64.tar.gz](https://github.com/henry2004y/TestParticle.jl/releases/download/TestParticleGUI-latest/testparticle-gui-linux-x86_64.tar.gz), and run `./TestParticleGUI` (run `./TestParticleGUI --install-desktop` to register an application menu entry and icon).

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
- `--theme=dark|light|starship|high-contrast` (initial theme preset)
- `--density=compact|standard|comfortable` (initial UI layout density)
- `--headless --frames=N` (headless smoke run)
- `--screenshot=out.png` (render a headless PNG screenshot and exit)
- `--export=out.vtp` (export initial scenario trajectories to `.vtp` or `.vtk` in SI units; runs headlessly when paired with `--headless`)
- `--mcp` (start with the local MCP Agent Bridge enabled on `127.0.0.1:47321`)
- `--mcp-port=N` (start with the local MCP Agent Bridge on port `N`, or `0` for an ephemeral port)
- `--mcp-no-auth` (disable Bearer token check on localhost `/mcp`)
- `--mcp-stdio` (run an auto-discovering MCP stdio bridge that attaches to a running GUI window or runs headlessly if none is open)

## AI Agent Integration (MCP)

`TestParticleGUI` includes a built-in **Model Context Protocol (MCP)** server so you can connect **Gemini Antigravity**, **Gemini CLI**, or any MCP-compatible AI agent to co-work inside the live desktop app—setting up fields and particle ensembles, analyzing SI-unit physics diagnostics, capturing live screenshots, and exporting `.vtp`/`.vtk`/`.csv`/`.png` outputs.

### Quick Start

1. Launch `TestParticleGUI`.
2. Click **`Agent: Off`** in the top-right header bar to open the **Connect AI Agent (MCP)** dialog.
3. Toggle **Enable Local Agent Bridge (MCP)** on.
   - Fresh installs start **Off**; once enabled, your preference is saved in `~/.testparticle-gui/agent_config.json` (or `%USERPROFILE%\.testparticle-gui\agent_config.json` on Windows) and remembered across launches.
   - Use **Copy Gemini CLI Cmd**, **Copy Antigravity JSON**, or **Copy URL** inside the modal to configure your agent in one click.

---

### Option A: Live Window Connection (Streamable HTTP)

Best when you keep the `TestParticleGUI` window open side-by-side with your agent. Everything the agent changes appears immediately in the 3D viewport and charts, and you can revert any agent change at any time with **Undo Last Agent Edit** in the modal.

- **Default endpoint:** `http://127.0.0.1:47321/mcp` (or `--mcp-port=N` to choose a custom port)
- **Authentication:** `Authorization: Bearer <TOKEN>` persisted in `~/.testparticle-gui/agent_token` (or `%USERPROFILE%\.testparticle-gui\agent_token`), so you only configure your agent once.

#### Gemini Antigravity

1. Enable **Local Agent Bridge (MCP)** in `TestParticleGUI` and click **Copy Antigravity JSON**.
2. Open your Antigravity MCP configuration (`mcp_config.json`, via the MCP Servers panel → *Manage MCP Servers* → *View raw config*) and paste the snippet:

```json
{
  "mcpServers": {
    "testparticle-gui": {
      "serverUrl": "http://127.0.0.1:47321/mcp",
      "headers": {
        "Authorization": "Bearer <YOUR_TOKEN>"
      }
    }
  }
}
```

3. Refresh/reload MCP servers in Antigravity.

#### Gemini CLI

Either click **Copy Gemini CLI Cmd** in the `TestParticleGUI` modal and run it in your terminal:

```bash
gemini mcp add --transport http testparticle-gui http://127.0.0.1:47321/mcp -H "Authorization: Bearer <YOUR_TOKEN>"
```

Or add the entry manually to `~/.gemini/settings.json` (`%USERPROFILE%\.gemini\settings.json` on Windows):

```json
{
  "mcpServers": {
    "testparticle-gui": {
      "httpUrl": "http://127.0.0.1:47321/mcp",
      "headers": {
        "Authorization": "Bearer <YOUR_TOKEN>"
      }
    }
  }
}
```

#### Other MCP Clients (Claude Code, Cursor, Claude Desktop, VS Code Copilot)

Point any Streamable HTTP MCP client at `http://127.0.0.1:47321/mcp` with the `Authorization: Bearer <YOUR_TOKEN>` header (for example, `claude mcp add --transport http testparticle-gui http://127.0.0.1:47321/mcp --header "Authorization: Bearer <YOUR_TOKEN>"`), or use Option B (`--mcp-stdio`) below for zero-token setup.

---

### Option B: Zero-Config Stdio Auto-Bridge (`--mcp-stdio`)

If you prefer **no manual port or token management**, configure your MCP client to launch `testparticle-gui` with `--mcp-stdio`. On each request, the stdio bridge:

1. Checks `~/.testparticle-gui/agent.json` (`%USERPROFILE%\.testparticle-gui\agent.json` on Windows) for a running `TestParticleGUI` window with Agent Bridge enabled.
2. **If a GUI window is running:** forwards every command directly into your live window so you see updates in real time.
3. **If no GUI window is open:** transparently falls back to an in-process headless `TestParticleGUI` session so analysis, screenshots, and exports still work without a window.

Add one of the following snippets to Antigravity's `mcp_config.json` or Gemini CLI's `~/.gemini/settings.json`:

- **Installed via `Pkg.Apps`** (`~/.julia/bin/testparticle-gui` on `PATH`):

  ```json
  {
    "mcpServers": {
      "testparticle-gui": {
        "command": "testparticle-gui",
        "args": ["--mcp-stdio"]
      }
    }
  }
  ```

- **Standalone Bundle** (no Julia installation required; use your extracted path):

  ```json
  {
    "mcpServers": {
      "testparticle-gui": {
        "command": "C:\\path\\to\\testparticle-gui-windows-x86_64\\bin\\testparticle-gui.exe",
        "args": ["--mcp-stdio"]
      }
    }
  }
  ```

  *(On macOS, use `"/Applications/TestParticleGUI.app/Contents/MacOS/testparticle-gui"`; on Linux, use `"/path/to/testparticle-gui-linux-x86_64/bin/testparticle-gui"`.)*

- **From a `TestParticle.jl` Repository Checkout**:

  ```json
  {
    "mcpServers": {
      "testparticle-gui": {
        "command": "julia",
        "args": [
          "--startup-file=no",
          "--project=/path/to/TestParticle.jl/apps/TestParticleGUI",
          "/path/to/TestParticle.jl/apps/TestParticleGUI/run.jl",
          "--mcp-stdio"
        ]
      }
    }
  }
  ```

---

### Example Prompts to Try

- *"Inspect the current `TestParticleGUI` state, set up an axisymmetric magnetic bottle (`L = 2 m`, `B0 = 10 nT`), run a 6-particle proton pitch-angle sweep from 15° to 85° at `1 eV`, summarize which pitch angles mirror vs. escape, and capture a screenshot."*
- *"Switch to Custom mode with `Bz = 1e-8 * (1 + 0.2 * y)` and `Ex = 1e-9`, compare Boris vs. MB4 energy conservation at 20 steps/gyro, and export the trajectories to `bottle.vtp` with guiding centers."*
- *"Load `sample_field.vtk` with cubic interpolation, enable grid bounds, switch telemetry to the X-Z `Field Slice` of `|B|`, and save a PNG screenshot."*

---

### Available MCP Tools

| Tool | Category | Purpose & Key Arguments |
| :--- | :--- | :--- |
| `get_state` | Inspect | Full JSON snapshot of setup mode, preset/custom particles, solver, boundaries, active EM field, display/camera, and diagnostics. |
| `analyze_trajectories` | Analyze | Per-particle SI-unit stats (`exit_fate`, `steps_taken`, `t_gyro_s`, `rel_energy_err`, `energy_ev`, `bmag_T`, `position_m`, `speed_m_s`, initial/final `pitch_deg`) plus optional `include_samples`, `max_points`, `particle_id`. |
| `eval_field` | Analyze | Evaluate active `(E, B, \|E\|, \|B\|)` in SI units (`V/m`, `T`) at 1–256 `points` (`[x, y, z]` or `[x, y, z, t]`). |
| `set_preset` | Setup | Switch to `Earth Dipole`, `ExB Drift`, `Reconnection X-Line`, or `Curvature Drift`; set `species`, `p1..p4`, or named aliases (`ek_mev`, `pitch_deg`, `l_shell`, `t_end`, etc.). |
| `set_field` | Setup | Set EM field `source` to `preset`, `analytical` (`code` / `template` evaluated in the zero-`eval` bytecode VM; returns compiler errors on failure), or `file` (`.vtk`, `.vti`, `.vtr`, `.field` with `interp_order` and `use_grid_bounds`). |
| `set_particles` | Setup | Set Custom mode `relativistic`, `t_end`, and either an explicit `particles` array (up to 32) or a `batch` sweep (`param`: `pitch\|energy\|phase\|x\|y\|z`, `count`, `min`, `max`, `log_scale`). |
| `set_solver` | Setup | Configure `pusher` (`Boris`, `MB4`, `MB6`, `Vay`, `HigueraCary`), `step_mode` (`Fixed`, `Adaptive`), `steps_per_gyro`, `manual_dt`, `dt_min`/`dt_max`, `max_steps`, and `ek_min_ev`/`ek_max_ev` cutoffs. |
| `set_boundary` | Setup | Configure `kind` (`Open`, `Absorbing Box`, `Reflecting Box`, `Periodic Box`, `Absorbing Sphere`, `Absorbing Shell`), `lo`, `hi`, `r_min`, `r_max`, `show_wireframe`. |
| `set_view` | View | Set `camera` (`az`, `el`, `zoom` or `reset_camera`), `plot_mode`, `plot_scope`, `slice_plane`, `slice_qty`, `slice_frac`, `show_full`, `show_gc`, `show_guides`, `color_mode`, `theme`, `density`, `play_frac`, `sidebar_tab`. |
| `capture_screenshot` | Output | Render the live 3D viewport + telemetry panel to PNG (`width`, `height`, optional `path` on disk, and/or inline `image/png` with `return_image = true`). |
| `export_outputs` | Output | Write `trajectory_vtp`, `trajectory_vtk` (with `scope` and companion `*_gc` file when `include_gc = true`), `plot_csv`, or `plot_png` to `path`. |

---

### Security, Persistence & Troubleshooting

- **Localhost-only:** The HTTP server binds strictly to `127.0.0.1` (never `0.0.0.0`) and validates `Host` and `Origin` headers to prevent cross-origin / DNS-rebinding access.
- **Persisted files** (in `~/.testparticle-gui/` on macOS/Linux, `%USERPROFILE%\.testparticle-gui\` on Windows):
  - `agent_config.json` — stores `auto_start`, `require_auth`, and `port`.
  - `agent_token` — stores the Bearer token (`chmod 600` on macOS/Linux). Click **Regenerate Token** in the modal to rotate it (remember to update your agent config if you regenerate).
  - `agent.json` — active discovery file created while the bridge is listening and removed on stop/exit.
- **Port already in use:** If port `47321` is occupied, `TestParticleGUI` automatically falls back to an available ephemeral localhost port—check the URL shown in the **Agent** modal or use `--mcp-stdio` (which reads `agent.json` automatically).
- **Local testing without auth:** Uncheck **Require Bearer Token** in the modal or pass `--mcp-no-auth` on launch.
- **Undoing agent changes:** Click **Undo Last Agent Edit** in the **Agent** modal (stores up to 10 snapshots).
