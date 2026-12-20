<h1 align="center">RattleWorks</h1>

<p align="center">
  An ultra-compact (&lt; 200 KB), formally specified SolidWorks-class 3D Parametric CAD, Sheet Metal, Weldment, Assembly, CAM, and 10-Solver Multiphysics CAE Simulation engine built in <strong>Rattle (<code>.rt</code>) + AnTT (<code>.antt</code>)</strong> for AI Agents and Engineers — featuring <strong>Real-Time Agent-to-GUI Live Sync</strong>.
</p>

  <p align="center">
  <strong>English</strong> · <a href="README.zh-CN.md">简体中文</a> · <a href="DESIGN.md">DESIGN.md</a> · <a href="AGENTS.md">AGENTS.md</a> · <a href="studio/rattleworks_studio.html">WebGL2 Studio</a>
</p>

---

**RattleWorks (`v1.1.0`)** pairs compile-time formal dependent-type contracts in Anthropic's **Rattle (`.rt`) + AnTT (`.antt`)** with a zero-dependency portable C11 native kernel (`native/rattleworks`, **`180.4 KiB` stripped on macOS arm64**; `native/rattleworks-mcp`, **`82.7 KiB` stripped**, MCP `2025-03-26` / `2024-11-05` compliant), a **10-solver multiphysics CAE & 3D SIMP topology optimization suite**, and a **Precision Metrology Atelier WebGL2 Studio GUI** (adaptive **`zh-CN` / `en-US`** internationalization + **Dark Atelier / Cleanroom Light** dual themes) that updates live (`< 15 ms` Server-Sent Events push) while an AI Agent designs, simulates, optimizes, and generates manufacturing files.

## Key Capabilities

- **Full SolidWorks-Class Parametric CAD & Manufacturing (`rw_cad.h` / `crates/rw_core`)**:
  - **2D Constraint Sketcher (`sketch2d`)**: 11 geometric & dimensional constraints solved via damped Levenberg-Marquardt + numerical Jacobian rank DOF audit (`||r||₂ < 10⁻¹³` in **`< 20 µs`**), plus NACA 4-digit airfoils, slots, polygons, and exact involute tooth profiles.
  - **3D Solid, Freeform NURBS & TPMS Features**: `extrude` (blind, midplane, draft), `revolve`, 3D Frenet `sweep` (with twist & taper), multi-section $C^2$ `loft`, `shell`, $C^1$ smooth & chamfer booleans (`sadd`, `scut`, `cadd`, `ccut`), `hole_wizard`, `gear`, `spring`, bicubic rational `nurbs_patch_thicken`, and `gyroid` / `schwarz_p` / `diamond` TPMS metamaterials.
  - **Sheet Metal, Weldments, Assemblies, Mold, 3-Axis CAM & 2D Blueprints**: K-factor neutral-axis sheet-metal folding with **automatic 2D DXF R12 / SVG laser-cut flat patterns**; structural weldment routing (`RHS`, `I-Beam`, `C-Channel`, `L-Angle`, `Pipe`) with **automated Cut Lists**; kinematic assembly mates, interference/clearance checks & exploded views; pull-direction mold draft audit; **ISO Fanuc 3-axis CNC G-code (`.nc`)**; **4-view 3rd-angle GD&T blueprints (`.svg`)**; and `.glb` (glTF 2.0), `.step` (AP214), `.stl`, `.obj` exports.
- **10-Solver Multiphysics CAE & Topology Optimization (`rw_sim.h` / `crates/rw_sim`)**:
  1. **Linear Static Structural FEA** (3D Q1-Hex matrix-free Jacobi-PCG: displacement, Cauchy & von Mises stress, principal stresses, Factor of Safety — `4.59%` vs. Timoshenko analytical solution)
  2. **Modal Natural Frequency Analysis** (subspace inverse iteration: `1.10%` vs. Euler-Bernoulli $f_1$)
  3. **Linear Eigenvalue Buckling** (geometric stress-stiffening $K_G$: `2.86%` vs. Euler critical load)
  4. **Coupled Conduction-Convection Thermal & Thermo-Mechanical Stress** (`0.000%` error vs. closed-form slab)
  5. **3D D3Q19 Lattice-Boltzmann CFD** (internal/external velocity, $\Delta p$, drag, 3D streamlines)
  6. **High-Cycle Fatigue** (Goodman mean-stress + Basquin S-N + Palmgren-Miner damage)
  7. **Multibody Driveline Kinematics & Dynamics** (RK4 gear/spring-damper torque & Dynamic Load Factor)
  8. **Explicit Drop-Test Impact Dynamics** (Hertzian elastodynamic G-load, contact duration & rebound)
  9. **3D SIMP Topology Optimization** ($p=3.0$, mesh-independent sensitivity filter, Optimality Criteria — `56.7%` compliance reduction)
  10. **Hele-Shaw / Eikonal Plastics Injection Molding** (fill time, peak pressure, Fourier cooling time, weld lines & air traps)
- **Real-Time Agent-to-GUI Live Sync (`rw_sync.h` + SSE `/api/events`)**:
  - Every `rattleworks-mcp` tool call atomically publishes monotonic state frames + normalized 3D mesh & CAE scalar buffers; `./native/rattleworks serve 7860` streams them over **Server-Sent Events (`SSE`)** so `studio/rattleworks_studio.html` updates its 3D WebGL2 viewport, stress/thermal contours, FeatureManager tree, DSL code, 2D blueprint, and JSON-RPC inspector live as the Agent works.

## Quick Start

### 1. Build & Run Verification (`< 1 s`, Zero External Dependencies)

```bash
./install_macos_linux.sh
```

Or step by step:

```bash
make -C native clean all
./native/rattleworks verify
./native/rattleworks showcase-all examples/output
```

### 2. Launch Real-Time Agent-to-GUI Live Sync Studio

```bash
./native/rattleworks serve 7860
# Open 127.0.0.1:7860 in your browser (or open studio/rattleworks_studio.html offline)
```

Connect Claude Code, Strata, Cursor, or Codex to `rattleworks-mcp` (`~326 tokens` progressive 7-tool schema):

```json
{
  "mcpServers": {
    "rattleworks": {
      "command": "/path/to/rattleworks/native/rattleworks-mcp",
      "env": {
        "RW_SYNC_FILE": "/path/to/rattleworks/.rattleworks_live_state.json"
      }
    }
  }
}
```

## Benchmark Comparison

| Metric | RattleWorks `1.0.0` (Measured) | SolidWorks 2026 + Sim Premium | FreeCAD `1.0.1` | Sculta `0.4.7` |
| :--- | :--- | :--- | :--- | :--- |
| **License** | **Apache-2.0** | Proprietary | LGPL-2.0+ | GPL-3.0 |
| **Engine Footprint** | **180.4 KiB (macOS arm64) / 198.4 KiB (Linux x64)** (`~50 KiB` MCP) | 100 GB+ free SSD recommended | 491–849 MB | ~1.3 MB (CSG only, no CAE) |
| **Peak RAM (10 Full CAD+CAE Apps)** | **~5.3 MiB** | 16 GB min / 32–64 GB rec | 350–900 MB | 6–14 MB |
| **Cold-Start Latency** | **< 1.5 ms** | 15,000–45,000 ms | 3,500–8,000 ms | ~8 ms |
| **Formal Compile-Time Proofs** | **Rattle (`.rt`) + AnTT (`.antt`) (`3F=2E`, SPD, D3Q19)** | None | None | Runtime mesh check only |
| **Agent MCP + Live GUI Sync** | **7 tools (`~326 tok`) + `<15 ms` SSE Live GUI Sync** | No native MCP | No native MCP | 4 tools (`~900 tok`), no GUI |

## 10 Verified Cross-Industry Showcase Applications

Running `./native/rattleworks showcase-all examples/output` builds, verifies strict closed 2-manifold topology (`3F == 2E`), simulates, and exports `.rw`, `.glb`, `.step`, `.stl`, `_blueprint.svg`, `.dxf`, `.nc`, and `_sim_report.json` (66 files total) in **`285.76 ms`** on Apple M5 Pro:

| # | Showcase ID | Industry | Topology (`3F=2E`) | Verified CAE & Manufacturing Output |
| :- | :--- | :--- | :--- | :--- |
| 01 | `01_aerospace_turbine_impeller` | Aerospace Propulsion | `V=738, F=1440` ✓ | Ti-6Al-4V @ 45,000 RPM: `vM=147.0 MPa` (**FOS 5.99**), `u=0.031 mm`, `f₁=5340.8 Hz` |
| 02 | `02_automotive_planetary_gearbox` | Automotive EV | `V=2052, F=4084` ✓ | AISI 4140 `4:1` planetary set: `0.00 mm` clash, `T_out=472.8 N·m`, `vM=207.4 MPa` (**FOS 3.16**) |
| 03 | `03_robotics_topopt_gripper_arm` | Robotics | `V=136, F=248` ✓ | Al 7075-T6 3D SIMP (`-55%` mass): 250 N load `u=0.013 mm` (**FOS 14.80**) |
| 04 | `04_ev_igbt_liquid_coldplate` | Power Electronics | `V=1256, F=2316` ✓ | C11000 Cu 48-pin-fin @ 1.2 kW: `T_max=74.5 °C`, CFD `Δp=8,916 Pa`, warpage `0.105 mm` |
| 05 | `05_sheetmetal_rack_server_chassis` | Sheet Metal | `V=40, F=60` ✓ | Al 5052 1U (`K=0.42`): unfolded `526.26×260.0 mm` (`.dxf`/`.svg`), `f₁=1749.8 Hz` |
| 06 | `06_weldment_gantry_truss_frame` | Heavy Weldments | `V=48, F=72` ✓ | S355 `RHS 80×80×4` + `IPE 160` (`70.9 kg` Cut List): 15 kN `δ=0.074 mm`, `BLF=1356.1` |
| 07 | `07_biomedical_tpms_hip_implant` | Biomedical | `V=446, F=888` ✓ | ASTM F136 Ti stem (`62%` Diamond TPMS → `15.9 GPa`): ISO 7206-4 Goodman **FOS 1.92** |
| 08 | `08_mold_drone_unibody_shell` | Injection Molding | `V=442, F=864` ✓ | PC/ABS+15%CF NURBS shell: Core/Cavity draft audit, fill `1.09 s`, 3.5 m drop `8.29 m/s` |
| 09 | `09_hydraulic_manifold_poppet_valve` | Fluid Power | `V=626, F=1240` ✓ | 316L SS @ 35 MPa: Lamé `vM=72.5 MPa` (**FOS 4.00**), oil CFD `v_max=12.15 m/s` |
| 10 | `10_cam_harmonic_flexspline_stage` | Precision CAM | `V=1346, F=2688` ✓ | 17-4 PH H900 flexspline: flexure `vM=56.9 MPa` (**FOS 20.57**), 139-line Fanuc `.nc` G-code |

## Repository Layout

```text
.
├── MODULE.bazel / BUILD.bazel  # Bazel 9.3.1 Rattle (.rt) + AnTT (.antt) formal build graph
├── crates/
│   ├── rw_core/                # Formal CAD, sketch, sheet-metal, weldment & live-sync specs/proofs/src
│   ├── rw_sim/                 # Formal 10-solver multiphysics CAE & SIMP topology specs/proofs/src
│   ├── rw_mcp/                 # Progressive ~326-token MCP server & atomic live-sync broadcaster
│   └── rw_cli/                 # Rattle CLI entry point
├── native/                     # Portable zero-dep C11 kernel, 10 CAE solvers, SSE sync server & Makefile
├── studio/                     # Zero-CDN WebGL2 PBR/CAE workbench with real-time Agent SSE Live Sync
├── grammar/                    # Formal GBNF grammar (rattleworks.gbnf) for constrained LLM decoding
├── skills/rattleworks/         # Turnkey SKILL.md for Claude Code, Strata, Cursor, Codex & Gemini
├── AGENTS.md                   # AI coding agent guide & non-negotiable geometric/physics invariants
└── LICENSE                     # Apache-2.0
```

## License

Licensed under the [Apache License 2.0](LICENSE).
