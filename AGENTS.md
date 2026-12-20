# AGENTS.md — RattleWorks v1.0.0 (`rattleworks`) AI Coding Agent Guide

## 1. Quick Orientation

**RattleWorks (`v1.0.0`)** is an ultra-compact (`< 200 KB` native engine, `~50 KB` MCP server, `~5.3 MiB` peak RSS), formally specified SolidWorks-class 3D Parametric CAD, Sheet Metal, Weldments, Assemblies, Mold, 3-Axis CAM, 2D GD&T Drafting, and **10-Solver Multiphysics CAE Simulation** platform engineered in **Rattle (`.rt`) + AnTT (`.antt`)** with a zero-dependency C11 native cross-platform runtime and **Real-Time Agent-to-GUI Live Synchronization**.

- **Agent Skill & Spec**: Run `./native/rattleworks spec` or read `skills/rattleworks/SKILL.md` for the 5-step self-healing CAD/CAE workflow.
- **Formal Rattle & AnTT Workspace (`crates/`, `MODULE.bazel`, `BUILD.bazel`)**:
  - `crates/rw_core/specs/{CadTopology,SheetMetalKFactor,SketchConstraints,LiveSyncProtocol}.antt` & `proofs/CadProofs.antt`: Compile-time dependent-type invariants for half-edge balance (`3F == 2E`), closed orientable 2-manifolds (`boundary_edges == 0`, `non_manifold_edges == 0`), Euler-Poincaré genus laws, sheet-metal neutral-axis bend allowance (`BA = theta * (R + K * t)`), sketch LM residual convergence (`||r||_2 <= 1e-10`), and monotonic Agent->GUI sync frame ordering (`MonotonicSeq`).
  - `crates/rw_sim/specs/SimInvariants.antt` & `proofs/SimProofs.antt`: Positive-definite strain energy (`0.5 * u^T K u > 0`), exact rational D3Q19 Lattice-Boltzmann weight partition of unity (`36/36 == 1`), Goodman fatigue non-negativity, explicit impact CFL stability, and SIMP penalization bounds.
  - `crates/rw_core/src/*.rt`, `crates/rw_sim/src/*.rt`, `crates/rw_mcp/src/{main,live_sync}.rt`, `crates/rw_cli/src/main.rt`.
- **Portable Zero-Dependency Native Kernel (`native/`)**:
  - `native/rw_types.h`: Exact `O(E log E)` undirected-edge 2-manifold auditor, signed volume, surface area, mass, Center of Mass, and `3×3` inertia tensor.
  - `native/rw_cad.h`: 2D Levenberg-Marquardt constraint sketcher (`< 20 µs`), 3D extrude/revolve/sweep/loft/shell/gear/spring/NURBS/TPMS/hole-wizard/fillet/chamfer, K-factor sheet-metal flat-pattern (`.svg`/`.dxf`), structural weldments + Cut List, assembly mates + interference + explode, mold draft audit, 3-axis CNC G-code (`.nc`), and 4-view 3rd-angle GD&T blueprint (`.svg`).
  - `native/rw_sim.h`: 10 multiphysics CAE solvers (`rw_sim_static`, `rw_sim_modal`, `rw_sim_buckling`, `rw_sim_thermal`, `rw_sim_cfd` D3Q19 LBM, `rw_sim_fatigue`, `rw_sim_motion`, `rw_sim_drop`, `rw_sim_topopt` 3D SIMP, and `rw_sim_plastics` Hele-Shaw/Eikonal).
  - `native/rw_export.h`: Binary Khronos glTF 2.0 (`.glb` with Turbo CAE `COLOR_0`), ISO 10303-21 AP214 (`.step`), Binary `.stl`, and `.obj`.
  - `native/rw_sync.h`: Lock-free atomic state broadcaster (`tmp` + `rename` -> `.rattleworks_live_state.json`) + zero-dependency POSIX HTTP & **Server-Sent Events (`SSE`)** daemon (`./native/rattleworks serve 7860`) pushing live Agent MCP mutations (including 3D WebGL2 mesh buffers & CAE contours) to `studio/rattleworks_studio.html` in `< 15 ms`.
  - `native/rattleworks_mcp.c`: Stdio JSON-RPC 2.0 MCP server (`~326 tokens` schema) exposing 7 tools (`rw_sketch`, `rw_model`, `rw_assembly`, `rw_simulate`, `rw_topopt`, `rw_manufacturing`, `rw_tx_export`) with automatic live GUI sync on every tool call.
- **Zero-CDN Cross-Platform Workbench (`studio/rattleworks_studio.html`)**: Single-file pure WebGL2 PBR + Turbo/Jet CAE workbench connecting automatically to `/api/events` (SSE), `/api/state` delta poll, and `BroadcastChannel` for live Agent co-piloting, or running standalone offline.

## 2. Build, Verification & Live GUI Sync Commands

Run these before committing any geometry, solver, sync, or exporter changes:

```bash
make -C native clean all
./native/rattleworks verify
./native/rattleworks showcase-all examples/output
```

To launch **Real-Time Agent-to-GUI Live Sync** locally:

```bash
# Terminal 1: Start the zero-dependency Studio + SSE Live Sync server
./native/rattleworks serve 7860
# Open 127.0.0.1:7860 in any browser

# Terminal 2 (or via Claude Code / Strata / Cursor / Codex MCP config):
# Every MCP tool call to ./native/rattleworks-mcp immediately updates the open 3D WebGL2 GUI!
./native/rattleworks-mcp
```

All builds must compile with **`0` warnings** under `-std=c11 -O3 -Wall -Wextra -Wpedantic`.

## 3. Non-Negotiable Geometric, Physics & Repo Invariants

1. **Strict Closed Orientable 2-Manifold Gate (`3F == 2E`)**:
   - Every solid part and all 10 showcase applications must pass `boundary_edges == 0`, `non_manifold_edges == 0`, and `3 * triangles == 2 * edges`.
2. **Atomic Lock-Free GUI Sync (`rw_sync_publish_state`)**:
   - Never write directly to `.rattleworks_live_state.json` in place; always write to `<path>.tmp.<pid>` and `rename()` atomically so the SSE broadcaster and GUI never read torn JSON frames, and strictly increment `seq` monotonically.
3. **Zero Tracked Binaries, Runtime Sync State, or Local Paths**:
   - Never commit compiled binaries (`native/rattleworks`, `native/rattleworks-mcp`), `.rattleworks_live_state.json`, `.DS_Store`, local absolute paths, or credentials.
