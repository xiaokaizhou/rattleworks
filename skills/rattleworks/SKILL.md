---
name: rattleworks
description: Agent-native formally verified SolidWorks-class 3D Parametric CAD, Sheet Metal, Weldments, Assemblies, CAM, 2D GD&T Drafting, and 10-Solver Multiphysics CAE Simulation engine built in Rattle (.rt) + AnTT (.antt).
---
# RattleWorks v1.0.0 Agent Skill

## 5-Step Self-Healing CAD/CAE Loop
1. **Solve 2D Sketch (`rw_sketch`)**: Verify `converged == true`, `residual_norm < 1e-10`, and `dof == 0`.
2. **Construct 3D Manifold (`rw_model` / `rw_assembly`)**: Enforce `boundary_edges == 0`, `non_manifold_edges == 0`, and `3F == 2E`.
3. **Checkpoint (`rw_tx_export(op:"ckpt")`)**: Save an `O(1)` Copy-on-Write scene state prior to boolean/shell/topopt edits.
4. **Simulate & Optimize (`rw_simulate` / `rw_topopt`)**: Verify `factor_of_safety >= 1.5`, modal avoidance, thermal headroom, and clash `== 0.00 mm`.
5. **Export Manufacturing Package (`rw_manufacturing` + `rw_tx_export`)**: Emit `.glb`, `.step` (AP214), `.stl`, 4-view `_blueprint.svg`, sheet-metal `_flat_pattern.dxf`, or 3-axis `.nc` G-code.
