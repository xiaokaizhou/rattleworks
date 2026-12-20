<h1 align="center">RattleWorks</h1>

<p align="center">
  基于 <strong>Rattle (<code>.rt</code>) + AnTT (<code>.antt</code>)</strong> 形式化依赖类型语言构建的超轻量（&lt; 200 KB）、面向 AI Agent 与工程师的 SolidWorks 级全功能三维参数化 CAD、钣金、焊件、装配、CAM 与 10 求解器多物理场 CAE 仿真引擎 —— 支持 <strong>Agent 操作时 GUI 实时同步更新（&lt; 15 ms SSE 推送）</strong>。
</p>

<p align="center">
  <a href="README.md">English</a> · <strong>简体中文</strong> · <a href="DESIGN.md">DESIGN.md</a> · <a href="AGENTS.md">AGENTS.md</a> · <a href="studio/rattleworks_studio.html">WebGL2 工作台</a>
</p>

---

**RattleWorks (`v1.1.0`)** 将 Anthropic **Rattle (`.rt`) + AnTT (`.antt`)** 编译期形式化几何/物理契约与零依赖跨平台 C11 原生内核（`native/rattleworks` 剥离符号 **180.4 KiB**（Apple M5 Pro）/ **198.4 KiB**（Linux x64），`native/rattleworks-mcp` **82.7 KiB**，完整兼容 MCP `2025-03-26` / `2024-11-05` 协议协商）、**十求解器多物理场 CAE 与 3D SIMP 拓扑优化套件**，以及 **工业光学计量风（Precision Metrology Atelier）零依赖 WebGL2 Studio 界面**（支持 **`zh-CN` / `en-US` 中英文自适应与一键切换** 及 **暗色石墨 / 亮色图纸双主题**）融为一体。当 AI Agent 通过 MCP 调用建模或仿真工具时，WebGL2 3D 视口、物理场云图、特征树、DSL 代码与工程蓝图均自动实时同步刷新。

## 核心特性

1. **Agent 操控 GUI 实时同步（`rw_sync.h` + `/api/events` SSE 实时流）**：
   - `rattleworks-mcp` 的每一次工具调用（草图求解、三维特征重建、静力学/热流/拓扑优化求解、事务快照回滚）都会通过无锁原子替换（`tmp` + `rename`）输出单调递增序号 `seq`、三维网格缓冲区与物理场标量；
   - `./native/rattleworks serve 7860` 内置纯 POSIX C11 零依赖 HTTP + **Server-Sent Events (`SSE`)** 服务，在 **`< 15 ms`** 内将变更实时推送到浏览器端 `studio/rattleworks_studio.html`，同时支持多标签页 `BroadcastChannel` 同步与离线“模拟 Agent 实时操控”演示模式。
2. **全面覆盖 SolidWorks 核心 CAD 与制造能力**：
   - **2D 参数化约束草图**：11 类几何/尺寸约束 + Levenberg-Marquardt 雅可比求解器（`< 20 µs` 收敛至 `< 10⁻¹³`）+ 自由度（DOF）审计；
   - **3D 实体、自由曲面与超材料**：拉伸、旋转、扫描、多截面放样、抽壳、圆角/倒角平滑布尔、异型孔向导、渐开线齿轮、Frenet 螺旋弹簧、双三次有理 NURBS 加厚、Gyroid/Schwarz-P/Diamond TPMS 超材料晶格；
   - **钣金展开、焊件清单、装配干涉、模具分型、3 轴 CAM 与四视图工程图**：K 因子钣金自动展开导出 `.dxf`/`.svg`、5 类标准型材焊件切割清单、装配配合与间隙/爆炸图、拔模斜度分型审计、Fanuc 3 轴 G 代码（`.nc`）、第三角四视图 GD&T 蓝图（`.svg`）及 `.glb` / `.step` (AP214) / `.stl` / `.obj` 导出。
3. **十求解器多物理场 CAE 仿真套件**：
   - 覆盖三维线性静力学（Q1-Hex 无矩阵 PCG）、模态固有频率、线性特征值屈曲、稳态导热与热力耦合翘曲、三维 D3Q19 格子玻尔兹曼流体 CFD、Goodman/Basquin 高周疲劳、RK4 多体齿轮/弹簧动力学、显式跌落冲击、3D SIMP 拓扑优化与 Hele-Shaw 注塑模流分析。

## 快速开始

### 1. 一键零依赖编译与 10 大行业工程全量验证（Apple M5 Pro 实测 `285.76 ms`）

```bash
./install_macos_linux.sh
```

### 2. 启动 Agent -> GUI 实时同步服务

```bash
# 终端 1：启动内置 WebGL2 Studio 与 SSE 实时推送服务
./native/rattleworks serve 7860
# 浏览器打开 127.0.0.1:7860

# 终端 2（或接入 Claude Code / Strata / Cursor / Codex MCP）：
./native/rattleworks-mcp
```

MCP 客户端配置示例（7 个工具仅约 `326 Tokens`）：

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

## 开源协议

基于 [Apache License 2.0](LICENSE) 许可发布。
