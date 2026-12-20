# RattleWorks Studio Design System — Precision Metrology Atelier

Synthesized from **`frontend-design`** (Anthropic), **`design-taste-frontend` v2.6** (`Leonxlnx/taste-skill`), and **`impeccable` v4.13.16** (`pbakaus/impeccable`).

## 1. Aesthetic Direction & Surface Archetype

- **Archetype**: **Operate + Experience Workbench** — the 3D CAD/CAE viewport commands the primary spatial stage, flanked by machined metrology rails (`276px` catalog/feature rail on the left, `340px` manufacturing/DSL/MCP telemetry rail on the right) separated by `1px` structural hairlines rather than nested cards.
- **Calibration Dials (`taste-skill` v2.6)**:
  - **Design Variance**: `5 / 10` — disciplined instrumentation grid for high-frequency CAD/CAE pointer and keyboard ergonomics, accented by precision viewport reticle ticks and orthographic camera presets.
  - **Motion Intensity**: `3 / 10` — `140ms cubic-bezier(0.2, 0, 0, 1)` tactile transitions on active controls, restrained sync pulse on live Agent SSE streams, and complete `@media (prefers-reduced-motion: reduce)` compliance.
  - **Visual Density**: `7 / 10` — high-clarity engineering telemetry with generous tabular alignment and zero card-in-card border clutter.

## 2. Material-Grounded Color Tokens (Dual Theme)

### Dark Atelier (`data-theme="dark"`, Default — Anodized Graphite & Tungsten)
- `--bg-chassis: #0D0E11` — anodized black aluminum frame
- `--bg-panel: #131519` — brushed gunmetal instrument rail
- `--bg-elevated: #1A1D23` — elevated control & HUD gauge surface
- `--bg-input: #0F1115` — recessed DSL & JSON-RPC code well
- `--line-subtle: #232730` / `--line-strong: #323844` — `1px` machined hairlines
- `--ink-primary: #F2EFE9` — warm tungsten primary text (`> 14:1` contrast)
- `--ink-secondary: #A0A8B5` — machined steel secondary label (`>= 6.5:1` WCAG AA)
- `--ink-muted: #737C8C` — unit & index annotation (`>= 4.6:1` WCAG AA)
- `--accent: #FF5A1F` — industrial signal vermilion (single focal CTA & active indicator)
- `--status-pass: #1FC16B` — calibrated metrology emerald (`3F = 2E` manifold & FOS pass)

### Cleanroom Daylight (`data-theme="light"` — Drafting Vellum & Drafting Vermilion)
- `--bg-chassis: #EAE7E0`
- `--bg-panel: #F4F2EC`
- `--bg-elevated: #FFFFFF`
- `--bg-input: #E8E4DC`
- `--line-subtle: #D5D0C5` / `--line-strong: #B8B2A6`
- `--ink-primary: #15171C`
- `--ink-secondary: #4A5260`
- `--ink-muted: #68707E`
- `--accent: #D43F0A`
- `--status-pass: #0D8546`

## 3. Typography & Anti-Slop Rules (`impeccable` 63-Rule Core)

- **Sans**: `"Inter", "SF Pro Text", -apple-system, BlinkMacSystemFont, "PingFang SC", "Hiragino Sans GB", "Noto Sans CJK SC", "Microsoft YaHei", sans-serif`
- **Technical Monospace**: `"JetBrains Mono", "SF Mono", ui-monospace, SFMono-Regular, Menlo, Consolas, monospace`
- **Numeric Discipline**: Every coordinate, vertex/face count, mass, millisecond timing, safety factor (FOS), colorbar tick, and benchmark cell enforces `font-variant-numeric: tabular-nums`.
- **Banned Anti-Patterns**:
  - Zero violet/indigo/sky-blue AI gradients (`#6366f1`, `#38bdf8`).
  - Zero `border-radius: 999px` pill badges — unified machined chamfer scale (`2px / 4px / 6px`).
  - Zero tracked-out ALL-CAPS eyebrow soup above panels — clean sentence case in English and natural terminology in Chinese.
  - Zero emoji icons — crisp `1.25px` geometric inline SVG icons throughout.
  - Zero middle-dot (`A · B · C`) metadata chains — separated by clean `1px` vertical dividers or structured key-value cells.

## 4. Adaptive Bilingual Architecture (`zh-CN` / `en-US`)

- **Auto-Detection**: Resolves initial locale via `?lang=` query override -> `localStorage("rw_locale")` -> `navigator.languages` / `navigator.language` (`zh*` -> `zh-CN`, else `en-US`), plus live `window.onlanguagechange` listener when unpinned.
- **Zero-Reload Instant Switch**: Segmented `[ 中 | EN ]` header switch (or `L` shortcut) updates `<html lang>`, `document.title`, all static `data-i18n` labels, FeatureManager nodes and localized operation tags, multiphysics field selectors, 2D four-view GD&T SVG blueprint callouts, 3-axis CAM toolpath headers, 7-row benchmark matrix, live Agent SSE/BroadcastChannel sync notifications, and all 10 cross-industry showcase datasets without losing WebGL2 camera state or live Agent stream continuity.
