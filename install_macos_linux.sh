#!/usr/bin/env bash
set -euo pipefail
echo "[RattleWorks v1.0.0] Building zero-dependency native CAD+CAE kernel & MCP server..."
make -C native clean all
./native/rattleworks verify
./native/rattleworks showcase-all examples/output
echo "[RattleWorks v1.0.0] Build & 10-Showcase Verification Complete! Open studio/rattleworks_studio.html in any browser."
