#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rw_compile_gate.h"

static void rwc_usage(void) {
    fprintf(stderr,
        "rwc v2.1.0 — RattleWorks Physics-Gated Hardware Compiler (.rt -> Certified STEP/GLB)\n"
        "Usage:\n"
        "  rwc <source.rt> [-o <out_dir>] [--render] [--json]\n"
        "\n"
        "Compile-Time Verification Passes:\n"
        "  [L1] Constitutive SPD (-1 < nu < 0.5, Orthotropic Delta_nu > 0) & Contract Admissibility\n"
        "  [L2] Closed 2-Manifold Topology (3F == 2E, V > 0) & Exact 3D Triangle-Triangle Clash Gate\n"
        "  [L3] Second-Order C3D10 FEA (100%% detJ > 0, Static FOS/Sag, Modal f1, Thermal Gap, Snap-Fit)\n"
        "  [L4] Hermetic Delete-on-Error Multi-Solid ISO 10303-21 STEP AP214 & GLB v2 Round-Trip\n");
}

int main(int argc, char **argv) {
    if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        rwc_usage();
        return (argc < 2) ? 1 : 0;
    }

    const char *src_path = NULL;
    const char *out_dir  = NULL;
    int do_render = 0;
    int emit_json = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "-o") == 0 && i + 1 < argc) {
            out_dir = argv[++i];
        } else if (strcmp(argv[i], "--render") == 0) {
            do_render = 1;
        } else if (strcmp(argv[i], "--json") == 0) {
            emit_json = 1;
        } else if (argv[i][0] != '-' && !src_path) {
            src_path = argv[i];
        }
    }

    if (!src_path) {
        rwc_usage();
        return 1;
    }

    RwCompileResult res;
    int rc = rw_compile_rt_file(src_path, out_dir, do_render, &res);
    rw_cg_print_diagnostics(&res, stderr);

    if (emit_json) {
        printf("{\"ok\":%s,\"module\":\"%s\",\"parts\":%u,\"tris\":%u,\"clashes\":%u,"
               "\"errors\":%u,\"compile_ms\":%.2f,\"step\":\"%s\",\"glb\":\"%s\",\"cert_html\":\"%s\"}\n",
               (rc == 0) ? "true" : "false", res.module_name, res.part_cnt, res.total_tris,
               res.clash_pairs, res.error_cnt, res.compile_wall_ms,
               res.step_path, res.glb_path, res.cert_html_path);
    } else if (rc == 0) {
        printf("[rwc PASS] %s -> module '%s' (%u parts, %u tris, 0 clashes, 0 errors, %.1f ms)\n",
               src_path, res.module_name, res.part_cnt, res.total_tris, res.compile_wall_ms);
        if (res.step_path[0]) {
            printf("  -> STEP AP214 : %s\n  -> GLB v2     : %s\n  -> Sign-Off   : %s\n",
                   res.step_path, res.glb_path, res.cert_html_path);
            if (res.render_png_path[0]) {
                printf("  -> Studio PNG : %s\n", res.render_png_path);
            }
        }
    } else {
        fprintf(stderr, "rwc: compilation aborted due to %u physics/topology gate error(s) (0 artifacts emitted, %.1f ms).\n",
                res.error_cnt, res.compile_wall_ms);
    }
    return rc;
}
