#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rw_compile_gate.h"

/* ============================================================================
 * rattleworks_compile_gate.c — Hermetic Build-Time Self-Verification Runner
 * Executed automatically inside `make` (.DELETE_ON_ERROR): if ANY analytical
 * C3D10 PDE benchmark or #[cae_gate] compiler contract fails, `make` aborts!
 * ============================================================================ */

#define RW_BUILD_GATE_ASSERT(cond, code, fmt, ...)                               \
    do {                                                                         \
        if (!(cond)) {                                                           \
            fprintf(stderr, "%s:%d:1: error: [%s] " fmt "\n",                    \
                    __FILE__, __LINE__, (code), __VA_ARGS__);                    \
            return 1;                                                            \
        }                                                                        \
    } while (0)

int main(int argc, char **argv) {
    const char *verified_rt = (argc > 1) ? argv[1] : "../examples/juniper_compile_verified.rt";
    const char *out_dir     = (argc > 2) ? argv[2] : "../examples/output/compile_verified";
    double t0 = rw_cg_wall_ms_();

    /* 1. Analytical Benchmark A: Slender Cantilever (Al 6063-T5, 200x10x4 mm, F = 50 N) vs Timoshenko */
    {
        RwTet10Material mat = rw_tet10_material_preset(RW_MAT_AL_6063_T5);
        RwTet10Mesh tet;
        rw_tet10_mesh_box(0.200, 0.010, 0.004, 24, 2, 2, &tet);
        RW_BUILD_GATE_ASSERT(tet.bad_elem_cnt == 0 && tet.min_detj > 0.0,
                             "BUILD-C3D10-JACOBIAN", "bad_elem_cnt=%u min_detj=%.3e",
                             tet.bad_elem_cnt, tet.min_detj);

        uint8_t *fix = (uint8_t *)calloc(tet.node_cnt, 1);
        double *fext = (double *)calloc((size_t)tet.node_cnt * 3u, sizeof(double));
        uint32_t tip_n = 0;
        for (uint32_t i = 0; i < tet.node_cnt; ++i) {
            if (tet.nodes[i].x <= 1e-8) fix[i] = RW_TET10_FIX_ALL;
            if (tet.nodes[i].x >= 0.200 - 1e-8) tip_n++;
        }
        for (uint32_t i = 0; i < tet.node_cnt; ++i) {
            if (tet.nodes[i].x >= 0.200 - 1e-8) fext[i * 3u + 2u] = -50.0 / (double)tip_n;
        }
        RwTet10StaticRes sres;
        rw_tet10_solve_static(&tet, &mat, fix, fext, rw_v3(0, 0, 0), 1e-6, 6000, &sres);

        /* Exact Timoshenko cantilever deflection: FL^3/(3EI) + 6FL/(5GA) */
        double E = mat.E1_gpa * 1e9, G = mat.G12_gpa * 1e9;
        double L = 0.200, b = 0.010, h = 0.004, F = 50.0;
        double I = b * h * h * h / 12.0, A = b * h;
        double u_timo_mm = (F * L * L * L / (3.0 * E * I) + 1.2 * F * L / (G * A)) * 1000.0;
        double err_pct = 100.0 * fabs(sres.u_max_mm - u_timo_mm) / u_timo_mm;

        RW_BUILD_GATE_ASSERT(sres.converged && err_pct < 3.0,
                             "BUILD-C3D10-TIMOSHENKO",
                             "C3D10 u=%.3f mm vs Timoshenko %.3f mm (err=%.2f%%, conv=%d)",
                             sres.u_max_mm, u_timo_mm, err_pct, sres.converged);

        rw_tet10_static_res_free(&sres);
        free(fix); free(fext);
        rw_tet10_mesh_free(&tet);
    }

    /* 2. Analytical Benchmark B: Coupled Thermo-Mechanical Free Expansion (+50 K Al 6063-T5, L = 100 mm) */
    {
        RwTet10Material mat = rw_tet10_material_preset(RW_MAT_AL_6063_T5);
        RwTet10Mesh tet;
        rw_tet10_mesh_box(0.100, 0.010, 0.010, 8, 2, 2, &tet);
        uint8_t *fix = (uint8_t *)calloc(tet.node_cnt, 1);
        for (uint32_t i = 0; i < tet.node_cnt; ++i) {
            if (tet.nodes[i].x <= 1e-8) {
                fix[i] |= RW_TET10_FIX_X;
                if (fabs(tet.nodes[i].y) < 1e-7 && fabs(tet.nodes[i].z) < 1e-7)
                    fix[i] |= RW_TET10_FIX_Y | RW_TET10_FIX_Z;
                if (fabs(tet.nodes[i].y) < 1e-7 && tet.nodes[i].z > 0.004)
                    fix[i] |= RW_TET10_FIX_Y;
            }
        }
        RwTet10StaticRes tres;
        rw_tet10_solve_thermo_mech(&tet, &mat, fix, NULL, 50.0, NULL, 1e-6, 3000, &tres);
        /* Read exact axial tip u_x at centerline (0.100, 0, 0) */
        double ux_tip_mm = 0.0;
        for (uint32_t i = 0; i < tet.node_cnt; ++i) {
            if (tet.nodes[i].x >= 0.100 - 1e-8 && fabs(tet.nodes[i].y) < 1e-7 && fabs(tet.nodes[i].z) < 1e-7) {
                ux_tip_mm = tres.u[i * 3u + 0u] * 1000.0;
                break;
            }
        }
        double dl_exact_mm = mat.alpha1 * 50.0 * 100.0; /* 0.1170 mm */
        double err_pct = 100.0 * fabs(ux_tip_mm - dl_exact_mm) / dl_exact_mm;

        RW_BUILD_GATE_ASSERT(err_pct < 1.0 && tres.vm_p99_mpa < 0.05,
                             "BUILD-C3D10-THERMAL",
                             "dL=%.4f mm vs exact %.4f mm (err=%.2f%%), spurious VM=%.4f MPa",
                             ux_tip_mm, dl_exact_mm, err_pct, tres.vm_p99_mpa);
        rw_tet10_static_res_free(&tres);
        free(fix);
        rw_tet10_mesh_free(&tet);
    }

    /* 3. Layer 3 Positive Gate: Compile verified multi-part .rt hardware source -> STEP/GLB/Cert */
    {
        RwCompileResult pos_res;
        int rc = rw_compile_rt_file(verified_rt, out_dir, 0, &pos_res);
        if (rc != 0) {
            rw_cg_print_diagnostics(&pos_res, stderr);
        }
        RW_BUILD_GATE_ASSERT(rc == 0 && pos_res.error_cnt == 0 && pos_res.compiled_ok == 1,
                             "BUILD-RWC-POSITIVE",
                             "verified .rt module '%s' failed compile-time physics gate (%u errors)",
                             verified_rt, pos_res.error_cnt);
    }

    /* 4. Layer 3 Negative Gate Proof: Ensure invalid nu>=0.5, clash, and low-FOS are REJECTED at compile time! */
    {
        const char *neg_src =
            "module neg_must_reject;\n"
            "#[cae_gate(study = \"static\", mat = \"al7075\", nu = 0.55, min_fos = 2.0)]\n"
            "pub part bad_spd_block = box(40.0, 20.0, 10.0) at(0.0, 0.0, 5.0);\n"
            "pub part clashing_block = box(30.0, 20.0, 10.0) at(10.0, 0.0, 5.0);\n"
            "#[cae_gate(study = \"static\", mat = \"al6063\", load_n = 1800.0, min_fos = 2.5)]\n"
            "pub part overloaded_arm = box(140.0, 12.0, 4.0) at(0.0, 60.0, 5.0);\n";
        RwCompileResult neg_res;
        int rc = rw_compile_rt_source(neg_src, "<compile_time_negative_self_test.rt>", NULL, 0, &neg_res);
        RW_BUILD_GATE_ASSERT(rc != 0 && neg_res.error_cnt >= 3 && neg_res.compiled_ok == 0,
                             "BUILD-RWC-NEGATIVE-GUARD",
                             "compiler failed to reject physically invalid module (rc=%d, errors=%u)",
                             rc, neg_res.error_cnt);
    }

    printf("[BUILD-TIME CAE GATE PASS] L1 _Static_assert (7 mats + Keast4 + 3F==2E) + L2 Timoshenko/Thermal C3D10 + L3 #[cae_gate] Compiler verified in %.1f ms\n",
           rw_cg_wall_ms_() - t0);
    return 0;
}
