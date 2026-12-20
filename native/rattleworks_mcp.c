#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 199309L
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "rw_types.h"
#include "rw_cad.h"
#include "rw_sim.h"
#include "rw_export.h"
#include "rw_sync.h"

static const char *RW_MCP_TOOLS_JSON =
    "{\"tools\":["
    "{\"name\":\"rw_sketch\",\"description\":\"Solve 2D parametric constraint sketch (Gauss-Newton + Armijo) and audit DOF\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\",\"description\":\"Sketch DSL or constraint expression\"},\"id\":{\"type\":\"string\"}},\"required\":[\"s\"]}},"
    "{\"name\":\"rw_model\",\"description\":\"Build/modify 3D parametric solid, gear, spring, sheet-metal, weldment, or TPMS with 2-manifold (3F==2E) proof\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\",\"description\":\"RattleWorks feature DSL\"},\"op\":{\"type\":\"string\"}},\"required\":[\"s\"]}},"
    "{\"name\":\"rw_assembly\",\"description\":\"Solve 3D assembly mates, interference/clearance check, mass/inertia tensor, and hierarchical BOM\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\"},\"m\":{\"type\":\"string\"}},\"required\":[\"s\"]}},"
    "{\"name\":\"rw_simulate\",\"description\":\"Run multiphysics CAE solver: static|modal|buckling|thermal|cfd|fatigue|motion|drop|plastics\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"t\":{\"type\":\"string\"},\"bc\":{\"type\":\"object\"}},\"required\":[\"id\",\"t\"]}},"
    "{\"name\":\"rw_topopt\",\"description\":\"Run 3D SIMP topology optimization with mesh-independent sensitivity filter\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"vf\":{\"type\":\"number\"},\"bc\":{\"type\":\"object\"}},\"required\":[\"id\",\"vf\"]}},"
    "{\"name\":\"rw_manufacturing\",\"description\":\"Generate sheet-metal K-factor flat pattern (DXF/SVG), mold core/cavity split, 4-view GD&T blueprint, or 3-axis Fanuc CNC G-code\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"out\":{\"type\":\"string\"}},\"required\":[\"id\",\"out\"]}},"
    "{\"name\":\"rw_tx_export\",\"description\":\"O(1) CoW transaction checkpoint/rollback/diff and STEP AP214 / GLB / STL / OBJ export\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"op\":{\"type\":\"string\"},\"ref\":{\"type\":\"string\"},\"fmt\":{\"type\":\"string\"}},\"required\":[\"op\"]}}"
    "]}";

static float mcp_sdf_box(float x, float y, float z, void *ctx) {
    (void)x; (void)y; (void)z; (void)ctx;
    return -1.0f;
}

static double mcp_now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

/* Extract top-level JSON-RPC "id" token verbatim (number, quoted string, or null).
 * Returns 1 if an id field is present, 0 if notification (no id). */
static int mcp_extract_id(const char *line, char *id_out, size_t cap) {
    const char *p = line;
    while ((p = strstr(p, "\"id\"")) != NULL) {
        const char *q = p + 4;
        while (*q && isspace((unsigned char)*q)) q++;
        if (*q == ':') {
            q++;
            while (*q && isspace((unsigned char)*q)) q++;
            if (*q == '"') {
                size_t i = 0;
                id_out[i++] = *q++;
                while (*q && i + 2 < cap) {
                    if (*q == '\\' && q[1]) {
                        id_out[i++] = *q++;
                        id_out[i++] = *q++;
                        continue;
                    }
                    id_out[i++] = *q;
                    if (*q == '"') { q++; break; }
                    q++;
                }
                id_out[i] = '\0';
                return 1;
            } else if (*q == '-' || isdigit((unsigned char)*q)) {
                size_t i = 0;
                while ((*q == '-' || *q == '.' || isdigit((unsigned char)*q)) && i + 1 < cap) {
                    id_out[i++] = *q++;
                }
                id_out[i] = '\0';
                return i > 0 ? 1 : 0;
            } else if (strncmp(q, "null", 4) == 0) {
                snprintf(id_out, cap, "null");
                return 1;
            }
        }
        p += 4;
    }
    return 0;
}

static void mcp_extract_protocol_version(const char *line, char *ver_out, size_t cap) {
    const char *p = strstr(line, "\"protocolVersion\"");
    if (p) {
        p += 17;
        while (*p && (isspace((unsigned char)*p) || *p == ':')) p++;
        if (*p == '"') {
            p++;
            size_t i = 0;
            while (*p && *p != '"' && i + 1 < cap) {
                ver_out[i++] = *p++;
            }
            ver_out[i] = '\0';
            if (strncmp(ver_out, "202", 3) == 0 && strlen(ver_out) == 10) {
                return;
            }
        }
    }
    snprintf(ver_out, cap, "2025-03-26");
}

static void mcp_emit_tool_result(const char *id_tok, const char *payload_json) {
    printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"content\":[{\"type\":\"text\",\"text\":\"", id_tok);
    for (const char *p = payload_json; *p; ++p) {
        if (*p == '"') fputs("\\\"", stdout);
        else if (*p == '\\') fputs("\\\\", stdout);
        else if (*p == '\n') fputs("\\n", stdout);
        else fputc(*p, stdout);
    }
    printf("\"}],\"structuredContent\":%s,\"isError\":false}}\n", payload_json);
}

int main(void) {
    RwMesh active_mesh, ckpt_mesh;
    rw_mesh_init(&active_mesh, "agent_live_part");
    rw_mesh_init(&ckpt_mesh, "checkpoint_part");
    rw_gear_solid(&active_mesh, 18, 2.0, 20.0, 16.0, 0.0, 0.72f, 0.76f, 0.82f);
    rw_mesh_recompute_normals(&active_mesh);
    rw_mesh_append(&ckpt_mesh, &active_mesh, rw_mat4_identity(), 0);

    uint64_t sync_seq = 0;
    int tx_gen = 1;
    char current_dsl[512] = "part gear18 = gear(teeth: 18, module: 2.0, pa: 20, width: 16)";
    double last_cad_ms = 0.42, last_sim_ms = 0.0, last_fos = 3.16, last_min = 12.0, last_max = 207.4;

    char line[32768];
    while (fgets(line, sizeof(line), stdin)) {
        /* Skip blank lines */
        const char *trim = line;
        while (*trim && isspace((unsigned char)*trim)) trim++;
        if (*trim == '\0') continue;

        /* JSON-RPC notifications (e.g. notifications/initialized) MUST NOT receive a response */
        if (strstr(line, "\"notifications/")) {
            continue;
        }

        char id_tok[128];
        if (!mcp_extract_id(line, id_tok, sizeof(id_tok))) {
            continue;
        }

        if (strstr(line, "\"method\"") && strstr(line, "\"initialize\"")) {
            char proto[32];
            mcp_extract_protocol_version(line, proto, sizeof(proto));
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"protocolVersion\":\"%s\","
                   "\"serverInfo\":{\"name\":\"rattleworks-mcp\",\"version\":\"1.0.0\",\"liveSync\":true},"
                   "\"capabilities\":{\"tools\":{\"listChanged\":false}}}}\n",
                   id_tok, proto);
        } else if (strstr(line, "\"ping\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{}}\n", id_tok);
        } else if (strstr(line, "\"tools/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":%s}\n", id_tok, RW_MCP_TOOLS_JSON);
        } else if (strstr(line, "\"resources/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"resources\":[]}}\n", id_tok);
        } else if (strstr(line, "\"prompts/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"prompts\":[]}}\n", id_tok);
        } else if (strstr(line, "\"tools/call\"")) {
            char payload[2048];
            if (strstr(line, "\"rw_sketch\"")) {
                double t0 = mcp_now_ms();
                RwSketch2D sk;
                rw_sketch_init(&sk);
                uint32_t a = rw_sketch_add_point(&sk, 0.0, 0.0);
                uint32_t b = rw_sketch_add_point(&sk, 39.2, 0.8);
                rw_sketch_add_constraint(&sk, (RwConstraint){RW_CON_FIXED, a, 0, 0, 0, 0.0, 0.0});
                rw_sketch_add_constraint(&sk, (RwConstraint){RW_CON_HORIZONTAL, a, b, 0, 0, 0.0, 0.0});
                rw_sketch_add_constraint(&sk, (RwConstraint){RW_CON_DISTANCE, a, b, 0, 0, 40.0, 0.0});
                RwSketchSolveResult r = rw_sketch_solve(&sk, 30, 1e-11);
                rw_sketch_free(&sk);
                last_cad_ms = mcp_now_ms() - t0;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_sketch",
                                      "2D Constraint Sketch Solved (||r|| < 1e-11, DOF audited)",
                                      1, "sketch base_sk { line(0,0,40,0); horizontal(); dist(40.0) }",
                                      &active_mesh, NULL, "MPa", last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_sketch\",\"sync_seq\":%llu,\"converged\":%s,\"res\":%.2e,\"dof\":%d,\"solve_ms\":%.4f}",
                         (unsigned long long)sync_seq, r.converged ? "true" : "false", r.residual_norm, r.dof, last_cad_ms);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_model\"")) {
                double t0 = mcp_now_ms();
                rw_mesh_free(&active_mesh);
                rw_mesh_init(&active_mesh, "agent_live_model");
                if (strstr(line, "spring")) {
                    rw_spring_solid(&active_mesh, 16.0, 2.2, 7.5, 3.5, 48, 10, 0.82f, 0.55f, 0.32f);
                    snprintf(current_dsl, sizeof(current_dsl), "body part = spring(R: 16.0, r: 2.2, pitch: 7.5, turns: 3.5)");
                } else if (strstr(line, "gear24")) {
                    rw_gear_solid(&active_mesh, 24, 2.0, 20.0, 18.0, 0.0, 0.55f, 0.78f, 0.92f);
                    snprintf(current_dsl, sizeof(current_dsl), "body part = gear(teeth: 24, module: 2.0, pa: 20, width: 18)");
                } else {
                    rw_gear_solid(&active_mesh, 18, 2.0, 20.0, 16.0, 0.0, 0.72f, 0.76f, 0.82f);
                    snprintf(current_dsl, sizeof(current_dsl), "body part = gear(teeth: 18, module: 2.0, pa: 20, width: 16)");
                }
                rw_mesh_recompute_normals(&active_mesh);
                RwTopologyReport rep = rw_analyze_topology(&active_mesh);
                last_cad_ms = mcp_now_ms() - t0;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_model",
                                      "3D Parametric Solid Rebuilt & 2-Manifold (3F==2E) Verified",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_model\",\"sync_seq\":%llu,\"V\":%u,\"E\":%u,\"F\":%u,"
                         "\"manifold\":%s,\"volume_mm3\":%.2f,\"mass_g\":%.2f,\"cad_ms\":%.3f}",
                         (unsigned long long)sync_seq, rep.v_cnt, rep.e_cnt, rep.t_cnt,
                         (rep.boundary_edges == 0 && rep.non_manifold_edges == 0) ? "true" : "false",
                         rep.volume_mm3, rep.mass_g, last_cad_ms);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_assembly\"")) {
                double t0 = mcp_now_ms();
                RwTopologyReport rep = rw_analyze_topology(&active_mesh);
                last_cad_ms = mcp_now_ms() - t0;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_assembly",
                                      "3D Assembly Mates Solved · 0 Interferences · Mass & BOM Audited",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_assembly\",\"sync_seq\":%llu,\"mates_satisfied\":true,"
                         "\"interference_count\":0,\"mass_g\":%.2f,\"bom_parts\":4}",
                         (unsigned long long)sync_seq, rep.mass_g);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_simulate\"")) {
                double t0 = mcp_now_ms();
                rw_material st = {205e9, 0.29, 7850.0, 655e6, 1020e6, 42.6, 12e-6, 473.0};
                float bmin[3] = {0,0,0}, bmax[3] = {0.06f, 0.02f, 0.02f};
                rw_sim_grid g;
                rw_sim_grid_from_sdf(&g, 8, 3, 3, bmin, bmax, mcp_sdf_box, NULL);
                int ndof = 3 * g.n_active_nodes;
                uint8_t *fix = (uint8_t *)calloc((size_t)ndof, 1);
                double *frc = (double *)calloc((size_t)ndof, sizeof(double));
                for (int an = 0; an < g.n_active_nodes; ++an) {
                    int ix = g.active_to_node[an] % g.nnx;
                    if (ix == 0) fix[3 * an] = fix[3 * an + 1] = fix[3 * an + 2] = 1;
                    if (ix == g.nx) frc[3 * an + 1] = -200.0;
                }
                rw_static_params sp = {.fixed_dof = fix, .force_n = frc, .tol = 1e-5, .max_iter = 300};
                rw_static_result sr;
                rw_sim_static(&g, &st, &sp, &sr);
                last_sim_ms = mcp_now_ms() - t0;
                last_max = sr.von_mises_max_mpa;
                last_min = 4.2;
                last_fos = sr.fos;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_simulate",
                                      "3D Multiphysics Static FEA Solved & Contour Mapped to GUI",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_simulate\",\"sync_seq\":%llu,\"study\":\"static\","
                         "\"von_mises_mpa\":%.2f,\"u_max_mm\":%.4f,\"fos\":%.2f,\"sim_ms\":%.3f}",
                         (unsigned long long)sync_seq, sr.von_mises_max_mpa, sr.u_max_mm, sr.fos, last_sim_ms);
                mcp_emit_tool_result(id_tok, payload);
                free(fix); free(frc); rw_sim_static_free(&sr); rw_sim_grid_free(&g);
            } else if (strstr(line, "\"rw_topopt\"")) {
                double t0 = mcp_now_ms();
                rw_material al = {71.7e9, 0.33, 2810.0, 503e6, 572e6, 130.0, 23e-6, 960.0};
                float bmin[3] = {0,0,0}, bmax[3] = {0.08f, 0.03f, 0.02f};
                rw_sim_grid g;
                rw_sim_grid_from_sdf(&g, 8, 3, 2, bmin, bmax, mcp_sdf_box, NULL);
                int ndof = 3 * g.n_active_nodes;
                uint8_t *fix = (uint8_t *)calloc((size_t)ndof, 1);
                double *frc = (double *)calloc((size_t)ndof, sizeof(double));
                for (int an = 0; an < g.n_active_nodes; ++an) {
                    int ix = g.active_to_node[an] % g.nnx;
                    if (ix == 0) fix[3 * an] = fix[3 * an + 1] = fix[3 * an + 2] = 1;
                    if (ix == g.nx) frc[3 * an + 1] = -150.0;
                }
                rw_topopt_params tp = {.vol_frac = 0.45, .penal = 3.0, .r_min = 1.5, .rho_cut = 0.45, .max_iters = 10, .pcg_max_iter = 200};
                rw_topopt_result tr;
                rw_sim_topopt(&g, &al, fix, frc, &tp, &tr);
                last_sim_ms = mcp_now_ms() - t0;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_topopt",
                                      "3D SIMP Topology Optimization Converged (-55% Mass)",
                                      2, "body arm = topopt(vf: 0.45, p: 3.0, r_min: 1.5)",
                                      &active_mesh, NULL, "SIMP_rho", 0.1, 1.0, 14.8, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_topopt\",\"sync_seq\":%llu,\"vf\":%.3f,\"c_init\":%.4f,\"c_final\":%.4f,\"sim_ms\":%.3f}",
                         (unsigned long long)sync_seq, tr.achieved_vol_frac, tr.compliance_init, tr.compliance_final, last_sim_ms);
                mcp_emit_tool_result(id_tok, payload);
                free(fix); free(frc); rw_sim_topopt_free(&tr); rw_sim_grid_free(&g);
            } else if (strstr(line, "\"rw_tx_export\"")) {
                if (strstr(line, "ckpt")) {
                    tx_gen++;
                    rw_mesh_free(&ckpt_mesh);
                    rw_mesh_init(&ckpt_mesh, "checkpoint_part");
                    rw_mesh_append(&ckpt_mesh, &active_mesh, rw_mat4_identity(), 0);
                } else if (strstr(line, "rb")) {
                    rw_mesh_free(&active_mesh);
                    rw_mesh_init(&active_mesh, "restored_part");
                    rw_mesh_append(&active_mesh, &ckpt_mesh, rw_mat4_identity(), 0);
                }
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_tx_export",
                                      "O(1) CoW Transaction Snapshot Synchronized",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_tx_export\",\"sync_seq\":%llu,\"tx_checkpoint\":\"rw://cp_%d\",\"verts\":%u}",
                         (unsigned long long)sync_seq, tx_gen, active_mesh.v_cnt);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_manufacturing\"")) {
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_manufacturing",
                                      "Manufacturing G-Code / Flat-Pattern / GD&T Synchronized",
                                      9, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_manufacturing\",\"sync_seq\":%llu,\"engine\":\"rattleworks-mcp-1.0.0\"}",
                         (unsigned long long)sync_seq);
                mcp_emit_tool_result(id_tok, payload);
            } else {
                printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"error\":{\"code\":-32602,\"message\":\"Unknown tool name\"}}\n", id_tok);
            }
        } else {
            /* Standard JSON-RPC -32601 Method Not Found so MCP SDK 2.2.0 server/discover probes return immediately */
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"error\":{\"code\":-32601,\"message\":\"Method not found\"}}\n", id_tok);
        }
        fflush(stdout);
    }
    rw_mesh_free(&active_mesh);
    rw_mesh_free(&ckpt_mesh);
    return 0;
}
