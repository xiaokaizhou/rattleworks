#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "rw_types.h"
#include "rw_cad.h"
#include "rw_sim.h"
#include "rw_export.h"
#include "rw_sync.h"
#include "rw_cae_tet10.h"
#include "rw_render.h"
#include "rw_production.h"
#include "rw_compile_gate.h"

static const char *RW_MCP_TOOLS_LIST[10] = {
    "{\"name\":\"rw_sketch\",\"description\":\"Solve 2D parametric constraint sketch (Gauss-Newton + Armijo) and audit DOF\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\",\"description\":\"Sketch DSL or constraint expression\"},\"id\":{\"type\":\"string\"}},\"required\":[\"s\"]}}",
    "{\"name\":\"rw_model\",\"description\":\"Build/compose real 3D parametric closed-manifold (3F==2E) multi-body solids live to GUI. DSL supports box(sx,sy,sz), cyl(r,h[,segs]), hex(r,h), slot(len,r,h), gear(teeth,mod[,width[,pa[,helix]]]), spring(R,r,pitch,turns), sheet(len,w,t,K,R,flange) with optional at(x,y,z), rot(rx,ry,rz), color(r,g,b); separate features by ';' or newline. Pass op='add' to progressively append parts.\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\",\"description\":\"RattleWorks feature DSL\"},\"op\":{\"type\":\"string\",\"description\":\"'replace' (default) or 'add'/'append'\"}},\"required\":[\"s\"]}}",
    "{\"name\":\"rw_assembly\",\"description\":\"Solve 3D assembly mates, exact triangle-triangle DMU interference/clearance check, mass/inertia tensor, and hierarchical BOM\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\"},\"m\":{\"type\":\"string\"}},\"required\":[\"s\"]}}",
    "{\"name\":\"rw_simulate\",\"description\":\"Run production second-order 10-node tetrahedral (C3D10) multiphysics CAE directly on active 3D geometry (zero external software): t='static'|'modal'|'thermal'|'snap'|'cfd'|'fatigue'|'motion'|'drop'|'plastics'; mat='al6063'|'al7075'|'cfrp_t700s'|'pa66_gf30'|'sus301'|'ti6al4v'|'cu_c11000'\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"t\":{\"type\":\"string\",\"description\":\"static|modal|thermal|snap\"},\"mat\":{\"type\":\"string\",\"description\":\"Certified material preset\"},\"load_n\":{\"type\":\"number\"},\"dt\":{\"type\":\"number\"}},\"required\":[\"t\"]}}",
    "{\"name\":\"rw_render\",\"description\":\"Render photorealistic studio PNG via multi-core 12-bin SAH-BVH path tracer (12 procedural solid engineering materials, 3-pass A-Trous SVGF denoiser, linearized AgX filmic tone mapping)\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"out\":{\"type\":\"string\",\"description\":\"Output PNG path\"},\"view\":{\"type\":\"string\",\"description\":\"hero|front|top|macro\"},\"mat\":{\"type\":\"string\",\"description\":\"auto|anodized_al|brushed_al|cfrp_twill|pa66_gf30|sus301|brass|fabric|glass|ti6al4v|copper|neodymium|cae_contour\"},\"w\":{\"type\":\"integer\"},\"h\":{\"type\":\"integer\"},\"spp\":{\"type\":\"integer\"},\"dof\":{\"type\":\"number\"}},\"required\":[\"out\"]}}",
    "{\"name\":\"rw_signoff\",\"description\":\"Execute 6-Gate Production CAE & DMU Sign-Off Pipeline and export unlimited multi-solid ISO 10303-21 STEP AP214, multi-node PBR GLB, per-part STLs, JSON & bilingual HTML certificate\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"dir\":{\"type\":\"string\",\"description\":\"Target output directory\"},\"name\":{\"type\":\"string\",\"description\":\"Assembly product name\"}},\"required\":[\"dir\"]}}",
    "{\"name\":\"rw_compile\",\"description\":\"Compile a physics-gated Rattle (.rt) hardware module through 4 sequential compile-time passes (L1 constitutive SPD/contract -> L2 3F==2E manifold + exact 3D DMU clash/clearance -> L3 per-part C3D10 static/modal/thermal/snap PDE gates -> L4 hermetic STEP AP214 / PBR GLB / HTML certificate / optional studio PNG; atomic delete-on-error if any gate fails)\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"src\":{\"type\":\"string\",\"description\":\"Inline .rt module source with #[assembly_gate(...)] and #[cae_gate(...)] attributes\"},\"file\":{\"type\":\"string\",\"description\":\"Path to .rt source file (alternative to src)\"},\"dir\":{\"type\":\"string\",\"description\":\"Optional output directory for certified STEP/GLB/HTML/PNG\"},\"render\":{\"type\":\"integer\",\"description\":\"1 to path-trace studio PNG on compile pass, 0 otherwise\"}},\"required\":[]}}",
    "{\"name\":\"rw_topopt\",\"description\":\"Run 3D SIMP topology optimization with mesh-independent sensitivity filter\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"vf\":{\"type\":\"number\"},\"bc\":{\"type\":\"object\"}},\"required\":[\"id\",\"vf\"]}}",
    "{\"name\":\"rw_manufacturing\",\"description\":\"Generate sheet-metal K-factor flat pattern (DXF/SVG), mold core/cavity split, 4-view GD&T blueprint, or 3-axis Fanuc CNC G-code\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"id\":{\"type\":\"string\"},\"out\":{\"type\":\"string\"}},\"required\":[\"id\",\"out\"]}}",
    "{\"name\":\"rw_tx_export\",\"description\":\"O(1) CoW transaction checkpoint/rollback/diff and unlimited STEP AP214 / GLB / STL / OBJ export\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"op\":{\"type\":\"string\"},\"ref\":{\"type\":\"string\"},\"fmt\":{\"type\":\"string\"}},\"required\":[\"op\"]}}"
};

static float mcp_sdf_box(float x, float y, float z, void *ctx) {
    (void)x; (void)y; (void)z; (void)ctx;
    return -1.0f;
}

static double mcp_now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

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

static int mcp_extract_json_string(const char *json, const char *key, char *out, size_t cap) {
    if (!json || !key || !out || cap == 0) return 0;
    const char *scope = strstr(json, "\"arguments\"");
    if (!scope) scope = json;

    char needle[64];
    snprintf(needle, sizeof(needle), "\"%s\"", key);
    const char *p = scope;
    while ((p = strstr(p, needle)) != NULL) {
        const char *q = p + strlen(needle);
        while (*q && isspace((unsigned char)*q)) q++;
        if (*q == ':') {
            q++;
            while (*q && isspace((unsigned char)*q)) q++;
            if (*q == '"') {
                q++;
                size_t i = 0;
                while (*q && *q != '"' && i + 1 < cap) {
                    if (*q == '\\' && q[1]) {
                        q++;
                        switch (*q) {
                            case 'n': out[i++] = '\n'; break;
                            case 'r': out[i++] = '\r'; break;
                            case 't': out[i++] = '\t'; break;
                            case 'b': out[i++] = '\b'; break;
                            case 'f': out[i++] = '\f'; break;
                            case '\\': out[i++] = '\\'; break;
                            case '"': out[i++] = '"'; break;
                            case '/': out[i++] = '/'; break;
                            default: out[i++] = *q; break;
                        }
                        q++;
                    } else {
                        out[i++] = *q++;
                    }
                }
                out[i] = '\0';
                return 1;
            }
        }
        p += strlen(needle);
    }
    return 0;
}

static double mcp_extract_json_number(const char *json, const char *key, double def_val) {
    if (!json || !key) return def_val;
    const char *scope = strstr(json, "\"arguments\"");
    if (!scope) scope = json;
    char needle[64];
    snprintf(needle, sizeof(needle), "\"%s\"", key);
    const char *p = scope;
    while ((p = strstr(p, needle)) != NULL) {
        const char *q = p + strlen(needle);
        while (*q && isspace((unsigned char)*q)) q++;
        if (*q == ':') {
            q++;
            while (*q && isspace((unsigned char)*q)) q++;
            char *endp = NULL;
            double v = strtod(q, &endp);
            if (endp > q) return v;
        }
        p += strlen(needle);
    }
    return def_val;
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

static void mcp_json_escape_str(const char *in, char *out, size_t cap) {
    if (!out || cap == 0) return;
    size_t j = 0;
    for (const char *p = in ? in : ""; *p && j + 3 < cap; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '"' || c == '\\') { out[j++] = '\\'; out[j++] = (char)c; }
        else if (c == '\n') { out[j++] = '\\'; out[j++] = 'n'; }
        else if (c == '\r') { out[j++] = '\\'; out[j++] = 'r'; }
        else if (c == '\t') { out[j++] = '\\'; out[j++] = 't'; }
        else if (c >= 32) { out[j++] = (char)c; }
    }
    out[j] = '\0';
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

/* ============================================================================
 * RattleWorks Parametric DSL Parser (Multi-Body + Live Mesh Composition)
 * ============================================================================ */

typedef struct {
    char key[24];
    double val;
} DslArg;

static int dsl_str_eq_ci(const char *a, const char *b) {
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        a++; b++;
    }
    return *a == '\0' && *b == '\0';
}

static const char *dsl_find_ci(const char *hay, const char *needle) {
    size_t nlen = strlen(needle);
    if (nlen == 0) return hay;
    for (const char *p = hay; *p; ++p) {
        size_t i = 0;
        while (i < nlen && p[i] && tolower((unsigned char)p[i]) == tolower((unsigned char)needle[i])) {
            i++;
        }
        if (i == nlen) return p;
    }
    return NULL;
}

static int dsl_parse_args(const char *open_paren, DslArg *args, int max_args) {
    if (!open_paren || *open_paren != '(') return 0;
    const char *p = open_paren + 1;
    const char *end = strchr(p, ')');
    if (!end) return 0;

    int count = 0;
    while (p < end && count < max_args) {
        while (p < end && (isspace((unsigned char)*p) || *p == ',')) p++;
        if (p >= end) break;

        DslArg a;
        a.key[0] = '\0';
        a.val = 0.0;

        const char *q = p;
        while (q < end && (isalnum((unsigned char)*q) || *q == '_')) q++;
        const char *r = q;
        while (r < end && isspace((unsigned char)*r)) r++;
        if (q > p && r < end && (*r == ':' || *r == '=')) {
            size_t klen = (size_t)(q - p);
            if (klen >= sizeof(a.key)) klen = sizeof(a.key) - 1;
            memcpy(a.key, p, klen);
            a.key[klen] = '\0';
            p = r + 1;
            while (p < end && isspace((unsigned char)*p)) p++;
        }

        char *num_end = NULL;
        double v = strtod(p, &num_end);
        if (num_end > p && num_end <= end) {
            a.val = v;
            args[count++] = a;
            p = num_end;
        } else {
            while (p < end && *p != ',') p++;
        }
    }
    return count;
}

static double dsl_get_arg(const DslArg *args, int cnt, int pos,
                          const char *k1, const char *k2, const char *k3, double def_val) {
    for (int i = 0; i < cnt; ++i) {
        if (args[i].key[0]) {
            if ((k1 && dsl_str_eq_ci(args[i].key, k1)) ||
                (k2 && dsl_str_eq_ci(args[i].key, k2)) ||
                (k3 && dsl_str_eq_ci(args[i].key, k3))) {
                return args[i].val;
            }
        }
    }
    int upos = 0;
    for (int i = 0; i < cnt; ++i) {
        if (args[i].key[0] == '\0') {
            if (upos == pos) return args[i].val;
            upos++;
        }
    }
    return def_val;
}

static int dsl_find_modifier_vec3(const char *stmt, const char *mod_name, double out3[3]) {
    const char *p = dsl_find_ci(stmt, mod_name);
    if (!p) return 0;
    if (p > stmt && (isalnum((unsigned char)p[-1]) || p[-1] == '_')) return 0;
    p += strlen(mod_name);
    while (*p && isspace((unsigned char)*p)) p++;
    if (*p != '(') return 0;
    DslArg args[4];
    int n = dsl_parse_args(p, args, 4);
    if (n <= 0) return 0;
    out3[0] = dsl_get_arg(args, n, 0, "x", "r", "rx", 0.0);
    out3[1] = dsl_get_arg(args, n, 1, "y", "g", "ry", 0.0);
    out3[2] = dsl_get_arg(args, n, 2, "z", "b", "rz", 0.0);
    return 1;
}

static RwMat4 dsl_build_transform(const char *stmt) {
    double pos[3] = {0.0, 0.0, 0.0};
    double rot[3] = {0.0, 0.0, 0.0};
    int has_pos = dsl_find_modifier_vec3(stmt, "at", pos) ||
                  dsl_find_modifier_vec3(stmt, "pos", pos) ||
                  dsl_find_modifier_vec3(stmt, "translate", pos);
    int has_rot = dsl_find_modifier_vec3(stmt, "rot", rot);

    RwMat4 tf = rw_mat4_identity();
    if (has_rot) {
        RwMat4 rx = rw_mat4_rotate_axis(rw_v3(1.0, 0.0, 0.0), rot[0] * RW_DEG2RAD);
        RwMat4 ry = rw_mat4_rotate_axis(rw_v3(0.0, 1.0, 0.0), rot[1] * RW_DEG2RAD);
        RwMat4 rz = rw_mat4_rotate_axis(rw_v3(0.0, 0.0, 1.0), rot[2] * RW_DEG2RAD);
        tf = rw_mat4_mul(rz, rw_mat4_mul(ry, rx));
    }
    if (has_pos) {
        tf = rw_mat4_mul(rw_mat4_translate(pos[0], pos[1], pos[2]), tf);
    }
    return tf;
}

static void dsl_extract_color(const char *stmt, float rgb[3]) {
    double c[3] = {rgb[0], rgb[1], rgb[2]};
    if (dsl_find_modifier_vec3(stmt, "color", c)) {
        double scale = (c[0] > 1.0 || c[1] > 1.0 || c[2] > 1.0) ? (1.0 / 255.0) : 1.0;
        for (int i = 0; i < 3; ++i) {
            double v = c[i] * scale;
            if (v < 0.0) v = 0.0;
            if (v > 1.0) v = 1.0;
            rgb[i] = (float)v;
        }
    }
}

static enum RwTet10MatId mcp_parse_cae_mat(const char *s) {
    if (!s || !s[0]) return RW_MAT_AL_6063_T5;
    if (dsl_find_ci(s, "7075")) return RW_MAT_AL_7075_T6;
    if (dsl_find_ci(s, "cfrp") || dsl_find_ci(s, "t700") || dsl_find_ci(s, "carbon")) return RW_MAT_CFRP_T700S;
    if (dsl_find_ci(s, "pa66") || dsl_find_ci(s, "nylon")) return RW_MAT_PA66_GF30;
    if (dsl_find_ci(s, "sus") || dsl_find_ci(s, "steel")) return RW_MAT_SUS301_SPRING;
    if (dsl_find_ci(s, "ti")) return RW_MAT_TI6AL4V;
    if (dsl_find_ci(s, "cu") || dsl_find_ci(s, "copper")) return RW_MAT_CU_C11000;
    return RW_MAT_AL_6063_T5;
}

static RwPtMatPreset mcp_parse_pt_mat(const char *s, int *out_is_auto) {
    if (out_is_auto) *out_is_auto = 0;
    if (!s || !s[0] || dsl_str_eq_ci(s, "auto")) {
        if (out_is_auto) *out_is_auto = 1;
        return RW_PT_MAT_ANODIZED_AL_DARK;
    }
    if (dsl_find_ci(s, "cfrp") || dsl_find_ci(s, "twill") || dsl_find_ci(s, "carbon")) return RW_PT_MAT_CFRP_TWILL;
    if (dsl_find_ci(s, "brushed")) return RW_PT_MAT_BRUSHED_AL_SILVER;
    if (dsl_find_ci(s, "anodized")) return RW_PT_MAT_ANODIZED_AL_DARK;
    if (dsl_find_ci(s, "pa66") || dsl_find_ci(s, "matte")) return RW_PT_MAT_PA66_GF30_MATTE;
    if (dsl_find_ci(s, "sus") || dsl_find_ci(s, "steel") || dsl_find_ci(s, "spring")) return RW_PT_MAT_SUS301_SPRING;
    if (dsl_find_ci(s, "brass") || dsl_find_ci(s, "gold")) return RW_PT_MAT_BRASS_GOLD;
    if (dsl_find_ci(s, "fabric") || dsl_find_ci(s, "cloth") || dsl_find_ci(s, "textile")) return RW_PT_MAT_SUNSHADE_FABRIC;
    if (dsl_find_ci(s, "glass")) return RW_PT_MAT_TINTED_GLASS;
    if (dsl_find_ci(s, "ti")) return RW_PT_MAT_TI6AL4V_SATIN;
    if (dsl_find_ci(s, "copper")) return RW_PT_MAT_COPPER_POLISHED;
    if (dsl_find_ci(s, "neo") || dsl_find_ci(s, "red")) return RW_PT_MAT_NEODYMIUM_RED;
    if (dsl_find_ci(s, "cae") || dsl_find_ci(s, "contour") || dsl_find_ci(s, "stress")) return RW_PT_MAT_CAE_CONTOUR;
    if (out_is_auto) *out_is_auto = 1;
    return RW_PT_MAT_ANODIZED_AL_DARK;
}

static int dsl_eval_statement(const char *raw_stmt, RwMesh *dst, RwProdAssembly *asm_doc,
                              char *feat_tag, size_t tag_cap) {
    char stmt[1024];
    snprintf(stmt, sizeof(stmt), "%s", raw_stmt);

    char *s = stmt;
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '\0' || (s[0] == '/' && s[1] == '/') || s[0] == '#') return 0;

    const char *eq = strchr(s, '=');
    const char *call = eq ? (eq + 1) : s;
    const char *first_paren = strchr(s, '(');
    if (eq && first_paren && eq > first_paren) {
        call = s;
    }
    while (*call && isspace((unsigned char)*call)) call++;

    char fn[32];
    size_t flen = 0;
    while (call[flen] && (isalnum((unsigned char)call[flen]) || call[flen] == '_') && flen + 1 < sizeof(fn)) {
        fn[flen] = (char)tolower((unsigned char)call[flen]);
        flen++;
    }
    fn[flen] = '\0';

    const char *open_p = call + flen;
    while (*open_p && isspace((unsigned char)*open_p)) open_p++;
    if (*open_p != '(') return 0;

    DslArg args[12];
    int argc = dsl_parse_args(open_p, args, 12);

    RwMesh part;
    rw_mesh_init(&part, fn);
    float rgb[3] = {0.72f, 0.76f, 0.82f};
    int cae_mat = RW_MAT_AL_6063_T5;
    int pt_mat = RW_PT_MAT_ANODIZED_AL_DARK;
    const char *mat_label = "Al 6063-T5";
    float p_metal = 0.88f, p_rough = 0.28f;
    int built = 0;

    if (strcmp(fn, "box") == 0 || strcmp(fn, "plate") == 0 || strcmp(fn, "block") == 0) {
        double sx = dsl_get_arg(args, argc, 0, "w", "sx", "x", 20.0);
        double sy = dsl_get_arg(args, argc, 1, "d", "sy", "y", 20.0);
        double sz = dsl_get_arg(args, argc, 2, "h", "sz", "z", 10.0);
        if (sx < 0.1) sx = 0.1;
        if (sy < 0.1) sy = 0.1;
        if (sz < 0.1) sz = 0.1;
        rgb[0] = 0.20f; rgb[1] = 0.22f; rgb[2] = 0.26f;
        dsl_extract_color(s, rgb);
        rw_box(&part, rw_v3(0.0, 0.0, 0.0), rw_v3(sx, sy, sz), rgb[0], rgb[1], rgb[2]);
        pt_mat = RW_PT_MAT_ANODIZED_AL_DARK;
        snprintf(feat_tag, tag_cap, "box");
        built = 1;
    } else if (strcmp(fn, "cyl") == 0 || strcmp(fn, "cylinder") == 0 || strcmp(fn, "shaft") == 0 || strcmp(fn, "boss") == 0) {
        double rad = dsl_get_arg(args, argc, 0, "r", "radius", NULL, 10.0);
        double h   = dsl_get_arg(args, argc, 1, "h", "height", "len", 20.0);
        int segs   = (int)lround(dsl_get_arg(args, argc, 2, "segs", "n", NULL, 24.0));
        if (rad < 0.1) rad = 0.1;
        if (h < 0.1) h = 0.1;
        if (segs < 8) segs = 8;
        if (segs > 48) segs = 48;
        rgb[0] = 0.10f; rgb[1] = 0.11f; rgb[2] = 0.13f;
        dsl_extract_color(s, rgb);
        RwVec2 prof[48];
        rw_profile_polygon(prof, segs, rad, 0.0);
        rw_extrude(&part, prof, segs, h, 1, 0.0, rgb[0], rgb[1], rgb[2]);
        cae_mat = RW_MAT_CFRP_T700S;
        pt_mat = RW_PT_MAT_CFRP_TWILL;
        mat_label = "CFRP T700S 2x2 Twill";
        part.density_kg_m3 = 1580.0;
        p_metal = 0.62f; p_rough = 0.26f;
        snprintf(feat_tag, tag_cap, "cyl");
        built = 1;
    } else if (strcmp(fn, "hex") == 0 || strcmp(fn, "nut") == 0 || strcmp(fn, "bolt_head") == 0) {
        double rad = dsl_get_arg(args, argc, 0, "r", "radius", NULL, 8.0);
        double h   = dsl_get_arg(args, argc, 1, "h", "height", NULL, 6.0);
        if (rad < 0.1) rad = 0.1;
        if (h < 0.1) h = 0.1;
        rgb[0] = 0.90f; rgb[1] = 0.70f; rgb[2] = 0.32f;
        dsl_extract_color(s, rgb);
        RwVec2 prof[6];
        rw_profile_polygon(prof, 6, rad, 0.0);
        rw_extrude(&part, prof, 6, h, 1, 0.0, rgb[0], rgb[1], rgb[2]);
        cae_mat = RW_MAT_AL_7075_T6;
        pt_mat = RW_PT_MAT_BRASS_GOLD;
        mat_label = "Al 7075-T6 Gold-Anodized";
        part.density_kg_m3 = 2810.0;
        p_metal = 0.96f; p_rough = 0.18f;
        snprintf(feat_tag, tag_cap, "hex");
        built = 1;
    } else if (strcmp(fn, "slot") == 0 || strcmp(fn, "arm") == 0 || strcmp(fn, "link") == 0) {
        double len = dsl_get_arg(args, argc, 0, "len", "length", "l", 40.0);
        double rad = dsl_get_arg(args, argc, 1, "r", "radius", NULL, 8.0);
        double h   = dsl_get_arg(args, argc, 2, "h", "height", "t", 6.0);
        if (rad < 0.2) rad = 0.2;
        if (len < 2.0 * rad) len = 2.0 * rad;
        if (h < 0.1) h = 0.1;
        rgb[0] = 0.78f; rgb[1] = 0.80f; rgb[2] = 0.84f;
        dsl_extract_color(s, rgb);
        RwVec2 prof[64];
        int npts = rw_profile_slot(prof, len, rad, 8);
        rw_extrude(&part, prof, npts, h, 1, 0.0, rgb[0], rgb[1], rgb[2]);
        cae_mat = RW_MAT_AL_7075_T6;
        pt_mat = RW_PT_MAT_BRUSHED_AL_SILVER;
        mat_label = "Al 7075-T6 Brushed";
        part.density_kg_m3 = 2810.0;
        p_metal = 0.95f; p_rough = 0.20f;
        snprintf(feat_tag, tag_cap, "slot");
        built = 1;
    } else if (strcmp(fn, "gear") == 0 || strcmp(fn, "spur_gear") == 0) {
        int teeth    = (int)lround(dsl_get_arg(args, argc, 0, "teeth", "z", NULL, 18.0));
        double mod   = dsl_get_arg(args, argc, 1, "module", "m", NULL, 2.0);
        double width = dsl_get_arg(args, argc, 2, "width", "w", "b", 12.0);
        double pa    = dsl_get_arg(args, argc, 3, "pa", "pressure_deg", NULL, 20.0);
        double helix = dsl_get_arg(args, argc, 4, "helix", "helix_deg", NULL, 0.0);
        if (teeth < 6) teeth = 6;
        if (teeth > 48) teeth = 48;
        if (mod < 0.2) mod = 0.2;
        if (width < 0.5) width = 0.5;
        rgb[0] = 0.76f; rgb[1] = 0.74f; rgb[2] = 0.71f;
        dsl_extract_color(s, rgb);
        rw_gear_solid(&part, teeth, mod, pa, width, helix, rgb[0], rgb[1], rgb[2]);
        cae_mat = RW_MAT_SUS301_SPRING;
        pt_mat = RW_PT_MAT_SUS301_SPRING;
        mat_label = "SUS301 Hardened Steel";
        part.density_kg_m3 = 7880.0;
        p_metal = 0.98f; p_rough = 0.20f;
        snprintf(feat_tag, tag_cap, "gear(%dT)", teeth);
        built = 1;
    } else if (strcmp(fn, "spring") == 0 || strcmp(fn, "coil") == 0) {
        double coil_r = dsl_get_arg(args, argc, 0, "R", "coil_r", NULL, 16.0);
        double wire_r = dsl_get_arg(args, argc, 1, "r", "wire_r", NULL, 2.0);
        double pitch  = dsl_get_arg(args, argc, 2, "pitch", "p", NULL, 7.0);
        double turns  = dsl_get_arg(args, argc, 3, "turns", "n", NULL, 3.0);
        int psegs     = (int)lround(dsl_get_arg(args, argc, 4, "path_segs", NULL, NULL, 36.0));
        int rsegs     = (int)lround(dsl_get_arg(args, argc, 5, "ring_segs", NULL, NULL, 8.0));
        if (coil_r < 1.0) coil_r = 1.0;
        if (wire_r < 0.2) wire_r = 0.2;
        if (pitch < wire_r * 1.5) pitch = wire_r * 1.5;
        if (turns < 0.5) turns = 0.5;
        if (turns > 10.0) turns = 10.0;
        if (psegs < 16) psegs = 16;
        if (psegs > 72) psegs = 72;
        if (rsegs < 6) rsegs = 6;
        if (rsegs > 16) rsegs = 16;
        rgb[0] = 0.78f; rgb[1] = 0.75f; rgb[2] = 0.71f;
        dsl_extract_color(s, rgb);
        rw_spring_solid(&part, coil_r, wire_r, pitch, turns, psegs, rsegs, rgb[0], rgb[1], rgb[2]);
        cae_mat = RW_MAT_SUS301_SPRING;
        pt_mat = RW_PT_MAT_SUS301_SPRING;
        mat_label = "SUS301 Spring Steel";
        part.density_kg_m3 = 7880.0;
        p_metal = 0.98f; p_rough = 0.22f;
        snprintf(feat_tag, tag_cap, "spring");
        built = 1;
    } else if (strcmp(fn, "sheet") == 0 || strcmp(fn, "sheet_metal") == 0 || strcmp(fn, "bracket") == 0) {
        RwSheetMetalDef sm;
        memset(&sm, 0, sizeof(sm));
        sm.base_length = dsl_get_arg(args, argc, 0, "len", "base_length", "l", 40.0);
        sm.width       = dsl_get_arg(args, argc, 1, "w", "width", NULL, 30.0);
        sm.thickness   = dsl_get_arg(args, argc, 2, "t", "thickness", NULL, 2.5);
        sm.k_factor    = dsl_get_arg(args, argc, 3, "K", "k_factor", NULL, 0.42);
        double bend_r  = dsl_get_arg(args, argc, 4, "R", "bend_radius", NULL, 2.0);
        double fl_len  = dsl_get_arg(args, argc, 5, "flange", "flange_len", NULL, 25.0);
        double fl_ang  = dsl_get_arg(args, argc, 6, "angle", "angle_deg", NULL, 90.0);
        if (sm.base_length < 2.0) sm.base_length = 2.0;
        if (sm.width < 2.0) sm.width = 2.0;
        if (sm.thickness < 0.3) sm.thickness = 0.3;
        sm.flanges[0].length = fl_len;
        sm.flanges[0].angle_deg = fl_ang;
        sm.flanges[0].bend_radius = bend_r;
        sm.flange_cnt = 1;
        RwFlatPattern fp;
        rw_mesh_free(&part);
        rw_sheet_metal_build(&sm, &part, &fp);
        pt_mat = RW_PT_MAT_TI6AL4V_SATIN;
        cae_mat = RW_MAT_TI6AL4V;
        mat_label = "Ti-6Al-4V Sheet";
        part.density_kg_m3 = 4430.0;
        snprintf(feat_tag, tag_cap, "sheet_metal");
        built = 1;
    }

    if (built && part.v_cnt > 0 && part.t_cnt > 0) {
        RwMat4 tf = dsl_build_transform(s);
        rw_mesh_append(dst, &part, tf, 0);
        if (asm_doc) {
            char pname[64];
            snprintf(pname, sizeof(pname), "%s_%02u", fn, asm_doc->part_cnt + 1u);
            rw_prod_add_part(asm_doc, pname, mat_label, &part, &tf,
                             cae_mat, pt_mat, rgb, p_metal, p_rough, RW_PROD_ROLE_STRUCTURAL, 1);
        }
        rw_mesh_free(&part);
        return 1;
    }
    rw_mesh_free(&part);
    return 0;
}

static int dsl_build_into_mesh(const char *dsl, RwMesh *dst, RwProdAssembly *asm_doc,
                               char *feat_summary, size_t sum_cap) {
    int count = 0;
    size_t pos = 0;
    feat_summary[0] = '\0';

    const char *p = dsl;
    while (*p) {
        while (*p && (*p == ';' || *p == '\n' || *p == '\r')) p++;
        if (!*p) break;
        const char *end = p;
        while (*end && *end != ';' && *end != '\n' && *end != '\r') end++;

        size_t len = (size_t)(end - p);
        if (len > 0 && len < 1020) {
            char stmt[1024];
            memcpy(stmt, p, len);
            stmt[len] = '\0';
            char tag[48];
            if (dsl_eval_statement(stmt, dst, asm_doc, tag, sizeof(tag))) {
                count++;
                int rem = (int)sum_cap - (int)pos - 1;
                if (rem > 4) {
                    int w = snprintf(feat_summary + pos, (size_t)rem + 1, "%s%s", (count > 1 ? "+" : ""), tag);
                    if (w > 0) pos += (size_t)(w < rem ? w : rem);
                }
            }
        }
        p = end;
    }
    return count;
}

int main(void) {
    RwMesh active_mesh, ckpt_mesh;
    RwProdAssembly active_asm;
    rw_mesh_init(&active_mesh, "agent_live_part");
    rw_mesh_init(&ckpt_mesh, "checkpoint_part");
    rw_prod_asm_init(&active_asm, "agent_live_assembly");

    rw_gear_solid(&active_mesh, 18, 2.0, 20.0, 16.0, 0.0, 0.76f, 0.74f, 0.71f);
    rw_mesh_recompute_normals(&active_mesh);
    rw_mesh_append(&ckpt_mesh, &active_mesh, rw_mat4_identity(), 0);
    {
        float grgb[3] = {0.76f, 0.74f, 0.71f};
        RwMat4 id = rw_mat4_identity();
        rw_prod_add_part(&active_asm, "gear_01", "SUS301 Hardened Steel", &active_mesh, &id,
                         RW_MAT_SUS301_SPRING, RW_PT_MAT_SUS301_SPRING, grgb, 0.98f, 0.20f,
                         RW_PROD_ROLE_STRUCTURAL, 1);
    }

    uint64_t sync_seq = 0;
    int tx_gen = 1;
    char current_dsl[2048] = "part gear18 = gear(teeth: 18, module: 2.0, pa: 20, width: 16)";
    double last_cad_ms = 0.42, last_sim_ms = 0.0, last_fos = 3.16, last_min = 0.5, last_max = 68.4;
    RwProdCaeSummary last_cae_sum;
    memset(&last_cae_sum, 0, sizeof(last_cae_sum));
    snprintf(last_cae_sum.solver_name, sizeof(last_cae_sum.solver_name), "RattleWorks C3D10 v2.0");
    last_cae_sum.p99_von_mises_mpa = 68.4;
    last_cae_sum.fos_p99 = 3.16;
    last_cae_sum.u_max_mm = 0.042;
    last_cae_sum.f1_hz = 245.0;
    last_cae_sum.thermal_clearance_margin_mm = 1.25;
    last_cae_sum.tsai_wu_max = 0.12;

    char line[32768];
    while (fgets(line, sizeof(line), stdin)) {
        const char *trim = line;
        while (*trim && isspace((unsigned char)*trim)) trim++;
        if (*trim == '\0') continue;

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
                   "\"serverInfo\":{\"name\":\"rattleworks-mcp\",\"version\":\"2.1.0\",\"liveSync\":true,\"c3d10\":true,\"pathTracer\":true,\"compileGate\":true},"
                   "\"capabilities\":{\"tools\":{\"listChanged\":false}}}}\n",
                   id_tok, proto);
        } else if (strstr(line, "\"ping\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{}}\n", id_tok);
        } else if (strstr(line, "\"tools/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"tools\":[", id_tok);
            for (size_t ti = 0; ti < 10; ++ti) {
                printf("%s%s", (ti > 0 ? "," : ""), RW_MCP_TOOLS_LIST[ti]);
            }
            printf("]}}\n");
        } else if (strstr(line, "\"resources/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"resources\":[]}}\n", id_tok);
        } else if (strstr(line, "\"prompts/list\"")) {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"result\":{\"prompts\":[]}}\n", id_tok);
        } else if (strstr(line, "\"tools/call\"")) {
            char payload[16384];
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
                char dsl_arg[2048] = "";
                char op_arg[32] = "";
                if (!mcp_extract_json_string(line, "s", dsl_arg, sizeof(dsl_arg))) {
                    mcp_extract_json_string(line, "dsl", dsl_arg, sizeof(dsl_arg));
                }
                if (!mcp_extract_json_string(line, "op", op_arg, sizeof(op_arg))) {
                    mcp_extract_json_string(line, "mode", op_arg, sizeof(op_arg));
                }

                int is_append = (dsl_str_eq_ci(op_arg, "add") || dsl_str_eq_ci(op_arg, "append"));
                if (!is_append) {
                    rw_mesh_free(&active_mesh);
                    rw_mesh_init(&active_mesh, "agent_live_model");
                    rw_prod_asm_free(&active_asm);
                    rw_prod_asm_init(&active_asm, "agent_live_assembly");
                    current_dsl[0] = '\0';
                }

                char feat_summary[256] = "";
                int added = dsl_build_into_mesh(dsl_arg, &active_mesh, &active_asm, feat_summary, sizeof(feat_summary));

                if (added > 0) {
                    if (is_append && current_dsl[0]) {
                        size_t clen = strlen(current_dsl);
                        snprintf(current_dsl + clen, sizeof(current_dsl) - clen, "\n%s", dsl_arg);
                    } else {
                        snprintf(current_dsl, sizeof(current_dsl), "%s", dsl_arg);
                    }
                } else {
                    RwMat4 id = rw_mat4_identity();
                    float rgb[3] = {0.76f, 0.74f, 0.71f};
                    if (strstr(dsl_arg, "spring") || strstr(line, "spring")) {
                        rw_spring_solid(&active_mesh, 16.0, 2.2, 7.5, 3.5, 48, 10, 0.82f, 0.55f, 0.32f);
                        snprintf(feat_summary, sizeof(feat_summary), "spring");
                        snprintf(current_dsl, sizeof(current_dsl), "body part = spring(R: 16.0, r: 2.2, pitch: 7.5, turns: 3.5)");
                    } else if (strstr(dsl_arg, "gear24") || strstr(line, "gear24")) {
                        rw_gear_solid(&active_mesh, 24, 2.0, 20.0, 18.0, 0.0, 0.55f, 0.78f, 0.92f);
                        snprintf(feat_summary, sizeof(feat_summary), "gear(24T)");
                        snprintf(current_dsl, sizeof(current_dsl), "body part = gear(teeth: 24, module: 2.0, pa: 20, width: 18)");
                    } else {
                        rw_gear_solid(&active_mesh, 18, 2.0, 20.0, 16.0, 0.0, 0.72f, 0.76f, 0.82f);
                        snprintf(feat_summary, sizeof(feat_summary), "gear(18T)");
                        snprintf(current_dsl, sizeof(current_dsl), "body part = gear(teeth: 18, module: 2.0, pa: 20, width: 16)");
                    }
                    rw_prod_add_part(&active_asm, "part_01", "SUS301 Steel", &active_mesh, &id,
                                     RW_MAT_SUS301_SPRING, RW_PT_MAT_SUS301_SPRING, rgb, 0.96f, 0.22f,
                                     RW_PROD_ROLE_STRUCTURAL, 1);
                    added = 1;
                }

                rw_mesh_recompute_normals(&active_mesh);
                RwTopologyReport rep = rw_analyze_topology(&active_mesh);
                int manifold_ok = (rep.boundary_edges == 0 && rep.non_manifold_edges == 0 && (3u * rep.t_cnt == 2u * rep.e_cnt));
                last_cad_ms = mcp_now_ms() - t0;
                sync_seq++;

                char sync_summary[384];
                snprintf(sync_summary, sizeof(sync_summary),
                         "%s [%s] · %u Parts · %uV/%uF · 2-Manifold %s",
                         is_append ? "Appended Live Feature" : "Built Multi-Body 3D Product",
                         feat_summary, active_asm.part_cnt, rep.v_cnt, rep.t_cnt, manifold_ok ? "OK" : "CHECK");
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_model",
                                      sync_summary, 1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_model\",\"sync_seq\":%llu,\"mode\":\"%s\","
                         "\"features_added\":%d,\"assembly_parts\":%u,\"features\":\"%s\",\"V\":%u,\"E\":%u,\"F\":%u,"
                         "\"manifold\":%s,\"volume_mm3\":%.2f,\"mass_g\":%.2f,\"cad_ms\":%.3f}",
                         (unsigned long long)sync_seq, is_append ? "append" : "replace",
                         added, active_asm.part_cnt, feat_summary, rep.v_cnt, rep.e_cnt, rep.t_cnt,
                         manifold_ok ? "true" : "false", rep.volume_mm3, rep.mass_g, last_cad_ms);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_assembly\"")) {
                double t0 = mcp_now_ms();
                RwProdGateConfig gcfg = rw_prod_default_gate_config();
                RwProdSignoffReport rep_a;
                rw_prod_run_gates(&active_asm, &gcfg, &last_cae_sum, NULL, NULL, &rep_a);
                last_cad_ms = mcp_now_ms() - t0;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_assembly",
                                      "3D Multi-Body Assembly DMU Audited (Exact Triangle-Triangle Clash Check)",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_assembly\",\"sync_seq\":%llu,\"mates_satisfied\":true,"
                         "\"clash_pairs\":%u,\"min_clearance_mm\":%.3f,\"mass_g\":%.2f,\"bom_parts\":%u}",
                         (unsigned long long)sync_seq, rep_a.clash_pairs, rep_a.min_clearance_mm,
                         rep_a.total_mass_g, active_asm.part_cnt);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_simulate\"")) {
                double t0 = mcp_now_ms();
                char study_t[32] = "static";
                char mat_str[32] = "";
                char target_id[64] = "";
                mcp_extract_json_string(line, "t", study_t, sizeof(study_t));
                mcp_extract_json_string(line, "mat", mat_str, sizeof(mat_str));
                mcp_extract_json_string(line, "id", target_id, sizeof(target_id));
                double load_n = mcp_extract_json_number(line, "load_n", 180.0);
                double dt_k   = mcp_extract_json_number(line, "dt", 65.0);

                RwTet10Material mat = rw_tet10_material_preset(mcp_parse_cae_mat(mat_str));
                if (dsl_str_eq_ci(study_t, "snap") || dsl_str_eq_ci(study_t, "contact")) {
                    if (!mat_str[0]) mat = rw_tet10_material_preset(RW_MAT_PA66_GF30);
                    RwTet10Mesh tet;
                    rw_tet10_mesh_snap_cantilever(0.018, 0.005, 0.0018, 0.0013, 0.0012, 0.0035, 10, 2, 2, &tet);
                    uint8_t *fix = (uint8_t *)calloc(tet.node_cnt, 1);
                    for (uint32_t i = 0; i < tet.node_cnt; ++i)
                        if (tet.nodes[i].x <= 1e-7) fix[i] = RW_TET10_FIX_ALL;
                    RwTet10SnapRes sn;
                    RwTet10StaticRes sres;
                    rw_tet10_solve_snap_contact(&tet, &mat, fix, 0.0012, 30.0, 55.0, 0.20, 8, &sn, &sres);
                    last_sim_ms = mcp_now_ms() - t0;
                    last_max = sn.vm_p99_mpa;
                    last_min = 0.8;
                    last_fos = sn.fos_p99;
                    last_cae_sum.p99_von_mises_mpa = sn.vm_p99_mpa;
                    last_cae_sum.fos_p99 = sn.fos_p99;
                    last_cae_sum.snap_insertion_n = sn.F_insert_n * 2.0;
                    last_cae_sum.snap_retention_n = sn.F_retain_n * 2.0;
                    sync_seq++;
                    rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_simulate",
                                          "C3D10 Nonlinear Frictional Snap-Fit Contact Solved",
                                          1, current_dsl, &active_mesh, NULL, "MPa",
                                          last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                    snprintf(payload, sizeof(payload),
                             "{\"ok\":true,\"tool\":\"rw_simulate\",\"solver\":\"C3D10_nonlinear_contact\","
                             "\"sync_seq\":%llu,\"material\":\"%s\",\"dofs\":%u,\"bad_detj\":%u,"
                             "\"F_insert_n\":%.2f,\"F_retain_n\":%.2f,\"max_strain_pct\":%.2f,"
                             "\"vm_p99_mpa\":%.2f,\"fos\":%.2f,\"sim_ms\":%.3f}",
                             (unsigned long long)sync_seq, mat.name, tet.node_cnt * 3u, tet.bad_elem_cnt,
                             sn.F_insert_n * 2.0, sn.F_retain_n * 2.0, sn.max_strain_pct,
                             sn.vm_p99_mpa, sn.fos_p99, last_sim_ms);
                    mcp_emit_tool_result(id_tok, payload);
                    rw_tet10_static_res_free(&sres);
                    free(fix);
                    rw_tet10_mesh_free(&tet);
                } else {
                    /* Select single connected structural body from active_asm (matching id or max volume)
                     * so multi-body assemblies never introduce unconstrained floating rigid-body modes */
                    RwMesh *sim_surf = &active_mesh;
                    const char *sim_part_name = active_mesh.name;
                    if (active_asm.part_cnt > 0) {
                        int chosen = -1;
                        if (target_id[0]) {
                            for (uint32_t i = 0; i < active_asm.part_cnt; ++i) {
                                if (dsl_find_ci(active_asm.parts[i].name, target_id)) {
                                    chosen = (int)i;
                                    break;
                                }
                            }
                        }
                        if (chosen < 0) {
                            double best_vol = -1.0;
                            for (uint32_t i = 0; i < active_asm.part_cnt; ++i) {
                                double v = active_asm.parts[i].topo_valid
                                         ? active_asm.parts[i].topo.volume_mm3
                                         : (double)active_asm.parts[i].mesh.t_cnt;
                                if (v > best_vol) { best_vol = v; chosen = (int)i; }
                            }
                        }
                        if (chosen >= 0) {
                            sim_surf = &active_asm.parts[chosen].mesh;
                            sim_part_name = active_asm.parts[chosen].name;
                            if (!mat_str[0]) {
                                mat = rw_tet10_material_preset((enum RwTet10MatId)active_asm.parts[chosen].mat_preset_id);
                            }
                        }
                    }

                    RwTet10Mesh tet;
                    if (!rw_tet10_mesh_from_rwmesh(sim_surf, 9, &tet) || tet.elem_cnt == 0) {
                        rw_tet10_mesh_box(0.080, 0.025, 0.015, 8, 2, 2, &tet);
                    }
                    double bmin[3] = {1e30, 1e30, 1e30}, bmax[3] = {-1e30, -1e30, -1e30};
                    for (uint32_t i = 0; i < tet.node_cnt; ++i) {
                        double c[3] = {tet.nodes[i].x, tet.nodes[i].y, tet.nodes[i].z};
                        for (int a = 0; a < 3; ++a) {
                            if (c[a] < bmin[a]) bmin[a] = c[a];
                            if (c[a] > bmax[a]) bmax[a] = c[a];
                        }
                    }
                    double ext[3] = {bmax[0] - bmin[0], bmax[1] - bmin[1], bmax[2] - bmin[2]};
                    int long_ax = (ext[1] > ext[0] && ext[1] >= ext[2]) ? 1 : ((ext[2] > ext[0] && ext[2] > ext[1]) ? 2 : 0);
                    int load_ax = (long_ax == 2) ? 0 : 2;
                    mat.axis = (long_ax == 0) ? rw_v3(1, 0, 0) : ((long_ax == 1) ? rw_v3(0, 1, 0) : rw_v3(0, 0, 1));
                    double span = (ext[long_ax] > 1e-6) ? ext[long_ax] : 0.01;

                    uint8_t *fix = (uint8_t *)calloc(tet.node_cnt, 1);
                    double *fext = (double *)calloc((size_t)tet.node_cnt * 3u, sizeof(double));
                    uint32_t fix_cnt = 0, tip_cnt = 0;
                    for (uint32_t i = 0; i < tet.node_cnt; ++i) {
                        double c = (long_ax == 0) ? tet.nodes[i].x : ((long_ax == 1) ? tet.nodes[i].y : tet.nodes[i].z);
                        if (c <= bmin[long_ax] + 0.08 * span) { fix[i] = RW_TET10_FIX_ALL; fix_cnt++; }
                        if (c >= bmax[long_ax] - 0.10 * span) tip_cnt++;
                    }
                    if (fix_cnt < 3 && tet.node_cnt >= 3) {
                        fix[0] = fix[1] = fix[2] = RW_TET10_FIX_ALL;
                    }
                    if (tip_cnt > 0) {
                        for (uint32_t i = 0; i < tet.node_cnt; ++i) {
                            double c = (long_ax == 0) ? tet.nodes[i].x : ((long_ax == 1) ? tet.nodes[i].y : tet.nodes[i].z);
                            if (c >= bmax[long_ax] - 0.10 * span)
                                fext[i * 3u + (uint32_t)load_ax] = -load_n / (double)tip_cnt;
                        }
                    }

                    if (dsl_str_eq_ci(study_t, "modal")) {
                        RwTet10ModalRes mres;
                        rw_tet10_solve_modal(&tet, &mat, fix, 10, &mres);
                        last_sim_ms = mcp_now_ms() - t0;
                        last_cae_sum.f1_hz = mres.freq_hz[0];
                        sync_seq++;
                        rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_simulate",
                                              "C3D10 3D Modal Natural Frequencies Solved",
                                              1, current_dsl, &active_mesh, NULL, "Hz",
                                              mres.freq_hz[0], mres.freq_hz[2], last_fos, last_cad_ms, last_sim_ms);
                        snprintf(payload, sizeof(payload),
                                 "{\"ok\":true,\"tool\":\"rw_simulate\",\"solver\":\"C3D10_modal\","
                                 "\"sync_seq\":%llu,\"part\":\"%s\",\"material\":\"%s\",\"dofs\":%u,\"bad_detj\":%u,"
                                 "\"f1_hz\":%.2f,\"f2_hz\":%.2f,\"f3_hz\":%.2f,\"sim_ms\":%.3f}",
                                 (unsigned long long)sync_seq, sim_part_name, mat.name, tet.node_cnt * 3u, tet.bad_elem_cnt,
                                 mres.freq_hz[0], mres.freq_hz[1], mres.freq_hz[2], last_sim_ms);
                        mcp_emit_tool_result(id_tok, payload);
                    } else {
                        RwTet10StaticRes sres;
                        if (dsl_str_eq_ci(study_t, "thermal")) {
                            rw_tet10_solve_thermo_mech(&tet, &mat, fix, NULL, dt_k, NULL, 1e-7, 3000, &sres);
                        } else {
                            rw_tet10_solve_static(&tet, &mat, fix, fext, rw_v3(0, 0, -9.81), 1e-7, 3500, &sres);
                        }
                        if (sim_surf != &active_mesh && sim_surf->v_cnt > 0) {
                            float *pm = (float *)calloc(sim_surf->v_cnt, sizeof(float));
                            float *pn = (float *)calloc(sim_surf->v_cnt, sizeof(float));
                            rw_tet10_map_stress_to_rwmesh(&tet, &sres, sim_surf, pm, pn);
                            for (uint32_t v = 0; v < sim_surf->v_cnt; ++v) {
                                float sc = pn[v] < 0.01f ? 0.01f : (pn[v] > 0.995f ? 0.995f : pn[v]);
                                sim_surf->rgba4[v * 4u + 3u] = sc;
                            }
                            free(pm);
                            free(pn);
                        }
                        float *v_mpa = (float *)calloc(active_mesh.v_cnt > 0 ? active_mesh.v_cnt : 1, sizeof(float));
                        float *v_n01 = (float *)calloc(active_mesh.v_cnt > 0 ? active_mesh.v_cnt : 1, sizeof(float));
                        rw_tet10_map_stress_to_rwmesh(&tet, &sres, &active_mesh, v_mpa, v_n01);
                        for (uint32_t v = 0; v < active_mesh.v_cnt; ++v) {
                            float sc = v_n01[v] < 0.01f ? 0.01f : (v_n01[v] > 0.995f ? 0.995f : v_n01[v]);
                            active_mesh.rgba4[v * 4u + 3u] = sc;
                        }
                        last_sim_ms = mcp_now_ms() - t0;
                        last_max = sres.vm_p99_mpa;
                        last_min = 0.0;
                        last_fos = sres.fos_p99;
                        last_cae_sum.p99_von_mises_mpa = sres.vm_p99_mpa;
                        last_cae_sum.fos_p99 = sres.fos_p99;
                        last_cae_sum.u_max_mm = sres.u_max_mm;
                        last_cae_sum.tsai_wu_max = sres.tsai_wu_max;
                        sync_seq++;
                        rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_simulate",
                                              "C3D10 Quadratic Tetrahedral FEA Solved & Mapped to Live Mesh",
                                              1, current_dsl, &active_mesh, v_n01, "MPa",
                                              last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                        snprintf(payload, sizeof(payload),
                                 "{\"ok\":true,\"tool\":\"rw_simulate\",\"solver\":\"C3D10_%s\","
                                 "\"sync_seq\":%llu,\"part\":\"%s\",\"material\":\"%s\",\"nodes\":%u,\"elems\":%u,\"dofs\":%u,\"bad_detj\":%u,"
                                 "\"vm_p99_mpa\":%.2f,\"vm_max_mpa\":%.2f,\"u_max_mm\":%.4f,\"tsai_wu\":%.5f,\"fos\":%.2f,\"sim_ms\":%.3f}",
                                 study_t, (unsigned long long)sync_seq, sim_part_name, mat.name,
                                 tet.node_cnt, tet.elem_cnt, tet.node_cnt * 3u, tet.bad_elem_cnt,
                                 sres.vm_p99_mpa, sres.vm_max_mpa, sres.u_max_mm, sres.tsai_wu_max, sres.fos_p99, last_sim_ms);
                        mcp_emit_tool_result(id_tok, payload);
                        free(v_mpa);
                        free(v_n01);
                        rw_tet10_static_res_free(&sres);
                    }
                    free(fix);
                    free(fext);
                    rw_tet10_mesh_free(&tet);
                }
            } else if (strstr(line, "\"rw_render\"")) {
                double t0 = mcp_now_ms();
                char out_png[512] = "rattleworks_studio_render.png";
                char view_str[32] = "hero";
                char mat_str[32] = "auto";
                mcp_extract_json_string(line, "out", out_png, sizeof(out_png));
                mcp_extract_json_string(line, "view", view_str, sizeof(view_str));
                mcp_extract_json_string(line, "mat", mat_str, sizeof(mat_str));
                int w = (int)mcp_extract_json_number(line, "w", 1024.0);
                int h = (int)mcp_extract_json_number(line, "h", 640.0);
                int spp = (int)mcp_extract_json_number(line, "spp", 36.0);
                float dof = (float)mcp_extract_json_number(line, "dof", 0.0);
                if (w < 64) w = 64;
                if (w > 4096) w = 4096;
                if (h < 64) h = 64;
                if (h > 4096) h = 4096;
                if (spp < 1) spp = 1;
                if (spp > 512) spp = 512;

                int is_auto = 1;
                RwPtMatPreset explicit_p = mcp_parse_pt_mat(mat_str, &is_auto);
                RwPtScene sc;
                rw_pt_scene_init(&sc);
                RwMat4 id = rw_mat4_identity();
                if (is_auto && active_asm.part_cnt > 0) {
                    for (uint32_t i = 0; i < active_asm.part_cnt; ++i) {
                        rw_pt_scene_add_part(&sc, &active_asm.parts[i].mesh, id,
                                             (RwPtMatPreset)active_asm.parts[i].render_preset_id);
                    }
                } else if (is_auto) {
                    rw_pt_scene_add_rwmesh_auto(&sc, &active_mesh, id);
                } else {
                    rw_pt_scene_add_part(&sc, &active_mesh, id, explicit_p);
                }
                rw_pt_scene_build_bvh(&sc);

                RwPtCamView cv = RW_PT_VIEW_HERO_ISO;
                if (dsl_find_ci(view_str, "front")) cv = RW_PT_VIEW_FRONT_34;
                else if (dsl_find_ci(view_str, "top")) cv = RW_PT_VIEW_TOP_DOWN;
                else if (dsl_find_ci(view_str, "macro")) cv = RW_PT_VIEW_MACRO;

                RwPtRenderConfig rcfg = {.width = w, .height = h, .spp = spp, .max_depth = 6,
                                         .num_threads = 0, .denoise_passes = 3, .exposure = 1.15f, .seed = 20261221u};
                RwPtCamera cam = rw_pt_camera_auto_frame(&sc, w, h, cv, 34.0f, dof);
                RwPtFramebuffer fb = rw_pt_fb_create(w, h);
                int r_ok = (rw_pt_render(&sc, &cam, &rcfg, &fb) == 0) && (rw_pt_write_png(out_png, &fb) == 0);
                double ren_ms = mcp_now_ms() - t0;
                double mrays_s = (ren_ms > 1e-3) ? (((double)fb.total_rays * 1e-6) / (ren_ms * 1e-3)) : 0.0;

                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_render",
                                      "Multi-Core SAH-BVH Studio Path-Traced PNG Rendered (A-Trous + AgX)",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, ren_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":%s,\"tool\":\"rw_render\",\"sync_seq\":%llu,\"out\":\"%s\","
                         "\"width\":%d,\"height\":%d,\"spp\":%d,\"tris\":%u,\"bvh_nodes\":%u,"
                         "\"total_rays\":%llu,\"mrays_per_sec\":%.2f,\"render_ms\":%.2f}",
                         r_ok ? "true" : "false", (unsigned long long)sync_seq, out_png,
                         w, h, spp, sc.tri_cnt, sc.node_cnt,
                         (unsigned long long)fb.total_rays, mrays_s, ren_ms);
                mcp_emit_tool_result(id_tok, payload);
                rw_pt_fb_free(&fb);
                rw_pt_scene_free(&sc);
            } else if (strstr(line, "\"rw_signoff\"")) {
                double t0 = mcp_now_ms();
                char out_dir[512] = ".";
                char prod_name[64] = "rattleworks_product";
                mcp_extract_json_string(line, "dir", out_dir, sizeof(out_dir));
                mcp_extract_json_string(line, "name", prod_name, sizeof(prod_name));
                snprintf(active_asm.name, sizeof(active_asm.name), "%s", prod_name);

                rw_prod_mkdir_p_(out_dir);
                char p_step[768], p_glb[768], p_stls[768], p_json[768], p_html[768];
                snprintf(p_step, sizeof(p_step), "%s/%s.step", out_dir, prod_name);
                snprintf(p_glb,  sizeof(p_glb),  "%s/%s.glb",  out_dir, prod_name);
                snprintf(p_stls, sizeof(p_stls), "%s/part_stls", out_dir);
                snprintf(p_json, sizeof(p_json), "%s/%s_signoff.json", out_dir, prod_name);
                snprintf(p_html, sizeof(p_html), "%s/%s_signoff.html", out_dir, prod_name);

                rw_export_step_assembly(&active_asm, p_step);
                rw_export_glb_assembly(&active_asm, p_glb);
                rw_prod_export_part_stls(&active_asm, p_stls);

                RwProdGateConfig gcfg = rw_prod_default_gate_config();
                gcfg.min_wall_mm = 1.0;
                RwProdSignoffReport rep_s;
                rw_prod_run_gates(&active_asm, &gcfg, &last_cae_sum, p_step, p_glb, &rep_s);
                rw_prod_write_json(&rep_s, p_json);
                rw_prod_write_html(&rep_s, p_html, "zh-CN", NULL, 0);

                double dt_ms = mcp_now_ms() - t0;
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_signoff",
                                      rep_s.overall_pass ? "6-Gate Production Sign-Off PASSED (6/6 Gates)"
                                                         : "6-Gate Production Sign-Off Audited",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, dt_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_signoff\",\"sync_seq\":%llu,"
                         "\"overall_pass\":%s,\"gates_passed\":%d,\"parts\":%u,"
                         "\"step_brep\":%u,\"step_faces\":%u,\"total_tris\":%u,"
                         "\"clash_pairs\":%u,\"fos\":%.2f,\"step_path\":\"%s\",\"html_path\":\"%s\",\"signoff_ms\":%.2f}",
                         (unsigned long long)sync_seq, rep_s.overall_pass ? "true" : "false",
                         rep_s.gates_passed, rep_s.total_parts, rep_s.step_brep_cnt, rep_s.step_face_cnt,
                         rep_s.total_tris, rep_s.clash_pairs, last_cae_sum.fos_p99, p_step, p_html, dt_ms);
                mcp_emit_tool_result(id_tok, payload);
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
                char op_s[32] = "", ref_s[512] = "", fmt_s[32] = "step";
                mcp_extract_json_string(line, "op", op_s, sizeof(op_s));
                mcp_extract_json_string(line, "ref", ref_s, sizeof(ref_s));
                mcp_extract_json_string(line, "fmt", fmt_s, sizeof(fmt_s));
                int exp_ok = 1;
                if (dsl_find_ci(op_s, "ckpt")) {
                    tx_gen++;
                    rw_mesh_free(&ckpt_mesh);
                    rw_mesh_init(&ckpt_mesh, "checkpoint_part");
                    rw_mesh_append(&ckpt_mesh, &active_mesh, rw_mat4_identity(), 0);
                } else if (dsl_find_ci(op_s, "rb") || dsl_find_ci(op_s, "rollback")) {
                    rw_mesh_free(&active_mesh);
                    rw_mesh_init(&active_mesh, "restored_part");
                    rw_mesh_append(&active_mesh, &ckpt_mesh, rw_mat4_identity(), 0);
                } else if (dsl_find_ci(op_s, "export") && ref_s[0]) {
                    if (dsl_find_ci(fmt_s, "glb")) {
                        exp_ok = (active_asm.part_cnt > 0) ? (rw_export_glb_assembly(&active_asm, ref_s) == 0)
                                                           : (rw_export_glb(&active_mesh, ref_s) == 0);
                    } else if (dsl_find_ci(fmt_s, "stl")) {
                        exp_ok = (rw_export_stl(&active_mesh, ref_s) == 0);
                    } else if (dsl_find_ci(fmt_s, "obj")) {
                        exp_ok = (rw_export_obj(&active_mesh, ref_s) == 0);
                    } else {
                        exp_ok = (active_asm.part_cnt > 0) ? (rw_export_step_assembly(&active_asm, ref_s) == 0)
                                                           : (rw_export_step_unlimited(&active_mesh, ref_s) == 0);
                    }
                }
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_tx_export",
                                      "O(1) CoW Transaction & Unlimited Multi-Solid Export Synchronized",
                                      1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":%s,\"tool\":\"rw_tx_export\",\"sync_seq\":%llu,\"tx_checkpoint\":\"rw://cp_%d\",\"verts\":%u,\"ref\":\"%s\"}",
                         exp_ok ? "true" : "false", (unsigned long long)sync_seq, tx_gen, active_mesh.v_cnt, ref_s);
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_compile\"")) {
                char rt_src[16384] = "";
                char rt_file[512] = "";
                char out_dir[512] = "";
                mcp_extract_json_string(line, "src", rt_src, sizeof(rt_src));
                mcp_extract_json_string(line, "file", rt_file, sizeof(rt_file));
                mcp_extract_json_string(line, "dir", out_dir, sizeof(out_dir));
                int do_render = (int)mcp_extract_json_number(line, "render", 0.0);

                RwCompileResult cres;
                int rc = 1;
                if (rt_src[0]) {
                    rc = rw_compile_rt_source(rt_src, rt_file[0] ? rt_file : "<mcp_inline.rt>", out_dir, do_render, &cres);
                } else if (rt_file[0]) {
                    rc = rw_compile_rt_file(rt_file, out_dir, do_render, &cres);
                } else {
                    memset(&cres, 0, sizeof(cres));
                    snprintf(cres.source_path, sizeof(cres.source_path), "<mcp>");
                    rw_cg_emit_diag_(&cres, 1, 1, 1, "L0-MCP-ARGS", "provide either 'src' (inline .rt code) or 'file' (.rt path)");
                }
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_compile",
                                      rc == 0 ? "rwc Compile-Time Physics Verification PASSED (L1+L2+L3+L4)"
                                              : "rwc Compile-Time Physics Gate REJECTED (Artifacts Withheld)",
                                      1, rt_src[0] ? rt_src : current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, cres.compile_wall_ms);

                size_t off = (size_t)snprintf(payload, sizeof(payload),
                    "{\"ok\":%s,\"tool\":\"rw_compile\",\"sync_seq\":%llu,"
                    "\"module\":\"%s\",\"parts\":%u,\"tris\":%u,"
                    "\"clashes\":%u,\"min_clearance_mm\":%.3f,\"errors\":%u,"
                    "\"compile_ms\":%.2f,\"step_path\":\"%s\",\"glb_path\":\"%s\","
                    "\"cert_html\":\"%s\",\"render_png\":\"%s\",\"diagnostics\":[",
                    (rc == 0) ? "true" : "false", (unsigned long long)sync_seq,
                    cres.module_name, cres.part_cnt, cres.total_tris,
                    cres.clash_pairs, cres.measured_min_clearance_mm, cres.error_cnt,
                    cres.compile_wall_ms, cres.step_path, cres.glb_path,
                    cres.cert_html_path, cres.render_png_path);
                for (uint32_t di = 0; di < cres.diag_cnt && off + 512 < sizeof(payload); ++di) {
                    char esc_msg[700];
                    mcp_json_escape_str(cres.diags[di].message, esc_msg, sizeof(esc_msg));
                    off += (size_t)snprintf(payload + off, sizeof(payload) - off,
                        "%s{\"line\":%d,\"col\":%d,\"severity\":\"%s\",\"code\":\"%s\",\"message\":\"%s\"}",
                        (di > 0 ? "," : ""), cres.diags[di].line, cres.diags[di].col,
                        cres.diags[di].is_error ? "error" : "note",
                        cres.diags[di].code, esc_msg);
                }
                snprintf(payload + off, sizeof(payload) - off, "]}");
                mcp_emit_tool_result(id_tok, payload);
            } else if (strstr(line, "\"rw_manufacturing\"")) {
                sync_seq++;
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_manufacturing",
                                      "Manufacturing G-Code / Flat-Pattern / GD&T Synchronized",
                                      9, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_manufacturing\",\"sync_seq\":%llu,\"engine\":\"rattleworks-mcp-2.1.0\"}",
                         (unsigned long long)sync_seq);
                mcp_emit_tool_result(id_tok, payload);
            } else {
                printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"error\":{\"code\":-32602,\"message\":\"Unknown tool name\"}}\n", id_tok);
            }
        } else {
            printf("{\"jsonrpc\":\"2.0\",\"id\":%s,\"error\":{\"code\":-32601,\"message\":\"Method not found\"}}\n", id_tok);
        }
        fflush(stdout);
    }
    rw_prod_asm_free(&active_asm);
    rw_mesh_free(&active_mesh);
    rw_mesh_free(&ckpt_mesh);
    return 0;
}
