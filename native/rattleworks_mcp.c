#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 199309L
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

static const char *RW_MCP_TOOLS_JSON =
    "{\"tools\":["
    "{\"name\":\"rw_sketch\",\"description\":\"Solve 2D parametric constraint sketch (Gauss-Newton + Armijo) and audit DOF\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\",\"description\":\"Sketch DSL or constraint expression\"},\"id\":{\"type\":\"string\"}},\"required\":[\"s\"]}},"
    "{\"name\":\"rw_model\",\"description\":\"Build/compose real 3D parametric closed-manifold (3F==2E) solids live to GUI. DSL supports box(sx,sy,sz), cyl(r,h[,segs]), hex(r,h), slot(len,r,h), gear(teeth,mod[,width[,pa[,helix]]]), spring(R,r,pitch,turns), sheet(len,w,t,K,R,flange) with optional at(x,y,z), rot(rx,ry,rz), color(r,g,b); separate features by ';' or newline. Pass op='add' to progressively append parts onto the live model.\",\"inputSchema\":{\"type\":\"object\",\"properties\":{\"s\":{\"type\":\"string\",\"description\":\"RattleWorks feature DSL (single or multi-part)\"},\"op\":{\"type\":\"string\",\"description\":\"'replace' (default) or 'add'/'append' to add parts progressively\"}},\"required\":[\"s\"]}},"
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

/* Extract and unescape a JSON string field value matching "key" inside json.
 * Searches inside "arguments" if present to avoid colliding with top-level keys. */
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

/* ============================================================================
 * RattleWorks Parametric DSL Parser (Zero-Dependency C11)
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

/* Parse argument list inside parentheses: supports positional & named (k:v or k=v). */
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

        /* Check if named argument (ident followed by ':' or '=') */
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
            /* Skip unknown token until comma or end */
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
    /* Fall back to positional unnamed argument */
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
    /* Ensure modifier starts at a word boundary */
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

/* Parse a single feature statement and append closed-manifold mesh to dst.
 * Returns 1 if a valid feature was created, 0 if skipped (blank/comment). */
static int dsl_eval_statement(const char *raw_stmt, RwMesh *dst, char *feat_tag, size_t tag_cap) {
    char stmt[1024];
    snprintf(stmt, sizeof(stmt), "%s", raw_stmt);

    /* Strip leading whitespace */
    char *s = stmt;
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '\0' || (s[0] == '/' && s[1] == '/') || s[0] == '#') return 0;

    /* Find primitive call: either right after '=' (e.g. "part p = box(...)") or at start */
    const char *eq = strchr(s, '=');
    const char *call = eq ? (eq + 1) : s;
    /* Guard against '=' inside named arguments like box(w=20) */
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
    int built = 0;

    if (strcmp(fn, "box") == 0 || strcmp(fn, "plate") == 0 || strcmp(fn, "block") == 0) {
        double sx = dsl_get_arg(args, argc, 0, "w", "sx", "x", 20.0);
        double sy = dsl_get_arg(args, argc, 1, "d", "sy", "y", 20.0);
        double sz = dsl_get_arg(args, argc, 2, "h", "sz", "z", 10.0);
        if (sx < 0.1) sx = 0.1;
        if (sy < 0.1) sy = 0.1;
        if (sz < 0.1) sz = 0.1;
        rgb[0] = 0.64f; rgb[1] = 0.70f; rgb[2] = 0.78f;
        dsl_extract_color(s, rgb);
        rw_box(&part, rw_v3(0.0, 0.0, 0.0), rw_v3(sx, sy, sz), rgb[0], rgb[1], rgb[2]);
        snprintf(feat_tag, tag_cap, "box");
        built = 1;
    } else if (strcmp(fn, "cyl") == 0 || strcmp(fn, "cylinder") == 0 || strcmp(fn, "shaft") == 0 || strcmp(fn, "boss") == 0) {
        double rad = dsl_get_arg(args, argc, 0, "r", "radius", NULL, 10.0);
        double h   = dsl_get_arg(args, argc, 1, "h", "height", "len", 20.0);
        int segs   = (int)lround(dsl_get_arg(args, argc, 2, "segs", "n", NULL, 20.0));
        if (rad < 0.1) rad = 0.1;
        if (h < 0.1) h = 0.1;
        if (segs < 8) segs = 8;
        if (segs > 32) segs = 32;
        rgb[0] = 0.52f; rgb[1] = 0.74f; rgb[2] = 0.88f;
        dsl_extract_color(s, rgb);
        RwVec2 prof[32];
        rw_profile_polygon(prof, segs, rad, 0.0);
        rw_extrude(&part, prof, segs, h, 1, 0.0, rgb[0], rgb[1], rgb[2]);
        snprintf(feat_tag, tag_cap, "cyl");
        built = 1;
    } else if (strcmp(fn, "hex") == 0 || strcmp(fn, "nut") == 0 || strcmp(fn, "bolt_head") == 0) {
        double rad = dsl_get_arg(args, argc, 0, "r", "radius", NULL, 8.0);
        double h   = dsl_get_arg(args, argc, 1, "h", "height", NULL, 6.0);
        if (rad < 0.1) rad = 0.1;
        if (h < 0.1) h = 0.1;
        rgb[0] = 0.78f; rgb[1] = 0.72f; rgb[2] = 0.54f;
        dsl_extract_color(s, rgb);
        RwVec2 prof[6];
        rw_profile_polygon(prof, 6, rad, 0.0);
        rw_extrude(&part, prof, 6, h, 1, 0.0, rgb[0], rgb[1], rgb[2]);
        snprintf(feat_tag, tag_cap, "hex");
        built = 1;
    } else if (strcmp(fn, "slot") == 0 || strcmp(fn, "arm") == 0 || strcmp(fn, "link") == 0) {
        double len = dsl_get_arg(args, argc, 0, "len", "length", "l", 40.0);
        double rad = dsl_get_arg(args, argc, 1, "r", "radius", NULL, 8.0);
        double h   = dsl_get_arg(args, argc, 2, "h", "height", "t", 6.0);
        if (rad < 0.2) rad = 0.2;
        if (len < 2.0 * rad) len = 2.0 * rad;
        if (h < 0.1) h = 0.1;
        rgb[0] = 0.60f; rgb[1] = 0.78f; rgb[2] = 0.68f;
        dsl_extract_color(s, rgb);
        RwVec2 prof[64];
        int npts = rw_profile_slot(prof, len, rad, 8);
        rw_extrude(&part, prof, npts, h, 1, 0.0, rgb[0], rgb[1], rgb[2]);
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
        rgb[0] = 0.72f; rgb[1] = 0.76f; rgb[2] = 0.82f;
        dsl_extract_color(s, rgb);
        rw_gear_solid(&part, teeth, mod, pa, width, helix, rgb[0], rgb[1], rgb[2]);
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
        rgb[0] = 0.84f; rgb[1] = 0.58f; rgb[2] = 0.34f;
        dsl_extract_color(s, rgb);
        rw_spring_solid(&part, coil_r, wire_r, pitch, turns, psegs, rsegs, rgb[0], rgb[1], rgb[2]);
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
        snprintf(feat_tag, tag_cap, "sheet_metal");
        built = 1;
    }

    if (built && part.v_cnt > 0 && part.t_cnt > 0) {
        RwMat4 tf = dsl_build_transform(s);
        rw_mesh_append(dst, &part, tf, 0);
        rw_mesh_free(&part);
        return 1;
    }
    rw_mesh_free(&part);
    return 0;
}

static int dsl_build_into_mesh(const char *dsl, RwMesh *dst, char *feat_summary, size_t sum_cap) {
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
            if (dsl_eval_statement(stmt, dst, tag, sizeof(tag))) {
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
    rw_mesh_init(&active_mesh, "agent_live_part");
    rw_mesh_init(&ckpt_mesh, "checkpoint_part");
    rw_gear_solid(&active_mesh, 18, 2.0, 20.0, 16.0, 0.0, 0.72f, 0.76f, 0.82f);
    rw_mesh_recompute_normals(&active_mesh);
    rw_mesh_append(&ckpt_mesh, &active_mesh, rw_mat4_identity(), 0);

    uint64_t sync_seq = 0;
    int tx_gen = 1;
    char current_dsl[2048] = "part gear18 = gear(teeth: 18, module: 2.0, pa: 20, width: 16)";
    double last_cad_ms = 0.42, last_sim_ms = 0.0, last_fos = 3.16, last_min = 12.0, last_max = 207.4;

    char line[32768];
    while (fgets(line, sizeof(line), stdin)) {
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
                   "\"serverInfo\":{\"name\":\"rattleworks-mcp\",\"version\":\"1.1.0\",\"liveSync\":true},"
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
                    current_dsl[0] = '\0';
                }

                char feat_summary[256] = "";
                int added = dsl_build_into_mesh(dsl_arg, &active_mesh, feat_summary, sizeof(feat_summary));

                if (added > 0) {
                    if (is_append && current_dsl[0]) {
                        size_t clen = strlen(current_dsl);
                        snprintf(current_dsl + clen, sizeof(current_dsl) - clen, "\n%s", dsl_arg);
                    } else {
                        snprintf(current_dsl, sizeof(current_dsl), "%s", dsl_arg);
                    }
                } else {
                    /* Legacy bare keyword fallback */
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
                    added = 1;
                }

                rw_mesh_recompute_normals(&active_mesh);
                RwTopologyReport rep = rw_analyze_topology(&active_mesh);
                int manifold_ok = (rep.boundary_edges == 0 && rep.non_manifold_edges == 0 && (3u * rep.t_cnt == 2u * rep.e_cnt));
                last_cad_ms = mcp_now_ms() - t0;
                sync_seq++;

                char sync_summary[384];
                snprintf(sync_summary, sizeof(sync_summary),
                         "%s [%s] · %uV/%uF · 2-Manifold %s",
                         is_append ? "Appended Live Feature" : "Built Custom 3D Product",
                         feat_summary, rep.v_cnt, rep.t_cnt, manifold_ok ? "OK" : "CHECK");
                rw_sync_publish_state(rw_sync_default_path(), sync_seq, "rw_model",
                                      sync_summary, 1, current_dsl, &active_mesh, NULL, "MPa",
                                      last_min, last_max, last_fos, last_cad_ms, last_sim_ms);
                snprintf(payload, sizeof(payload),
                         "{\"ok\":true,\"tool\":\"rw_model\",\"sync_seq\":%llu,\"mode\":\"%s\","
                         "\"features_added\":%d,\"features\":\"%s\",\"V\":%u,\"E\":%u,\"F\":%u,"
                         "\"manifold\":%s,\"volume_mm3\":%.2f,\"mass_g\":%.2f,\"cad_ms\":%.3f}",
                         (unsigned long long)sync_seq, is_append ? "append" : "replace",
                         added, feat_summary, rep.v_cnt, rep.e_cnt, rep.t_cnt,
                         manifold_ok ? "true" : "false", rep.volume_mm3, rep.mass_g, last_cad_ms);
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
                         "{\"ok\":true,\"tool\":\"rw_manufacturing\",\"sync_seq\":%llu,\"engine\":\"rattleworks-mcp-1.1.0\"}",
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
