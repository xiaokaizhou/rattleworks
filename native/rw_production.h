#ifndef RW_PRODUCTION_H
#define RW_PRODUCTION_H

/* ============================================================================
 * rw_production.h — RattleWorks Zero-Dependency C11 Single-Header
 *   - Multi-Part Assembly Container (up to 128 named parts)
 *   - Unlimited ISO 10303-21 STEP AP214 Single- & Multi-Solid Exporter
 *   - Multi-Node / Multi-Material glTF 2.0 Binary (.glb) Exporter
 *   - Per-Part Watertight Binary STL Exporter
 *   - Automated 6-Gate Production CAE & DMU Sign-Off Pipeline
 *   - Bilingual (zh-CN / en-US) Metrology JSON & HTML Sign-Off Certificate
 *
 * Compile: gcc -std=c11 -O3 -Wall -Wextra -Wpedantic -Werror ... -lm
 * Requires: rw_types.h in include path (no external dependencies).
 * ============================================================================ */

#include "rw_types.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32)
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * 1. Constants & Role Flags
 * ============================================================================ */

#define RW_PROD_MAX_PARTS 128u

#define RW_PROD_ROLE_STRUCTURAL    (1u << 0)
#define RW_PROD_ROLE_OPAQUE_SHIELD (1u << 1)
#define RW_PROD_ROLE_CLIP          (1u << 2)
#define RW_PROD_ROLE_DRIVE         (1u << 3)
#define RW_PROD_ROLE_SEAM_MATE     (1u << 4)

#define RW_PROD_GATE_COUNT 6

/* ============================================================================
 * 2. Core Data Structures
 * ============================================================================ */

typedef struct {
    char name[64];
    char material_name[48];
    RwMesh mesh;                 /* Stored in assembly world coordinates (mm) */
    int mat_preset_id;           /* CAE material ID */
    int render_preset_id;        /* Render material ID */
    float color_rgb[3];          /* Linear/display sRGB [0..1] */
    float metallic;              /* PBR metallic [0..1] */
    float roughness;             /* PBR roughness [0..1] */
    uint32_t role_flags;         /* Bitmask of RW_PROD_ROLE_* */
    int allow_mate_touch;        /* Non-zero shared bitmask allows mating contact */
    RwTopologyReport topo;       /* Populated by Gate 1 / topology audit */
    int topo_valid;              /* 1 if topo is populated */
} RwProdPart;

typedef struct {
    char name[64];
    RwProdPart parts[RW_PROD_MAX_PARTS];
    uint32_t part_cnt;
} RwProdAssembly;

typedef struct {
    char code[32];
    char name[64];
    int passed;                  /* 1 = PASS, 0 = FAIL */
    double measured;
    double limit;
    char unit[24];
    char detail[256];
} RwProdGateResult;

typedef struct {
    /* Gate 2: DMU Interference */
    double min_clearance_mm;     /* Minimum required clearance between non-mating parts */
    double clash_tol_mm;         /* Geometric tolerance for triangle overlap */

    /* Gate 3: Optical Envelope Seal */
    int check_aperture_seal;     /* 1 = ray-cast aperture seal, 0 = bounding envelope check */
    double aperture_min[2];      /* Target aperture [x_min, y_min] (mm) */
    double aperture_max[2];      /* Target aperture [x_max, y_max] (mm) */
    double aperture_ray_z;       /* Ray origin Z (0.0 => auto bmax.z + 50 mm) */
    double min_coverage_pct;     /* Default: 99.9% */
    int ray_grid_n;              /* Default: 120 (120x120 = 14,400 rays) */
    double max_envelope_mm[3];   /* Used when check_aperture_seal == 0 */

    /* Gate 4: DFM & Packaging */
    double min_wall_mm;          /* Minimum allowed part bounding thickness (mm) */
    int check_spring;            /* 1 = validate spring index C = D/d */
    double spring_mean_dia_mm;
    double spring_wire_dia_mm;
    double spring_c_min;         /* Default: 4.0 */
    double spring_c_max;         /* Default: 12.0 */
    int check_kd_carton;         /* 1 = evaluate Knock-Down carton vs deployed */
    double kd_carton_mm[3];      /* KD carton outer dimensions [L, W, H] (mm) */
    double min_kd_reduction_pct; /* Minimum required volume reduction (%) */

    /* Gate 5: Multiphysics CAE Sign-Off */
    double min_fos;              /* Default: 1.50 */
    double max_deflection_mm;    /* Default: 5.0 (e.g. L/300) */
    double min_modal_hz;         /* Default: 25.0 Hz */
    double max_tsai_wu;          /* Default: 1.0 */
    int require_thermal_clearance; /* 1 = require thermal_clearance_margin_mm > 0 */
} RwProdGateConfig;

typedef struct {
    char solver_name[48];
    double p99_von_mises_mpa;
    double fos_p99;
    double u_max_mm;
    double f1_hz;
    double thermal_stress_mpa;
    double thermal_clearance_margin_mm;
    double snap_insertion_n;
    double snap_retention_n;
    double tsai_wu_max;
} RwProdCaeSummary;

typedef struct {
    char name[64];
    char material_name[48];
    uint32_t v_cnt;
    uint32_t e_cnt;
    uint32_t t_cnt;
    uint32_t boundary_edges;
    uint32_t non_manifold_edges;
    int manifold_eq_ok;          /* 1 if 3*F == 2*E */
    double volume_mm3;
    double density_kg_m3;
    double mass_g;
    int passed;
} RwProdBomRow;

typedef struct {
    char assembly_name[64];
    char timestamp_utc[32];

    RwProdGateResult gates[RW_PROD_GATE_COUNT];
    int gates_passed;
    int overall_pass;            /* 1 if all 6 gates pass */

    /* Assembly aggregates */
    uint32_t total_parts;
    uint32_t total_verts;
    uint32_t total_edges;
    uint32_t total_tris;
    double total_volume_mm3;
    double total_mass_g;

    /* Gate 2: DMU details */
    uint32_t clash_pairs;
    uint32_t clash_tri_hits;
    double min_clearance_mm;

    /* Gate 3: Optical details */
    uint32_t ray_total;
    uint32_t ray_hit;
    uint32_t ray_leak;
    double coverage_pct;
    double leak_area_mm2;

    /* Gate 4: DFM details */
    double min_part_thickness_mm;
    double spring_index;
    double deployed_vol_l;
    double kd_vol_l;
    double kd_reduction_pct;

    /* Gate 5: CAE snapshot */
    RwProdCaeSummary cae;

    /* Gate 6: STEP & GLB round-trip details */
    uint32_t step_brep_cnt;
    uint32_t step_face_cnt;
    int step_has_end_marker;
    uint64_t step_file_bytes;
    uint32_t glb_magic;
    uint32_t glb_version;
    uint32_t glb_declared_len;
    uint64_t glb_file_bytes;
    int glb_json_aligned;
    int glb_bin_aligned;

    /* Per-part BOM snapshot */
    RwProdBomRow bom[RW_PROD_MAX_PARTS];
    uint32_t bom_cnt;
} RwProdSignoffReport;

/* ============================================================================
 * 3. Internal Math, String & Memory Helpers
 * ============================================================================ */

static inline void rw_prod_copy_str_(char *dst, size_t cap, const char *src) {
    if (!dst || cap == 0) return;
    if (!src) { dst[0] = '\0'; return; }
    size_t len = strlen(src);
    if (len >= cap) len = cap - 1;
    memcpy(dst, src, len);
    dst[len] = '\0';
}

static inline void rw_prod_sanitize_ident_(char *dst, size_t cap, const char *src) {
    if (!dst || cap == 0) return;
    if (!src || !src[0]) {
        rw_prod_copy_str_(dst, cap, "part");
        return;
    }
    size_t j = 0;
    for (size_t i = 0; src[i] && j + 1 < cap; ++i) {
        unsigned char c = (unsigned char)src[i];
        if (isalnum(c) || c == '_' || c == '-') dst[j++] = (char)c;
        else dst[j++] = '_';
    }
    dst[j] = '\0';
}

static inline void rw_prod_sanitize_step_str_(char *dst, size_t cap, const char *src) {
    if (!dst || cap == 0) return;
    if (!src) { dst[0] = '\0'; return; }
    size_t j = 0;
    for (size_t i = 0; src[i] && j + 1 < cap; ++i) {
        unsigned char c = (unsigned char)src[i];
        if (c == '\'' || c == '\\') dst[j++] = '_';
        else if (c >= 32 && c < 127) dst[j++] = (char)c;
        else dst[j++] = '_';
    }
    dst[j] = '\0';
}

static inline void rw_prod_write_json_str_(FILE *fp, const char *s) {
    fputc('"', fp);
    if (s) {
        for (size_t i = 0; s[i]; ++i) {
            unsigned char c = (unsigned char)s[i];
            if (c == '"') fputs("\\\"", fp);
            else if (c == '\\') fputs("\\\\", fp);
            else if (c == '\b') fputs("\\b", fp);
            else if (c == '\f') fputs("\\f", fp);
            else if (c == '\n') fputs("\\n", fp);
            else if (c == '\r') fputs("\\r", fp);
            else if (c == '\t') fputs("\\t", fp);
            else if (c < 0x20) fprintf(fp, "\\u%04x", (unsigned)c);
            else fputc((int)c, fp);
        }
    }
    fputc('"', fp);
}

static inline void rw_prod_write_html_esc_(FILE *fp, const char *s) {
    if (!s) return;
    for (size_t i = 0; s[i]; ++i) {
        char c = s[i];
        if (c == '&') fputs("&amp;", fp);
        else if (c == '<') fputs("&lt;", fp);
        else if (c == '>') fputs("&gt;", fp);
        else if (c == '"') fputs("&quot;", fp);
        else if (c == '\'') fputs("&#39;", fp);
        else fputc((unsigned char)c, fp);
    }
}

static inline RwVec3 rw_prod_v3_sub_(RwVec3 a, RwVec3 b) {
    RwVec3 r = { a.x - b.x, a.y - b.y, a.z - b.z };
    return r;
}

static inline RwVec3 rw_prod_v3_add_(RwVec3 a, RwVec3 b) {
    RwVec3 r = { a.x + b.x, a.y + b.y, a.z + b.z };
    return r;
}

static inline RwVec3 rw_prod_v3_cross_(RwVec3 a, RwVec3 b) {
    RwVec3 r = {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
    return r;
}

static inline double rw_prod_v3_dot_(RwVec3 a, RwVec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static inline double rw_prod_v3_len_(RwVec3 a) {
    return sqrt(rw_prod_v3_dot_(a, a));
}

static inline RwVec3 rw_prod_v3_norm_(RwVec3 a) {
    double l = rw_prod_v3_len_(a);
    if (l < 1e-15) {
        RwVec3 z = { 0.0, 0.0, 1.0 };
        return z;
    }
    RwVec3 r = { a.x / l, a.y / l, a.z / l };
    return r;
}

static inline RwVec3 rw_prod_mat4_mul_pt_(const RwMat4 *tf, RwVec3 p) {
    if (!tf) return p;
    RwVec3 o;
    o.x = tf->m[0] * p.x + tf->m[4] * p.y + tf->m[8]  * p.z + tf->m[12];
    o.y = tf->m[1] * p.x + tf->m[5] * p.y + tf->m[9]  * p.z + tf->m[13];
    o.z = tf->m[2] * p.x + tf->m[6] * p.y + tf->m[10] * p.z + tf->m[14];
    return o;
}

static inline RwVec3 rw_prod_mat4_mul_normal_(const RwMat4 *tf, RwVec3 n) {
    if (!tf) return rw_prod_v3_norm_(n);
    /* Upper-left 3x3 inverse transpose for general affine transforms */
    double a00 = tf->m[0], a01 = tf->m[4], a02 = tf->m[8];
    double a10 = tf->m[1], a11 = tf->m[5], a12 = tf->m[9];
    double a20 = tf->m[2], a21 = tf->m[6], a22 = tf->m[10];

    double c00 =  (a11 * a22 - a12 * a21);
    double c01 = -(a10 * a22 - a12 * a20);
    double c02 =  (a10 * a21 - a11 * a20);
    double c10 = -(a01 * a22 - a02 * a21);
    double c11 =  (a00 * a22 - a02 * a20);
    double c12 = -(a00 * a21 - a01 * a20);
    double c20 =  (a01 * a12 - a02 * a11);
    double c21 = -(a00 * a12 - a02 * a10);
    double c22 =  (a00 * a11 - a01 * a10);

    double det = a00 * c00 + a01 * c01 + a02 * c02;
    if (fabs(det) < 1e-18) {
        RwVec3 d = {
            a00 * n.x + a01 * n.y + a02 * n.z,
            a10 * n.x + a11 * n.y + a12 * n.z,
            a20 * n.x + a21 * n.y + a22 * n.z
        };
        return rw_prod_v3_norm_(d);
    }
    RwVec3 r = {
        c00 * n.x + c01 * n.y + c02 * n.z,
        c10 * n.x + c11 * n.y + c12 * n.z,
        c20 * n.x + c21 * n.y + c22 * n.z
    };
    return rw_prod_v3_norm_(r);
}

static inline int rw_prod_mesh_reserve_(RwMesh *m, uint32_t v_need, uint32_t t_need) {
    if (!m) return -1;
    if (v_need > m->v_cap) {
        uint32_t cap = m->v_cap ? m->v_cap : 64u;
        while (cap < v_need) cap = (cap > UINT32_MAX / 2u) ? v_need : cap * 2u;
        RwVec3 *np = (RwVec3 *)realloc(m->pos, (size_t)cap * sizeof(RwVec3));
        if (!np) return -1;
        m->pos = np;
        RwVec3 *nn = (RwVec3 *)realloc(m->norm, (size_t)cap * sizeof(RwVec3));
        if (!nn) return -1;
        m->norm = nn;
        float *nc = (float *)realloc(m->rgba4, (size_t)cap * 4u * sizeof(float));
        if (!nc) return -1;
        m->rgba4 = nc;
        m->v_cap = cap;
    }
    if (t_need > m->t_cap) {
        uint32_t cap = m->t_cap ? m->t_cap : 64u;
        while (cap < t_need) cap = (cap > UINT32_MAX / 2u) ? t_need : cap * 2u;
        uint32_t (*nt)[3] = (uint32_t (*)[3])realloc(m->tris, (size_t)cap * sizeof(*m->tris));
        if (!nt) return -1;
        m->tris = nt;
        m->t_cap = cap;
    }
    return 0;
}

static inline void rw_prod_mesh_compute_normals_(RwMesh *m) {
    if (!m || !m->pos || !m->norm || !m->tris || m->v_cnt == 0) return;
    memset(m->norm, 0, (size_t)m->v_cnt * sizeof(RwVec3));
    for (uint32_t i = 0; i < m->t_cnt; ++i) {
        uint32_t i0 = m->tris[i][0], i1 = m->tris[i][1], i2 = m->tris[i][2];
        if (i0 >= m->v_cnt || i1 >= m->v_cnt || i2 >= m->v_cnt) continue;
        RwVec3 e1 = rw_prod_v3_sub_(m->pos[i1], m->pos[i0]);
        RwVec3 e2 = rw_prod_v3_sub_(m->pos[i2], m->pos[i0]);
        RwVec3 fn = rw_prod_v3_cross_(e1, e2);
        m->norm[i0] = rw_prod_v3_add_(m->norm[i0], fn);
        m->norm[i1] = rw_prod_v3_add_(m->norm[i1], fn);
        m->norm[i2] = rw_prod_v3_add_(m->norm[i2], fn);
    }
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        m->norm[i] = rw_prod_v3_norm_(m->norm[i]);
    }
}

static inline void rw_prod_get_timestamp_utc_(char *buf, size_t cap) {
    if (!buf || cap == 0) return;
    time_t now = time(NULL);
#if defined(_WIN32)
    struct tm tm_buf;
    gmtime_s(&tm_buf, &now);
    strftime(buf, cap, "%Y-%m-%dT%H:%M:%SZ", &tm_buf);
#else
    struct tm *tm_ptr = gmtime(&now);
    if (tm_ptr) {
        strftime(buf, cap, "%Y-%m-%dT%H:%M:%SZ", tm_ptr);
    } else {
        rw_prod_copy_str_(buf, cap, "1970-01-01T00:00:00Z");
    }
#endif
}

static inline int rw_prod_mkdir_p_(const char *dir_path) {
    if (!dir_path || !dir_path[0]) return -1;
    char tmp[512];
    rw_prod_copy_str_(tmp, sizeof(tmp), dir_path);
    size_t len = strlen(tmp);
    while (len > 1 && (tmp[len - 1] == '/' || tmp[len - 1] == '\\')) {
        tmp[--len] = '\0';
    }
    for (char *p = tmp + 1; *p; ++p) {
        if (*p == '/' || *p == '\\') {
            char saved = *p;
            *p = '\0';
#if defined(_WIN32)
            _mkdir(tmp);
#else
            mkdir(tmp, 0755);
#endif
            *p = saved;
        }
    }
#if defined(_WIN32)
    if (_mkdir(tmp) != 0 && errno != EEXIST) return -1;
#else
    if (mkdir(tmp, 0755) != 0 && errno != EEXIST) return -1;
#endif
    return 0;
}

/* ============================================================================
 * 4. Multi-Body Assembly Container API
 * ============================================================================ */

static inline void rw_prod_asm_init(RwProdAssembly *asm_doc, const char *name) {
    if (!asm_doc) return;
    memset(asm_doc, 0, sizeof(*asm_doc));
    rw_prod_copy_str_(asm_doc->name, sizeof(asm_doc->name),
                      (name && name[0]) ? name : "rattleworks_assembly");
}

static inline void rw_prod_asm_free(RwProdAssembly *asm_doc) {
    if (!asm_doc) return;
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        rw_mesh_free(&asm_doc->parts[i].mesh);
    }
    memset(asm_doc, 0, sizeof(*asm_doc));
}

static inline int rw_prod_add_part(
    RwProdAssembly *asm_doc,
    const char *name,
    const char *material_name,
    const RwMesh *local_mesh,
    const RwMat4 *tf,
    int mat_preset_id,
    int render_preset_id,
    const float color_rgb[3],
    float metallic,
    float roughness,
    uint32_t role_flags,
    int allow_mate_touch
) {
    if (!asm_doc || !local_mesh) return -1;
    if (asm_doc->part_cnt >= RW_PROD_MAX_PARTS) return -2;

    uint32_t idx = asm_doc->part_cnt;
    RwProdPart *p = &asm_doc->parts[idx];
    memset(p, 0, sizeof(*p));

    rw_prod_copy_str_(p->name, sizeof(p->name),
                      (name && name[0]) ? name : (local_mesh->name[0] ? local_mesh->name : "part"));
    rw_prod_copy_str_(p->material_name, sizeof(p->material_name),
                      (material_name && material_name[0]) ? material_name : "GENERIC");

    p->mat_preset_id = mat_preset_id;
    p->render_preset_id = render_preset_id;
    if (color_rgb) {
        p->color_rgb[0] = color_rgb[0];
        p->color_rgb[1] = color_rgb[1];
        p->color_rgb[2] = color_rgb[2];
    } else {
        p->color_rgb[0] = 0.72f;
        p->color_rgb[1] = 0.74f;
        p->color_rgb[2] = 0.78f;
    }
    p->metallic = metallic;
    p->roughness = roughness;
    p->role_flags = role_flags;
    p->allow_mate_touch = allow_mate_touch;

    rw_mesh_init(&p->mesh, p->name);
    rw_prod_copy_str_(p->mesh.name, sizeof(p->mesh.name), p->name);
    p->mesh.metallic = (double)metallic;
    p->mesh.roughness = (double)roughness;
    p->mesh.density_kg_m3 = local_mesh->density_kg_m3;
    p->mesh.youngs_gpa = local_mesh->youngs_gpa;
    p->mesh.poisson = local_mesh->poisson;
    p->mesh.yield_mpa = local_mesh->yield_mpa;
    p->mesh.thermal_k = local_mesh->thermal_k;

    if (rw_prod_mesh_reserve_(&p->mesh, local_mesh->v_cnt, local_mesh->t_cnt) != 0) {
        rw_mesh_free(&p->mesh);
        return -3;
    }
    p->mesh.v_cnt = local_mesh->v_cnt;
    p->mesh.t_cnt = local_mesh->t_cnt;

    for (uint32_t i = 0; i < local_mesh->v_cnt; ++i) {
        p->mesh.pos[i] = rw_prod_mat4_mul_pt_(tf, local_mesh->pos[i]);
        if (local_mesh->norm) {
            p->mesh.norm[i] = rw_prod_mat4_mul_normal_(tf, local_mesh->norm[i]);
        } else {
            p->mesh.norm[i].x = 0.0;
            p->mesh.norm[i].y = 0.0;
            p->mesh.norm[i].z = 1.0;
        }
        p->mesh.rgba4[(size_t)i * 4u + 0u] = p->color_rgb[0];
        p->mesh.rgba4[(size_t)i * 4u + 1u] = p->color_rgb[1];
        p->mesh.rgba4[(size_t)i * 4u + 2u] = p->color_rgb[2];
        p->mesh.rgba4[(size_t)i * 4u + 3u] = 1.0f;
    }
    for (uint32_t i = 0; i < local_mesh->t_cnt; ++i) {
        p->mesh.tris[i][0] = local_mesh->tris[i][0];
        p->mesh.tris[i][1] = local_mesh->tris[i][1];
        p->mesh.tris[i][2] = local_mesh->tris[i][2];
    }
    if (!local_mesh->norm) {
        rw_prod_mesh_compute_normals_(&p->mesh);
    }

    p->topo = rw_analyze_topology(&p->mesh);
    p->topo_valid = 1;
    asm_doc->part_cnt++;
    return (int)idx;
}

static inline int rw_prod_build_merged_mesh(const RwProdAssembly *asm_doc, RwMesh *out_merged) {
    if (!asm_doc || !out_merged) return -1;
    rw_mesh_init(out_merged, asm_doc->name);
    rw_prod_copy_str_(out_merged->name, sizeof(out_merged->name), asm_doc->name);

    uint32_t total_v = 0, total_t = 0;
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        total_v += asm_doc->parts[i].mesh.v_cnt;
        total_t += asm_doc->parts[i].mesh.t_cnt;
    }
    if (rw_prod_mesh_reserve_(out_merged, total_v, total_t) != 0) {
        rw_mesh_free(out_merged);
        return -2;
    }
    for (uint32_t p = 0; p < asm_doc->part_cnt; ++p) {
        const RwProdPart *part = &asm_doc->parts[p];
        const RwMesh *src = &part->mesh;
        uint32_t base_v = out_merged->v_cnt;
        uint32_t base_t = out_merged->t_cnt;
        for (uint32_t i = 0; i < src->v_cnt; ++i) {
            out_merged->pos[base_v + i] = src->pos[i];
            out_merged->norm[base_v + i] = src->norm ? src->norm[i] : (RwVec3){0.0, 0.0, 1.0};
            if (src->rgba4) {
                memcpy(&out_merged->rgba4[(size_t)(base_v + i) * 4u],
                       &src->rgba4[(size_t)i * 4u], 4u * sizeof(float));
            } else {
                out_merged->rgba4[(size_t)(base_v + i) * 4u + 0u] = part->color_rgb[0];
                out_merged->rgba4[(size_t)(base_v + i) * 4u + 1u] = part->color_rgb[1];
                out_merged->rgba4[(size_t)(base_v + i) * 4u + 2u] = part->color_rgb[2];
                out_merged->rgba4[(size_t)(base_v + i) * 4u + 3u] = 1.0f;
            }
        }
        for (uint32_t i = 0; i < src->t_cnt; ++i) {
            out_merged->tris[base_t + i][0] = src->tris[i][0] + base_v;
            out_merged->tris[base_t + i][1] = src->tris[i][1] + base_v;
            out_merged->tris[base_t + i][2] = src->tris[i][2] + base_v;
        }
        out_merged->v_cnt += src->v_cnt;
        out_merged->t_cnt += src->t_cnt;
    }
    return 0;
}

/* ============================================================================
 * 5. Unlimited ISO 10303-21 STEP AP214 Exporters (Zero 512-Face Cap)
 * ============================================================================ */

static inline void rw_prod_step_write_header_(FILE *fp, const char *model_name) {
    char safe_name[64];
    char ts[32];
    rw_prod_sanitize_step_str_(safe_name, sizeof(safe_name),
                               (model_name && model_name[0]) ? model_name : "rattleworks_model");
    rw_prod_get_timestamp_utc_(ts, sizeof(ts));

    fprintf(fp,
        "ISO-10303-21;\n"
        "HEADER;\n"
        "FILE_DESCRIPTION(('RattleWorks Production AP214 Multi-Solid B-Rep'),'2;1');\n"
        "FILE_NAME('%s.step','%s',('RattleWorks'),('RattleWorks'),'rw_production.h','rw_production.h','');\n"
        "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n"
        "ENDSEC;\n"
        "DATA;\n",
        safe_name, ts
    );
}

static inline uint32_t rw_prod_step_write_solid_(
    FILE *fp,
    const RwMesh *m,
    const char *solid_name,
    uint32_t *io_eid
) {
    if (!fp || !m || m->v_cnt == 0 || m->t_cnt == 0 || !io_eid) return 0;

    uint32_t *pt_ids = (uint32_t *)malloc((size_t)m->v_cnt * sizeof(uint32_t));
    uint32_t *vp_ids = (uint32_t *)malloc((size_t)m->v_cnt * sizeof(uint32_t));
    uint32_t *face_ids = (uint32_t *)malloc((size_t)m->t_cnt * sizeof(uint32_t));
    if (!pt_ids || !vp_ids || !face_ids) {
        free(pt_ids);
        free(vp_ids);
        free(face_ids);
        return 0;
    }

    /* 1. Shared CARTESIAN_POINT & VERTEX_POINT per vertex */
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        uint32_t pid = (*io_eid)++;
        pt_ids[i] = pid;
        fprintf(fp, "#%u=CARTESIAN_POINT('',(%.6f,%.6f,%.6f));\n",
                pid, m->pos[i].x, m->pos[i].y, m->pos[i].z);
        uint32_t vpid = (*io_eid)++;
        vp_ids[i] = vpid;
        fprintf(fp, "#%u=VERTEX_POINT('',#%u);\n", vpid, pid);
    }

    /* 2. Unlimited faces: POLY_LOOP -> FACE_OUTER_BOUND -> PLANE -> FACE_SURFACE */
    for (uint32_t i = 0; i < m->t_cnt; ++i) {
        uint32_t i0 = m->tris[i][0], i1 = m->tris[i][1], i2 = m->tris[i][2];
        if (i0 >= m->v_cnt || i1 >= m->v_cnt || i2 >= m->v_cnt) {
            face_ids[i] = 0;
            continue;
        }
        RwVec3 v0 = m->pos[i0], v1 = m->pos[i1], v2 = m->pos[i2];
        RwVec3 e1 = rw_prod_v3_sub_(v1, v0);
        RwVec3 e2 = rw_prod_v3_sub_(v2, v0);
        RwVec3 nrm = rw_prod_v3_norm_(rw_prod_v3_cross_(e1, e2));
        RwVec3 ref = rw_prod_v3_norm_(e1);

        uint32_t loop_id = (*io_eid)++;
        fprintf(fp, "#%u=POLY_LOOP('',(#%u,#%u,#%u));\n",
                loop_id, pt_ids[i0], pt_ids[i1], pt_ids[i2]);

        uint32_t bound_id = (*io_eid)++;
        fprintf(fp, "#%u=FACE_OUTER_BOUND('',#%u,.T.);\n", bound_id, loop_id);

        uint32_t dir_z = (*io_eid)++;
        fprintf(fp, "#%u=DIRECTION('',(%.6f,%.6f,%.6f));\n", dir_z, nrm.x, nrm.y, nrm.z);

        uint32_t dir_x = (*io_eid)++;
        fprintf(fp, "#%u=DIRECTION('',(%.6f,%.6f,%.6f));\n", dir_x, ref.x, ref.y, ref.z);

        uint32_t ax_id = (*io_eid)++;
        fprintf(fp, "#%u=AXIS2_PLACEMENT_3D('',#%u,#%u,#%u);\n", ax_id, pt_ids[i0], dir_z, dir_x);

        uint32_t pln_id = (*io_eid)++;
        fprintf(fp, "#%u=PLANE('',#%u);\n", pln_id, ax_id);

        uint32_t fid = (*io_eid)++;
        face_ids[i] = fid;
        fprintf(fp, "#%u=FACE_SURFACE('',(#%u),#%u,.T.);\n", fid, bound_id, pln_id);
    }

    /* 3. CLOSED_SHELL referencing 100% of faces */
    uint32_t shell_id = (*io_eid)++;
    fprintf(fp, "#%u=CLOSED_SHELL('',(", shell_id);
    int first = 1;
    for (uint32_t i = 0; i < m->t_cnt; ++i) {
        if (face_ids[i] == 0) continue;
        if (!first) fputc(',', fp);
        fprintf(fp, "#%u", face_ids[i]);
        first = 0;
    }
    fprintf(fp, "));\n");

    char safe_name[64];
    rw_prod_sanitize_step_str_(safe_name, sizeof(safe_name),
                               (solid_name && solid_name[0]) ? solid_name : "solid");
    uint32_t brep_id = (*io_eid)++;
    fprintf(fp, "#%u=MANIFOLD_SOLID_BREP('%s',#%u);\n", brep_id, safe_name, shell_id);

    free(pt_ids);
    free(vp_ids);
    free(face_ids);
    return brep_id;
}

static inline uint32_t rw_prod_step_write_context_(FILE *fp, const char *name, uint32_t *io_eid) {
    char safe_name[64];
    rw_prod_sanitize_step_str_(safe_name, sizeof(safe_name),
                               (name && name[0]) ? name : "assembly");

    uint32_t app_ctx = (*io_eid)++;
    fprintf(fp, "#%u=APPLICATION_CONTEXT('automotive design');\n", app_ctx);
    uint32_t app_proto = (*io_eid)++;
    fprintf(fp, "#%u=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#%u);\n",
            app_proto, app_ctx);
    uint32_t prod_ctx = (*io_eid)++;
    fprintf(fp, "#%u=PRODUCT_CONTEXT('',#%u,'mechanical');\n", prod_ctx, app_ctx);
    uint32_t prod = (*io_eid)++;
    fprintf(fp, "#%u=PRODUCT('%s','%s','',(#%u));\n", prod, safe_name, safe_name, prod_ctx);
    uint32_t pdf = (*io_eid)++;
    fprintf(fp, "#%u=PRODUCT_DEFINITION_FORMATION('','',#%u);\n", pdf, prod);
    uint32_t pdc = (*io_eid)++;
    fprintf(fp, "#%u=PRODUCT_DEFINITION_CONTEXT('part definition',#%u,'design');\n", pdc, app_ctx);
    uint32_t pd = (*io_eid)++;
    fprintf(fp, "#%u=PRODUCT_DEFINITION('design','',#%u,#%u);\n", pd, pdf, pdc);
    uint32_t pds = (*io_eid)++;
    fprintf(fp, "#%u=PRODUCT_DEFINITION_SHAPE('','',#%u);\n", pds, pd);

    uint32_t len_unit = (*io_eid)++;
    fprintf(fp, "#%u=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n", len_unit);
    uint32_t ang_unit = (*io_eid)++;
    fprintf(fp, "#%u=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n", ang_unit);
    uint32_t sol_unit = (*io_eid)++;
    fprintf(fp, "#%u=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n", sol_unit);
    uint32_t uncert = (*io_eid)++;
    fprintf(fp, "#%u=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#%u,'distance_accuracy_value','confusion accuracy');\n",
            uncert, len_unit);
    uint32_t geom_ctx = (*io_eid)++;
    fprintf(fp, "#%u=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#%u))GLOBAL_UNIT_ASSIGNED_CONTEXT((#%u,#%u,#%u))REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'));\n",
            geom_ctx, uncert, len_unit, ang_unit, sol_unit);

    /* Store pds in a way caller uses directly via returned geom_ctx (pds is geom_ctx - 5) */
    (void)pds;
    return geom_ctx;
}

static inline int rw_export_step_unlimited(const RwMesh *m, const char *path) {
    if (!m || !path || m->v_cnt == 0 || m->t_cnt == 0) return -1;
    FILE *fp = fopen(path, "wb");
    if (!fp) return -2;

    const char *name = m->name[0] ? m->name : "rw_solid";
    rw_prod_step_write_header_(fp, name);

    uint32_t eid = 1u;
    uint32_t geom_ctx = rw_prod_step_write_context_(fp, name, &eid);
    uint32_t pds_id = geom_ctx - 5u;

    uint32_t brep_id = rw_prod_step_write_solid_(fp, m, name, &eid);
    if (brep_id == 0) {
        fclose(fp);
        return -3;
    }

    uint32_t srep_id = eid++;
    fprintf(fp, "#%u=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#%u),#%u);\n",
            srep_id, brep_id, geom_ctx);
    uint32_t sdr_id = eid++;
    fprintf(fp, "#%u=SHAPE_DEFINITION_REPRESENTATION(#%u,#%u);\n",
            sdr_id, pds_id, srep_id);

    fprintf(fp, "ENDSEC;\nEND-ISO-10303-21;\n");
    int rc = ferror(fp) ? -4 : 0;
    fclose(fp);
    return rc;
}

static inline int rw_export_step_assembly(const RwProdAssembly *asm_doc, const char *path) {
    if (!asm_doc || !path || asm_doc->part_cnt == 0) return -1;
    FILE *fp = fopen(path, "wb");
    if (!fp) return -2;

    const char *asm_name = asm_doc->name[0] ? asm_doc->name : "rw_assembly";
    rw_prod_step_write_header_(fp, asm_name);

    uint32_t eid = 1u;
    uint32_t geom_ctx = rw_prod_step_write_context_(fp, asm_name, &eid);
    uint32_t pds_id = geom_ctx - 5u;

    uint32_t brep_ids[RW_PROD_MAX_PARTS];
    uint32_t style_ids[RW_PROD_MAX_PARTS];
    memset(brep_ids, 0, sizeof(brep_ids));
    memset(style_ids, 0, sizeof(style_ids));

    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwProdPart *part = &asm_doc->parts[i];
        brep_ids[i] = rw_prod_step_write_solid_(fp, &part->mesh, part->name, &eid);
        if (brep_ids[i] == 0) {
            fclose(fp);
            return -3;
        }
        /* Per-part COLOUR_RGB & SURFACE_STYLE_USAGE & STYLED_ITEM */
        uint32_t col_id = eid++;
        fprintf(fp, "#%u=COLOUR_RGB('',%.4f,%.4f,%.4f);\n",
                col_id, (double)part->color_rgb[0], (double)part->color_rgb[1], (double)part->color_rgb[2]);
        uint32_t fasc_id = eid++;
        fprintf(fp, "#%u=FILL_AREA_STYLE_COLOUR('',#%u);\n", fasc_id, col_id);
        uint32_t fas_id = eid++;
        fprintf(fp, "#%u=FILL_AREA_STYLE('',(#%u));\n", fas_id, fasc_id);
        uint32_t ssfa_id = eid++;
        fprintf(fp, "#%u=SURFACE_STYLE_FILL_AREA(#%u);\n", ssfa_id, fas_id);
        uint32_t sss_id = eid++;
        fprintf(fp, "#%u=SURFACE_SIDE_STYLE('',(#%u));\n", sss_id, ssfa_id);
        uint32_t ssu_id = eid++;
        fprintf(fp, "#%u=SURFACE_STYLE_USAGE(.BOTH.,#%u);\n", ssu_id, sss_id);
        uint32_t psa_id = eid++;
        fprintf(fp, "#%u=PRESENTATION_STYLE_ASSIGNMENT((#%u));\n", psa_id, ssu_id);
        uint32_t styled_id = eid++;
        style_ids[i] = styled_id;
        fprintf(fp, "#%u=STYLED_ITEM('color',(#%u),#%u);\n", styled_id, psa_id, brep_ids[i]);
    }

    uint32_t srep_id = eid++;
    fprintf(fp, "#%u=ADVANCED_BREP_SHAPE_REPRESENTATION('',(", srep_id);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        if (i > 0) fputc(',', fp);
        fprintf(fp, "#%u", brep_ids[i]);
    }
    fprintf(fp, "),#%u);\n", geom_ctx);

    uint32_t sdr_id = eid++;
    fprintf(fp, "#%u=SHAPE_DEFINITION_REPRESENTATION(#%u,#%u);\n", sdr_id, pds_id, srep_id);

    uint32_t mdgpr_id = eid++;
    fprintf(fp, "#%u=MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(", mdgpr_id);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        if (i > 0) fputc(',', fp);
        fprintf(fp, "#%u", style_ids[i]);
    }
    fprintf(fp, "),#%u);\n", geom_ctx);

    fprintf(fp, "ENDSEC;\nEND-ISO-10303-21;\n");
    int rc = ferror(fp) ? -4 : 0;
    fclose(fp);
    return rc;
}

/* ============================================================================
 * 6. Multi-Node / Multi-Material glTF 2.0 Binary (.glb) Exporter
 * ============================================================================ */

static inline void rw_prod_write_u32_le_(FILE *fp, uint32_t v) {
    uint8_t b[4];
    b[0] = (uint8_t)(v & 0xFFu);
    b[1] = (uint8_t)((v >> 8) & 0xFFu);
    b[2] = (uint8_t)((v >> 16) & 0xFFu);
    b[3] = (uint8_t)((v >> 24) & 0xFFu);
    fwrite(b, 1, 4, fp);
}

static inline int rw_export_glb_assembly(const RwProdAssembly *asm_doc, const char *path) {
    if (!asm_doc || !path || asm_doc->part_cnt == 0) return -1;

    /* Precompute total binary buffer size */
    uint32_t pos_off[RW_PROD_MAX_PARTS];
    uint32_t nrm_off[RW_PROD_MAX_PARTS];
    uint32_t idx_off[RW_PROD_MAX_PARTS];
    uint32_t pos_len[RW_PROD_MAX_PARTS];
    uint32_t nrm_len[RW_PROD_MAX_PARTS];
    uint32_t idx_len[RW_PROD_MAX_PARTS];
    double pmin[RW_PROD_MAX_PARTS][3];
    double pmax[RW_PROD_MAX_PARTS][3];

    uint32_t cur = 0u;
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwMesh *m = &asm_doc->parts[i].mesh;
        pos_off[i] = cur;
        pos_len[i] = m->v_cnt * 12u;
        cur += pos_len[i];

        nrm_off[i] = cur;
        nrm_len[i] = m->v_cnt * 12u;
        cur += nrm_len[i];

        idx_off[i] = cur;
        idx_len[i] = m->t_cnt * 12u;
        cur += idx_len[i];

        if (m->v_cnt > 0) {
            pmin[i][0] = pmax[i][0] = m->pos[0].x;
            pmin[i][1] = pmax[i][1] = m->pos[0].y;
            pmin[i][2] = pmax[i][2] = m->pos[0].z;
            for (uint32_t v = 1; v < m->v_cnt; ++v) {
                if (m->pos[v].x < pmin[i][0]) pmin[i][0] = m->pos[v].x;
                if (m->pos[v].y < pmin[i][1]) pmin[i][1] = m->pos[v].y;
                if (m->pos[v].z < pmin[i][2]) pmin[i][2] = m->pos[v].z;
                if (m->pos[v].x > pmax[i][0]) pmax[i][0] = m->pos[v].x;
                if (m->pos[v].y > pmax[i][1]) pmax[i][1] = m->pos[v].y;
                if (m->pos[v].z > pmax[i][2]) pmax[i][2] = m->pos[v].z;
            }
        } else {
            pmin[i][0] = pmin[i][1] = pmin[i][2] = 0.0;
            pmax[i][0] = pmax[i][1] = pmax[i][2] = 0.0;
        }
    }
    uint32_t bin_pad = (4u - (cur & 3u)) & 3u;
    uint32_t bin_total = cur + bin_pad;

    /* Build JSON into memory using tmpfile() for C11 portability */
    FILE *jfp = tmpfile();
    if (!jfp) return -2;

    fputs("{\"asset\":{\"version\":\"2.0\",\"generator\":\"RattleWorks rw_production.h\"}", jfp);
    fputs(",\"scene\":0,\"scenes\":[{\"name\":", jfp);
    rw_prod_write_json_str_(jfp, asm_doc->name);
    fputs(",\"nodes\":[", jfp);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        if (i > 0) fputc(',', jfp);
        fprintf(jfp, "%u", i);
    }
    fputs("]}],\"nodes\":[", jfp);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        if (i > 0) fputc(',', jfp);
        fputs("{\"name\":", jfp);
        rw_prod_write_json_str_(jfp, asm_doc->parts[i].name);
        fprintf(jfp, ",\"mesh\":%u}", i);
    }
    fputs("],\"materials\":[", jfp);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwProdPart *p = &asm_doc->parts[i];
        if (i > 0) fputc(',', jfp);
        fputs("{\"name\":", jfp);
        rw_prod_write_json_str_(jfp, p->material_name);
        fprintf(jfp,
                ",\"pbrMetallicRoughness\":{\"baseColorFactor\":[%.4f,%.4f,%.4f,1.0],\"metallicFactor\":%.4f,\"roughnessFactor\":%.4f}}",
                (double)p->color_rgb[0], (double)p->color_rgb[1], (double)p->color_rgb[2],
                (double)p->metallic, (double)p->roughness);
    }
    fputs("],\"meshes\":[", jfp);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        if (i > 0) fputc(',', jfp);
        fputs("{\"name\":", jfp);
        rw_prod_write_json_str_(jfp, asm_doc->parts[i].name);
        fprintf(jfp,
                ",\"primitives\":[{\"attributes\":{\"POSITION\":%u,\"NORMAL\":%u},\"indices\":%u,\"material\":%u,\"mode\":4}]}",
                i * 3u + 0u, i * 3u + 1u, i * 3u + 2u, i);
    }
    fputs("],\"accessors\":[", jfp);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwMesh *m = &asm_doc->parts[i].mesh;
        if (i > 0) fputc(',', jfp);
        /* POSITION */
        fprintf(jfp,
                "{\"bufferView\":%u,\"componentType\":5126,\"count\":%u,\"type\":\"VEC3\",\"min\":[%.6f,%.6f,%.6f],\"max\":[%.6f,%.6f,%.6f]},",
                i * 3u + 0u, m->v_cnt,
                pmin[i][0], pmin[i][1], pmin[i][2],
                pmax[i][0], pmax[i][1], pmax[i][2]);
        /* NORMAL */
        fprintf(jfp,
                "{\"bufferView\":%u,\"componentType\":5126,\"count\":%u,\"type\":\"VEC3\"},",
                i * 3u + 1u, m->v_cnt);
        /* INDICES */
        fprintf(jfp,
                "{\"bufferView\":%u,\"componentType\":5125,\"count\":%u,\"type\":\"SCALAR\"}",
                i * 3u + 2u, m->t_cnt * 3u);
    }
    fputs("],\"bufferViews\":[", jfp);
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        if (i > 0) fputc(',', jfp);
        fprintf(jfp,
                "{\"buffer\":0,\"byteOffset\":%u,\"byteLength\":%u,\"target\":34962},",
                pos_off[i], pos_len[i]);
        fprintf(jfp,
                "{\"buffer\":0,\"byteOffset\":%u,\"byteLength\":%u,\"target\":34962},",
                nrm_off[i], nrm_len[i]);
        fprintf(jfp,
                "{\"buffer\":0,\"byteOffset\":%u,\"byteLength\":%u,\"target\":34963}",
                idx_off[i], idx_len[i]);
    }
    fprintf(jfp, "],\"buffers\":[{\"byteLength\":%u}]}", bin_total);

    long jraw_l = ftell(jfp);
    if (jraw_l <= 0) {
        fclose(jfp);
        return -3;
    }
    uint32_t jraw = (uint32_t)jraw_l;
    uint32_t jpad = (4u - (jraw & 3u)) & 3u;
    uint32_t jtotal = jraw + jpad;

    char *jbuf = (char *)malloc(jtotal);
    if (!jbuf) {
        fclose(jfp);
        return -4;
    }
    fseek(jfp, 0, SEEK_SET);
    size_t jread = fread(jbuf, 1, jraw, jfp);
    fclose(jfp);
    if (jread != jraw) {
        free(jbuf);
        return -5;
    }
    for (uint32_t k = 0; k < jpad; ++k) jbuf[jraw + k] = ' ';

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(jbuf);
        return -6;
    }

    uint32_t total_len = 12u + 8u + jtotal + 8u + bin_total;
    /* GLB header */
    rw_prod_write_u32_le_(fp, 0x46546C67u); /* 'glTF' */
    rw_prod_write_u32_le_(fp, 2u);          /* version 2 */
    rw_prod_write_u32_le_(fp, total_len);   /* exact byte length */

    /* Chunk 0: JSON */
    rw_prod_write_u32_le_(fp, jtotal);
    rw_prod_write_u32_le_(fp, 0x4E4F534Au); /* 'JSON' */
    fwrite(jbuf, 1, jtotal, fp);
    free(jbuf);

    /* Chunk 1: BIN */
    rw_prod_write_u32_le_(fp, bin_total);
    rw_prod_write_u32_le_(fp, 0x004E4942u); /* 'BIN\0' */
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwMesh *m = &asm_doc->parts[i].mesh;
        for (uint32_t v = 0; v < m->v_cnt; ++v) {
            float xyz[3] = { (float)m->pos[v].x, (float)m->pos[v].y, (float)m->pos[v].z };
            fwrite(xyz, sizeof(float), 3, fp);
        }
        for (uint32_t v = 0; v < m->v_cnt; ++v) {
            RwVec3 n = m->norm ? m->norm[v] : (RwVec3){0.0, 0.0, 1.0};
            float nxyz[3] = { (float)n.x, (float)n.y, (float)n.z };
            fwrite(nxyz, sizeof(float), 3, fp);
        }
        for (uint32_t t = 0; t < m->t_cnt; ++t) {
            rw_prod_write_u32_le_(fp, m->tris[t][0]);
            rw_prod_write_u32_le_(fp, m->tris[t][1]);
            rw_prod_write_u32_le_(fp, m->tris[t][2]);
        }
    }
    for (uint32_t k = 0; k < bin_pad; ++k) {
        fputc(0x00, fp);
    }

    int rc = ferror(fp) ? -7 : 0;
    fclose(fp);
    return rc;
}

/* ============================================================================
 * 7. Per-Part Watertight Binary STL Exporter
 * ============================================================================ */

static inline int rw_prod_export_part_stls(const RwProdAssembly *asm_doc, const char *dir_path) {
    if (!asm_doc || !dir_path) return -1;
    if (rw_prod_mkdir_p_(dir_path) != 0) return -2;

    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwProdPart *p = &asm_doc->parts[i];
        const RwMesh *m = &p->mesh;
        char safe[64];
        char fpath[1024];
        rw_prod_sanitize_ident_(safe, sizeof(safe), p->name);
        snprintf(fpath, sizeof(fpath), "%s/%02u_%s.stl", dir_path, i, safe);

        FILE *fp = fopen(fpath, "wb");
        if (!fp) return -3;

        char hdr[80];
        memset(hdr, 0, sizeof(hdr));
        snprintf(hdr, sizeof(hdr), "RattleWorks STL: %s", safe);
        fwrite(hdr, 1, 80, fp);
        rw_prod_write_u32_le_(fp, m->t_cnt);

        for (uint32_t t = 0; t < m->t_cnt; ++t) {
            uint32_t i0 = m->tris[t][0], i1 = m->tris[t][1], i2 = m->tris[t][2];
            RwVec3 v0 = m->pos[i0], v1 = m->pos[i1], v2 = m->pos[i2];
            RwVec3 n = rw_prod_v3_norm_(rw_prod_v3_cross_(
                rw_prod_v3_sub_(v1, v0), rw_prod_v3_sub_(v2, v0)));
            float rec[12] = {
                (float)n.x,  (float)n.y,  (float)n.z,
                (float)v0.x, (float)v0.y, (float)v0.z,
                (float)v1.x, (float)v1.y, (float)v1.z,
                (float)v2.x, (float)v2.y, (float)v2.z
            };
            fwrite(rec, sizeof(float), 12, fp);
            uint16_t attr = 0;
            fwrite(&attr, sizeof(uint16_t), 1, fp);
        }
        int err = ferror(fp);
        fclose(fp);
        if (err) return -4;
    }
    return 0;
}

/* ============================================================================
 * 8. Geometry Helpers for Gates 2 & 3 (AABB, Möller-Trumbore Ray/Seg-Tri)
 * ============================================================================ */

static inline int rw_prod_aabb_overlap_(RwVec3 amin, RwVec3 amax, RwVec3 bmin, RwVec3 bmax, double tol) {
    if (amax.x < bmin.x - tol || bmax.x < amin.x - tol) return 0;
    if (amax.y < bmin.y - tol || bmax.y < amin.y - tol) return 0;
    if (amax.z < bmin.z - tol || bmax.z < amin.z - tol) return 0;
    return 1;
}

static inline double rw_prod_aabb_dist_(RwVec3 amin, RwVec3 amax, RwVec3 bmin, RwVec3 bmax) {
    double dx = 0.0, dy = 0.0, dz = 0.0;
    if (amax.x < bmin.x) dx = bmin.x - amax.x;
    else if (bmax.x < amin.x) dx = amin.x - bmax.x;
    if (amax.y < bmin.y) dy = bmin.y - amax.y;
    else if (bmax.y < amin.y) dy = amin.y - bmax.y;
    if (amax.z < bmin.z) dz = bmin.z - amax.z;
    else if (bmax.z < amin.z) dz = amin.z - bmax.z;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

/* Möller-Trumbore segment [p0, p1] vs triangle (v0, v1, v2).
 * Returns 1 if strictly piercing inside the segment and triangle. */
static inline int rw_prod_seg_tri_hit_(
    RwVec3 p0, RwVec3 p1,
    RwVec3 v0, RwVec3 v1, RwVec3 v2,
    double tol
) {
    RwVec3 dir = rw_prod_v3_sub_(p1, p0);
    RwVec3 e1 = rw_prod_v3_sub_(v1, v0);
    RwVec3 e2 = rw_prod_v3_sub_(v2, v0);
    RwVec3 pvec = rw_prod_v3_cross_(dir, e2);
    double det = rw_prod_v3_dot_(e1, pvec);
    if (fabs(det) < 1e-12) return 0;
    double inv_det = 1.0 / det;
    RwVec3 tvec = rw_prod_v3_sub_(p0, v0);
    double u = rw_prod_v3_dot_(tvec, pvec) * inv_det;
    if (u < tol || u > 1.0 - tol) return 0;
    RwVec3 qvec = rw_prod_v3_cross_(tvec, e1);
    double v = rw_prod_v3_dot_(dir, qvec) * inv_det;
    if (v < tol || u + v > 1.0 - tol) return 0;
    double t = rw_prod_v3_dot_(e2, qvec) * inv_det;
    return (t > tol && t < 1.0 - tol) ? 1 : 0;
}

static inline int rw_prod_tri_tri_intersect_(
    RwVec3 a0, RwVec3 a1, RwVec3 a2,
    RwVec3 b0, RwVec3 b1, RwVec3 b2,
    double tol
) {
    /* Fast triangle AABB reject */
    double axmin = fmin(a0.x, fmin(a1.x, a2.x)), axmax = fmax(a0.x, fmax(a1.x, a2.x));
    double bxmin = fmin(b0.x, fmin(b1.x, b2.x)), bxmax = fmax(b0.x, fmax(b1.x, b2.x));
    if (axmax < bxmin - tol || bxmax < axmin - tol) return 0;
    double aymin = fmin(a0.y, fmin(a1.y, a2.y)), aymax = fmax(a0.y, fmax(a1.y, a2.y));
    double bymin = fmin(b0.y, fmin(b1.y, b2.y)), bymax = fmax(b0.y, fmax(b1.y, b2.y));
    if (aymax < bymin - tol || bymax < aymin - tol) return 0;
    double azmin = fmin(a0.z, fmin(a1.z, a2.z)), azmax = fmax(a0.z, fmax(a1.z, a2.z));
    double bzmin = fmin(b0.z, fmin(b1.z, b2.z)), bzmax = fmax(b0.z, fmax(b1.z, b2.z));
    if (azmax < bzmin - tol || bzmax < azmin - tol) return 0;

    if (rw_prod_seg_tri_hit_(a0, a1, b0, b1, b2, tol)) return 1;
    if (rw_prod_seg_tri_hit_(a1, a2, b0, b1, b2, tol)) return 1;
    if (rw_prod_seg_tri_hit_(a2, a0, b0, b1, b2, tol)) return 1;
    if (rw_prod_seg_tri_hit_(b0, b1, a0, a1, a2, tol)) return 1;
    if (rw_prod_seg_tri_hit_(b1, b2, a0, a1, a2, tol)) return 1;
    if (rw_prod_seg_tri_hit_(b2, b0, a0, a1, a2, tol)) return 1;
    return 0;
}

/* Ray along -Z from (rx, ry, +inf) hitting triangle (v0, v1, v2) in XY projection */
static inline int rw_prod_ray_neg_z_hits_tri_(
    double rx, double ry,
    RwVec3 v0, RwVec3 v1, RwVec3 v2
) {
    double e1x = v1.x - v0.x, e1y = v1.y - v0.y;
    double e2x = v2.x - v0.x, e2y = v2.y - v0.y;
    double det = e1x * e2y - e1y * e2x;
    if (fabs(det) < 1e-12) return 0;
    double inv_det = 1.0 / det;
    double tx = rx - v0.x, ty = ry - v0.y;
    double u = (tx * e2y - ty * e2x) * inv_det;
    if (u < -1e-9 || u > 1.0 + 1e-9) return 0;
    double v = (e1x * ty - e1y * tx) * inv_det;
    if (v < -1e-9 || u + v > 1.0 + 1e-9) return 0;
    return 1;
}

static inline uint32_t rw_prod_count_substr_(const char *buf, size_t len, const char *needle) {
    size_t nlen = strlen(needle);
    if (nlen == 0 || len < nlen) return 0;
    uint32_t cnt = 0;
    for (size_t i = 0; i + nlen <= len; ++i) {
        if (buf[i] == needle[0] && memcmp(buf + i, needle, nlen) == 0) {
            cnt++;
            i += nlen - 1;
        }
    }
    return cnt;
}

/* ============================================================================
 * 9. Automated 6-Gate Production CAE & DMU Sign-Off Auditor
 * ============================================================================ */

static inline RwProdGateConfig rw_prod_default_gate_config(void) {
    RwProdGateConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.min_clearance_mm = 0.0;
    cfg.clash_tol_mm = 1e-4;
    cfg.check_aperture_seal = 0;
    cfg.min_coverage_pct = 99.9;
    cfg.ray_grid_n = 120;
    cfg.max_envelope_mm[0] = 2000.0;
    cfg.max_envelope_mm[1] = 2000.0;
    cfg.max_envelope_mm[2] = 2000.0;
    cfg.min_wall_mm = 1.0;
    cfg.check_spring = 0;
    cfg.spring_c_min = 4.0;
    cfg.spring_c_max = 12.0;
    cfg.check_kd_carton = 0;
    cfg.min_kd_reduction_pct = 0.0;
    cfg.min_fos = 1.50;
    cfg.max_deflection_mm = 5.0;
    cfg.min_modal_hz = 25.0;
    cfg.max_tsai_wu = 1.0;
    cfg.require_thermal_clearance = 1;
    return cfg;
}

static inline int rw_prod_run_gates(
    const RwProdAssembly *asm_doc,
    const RwProdGateConfig *cfg_in,
    const RwProdCaeSummary *cae_in,
    const char *step_path,
    const char *glb_path,
    RwProdSignoffReport *rep
) {
    if (!asm_doc || !rep) return -1;
    RwProdGateConfig cfg = cfg_in ? *cfg_in : rw_prod_default_gate_config();
    if (cfg.ray_grid_n <= 0) cfg.ray_grid_n = 120;
    if (cfg.min_coverage_pct <= 0.0) cfg.min_coverage_pct = 99.9;
    if (cfg.spring_c_min <= 0.0) cfg.spring_c_min = 4.0;
    if (cfg.spring_c_max <= 0.0) cfg.spring_c_max = 12.0;
    if (cfg.min_fos <= 0.0) cfg.min_fos = 1.50;
    if (cfg.max_tsai_wu <= 0.0) cfg.max_tsai_wu = 1.0;

    memset(rep, 0, sizeof(*rep));
    rw_prod_copy_str_(rep->assembly_name, sizeof(rep->assembly_name), asm_doc->name);
    rw_prod_get_timestamp_utc_(rep->timestamp_utc, sizeof(rep->timestamp_utc));
    rep->total_parts = asm_doc->part_cnt;
    if (cae_in) rep->cae = *cae_in;

    /* ------------------------------------------------------------------------
     * Gate 1: G1_MANIFOLD_INTEGRITY
     * ------------------------------------------------------------------------ */
    uint32_t g1_fails = 0;
    double asm_bmin[3] = { 1e30, 1e30, 1e30 };
    double asm_bmax[3] = { -1e30, -1e30, -1e30 };
    double min_thick = 1e30;

    rep->bom_cnt = asm_doc->part_cnt;
    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwProdPart *p = &asm_doc->parts[i];
        RwTopologyReport tr = rw_analyze_topology(&p->mesh);
        int eq_ok = ((uint64_t)tr.t_cnt * 3u == (uint64_t)tr.e_cnt * 2u) ? 1 : 0;
        int ok = (tr.boundary_edges == 0 && tr.non_manifold_edges == 0 &&
                  eq_ok && tr.volume_mm3 > 0.0) ? 1 : 0;
        if (!ok) g1_fails++;

        rep->total_verts += tr.v_cnt;
        rep->total_edges += tr.e_cnt;
        rep->total_tris += tr.t_cnt;
        rep->total_volume_mm3 += tr.volume_mm3;
        double part_mass_g = tr.volume_mm3 * (p->mesh.density_kg_m3 * 1e-6);
        rep->total_mass_g += part_mass_g;

        if (tr.bmin.x < asm_bmin[0]) asm_bmin[0] = tr.bmin.x;
        if (tr.bmin.y < asm_bmin[1]) asm_bmin[1] = tr.bmin.y;
        if (tr.bmin.z < asm_bmin[2]) asm_bmin[2] = tr.bmin.z;
        if (tr.bmax.x > asm_bmax[0]) asm_bmax[0] = tr.bmax.x;
        if (tr.bmax.y > asm_bmax[1]) asm_bmax[1] = tr.bmax.y;
        if (tr.bmax.z > asm_bmax[2]) asm_bmax[2] = tr.bmax.z;

        double dx = tr.bmax.x - tr.bmin.x;
        double dy = tr.bmax.y - tr.bmin.y;
        double dz = tr.bmax.z - tr.bmin.z;
        double part_t = fmin(dx, fmin(dy, dz));
        if (part_t < min_thick) min_thick = part_t;

        RwProdBomRow *row = &rep->bom[i];
        rw_prod_copy_str_(row->name, sizeof(row->name), p->name);
        rw_prod_copy_str_(row->material_name, sizeof(row->material_name), p->material_name);
        row->v_cnt = tr.v_cnt;
        row->e_cnt = tr.e_cnt;
        row->t_cnt = tr.t_cnt;
        row->boundary_edges = tr.boundary_edges;
        row->non_manifold_edges = tr.non_manifold_edges;
        row->manifold_eq_ok = eq_ok;
        row->volume_mm3 = tr.volume_mm3;
        row->density_kg_m3 = p->mesh.density_kg_m3;
        row->mass_g = part_mass_g;
        row->passed = ok;
    }
    if (asm_doc->part_cnt == 0) {
        asm_bmin[0] = asm_bmin[1] = asm_bmin[2] = 0.0;
        asm_bmax[0] = asm_bmax[1] = asm_bmax[2] = 0.0;
        min_thick = 0.0;
    }

    RwProdGateResult *g1 = &rep->gates[0];
    rw_prod_copy_str_(g1->code, sizeof(g1->code), "G1_MANIFOLD_INTEGRITY");
    rw_prod_copy_str_(g1->name, sizeof(g1->name), "Manifold Topology Integrity");
    g1->passed = (asm_doc->part_cnt > 0 && g1_fails == 0) ? 1 : 0;
    g1->measured = (double)(asm_doc->part_cnt - g1_fails);
    g1->limit = (double)asm_doc->part_cnt;
    rw_prod_copy_str_(g1->unit, sizeof(g1->unit), "parts");
    snprintf(g1->detail, sizeof(g1->detail),
             "%u/%u watertight (3F==2E, V>0), total mass=%.2f g, tris=%u",
             asm_doc->part_cnt - g1_fails, asm_doc->part_cnt,
             rep->total_mass_g, rep->total_tris);

    /* ------------------------------------------------------------------------
     * Gate 2: G2_DMU_INTERFERENCE
     * ------------------------------------------------------------------------ */
    uint32_t clash_pairs = 0;
    uint32_t clash_hits = 0;
    double min_clr = 1e30;

    for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
        const RwProdPart *a = &asm_doc->parts[i];
        RwTopologyReport ta = a->topo_valid ? a->topo : rw_analyze_topology(&a->mesh);
        for (uint32_t j = i + 1; j < asm_doc->part_cnt; ++j) {
            const RwProdPart *b = &asm_doc->parts[j];
            /* Skip intentional mating pairs */
            if (a->allow_mate_touch != 0 && (a->allow_mate_touch & b->allow_mate_touch) != 0) {
                continue;
            }
            RwTopologyReport tb = b->topo_valid ? b->topo : rw_analyze_topology(&b->mesh);
            double aabb_d = rw_prod_aabb_dist_(ta.bmin, ta.bmax, tb.bmin, tb.bmax);
            if (aabb_d < min_clr) min_clr = aabb_d;

            if (rw_prod_aabb_overlap_(ta.bmin, ta.bmax, tb.bmin, tb.bmax, cfg.clash_tol_mm)) {
                uint32_t pair_hits = 0;
                for (uint32_t ti = 0; ti < a->mesh.t_cnt; ++ti) {
                    RwVec3 a0 = a->mesh.pos[a->mesh.tris[ti][0]];
                    RwVec3 a1 = a->mesh.pos[a->mesh.tris[ti][1]];
                    RwVec3 a2 = a->mesh.pos[a->mesh.tris[ti][2]];
                    for (uint32_t tj = 0; tj < b->mesh.t_cnt; ++tj) {
                        RwVec3 b0 = b->mesh.pos[b->mesh.tris[tj][0]];
                        RwVec3 b1 = b->mesh.pos[b->mesh.tris[tj][1]];
                        RwVec3 b2 = b->mesh.pos[b->mesh.tris[tj][2]];
                        if (rw_prod_tri_tri_intersect_(a0, a1, a2, b0, b1, b2, cfg.clash_tol_mm)) {
                            pair_hits++;
                            clash_hits++;
                            if (pair_hits >= 16u) break;
                        }
                    }
                    if (pair_hits >= 16u) break;
                }
                if (pair_hits > 0) clash_pairs++;
            }
        }
    }
    if (min_clr > 1e20) min_clr = 0.0;
    rep->clash_pairs = clash_pairs;
    rep->clash_tri_hits = clash_hits;
    rep->min_clearance_mm = min_clr;

    RwProdGateResult *g2 = &rep->gates[1];
    rw_prod_copy_str_(g2->code, sizeof(g2->code), "G2_DMU_INTERFERENCE");
    rw_prod_copy_str_(g2->name, sizeof(g2->name), "DMU Interference & Clearance");
    g2->passed = (clash_pairs == 0 && min_clr >= cfg.min_clearance_mm) ? 1 : 0;
    g2->measured = (double)clash_pairs;
    g2->limit = 0.0;
    rw_prod_copy_str_(g2->unit, sizeof(g2->unit), "clashes");
    snprintf(g2->detail, sizeof(g2->detail),
             "clash_pairs=%u (tri_hits=%u), min_clearance=%.3f mm (req >= %.3f)",
             clash_pairs, clash_hits, min_clr, cfg.min_clearance_mm);

    /* ------------------------------------------------------------------------
     * Gate 3: G3_OPTICAL_ENVELOPE_SEAL
     * ------------------------------------------------------------------------ */
    RwProdGateResult *g3 = &rep->gates[2];
    rw_prod_copy_str_(g3->code, sizeof(g3->code), "G3_OPTICAL_ENVELOPE_SEAL");
    if (cfg.check_aperture_seal) {
        rw_prod_copy_str_(g3->name, sizeof(g3->name), "Optical Aperture Seal (-Z Ray Grid)");
        int N = cfg.ray_grid_n;
        double x0 = cfg.aperture_min[0], x1 = cfg.aperture_max[0];
        double y0 = cfg.aperture_min[1], y1 = cfg.aperture_max[1];
        double ap_w = (x1 > x0) ? (x1 - x0) : 0.0;
        double ap_h = (y1 > y0) ? (y1 - y0) : 0.0;
        double ap_area = ap_w * ap_h;

        /* Precollect eligible part XY bounds for fast rejection */
        uint32_t elig_idx[RW_PROD_MAX_PARTS];
        double p_xmin[RW_PROD_MAX_PARTS], p_xmax[RW_PROD_MAX_PARTS];
        double p_ymin[RW_PROD_MAX_PARTS], p_ymax[RW_PROD_MAX_PARTS];
        uint32_t elig_cnt = 0;
        for (uint32_t i = 0; i < asm_doc->part_cnt; ++i) {
            const RwProdPart *p = &asm_doc->parts[i];
            if ((p->role_flags & (RW_PROD_ROLE_OPAQUE_SHIELD | RW_PROD_ROLE_STRUCTURAL)) == 0) {
                continue;
            }
            RwTopologyReport tr = p->topo_valid ? p->topo : rw_analyze_topology(&p->mesh);
            elig_idx[elig_cnt] = i;
            p_xmin[elig_cnt] = tr.bmin.x;
            p_xmax[elig_cnt] = tr.bmax.x;
            p_ymin[elig_cnt] = tr.bmin.y;
            p_ymax[elig_cnt] = tr.bmax.y;
            elig_cnt++;
        }

        uint32_t total_rays = (uint32_t)N * (uint32_t)N;
        uint32_t hit_rays = 0;
        for (int iy = 0; iy < N; ++iy) {
            double ry = y0 + (iy + 0.5) * ap_h / (double)N;
            for (int ix = 0; ix < N; ++ix) {
                double rx = x0 + (ix + 0.5) * ap_w / (double)N;
                int hit = 0;
                for (uint32_t e = 0; e < elig_cnt && !hit; ++e) {
                    if (rx < p_xmin[e] - 1e-6 || rx > p_xmax[e] + 1e-6 ||
                        ry < p_ymin[e] - 1e-6 || ry > p_ymax[e] + 1e-6) {
                        continue;
                    }
                    const RwMesh *m = &asm_doc->parts[elig_idx[e]].mesh;
                    for (uint32_t t = 0; t < m->t_cnt; ++t) {
                        RwVec3 v0 = m->pos[m->tris[t][0]];
                        RwVec3 v1 = m->pos[m->tris[t][1]];
                        RwVec3 v2 = m->pos[m->tris[t][2]];
                        if (rw_prod_ray_neg_z_hits_tri_(rx, ry, v0, v1, v2)) {
                            hit = 1;
                            break;
                        }
                    }
                }
                if (hit) hit_rays++;
            }
        }

        rep->ray_total = total_rays;
        rep->ray_hit = hit_rays;
        rep->ray_leak = total_rays - hit_rays;
        rep->coverage_pct = (total_rays > 0) ? (100.0 * (double)hit_rays / (double)total_rays) : 0.0;
        rep->leak_area_mm2 = (total_rays > 0) ? (ap_area * (double)rep->ray_leak / (double)total_rays) : 0.0;

        g3->passed = (total_rays > 0 && rep->coverage_pct >= cfg.min_coverage_pct) ? 1 : 0;
        g3->measured = rep->coverage_pct;
        g3->limit = cfg.min_coverage_pct;
        rw_prod_copy_str_(g3->unit, sizeof(g3->unit), "%");
        snprintf(g3->detail, sizeof(g3->detail),
                 "%u/%u rays blocked (%dx%d grid), leak_area=%.2f mm^2",
                 hit_rays, total_rays, N, N, rep->leak_area_mm2);
    } else {
        rw_prod_copy_str_(g3->name, sizeof(g3->name), "Assembly Bounding Envelope");
        double env_x = asm_bmax[0] - asm_bmin[0];
        double env_y = asm_bmax[1] - asm_bmin[1];
        double env_z = asm_bmax[2] - asm_bmin[2];
        double max_ratio = 0.0;
        int ok = 1;
        if (cfg.max_envelope_mm[0] > 0.0) {
            max_ratio = fmax(max_ratio, env_x / cfg.max_envelope_mm[0]);
            if (env_x > cfg.max_envelope_mm[0]) ok = 0;
        }
        if (cfg.max_envelope_mm[1] > 0.0) {
            max_ratio = fmax(max_ratio, env_y / cfg.max_envelope_mm[1]);
            if (env_y > cfg.max_envelope_mm[1]) ok = 0;
        }
        if (cfg.max_envelope_mm[2] > 0.0) {
            max_ratio = fmax(max_ratio, env_z / cfg.max_envelope_mm[2]);
            if (env_z > cfg.max_envelope_mm[2]) ok = 0;
        }
        rep->coverage_pct = 100.0;
        g3->passed = ok;
        g3->measured = max_ratio * 100.0;
        g3->limit = 100.0;
        rw_prod_copy_str_(g3->unit, sizeof(g3->unit), "% env");
        snprintf(g3->detail, sizeof(g3->detail),
                 "BBox=%.1fx%.1fx%.1f mm vs limit=%.1fx%.1fx%.1f mm",
                 env_x, env_y, env_z,
                 cfg.max_envelope_mm[0], cfg.max_envelope_mm[1], cfg.max_envelope_mm[2]);
    }

    /* ------------------------------------------------------------------------
     * Gate 4: G4_DFM_PACKAGING
     * ------------------------------------------------------------------------ */
    double env_x = asm_bmax[0] - asm_bmin[0];
    double env_y = asm_bmax[1] - asm_bmin[1];
    double env_z = asm_bmax[2] - asm_bmin[2];
    double dep_l = (env_x * env_y * env_z) * 1e-6; /* mm^3 -> L */
    rep->min_part_thickness_mm = min_thick;
    rep->deployed_vol_l = dep_l;

    int g4_ok = (min_thick >= cfg.min_wall_mm) ? 1 : 0;
    if (cfg.check_spring) {
        if (cfg.spring_wire_dia_mm > 0.0) {
            rep->spring_index = cfg.spring_mean_dia_mm / cfg.spring_wire_dia_mm;
            if (rep->spring_index < cfg.spring_c_min || rep->spring_index > cfg.spring_c_max) {
                g4_ok = 0;
            }
        } else {
            g4_ok = 0;
        }
    }
    if (cfg.check_kd_carton) {
        double kd_l = (cfg.kd_carton_mm[0] * cfg.kd_carton_mm[1] * cfg.kd_carton_mm[2]) * 1e-6;
        rep->kd_vol_l = kd_l;
        rep->kd_reduction_pct = (dep_l > 1e-9) ? (100.0 * (dep_l - kd_l) / dep_l) : 0.0;
        if (rep->kd_reduction_pct < cfg.min_kd_reduction_pct) {
            g4_ok = 0;
        }
    } else {
        rep->kd_vol_l = dep_l;
        rep->kd_reduction_pct = 0.0;
    }

    RwProdGateResult *g4 = &rep->gates[3];
    rw_prod_copy_str_(g4->code, sizeof(g4->code), "G4_DFM_PACKAGING");
    rw_prod_copy_str_(g4->name, sizeof(g4->name), "DFM Wall/Spring & KD Packaging");
    g4->passed = g4_ok;
    g4->measured = min_thick;
    g4->limit = cfg.min_wall_mm;
    rw_prod_copy_str_(g4->unit, sizeof(g4->unit), "mm");
    snprintf(g4->detail, sizeof(g4->detail),
             "min_thick=%.2f mm (req >= %.2f), spring_C=%.2f, KD=%.2f L vs dep=%.2f L (%.1f%% red)",
             min_thick, cfg.min_wall_mm, rep->spring_index,
             rep->kd_vol_l, rep->deployed_vol_l, rep->kd_reduction_pct);

    /* ------------------------------------------------------------------------
     * Gate 5: G5_MULTIPHYSICS_CAE_SIGNOFF
     * ------------------------------------------------------------------------ */
    RwProdGateResult *g5 = &rep->gates[4];
    rw_prod_copy_str_(g5->code, sizeof(g5->code), "G5_MULTIPHYSICS_CAE_SIGNOFF");
    rw_prod_copy_str_(g5->name, sizeof(g5->name), "C3D10 Multiphysics CAE Sign-Off");
    if (cae_in) {
        int ok = 1;
        if (cae_in->fos_p99 < cfg.min_fos) ok = 0;
        if (cfg.max_deflection_mm > 0.0 && cae_in->u_max_mm > cfg.max_deflection_mm) ok = 0;
        if (cfg.min_modal_hz > 0.0 && cae_in->f1_hz < cfg.min_modal_hz) ok = 0;
        if (cfg.require_thermal_clearance && cae_in->thermal_clearance_margin_mm <= 0.0) ok = 0;
        if (cae_in->tsai_wu_max >= cfg.max_tsai_wu) ok = 0;

        g5->passed = ok;
        g5->measured = cae_in->fos_p99;
        g5->limit = cfg.min_fos;
        rw_prod_copy_str_(g5->unit, sizeof(g5->unit), "FOS");
        snprintf(g5->detail, sizeof(g5->detail),
                 "FOS=%.2f, u_max=%.3f mm, f1=%.1f Hz, dT_clr=%.3f mm, TW=%.3f",
                 cae_in->fos_p99, cae_in->u_max_mm, cae_in->f1_hz,
                 cae_in->thermal_clearance_margin_mm, cae_in->tsai_wu_max);
    } else {
        g5->passed = 0;
        g5->measured = 0.0;
        g5->limit = cfg.min_fos;
        rw_prod_copy_str_(g5->unit, sizeof(g5->unit), "FOS");
        rw_prod_copy_str_(g5->detail, sizeof(g5->detail), "No C3D10 CAE summary provided");
    }

    /* ------------------------------------------------------------------------
     * Gate 6: G6_STEP_GLB_ROUNDTRIP
     * ------------------------------------------------------------------------ */
    int step_ok = 0;
    if (step_path && step_path[0]) {
        FILE *sf = fopen(step_path, "rb");
        if (sf) {
            fseek(sf, 0, SEEK_END);
            long sz = ftell(sf);
            fseek(sf, 0, SEEK_SET);
            if (sz > 0) {
                rep->step_file_bytes = (uint64_t)sz;
                char *buf = (char *)malloc((size_t)sz + 1u);
                if (buf) {
                    size_t nr = fread(buf, 1, (size_t)sz, sf);
                    buf[nr] = '\0';
                    rep->step_brep_cnt = rw_prod_count_substr_(buf, nr, "MANIFOLD_SOLID_BREP(");
                    rep->step_face_cnt = rw_prod_count_substr_(buf, nr, "FACE_SURFACE(");
                    rep->step_has_end_marker = (rw_prod_count_substr_(buf, nr, "END-ISO-10303-21;") > 0) ? 1 : 0;
                    free(buf);
                }
            }
            fclose(sf);
            step_ok = (rep->step_brep_cnt == asm_doc->part_cnt &&
                       rep->step_face_cnt == rep->total_tris &&
                       rep->step_has_end_marker == 1) ? 1 : 0;
        }
    }

    int glb_ok = 0;
    if (glb_path && glb_path[0]) {
        FILE *gf = fopen(glb_path, "rb");
        if (gf) {
            fseek(gf, 0, SEEK_END);
            long sz = ftell(gf);
            fseek(gf, 0, SEEK_SET);
            if (sz >= 28) {
                rep->glb_file_bytes = (uint64_t)sz;
                uint8_t hdr[20];
                if (fread(hdr, 1, 20, gf) == 20) {
                    rep->glb_magic = (uint32_t)hdr[0] | ((uint32_t)hdr[1] << 8) |
                                     ((uint32_t)hdr[2] << 16) | ((uint32_t)hdr[3] << 24);
                    rep->glb_version = (uint32_t)hdr[4] | ((uint32_t)hdr[5] << 8) |
                                       ((uint32_t)hdr[6] << 16) | ((uint32_t)hdr[7] << 24);
                    rep->glb_declared_len = (uint32_t)hdr[8] | ((uint32_t)hdr[9] << 8) |
                                            ((uint32_t)hdr[10] << 16) | ((uint32_t)hdr[11] << 24);
                    uint32_t jlen = (uint32_t)hdr[12] | ((uint32_t)hdr[13] << 8) |
                                    ((uint32_t)hdr[14] << 16) | ((uint32_t)hdr[15] << 24);
                    uint32_t jtyp = (uint32_t)hdr[16] | ((uint32_t)hdr[17] << 8) |
                                    ((uint32_t)hdr[18] << 16) | ((uint32_t)hdr[19] << 24);
                    rep->glb_json_aligned = (jtyp == 0x4E4F534Au && (jlen % 4u == 0u)) ? 1 : 0;

                    if (12u + 8u + jlen + 8u <= (uint64_t)sz) {
                        fseek(gf, (long)(12u + 8u + jlen), SEEK_SET);
                        uint8_t bhdr[8];
                        if (fread(bhdr, 1, 8, gf) == 8) {
                            uint32_t blen = (uint32_t)bhdr[0] | ((uint32_t)bhdr[1] << 8) |
                                            ((uint32_t)bhdr[2] << 16) | ((uint32_t)bhdr[3] << 24);
                            uint32_t btyp = (uint32_t)bhdr[4] | ((uint32_t)bhdr[5] << 8) |
                                            ((uint32_t)bhdr[6] << 16) | ((uint32_t)bhdr[7] << 24);
                            rep->glb_bin_aligned = (btyp == 0x004E4942u && (blen % 4u == 0u)) ? 1 : 0;
                        }
                    }
                }
            }
            fclose(gf);
            glb_ok = (rep->glb_magic == 0x46546C67u &&
                      rep->glb_version == 2u &&
                      (uint64_t)rep->glb_declared_len == rep->glb_file_bytes &&
                      rep->glb_json_aligned == 1 &&
                      rep->glb_bin_aligned == 1) ? 1 : 0;
        }
    }

    RwProdGateResult *g6 = &rep->gates[5];
    rw_prod_copy_str_(g6->code, sizeof(g6->code), "G6_STEP_GLB_ROUNDTRIP");
    rw_prod_copy_str_(g6->name, sizeof(g6->name), "STEP AP214 & GLB v2 Round-Trip");
    g6->passed = (step_ok && glb_ok) ? 1 : 0;
    g6->measured = (double)rep->step_face_cnt;
    g6->limit = (double)rep->total_tris;
    rw_prod_copy_str_(g6->unit, sizeof(g6->unit), "faces");
    snprintf(g6->detail, sizeof(g6->detail),
             "STEP: brep=%u/%u faces=%u/%u end=%d | GLB: v%u bytes=%llu align=%d/%d",
             rep->step_brep_cnt, asm_doc->part_cnt,
             rep->step_face_cnt, rep->total_tris, rep->step_has_end_marker,
             rep->glb_version, (unsigned long long)rep->glb_file_bytes,
             rep->glb_json_aligned, rep->glb_bin_aligned);

    /* Final verdict */
    int pass_cnt = 0;
    for (int i = 0; i < RW_PROD_GATE_COUNT; ++i) {
        if (rep->gates[i].passed) pass_cnt++;
    }
    rep->gates_passed = pass_cnt;
    rep->overall_pass = (pass_cnt == RW_PROD_GATE_COUNT) ? 1 : 0;
    return rep->overall_pass ? 0 : 1;
}

/* ============================================================================
 * 10. Bilingual Metrology JSON & HTML Production Sign-Off Certificate Writers
 * ============================================================================ */

static inline int rw_prod_write_json(const RwProdSignoffReport *rep, const char *path) {
    if (!rep || !path) return -1;
    FILE *fp = fopen(path, "wb");
    if (!fp) return -2;

    fputs("{\n", fp);
    fputs("  \"assembly_name\": ", fp);
    rw_prod_write_json_str_(fp, rep->assembly_name);
    fputs(",\n  \"timestamp_utc\": ", fp);
    rw_prod_write_json_str_(fp, rep->timestamp_utc);
    fprintf(fp, ",\n  \"overall_pass\": %s", rep->overall_pass ? "true" : "false");
    fprintf(fp, ",\n  \"gates_passed\": %d", rep->gates_passed);
    fprintf(fp, ",\n  \"gates_total\": %d", RW_PROD_GATE_COUNT);
    fprintf(fp, ",\n  \"summary\": {\n"
                "    \"parts\": %u, \"vertices\": %u, \"edges\": %u, \"triangles\": %u,\n"
                "    \"volume_mm3\": %.4f, \"mass_g\": %.4f,\n"
                "    \"clash_pairs\": %u, \"clash_tri_hits\": %u, \"min_clearance_mm\": %.4f,\n"
                "    \"ray_total\": %u, \"ray_hit\": %u, \"ray_leak\": %u, \"coverage_pct\": %.4f, \"leak_area_mm2\": %.4f,\n"
                "    \"min_part_thickness_mm\": %.4f, \"spring_index\": %.4f, \"deployed_vol_l\": %.4f, \"kd_vol_l\": %.4f, \"kd_reduction_pct\": %.2f\n"
                "  },\n",
            rep->total_parts, rep->total_verts, rep->total_edges, rep->total_tris,
            rep->total_volume_mm3, rep->total_mass_g,
            rep->clash_pairs, rep->clash_tri_hits, rep->min_clearance_mm,
            rep->ray_total, rep->ray_hit, rep->ray_leak, rep->coverage_pct, rep->leak_area_mm2,
            rep->min_part_thickness_mm, rep->spring_index, rep->deployed_vol_l, rep->kd_vol_l, rep->kd_reduction_pct);

    fputs("  \"cae\": {\n    \"solver\": ", fp);
    rw_prod_write_json_str_(fp, rep->cae.solver_name);
    fprintf(fp,
            ", \"p99_von_mises_mpa\": %.4f, \"fos_p99\": %.4f, \"u_max_mm\": %.4f,\n"
            "    \"f1_hz\": %.4f, \"thermal_stress_mpa\": %.4f, \"thermal_clearance_margin_mm\": %.4f,\n"
            "    \"snap_insertion_n\": %.4f, \"snap_retention_n\": %.4f, \"tsai_wu_max\": %.4f\n  },\n",
            rep->cae.p99_von_mises_mpa, rep->cae.fos_p99, rep->cae.u_max_mm,
            rep->cae.f1_hz, rep->cae.thermal_stress_mpa, rep->cae.thermal_clearance_margin_mm,
            rep->cae.snap_insertion_n, rep->cae.snap_retention_n, rep->cae.tsai_wu_max);

    fprintf(fp,
            "  \"roundtrip\": {\n"
            "    \"step_brep_cnt\": %u, \"step_face_cnt\": %u, \"step_has_end_marker\": %s, \"step_file_bytes\": %llu,\n"
            "    \"glb_magic\": \"0x%08X\", \"glb_version\": %u, \"glb_declared_len\": %u, \"glb_file_bytes\": %llu,\n"
            "    \"glb_json_aligned\": %s, \"glb_bin_aligned\": %s\n"
            "  },\n",
            rep->step_brep_cnt, rep->step_face_cnt, rep->step_has_end_marker ? "true" : "false",
            (unsigned long long)rep->step_file_bytes,
            rep->glb_magic, rep->glb_version, rep->glb_declared_len,
            (unsigned long long)rep->glb_file_bytes,
            rep->glb_json_aligned ? "true" : "false", rep->glb_bin_aligned ? "true" : "false");

    fputs("  \"gates\": [\n", fp);
    for (int i = 0; i < RW_PROD_GATE_COUNT; ++i) {
        const RwProdGateResult *g = &rep->gates[i];
        fputs("    {\"code\": ", fp);
        rw_prod_write_json_str_(fp, g->code);
        fputs(", \"name\": ", fp);
        rw_prod_write_json_str_(fp, g->name);
        fprintf(fp, ", \"passed\": %s, \"measured\": %.4f, \"limit\": %.4f, \"unit\": ",
                g->passed ? "true" : "false", g->measured, g->limit);
        rw_prod_write_json_str_(fp, g->unit);
        fputs(", \"detail\": ", fp);
        rw_prod_write_json_str_(fp, g->detail);
        fprintf(fp, "}%s\n", (i + 1 < RW_PROD_GATE_COUNT) ? "," : "");
    }
    fputs("  ],\n  \"bom\": [\n", fp);
    for (uint32_t i = 0; i < rep->bom_cnt; ++i) {
        const RwProdBomRow *b = &rep->bom[i];
        fputs("    {\"name\": ", fp);
        rw_prod_write_json_str_(fp, b->name);
        fputs(", \"material\": ", fp);
        rw_prod_write_json_str_(fp, b->material_name);
        fprintf(fp,
                ", \"v\": %u, \"e\": %u, \"f\": %u, \"manifold_eq_ok\": %s, \"volume_mm3\": %.4f, \"density_kg_m3\": %.1f, \"mass_g\": %.4f, \"passed\": %s}%s\n",
                b->v_cnt, b->e_cnt, b->t_cnt,
                b->manifold_eq_ok ? "true" : "false",
                b->volume_mm3, b->density_kg_m3, b->mass_g,
                b->passed ? "true" : "false",
                (i + 1 < rep->bom_cnt) ? "," : "");
    }
    fputs("  ]\n}\n", fp);

    int rc = ferror(fp) ? -3 : 0;
    fclose(fp);
    return rc;
}

static inline int rw_prod_write_html(
    const RwProdSignoffReport *rep,
    const char *path,
    const char *lang,
    const char *img_paths[],
    int img_cnt
) {
    if (!rep || !path) return -1;
    FILE *fp = fopen(path, "wb");
    if (!fp) return -2;

    int is_zh = (lang && (strncmp(lang, "zh", 2) == 0)) ? 1 : 0;
    const char *verdict_word = rep->overall_pass ? "PASS" : "FAIL";
    const char *badge_bg = rep->overall_pass ? "#0f766e" : "#b91c1c";

    fprintf(fp,
        "<!DOCTYPE html>\n<html lang=\"%s\">\n<head>\n"
        "<meta charset=\"UTF-8\">\n"
        "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1.0\">\n"
        "<title>RattleWorks %s</title>\n"
        "<style>\n"
        ":root{--bg:#f4f5f7;--card:#ffffff;--fg:#111827;--muted:#4b5563;--line:#d1d5db;--pass:#0f766e;--fail:#b91c1c;--accent:#1f2937}\n"
        "@media (prefers-color-scheme:dark){:root{--bg:#0b0f14;--card:#111827;--fg:#f3f4f6;--muted:#9ca3af;--line:#374151;--pass:#14b8a6;--fail:#f87171;--accent:#e5e7eb}}\n"
        "*{box-sizing:border-box;margin:0;padding:0}\n"
        "body{font-family:ui-sans-serif,system-ui,-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;background:var(--bg);color:var(--fg);padding:24px;line-height:1.45}\n"
        ".wrap{max-width:1120px;margin:0 auto}\n"
        ".hdr{display:flex;justify-content:space-between;align-items:center;border-bottom:2px solid var(--fg);padding-bottom:16px;margin-bottom:20px;gap:16px;flex-wrap:wrap}\n"
        ".hdr h1{font-size:20px;letter-spacing:.02em;font-weight:700}\n"
        ".hdr .sub{font-size:12px;color:var(--muted);font-family:ui-monospace,SFMono-Regular,Menlo,monospace}\n"
        ".verdict{display:flex;align-items:center;gap:10px;padding:10px 16px;border-radius:4px;color:#fff;font-weight:700;font-size:14px;letter-spacing:.04em;background:%s}\n"
        ".kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-bottom:20px}\n"
        ".kpi{background:var(--card);border:1px solid var(--line);padding:12px 14px}\n"
        ".kpi .lbl{font-size:11px;text-transform:uppercase;color:var(--muted);letter-spacing:.05em}\n"
        ".kpi .val{font-size:20px;font-weight:700;font-family:ui-monospace,SFMono-Regular,Menlo,monospace;margin-top:4px}\n"
        ".sec{background:var(--card);border:1px solid var(--line);margin-bottom:18px;padding:16px}\n"
        ".sec h2{font-size:13px;text-transform:uppercase;letter-spacing:.06em;border-bottom:1px solid var(--line);padding-bottom:8px;margin-bottom:12px}\n"
        "table{width:100%%;border-collapse:collapse;font-size:12px;font-family:ui-monospace,SFMono-Regular,Menlo,monospace}\n"
        "th,td{padding:7px 8px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}\n"
        "th{font-size:11px;color:var(--muted);text-transform:uppercase}\n"
        ".num{text-align:right}\n"
        ".pill{display:inline-block;padding:2px 8px;border-radius:2px;font-weight:700;font-size:11px;color:#fff}\n"
        ".ok{background:var(--pass)}.ng{background:var(--fail)}\n"
        ".gallery{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:12px}\n"
        ".gallery img{width:100%%;height:auto;border:1px solid var(--line);display:block}\n"
        "@media print{body{background:#fff;color:#000;padding:0}.sec,.kpi{border-color:#999;background:#fff}}\n"
        "</style>\n</head>\n<body>\n<div class=\"wrap\">\n",
        is_zh ? "zh-CN" : "en-US",
        is_zh ? "生产签核证书" : "Production Sign-Off Certificate",
        badge_bg
    );

    /* Header */
    fprintf(fp, "<div class=\"hdr\"><div><h1>RATTLEWORKS // %s</h1><div class=\"sub\">",
            is_zh ? "量产 CAE &amp; DMU 签核证书" : "PRODUCTION CAE &amp; DMU SIGN-OFF CERTIFICATE");
    rw_prod_write_html_esc_(fp, rep->assembly_name);
    fprintf(fp, " &bull; %s</div></div>", rep->timestamp_utc);

    fprintf(fp,
        "<div class=\"verdict\">"
        "<svg width=\"18\" height=\"18\" viewBox=\"0 0 24 24\" fill=\"none\" stroke=\"#fff\" stroke-width=\"3\">"
        "%s</svg>"
        "OVERALL PRODUCTION VERDICT: %s (%d/%d GATES)</div></div>\n",
        rep->overall_pass
            ? "<polyline points=\"20 6 9 17 4 12\"/>"
            : "<line x1=\"18\" y1=\"6\" x2=\"6\" y2=\"18\"/><line x1=\"6\" y1=\"6\" x2=\"18\" y2=\"18\"/>",
        verdict_word, rep->gates_passed, RW_PROD_GATE_COUNT
    );

    /* KPI Strip */
    fprintf(fp,
        "<div class=\"kpis\">"
        "<div class=\"kpi\"><div class=\"lbl\">%s</div><div class=\"val\">%u</div></div>"
        "<div class=\"kpi\"><div class=\"lbl\">%s</div><div class=\"val\">%u</div></div>"
        "<div class=\"kpi\"><div class=\"lbl\">%s</div><div class=\"val\">%.2f g</div></div>"
        "<div class=\"kpi\"><div class=\"lbl\">%s</div><div class=\"val\">%.2f</div></div>"
        "<div class=\"kpi\"><div class=\"lbl\">%s</div><div class=\"val\">%.1f Hz</div></div>"
        "<div class=\"kpi\"><div class=\"lbl\">%s</div><div class=\"val\">%u</div></div>"
        "</div>\n",
        is_zh ? "零件数" : "Parts", rep->total_parts,
        is_zh ? "总三角面" : "Total Faces", rep->total_tris,
        is_zh ? "总质量" : "Total Mass", rep->total_mass_g,
        is_zh ? "P99 安全系数" : "FOS (P99)", rep->cae.fos_p99,
        is_zh ? "一阶模态" : "Modal f1", rep->cae.f1_hz,
        is_zh ? "STEP 面实体" : "STEP Faces", rep->step_face_cnt
    );

    /* 6-Gate Table */
    fprintf(fp, "<div class=\"sec\"><h2>%s</h2><table><thead><tr>"
                "<th>%s</th><th>%s</th><th>%s</th><th class=\"num\">%s</th><th class=\"num\">%s</th><th>%s</th>"
                "</tr></thead><tbody>\n",
            is_zh ? "6 门控生产签核矩阵" : "6-Gate Production Sign-Off Matrix",
            is_zh ? "门控代码" : "Gate Code",
            is_zh ? "检查项" : "Check Name",
            is_zh ? "状态" : "Status",
            is_zh ? "实测值" : "Measured",
            is_zh ? "门限" : "Limit",
            is_zh ? "详情" : "Detail");
    for (int i = 0; i < RW_PROD_GATE_COUNT; ++i) {
        const RwProdGateResult *g = &rep->gates[i];
        fputs("<tr><td>", fp);
        rw_prod_write_html_esc_(fp, g->code);
        fputs("</td><td>", fp);
        rw_prod_write_html_esc_(fp, g->name);
        fprintf(fp, "</td><td><span class=\"pill %s\">%s</span></td>"
                    "<td class=\"num\">%.3f %s</td><td class=\"num\">%.3f %s</td><td>",
                g->passed ? "ok" : "ng", g->passed ? "PASS" : "FAIL",
                g->measured, g->unit, g->limit, g->unit);
        rw_prod_write_html_esc_(fp, g->detail);
        fputs("</td></tr>\n", fp);
    }
    fputs("</tbody></table></div>\n", fp);

    /* C3D10 CAE Summary */
    fprintf(fp, "<div class=\"sec\"><h2>%s</h2><table><thead><tr>"
                "<th>%s</th><th class=\"num\">P99 VM (MPa)</th><th class=\"num\">FOS</th>"
                "<th class=\"num\">u_max (mm)</th><th class=\"num\">f1 (Hz)</th>"
                "<th class=\"num\">dT Stress (MPa)</th><th class=\"num\">dT Clear (mm)</th>"
                "<th class=\"num\">Snap In/Ret (N)</th><th class=\"num\">Tsai-Wu</th>"
                "</tr></thead><tbody><tr><td>",
            is_zh ? "C3D10 多物理场 CAE 汇总" : "C3D10 Multiphysics CAE Summary",
            is_zh ? "求解器" : "Solver");
    rw_prod_write_html_esc_(fp, rep->cae.solver_name[0] ? rep->cae.solver_name : "C3D10_TET10");
    fprintf(fp,
            "</td><td class=\"num\">%.2f</td><td class=\"num\">%.2f</td>"
            "<td class=\"num\">%.3f</td><td class=\"num\">%.1f</td>"
            "<td class=\"num\">%.2f</td><td class=\"num\">%.3f</td>"
            "<td class=\"num\">%.1f / %.1f</td><td class=\"num\">%.3f</td></tr></tbody></table></div>\n",
            rep->cae.p99_von_mises_mpa, rep->cae.fos_p99, rep->cae.u_max_mm, rep->cae.f1_hz,
            rep->cae.thermal_stress_mpa, rep->cae.thermal_clearance_margin_mm,
            rep->cae.snap_insertion_n, rep->cae.snap_retention_n, rep->cae.tsai_wu_max);

    /* Per-Part BOM */
    fprintf(fp, "<div class=\"sec\"><h2>%s</h2><table><thead><tr>"
                "<th>%s</th><th>%s</th><th class=\"num\">V / E / F</th><th>3F==2E</th>"
                "<th class=\"num\">%s</th><th class=\"num\">%s</th><th class=\"num\">%s</th><th>%s</th>"
                "</tr></thead><tbody>\n",
            is_zh ? "零件级拓扑与质量 BOM" : "Per-Part Topology &amp; Mass BOM",
            is_zh ? "零件" : "Part",
            is_zh ? "材料" : "Material",
            is_zh ? "体积 (mm^3)" : "Volume (mm^3)",
            is_zh ? "密度 (kg/m^3)" : "Density (kg/m^3)",
            is_zh ? "质量 (g)" : "Mass (g)",
            is_zh ? "状态" : "Status");
    for (uint32_t i = 0; i < rep->bom_cnt; ++i) {
        const RwProdBomRow *b = &rep->bom[i];
        fputs("<tr><td>", fp);
        rw_prod_write_html_esc_(fp, b->name);
        fputs("</td><td>", fp);
        rw_prod_write_html_esc_(fp, b->material_name);
        fprintf(fp,
                "</td><td class=\"num\">%u / %u / %u</td><td>%s</td>"
                "<td class=\"num\">%.2f</td><td class=\"num\">%.0f</td><td class=\"num\">%.3f</td>"
                "<td><span class=\"pill %s\">%s</span></td></tr>\n",
                b->v_cnt, b->e_cnt, b->t_cnt,
                b->manifold_eq_ok ? "OK" : "ERR",
                b->volume_mm3, b->density_kg_m3, b->mass_g,
                b->passed ? "ok" : "ng", b->passed ? "PASS" : "FAIL");
    }
    fputs("</tbody></table></div>\n", fp);

    /* Optional studio PNG gallery */
    if (img_paths && img_cnt > 0) {
        fprintf(fp, "<div class=\"sec\"><h2>%s</h2><div class=\"gallery\">",
                is_zh ? "渲染视图" : "Rendered Views");
        for (int i = 0; i < img_cnt; ++i) {
            if (!img_paths[i] || !img_paths[i][0]) continue;
            fputs("<img src=\"", fp);
            rw_prod_write_html_esc_(fp, img_paths[i]);
            fputs("\" alt=\"render\">", fp);
        }
        fputs("</div></div>\n", fp);
    }

    fputs("</div>\n</body>\n</html>\n", fp);
    int rc = ferror(fp) ? -3 : 0;
    fclose(fp);
    return rc;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_PRODUCTION_H */
