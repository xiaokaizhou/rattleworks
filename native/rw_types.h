#ifndef RW_TYPES_H
#define RW_TYPES_H

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#ifndef RW_PI
#define RW_PI 3.14159265358979323846
#endif

#ifndef RW_DEG2RAD
#define RW_DEG2RAD (RW_PI / 180.0)
#endif

#ifndef RW_RAD2DEG
#define RW_RAD2DEG (180.0 / RW_PI)
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct { double x, y; } RwVec2;
typedef struct { double x, y, z; } RwVec3;
typedef struct { double m[16]; } RwMat4; /* Column-major 4x4 */

typedef struct {
    RwVec3 *pos;
    RwVec3 *norm;
    float *rgba4;
    uint32_t (*tris)[3];
    uint32_t v_cnt, t_cnt;
    uint32_t v_cap, t_cap;
    double metallic, roughness;
    char name[64];
    double density_kg_m3;
    double youngs_gpa;
    double poisson;
    double yield_mpa;
    double thermal_k;
} RwMesh;

typedef struct {
    uint32_t v_cnt, e_cnt, t_cnt;
    uint32_t boundary_edges, non_manifold_edges;
    int32_t euler_chi;
    double volume_mm3, area_mm2, mass_g;
    RwVec3 com;
    double inertia[9]; /* 3x3 tensor about COM in g*mm^2 */
    RwVec3 bmin, bmax;
} RwTopologyReport;

/* ---------- Vector & Matrix helpers ---------- */
static inline RwVec2 rw_v2(double x, double y) { RwVec2 v = {x, y}; return v; }
static inline RwVec2 rw_v2_add(RwVec2 a, RwVec2 b) { return rw_v2(a.x + b.x, a.y + b.y); }
static inline RwVec2 rw_v2_sub(RwVec2 a, RwVec2 b) { return rw_v2(a.x - b.x, a.y - b.y); }
static inline RwVec2 rw_v2_scale(RwVec2 a, double s) { return rw_v2(a.x * s, a.y * s); }
static inline double rw_v2_dot(RwVec2 a, RwVec2 b) { return a.x * b.x + a.y * b.y; }
static inline double rw_v2_len(RwVec2 a) { return sqrt(a.x * a.x + a.y * a.y); }
static inline RwVec2 rw_v2_norm(RwVec2 a) {
    double l = rw_v2_len(a);
    return (l > 1e-15) ? rw_v2(a.x / l, a.y / l) : rw_v2(1.0, 0.0);
}

static inline RwVec3 rw_v3(double x, double y, double z) { RwVec3 v = {x, y, z}; return v; }
static inline RwVec3 rw_v3_add(RwVec3 a, RwVec3 b) { return rw_v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline RwVec3 rw_v3_sub(RwVec3 a, RwVec3 b) { return rw_v3(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline RwVec3 rw_v3_scale(RwVec3 a, double s) { return rw_v3(a.x * s, a.y * s, a.z * s); }
static inline double rw_v3_dot(RwVec3 a, RwVec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline RwVec3 rw_v3_cross(RwVec3 a, RwVec3 b) {
    return rw_v3(a.y * b.z - a.z * b.y,
                 a.z * b.x - a.x * b.z,
                 a.x * b.y - a.y * b.x);
}
static inline double rw_v3_len(RwVec3 a) { return sqrt(rw_v3_dot(a, a)); }
static inline RwVec3 rw_v3_norm(RwVec3 a) {
    double l = rw_v3_len(a);
    return (l > 1e-15) ? rw_v3(a.x / l, a.y / l, a.z / l) : rw_v3(0.0, 0.0, 1.0);
}
static inline RwVec3 rw_v3_min(RwVec3 a, RwVec3 b) {
    return rw_v3(a.x < b.x ? a.x : b.x, a.y < b.y ? a.y : b.y, a.z < b.z ? a.z : b.z);
}
static inline RwVec3 rw_v3_max(RwVec3 a, RwVec3 b) {
    return rw_v3(a.x > b.x ? a.x : b.x, a.y > b.y ? a.y : b.y, a.z > b.z ? a.z : b.z);
}

static inline RwMat4 rw_mat4_identity(void) {
    RwMat4 r;
    memset(&r, 0, sizeof(r));
    r.m[0] = r.m[5] = r.m[10] = r.m[15] = 1.0;
    return r;
}

static inline RwMat4 rw_mat4_translate(double tx, double ty, double tz) {
    RwMat4 r = rw_mat4_identity();
    r.m[12] = tx; r.m[13] = ty; r.m[14] = tz;
    return r;
}

static inline RwMat4 rw_mat4_rotate_axis(RwVec3 axis, double rad) {
    RwVec3 u = rw_v3_norm(axis);
    double c = cos(rad), s = sin(rad), ic = 1.0 - c;
    RwMat4 r = rw_mat4_identity();
    r.m[0] = u.x * u.x * ic + c;
    r.m[1] = u.y * u.x * ic + u.z * s;
    r.m[2] = u.z * u.x * ic - u.y * s;
    r.m[4] = u.x * u.y * ic - u.z * s;
    r.m[5] = u.y * u.y * ic + c;
    r.m[6] = u.z * u.y * ic + u.x * s;
    r.m[8] = u.x * u.z * ic + u.y * s;
    r.m[9] = u.y * u.z * ic - u.x * s;
    r.m[10] = u.z * u.z * ic + c;
    return r;
}

static inline RwMat4 rw_mat4_mul(RwMat4 a, RwMat4 b) {
    RwMat4 r;
    for (int col = 0; col < 4; ++col) {
        for (int row = 0; row < 4; ++row) {
            double s = 0.0;
            for (int k = 0; k < 4; ++k)
                s += a.m[k * 4 + row] * b.m[col * 4 + k];
            r.m[col * 4 + row] = s;
        }
    }
    return r;
}

static inline RwVec3 rw_mat4_mul_point(RwMat4 a, RwVec3 p) {
    return rw_v3(
        a.m[0] * p.x + a.m[4] * p.y + a.m[8]  * p.z + a.m[12],
        a.m[1] * p.x + a.m[5] * p.y + a.m[9]  * p.z + a.m[13],
        a.m[2] * p.x + a.m[6] * p.y + a.m[10] * p.z + a.m[14]
    );
}

static inline RwVec3 rw_mat4_mul_dir(RwMat4 a, RwVec3 d) {
    return rw_v3(
        a.m[0] * d.x + a.m[4] * d.y + a.m[8]  * d.z,
        a.m[1] * d.x + a.m[5] * d.y + a.m[9]  * d.z,
        a.m[2] * d.x + a.m[6] * d.y + a.m[10] * d.z
    );
}

/* ---------- Mesh lifecycle ---------- */
static inline void rw_mesh_init(RwMesh *m, const char *name) {
    memset(m, 0, sizeof(*m));
    if (name) {
        strncpy(m->name, name, sizeof(m->name) - 1);
    }
    m->metallic = 0.85;
    m->roughness = 0.30;
    m->density_kg_m3 = 2700.0; /* Al 6061-T6 default */
    m->youngs_gpa = 68.9;
    m->poisson = 0.33;
    m->yield_mpa = 276.0;
    m->thermal_k = 167.0;
}

static inline void rw_mesh_free(RwMesh *m) {
    free(m->pos);
    free(m->norm);
    free(m->rgba4);
    free(m->tris);
    memset(m, 0, sizeof(*m));
}

static inline uint32_t rw_mesh_add_vert(RwMesh *m, RwVec3 p, float r, float g, float b, float a) {
    if (m->v_cnt >= m->v_cap) {
        uint32_t ncap = m->v_cap ? m->v_cap * 2 : 64;
        RwVec3 *np = (RwVec3 *)realloc(m->pos, (size_t)ncap * sizeof(RwVec3));
        RwVec3 *nn = (RwVec3 *)realloc(m->norm, (size_t)ncap * sizeof(RwVec3));
        float *nc = (float *)realloc(m->rgba4, (size_t)ncap * 4 * sizeof(float));
        if (!np || !nn || !nc) return UINT32_MAX;
        m->pos = np; m->norm = nn; m->rgba4 = nc; m->v_cap = ncap;
    }
    uint32_t id = m->v_cnt++;
    m->pos[id] = p;
    m->norm[id] = rw_v3(0.0, 0.0, 1.0);
    m->rgba4[id * 4 + 0] = r;
    m->rgba4[id * 4 + 1] = g;
    m->rgba4[id * 4 + 2] = b;
    m->rgba4[id * 4 + 3] = a;
    return id;
}

static inline int rw_mesh_add_tri(RwMesh *m, uint32_t i0, uint32_t i1, uint32_t i2) {
    if (i0 == i1 || i1 == i2 || i2 == i0) return 0;
    if (m->t_cnt >= m->t_cap) {
        uint32_t ncap = m->t_cap ? m->t_cap * 2 : 128;
        uint32_t (*nt)[3] = (uint32_t (*)[3])realloc(m->tris, (size_t)ncap * sizeof(uint32_t[3]));
        if (!nt) return -1;
        m->tris = nt; m->t_cap = ncap;
    }
    m->tris[m->t_cnt][0] = i0;
    m->tris[m->t_cnt][1] = i1;
    m->tris[m->t_cnt][2] = i2;
    m->t_cnt++;
    return 1;
}

static inline void rw_mesh_recompute_normals(RwMesh *m) {
    for (uint32_t i = 0; i < m->v_cnt; ++i) m->norm[i] = rw_v3(0, 0, 0);
    for (uint32_t t = 0; t < m->t_cnt; ++t) {
        uint32_t i0 = m->tris[t][0], i1 = m->tris[t][1], i2 = m->tris[t][2];
        RwVec3 e1 = rw_v3_sub(m->pos[i1], m->pos[i0]);
        RwVec3 e2 = rw_v3_sub(m->pos[i2], m->pos[i0]);
        RwVec3 fn = rw_v3_cross(e1, e2);
        m->norm[i0] = rw_v3_add(m->norm[i0], fn);
        m->norm[i1] = rw_v3_add(m->norm[i1], fn);
        m->norm[i2] = rw_v3_add(m->norm[i2], fn);
    }
    for (uint32_t i = 0; i < m->v_cnt; ++i) m->norm[i] = rw_v3_norm(m->norm[i]);
}

static inline void rw_mesh_transform(RwMesh *m, RwMat4 tf) {
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        m->pos[i] = rw_mat4_mul_point(tf, m->pos[i]);
        m->norm[i] = rw_v3_norm(rw_mat4_mul_dir(tf, m->norm[i]));
    }
}

static inline int rw_mesh_append(RwMesh *dst, const RwMesh *src, RwMat4 tf, int flip_winding) {
    uint32_t base = dst->v_cnt;
    for (uint32_t i = 0; i < src->v_cnt; ++i) {
        RwVec3 p = rw_mat4_mul_point(tf, src->pos[i]);
        uint32_t id = rw_mesh_add_vert(dst, p,
            src->rgba4[i * 4 + 0], src->rgba4[i * 4 + 1],
            src->rgba4[i * 4 + 2], src->rgba4[i * 4 + 3]);
        if (id == UINT32_MAX) return -1;
    }
    for (uint32_t t = 0; t < src->t_cnt; ++t) {
        uint32_t a = base + src->tris[t][0];
        uint32_t b = base + src->tris[t][flip_winding ? 2 : 1];
        uint32_t c = base + src->tris[t][flip_winding ? 1 : 2];
        if (rw_mesh_add_tri(dst, a, b, c) < 0) return -1;
    }
    return 0;
}

/* ---------- Topology & Mass Properties Analyzer ---------- */
typedef struct {
    uint32_t a, b;
    uint32_t count;
} RwEdgeEntry;

static inline int rw_edge_cmp(const void *pa, const void *pb) {
    const RwEdgeEntry *ea = (const RwEdgeEntry *)pa;
    const RwEdgeEntry *eb = (const RwEdgeEntry *)pb;
    if (ea->a != eb->a) return (ea->a < eb->a) ? -1 : 1;
    if (ea->b != eb->b) return (ea->b < eb->b) ? -1 : 1;
    return 0;
}

static inline RwTopologyReport rw_analyze_topology(const RwMesh *m) {
    RwTopologyReport rep;
    memset(&rep, 0, sizeof(rep));
    if (!m || m->v_cnt == 0 || m->t_cnt == 0) return rep;

    rep.v_cnt = m->v_cnt;
    rep.t_cnt = m->t_cnt;

    /* Bounding box */
    rep.bmin = m->pos[0];
    rep.bmax = m->pos[0];
    for (uint32_t i = 1; i < m->v_cnt; ++i) {
        rep.bmin = rw_v3_min(rep.bmin, m->pos[i]);
        rep.bmax = rw_v3_max(rep.bmax, m->pos[i]);
    }

    /* Undirected edge list for manifold audit */
    size_t raw_e = (size_t)m->t_cnt * 3;
    RwEdgeEntry *edges = (RwEdgeEntry *)malloc(raw_e * sizeof(RwEdgeEntry));
    if (edges) {
        size_t k = 0;
        for (uint32_t t = 0; t < m->t_cnt; ++t) {
            for (int e = 0; e < 3; ++e) {
                uint32_t u = m->tris[t][e];
                uint32_t v = m->tris[t][(e + 1) % 3];
                if (u > v) { uint32_t tmp = u; u = v; v = tmp; }
                edges[k].a = u; edges[k].b = v; edges[k].count = 1;
                k++;
            }
        }
        qsort(edges, k, sizeof(RwEdgeEntry), rw_edge_cmp);
        size_t i = 0;
        while (i < k) {
            size_t j = i + 1;
            while (j < k && edges[j].a == edges[i].a && edges[j].b == edges[i].b) j++;
            uint32_t cnt = (uint32_t)(j - i);
            rep.e_cnt++;
            if (cnt == 1) rep.boundary_edges++;
            else if (cnt > 2) rep.non_manifold_edges++;
            i = j;
        }
        free(edges);
    }

    rep.euler_chi = (int32_t)rep.v_cnt - (int32_t)rep.e_cnt + (int32_t)rep.t_cnt;

    /* Signed volume, surface area, COM (assuming units = mm) */
    double vol6 = 0.0, area = 0.0;
    RwVec3 com_num = rw_v3(0, 0, 0);
    for (uint32_t t = 0; t < m->t_cnt; ++t) {
        RwVec3 p0 = m->pos[m->tris[t][0]];
        RwVec3 p1 = m->pos[m->tris[t][1]];
        RwVec3 p2 = m->pos[m->tris[t][2]];
        double dv6 = rw_v3_dot(p0, rw_v3_cross(p1, p2));
        vol6 += dv6;
        RwVec3 tet_c = rw_v3_scale(rw_v3_add(rw_v3_add(p0, p1), p2), 0.25);
        com_num = rw_v3_add(com_num, rw_v3_scale(tet_c, dv6));
        area += 0.5 * rw_v3_len(rw_v3_cross(rw_v3_sub(p1, p0), rw_v3_sub(p2, p0)));
    }
    rep.area_mm2 = area;
    rep.volume_mm3 = fabs(vol6) / 6.0;
    if (fabs(vol6) > 1e-18) {
        rep.com = rw_v3_scale(com_num, 1.0 / vol6);
    }
    /* density_kg_m3 == g/cm3 * 1000 == g/mm3 * 1e6 */
    rep.mass_g = rep.volume_mm3 * (m->density_kg_m3 * 1e-6);

    /* Approximate inertia tensor about COM using tetrahedron decomposition */
    double rho_g_mm3 = m->density_kg_m3 * 1e-6;
    double sign = (vol6 >= 0.0) ? 1.0 : -1.0;
    double Ixx = 0, Iyy = 0, Izz = 0, Ixy = 0, Ixz = 0, Iyz = 0;
    for (uint32_t t = 0; t < m->t_cnt; ++t) {
        RwVec3 a = rw_v3_sub(m->pos[m->tris[t][0]], rep.com);
        RwVec3 b = rw_v3_sub(m->pos[m->tris[t][1]], rep.com);
        RwVec3 c = rw_v3_sub(m->pos[m->tris[t][2]], rep.com);
        double det = sign * rw_v3_dot(a, rw_v3_cross(b, c));
        double xx = (a.x*a.x + b.x*b.x + c.x*c.x + a.x*b.x + b.x*c.x + c.x*a.x);
        double yy = (a.y*a.y + b.y*b.y + c.y*c.y + a.y*b.y + b.y*c.y + c.y*a.y);
        double zz = (a.z*a.z + b.z*b.z + c.z*c.z + a.z*b.z + b.z*c.z + c.z*a.z);
        double xy = (2*a.x*a.y + 2*b.x*b.y + 2*c.x*c.y + a.x*b.y + b.x*a.y + b.x*c.y + c.x*b.y + c.x*a.y + a.x*c.y) * 0.5;
        double xz = (2*a.x*a.z + 2*b.x*b.z + 2*c.x*c.z + a.x*b.z + b.x*a.z + b.x*c.z + c.x*b.z + c.x*a.z + a.x*c.z) * 0.5;
        double yz = (2*a.y*a.z + 2*b.y*b.z + 2*c.y*c.z + a.y*b.z + b.y*a.z + b.y*c.z + c.y*b.z + c.y*a.z + a.y*c.z) * 0.5;
        Ixx += det * (yy + zz);
        Iyy += det * (xx + zz);
        Izz += det * (xx + yy);
        Ixy -= det * xy;
        Ixz -= det * xz;
        Iyz -= det * yz;
    }
    double scale = rho_g_mm3 / 60.0;
    rep.inertia[0] = Ixx * scale; rep.inertia[1] = Ixy * scale; rep.inertia[2] = Ixz * scale;
    rep.inertia[3] = Ixy * scale; rep.inertia[4] = Iyy * scale; rep.inertia[5] = Iyz * scale;
    rep.inertia[6] = Ixz * scale; rep.inertia[7] = Iyz * scale; rep.inertia[8] = Izz * scale;
    return rep;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_TYPES_H */
