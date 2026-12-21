#ifndef RW_RENDER_H
#define RW_RENDER_H

#ifndef __APPLE__
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#endif

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <pthread.h>
#include <unistd.h>

#include "rw_types.h"

/* =========================================================================
 * Constants
 * ========================================================================= */
#define RW_PT_PI            3.14159265358979323846f
#define RW_PT_INV_PI        0.31830988618379067154f
#define RW_PT_TWO_PI        6.28318530717958647692f
#define RW_PT_EPS           1.0e-5f
#define RW_PT_TILE_SIZE     16
#define RW_PT_SAH_BINS      12
#define RW_PT_COS_38_DEG    0.7880107536f /* cos(38 deg) sharp-crease normal guard */
#define RW_PT_MAX_LIGHTS    4
#define RW_PT_BVH_STACK     64

/* =========================================================================
 * Vector & Bounding Box Types
 * ========================================================================= */
typedef struct { float x, y, z; } RwPtF3;
typedef struct { RwPtF3 mn, mx; } RwPtBBox;
typedef struct { RwPtF3 o, d, inv_d; } RwPtRay;

static inline RwPtF3 rw_pt_f3(float x, float y, float z) {
    RwPtF3 r; r.x = x; r.y = y; r.z = z; return r;
}
static inline RwPtF3 rw_pt_add(RwPtF3 a, RwPtF3 b) {
    return rw_pt_f3(a.x + b.x, a.y + b.y, a.z + b.z);
}
static inline RwPtF3 rw_pt_sub(RwPtF3 a, RwPtF3 b) {
    return rw_pt_f3(a.x - b.x, a.y - b.y, a.z - b.z);
}
static inline RwPtF3 rw_pt_mul(RwPtF3 a, RwPtF3 b) {
    return rw_pt_f3(a.x * b.x, a.y * b.y, a.z * b.z);
}
static inline RwPtF3 rw_pt_scale(RwPtF3 a, float s) {
    return rw_pt_f3(a.x * s, a.y * s, a.z * s);
}
static inline RwPtF3 rw_pt_neg(RwPtF3 a) {
    return rw_pt_f3(-a.x, -a.y, -a.z);
}
static inline float rw_pt_dot(RwPtF3 a, RwPtF3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
static inline RwPtF3 rw_pt_cross(RwPtF3 a, RwPtF3 b) {
    return rw_pt_f3(
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    );
}
static inline float rw_pt_len2(RwPtF3 a) {
    return rw_pt_dot(a, a);
}
static inline float rw_pt_len(RwPtF3 a) {
    return sqrtf(rw_pt_len2(a));
}
static inline RwPtF3 rw_pt_norm(RwPtF3 a) {
    float l2 = rw_pt_len2(a);
    if (l2 < 1.0e-18f) return rw_pt_f3(0.0f, 0.0f, 1.0f);
    float inv = 1.0f / sqrtf(l2);
    return rw_pt_scale(a, inv);
}
static inline RwPtF3 rw_pt_lerp3(RwPtF3 a, RwPtF3 b, float t) {
    return rw_pt_f3(a.x + (b.x - a.x) * t,
                    a.y + (b.y - a.y) * t,
                    a.z + (b.z - a.z) * t);
}
static inline float rw_pt_clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}
static inline float rw_pt_maxf(float a, float b) { return a > b ? a : b; }
static inline float rw_pt_minf(float a, float b) { return a < b ? a : b; }
static inline RwPtF3 rw_pt_min3(RwPtF3 a, RwPtF3 b) {
    return rw_pt_f3(rw_pt_minf(a.x, b.x), rw_pt_minf(a.y, b.y), rw_pt_minf(a.z, b.z));
}
static inline RwPtF3 rw_pt_max3(RwPtF3 a, RwPtF3 b) {
    return rw_pt_f3(rw_pt_maxf(a.x, b.x), rw_pt_maxf(a.y, b.y), rw_pt_maxf(a.z, b.z));
}
static inline RwPtF3 rw_pt_clamp3(RwPtF3 a, float lo, float hi) {
    return rw_pt_f3(rw_pt_clampf(a.x, lo, hi),
                    rw_pt_clampf(a.y, lo, hi),
                    rw_pt_clampf(a.z, lo, hi));
}
static inline float rw_pt_luma(RwPtF3 c) {
    return 0.2126f * c.x + 0.7152f * c.y + 0.0722f * c.z;
}
static inline int rw_pt_finite3(RwPtF3 c) {
    return isfinite(c.x) && isfinite(c.y) && isfinite(c.z);
}
static inline float rw_pt_comp(RwPtF3 v, int axis) {
    return axis == 0 ? v.x : (axis == 1 ? v.y : v.z);
}
static inline RwPtF3 rw_pt_reflect(RwPtF3 v, RwPtF3 n) {
    return rw_pt_sub(v, rw_pt_scale(n, 2.0f * rw_pt_dot(v, n)));
}
static inline RwPtF3 rw_pt_safe_inv(RwPtF3 d) {
    float eps = 1.0e-12f;
    float ix = fabsf(d.x) > eps ? (1.0f / d.x) : (d.x >= 0.0f ? 1.0e12f : -1.0e12f);
    float iy = fabsf(d.y) > eps ? (1.0f / d.y) : (d.y >= 0.0f ? 1.0e12f : -1.0e12f);
    float iz = fabsf(d.z) > eps ? (1.0f / d.z) : (d.z >= 0.0f ? 1.0e12f : -1.0e12f);
    return rw_pt_f3(ix, iy, iz);
}
static inline RwPtRay rw_pt_make_ray(RwPtF3 o, RwPtF3 d) {
    RwPtRay r;
    r.o = o;
    r.d = rw_pt_norm(d);
    r.inv_d = rw_pt_safe_inv(r.d);
    return r;
}
static inline RwPtBBox rw_pt_bbox_empty(void) {
    RwPtBBox b;
    b.mn = rw_pt_f3(FLT_MAX, FLT_MAX, FLT_MAX);
    b.mx = rw_pt_f3(-FLT_MAX, -FLT_MAX, -FLT_MAX);
    return b;
}
static inline void rw_pt_bbox_grow(RwPtBBox *b, RwPtF3 p) {
    b->mn = rw_pt_min3(b->mn, p);
    b->mx = rw_pt_max3(b->mx, p);
}
static inline void rw_pt_bbox_grow_box(RwPtBBox *b, RwPtBBox o) {
    b->mn = rw_pt_min3(b->mn, o.mn);
    b->mx = rw_pt_max3(b->mx, o.mx);
}
static inline float rw_pt_bbox_area(RwPtBBox b) {
    RwPtF3 e = rw_pt_sub(b.mx, b.mn);
    if (e.x < 0.0f || e.y < 0.0f || e.z < 0.0f) return 0.0f;
    return 2.0f * (e.x * e.y + e.y * e.z + e.z * e.x);
}
static inline RwPtF3 rw_pt_bbox_center(RwPtBBox b) {
    return rw_pt_scale(rw_pt_add(b.mn, b.mx), 0.5f);
}
static inline RwPtF3 rw_pt_xform_pos(RwMat4 m, RwVec3 p) {
    double x = m.m[0] * p.x + m.m[4] * p.y + m.m[8]  * p.z + m.m[12];
    double y = m.m[1] * p.x + m.m[5] * p.y + m.m[9]  * p.z + m.m[13];
    double z = m.m[2] * p.x + m.m[6] * p.y + m.m[10] * p.z + m.m[14];
    return rw_pt_f3((float)x, (float)y, (float)z);
}
static inline RwPtF3 rw_pt_xform_dir(RwMat4 m, RwVec3 d) {
    double x = m.m[0] * d.x + m.m[4] * d.y + m.m[8]  * d.z;
    double y = m.m[1] * d.x + m.m[5] * d.y + m.m[9]  * d.z;
    double z = m.m[2] * d.x + m.m[6] * d.y + m.m[10] * d.z;
    return rw_pt_norm(rw_pt_f3((float)x, (float)y, (float)z));
}
static inline RwMat4 rw_pt_mat4_identity(void) {
    RwMat4 m;
    memset(&m, 0, sizeof(m));
    m.m[0] = 1.0; m.m[5] = 1.0; m.m[10] = 1.0; m.m[15] = 1.0;
    return m;
}
static inline void rw_pt_onb(RwPtF3 n, RwPtF3 *t, RwPtF3 *b) {
    float s = n.z >= 0.0f ? 1.0f : -1.0f;
    float a = -1.0f / (s + n.z);
    float c = n.x * n.y * a;
    *t = rw_pt_f3(1.0f + s * n.x * n.x * a, s * c, -s * n.x);
    *b = rw_pt_f3(c, s + n.y * n.y * a, -n.y);
}
static inline float rw_pt_srgb_to_lin(float c) {
    c = rw_pt_clampf(c, 0.0f, 1.0f);
    return (c <= 0.04045f) ? (c / 12.92f) : powf((c + 0.055f) / 1.055f, 2.4f);
}
static inline float rw_pt_lin_to_srgb(float c) {
    c = rw_pt_clampf(c, 0.0f, 1.0f);
    return (c <= 0.0031308f) ? (12.92f * c) : (1.055f * powf(c, 1.0f / 2.4f) - 0.055f);
}

/* =========================================================================
 * Deterministic PCG32 RNG
 * ========================================================================= */
typedef struct {
    uint64_t state;
    uint64_t inc;
} RwPtRng;

static inline uint32_t rw_pt_rng_u32(RwPtRng *r) {
    uint64_t oldstate = r->state;
    r->state = oldstate * 6364136223846793005ULL + r->inc;
    uint32_t xorshifted = (uint32_t)(((oldstate >> 18u) ^ oldstate) >> 27u);
    uint32_t rot = (uint32_t)(oldstate >> 59u);
    return (xorshifted >> rot) | (xorshifted << ((0u - rot) & 31u));
}
static inline void rw_pt_rng_seed(RwPtRng *r, uint64_t initstate, uint64_t initseq) {
    r->state = 0ULL;
    r->inc = (initseq << 1u) | 1ULL;
    (void)rw_pt_rng_u32(r);
    r->state += initstate;
    (void)rw_pt_rng_u32(r);
}
static inline float rw_pt_rng_f(RwPtRng *r) {
    return (float)(rw_pt_rng_u32(r) >> 8) * (1.0f / 16777216.0f);
}

/* =========================================================================
 * Procedural 3D Solid Noise & Hash Helpers (UV-Free)
 * ========================================================================= */
static inline uint32_t rw_pt_hash_u32(uint32_t x) {
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}
static inline float rw_pt_hash3(int x, int y, int z) {
    uint32_t h = rw_pt_hash_u32((uint32_t)x * 73856093u ^
                                (uint32_t)y * 19349663u ^
                                (uint32_t)z * 83492791u);
    return (float)(h >> 8) * (1.0f / 16777216.0f);
}
static inline float rw_pt_noise3(RwPtF3 p) {
    int ix = (int)floorf(p.x), iy = (int)floorf(p.y), iz = (int)floorf(p.z);
    float fx = p.x - (float)ix, fy = p.y - (float)iy, fz = p.z - (float)iz;
    fx = fx * fx * (3.0f - 2.0f * fx);
    fy = fy * fy * (3.0f - 2.0f * fy);
    fz = fz * fz * (3.0f - 2.0f * fz);
    float c000 = rw_pt_hash3(ix,     iy,     iz);
    float c100 = rw_pt_hash3(ix + 1, iy,     iz);
    float c010 = rw_pt_hash3(ix,     iy + 1, iz);
    float c110 = rw_pt_hash3(ix + 1, iy + 1, iz);
    float c001 = rw_pt_hash3(ix,     iy,     iz + 1);
    float c101 = rw_pt_hash3(ix + 1, iy,     iz + 1);
    float c011 = rw_pt_hash3(ix,     iy + 1, iz + 1);
    float c111 = rw_pt_hash3(ix + 1, iy + 1, iz + 1);
    float x00 = c000 + (c100 - c000) * fx;
    float x10 = c010 + (c110 - c010) * fx;
    float x01 = c001 + (c101 - c001) * fx;
    float x11 = c011 + (c111 - c011) * fx;
    float y0 = x00 + (x10 - x00) * fy;
    float y1 = x01 + (x11 - x01) * fy;
    return y0 + (y1 - y0) * fz;
}
static inline float rw_pt_fbm3(RwPtF3 p) {
    float v = 0.0f, amp = 0.5f;
    for (int i = 0; i < 3; i++) {
        v += amp * rw_pt_noise3(p);
        p = rw_pt_scale(p, 2.03f);
        amp *= 0.5f;
    }
    return v;
}

/* Turbo colormap (polynomial approximation by Anton Mikhailov) */
static inline RwPtF3 rw_pt_turbo(float t) {
    t = rw_pt_clampf(t, 0.0f, 1.0f);
    const float t2 = t * t, t3 = t2 * t, t4 = t3 * t, t5 = t4 * t;
    float r = 0.13572138f + 4.61539260f*t - 42.66032258f*t2 + 132.13108234f*t3 - 152.94239396f*t4 + 59.28637943f*t5;
    float g = 0.09140261f + 2.19418839f*t +  4.84296658f*t2 -  14.18503333f*t3 +   4.27729857f*t4 +  2.82956604f*t5;
    float b = 0.10667330f + 12.64194608f*t - 60.58204836f*t2 + 110.36276771f*t3 -  89.90310912f*t4 + 27.34824973f*t5;
    return rw_pt_clamp3(rw_pt_f3(r, g, b), 0.0f, 1.0f);
}

/* =========================================================================
 * Engineering Material Presets (12)
 * ========================================================================= */
typedef enum {
    RW_PT_MAT_ANODIZED_AL_DARK = 0,
    RW_PT_MAT_BRUSHED_AL_SILVER,
    RW_PT_MAT_CFRP_TWILL,
    RW_PT_MAT_PA66_GF30_MATTE,
    RW_PT_MAT_SUS301_SPRING,
    RW_PT_MAT_BRASS_GOLD,
    RW_PT_MAT_SUNSHADE_FABRIC,
    RW_PT_MAT_TINTED_GLASS,
    RW_PT_MAT_TI6AL4V_SATIN,
    RW_PT_MAT_COPPER_POLISHED,
    RW_PT_MAT_NEODYMIUM_RED,
    RW_PT_MAT_CAE_CONTOUR,
    RW_PT_MAT_COUNT
} RwPtMatPreset;

typedef struct {
    RwPtF3 base_color;
    float metallic;
    float roughness;
    float clearcoat;
    float clearcoat_rough;
    float sheen;
    RwPtF3 sheen_tint;
    float transmission;
    float ior;
    float bump_strength;
    RwPtF3 n_perturbed;
    RwPtF3 tangent;
    RwPtF3 bitangent;
    int is_fabric;
    int is_glass;
} RwPtBsdfParams;

/* Tri-planar coordinate helper: returns (u, v) on dominant axis plane */
static inline void rw_pt_triplanar_uv(RwPtF3 p, RwPtF3 n, float *u, float *v, RwPtF3 *tu, RwPtF3 *tv) {
    float ax = fabsf(n.x), ay = fabsf(n.y), az = fabsf(n.z);
    if (az >= ax && az >= ay) {
        *u = p.x; *v = p.y;
        *tu = rw_pt_f3(1.0f, 0.0f, 0.0f);
        *tv = rw_pt_f3(0.0f, 1.0f, 0.0f);
    } else if (ay >= ax) {
        *u = p.x; *v = p.z;
        *tu = rw_pt_f3(1.0f, 0.0f, 0.0f);
        *tv = rw_pt_f3(0.0f, 0.0f, 1.0f);
    } else {
        *u = p.y; *v = p.z;
        *tu = rw_pt_f3(0.0f, 1.0f, 0.0f);
        *tv = rw_pt_f3(0.0f, 0.0f, 1.0f);
    }
}

static inline RwPtBsdfParams rw_pt_eval_material(
    RwPtMatPreset preset,
    RwPtF3 pos,
    RwPtF3 n_geom,
    RwPtF3 n_shad,
    RwPtF3 vcol,
    float valpha,
    float mesh_metal,
    float mesh_rough,
    float scene_scale
) {
    RwPtBsdfParams mp;
    memset(&mp, 0, sizeof(mp));
    mp.base_color = vcol;
    mp.metallic = mesh_metal;
    mp.roughness = rw_pt_clampf(mesh_rough, 0.04f, 0.98f);
    mp.clearcoat = 0.0f;
    mp.clearcoat_rough = 0.05f;
    mp.sheen = 0.0f;
    mp.sheen_tint = rw_pt_f3(1.0f, 1.0f, 1.0f);
    mp.transmission = 0.0f;
    mp.ior = 1.5f;
    mp.n_perturbed = n_shad;
    rw_pt_onb(n_shad, &mp.tangent, &mp.bitangent);

    float inv_s = (scene_scale > 20.0f) ? (1.0f / 180.0f) : ((scene_scale > 1.0e-5f) ? (1.0f / scene_scale) : 1.0f);
    RwPtF3 sp = rw_pt_scale(pos, inv_s * 12.0f); /* Normalized world-space coords */
    float u = 0.0f, v = 0.0f;
    RwPtF3 tu = mp.tangent, tv = mp.bitangent;
    rw_pt_triplanar_uv(pos, n_geom, &u, &v, &tu, &tv);
    u *= inv_s; v *= inv_s;

    switch (preset) {
    case RW_PT_MAT_ANODIZED_AL_DARK: {
        float g1 = rw_pt_noise3(rw_pt_scale(sp, 38.0f));
        float g2 = rw_pt_noise3(rw_pt_scale(sp, 95.0f));
        float grain = 0.6f * g1 + 0.4f * g2 - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.085f, 0.092f, 0.105f), 1.0f + 0.14f * grain);
        mp.metallic = 0.88f;
        mp.roughness = rw_pt_clampf(0.28f + 0.08f * grain, 0.18f, 0.42f);
        mp.clearcoat = 0.15f;
        mp.clearcoat_rough = 0.18f;
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad,
            rw_pt_add(rw_pt_scale(tu, grain * 0.03f), rw_pt_scale(tv, (g2 - 0.5f) * 0.03f))));
        break;
    }
    case RW_PT_MAT_BRUSHED_AL_SILVER: {
        float b1 = rw_pt_noise3(rw_pt_f3(u * 260.0f, v * 16.0f, (pos.x + pos.y + pos.z) * inv_s * 3.0f));
        float b2 = rw_pt_noise3(rw_pt_f3(u * 520.0f, v * 28.0f, 1.7f));
        float brush = 0.65f * b1 + 0.35f * b2 - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.80f, 0.82f, 0.85f), 1.0f + 0.08f * brush);
        mp.metallic = 0.96f;
        mp.roughness = rw_pt_clampf(0.20f + 0.09f * fabsf(brush), 0.12f, 0.36f);
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad, rw_pt_scale(tu, brush * 0.06f)));
        break;
    }
    case RW_PT_MAT_CFRP_TWILL: {
        /* 2x2 Twill Carbon Fiber (T700S) with orthogonal tow cells & epoxy clearcoat */
        float freq = 58.0f;
        float fu = u * freq;
        float fv = v * freq;
        int iu = (int)floorf(fu);
        int iv = (int)floorf(fv);
        float lu = fu - (float)iu;
        float lv = fv - (float)iv;
        int cell = (((iu + iv) % 4) + 4) % 4;
        int is_warp = (cell < 2);
        /* Fiber crown profile across tow width and length */
        float arch_u = sinf(lu * RW_PT_PI);
        float arch_v = sinf(lv * RW_PT_PI);
        float strand = is_warp ? sinf(lu * RW_PT_PI * 10.0f) : sinf(lv * RW_PT_PI * 10.0f);
        float crown = is_warp ? (0.4f + 0.6f * arch_u * (0.75f + 0.25f * arch_v))
                              : (0.4f + 0.6f * arch_v * (0.75f + 0.25f * arch_u));
        float base_val = is_warp ? (0.045f + 0.055f * crown) : (0.018f + 0.032f * crown);
        base_val *= (0.90f + 0.10f * strand);
        /* Seam darkening at tow borders */
        float edge = rw_pt_minf(rw_pt_minf(lu, 1.0f - lu), rw_pt_minf(lv, 1.0f - lv));
        if (edge < 0.08f) base_val *= (0.55f + edge * 5.6f);
        mp.base_color = rw_pt_f3(base_val * 0.96f, base_val * 0.98f, base_val * 1.05f);
        mp.metallic = 0.62f;
        mp.roughness = is_warp ? 0.26f : 0.34f;
        /* Glossy epoxy clearcoat (IOR=1.5, coat_rough=0.04) */
        mp.clearcoat = 1.0f;
        mp.clearcoat_rough = 0.04f;
        mp.ior = 1.50f;
        /* Normal perturbation mimicking woven fiber bundle curvature */
        float du = is_warp ? cosf(lu * RW_PT_PI) * 0.26f : cosf(lu * RW_PT_PI) * 0.08f;
        float dv = is_warp ? cosf(lv * RW_PT_PI) * 0.08f : cosf(lv * RW_PT_PI) * 0.26f;
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad,
            rw_pt_add(rw_pt_scale(tu, du), rw_pt_scale(tv, dv))));
        break;
    }
    case RW_PT_MAT_PA66_GF30_MATTE: {
        /* VDI-24 EDM mold micro-bump texture */
        float m1 = rw_pt_noise3(rw_pt_scale(sp, 55.0f));
        float m2 = rw_pt_noise3(rw_pt_scale(sp, 130.0f));
        float edm = 0.55f * m1 + 0.45f * m2 - 0.5f;
        float l = rw_pt_luma(vcol);
        RwPtF3 base = (l > 0.05f && l < 0.85f) ? vcol : rw_pt_f3(0.055f, 0.058f, 0.064f);
        mp.base_color = rw_pt_scale(base, 1.0f + 0.12f * edm);
        mp.metallic = 0.04f;
        mp.roughness = rw_pt_clampf(0.58f + 0.14f * edm, 0.42f, 0.78f);
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad,
            rw_pt_add(rw_pt_scale(tu, edm * 0.09f), rw_pt_scale(tv, (m2 - 0.5f) * 0.09f))));
        break;
    }
    case RW_PT_MAT_SUS301_SPRING: {
        float s = rw_pt_noise3(rw_pt_f3(u * 210.0f, v * 22.0f, 3.1f)) - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.76f, 0.74f, 0.71f), 1.0f + 0.06f * s);
        mp.metallic = 0.98f;
        mp.roughness = rw_pt_clampf(0.22f + 0.08f * fabsf(s), 0.14f, 0.34f);
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad, rw_pt_scale(tu, s * 0.05f)));
        break;
    }
    case RW_PT_MAT_BRASS_GOLD: {
        float g = rw_pt_noise3(rw_pt_f3(u * 180.0f, v * 26.0f, 5.4f)) - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.92f, 0.71f, 0.32f), 1.0f + 0.06f * g);
        mp.metallic = 0.98f;
        mp.roughness = rw_pt_clampf(0.18f + 0.06f * fabsf(g), 0.10f, 0.28f);
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad, rw_pt_scale(tu, g * 0.04f)));
        break;
    }
    case RW_PT_MAT_SUNSHADE_FABRIC: {
        /* Woven thermal-insulated textile + Charlie grazing-angle sheen */
        float wfreq = 115.0f;
        float fu = u * wfreq, fv = v * wfreq;
        float warp = 0.5f + 0.5f * sinf(fu * RW_PT_TWO_PI);
        float weft = 0.5f + 0.5f * sinf(fv * RW_PT_TWO_PI);
        int checker = (((int)floorf(fu) + (int)floorf(fv)) & 1);
        float weave = checker ? (0.35f + 0.65f * warp) : (0.35f + 0.65f * weft);
        float fiber = rw_pt_noise3(rw_pt_scale(sp, 64.0f)) * 0.14f - 0.07f;
        RwPtF3 warm_tint = rw_pt_f3(0.32f, 0.30f, 0.27f);
        mp.base_color = rw_pt_scale(warm_tint, 0.72f + 0.45f * weave + fiber);
        mp.metallic = 0.0f;
        mp.roughness = 0.78f;
        mp.sheen = 0.85f;
        mp.sheen_tint = rw_pt_f3(0.95f, 0.88f, 0.78f);
        mp.is_fabric = 1;
        float bu = checker ? cosf(fu * RW_PT_TWO_PI) * 0.20f : 0.0f;
        float bv = checker ? 0.0f : cosf(fv * RW_PT_TWO_PI) * 0.20f;
        mp.n_perturbed = rw_pt_norm(rw_pt_add(n_shad,
            rw_pt_add(rw_pt_scale(tu, bu), rw_pt_scale(tv, bv))));
        break;
    }
    case RW_PT_MAT_TINTED_GLASS: {
        mp.base_color = rw_pt_f3(0.36f, 0.46f, 0.48f);
        mp.metallic = 0.0f;
        mp.roughness = 0.03f;
        mp.transmission = 0.90f;
        mp.ior = 1.52f;
        mp.is_glass = 1;
        break;
    }
    case RW_PT_MAT_TI6AL4V_SATIN: {
        float g = rw_pt_fbm3(rw_pt_scale(sp, 42.0f)) - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.58f, 0.56f, 0.53f), 1.0f + 0.07f * g);
        mp.metallic = 0.94f;
        mp.roughness = rw_pt_clampf(0.30f + 0.06f * g, 0.20f, 0.42f);
        break;
    }
    case RW_PT_MAT_COPPER_POLISHED: {
        float g = rw_pt_noise3(rw_pt_scale(sp, 48.0f)) - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.95f, 0.62f, 0.50f), 1.0f + 0.05f * g);
        mp.metallic = 0.99f;
        mp.roughness = rw_pt_clampf(0.14f + 0.05f * fabsf(g), 0.08f, 0.24f);
        break;
    }
    case RW_PT_MAT_NEODYMIUM_RED: {
        float g = rw_pt_noise3(rw_pt_scale(sp, 60.0f)) - 0.5f;
        mp.base_color = rw_pt_scale(rw_pt_f3(0.76f, 0.09f, 0.08f), 1.0f + 0.08f * g);
        mp.metallic = 0.72f;
        mp.roughness = 0.22f;
        mp.clearcoat = 0.85f;
        mp.clearcoat_rough = 0.06f;
        break;
    }
    case RW_PT_MAT_CAE_CONTOUR: {
        /* Map vertex scalar field (alpha in [0,1] if used, else vertex color luminance) via Turbo */
        float scalar = (valpha >= 0.0f && valpha <= 0.999f) ? valpha : rw_pt_clampf(rw_pt_luma(vcol), 0.0f, 1.0f);
        RwPtF3 c = rw_pt_turbo(scalar);
        /* Crisp iso-contour bands (10 levels) */
        float iso = scalar * 10.0f;
        float frac = iso - floorf(iso);
        float line = rw_pt_minf(frac, 1.0f - frac);
        if (line < 0.045f) {
            c = rw_pt_scale(c, 0.28f);
        }
        mp.base_color = c;
        mp.metallic = 0.25f;
        mp.roughness = 0.28f;
        mp.clearcoat = 0.70f;
        mp.clearcoat_rough = 0.08f;
        break;
    }
    default:
break;
}rw_pt_onb(mp.n_perturbed, &mp.tangent, &mp.bitangent);
return mp;
}
/* =========================================================================
 * Scene, Triangle, BVH & Studio Softbox Structures
 * ========================================================================= */
typedef struct  {
    RwPtF3 p0, p1, p2;
    RwPtF3 n0, n1, n2;
    RwPtF3 ng;
    RwPtF3 c0, c1, c2;
    float a0, a1, a2;
    float metallic, roughness;
    uint32_t mat_id;
}RwPtTri;
typedef struct  {
    RwPtBBox box;
    uint32_t left_or_first;
    uint32_t right_child;
    uint32_t count;
}RwPtBvhNode;
typedef struct  {
    RwPtF3 center;
    RwPtF3 normal;
    RwPtF3 u_axis;
    RwPtF3 v_axis;
    float half_u;
    float half_v;
    float area;
    RwPtF3 radiance;
}RwPtSoftbox;
typedef struct  {
    RwPtTri *tris;
    uint32_t tri_cnt, tri_cap;
    uint32_t *tri_idx;
    RwPtBvhNode *nodes;
    uint32_t node_cnt, node_cap;
    RwPtBBox bounds;
    float scale;
    int has_floor;
    float floor_z;
    RwPtF3 floor_color;
    float floor_roughness;
    RwPtSoftbox lights[RW_PT_MAX_LIGHTS];
    int light_cnt;
    float env_exposure;
}RwPtScene;
static inline void rw_pt_scene_init(RwPtScene *sc)  {
    memset(sc, 0, sizeof(*sc));
    sc->bounds = rw_pt_bbox_empty();
    sc->scale = 1.0f;
    sc->has_floor = 1;
    sc->floor_z = 0.0f;
    sc->floor_color = rw_pt_f3(0.14f, 0.15f, 0.17f);
    sc->floor_roughness = 0.42f;
    sc->env_exposure = 1.0f;
}static inline void rw_pt_scene_free(RwPtScene *sc) {free(sc->tris);
free(sc->tri_idx);
free(sc->nodes);
memset(sc, 0, sizeof(*sc));
}static inline void rw_pt_scene_reserve_tris(RwPtScene *sc, uint32_t add) {uint32_t need = sc->tri_cnt + add;
if (need <= sc->tri_cap) return;
uint32_t ncap = sc->tri_cap ? sc->tri_cap * 2u : 1024u;
while (ncap < need) ncap *= 2u;
RwPtTri *nt = (RwPtTri *)realloc(sc->tris, (size_t)ncap * sizeof(RwPtTri));
if (!nt) return;
sc->tris = nt;
sc->tri_cap = ncap;
}static inline RwPtMatPreset rw_pt_infer_preset(float r, float g, float b, float a, double metallic, double roughness) { (void)roughness;
if (a < 0.85f && a > 0.05f) return RW_PT_MAT_TINTED_GLASS;
float mx = rw_pt_maxf(r, rw_pt_maxf(g, b));
float mn = rw_pt_minf(r, rw_pt_minf(g, b));
float sat = (mx > 1.0e-4f) ? (mx - mn) / mx : 0.0f;
if (metallic > 0.70)  {
    if (r > 0.65f && g > 0.45f && b < 0.45f) return RW_PT_MAT_BRASS_GOLD;
    if (r > 0.70f && g > 0.35f && b > 0.25f && r > g * 1.25f) return RW_PT_MAT_COPPER_POLISHED;
    if (mx < 0.22f) return RW_PT_MAT_ANODIZED_AL_DARK;
    if (mx > 0.62f && sat < 0.12f) return RW_PT_MAT_BRUSHED_AL_SILVER;
    return RW_PT_MAT_TI6AL4V_SATIN;
}if (r > 0.55f && g < 0.25f && b < 0.25f) return RW_PT_MAT_NEODYMIUM_RED;
if (mx < 0.12f) return RW_PT_MAT_CFRP_TWILL;
if (sat < 0.15f && mx >= 0.12f && mx < 0.48f) return RW_PT_MAT_PA66_GF30_MATTE;
return RW_PT_MAT_PA66_GF30_MATTE;
}static inline void rw_pt_scene_add_part_internal( RwPtScene *sc, const RwMesh *m, RwMat4 tf, int use_auto_preset, RwPtMatPreset explicit_preset ) {if (!m || m->t_cnt == 0 || !m->pos || !m->tris) return;
rw_pt_scene_reserve_tris(sc, m->t_cnt);
for (uint32_t i = 0; i < m->t_cnt; i++)  {
    uint32_t i0 = m->tris[i][0], i1 = m->tris[i][1], i2 = m->tris[i][2];
    if (i0 >= m->v_cnt || i1 >= m->v_cnt || i2 >= m->v_cnt) continue;
    RwPtTri t;
    t.p0 = rw_pt_xform_pos(tf, m->pos[i0]);
    t.p1 = rw_pt_xform_pos(tf, m->pos[i1]);
    t.p2 = rw_pt_xform_pos(tf, m->pos[i2]);
    RwPtF3 e1 = rw_pt_sub(t.p1, t.p0);
    RwPtF3 e2 = rw_pt_sub(t.p2, t.p0);
    RwPtF3 cr = rw_pt_cross(e1, e2);
    if (rw_pt_len2(cr) < 1.0e-18f) continue;
    t.ng = rw_pt_norm(cr);
    if (m->norm)  {
        t.n0 = rw_pt_xform_dir(tf, m->norm[i0]);
        t.n1 = rw_pt_xform_dir(tf, m->norm[i1]);
        t.n2 = rw_pt_xform_dir(tf, m->norm[i2]);
        if (fabsf(rw_pt_dot(t.n0, t.ng)) < RW_PT_COS_38_DEG) t.n0 = t.ng;
        if (fabsf(rw_pt_dot(t.n1, t.ng)) < RW_PT_COS_38_DEG) t.n1 = t.ng;
        if (fabsf(rw_pt_dot(t.n2, t.ng)) < RW_PT_COS_38_DEG) t.n2 = t.ng;
        if (rw_pt_dot(t.n0, t.ng) < 0.0f) t.n0 = rw_pt_neg(t.n0);
        if (rw_pt_dot(t.n1, t.ng) < 0.0f) t.n1 = rw_pt_neg(t.n1);
        if (rw_pt_dot(t.n2, t.ng) < 0.0f) t.n2 = rw_pt_neg(t.n2);
    } else  {
        t.n0 = t.n1 = t.n2 = t.ng;
    }if (m->rgba4) {float r0 = m->rgba4[i0 * 4 + 0], g0 = m->rgba4[i0 * 4 + 1], b0 = m->rgba4[i0 * 4 + 2], a0 = m->rgba4[i0 * 4 + 3];
    float r1 = m->rgba4[i1 * 4 + 0], g1 = m->rgba4[i1 * 4 + 1], b1 = m->rgba4[i1 * 4 + 2], a1 = m->rgba4[i1 * 4 + 3];
    float r2 = m->rgba4[i2 * 4 + 0], g2 = m->rgba4[i2 * 4 + 1], b2 = m->rgba4[i2 * 4 + 2], a2 = m->rgba4[i2 * 4 + 3];
    t.c0 = rw_pt_f3(rw_pt_srgb_to_lin(r0), rw_pt_srgb_to_lin(g0), rw_pt_srgb_to_lin(b0));
    t.c1 = rw_pt_f3(rw_pt_srgb_to_lin(r1), rw_pt_srgb_to_lin(g1), rw_pt_srgb_to_lin(b1));
    t.c2 = rw_pt_f3(rw_pt_srgb_to_lin(r2), rw_pt_srgb_to_lin(g2), rw_pt_srgb_to_lin(b2));
    t.a0 = a0;
    t.a1 = a1;
    t.a2 = a2;
    if (use_auto_preset)  {
        t.mat_id = (uint32_t)rw_pt_infer_preset( (r0 + r1 + r2) * (1.0f / 3.0f), (g0 + g1 + g2) * (1.0f / 3.0f), (b0 + b1 + b2) * (1.0f / 3.0f), (a0 + a1 + a2) * (1.0f / 3.0f), m->metallic, m->roughness);
    } else  {
        t.mat_id = (uint32_t)explicit_preset;
    }
} else  {
    t.c0 = t.c1 = t.c2 = rw_pt_f3(0.65f, 0.65f, 0.68f);
    t.a0 = t.a1 = t.a2 = 1.0f;
    t.mat_id = use_auto_preset ? (uint32_t)RW_PT_MAT_BRUSHED_AL_SILVER : (uint32_t)explicit_preset;
}t.metallic = (float)rw_pt_clampf((float)m->metallic, 0.0f, 1.0f);
t.roughness = (float)rw_pt_clampf((float)m->roughness, 0.04f, 0.98f);
rw_pt_bbox_grow(&sc->bounds, t.p0);
rw_pt_bbox_grow(&sc->bounds, t.p1);
rw_pt_bbox_grow(&sc->bounds, t.p2);
sc->tris[sc->tri_cnt++] = t;
}
}static inline void rw_pt_scene_add_part(RwPtScene *sc, const RwMesh *m, RwMat4 tf, RwPtMatPreset preset) {rw_pt_scene_add_part_internal(sc, m, tf, 0, preset);
}static inline void rw_pt_scene_add_rwmesh_auto(RwPtScene *sc, const RwMesh *m, RwMat4 tf) {rw_pt_scene_add_part_internal(sc, m, tf, 1, RW_PT_MAT_ANODIZED_AL_DARK);
}static inline void rw_pt_make_softbox(RwPtSoftbox *sb, RwPtF3 pos, RwPtF3 target, float hw, float hv, RwPtF3 rad) { sb->center = pos;
sb->normal = rw_pt_norm(rw_pt_sub(target, pos));
RwPtF3 up = (fabsf(sb->normal.z) < 0.92f) ? rw_pt_f3(0.0f, 0.0f, 1.0f) : rw_pt_f3(0.0f, 1.0f, 0.0f);
sb->u_axis = rw_pt_norm(rw_pt_cross(sb->normal, up));
sb->v_axis = rw_pt_cross(sb->u_axis, sb->normal);
sb->half_u = hw;
sb->half_v = hv;
sb->area = 4.0f * hw * hv;
sb->radiance = rad;
}static inline void rw_pt_scene_setup_studio(RwPtScene *sc) { RwPtF3 center = rw_pt_bbox_center(sc->bounds);
RwPtF3 ext = rw_pt_sub(sc->bounds.mx, sc->bounds.mn);
float diag = rw_pt_len(ext);
if (diag < 1.0e-4f) diag = 1.0f;
sc->scale = diag;
sc->floor_z = sc->bounds.mn.z;
float d = diag * 1.95f;
rw_pt_make_softbox(&sc->lights[0], rw_pt_add(center, rw_pt_f3(d * 0.85f, -d * 0.72f, d * 0.78f)), center, d * 0.38f, d * 0.24f, rw_pt_f3(7.2f, 6.4f, 5.2f));
rw_pt_make_softbox(&sc->lights[1], rw_pt_add(center, rw_pt_f3(-d * 0.92f, d * 0.68f, d * 0.52f)), center, d * 0.44f, d * 0.20f, rw_pt_f3(3.8f, 5.0f, 7.2f));
rw_pt_make_softbox(&sc->lights[2], rw_pt_add(center, rw_pt_f3(0.0f, 0.0f, d * 1.15f)), center, d * 0.52f, d * 0.52f, rw_pt_f3(1.8f, 1.9f, 2.1f));
rw_pt_make_softbox(&sc->lights[3], rw_pt_add(center, rw_pt_f3(-d * 0.95f, -d * 0.55f, d * 0.22f)), center, d * 0.36f, d * 0.26f, rw_pt_f3(0.85f, 0.92f, 1.08f));
sc->light_cnt = 4;
}static inline RwPtBBox rw_pt_tri_bbox(const RwPtTri *t) { RwPtBBox b;
b.mn = rw_pt_min3(t->p0, rw_pt_min3(t->p1, t->p2));
b.mx = rw_pt_max3(t->p0, rw_pt_max3(t->p1, t->p2));
return b;
}static inline RwPtF3 rw_pt_tri_centroid(const RwPtTri *t) { return rw_pt_scale(rw_pt_add(t->p0, rw_pt_add(t->p1, t->p2)), 1.0f / 3.0f);
}static inline uint32_t rw_pt_bvh_build_node(RwPtScene *sc, uint32_t first, uint32_t count) { uint32_t node_id = sc->node_cnt++;
RwPtBvhNode *node = &sc->nodes[node_id];
RwPtBBox box = rw_pt_bbox_empty();
RwPtBBox cbox = rw_pt_bbox_empty();
for (uint32_t i = 0; i < count; i++)  {
    const RwPtTri *t = &sc->tris[sc->tri_idx[first + i]];
    rw_pt_bbox_grow_box(&box, rw_pt_tri_bbox(t));
    rw_pt_bbox_grow(&cbox, rw_pt_tri_centroid(t));
}node->box = box;
node->left_or_first = first;
node->count = count;
if (count <= 4) return node_id;
float best_cost = (float)count;
int best_axis = -1;
int best_split = -1;
float parent_area = rw_pt_bbox_area(box);
if (parent_area < 1.0e-12f) return node_id;
for (int axis = 0; axis < 3; axis++)  {
    float cmin = rw_pt_comp(cbox.mn, axis);
    float cmax = rw_pt_comp(cbox.mx, axis);
    float ext = cmax - cmin;
    if (ext < 1.0e-7f) continue;
    RwPtBBox bin_box[RW_PT_SAH_BINS];
    uint32_t bin_cnt[RW_PT_SAH_BINS];
    for (int b = 0; b < RW_PT_SAH_BINS; b++)  {
        bin_box[b] = rw_pt_bbox_empty();
        bin_cnt[b] = 0;
    }float inv_ext = (float)RW_PT_SAH_BINS / ext;
    for (uint32_t i = 0; i < count; i++)  {
        const RwPtTri *t = &sc->tris[sc->tri_idx[first + i]];
        int b = (int)((rw_pt_comp(rw_pt_tri_centroid(t), axis) - cmin) * inv_ext);
        if (b < 0) b = 0;
        if (b >= RW_PT_SAH_BINS) b = RW_PT_SAH_BINS - 1;
        bin_cnt[b]++;
        rw_pt_bbox_grow_box(&bin_box[b], rw_pt_tri_bbox(t));
    }float left_area[RW_PT_SAH_BINS - 1], right_area[RW_PT_SAH_BINS - 1];
    uint32_t left_cnt[RW_PT_SAH_BINS - 1], right_cnt[RW_PT_SAH_BINS - 1];
    RwPtBBox lb = rw_pt_bbox_empty(), rb = rw_pt_bbox_empty();
    uint32_t ls = 0, rs = 0;
    for (int i = 0; i < RW_PT_SAH_BINS - 1; i++)  {
        ls += bin_cnt[i];
        left_cnt[i] = ls;
        rw_pt_bbox_grow_box(&lb, bin_box[i]);
        left_area[i] = rw_pt_bbox_area(lb);
        int ri = RW_PT_SAH_BINS - 1 - i;
        rs += bin_cnt[ri];
        right_cnt[ri - 1] = rs;
        rw_pt_bbox_grow_box(&rb, bin_box[ri]);
        right_area[ri - 1] = rw_pt_bbox_area(rb);
    }for (int i = 0;
    i < RW_PT_SAH_BINS - 1;
    i++)  {
        if (left_cnt[i] == 0 || right_cnt[i] == 0) continue;
        float cost = 0.5f + (left_area[i] * (float)left_cnt[i] + right_area[i] * (float)right_cnt[i]) / parent_area;
        if (cost < best_cost)  {
            best_cost = cost;
            best_axis = axis;
            best_split = i + 1;
        }
    }
}if (best_axis < 0) return node_id;
float cmin = rw_pt_comp(cbox.mn, best_axis);
float cmax = rw_pt_comp(cbox.mx, best_axis);
float inv_ext = (float)RW_PT_SAH_BINS / (cmax - cmin);
uint32_t i = first;
uint32_t j = first + count - 1;
while (i <= j)  {
    const RwPtTri *t = &sc->tris[sc->tri_idx[i]];
    int b = (int)((rw_pt_comp(rw_pt_tri_centroid(t), best_axis) - cmin) * inv_ext);
    if (b < 0) b = 0;
    if (b >= RW_PT_SAH_BINS) b = RW_PT_SAH_BINS - 1;
    if (b < best_split)  {
        i++;
    } else  {
        uint32_t tmp = sc->tri_idx[i];
        sc->tri_idx[i] = sc->tri_idx[j];
        sc->tri_idx[j] = tmp;
        if (j == 0) break;
        j--;
    }
}uint32_t left_count = i - first;
if (left_count == 0 || left_count == count)  {
    left_count = count / 2;
}uint32_t left_child = rw_pt_bvh_build_node(sc, first, left_count);
uint32_t right_child = rw_pt_bvh_build_node(sc, first + left_count, count - left_count);
sc->nodes[node_id].left_or_first = left_child;
sc->nodes[node_id].right_child = right_child;
sc->nodes[node_id].count = 0;
return node_id;
}static inline void rw_pt_scene_build_bvh(RwPtScene *sc) {if (sc->tri_cnt == 0) return;
free(sc->tri_idx);
free(sc->nodes);
sc->tri_idx = (uint32_t *)malloc((size_t)sc->tri_cnt * sizeof(uint32_t));
sc->node_cap = sc->tri_cnt * 2u + 4u;
sc->nodes = (RwPtBvhNode *)malloc((size_t)sc->node_cap * sizeof(RwPtBvhNode));
sc->node_cnt = 0;
for (uint32_t i = 0; i < sc->tri_cnt; i++) sc->tri_idx[i] = i;
(void)rw_pt_bvh_build_node(sc, 0, sc->tri_cnt);
rw_pt_scene_setup_studio(sc);
}typedef enum { RW_PT_VIEW_HERO_ISO = 0, RW_PT_VIEW_FRONT_34, RW_PT_VIEW_TOP_DOWN, RW_PT_VIEW_MACRO} RwPtCamView;
typedef struct  {
    RwPtF3 pos, target, up;
    float fov_deg;
    float aperture;
    float focus_dist;
    RwPtF3 right, cam_up, forward;
    float half_w, half_h;
}RwPtCamera;
static inline void rw_pt_camera_update(RwPtCamera *cam, int width, int height)  {
    float aspect = (height > 0) ? ((float)width / (float)height) : 1.6f;
    cam->forward = rw_pt_norm(rw_pt_sub(cam->target, cam->pos));
    RwPtF3 up = rw_pt_norm(cam->up);
    if (fabsf(rw_pt_dot(cam->forward, up)) > 0.99f) up = rw_pt_f3(0.0f, 1.0f, 0.0f);
    cam->right = rw_pt_norm(rw_pt_cross(cam->forward, up));
    cam->cam_up = rw_pt_cross(cam->right, cam->forward);
    float theta = cam->fov_deg * (RW_PT_PI / 180.0f);
    cam->half_h = tanf(theta * 0.5f);
    cam->half_w = cam->half_h * aspect;
    if (cam->focus_dist <= 0.0f) cam->focus_dist = rw_pt_len(rw_pt_sub(cam->target, cam->pos));
}static inline RwPtCamera rw_pt_camera_auto_frame( const RwPtScene *sc, int width, int height, RwPtCamView view, float fov_deg, float aperture ) { RwPtCamera cam;
memset(&cam, 0, sizeof(cam));
RwPtF3 c = rw_pt_bbox_center(sc->bounds);
RwPtF3 ext = rw_pt_sub(sc->bounds.mx, sc->bounds.mn);
float radius = rw_pt_len(ext) * 0.5f;
if (radius < 1.0e-4f) radius = 0.5f;
float fov = (fov_deg > 5.0f && fov_deg < 120.0f) ? fov_deg : 36.0f;
float dist = (radius / sinf(fov * 0.5f * (RW_PT_PI / 180.0f))) * 0.96f;
RwPtF3 dir;
switch (view)  {
    case RW_PT_VIEW_FRONT_34: dir = rw_pt_norm(rw_pt_f3(0.62f, -0.78f, 0.34f));
    break;
    case RW_PT_VIEW_TOP_DOWN: dir = rw_pt_norm(rw_pt_f3(0.02f, -0.14f, 0.99f));
    dist *= 1.12f;
    break;
    case RW_PT_VIEW_MACRO: dir = rw_pt_norm(rw_pt_f3(0.68f, -0.64f, 0.36f));
    dist *= 0.62f;
    break;
    case RW_PT_VIEW_HERO_ISO: default: dir = rw_pt_norm(rw_pt_f3(0.68f, -0.74f, 0.44f));
    break;
}cam.target = rw_pt_add(c, rw_pt_f3(0.0f, 0.0f, -ext.z * 0.04f));
cam.pos = rw_pt_add(cam.target, rw_pt_scale(dir, dist));
cam.up = rw_pt_f3(0.0f, 0.0f, 1.0f);
cam.fov_deg = fov;
cam.aperture = aperture;
cam.focus_dist = dist;
rw_pt_camera_update(&cam, width, height);
return cam;
}typedef struct { float t;
float u, v;
RwPtF3 pos;
RwPtF3 ng;
RwPtF3 ns;
RwPtF3 color;
float alpha;
float metallic, roughness;
uint32_t mat_id;
int is_floor;
int front_face;
}RwPtHit;
static inline int rw_pt_intersect_aabb(const RwPtRay *r, RwPtBBox b, float t_max, float *t_near_out)  {
    float tx0 = (b.mn.x - r->o.x) * r->inv_d.x;
    float tx1 = (b.mx.x - r->o.x) * r->inv_d.x;
    float tmin = rw_pt_minf(tx0, tx1);
    float tmax = rw_pt_maxf(tx0, tx1);
    float ty0 = (b.mn.y - r->o.y) * r->inv_d.y;
    float ty1 = (b.mx.y - r->o.y) * r->inv_d.y;
    tmin = rw_pt_maxf(tmin, rw_pt_minf(ty0, ty1));
    tmax = rw_pt_minf(tmax, rw_pt_maxf(ty0, ty1));
    float tz0 = (b.mn.z - r->o.z) * r->inv_d.z;
    float tz1 = (b.mx.z - r->o.z) * r->inv_d.z;
    tmin = rw_pt_maxf(tmin, rw_pt_minf(tz0, tz1));
    tmax = rw_pt_minf(tmax, rw_pt_maxf(tz0, tz1));
    if (tmax >= rw_pt_maxf(tmin, 0.0f) && tmin < t_max)  {
        *t_near_out = tmin;
        return 1;
    }return 0;
}static inline int rw_pt_intersect_tri(const RwPtRay *r, const RwPtTri *tri, float t_min, float t_max, float *t_out, float *u_out, float *v_out) {RwPtF3 e1 = rw_pt_sub(tri->p1, tri->p0);
RwPtF3 e2 = rw_pt_sub(tri->p2, tri->p0);
RwPtF3 h = rw_pt_cross(r->d, e2);
float a = rw_pt_dot(e1, h);
if (fabsf(a) < 1.0e-9f) return 0;
float f = 1.0f / a;
RwPtF3 s = rw_pt_sub(r->o, tri->p0);
float u = f * rw_pt_dot(s, h);
if (u < 0.0f || u > 1.0f) return 0;
RwPtF3 q = rw_pt_cross(s, e1);
float v = f * rw_pt_dot(r->d, q);
if (v < 0.0f || u + v > 1.0f) return 0;
float t = f * rw_pt_dot(e2, q);
if (t > t_min && t < t_max)  {
    *t_out = t;
    *u_out = u;
    *v_out = v;
    return 1;
}return 0;
}static inline int rw_pt_intersect_scene( const RwPtScene *sc, const RwPtRay *r, float t_min, float t_max, RwPtHit *hit, uint64_t *rays_acc ) {if (rays_acc) (*rays_acc)++;
int found = 0;
float best_t = t_max;
uint32_t best_tri = 0;
float best_u = 0.0f, best_v = 0.0f;
if (sc->node_cnt > 0)  {
    uint32_t stack[RW_PT_BVH_STACK];
    int sp = 0;
    float tn_root = 0.0f;
    if (rw_pt_intersect_aabb(r, sc->nodes[0].box, best_t, &tn_root))  {
        stack[sp++] = 0;
    }while (sp > 0) {uint32_t nid = stack[--sp];
    const RwPtBvhNode *n = &sc->nodes[nid];
    if (n->count > 0)  {
        for (uint32_t i = 0; i < n->count; i++)  {
            uint32_t tid = sc->tri_idx[n->left_or_first + i];
            float t, u, v;
            if (rw_pt_intersect_tri(r, &sc->tris[tid], t_min, best_t, &t, &u, &v))  {
                best_t = t;
                best_u = u;
                best_v = v;
                best_tri = tid;
                found = 1;
            }
        }
    } else  {
        uint32_t l = n->left_or_first;
        uint32_t ri = n->right_child;
        float tl = 0.0f, tr = 0.0f;
        int hl = rw_pt_intersect_aabb(r, sc->nodes[l].box, best_t, &tl);
        int hr = rw_pt_intersect_aabb(r, sc->nodes[ri].box, best_t, &tr);
        if (hl && hr)  {
            if (sp + 2 <= RW_PT_BVH_STACK)  {
                if (tl < tr)  {
                    stack[sp++] = ri;
                    stack[sp++] = l;
                } else          {
                    stack[sp++] = l;
                    stack[sp++] = ri;
                }
            }
        } else if (hl)  {
            if (sp + 1 <= RW_PT_BVH_STACK) stack[sp++] = l;
        } else if (hr)  {
            if (sp + 1 <= RW_PT_BVH_STACK) stack[sp++] = ri;
        }
    }
}
}int hit_floor = 0;
if (sc->has_floor && fabsf(r->d.z) > 1.0e-6f)  {
    float tf = (sc->floor_z - r->o.z) / r->d.z;
    if (tf > t_min && tf < best_t)  {
        RwPtF3 fp = rw_pt_add(r->o, rw_pt_scale(r->d, tf));
        RwPtF3 fc = rw_pt_bbox_center(sc->bounds);
        float dx = fp.x - fc.x, dy = fp.y - fc.y;
        float max_r = sc->scale * 12.0f;
        if (dx * dx + dy * dy < max_r * max_r)  {
            best_t = tf;
            found = 1;
            hit_floor = 1;
        }
    }
}if (!found) return 0;
hit->t = best_t;
hit->pos = rw_pt_add(r->o, rw_pt_scale(r->d, best_t));
hit->is_floor = hit_floor;
if (hit_floor)  {
    hit->ng = rw_pt_f3(0.0f, 0.0f, 1.0f);
    hit->ns = hit->ng;
    hit->front_face = (r->d.z < 0.0f);
    if (!hit->front_face)  {
        hit->ng = rw_pt_neg(hit->ng);
        hit->ns = hit->ng;
    }RwPtF3 fc = rw_pt_bbox_center(sc->bounds);
    float dist = sqrtf((hit->pos.x - fc.x) * (hit->pos.x - fc.x) + (hit->pos.y - fc.y) * (hit->pos.y - fc.y));
    float norm_d = rw_pt_clampf(dist / (sc->scale * 3.8f), 0.0f, 1.0f);
    float vig = 1.0f - 0.58f * norm_d * norm_d;
    hit->color = rw_pt_scale(sc->floor_color, vig);
    hit->alpha = 1.0f;
    hit->metallic = 0.0f;
    hit->roughness = sc->floor_roughness;
    hit->mat_id = (uint32_t)RW_PT_MAT_PA66_GF30_MATTE;
} else  {
    const RwPtTri *t = &sc->tris[best_tri];
    float w = 1.0f - best_u - best_v;
    hit->u = best_u;
    hit->v = best_v;
    hit->ng = t->ng;
    hit->front_face = (rw_pt_dot(r->d, t->ng) < 0.0f);
    RwPtF3 ns = rw_pt_norm(rw_pt_add(rw_pt_scale(t->n0, w), rw_pt_add(rw_pt_scale(t->n1, best_u), rw_pt_scale(t->n2, best_v))));
    if (!hit->front_face)  {
        hit->ng = rw_pt_neg(hit->ng);
        ns = rw_pt_neg(ns);
    }hit->ns = ns;
    hit->color = rw_pt_add(rw_pt_scale(t->c0, w), rw_pt_add(rw_pt_scale(t->c1, best_u), rw_pt_scale(t->c2, best_v)));
    hit->alpha = t->a0 * w + t->a1 * best_u + t->a2 * best_v;
    hit->metallic = t->metallic;
    hit->roughness = t->roughness;
    hit->mat_id = t->mat_id;
}return 1;
}static inline int rw_pt_occluded(const RwPtScene *sc, const RwPtRay *r, float t_min, float t_max, uint64_t *rays_acc) { if (rays_acc) (*rays_acc)++;
if (sc->node_cnt > 0)  {
    uint32_t stack[RW_PT_BVH_STACK];
    int sp = 0;
    float tn = 0.0f;
    if (rw_pt_intersect_aabb(r, sc->nodes[0].box, t_max, &tn)) stack[sp++] = 0;
    while (sp > 0)  {
        uint32_t nid = stack[--sp];
        const RwPtBvhNode *n = &sc->nodes[nid];
        if (n->count > 0)  {
            for (uint32_t i = 0; i < n->count; i++)  {
                uint32_t tid = sc->tri_idx[n->left_or_first + i];
                if (sc->tris[tid].mat_id == (uint32_t)RW_PT_MAT_TINTED_GLASS) continue;
                float t, u, v;
                if (rw_pt_intersect_tri(r, &sc->tris[tid], t_min, t_max, &t, &u, &v)) return 1;
            }
        } else  {
            uint32_t l = n->left_or_first, ri = n->right_child;
            float tl = 0.0f, tr = 0.0f;
            int hl = rw_pt_intersect_aabb(r, sc->nodes[l].box, t_max, &tl);
            int hr = rw_pt_intersect_aabb(r, sc->nodes[ri].box, t_max, &tr);
            if (hl && sp < RW_PT_BVH_STACK) stack[sp++] = l;
            if (hr && sp < RW_PT_BVH_STACK) stack[sp++] = ri;
        }
    }
}return 0;
}static inline int rw_pt_intersect_softbox(const RwPtSoftbox *sb, const RwPtRay *r, float t_max, float *t_out) { float denom = rw_pt_dot(r->d, sb->normal);
if (denom >= -1.0e-5f) return 0;
float t = rw_pt_dot(rw_pt_sub(sb->center, r->o), sb->normal) / denom;
if (t <= RW_PT_EPS || t >= t_max) return 0;
RwPtF3 p = rw_pt_sub(rw_pt_add(r->o, rw_pt_scale(r->d, t)), sb->center);
if (fabsf(rw_pt_dot(p, sb->u_axis)) <= sb->half_u && fabsf(rw_pt_dot(p, sb->v_axis)) <= sb->half_v)  {
    *t_out = t;
    return 1;
}return 0;
}static inline RwPtF3 rw_pt_eval_env(const RwPtScene *sc, RwPtF3 dir) { float z = rw_pt_clampf(dir.z * 0.5f + 0.5f, 0.0f, 1.0f);
RwPtF3 ground_col = rw_pt_f3(0.022f, 0.025f, 0.032f);
RwPtF3 horiz_col  = rw_pt_f3(0.095f, 0.105f, 0.125f);
RwPtF3 zenith_col = rw_pt_f3(0.042f, 0.050f, 0.068f);
RwPtF3 col;
if (dir.z >= 0.0f)  {
    float t = powf(rw_pt_clampf(dir.z, 0.0f, 1.0f), 0.65f);
    col = rw_pt_lerp3(horiz_col, zenith_col, t);
} else  {
    float t = powf(rw_pt_clampf(-dir.z, 0.0f, 1.0f), 0.7f);
    col = rw_pt_lerp3(horiz_col, ground_col, t);
}
(void)z;
float strip = expf(-dir.z * dir.z * 38.0f) * 0.32f;
col = rw_pt_add(col, rw_pt_f3(strip, strip * 1.02f, strip * 1.06f));
return rw_pt_scale(col, sc->env_exposure);
}static inline RwPtF3 rw_pt_fresnel_schlick(RwPtF3 f0, float cos_t) { float x = rw_pt_clampf(1.0f - cos_t, 0.0f, 1.0f);
float x5 = x * x * x * x * x;
return rw_pt_f3(f0.x + (1.0f - f0.x) * x5, f0.y + (1.0f - f0.y) * x5, f0.z + (1.0f - f0.z) * x5);
}static inline float rw_pt_fresnel_dielectric(float cos_t, float ior) {float r0 = (1.0f - ior) / (1.0f + ior);
r0 = r0 * r0;
float x = rw_pt_clampf(1.0f - cos_t, 0.0f, 1.0f);
return r0 + (1.0f - r0) * x * x * x * x * x;
}static inline float rw_pt_ggx_d(float ndh, float alpha) { float a2 = alpha * alpha;
float d = ndh * ndh * (a2 - 1.0f) + 1.0f;
return a2 / rw_pt_maxf(RW_PT_PI * d * d, 1.0e-7f);
}static inline float rw_pt_smith_g2(float ndv, float ndl, float alpha) { float a2 = alpha * alpha;
float gv = ndl * sqrtf(ndv * ndv * (1.0f - a2) + a2);
float gl = ndv * sqrtf(ndl * ndl * (1.0f - a2) + a2);
return (2.0f * ndv * ndl) / rw_pt_maxf(gv + gl, 1.0e-7f);
}static inline float rw_pt_smith_g1(float ndv, float alpha) {float a2 = alpha * alpha;
return (2.0f * ndv) / rw_pt_maxf(ndv + sqrtf(a2 + (1.0f - a2) * ndv * ndv), 1.0e-7f);
}static inline float rw_pt_charlie_d(float ndh, float rough) {float r = rw_pt_clampf(rough, 0.08f, 1.0f);
float inv_r = 1.0f / r;
float cos2h = ndh * ndh;
float sin2h = rw_pt_maxf(1.0f - cos2h, 0.0078125f);
return (2.0f + inv_r) * powf(sin2h, inv_r * 0.5f) / RW_PT_TWO_PI;
}static inline RwPtF3 rw_pt_sample_cosine(RwPtF3 n, RwPtRng *rng) { float r1 = rw_pt_rng_f(rng);
float r2 = rw_pt_rng_f(rng);
float phi = RW_PT_TWO_PI * r1;
float sr2 = sqrtf(r2);
float x = cosf(phi) * sr2;
float y = sinf(phi) * sr2;
float z = sqrtf(rw_pt_maxf(0.0f, 1.0f - r2));
RwPtF3 t, b;
rw_pt_onb(n, &t, &b);
return rw_pt_norm(rw_pt_add(rw_pt_scale(t, x), rw_pt_add(rw_pt_scale(b, y), rw_pt_scale(n, z))));
}static inline RwPtF3 rw_pt_sample_ggx_vndf(RwPtF3 ve_world, RwPtF3 n, float alpha, RwPtRng *rng) { RwPtF3 t, b;
rw_pt_onb(n, &t, &b);
RwPtF3 ve = rw_pt_f3(rw_pt_dot(ve_world, t), rw_pt_dot(ve_world, b), rw_pt_maxf(rw_pt_dot(ve_world, n), 1.0e-5f));
RwPtF3 vh = rw_pt_norm(rw_pt_f3(alpha * ve.x, alpha * ve.y, ve.z));
float lensq = vh.x * vh.x + vh.y * vh.y;
RwPtF3 t1 = (lensq > 0.0f) ? rw_pt_scale(rw_pt_f3(-vh.y, vh.x, 0.0f), 1.0f / sqrtf(lensq)) : rw_pt_f3(1.0f, 0.0f, 0.0f);
RwPtF3 t2 = rw_pt_cross(vh, t1);
float u1 = rw_pt_rng_f(rng);
float u2 = rw_pt_rng_f(rng);
float r = sqrtf(u1);
float phi = RW_PT_TWO_PI * u2;
float pt1 = r * cosf(phi);
float pt2 = r * sinf(phi);
float s = 0.5f * (1.0f + vh.z);
pt2 = (1.0f - s) * sqrtf(rw_pt_maxf(0.0f, 1.0f - pt1 * pt1)) + s * pt2;
RwPtF3 nh = rw_pt_add(rw_pt_scale(t1, pt1), rw_pt_add(rw_pt_scale(t2, pt2), rw_pt_scale(vh, sqrtf(rw_pt_maxf(0.0f, 1.0f - pt1 * pt1 - pt2 * pt2)))));
RwPtF3 ne = rw_pt_norm(rw_pt_f3(alpha * nh.x, alpha * nh.y, rw_pt_maxf(0.0f, nh.z)));
return rw_pt_norm(rw_pt_add(rw_pt_scale(t, ne.x), rw_pt_add(rw_pt_scale(b, ne.y), rw_pt_scale(n, ne.z))));
}static inline RwPtF3 rw_pt_eval_bsdf(const RwPtBsdfParams *mp, RwPtF3 n, RwPtF3 wo, RwPtF3 wi, float *pdf_out) { float ndl = rw_pt_dot(n, wi);
float ndv = rw_pt_dot(n, wo);
if (ndl <= 0.0f || ndv <= 0.0f || mp->is_glass)  {
    if (pdf_out) *pdf_out = 0.0f;
    return rw_pt_f3(0.0f, 0.0f, 0.0f);
}RwPtF3 h = rw_pt_norm(rw_pt_add(wo, wi));
float ndh = rw_pt_maxf(rw_pt_dot(n, h), 0.0f);
float vdh = rw_pt_maxf(rw_pt_dot(wo, h), 0.0f);
float alpha = rw_pt_maxf(mp->roughness * mp->roughness, 0.002f);
RwPtF3 f0 = rw_pt_lerp3(rw_pt_f3(0.04f, 0.04f, 0.04f), mp->base_color, mp->metallic);
RwPtF3 F = rw_pt_fresnel_schlick(f0, vdh);
float D = rw_pt_ggx_d(ndh, alpha);
float G = rw_pt_smith_g2(ndv, ndl, alpha);
RwPtF3 spec = rw_pt_scale(F, (D * G) / rw_pt_maxf(4.0f * ndv * ndl, 1.0e-5f));
float fd90 = 0.5f + 2.0f * vdh * vdh * mp->roughness;
float fl = 1.0f + (fd90 - 1.0f) * powf(1.0f - ndl, 5.0f);
float fv = 1.0f + (fd90 - 1.0f) * powf(1.0f - ndv, 5.0f);
RwPtF3 kd = rw_pt_mul(rw_pt_f3(1.0f - F.x, 1.0f - F.y, 1.0f - F.z), rw_pt_f3(1.0f - mp->metallic, 1.0f - mp->metallic, 1.0f - mp->metallic));
RwPtF3 diff = rw_pt_scale(rw_pt_mul(kd, mp->base_color), RW_PT_INV_PI * fl * fv);
if (mp->sheen > 0.0f)  {
    float cd = rw_pt_charlie_d(ndh, mp->roughness * 0.65f);
    float sv = cd / rw_pt_maxf(4.0f * (ndl + ndv - ndl * ndv), 0.1f);
    diff = rw_pt_add(diff, rw_pt_scale(mp->sheen_tint, mp->sheen * sv * 0.25f));
}RwPtF3 res = rw_pt_add(diff, spec);
float coat_pdf = 0.0f;
float coat_w = (mp->clearcoat > 0.0f) ? (mp->clearcoat * 0.35f) : 0.0f;
if (mp->clearcoat > 0.0f)  {
    float ca = rw_pt_maxf(mp->clearcoat_rough * mp->clearcoat_rough, 0.0015f);
    float cD = rw_pt_ggx_d(ndh, ca);
    float cG = rw_pt_smith_g2(ndv, ndl, ca);
    float cF = rw_pt_fresnel_dielectric(vdh, 1.5f);
    float coat_spec = mp->clearcoat * (cF * cD * cG) / rw_pt_maxf(4.0f * ndv * ndl, 1.0e-5f);
    res = rw_pt_add(rw_pt_scale(res, 1.0f - mp->clearcoat * cF * 0.5f), rw_pt_f3(coat_spec, coat_spec, coat_spec));
    float cG1 = rw_pt_smith_g1(ndv, ca);
    coat_pdf = (cG1 * cD) / rw_pt_maxf(4.0f * ndv, 1.0e-5f);
}if (pdf_out) { float p_spec = 0.15f + 0.75f * mp->metallic + 0.10f * (1.0f - mp->roughness);
p_spec = rw_pt_clampf(p_spec, 0.12f, 0.92f);
float g1 = rw_pt_smith_g1(ndv, alpha);
float pdf_spec = (g1 * D) / rw_pt_maxf(4.0f * ndv, 1.0e-5f);
float pdf_diff = ndl * RW_PT_INV_PI;
float pdf_base = p_spec * pdf_spec + (1.0f - p_spec) * pdf_diff;
*pdf_out = (1.0f - coat_w) * pdf_base + coat_w * coat_pdf;
}return rw_pt_scale(res, ndl);
}static inline float rw_pt_power_heuristic(float pdf_a, float pdf_b) { float a2 = pdf_a * pdf_a;
float b2 = pdf_b * pdf_b;
return a2 / rw_pt_maxf(a2 + b2, 1.0e-12f);
}static inline RwPtF3 rw_pt_trace_ray( const RwPtScene *sc, RwPtRay ray, int max_depth, RwPtRng *rng, RwPtF3 *aov_albedo,RwPtF3 *aov_normal, float *aov_depth, uint64_t *rays_acc ) { RwPtF3 radiance = rw_pt_f3(0.0f, 0.0f, 0.0f);
RwPtF3 throughput = rw_pt_f3(1.0f, 1.0f, 1.0f);
float prev_bsdf_pdf = 0.0f;
int prev_specular = 1;
for (int depth = 0; depth < max_depth; depth++)  {
    RwPtHit hit;
    int got_hit = rw_pt_intersect_scene(sc, &ray, RW_PT_EPS * sc->scale, FLT_MAX, &hit, rays_acc);
    float best_l_t = got_hit ? hit.t : FLT_MAX;
    int hit_light = -1;
    for (int li = 0; li < sc->light_cnt; li++)  {
        float tl = 0.0f;
        if (rw_pt_intersect_softbox(&sc->lights[li], &ray, best_l_t, &tl))  {
            best_l_t = tl;
            hit_light = li;
        }
    }if (hit_light >= 0) { const RwPtSoftbox *sb = &sc->lights[hit_light];
    float mis = 1.0f;
    if (!prev_specular && depth > 0)  {
        float cos_l = rw_pt_maxf(rw_pt_dot(rw_pt_neg(ray.d), sb->normal), 1.0e-5f);
        float pdf_l = (best_l_t * best_l_t) / rw_pt_maxf(sb->area * cos_l, 1.0e-6f);
        pdf_l /= (float)sc->light_cnt;
        mis = rw_pt_power_heuristic(prev_bsdf_pdf, pdf_l);
    }float vis_scale = (depth == 0) ? 0.14f : 1.0f;
    radiance = rw_pt_add(radiance, rw_pt_scale(rw_pt_mul(throughput, sb->radiance), mis * vis_scale));
    if (depth == 0)  {
        *aov_albedo = rw_pt_f3(0.45f, 0.47f, 0.50f);
        *aov_normal = rw_pt_neg(ray.d);
        *aov_depth = best_l_t;
    }break;
}if (!got_hit) { RwPtF3 env = rw_pt_eval_env(sc, ray.d);
radiance = rw_pt_add(radiance, rw_pt_mul(throughput, env));
if (depth == 0)  {
    *aov_albedo = env;
    *aov_normal = rw_pt_neg(ray.d);
    *aov_depth = sc->scale * 100.0f;
}break;
}RwPtBsdfParams mp;
if (hit.is_floor)  {
    memset(&mp, 0, sizeof(mp));
    mp.base_color = hit.color;
    mp.metallic = 0.0f;
    mp.roughness = hit.roughness;
    mp.clearcoat = 0.06f;
    mp.clearcoat_rough = 0.25f;
    mp.n_perturbed = hit.ns;
    rw_pt_onb(mp.n_perturbed, &mp.tangent, &mp.bitangent);
} else  {
    mp = rw_pt_eval_material((RwPtMatPreset)hit.mat_id, hit.pos, hit.ng, hit.ns, hit.color, hit.alpha, hit.metallic, hit.roughness, sc->scale);
}if (depth == 0) {*aov_albedo = mp.base_color;
*aov_normal = mp.n_perturbed;
*aov_depth = hit.t;
}RwPtF3 n = mp.n_perturbed;
RwPtF3 wo = rw_pt_neg(ray.d);
if (rw_pt_dot(n, wo) < 0.0f) n = hit.ng;
if (mp.is_glass)  {
    float ndv = rw_pt_clampf(rw_pt_dot(n, wo), 0.0f, 1.0f);
    float fr = rw_pt_fresnel_dielectric(ndv, mp.ior);
    float bias = RW_PT_EPS * sc->scale * 2.5f;
    if (rw_pt_rng_f(rng) < fr)  {
        RwPtF3 rdir = rw_pt_reflect(ray.d, n);
        ray = rw_pt_make_ray(rw_pt_add(hit.pos, rw_pt_scale(hit.ng, bias)), rdir);
    } else  {
        throughput = rw_pt_mul(throughput, rw_pt_lerp3(rw_pt_f3(1.0f, 1.0f, 1.0f), mp.base_color, 0.35f));
        ray = rw_pt_make_ray(rw_pt_add(hit.pos, rw_pt_scale(ray.d, bias)), ray.d);
    }prev_specular = 1;
    continue;
}if (hit.is_floor && depth == 0) { RwPtF3 ao_dir = rw_pt_sample_cosine(hit.ng, rng);
RwPtRay ao_ray = rw_pt_make_ray(rw_pt_add(hit.pos, rw_pt_scale(hit.ng, RW_PT_EPS * sc->scale * 2.0f)), ao_dir);
if (rw_pt_occluded(sc, &ao_ray, RW_PT_EPS * sc->scale, sc->scale * 0.28f, rays_acc))  {
    throughput = rw_pt_scale(throughput, 0.55f);
}
}if (sc->light_cnt > 0) {int li = (int)(rw_pt_rng_f(rng) * (float)sc->light_cnt);
if (li >= sc->light_cnt) li = sc->light_cnt - 1;
const RwPtSoftbox *sb = &sc->lights[li];
float su = (rw_pt_rng_f(rng) * 2.0f - 1.0f) * sb->half_u;
float sv = (rw_pt_rng_f(rng) * 2.0f - 1.0f) * sb->half_v;
RwPtF3 lp = rw_pt_add(sb->center, rw_pt_add(rw_pt_scale(sb->u_axis, su), rw_pt_scale(sb->v_axis, sv)));
RwPtF3 to_l = rw_pt_sub(lp, hit.pos);
float dist2 = rw_pt_len2(to_l);
float dist = sqrtf(dist2);
RwPtF3 wi = rw_pt_scale(to_l, 1.0f / rw_pt_maxf(dist, 1.0e-6f));
float ndl = rw_pt_dot(n, wi);
float cos_l = rw_pt_dot(rw_pt_neg(wi), sb->normal);
if (ndl > 0.0f && cos_l > 1.0e-4f)  {
    RwPtRay sray = rw_pt_make_ray( rw_pt_add(hit.pos, rw_pt_scale(hit.ng, RW_PT_EPS * sc->scale * 2.5f)), wi);
    if (!rw_pt_occluded(sc, &sray, RW_PT_EPS * sc->scale, dist - RW_PT_EPS * sc->scale * 4.0f, rays_acc))  {
        float bsdf_pdf = 0.0f;
        RwPtF3 f = rw_pt_eval_bsdf(&mp, n, wo, wi, &bsdf_pdf);
        float pdf_l = (dist2 / rw_pt_maxf(sb->area * cos_l, 1.0e-6f)) / (float)sc->light_cnt;
        float mis = rw_pt_power_heuristic(pdf_l, bsdf_pdf);
        RwPtF3 contrib = rw_pt_scale(rw_pt_mul(f, sb->radiance), mis / rw_pt_maxf(pdf_l, 1.0e-6f));
        float lm = rw_pt_luma(contrib);
        if (lm > 16.0f) contrib = rw_pt_scale(contrib, 16.0f / lm);
        radiance = rw_pt_add(radiance, rw_pt_mul(throughput, contrib));
    }
}
}float coat_w = (mp.clearcoat > 0.0f) ? (mp.clearcoat * 0.35f) : 0.0f;
float p_spec = rw_pt_clampf(0.15f + 0.75f * mp.metallic + 0.10f * (1.0f - mp.roughness), 0.12f, 0.92f);
float u_sel = rw_pt_rng_f(rng);
RwPtF3 wi;
if (u_sel < coat_w)  {
    float ca = rw_pt_maxf(mp.clearcoat_rough * mp.clearcoat_rough, 0.0015f);
    RwPtF3 h = rw_pt_sample_ggx_vndf(wo, n, ca, rng);
    wi = rw_pt_reflect(rw_pt_neg(wo), h);
} else if (u_sel < coat_w + (1.0f - coat_w) * p_spec)  {
    float alpha = rw_pt_maxf(mp.roughness * mp.roughness, 0.002f);
    RwPtF3 h = rw_pt_sample_ggx_vndf(wo, n, alpha, rng);
    wi = rw_pt_reflect(rw_pt_neg(wo), h);
} else  {
    wi = rw_pt_sample_cosine(n, rng);
}if (rw_pt_dot(n, wi) <= 0.0f) break;
float bsdf_pdf = 0.0f;
RwPtF3 f = rw_pt_eval_bsdf(&mp, n, wo, wi, &bsdf_pdf);
if (bsdf_pdf < 1.0e-5f) break;
RwPtF3 step = rw_pt_scale(f, 1.0f / bsdf_pdf);
if (!rw_pt_finite3(step)) break;
float sm = rw_pt_luma(step);
if (sm > 12.0f) step = rw_pt_scale(step, 12.0f / sm);
throughput = rw_pt_mul(throughput, step);
prev_bsdf_pdf = bsdf_pdf;
prev_specular = 0;
if (depth >= 2)  {
    float p_rr = rw_pt_clampf(rw_pt_maxf(throughput.x, rw_pt_maxf(throughput.y, throughput.z)), 0.05f, 0.95f);
    if (rw_pt_rng_f(rng) > p_rr) break;
    throughput = rw_pt_scale(throughput, 1.0f / p_rr);
}ray = rw_pt_make_ray(rw_pt_add(hit.pos, rw_pt_scale(hit.ng, RW_PT_EPS * sc->scale * 2.5f)), wi);
}if (!rw_pt_finite3(radiance)) return rw_pt_f3(0.0f, 0.0f, 0.0f);
return rw_pt_clamp3(radiance, 0.0f, 32.0f);
}typedef struct { int width;
int height;
int spp;
int max_depth;
int num_threads;
int denoise_passes;
float exposure;
uint32_t seed;
}RwPtRenderConfig;
typedef struct  {
    int width;
    int height;
    float *hdr_rgb;
    float *albedo;
    float *normal;
    float *depth;
    uint8_t *ldr_rgb;
    uint64_t total_rays;
}RwPtFramebuffer;
static inline RwPtFramebuffer rw_pt_fb_create(int w, int h)  {
    RwPtFramebuffer fb;
    memset(&fb, 0, sizeof(fb));
    fb.width = w;
    fb.height = h;
    size_t n = (size_t)w * (size_t)h;
    fb.hdr_rgb = (float *)calloc(n * 3u, sizeof(float));
    fb.albedo  = (float *)calloc(n * 3u, sizeof(float));
    fb.normal  = (float *)calloc(n * 3u, sizeof(float));
    fb.depth   = (float *)calloc(n, sizeof(float));
    fb.ldr_rgb = (uint8_t *)calloc(n * 3u, sizeof(uint8_t));
    return fb;
}static inline void rw_pt_fb_free(RwPtFramebuffer *fb) { free(fb->hdr_rgb);
free(fb->albedo);
free(fb->normal);
free(fb->depth);
free(fb->ldr_rgb);
memset(fb, 0, sizeof(*fb));
}typedef struct { const RwPtScene *sc;
const RwPtCamera *cam;
const RwPtRenderConfig *cfg;
RwPtFramebuffer *fb;
int tiles_x, tiles_y, total_tiles;
int next_tile;
pthread_mutex_t tile_mtx;
uint64_t rays_total;
}RwPtJob;
static inline void *rw_pt_worker(void *arg)  {
    RwPtJob *job = (RwPtJob *)arg;
    const RwPtScene *sc = job->sc;
    const RwPtCamera *cam = job->cam;
    const RwPtRenderConfig *cfg = job->cfg;
    RwPtFramebuffer *fb = job->fb;
    int w = cfg->width, h = cfg->height;
    int spp = cfg->spp > 0 ? cfg->spp : 16;
    int max_d = cfg->max_depth > 0 ? cfg->max_depth : 6;
    float inv_spp = 1.0f / (float)spp;
    uint64_t local_rays = 0;
    for (;;)  {
        int tid = 0;
        pthread_mutex_lock(&job->tile_mtx);
        tid = job->next_tile++;
        pthread_mutex_unlock(&job->tile_mtx);
        if (tid >= job->total_tiles) break;
        int tx = tid % job->tiles_x;
        int ty = tid / job->tiles_x;
        int x0 = tx * RW_PT_TILE_SIZE;
        int y0 = ty * RW_PT_TILE_SIZE;
        int x1 = x0 + RW_PT_TILE_SIZE < w ? x0 + RW_PT_TILE_SIZE : w;
        int y1 = y0 + RW_PT_TILE_SIZE < h ? y0 + RW_PT_TILE_SIZE : h;
        for (int y = y0; y < y1; y++)  {
            for (int x = x0; x < x1; x++)  {
                RwPtRng rng;
                uint64_t pseed = ((uint64_t)(y * w + x) * 2654435761ULL) ^ (uint64_t)cfg->seed;
                rw_pt_rng_seed(&rng, pseed, (uint64_t)(tid + 1));
                RwPtF3 acc_rgb = rw_pt_f3(0.0f, 0.0f, 0.0f);
                RwPtF3 acc_alb = rw_pt_f3(0.0f, 0.0f, 0.0f);
                RwPtF3 acc_nrm = rw_pt_f3(0.0f, 0.0f, 0.0f);
                float acc_dep = 0.0f;
                for (int s = 0; s < spp; s++)  {
                    float jx = rw_pt_rng_f(&rng);
                    float jy = rw_pt_rng_f(&rng);
                    float ndc_x = (((float)x + jx) / (float)w) * 2.0f - 1.0f;
                    float ndc_y = 1.0f - (((float)y + jy) / (float)h) * 2.0f;
                    RwPtF3 dir = rw_pt_norm(rw_pt_add(cam->forward, rw_pt_add(rw_pt_scale(cam->right, ndc_x * cam->half_w), rw_pt_scale(cam->cam_up, ndc_y * cam->half_h))));
                    RwPtF3 orig = cam->pos;
                    if (cam->aperture > 0.0f)  {
                        float r = sqrtf(rw_pt_rng_f(&rng)) * cam->aperture;
                        float ang = RW_PT_TWO_PI * rw_pt_rng_f(&rng);
                        RwPtF3 lens_off = rw_pt_add(rw_pt_scale(cam->right, cosf(ang) * r), rw_pt_scale(cam->cam_up, sinf(ang) * r));
                        RwPtF3 focal_pt = rw_pt_add(cam->pos, rw_pt_scale(dir, cam->focus_dist));
                        orig = rw_pt_add(cam->pos, lens_off);
                        dir = rw_pt_norm(rw_pt_sub(focal_pt, orig));
                    }RwPtF3 a_alb = rw_pt_f3(0.0f, 0.0f, 0.0f);
                    RwPtF3 a_nrm = rw_pt_f3(0.0f, 0.0f, 0.0f);
                    float a_dep = 0.0f;
                    RwPtF3 c = rw_pt_trace_ray(sc, rw_pt_make_ray(orig, dir), max_d, &rng, &a_alb, &a_nrm, &a_dep, &local_rays);
                    acc_rgb = rw_pt_add(acc_rgb, c);
                    acc_alb = rw_pt_add(acc_alb, a_alb);
                    acc_nrm = rw_pt_add(acc_nrm, a_nrm);
                    acc_dep += a_dep;
                }size_t idx = (size_t)(y * w + x);
                fb->hdr_rgb[idx * 3u + 0u] = acc_rgb.x * inv_spp;
                fb->hdr_rgb[idx * 3u + 1u] = acc_rgb.y * inv_spp;
                fb->hdr_rgb[idx * 3u + 2u] = acc_rgb.z * inv_spp;
                fb->albedo[idx * 3u + 0u]  = acc_alb.x * inv_spp;
                fb->albedo[idx * 3u + 1u]  = acc_alb.y * inv_spp;
                fb->albedo[idx * 3u + 2u]  = acc_alb.z * inv_spp;
                RwPtF3 nrm = rw_pt_norm(acc_nrm);
                fb->normal[idx * 3u + 0u]  = nrm.x;
                fb->normal[idx * 3u + 1u]  = nrm.y;
                fb->normal[idx * 3u + 2u]  = nrm.z;
                fb->depth[idx]             = acc_dep * inv_spp;
            }
        }
    }pthread_mutex_lock(&job->tile_mtx);
    job->rays_total += local_rays;
    pthread_mutex_unlock(&job->tile_mtx);
    return NULL;
}static inline void rw_pt_denoise_atrous(RwPtFramebuffer *fb, int passes) { if (passes <= 0) return;
int w = fb->width, h = fb->height;
size_t n = (size_t)w * (size_t)h;
float *tmp = (float *)malloc(n * 3u * sizeof(float));
if (!tmp) return;
static const float k[5] =  {
    1.0f / 16.0f, 4.0f / 16.0f, 6.0f / 16.0f, 4.0f / 16.0f, 1.0f / 16.0f
};
float *src = fb->hdr_rgb;
float *dst = tmp;
for (int p = 0; p < passes; p++)  {
    int step = 1 << p;
    float sigma_l = 0.65f / (float)(1 << p);
    float sigma_z = 0.14f;
    float sigma_a = 0.22f;
    for (int y = 0; y < h; y++)  {
        for (int x = 0; x < w; x++)  {
            size_t pi = (size_t)(y * w + x);
            RwPtF3 cp = rw_pt_f3(src[pi * 3u + 0u], src[pi * 3u + 1u], src[pi * 3u + 2u]);
            RwPtF3 np = rw_pt_f3(fb->normal[pi * 3u + 0u], fb->normal[pi * 3u + 1u], fb->normal[pi * 3u + 2u]);
            RwPtF3 ap = rw_pt_f3(fb->albedo[pi * 3u + 0u], fb->albedo[pi * 3u + 1u], fb->albedo[pi * 3u + 2u]);
            float zp = fb->depth[pi];
            float lp = rw_pt_luma(cp);
            RwPtF3 sum = rw_pt_f3(0.0f, 0.0f, 0.0f);
            float wsum = 0.0f;
            for (int dy = -2; dy <= 2; dy++)  {
                int ny = y + dy * step;
                if (ny < 0 || ny >= h) continue;
                for (int dx = -2; dx <= 2; dx++)  {
                    int nx = x + dx * step;
                    if (nx < 0 || nx >= w) continue;
                    size_t qi = (size_t)(ny * w + nx);
                    RwPtF3 cq = rw_pt_f3(src[qi * 3u + 0u], src[qi * 3u + 1u], src[qi * 3u + 2u]);
                    RwPtF3 nq = rw_pt_f3(fb->normal[qi * 3u + 0u], fb->normal[qi * 3u + 1u], fb->normal[qi * 3u + 2u]);
                    RwPtF3 aq = rw_pt_f3(fb->albedo[qi * 3u + 0u], fb->albedo[qi * 3u + 1u], fb->albedo[qi * 3u + 2u]);
                    float zq = fb->depth[qi];
                    float nd = rw_pt_maxf(rw_pt_dot(np, nq), 0.0f);
                    float wn = powf(nd, 32.0f);
                    float wz = expf(-fabsf(zp - zq) / rw_pt_maxf(sigma_z * zp, 1.0e-4f));
                    float wa = expf(-rw_pt_len(rw_pt_sub(ap, aq)) / sigma_a);
                    float wl = expf(-fabsf(lp - rw_pt_luma(cq)) / rw_pt_maxf(sigma_l * (lp + 0.2f), 1.0e-3f));
                    float wt = k[dx + 2] * k[dy + 2] * wn * wz * wa * wl;
                    sum = rw_pt_add(sum, rw_pt_scale(cq, wt));
                    wsum += wt;
                }
            }if (wsum > 1.0e-7f) { dst[pi * 3u + 0u] = sum.x / wsum;
            dst[pi * 3u + 1u] = sum.y / wsum;
            dst[pi * 3u + 2u] = sum.z / wsum;
        } else  {
            dst[pi * 3u + 0u] = cp.x;
            dst[pi * 3u + 1u] = cp.y;
            dst[pi * 3u + 2u] = cp.z;
        }
    }
}float *swap = src;
src = dst;
dst = swap;
}if (src != fb->hdr_rgb) { memcpy(fb->hdr_rgb, src, n * 3u * sizeof(float));
}free(tmp);
}static inline RwPtF3 rw_pt_agx_contrast(RwPtF3 x) { RwPtF3 x2 = rw_pt_mul(x, x);
RwPtF3 x4 = rw_pt_mul(x2, x2);
return rw_pt_f3( 15.5f*x4.x*x2.x - 40.14f*x4.x*x.x + 31.96f*x4.x - 6.868f*x2.x*x.x + 0.4298f*x2.x + 0.1191f*x.x - 0.00232f, 15.5f*x4.y*x2.y - 40.14f*x4.y*x.y + 31.96f*x4.y - 6.868f*x2.y*x.y + 0.4298f*x2.y + 0.1191f*x.y - 0.00232f, 15.5f*x4.z*x2.z - 40.14f*x4.z*x.z + 31.96f*x4.z - 6.868f*x2.z*x.z + 0.4298f*x2.z + 0.1191f*x.z - 0.00232f );
}static inline RwPtF3 rw_pt_agx_tonemap(RwPtF3 col, float exposure) {
    col = rw_pt_scale(rw_pt_max3(col, rw_pt_f3(0.0f, 0.0f, 0.0f)), exposure);
    float r = 0.84247906f * col.x + 0.07843360f * col.y + 0.07922375f * col.z;
    float g = 0.04232824f * col.x + 0.87846864f * col.y + 0.07916613f * col.z;
    float b = 0.04237565f * col.x + 0.07843360f * col.y + 0.87914297f * col.z;
    const float min_ev = -12.47393f;
    const float max_ev = 4.026069f;
    r = rw_pt_clampf((log2f(rw_pt_maxf(r, 1.0e-6f)) - min_ev) / (max_ev - min_ev), 0.0f, 1.0f);
    g = rw_pt_clampf((log2f(rw_pt_maxf(g, 1.0e-6f)) - min_ev) / (max_ev - min_ev), 0.0f, 1.0f);
    b = rw_pt_clampf((log2f(rw_pt_maxf(b, 1.0e-6f)) - min_ev) / (max_ev - min_ev), 0.0f, 1.0f);
    RwPtF3 vc = rw_pt_agx_contrast(rw_pt_f3(r, g, b));
    r = vc.x; g = vc.y; b = vc.z;
    RwPtF3 out = rw_pt_clamp3(rw_pt_f3(
        1.19687901f * r - 0.09802088f * g - 0.09902975f * b,
       -0.05289685f * r + 1.15190313f * g - 0.09896118f * b,
       -0.05297164f * r - 0.09804345f * g + 1.15107367f * b
    ), 0.0f, 1.0f);
    out = rw_pt_f3(powf(out.x, 2.2f), powf(out.y, 2.2f), powf(out.z, 2.2f));
    float lum = rw_pt_luma(out);
    out = rw_pt_clamp3(rw_pt_lerp3(rw_pt_f3(lum, lum, lum), out, 1.15f), 0.0f, 1.0f);
    return rw_pt_f3(rw_pt_lin_to_srgb(out.x), rw_pt_lin_to_srgb(out.y), rw_pt_lin_to_srgb(out.z));
}

static inline void rw_pt_tonemap_fb(RwPtFramebuffer *fb, float exposure) { size_t n = (size_t)fb->width * (size_t)fb->height;
for (size_t i = 0; i < n; i++)  {
    RwPtF3 c = rw_pt_f3(fb->hdr_rgb[i * 3u + 0u], fb->hdr_rgb[i * 3u + 1u], fb->hdr_rgb[i * 3u + 2u]);
    RwPtF3 srgb = rw_pt_agx_tonemap(c, exposure);
    fb->ldr_rgb[i * 3u + 0u] = (uint8_t)rw_pt_clampf(srgb.x * 255.0f + 0.5f, 0.0f, 255.0f);
    fb->ldr_rgb[i * 3u + 1u] = (uint8_t)rw_pt_clampf(srgb.y * 255.0f + 0.5f, 0.0f, 255.0f);
    fb->ldr_rgb[i * 3u + 2u] = (uint8_t)rw_pt_clampf(srgb.z * 255.0f + 0.5f, 0.0f, 255.0f);
}
}static inline int rw_pt_render(const RwPtScene *sc, const RwPtCamera *cam, const RwPtRenderConfig *cfg, RwPtFramebuffer *fb ) { if (!sc || !cam || !cfg || !fb) return -1;
int nt = cfg->num_threads;
if (nt <= 0)  {
#if defined(_SC_NPROCESSORS_ONLN)
    long procs = sysconf(_SC_NPROCESSORS_ONLN);
    nt = (procs > 0 && procs <= 256) ? (int)procs : 8;
#else
    nt = 10;
#endif
}RwPtJob job;
memset(&job, 0, sizeof(job));
job.sc = sc;
job.cam = cam;
job.cfg = cfg;
job.fb = fb;
job.tiles_x = (cfg->width + RW_PT_TILE_SIZE - 1) / RW_PT_TILE_SIZE;
job.tiles_y = (cfg->height + RW_PT_TILE_SIZE - 1) / RW_PT_TILE_SIZE;
job.total_tiles = job.tiles_x * job.tiles_y;
job.next_tile = 0;
pthread_mutex_init(&job.tile_mtx, NULL);
if (nt == 1)  {
    rw_pt_worker(&job);
} else  {
    pthread_t *threads = (pthread_t *)malloc((size_t)nt * sizeof(pthread_t));
    if (!threads)  {
        pthread_mutex_destroy(&job.tile_mtx);
        return -1;
    }for (int i = 0;
    i < nt;
    i++)  {
        pthread_create(&threads[i], NULL, rw_pt_worker, &job);
    }for (int i = 0;
    i < nt;
    i++)  {
        pthread_join(threads[i], NULL);
    }free(threads);
}pthread_mutex_destroy(&job.tile_mtx);
fb->total_rays = job.rays_total;
rw_pt_denoise_atrous(fb, cfg->denoise_passes);
rw_pt_tonemap_fb(fb, cfg->exposure > 0.0f ? cfg->exposure : 1.0f);
return 0;
}static inline uint32_t rw_pt_crc32(const uint8_t *buf, size_t len) { uint32_t c = 0xFFFFFFFFu;
for (size_t i = 0; i < len; i++)  {
    c ^= (uint32_t)buf[i];
    for (int k = 0; k < 8; k++)  {
        c = (c & 1u) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
    }
}return c ^ 0xFFFFFFFFu;
}static inline uint32_t rw_pt_adler32(const uint8_t *buf, size_t len) { uint32_t s1 = 1u, s2 = 0u;
for (size_t i = 0; i < len; i++)  {
    s1 = (s1 + (uint32_t)buf[i]) % 65521u;
    s2 = (s2 + s1) % 65521u;
}return (s2 << 16) | s1;
}static inline void rw_pt_put_be32(uint8_t *p, uint32_t v) { p[0] = (uint8_t)((v >> 24) & 0xFFu);
p[1] = (uint8_t)((v >> 16) & 0xFFu);
p[2] = (uint8_t)((v >> 8)  & 0xFFu);
p[3] = (uint8_t)(v & 0xFFu);
}static inline int rw_pt_write_png_chunk(FILE *fp, const char type[4], const uint8_t *data, uint32_t len) { uint8_t hdr[8];
rw_pt_put_be32(hdr, len);
memcpy(hdr + 4, type, 4);
if (fwrite(hdr, 1, 8, fp) != 8) return -1;
if (len > 0 && fwrite(data, 1, len, fp) != len) return -1;
uint32_t crc = 0xFFFFFFFFu;
for (int i = 0; i < 4; i++)  {
    crc ^= (uint32_t)(uint8_t)type[i];
    for (int k = 0; k < 8; k++) crc = (crc & 1u) ? (0xEDB88320u ^ (crc >> 1)) : (crc >> 1);
}for (uint32_t i = 0;
i < len;
i++)  {
    crc ^= (uint32_t)data[i];
    for (int k = 0; k < 8; k++) crc = (crc & 1u) ? (0xEDB88320u ^ (crc >> 1)) : (crc >> 1);
}crc ^= 0xFFFFFFFFu;
uint8_t cbuf[4];
rw_pt_put_be32(cbuf, crc);
return (fwrite(cbuf, 1, 4, fp) == 4) ? 0 : -1;
}static inline int rw_pt_write_png(const char *path, const RwPtFramebuffer *fb) { if (!path || !fb || !fb->ldr_rgb) return -1;
FILE *fp = fopen(path, "wb");
if (!fp) return -1;
static const uint8_t sig[8] =  {
    137, 80, 78, 71, 13, 10, 26, 10
};
if (fwrite(sig, 1, 8, fp) != 8)  {
    fclose(fp);
    return -1;
}uint8_t ihdr[13];
rw_pt_put_be32(ihdr, (uint32_t)fb->width);
rw_pt_put_be32(ihdr + 4, (uint32_t)fb->height);
ihdr[8] = 8;
ihdr[9] = 2;
ihdr[10] = 0;
ihdr[11] = 0;
ihdr[12] = 0;
if (rw_pt_write_png_chunk(fp, "IHDR", ihdr, 13) != 0)  {
    fclose(fp);
    return -1;
}size_t row_bytes = (size_t)fb->width * 3u + 1u;
size_t raw_len = row_bytes * (size_t)fb->height;
uint8_t *raw = (uint8_t *)malloc(raw_len);
if (!raw)  {
    fclose(fp);
    return -1;
}for (int y = 0;
y < fb->height;
y++)  {
    uint8_t *dst = raw + (size_t)y * row_bytes;
    dst[0] = 0;
    memcpy(dst + 1, fb->ldr_rgb + (size_t)y * (size_t)fb->width * 3u, (size_t)fb->width * 3u);
}uint32_t adler = rw_pt_adler32(raw, raw_len);
size_t max_blk = 65535u;
size_t num_blks = (raw_len + max_blk - 1u) / max_blk;
if (num_blks == 0) num_blks = 1;
size_t zlen = 2u + num_blks * 5u + raw_len + 4u;
uint8_t *zbuf = (uint8_t *)malloc(zlen);
if (!zbuf)  {
    free(raw);
    fclose(fp);
    return -1;
}size_t pos = 0;
zbuf[pos++] = 0x78u;
zbuf[pos++] = 0x01u;
size_t off = 0;
for (size_t b = 0; b < num_blks; b++)  {
    size_t chunk = raw_len - off;
    if (chunk > max_blk) chunk = max_blk;
    int is_last = (b + 1u == num_blks);
    uint16_t len16 = (uint16_t)chunk;
    uint16_t nlen16 = (uint16_t)(~len16);
    zbuf[pos++] = is_last ? 0x01u : 0x00u;
    zbuf[pos++] = (uint8_t)(len16 & 0xFFu);
    zbuf[pos++] = (uint8_t)((len16 >> 8) & 0xFFu);
    zbuf[pos++] = (uint8_t)(nlen16 & 0xFFu);
    zbuf[pos++] = (uint8_t)((nlen16 >> 8) & 0xFFu);
    if (chunk > 0) memcpy(zbuf + pos, raw + off, chunk);
    pos += chunk;
    off += chunk;
}rw_pt_put_be32(zbuf + pos, adler);
pos += 4u;
int rc = rw_pt_write_png_chunk(fp, "IDAT", zbuf, (uint32_t)pos);
free(zbuf);
free(raw);
if (rc != 0)  {
    fclose(fp);
    return -1;
}rc = rw_pt_write_png_chunk(fp, "IEND", NULL, 0);
fclose(fp);
return rc;
}static inline int rw_pt_write_ppm(const char *path, const RwPtFramebuffer *fb) { if (!path || !fb || !fb->ldr_rgb) return -1;
FILE *fp = fopen(path, "wb");
if (!fp) return -1;
fprintf(fp, "P6\n%d %d\n255\n", fb->width, fb->height);
size_t bytes = (size_t)fb->width * (size_t)fb->height * 3u;
int rc = (fwrite(fb->ldr_rgb, 1, bytes, fp) == bytes) ? 0 : -1;
fclose(fp);
return rc;
}
#endif
