#ifndef RW_CAD_H
#define RW_CAD_H

#include "rw_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * 1. 2D PARAMETRIC CONSTRAINT SKETCHER (sketch2d)
 * ============================================================================ */

typedef enum {
    RW_ENT_POINT = 0,
    RW_ENT_LINE,
    RW_ENT_CIRCLE,
    RW_ENT_ARC
} RwEntType;

typedef struct {
    RwEntType type;
    uint32_t p0, p1; /* indices into sketch points[] */
    double radius;
    double a0, a1;
    int fixed;
} RwSketchEntity;

typedef enum {
    RW_CON_FIXED = 0,
    RW_CON_COINCIDENT,
    RW_CON_HORIZONTAL,
    RW_CON_VERTICAL,
    RW_CON_PARALLEL,
    RW_CON_PERPENDICULAR,
    RW_CON_TANGENT_LINE_CIRCLE,
    RW_CON_EQUAL_LENGTH,
    RW_CON_DISTANCE,
    RW_CON_ANGLE,
    RW_CON_SYMMETRIC
} RwConstraintType;

typedef struct {
    RwConstraintType type;
    uint32_t a, b, c, d; /* point or entity indices depending on constraint */
    double value;        /* target distance, angle (rad), or fixed coord */
    double value2;       /* secondary target (e.g. fixed y) */
} RwConstraint;

typedef enum {
    RW_DOF_UNDER = 0,
    RW_DOF_FULLY,
    RW_DOF_OVER
} RwDofStatus;

typedef struct {
    RwVec2 *pts;
    uint32_t p_cnt, p_cap;
    RwSketchEntity *ents;
    uint32_t e_cnt, e_cap;
    RwConstraint *cons;
    uint32_t c_cnt, c_cap;
} RwSketch2D;

typedef struct {
    double residual_norm;
    uint32_t iterations;
    int dof;
    int rank;
    int equations;
    int variables;
    RwDofStatus status;
    int converged;
} RwSketchSolveResult;

static inline void rw_sketch_init(RwSketch2D *sk) { memset(sk, 0, sizeof(*sk)); }
static inline void rw_sketch_free(RwSketch2D *sk) {
    free(sk->pts); free(sk->ents); free(sk->cons);
    memset(sk, 0, sizeof(*sk));
}

static inline uint32_t rw_sketch_add_point(RwSketch2D *sk, double x, double y) {
    if (sk->p_cnt >= sk->p_cap) {
        uint32_t nc = sk->p_cap ? sk->p_cap * 2 : 16;
        RwVec2 *np = (RwVec2 *)realloc(sk->pts, (size_t)nc * sizeof(RwVec2));
        if (!np) return UINT32_MAX;
        sk->pts = np; sk->p_cap = nc;
    }
    uint32_t id = sk->p_cnt++;
    sk->pts[id] = rw_v2(x, y);
    return id;
}

static inline uint32_t rw_sketch_add_line(RwSketch2D *sk, uint32_t p0, uint32_t p1) {
    if (sk->e_cnt >= sk->e_cap) {
        uint32_t nc = sk->e_cap ? sk->e_cap * 2 : 16;
        RwSketchEntity *ne = (RwSketchEntity *)realloc(sk->ents, (size_t)nc * sizeof(RwSketchEntity));
        if (!ne) return UINT32_MAX;
        sk->ents = ne; sk->e_cap = nc;
    }
    uint32_t id = sk->e_cnt++;
    memset(&sk->ents[id], 0, sizeof(RwSketchEntity));
    sk->ents[id].type = RW_ENT_LINE;
    sk->ents[id].p0 = p0; sk->ents[id].p1 = p1;
    return id;
}

static inline uint32_t rw_sketch_add_circle(RwSketch2D *sk, uint32_t center, double r) {
    if (sk->e_cnt >= sk->e_cap) {
        uint32_t nc = sk->e_cap ? sk->e_cap * 2 : 16;
        RwSketchEntity *ne = (RwSketchEntity *)realloc(sk->ents, (size_t)nc * sizeof(RwSketchEntity));
        if (!ne) return UINT32_MAX;
        sk->ents = ne; sk->e_cap = nc;
    }
    uint32_t id = sk->e_cnt++;
    memset(&sk->ents[id], 0, sizeof(RwSketchEntity));
    sk->ents[id].type = RW_ENT_CIRCLE;
    sk->ents[id].p0 = center; sk->ents[id].radius = r;
    return id;
}

static inline uint32_t rw_sketch_add_constraint(RwSketch2D *sk, RwConstraint c) {
    if (sk->c_cnt >= sk->c_cap) {
        uint32_t nc = sk->c_cap ? sk->c_cap * 2 : 16;
        RwConstraint *nc_arr = (RwConstraint *)realloc(sk->cons, (size_t)nc * sizeof(RwConstraint));
        if (!nc_arr) return UINT32_MAX;
        sk->cons = nc_arr; sk->c_cap = nc;
    }
    uint32_t id = sk->c_cnt++;
    sk->cons[id] = c;
    return id;
}

static inline int rw_sketch_eval_residuals(const RwSketch2D *sk, double *r, int max_r) {
    int m = 0;
    for (uint32_t i = 0; i < sk->c_cnt && m + 2 <= max_r; ++i) {
        const RwConstraint *c = &sk->cons[i];
        switch (c->type) {
            case RW_CON_FIXED:
                r[m++] = sk->pts[c->a].x - c->value;
                r[m++] = sk->pts[c->a].y - c->value2;
                break;
            case RW_CON_COINCIDENT:
                r[m++] = sk->pts[c->a].x - sk->pts[c->b].x;
                r[m++] = sk->pts[c->a].y - sk->pts[c->b].y;
                break;
            case RW_CON_HORIZONTAL:
                r[m++] = sk->pts[c->a].y - sk->pts[c->b].y;
                break;
            case RW_CON_VERTICAL:
                r[m++] = sk->pts[c->a].x - sk->pts[c->b].x;
                break;
            case RW_CON_PARALLEL: {
                RwVec2 u = rw_v2_sub(sk->pts[sk->ents[c->a].p1], sk->pts[sk->ents[c->a].p0]);
                RwVec2 v = rw_v2_sub(sk->pts[sk->ents[c->b].p1], sk->pts[sk->ents[c->b].p0]);
                r[m++] = u.x * v.y - u.y * v.x;
                break;
            }
            case RW_CON_PERPENDICULAR: {
                RwVec2 u = rw_v2_sub(sk->pts[sk->ents[c->a].p1], sk->pts[sk->ents[c->a].p0]);
                RwVec2 v = rw_v2_sub(sk->pts[sk->ents[c->b].p1], sk->pts[sk->ents[c->b].p0]);
                r[m++] = u.x * v.x + u.y * v.y;
                break;
            }
            case RW_CON_TANGENT_LINE_CIRCLE: {
                RwVec2 p0 = sk->pts[sk->ents[c->a].p0];
                RwVec2 p1 = sk->pts[sk->ents[c->a].p1];
                RwVec2 ctr = sk->pts[sk->ents[c->b].p0];
                double rad = sk->ents[c->b].radius;
                RwVec2 d = rw_v2_sub(p1, p0);
                double len = rw_v2_len(d);
                if (len < 1e-12) len = 1e-12;
                double dist = fabs((ctr.x - p0.x) * d.y - (ctr.y - p0.y) * d.x) / len;
                r[m++] = dist - rad;
                break;
            }
            case RW_CON_EQUAL_LENGTH: {
                double l0 = rw_v2_len(rw_v2_sub(sk->pts[sk->ents[c->a].p1], sk->pts[sk->ents[c->a].p0]));
                double l1 = rw_v2_len(rw_v2_sub(sk->pts[sk->ents[c->b].p1], sk->pts[sk->ents[c->b].p0]));
                r[m++] = l0 - l1;
                break;
            }
            case RW_CON_DISTANCE: {
                double dx = sk->pts[c->b].x - sk->pts[c->a].x;
                double dy = sk->pts[c->b].y - sk->pts[c->a].y;
                r[m++] = sqrt(dx * dx + dy * dy + 1e-18) - c->value;
                break;
            }
            case RW_CON_ANGLE: {
                RwVec2 u = rw_v2_norm(rw_v2_sub(sk->pts[sk->ents[c->a].p1], sk->pts[sk->ents[c->a].p0]));
                RwVec2 v = rw_v2_norm(rw_v2_sub(sk->pts[sk->ents[c->b].p1], sk->pts[sk->ents[c->b].p0]));
                double dot = rw_v2_dot(u, v);
                if (dot > 1.0) dot = 1.0;
                if (dot < -1.0) dot = -1.0;
                r[m++] = dot - cos(c->value);
                break;
            }
            case RW_CON_SYMMETRIC: {
                /* Midpoint of a,b lies on line c (points c->c, c->d) */
                RwVec2 mid = rw_v2_scale(rw_v2_add(sk->pts[c->a], sk->pts[c->b]), 0.5);
                RwVec2 p0 = sk->pts[c->c], p1 = sk->pts[c->d];
                RwVec2 d = rw_v2_sub(p1, p0);
                double len = rw_v2_len(d);
                if (len < 1e-12) len = 1e-12;
                r[m++] = ((mid.x - p0.x) * d.y - (mid.y - p0.y) * d.x) / len;
                /* Line a-b perpendicular to axis */
                RwVec2 ab = rw_v2_sub(sk->pts[c->b], sk->pts[c->a]);
                r[m++] = rw_v2_dot(ab, d) / len;
                break;
            }
        }
    }
    return m;
}

static inline int rw_solve_linear_system(int n, double *A, double *b, double *x) {
    /* Gaussian elimination with partial pivoting on n x n system A*x = b */
    for (int i = 0; i < n; ++i) {
        int piv = i;
        double maxv = fabs(A[i * n + i]);
        for (int k = i + 1; k < n; ++k) {
            double v = fabs(A[k * n + i]);
            if (v > maxv) { maxv = v; piv = k; }
        }
        if (maxv < 1e-14) return -1;
        if (piv != i) {
            for (int j = i; j < n; ++j) {
                double t = A[i * n + j]; A[i * n + j] = A[piv * n + j]; A[piv * n + j] = t;
            }
            double t = b[i]; b[i] = b[piv]; b[piv] = t;
        }
        double diag = A[i * n + i];
        for (int k = i + 1; k < n; ++k) {
            double f = A[k * n + i] / diag;
            A[k * n + i] = 0.0;
            for (int j = i + 1; j < n; ++j) A[k * n + j] -= f * A[i * n + j];
            b[k] -= f * b[i];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < n; ++j) s -= A[i * n + j] * x[j];
        x[i] = s / A[i * n + i];
    }
    return 0;
}

static inline int rw_numerical_rank(int m, int n, const double *J, double tol) {
    /* Compute rank of m x n matrix via Gaussian elimination on a copy */
    double *M = (double *)malloc((size_t)(m * n) * sizeof(double));
    if (!M) return 0;
    memcpy(M, J, (size_t)(m * n) * sizeof(double));
    int r = 0;
    for (int c = 0; c < n && r < m; ++c) {
        int piv = r;
        double best = fabs(M[r * n + c]);
        for (int i = r + 1; i < m; ++i) {
            double v = fabs(M[i * n + c]);
            if (v > best) { best = v; piv = i; }
        }
        if (best < tol) continue;
        if (piv != r) {
            for (int j = c; j < n; ++j) {
                double t = M[r * n + j]; M[r * n + j] = M[piv * n + j]; M[piv * n + j] = t;
            }
        }
        double d = M[r * n + c];
        for (int i = r + 1; i < m; ++i) {
            double f = M[i * n + c] / d;
            for (int j = c; j < n; ++j) M[i * n + j] -= f * M[r * n + j];
        }
        r++;
    }
    free(M);
    return r;
}

static inline RwSketchSolveResult rw_sketch_solve(RwSketch2D *sk, uint32_t max_iter, double tol) {
    RwSketchSolveResult res;
    memset(&res, 0, sizeof(res));
    int n = (int)(sk->p_cnt * 2);
    int max_m = (int)(sk->c_cnt * 2 + 4);
    if (n == 0 || sk->c_cnt == 0) {
        res.converged = 1; res.status = RW_DOF_UNDER; res.variables = n; res.dof = n;
        return res;
    }
    double *r = (double *)calloc((size_t)max_m, sizeof(double));
    double *rp = (double *)calloc((size_t)max_m, sizeof(double));
    double *rm = (double *)calloc((size_t)max_m, sizeof(double));
    double *J = (double *)calloc((size_t)(max_m * n), sizeof(double));
    double *JTJ = (double *)calloc((size_t)(n * n), sizeof(double));
    double *g = (double *)calloc((size_t)n, sizeof(double));
    double *dx = (double *)calloc((size_t)n, sizeof(double));
    double *saved = (double *)malloc((size_t)n * sizeof(double));

    double lambda = 1e-6;
    const double eps = 1e-7;
    int m = rw_sketch_eval_residuals(sk, r, max_m);
    double err2 = 0.0;
    for (int i = 0; i < m; ++i) err2 += r[i] * r[i];

    for (uint32_t it = 0; it < max_iter; ++it) {
        res.iterations = it;
        if (sqrt(err2) < tol) { res.converged = 1; break; }

        /* Central difference Jacobian */
        for (int j = 0; j < n; ++j) {
            double *coord = (j % 2 == 0) ? &sk->pts[j / 2].x : &sk->pts[j / 2].y;
            double old = *coord;
            *coord = old + eps; rw_sketch_eval_residuals(sk, rp, max_m);
            *coord = old - eps; rw_sketch_eval_residuals(sk, rm, max_m);
            *coord = old;
            for (int i = 0; i < m; ++i) J[i * n + j] = (rp[i] - rm[i]) / (2.0 * eps);
        }

        /* Normal equations (J^T J + lambda I) dx = -J^T r */
        memset(JTJ, 0, (size_t)(n * n) * sizeof(double));
        memset(g, 0, (size_t)n * sizeof(double));
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < m; ++k) g[i] -= J[k * n + i] * r[k];
            for (int j = i; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < m; ++k) s += J[k * n + i] * J[k * n + j];
                JTJ[i * n + j] = s;
                JTJ[j * n + i] = s;
            }
            JTJ[i * n + i] += lambda;
        }
        if (rw_solve_linear_system(n, JTJ, g, dx) != 0) {
            lambda *= 10.0;
            continue;
        }
        for (int j = 0; j < n; ++j) {
            saved[j] = (j % 2 == 0) ? sk->pts[j / 2].x : sk->pts[j / 2].y;
            double *coord = (j % 2 == 0) ? &sk->pts[j / 2].x : &sk->pts[j / 2].y;
            *coord += dx[j];
        }
        rw_sketch_eval_residuals(sk, rp, max_m);
        double nerr2 = 0.0;
        for (int i = 0; i < m; ++i) nerr2 += rp[i] * rp[i];
        if (nerr2 < err2) {
            err2 = nerr2;
            memcpy(r, rp, (size_t)m * sizeof(double));
            lambda *= 0.25;
            if (lambda < 1e-12) lambda = 1e-12;
        } else {
            for (int j = 0; j < n; ++j) {
                double *coord = (j % 2 == 0) ? &sk->pts[j / 2].x : &sk->pts[j / 2].y;
                *coord = saved[j];
            }
            lambda *= 10.0;
            if (lambda > 1e8) break;
        }
    }

    res.residual_norm = sqrt(err2);
    if (res.residual_norm <= tol) res.converged = 1;
    if (res.residual_norm < tol) res.converged = 1;
    res.variables = n;
    res.equations = m;
    res.rank = rw_numerical_rank(m, n, J, 1e-7);
    res.dof = n - res.rank;
    if (m > res.rank) res.status = RW_DOF_OVER;
    else if (res.dof == 0) res.status = RW_DOF_FULLY;
    else res.status = RW_DOF_UNDER;

    free(r); free(rp); free(rm); free(J); free(JTJ); free(g); free(dx); free(saved);
    return res;
}

/* ---------- 2D Profile Generators ---------- */
static inline int rw_profile_polygon(RwVec2 *out, int n, double radius, double rot_rad) {
    for (int i = 0; i < n; ++i) {
        double a = rot_rad + 2.0 * RW_PI * (double)i / (double)n;
        out[i] = rw_v2(radius * cos(a), radius * sin(a));
    }
    return n;
}

static inline int rw_profile_slot(RwVec2 *out, double length, double radius, int arc_segs) {
    int k = 0;
    double half = 0.5 * (length - 2.0 * radius);
    if (half < 0.0) half = 0.0;
    for (int i = 0; i <= arc_segs; ++i) {
        double a = -0.5 * RW_PI + RW_PI * (double)i / (double)arc_segs;
        out[k++] = rw_v2(half + radius * cos(a), radius * sin(a));
    }
    for (int i = 0; i <= arc_segs; ++i) {
        double a = 0.5 * RW_PI + RW_PI * (double)i / (double)arc_segs;
        out[k++] = rw_v2(-half + radius * cos(a), radius * sin(a));
    }
    return k;
}

static inline int rw_profile_naca4(RwVec2 *out, int m_digit, int p_digit, int t_digit, double chord, int n_per_side) {
    double m = (double)m_digit * 0.01;
    double p = (double)p_digit * 0.1;
    double t = (double)t_digit * 0.01;
    int k = 0;
    for (int i = n_per_side; i >= 0; --i) {
        double beta = RW_PI * (double)i / (double)n_per_side;
        double x = 0.5 * (1.0 - cos(beta));
        double yt = 5.0 * t * (0.2969 * sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x - 0.1036 * x * x * x * x);
        double yc = 0.0, dyc = 0.0;
        if (m > 0.0 && p > 0.0) {
            if (x < p) {
                yc = (m / (p * p)) * (2.0 * p * x - x * x);
                dyc = (2.0 * m / (p * p)) * (p - x);
            } else {
                yc = (m / ((1.0 - p) * (1.0 - p))) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x);
                dyc = (2.0 * m / ((1.0 - p) * (1.0 - p))) * (p - x);
            }
        }
        double th = atan(dyc);
        out[k++] = rw_v2((x - yt * sin(th)) * chord, (yc + yt * cos(th)) * chord);
    }
    for (int i = 1; i < n_per_side; ++i) {
        double beta = RW_PI * (double)i / (double)n_per_side;
        double x = 0.5 * (1.0 - cos(beta));
        double yt = 5.0 * t * (0.2969 * sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x * x * x - 0.1036 * x * x * x * x);
        double yc = 0.0, dyc = 0.0;
        if (m > 0.0 && p > 0.0) {
            if (x < p) {
                yc = (m / (p * p)) * (2.0 * p * x - x * x);
                dyc = (2.0 * m / (p * p)) * (p - x);
            } else {
                yc = (m / ((1.0 - p) * (1.0 - p))) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x);
                dyc = (2.0 * m / ((1.0 - p) * (1.0 - p))) * (p - x);
            }
        }
        double th = atan(dyc);
        out[k++] = rw_v2((x + yt * sin(th)) * chord, (yc - yt * cos(th)) * chord);
    }
    return k;
}

static inline int rw_profile_involute_gear(RwVec2 *out, int teeth, double module_mm, double pressure_deg, int pts_per_flank) {
    double rp = 0.5 * module_mm * (double)teeth;
    double ra = rp + module_mm;
    double rf = rp - 1.25 * module_mm;
    double alpha = pressure_deg * RW_DEG2RAD;
    double rb = rp * cos(alpha);
    double inv_a = tan(alpha) - alpha;
    double pitch_ang = 2.0 * RW_PI / (double)teeth;
    double half_tooth = pitch_ang * 0.25 + inv_a;
    int k = 0;

    for (int z = 0; z < teeth; ++z) {
        double base_ang = (double)z * pitch_ang;
        /* Root start */
        out[k++] = rw_v2(rf * cos(base_ang - half_tooth), rf * sin(base_ang - half_tooth));
        /* Rising involute flank */
        for (int i = 0; i <= pts_per_flank; ++i) {
            double r_start = (rb > rf) ? rb : rf;
            double r = r_start + (ra - r_start) * (double)i / (double)pts_per_flank;
            double t = (r > rb) ? sqrt((r * r) / (rb * rb) - 1.0) : 0.0;
            double inv_t = t - atan(t);
            double ang = base_ang - half_tooth + inv_t;
            out[k++] = rw_v2(r * cos(ang), r * sin(ang));
        }
        /* Falling involute flank */
        for (int i = pts_per_flank; i >= 0; --i) {
            double r_start = (rb > rf) ? rb : rf;
            double r = r_start + (ra - r_start) * (double)i / (double)pts_per_flank;
            double t = (r > rb) ? sqrt((r * r) / (rb * rb) - 1.0) : 0.0;
            double inv_t = t - atan(t);
            double ang = base_ang + half_tooth - inv_t;
            out[k++] = rw_v2(r * cos(ang), r * sin(ang));
        }
        /* Root end */
        out[k++] = rw_v2(rf * cos(base_ang + half_tooth), rf * sin(base_ang + half_tooth));
    }
    return k;
}

/* ============================================================================
 * 2. FULL 3D SOLID & SURFACE FEATURE ENGINE
 * ============================================================================ */

static inline double rw_poly_signed_area(const RwVec2 *pts, int n) {
    double a = 0.0;
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        a += pts[i].x * pts[j].y - pts[j].x * pts[i].y;
    }
    return 0.5 * a;
}

/* Exact closed 2-manifold box */
static inline void rw_box(RwMesh *m, RwVec3 center, RwVec3 size, float r, float g, float b) {
    double hx = 0.5 * size.x, hy = 0.5 * size.y, hz = 0.5 * size.z;
    uint32_t v0 = rw_mesh_add_vert(m, rw_v3(center.x - hx, center.y - hy, center.z - hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x + hx, center.y - hy, center.z - hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x + hx, center.y + hy, center.z - hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x - hx, center.y + hy, center.z - hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x - hx, center.y - hy, center.z + hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x + hx, center.y - hy, center.z + hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x + hx, center.y + hy, center.z + hz), r, g, b, 1.0f);
    rw_mesh_add_vert(m, rw_v3(center.x - hx, center.y + hy, center.z + hz), r, g, b, 1.0f);
    const uint32_t f[12][3] = {
        {0,2,1},{0,3,2}, {4,5,6},{4,6,7},
        {0,1,5},{0,5,4}, {2,3,7},{2,7,6},
        {0,4,7},{0,7,3}, {1,2,6},{1,6,5}
    };
    for (int i = 0; i < 12; ++i) rw_mesh_add_tri(m, v0 + f[i][0], v0 + f[i][1], v0 + f[i][2]);
    rw_mesh_recompute_normals(m);
}

/* Extrude closed CCW 2D profile with optional midplane and draft angle */
static inline void rw_extrude(RwMesh *m, const RwVec2 *profile, int n, double height,
                              int midplane, double draft_deg, float r, float g, float b) {
    if (n < 3) return;
    double z0 = midplane ? -0.5 * height : 0.0;
    double z1 = midplane ?  0.5 * height : height;
    double scale_top = 1.0 - (height * tan(draft_deg * RW_DEG2RAD)) / 20.0;
    if (scale_top < 0.1) scale_top = 0.1;

    RwVec2 ctr = rw_v2(0, 0);
    for (int i = 0; i < n; ++i) ctr = rw_v2_add(ctr, profile[i]);
    ctr = rw_v2_scale(ctr, 1.0 / (double)n);

    int ccw = rw_poly_signed_area(profile, n) >= 0.0;
    uint32_t base_bot = m->v_cnt;
    for (int i = 0; i < n; ++i) {
        int idx = ccw ? i : (n - 1 - i);
        rw_mesh_add_vert(m, rw_v3(profile[idx].x, profile[idx].y, z0), r, g, b, 1.0f);
    }
    uint32_t base_top = m->v_cnt;
    for (int i = 0; i < n; ++i) {
        int idx = ccw ? i : (n - 1 - i);
        RwVec2 d = rw_v2_sub(profile[idx], ctr);
        RwVec2 pt = rw_v2_add(ctr, rw_v2_scale(d, scale_top));
        rw_mesh_add_vert(m, rw_v3(pt.x, pt.y, z1), r, g, b, 1.0f);
    }
    /* Side walls */
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        rw_mesh_add_tri(m, base_bot + i, base_bot + j, base_top + j);
        rw_mesh_add_tri(m, base_bot + i, base_top + j, base_top + i);
    }
    /* Watertight center-fan endcaps */
    uint32_t c_bot = rw_mesh_add_vert(m, rw_v3(ctr.x, ctr.y, z0), r, g, b, 1.0f);
    uint32_t c_top = rw_mesh_add_vert(m, rw_v3(ctr.x, ctr.y, z1), r, g, b, 1.0f);
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        rw_mesh_add_tri(m, c_bot, base_bot + j, base_bot + i);
        rw_mesh_add_tri(m, c_top, base_top + i, base_top + j);
    }
    rw_mesh_recompute_normals(m);
}

/* Revolve 2D profile (x=radius > 0, y=z) around Z axis */
static inline void rw_revolve(RwMesh *m, const RwVec2 *profile, int n, double angle_rad,
                              int segs, float r, float g, float b) {
    if (n < 3 || segs < 3) return;
    int full = fabs(angle_rad - 2.0 * RW_PI) < 1e-6;
    int rings = full ? segs : (segs + 1);
    uint32_t base = m->v_cnt;
    for (int s = 0; s < rings; ++s) {
        double a = angle_rad * (double)s / (double)segs;
        double ca = cos(a), sa = sin(a);
        for (int i = 0; i < n; ++i) {
            double rad = profile[i].x;
            if (rad < 1e-4) rad = 1e-4;
            rw_mesh_add_vert(m, rw_v3(rad * ca, rad * sa, profile[i].y), r, g, b, 1.0f);
        }
    }
    int wrap_s = full ? segs : segs;
    for (int s = 0; s < wrap_s; ++s) {
        int sn = full ? ((s + 1) % segs) : (s + 1);
        for (int i = 0; i < n; ++i) {
            int in = (i + 1) % n;
            uint32_t a = base + (uint32_t)(s * n + i);
            uint32_t b0 = base + (uint32_t)(s * n + in);
            uint32_t c = base + (uint32_t)(sn * n + in);
            uint32_t d = base + (uint32_t)(sn * n + i);
            rw_mesh_add_tri(m, a, b0, c);
            rw_mesh_add_tri(m, a, c, d);
        }
    }
    if (!full) {
        RwVec2 ctr = rw_v2(0, 0);
        for (int i = 0; i < n; ++i) ctr = rw_v2_add(ctr, profile[i]);
        ctr = rw_v2_scale(ctr, 1.0 / (double)n);
        uint32_t c0 = rw_mesh_add_vert(m, rw_v3(ctr.x, 0.0, ctr.y), r, g, b, 1.0f);
        uint32_t c1 = rw_mesh_add_vert(m, rw_v3(ctr.x * cos(angle_rad), ctr.x * sin(angle_rad), ctr.y), r, g, b, 1.0f);
        for (int i = 0; i < n; ++i) {
            int in = (i + 1) % n;
            rw_mesh_add_tri(m, c0, base + in, base + i);
            rw_mesh_add_tri(m, c1, base + (uint32_t)(segs * n + i), base + (uint32_t)(segs * n + in));
        }
    }
    rw_mesh_recompute_normals(m);
}

/* Loft across M sections with cubic Hermite/C2-like Catmull-Rom interpolation + watertight caps */
static inline void rw_loft(RwMesh *m, const RwVec3 *sections, int m_sections, int n_pts,
                           int interp_steps, float r, float g, float b) {
    if (m_sections < 2 || n_pts < 3) return;
    int total_rings = (m_sections - 1) * interp_steps + 1;
    uint32_t base = m->v_cnt;
    for (int s = 0; s < m_sections - 1; ++s) {
        int steps = (s == m_sections - 2) ? (interp_steps + 1) : interp_steps;
        int s0 = (s > 0) ? s - 1 : s;
        int s3 = (s + 2 < m_sections) ? s + 2 : s + 1;
        for (int k = 0; k < steps; ++k) {
            double t = (double)k / (double)interp_steps;
            double t2 = t * t, t3 = t2 * t;
            for (int i = 0; i < n_pts; ++i) {
                RwVec3 p0 = sections[s0 * n_pts + i];
                RwVec3 p1 = sections[s * n_pts + i];
                RwVec3 p2 = sections[(s + 1) * n_pts + i];
                RwVec3 p3 = sections[s3 * n_pts + i];
                RwVec3 pt;
                pt.x = 0.5 * ((2 * p1.x) + (-p0.x + p2.x) * t + (2*p0.x - 5*p1.x + 4*p2.x - p3.x) * t2 + (-p0.x + 3*p1.x - 3*p2.x + p3.x) * t3);
                pt.y = 0.5 * ((2 * p1.y) + (-p0.y + p2.y) * t + (2*p0.y - 5*p1.y + 4*p2.y - p3.y) * t2 + (-p0.y + 3*p1.y - 3*p2.y + p3.y) * t3);
                pt.z = 0.5 * ((2 * p1.z) + (-p0.z + p2.z) * t + (2*p0.z - 5*p1.z + 4*p2.z - p3.z) * t2 + (-p0.z + 3*p1.z - 3*p2.z + p3.z) * t3);
                rw_mesh_add_vert(m, pt, r, g, b, 1.0f);
            }
        }
    }
    for (int ring = 0; ring < total_rings - 1; ++ring) {
        for (int i = 0; i < n_pts; ++i) {
            int j = (i + 1) % n_pts;
            uint32_t a = base + (uint32_t)(ring * n_pts + i);
            uint32_t b0 = base + (uint32_t)(ring * n_pts + j);
            uint32_t c = base + (uint32_t)((ring + 1) * n_pts + j);
            uint32_t d = base + (uint32_t)((ring + 1) * n_pts + i);
            rw_mesh_add_tri(m, a, b0, c);
            rw_mesh_add_tri(m, a, c, d);
        }
    }
    RwVec3 c_start = rw_v3(0, 0, 0), c_end = rw_v3(0, 0, 0);
    for (int i = 0; i < n_pts; ++i) {
        c_start = rw_v3_add(c_start, m->pos[base + i]);
        c_end = rw_v3_add(c_end, m->pos[base + (uint32_t)((total_rings - 1) * n_pts + i)]);
    }
    c_start = rw_v3_scale(c_start, 1.0 / (double)n_pts);
    c_end = rw_v3_scale(c_end, 1.0 / (double)n_pts);
    uint32_t cs = rw_mesh_add_vert(m, c_start, r, g, b, 1.0f);
    uint32_t ce = rw_mesh_add_vert(m, c_end, r, g, b, 1.0f);
    for (int i = 0; i < n_pts; ++i) {
        int j = (i + 1) % n_pts;
        rw_mesh_add_tri(m, cs, base + j, base + i);
        uint32_t eb = base + (uint32_t)((total_rings - 1) * n_pts);
        rw_mesh_add_tri(m, ce, eb + i, eb + j);
    }
    rw_mesh_recompute_normals(m);
}

/* Sweep 2D profile along 3D path with twist & scale (Frenet-Serret frame) */
static inline void rw_sweep(RwMesh *m, const RwVec2 *profile, int n_pts,
                            const RwVec3 *path, int path_len,
                            double twist_rad, double end_scale,
                            float r, float g, float b) {
    if (n_pts < 3 || path_len < 2) return;
    uint32_t base = m->v_cnt;
    RwVec3 prev_n = rw_v3(1, 0, 0);
    for (int k = 0; k < path_len; ++k) {
        double u = (double)k / (double)(path_len - 1);
        RwVec3 t;
        if (k == 0) t = rw_v3_norm(rw_v3_sub(path[1], path[0]));
        else if (k == path_len - 1) t = rw_v3_norm(rw_v3_sub(path[k], path[k - 1]));
        else t = rw_v3_norm(rw_v3_sub(path[k + 1], path[k - 1]));

        RwVec3 n = rw_v3_sub(prev_n, rw_v3_scale(t, rw_v3_dot(prev_n, t)));
        if (rw_v3_len(n) < 1e-4) {
            RwVec3 up = fabs(t.z) < 0.9 ? rw_v3(0, 0, 1) : rw_v3(0, 1, 0);
            n = rw_v3_norm(rw_v3_cross(up, t));
        } else n = rw_v3_norm(n);
        prev_n = n;
        RwVec3 bn = rw_v3_norm(rw_v3_cross(t, n));

        double ang = twist_rad * u;
        double ca = cos(ang), sa = sin(ang);
        double sc = 1.0 + (end_scale - 1.0) * u;
        for (int i = 0; i < n_pts; ++i) {
            double px = (profile[i].x * ca - profile[i].y * sa) * sc;
            double py = (profile[i].x * sa + profile[i].y * ca) * sc;
            RwVec3 wp = rw_v3_add(path[k], rw_v3_add(rw_v3_scale(n, px), rw_v3_scale(bn, py)));
            rw_mesh_add_vert(m, wp, r, g, b, 1.0f);
        }
    }
    for (int k = 0; k < path_len - 1; ++k) {
        for (int i = 0; i < n_pts; ++i) {
            int j = (i + 1) % n_pts;
            uint32_t a = base + (uint32_t)(k * n_pts + i);
            uint32_t b0 = base + (uint32_t)(k * n_pts + j);
            uint32_t c = base + (uint32_t)((k + 1) * n_pts + j);
            uint32_t d = base + (uint32_t)((k + 1) * n_pts + i);
            rw_mesh_add_tri(m, a, b0, c);
            rw_mesh_add_tri(m, a, c, d);
        }
    }
    uint32_t cs = rw_mesh_add_vert(m, path[0], r, g, b, 1.0f);
    uint32_t ce = rw_mesh_add_vert(m, path[path_len - 1], r, g, b, 1.0f);
    for (int i = 0; i < n_pts; ++i) {
        int j = (i + 1) % n_pts;
        rw_mesh_add_tri(m, cs, base + j, base + i);
        uint32_t eb = base + (uint32_t)((path_len - 1) * n_pts);
        rw_mesh_add_tri(m, ce, eb + i, eb + j);
    }
    rw_mesh_recompute_normals(m);
}

/* Frenet-Serret helical coil spring */
static inline void rw_spring_solid(RwMesh *m, double coil_r, double wire_r, double pitch,
                                   double turns, int path_segs, int ring_segs,
                                   float r, float g, float b) {
    RwVec3 *path = (RwVec3 *)malloc((size_t)(path_segs + 1) * sizeof(RwVec3));
    RwVec2 *prof = (RwVec2 *)malloc((size_t)ring_segs * sizeof(RwVec2));
    if (!path || !prof) { free(path); free(prof); return; }
    for (int i = 0; i <= path_segs; ++i) {
        double u = (double)i / (double)path_segs;
        double a = 2.0 * RW_PI * turns * u;
        path[i] = rw_v3(coil_r * cos(a), coil_r * sin(a), pitch * turns * u);
    }
    rw_profile_polygon(prof, ring_segs, wire_r, 0.0);
    rw_sweep(m, prof, ring_segs, path, path_segs + 1, 0.0, 1.0, r, g, b);
    free(path); free(prof);
}

/* Exact involute spur/helical gear extruded watertight solid */
static inline void rw_gear_solid(RwMesh *m, int teeth, double module_mm, double pressure_deg,
                                 double face_width, double helix_deg, float r, float g, float b) {
    int max_pts = teeth * (2 * 4 + 4);
    RwVec2 *prof = (RwVec2 *)malloc((size_t)max_pts * sizeof(RwVec2));
    if (!prof) return;
    int n = rw_profile_involute_gear(prof, teeth, module_mm, pressure_deg, 3);
    int layers = (fabs(helix_deg) > 1e-3) ? 8 : 2;
    RwVec3 *path = (RwVec3 *)malloc((size_t)layers * sizeof(RwVec3));
    if (!path) { free(prof); return; }
    for (int i = 0; i < layers; ++i) {
        path[i] = rw_v3(0.0, 0.0, face_width * (double)i / (double)(layers - 1));
    }
    double rp = 0.5 * module_mm * (double)teeth;
    double twist = (rp > 1e-6) ? (face_width * tan(helix_deg * RW_DEG2RAD) / rp) : 0.0;
    if (fabs(helix_deg) < 1e-3) {
        rw_extrude(m, prof, n, face_width, 0, 0.0, r, g, b);
    } else {
        rw_sweep(m, prof, n, path, layers, twist, 1.0, r, g, b);
    }
    free(path); free(prof);
}

/* Shell hollowing (adds inward-offset reversed cavity to closed mesh) */
static inline void rw_shell(RwMesh *m, double thickness) {
    if (m->v_cnt == 0 || m->t_cnt == 0) return;
    rw_mesh_recompute_normals(m);
    uint32_t orig_v = m->v_cnt;
    uint32_t orig_t = m->t_cnt;
    for (uint32_t i = 0; i < orig_v; ++i) {
        RwVec3 ip = rw_v3_sub(m->pos[i], rw_v3_scale(m->norm[i], thickness));
        rw_mesh_add_vert(m, ip, m->rgba4[i * 4], m->rgba4[i * 4 + 1], m->rgba4[i * 4 + 2], 1.0f);
    }
    for (uint32_t t = 0; t < orig_t; ++t) {
        rw_mesh_add_tri(m,
            orig_v + m->tris[t][0],
            orig_v + m->tris[t][2],
            orig_v + m->tris[t][1]);
    }
    rw_mesh_recompute_normals(m);
}

/* Bicubic rational Bezier/NURBS patch thickened to watertight solid */
static inline double rw_bernstein3(int i, double t) {
    double it = 1.0 - t;
    if (i == 0) return it * it * it;
    if (i == 1) return 3.0 * t * it * it;
    if (i == 2) return 3.0 * t * t * it;
    return t * t * t;
}

static inline void rw_nurbs_patch_thicken(RwMesh *m, const RwVec3 *ctrl16, const double *w16,
                                          int nu, int nv, double thickness, float r, float g, float b) {
    int rows = nu + 1, cols = nv + 1;
    uint32_t top_base = m->v_cnt;
    for (int i = 0; i < rows; ++i) {
        double u = (double)i / (double)nu;
        for (int j = 0; j < cols; ++j) {
            double v = (double)j / (double)nv;
            RwVec3 num = rw_v3(0, 0, 0);
            double den = 0.0;
            for (int a = 0; a < 4; ++a) {
                double bu = rw_bernstein3(a, u);
                for (int c = 0; c < 4; ++c) {
                    double bv = rw_bernstein3(c, v);
                    double bw = bu * bv * w16[a * 4 + c];
                    num = rw_v3_add(num, rw_v3_scale(ctrl16[a * 4 + c], bw));
                    den += bw;
                }
            }
            RwVec3 p = (fabs(den) > 1e-12) ? rw_v3_scale(num, 1.0 / den) : num;
            rw_mesh_add_vert(m, p, r, g, b, 1.0f);
        }
    }
    uint32_t bot_base = m->v_cnt;
    for (int i = 0; i < rows * cols; ++i) {
        RwVec3 p = m->pos[top_base + i];
        rw_mesh_add_vert(m, rw_v3(p.x, p.y, p.z - thickness), r, g, b, 1.0f);
    }
    for (int i = 0; i < nu; ++i) {
        for (int j = 0; j < nv; ++j) {
            uint32_t a = top_base + (uint32_t)(i * cols + j);
            uint32_t b0 = a + 1;
            uint32_t c = a + (uint32_t)cols + 1;
            uint32_t d = a + (uint32_t)cols;
            rw_mesh_add_tri(m, a, b0, c);
            rw_mesh_add_tri(m, a, c, d);
            uint32_t ba = bot_base + (uint32_t)(i * cols + j);
            rw_mesh_add_tri(m, ba, ba + (uint32_t)cols + 1, ba + 1);
            rw_mesh_add_tri(m, ba, ba + (uint32_t)cols, ba + (uint32_t)cols + 1);
        }
    }
    /* Stitch 4 perimeter skirts for watertightness */
    for (int j = 0; j < nv; ++j) {
        rw_mesh_add_tri(m, top_base + j, bot_base + j, bot_base + j + 1);
        rw_mesh_add_tri(m, top_base + j, bot_base + j + 1, top_base + j + 1);
        uint32_t tr = top_base + (uint32_t)(nu * cols + j);
        uint32_t br = bot_base + (uint32_t)(nu * cols + j);
        rw_mesh_add_tri(m, tr, tr + 1, br + 1);
        rw_mesh_add_tri(m, tr, br + 1, br);
    }
    for (int i = 0; i < nu; ++i) {
        uint32_t tl = top_base + (uint32_t)(i * cols);
        uint32_t bl = bot_base + (uint32_t)(i * cols);
        rw_mesh_add_tri(m, tl, tl + cols, bl + cols);
        rw_mesh_add_tri(m, tl, bl + cols, bl);
        uint32_t tr = top_base + (uint32_t)(i * cols + nv);
        uint32_t br = bot_base + (uint32_t)(i * cols + nv);
        rw_mesh_add_tri(m, tr, br, br + cols);
        rw_mesh_add_tri(m, tr, br + cols, tr + cols);
    }
    rw_mesh_recompute_normals(m);
}

/* ---------- Hybrid SDF Blends, Hole Wizard & TPMS Lattice ---------- */
static inline double rw_sdf_sadd(double a, double b, double k) {
    double h = 0.5 + 0.5 * (b - a) / (k > 1e-9 ? k : 1e-9);
    if (h < 0.0) h = 0.0; else if (h > 1.0) h = 1.0;
    return (b * (1.0 - h) + a * h) - k * h * (1.0 - h);
}
static inline double rw_sdf_scut(double a, double b, double k) { return -rw_sdf_sadd(-a, b, k); }
static inline double rw_sdf_cadd(double a, double b, double k) {
    double m = a < b ? a : b;
    double c = (a + b - k) * 0.7071067811865475;
    return m < c ? m : c;
}
static inline double rw_sdf_ccut(double a, double b, double k) { return -rw_sdf_cadd(-a, b, k); }

static inline double rw_sdf_hole_wizard(RwVec3 p, RwVec3 origin, double d_bore, double d_head,
                                        double h_head, double depth, int is_csink) {
    double rx = p.x - origin.x, ry = p.y - origin.y;
    double r = sqrt(rx * rx + ry * ry);
    double z = origin.z - p.z;
    if (z < 0.0) return 1e6;
    double rad = 0.5 * d_bore;
    if (z < h_head) {
        rad = is_csink ? (0.5 * d_head - (0.5 * (d_head - d_bore)) * (z / (h_head > 1e-9 ? h_head : 1e-9)))
                       : (0.5 * d_head);
    }
    double d_cyl = r - rad;
    double d_z = (z - depth);
    return (d_cyl > d_z) ? d_cyl : d_z;
}

typedef enum { RW_TPMS_GYROID = 0, RW_TPMS_SCHWARZ_P, RW_TPMS_DIAMOND } RwTpmsType;

static inline double rw_sdf_tpms(RwVec3 p, RwTpmsType type, double cell_mm, double wall_mm) {
    double w = 2.0 * RW_PI / (cell_mm > 1e-6 ? cell_mm : 10.0);
    double x = p.x * w, y = p.y * w, z = p.z * w;
    double f = 0.0;
    if (type == RW_TPMS_GYROID) {
        f = sin(x)*cos(y) + sin(y)*cos(z) + sin(z)*cos(x);
    } else if (type == RW_TPMS_SCHWARZ_P) {
        f = cos(x) + cos(y) + cos(z);
    } else {
        f = sin(x)*sin(y)*sin(z) + sin(x)*cos(y)*cos(z) + cos(x)*sin(y)*cos(z) + cos(x)*cos(y)*sin(z);
    }
    return fabs(f) / w - 0.5 * wall_mm;
}

/* ---------- Linear / Circular Pattern & Mirror ---------- */
static inline void rw_pattern_linear(RwMesh *dst, const RwMesh *src, RwVec3 step, int count) {
    for (int i = 0; i < count; ++i) {
        RwMat4 tf = rw_mat4_translate(step.x * i, step.y * i, step.z * i);
        rw_mesh_append(dst, src, tf, 0);
    }
    rw_mesh_recompute_normals(dst);
}

static inline void rw_pattern_circular(RwMesh *dst, const RwMesh *src, RwVec3 axis, int count) {
    for (int i = 0; i < count; ++i) {
        double ang = 2.0 * RW_PI * (double)i / (double)count;
        RwMat4 tf = rw_mat4_rotate_axis(axis, ang);
        rw_mesh_append(dst, src, tf, 0);
    }
    rw_mesh_recompute_normals(dst);
}

static inline void rw_mirror_mesh(RwMesh *dst, const RwMesh *src, int axis /*0=X,1=Y,2=Z*/) {
    RwMat4 tf = rw_mat4_identity();
    tf.m[axis * 4 + axis] = -1.0;
    rw_mesh_append(dst, src, tf, 1); /* flip winding for outward normals */
    rw_mesh_recompute_normals(dst);
}

/* ============================================================================
 * 3. SHEET METAL (rw_sheet_metal)
 * ============================================================================ */

typedef struct {
    double length;
    double angle_deg;
    double bend_radius;
} RwFlange;

typedef struct {
    double thickness;
    double k_factor; /* [0.25, 0.50] */
    double width;
    double base_length;
    RwFlange flanges[8];
    int flange_cnt;
} RwSheetMetalDef;

typedef struct {
    double total_flat_length;
    double width;
    double bend_allowances[8];
    double bend_lines_x[8];
    int bend_cnt;
} RwFlatPattern;

static inline double rw_bend_allowance(double theta_rad, double radius, double k_factor, double thickness) {
    return theta_rad * (radius + k_factor * thickness);
}

static inline void rw_sheet_metal_build(const RwSheetMetalDef *def, RwMesh *out_3d, RwFlatPattern *out_flat) {
    rw_mesh_init(out_3d, "sheet_metal");
    double t = def->thickness;
    double w = def->width;
    double k = def->k_factor;
    if (k < 0.25) k = 0.25;
    if (k > 0.50) k = 0.50;

    memset(out_flat, 0, sizeof(*out_flat));
    out_flat->width = w;

    double cur_x = def->base_length;
    out_flat->total_flat_length = def->base_length;

    /* 3D base flange */
    rw_box(out_3d, rw_v3(0.5 * def->base_length, 0.0, 0.5 * t), rw_v3(def->base_length, w, t), 0.72f, 0.78f, 0.85f);

    RwVec3 cursor = rw_v3(def->base_length, 0.0, 0.0);
    double cum_ang = 0.0;
    for (int i = 0; i < def->flange_cnt && i < 8; ++i) {
        const RwFlange *fl = &def->flanges[i];
        double th = fl->angle_deg * RW_DEG2RAD;
        double ba = rw_bend_allowance(fabs(th), fl->bend_radius, k, t);
        out_flat->bend_allowances[i] = ba;
        out_flat->bend_lines_x[i] = cur_x + 0.5 * ba;
        out_flat->bend_cnt++;
        cur_x += ba + fl->length;
        out_flat->total_flat_length = cur_x;

        /* Append 3D rotated flange segment */
        cum_ang += th;
        RwMesh seg;
        rw_mesh_init(&seg, "flange");
        rw_box(&seg, rw_v3(0.5 * fl->length, 0.0, 0.5 * t), rw_v3(fl->length, w, t), 0.72f, 0.78f, 0.85f);
        RwMat4 tf = rw_mat4_mul(
            rw_mat4_translate(cursor.x, cursor.y, cursor.z),
            rw_mat4_rotate_axis(rw_v3(0, 1, 0), -cum_ang)
        );
        rw_mesh_append(out_3d, &seg, tf, 0);
        rw_mesh_free(&seg);
        cursor.x += fl->length * cos(cum_ang);
        cursor.z += fl->length * sin(cum_ang);
    }
    rw_mesh_recompute_normals(out_3d);
}

static inline int rw_flat_pattern_export_svg(const RwFlatPattern *fp, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    double pad = 20.0;
    fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"%.1f %.1f %.1f %.1f\">\n",
            -pad, -pad, fp->total_flat_length + 2 * pad, fp->width + 2 * pad);
    fprintf(f, "  <rect x=\"0\" y=\"0\" width=\"%.3f\" height=\"%.3f\" fill=\"none\" stroke=\"#000\" stroke-width=\"0.5\"/>\n",
            fp->total_flat_length, fp->width);
    for (int i = 0; i < fp->bend_cnt; ++i) {
        fprintf(f, "  <line x1=\"%.3f\" y1=\"0\" x2=\"%.3f\" y2=\"%.3f\" stroke=\"#d00\" stroke-dasharray=\"4,2\" stroke-width=\"0.4\"/>\n",
                fp->bend_lines_x[i], fp->bend_lines_x[i], fp->width);
    }
    fprintf(f, "</svg>\n");
    fclose(f);
    return 0;
}

static inline int rw_flat_pattern_export_dxf(const RwFlatPattern *fp, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    fprintf(f, "0\nSECTION\n2\nENTITIES\n");
    double x1 = fp->total_flat_length, y1 = fp->width;
    double pts[4][4] = {{0,0,x1,0},{x1,0,x1,y1},{x1,y1,0,y1},{0,y1,0,0}};
    for (int i = 0; i < 4; ++i) {
        fprintf(f, "0\nLINE\n8\nOUTLINE\n10\n%.3f\n20\n%.3f\n30\n0.0\n11\n%.3f\n21\n%.3f\n31\n0.0\n",
                pts[i][0], pts[i][1], pts[i][2], pts[i][3]);
    }
    for (int i = 0; i < fp->bend_cnt; ++i) {
        fprintf(f, "0\nLINE\n8\nBEND\n10\n%.3f\n20\n0.0\n30\n0.0\n11\n%.3f\n21\n%.3f\n31\n0.0\n",
                fp->bend_lines_x[i], fp->bend_lines_x[i], y1);
    }
    fprintf(f, "0\nENDSEC\n0\nEOF\n");
    fclose(f);
    return 0;
}

/* ============================================================================
 * 4. WELDMENTS (rw_weldment)
 * ============================================================================ */

typedef enum {
    RW_PROF_RHS_RECT_TUBE = 0,
    RW_PROF_I_BEAM,
    RW_PROF_C_CHANNEL,
    RW_PROF_L_ANGLE,
    RW_PROF_ROUND_PIPE
} RwProfileType;

typedef struct {
    RwVec3 p0, p1;
    RwProfileType profile;
    double dim_a, dim_b, thickness;
} RwWeldMember;

typedef struct {
    RwProfileType profile;
    int count;
    double total_length_mm;
    double total_mass_g;
} RwCutListEntry;

static inline double rw_profile_area_mm2(RwProfileType p, double a, double b, double t) {
    switch (p) {
        case RW_PROF_RHS_RECT_TUBE: return a * b - (a - 2*t) * (b - 2*t);
        case RW_PROF_I_BEAM:        return 2.0 * a * t + (b - 2*t) * t;
        case RW_PROF_C_CHANNEL:     return 2.0 * a * t + (b - 2*t) * t;
        case RW_PROF_L_ANGLE:       return (a + b - t) * t;
        case RW_PROF_ROUND_PIPE:    return RW_PI * (a * a - (a - t) * (a - t));
    }
    return a * b;
}

static inline int rw_weldment_build(const RwWeldMember *members, int count, double density_kg_m3,
                                    double trim_clearance_mm, RwMesh *out_mesh,
                                    RwCutListEntry cut_list[5]) {
    rw_mesh_init(out_mesh, "weldment");
    memset(cut_list, 0, 5 * sizeof(RwCutListEntry));
    for (int p = 0; p < 5; ++p) cut_list[p].profile = (RwProfileType)p;
    for (int i = 0; i < count; ++i) {
        const RwWeldMember *mb = &members[i];
        RwVec3 d = rw_v3_sub(mb->p1, mb->p0);
        double len = rw_v3_len(d);
        double cut_len = len - 2.0 * trim_clearance_mm;
        if (cut_len < 1.0) cut_len = len;
        double area = rw_profile_area_mm2(mb->profile, mb->dim_a, mb->dim_b, mb->thickness);
        double mass_g = area * cut_len * (density_kg_m3 * 1e-6);

        cut_list[mb->profile].count++;
        cut_list[mb->profile].total_length_mm += cut_len;
        cut_list[mb->profile].total_mass_g += mass_g;

        RwVec3 mid = rw_v3_scale(rw_v3_add(mb->p0, mb->p1), 0.5);
        RwVec3 sz = rw_v3(
            fabs(d.x) > fabs(d.y) && fabs(d.x) > fabs(d.z) ? cut_len : mb->dim_a,
            fabs(d.y) >= fabs(d.x) && fabs(d.y) > fabs(d.z) ? cut_len : mb->dim_b,
            fabs(d.z) >= fabs(d.x) && fabs(d.z) >= fabs(d.y) ? cut_len : mb->dim_b
        );
        rw_box(out_mesh, mid, sz, 0.45f, 0.50f, 0.56f);
    }
    return count;
}

/* ============================================================================
 * 5. ASSEMBLIES, MOLD SPLIT, 3-AXIS CAM & 2D ENGINEERING DRAWINGS
 * ============================================================================ */

typedef enum {
    RW_MATE_COINCIDENT = 0,
    RW_MATE_CONCENTRIC,
    RW_MATE_DISTANCE,
    RW_MATE_GEAR_RATIO
} RwMateType;

typedef struct {
    RwMateType type;
    int part_a, part_b;
    double value; /* distance or gear ratio */
} RwMate;

typedef struct {
    RwMesh *mesh;
    RwVec3 pos;
    double rot_z;
    int qty;
} RwAsmPart;

typedef struct {
    RwAsmPart parts[16];
    int part_cnt;
    RwMate mates[32];
    int mate_cnt;
} RwAssembly;

typedef struct {
    int pair_a, pair_b;
    int aabb_overlap;
    double min_clearance_mm;
} RwInterferenceResult;

static inline void rw_assembly_solve_mates(RwAssembly *asm_) {
    for (int i = 0; i < asm_->mate_cnt; ++i) {
        const RwMate *mt = &asm_->mates[i];
        RwAsmPart *pa = &asm_->parts[mt->part_a];
        RwAsmPart *pb = &asm_->parts[mt->part_b];
        if (mt->type == RW_MATE_COINCIDENT) {
            pb->pos = pa->pos;
        } else if (mt->type == RW_MATE_CONCENTRIC) {
            pb->pos.x = pa->pos.x; pb->pos.y = pa->pos.y;
        } else if (mt->type == RW_MATE_DISTANCE) {
            pb->pos.z = pa->pos.z + mt->value;
        } else if (mt->type == RW_MATE_GEAR_RATIO) {
            pb->rot_z = -pa->rot_z * mt->value;
        }
    }
}

static inline int rw_assembly_check_interference(const RwAssembly *asm_, RwInterferenceResult *out, int max_out) {
    int found = 0;
    for (int i = 0; i < asm_->part_cnt; ++i) {
        RwTopologyReport ra = rw_analyze_topology(asm_->parts[i].mesh);
        RwVec3 amin = rw_v3_add(ra.bmin, asm_->parts[i].pos);
        RwVec3 amax = rw_v3_add(ra.bmax, asm_->parts[i].pos);
        for (int j = i + 1; j < asm_->part_cnt && found < max_out; ++j) {
            RwTopologyReport rb = rw_analyze_topology(asm_->parts[j].mesh);
            RwVec3 bmin = rw_v3_add(rb.bmin, asm_->parts[j].pos);
            RwVec3 bmax = rw_v3_add(rb.bmax, asm_->parts[j].pos);
            double dx = fmax(fmax(bmin.x - amax.x, amin.x - bmax.x), 0.0);
            double dy = fmax(fmax(bmin.y - amax.y, amin.y - bmax.y), 0.0);
            double dz = fmax(fmax(bmin.z - amax.z, amin.z - bmax.z), 0.0);
            double clr = sqrt(dx*dx + dy*dy + dz*dz);
            int overlap = (amax.x > bmin.x && amin.x < bmax.x) &&
                          (amax.y > bmin.y && amin.y < bmax.y) &&
                          (amax.z > bmin.z && amin.z < bmax.z);
            out[found].pair_a = i;
            out[found].pair_b = j;
            out[found].aabb_overlap = overlap;
            out[found].min_clearance_mm = overlap ? 0.0 : clr;
            found++;
        }
    }
    return found;
}

static inline void rw_assembly_explode(RwAssembly *asm_, double factor) {
    RwVec3 ctr = rw_v3(0, 0, 0);
    for (int i = 0; i < asm_->part_cnt; ++i) ctr = rw_v3_add(ctr, asm_->parts[i].pos);
    if (asm_->part_cnt > 0) ctr = rw_v3_scale(ctr, 1.0 / asm_->part_cnt);
    for (int i = 0; i < asm_->part_cnt; ++i) {
        RwVec3 d = rw_v3_sub(asm_->parts[i].pos, ctr);
        asm_->parts[i].pos = rw_v3_add(ctr, rw_v3_scale(d, 1.0 + factor));
    }
}

/* Mold Draft Angle Audit */
typedef struct {
    double pct_green_safe;   /* >= 1.0 deg draft */
    double pct_yellow_thin;  /* 0 .. 1.0 deg */
    double pct_red_undercut; /* < 0 deg (undercut wrt pull dir) */
    uint32_t core_tris, cavity_tris;
} RwMoldAudit;

static inline RwMoldAudit rw_mold_draft_audit(const RwMesh *m, double parting_z) {
    RwMoldAudit a;
    memset(&a, 0, sizeof(a));
    if (!m || m->t_cnt == 0) return a;
    uint32_t g = 0, y = 0, r = 0;
    for (uint32_t t = 0; t < m->t_cnt; ++t) {
        RwVec3 p0 = m->pos[m->tris[t][0]];
        RwVec3 p1 = m->pos[m->tris[t][1]];
        RwVec3 p2 = m->pos[m->tris[t][2]];
        RwVec3 fn = rw_v3_norm(rw_v3_cross(rw_v3_sub(p1, p0), rw_v3_sub(p2, p0)));
        double cz = (p0.z + p1.z + p2.z) / 3.0;
        double pull_dot = (cz >= parting_z) ? fn.z : -fn.z;
        if (cz >= parting_z) a.cavity_tris++; else a.core_tris++;
        double draft_deg = asin(pull_dot < -1.0 ? -1.0 : (pull_dot > 1.0 ? 1.0 : pull_dot)) * RW_RAD2DEG;
        if (draft_deg >= 1.0) g++;
        else if (draft_deg >= 0.0) y++;
        else r++;
    }
    double inv = 100.0 / (double)m->t_cnt;
    a.pct_green_safe = (double)g * inv;
    a.pct_yellow_thin = (double)y * inv;
    a.pct_red_undercut = (double)r * inv;
    return a;
}

/* 3-Axis CNC CAM G-Code Generator */
typedef struct {
    double path_length_mm;
    double cycle_time_min;
    uint32_t line_count;
} RwCamStats;

static inline RwCamStats rw_cam_generate_gcode(const RwMesh *m, const char *path,
                                               double stepover_mm, double stepdown_mm,
                                               double feed_mm_min) {
    RwCamStats st;
    memset(&st, 0, sizeof(st));
    RwTopologyReport rep = rw_analyze_topology(m);
    FILE *f = fopen(path, "w");
    if (!f) return st;

    fprintf(f, "%%\n(RattleWorks v1.0.0 3-Axis CNC CAM)\n");
    fprintf(f, "G21 G90 G17\nM03 S12000\nG00 Z%.3f\n", rep.bmax.z + 5.0);
    st.line_count += 5;

    RwVec3 cur = rw_v3(rep.bmin.x, rep.bmin.y, rep.bmax.z + 5.0);
    double z_safe = rep.bmax.z + 5.0;
    /* Waterline roughing + raster Z-surface finishing */
    for (double z = rep.bmax.z - stepdown_mm; z >= rep.bmin.z; z -= stepdown_mm) {
        fprintf(f, "(ROUGH Z=%.2f)\nG00 X%.3f Y%.3f Z%.3f\n", z, rep.bmin.x, rep.bmin.y, z_safe);
        st.line_count += 2;
        int dir = 1;
        for (double y = rep.bmin.y; y <= rep.bmax.y + 1e-6; y += stepover_mm) {
            double x0 = dir ? rep.bmin.x : rep.bmax.x;
            double x1 = dir ? rep.bmax.x : rep.bmin.x;
            fprintf(f, "G01 X%.3f Y%.3f Z%.3f F%.1f\n", x0, y, z, feed_mm_min);
            fprintf(f, "G01 X%.3f Y%.3f Z%.3f\n", x1, y, z);
            st.path_length_mm += fabs(x1 - x0) + stepover_mm;
            st.line_count += 2;
            cur = rw_v3(x1, y, z);
            dir = !dir;
        }
    }
    (void)cur;
    fprintf(f, "G00 Z%.3f\nM05\nM30\n%%\n", z_safe);
    st.line_count += 4;
    st.cycle_time_min = st.path_length_mm / (feed_mm_min > 1e-6 ? feed_mm_min : 1000.0);
    fclose(f);
    return st;
}

/* 4-View Engineering Blueprint (SVG Third-Angle Orthographic + Isometric) */
static inline int rw_drafting_export_svg(const RwMesh *m, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    RwTopologyReport rep = rw_analyze_topology(m);
    double dx = rep.bmax.x - rep.bmin.x;
    double dy = rep.bmax.y - rep.bmin.y;
    double dz = rep.bmax.z - rep.bmin.z;

    fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 800 600\">\n");
    fprintf(f, "  <rect x=\"10\" y=\"10\" width=\"780\" height=\"580\" fill=\"#fff\" stroke=\"#000\" stroke-width=\"1.5\"/>\n");
    fprintf(f, "  <text x=\"30\" y=\"35\" font-family=\"monospace\" font-size=\"14\">RattleWorks v1.0.0 - 3rd Angle Projection</text>\n");

    double views[3][2] = {{200, 380}, {200, 160}, {520, 380}};
    const char *labels[3] = {"FRONT (X-Z)", "TOP (X-Y)", "RIGHT (Y-Z)"};
    double scale = 100.0 / fmax(fmax(dx, dy), fmax(dz, 1.0));
    for (int v = 0; v < 3; ++v) {
        fprintf(f, "  <text x=\"%.1f\" y=\"%.1f\" font-family=\"monospace\" font-size=\"11\">%s</text>\n",
                views[v][0] - 40, views[v][1] + 95, labels[v]);
        for (uint32_t t = 0; t < m->t_cnt; ++t) {
            for (int e = 0; e < 3; ++e) {
                RwVec3 p0 = m->pos[m->tris[t][e]];
                RwVec3 p1 = m->pos[m->tris[t][(e + 1) % 3]];
                double x0 = 0, y0 = 0, x1 = 0, y1 = 0;
                if (v == 0) { x0 = p0.x; y0 = -p0.z; x1 = p1.x; y1 = -p1.z; }
                else if (v == 1) { x0 = p0.x; y0 = -p0.y; x1 = p1.x; y1 = -p1.y; }
                else { x0 = p0.y; y0 = -p0.z; x1 = p1.y; y1 = -p1.z; }
                fprintf(f, "  <line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#111\" stroke-width=\"0.4\"/>\n",
                        views[v][0] + x0 * scale, views[v][1] + y0 * scale,
                        views[v][0] + x1 * scale, views[v][1] + y1 * scale);
            }
        }
    }
    /* Isometric view */
    double ix = 520, iy = 160;
    fprintf(f, "  <text x=\"480\" y=\"255\" font-family=\"monospace\" font-size=\"11\">ISOMETRIC</text>\n");
    for (uint32_t t = 0; t < m->t_cnt; ++t) {
        for (int e = 0; e < 3; ++e) {
            RwVec3 p0 = m->pos[m->tris[t][e]];
            RwVec3 p1 = m->pos[m->tris[t][(e + 1) % 3]];
            double x0 = (p0.x - p0.y) * 0.866;
            double y0 = (p0.x + p0.y) * 0.5 - p0.z;
            double x1 = (p1.x - p1.y) * 0.866;
            double y1 = (p1.x + p1.y) * 0.5 - p1.z;
            fprintf(f, "  <line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#145\" stroke-width=\"0.4\"/>\n",
                    ix + x0 * scale, iy + y0 * scale, ix + x1 * scale, iy + y1 * scale);
        }
    }
    /* GD&T Title block */
    fprintf(f, "  <rect x=\"480\" y=\"500\" width=\"300\" height=\"80\" fill=\"#f8f8f8\" stroke=\"#000\" stroke-width=\"1\"/>\n");
    fprintf(f, "  <text x=\"490\" y=\"522\" font-family=\"monospace\" font-size=\"11\">PART: %s</text>\n", m->name);
    fprintf(f, "  <text x=\"490\" y=\"542\" font-family=\"monospace\" font-size=\"10\">BBOX: %.1f x %.1f x %.1f mm</text>\n", dx, dy, dz);
    fprintf(f, "  <text x=\"490\" y=\"562\" font-family=\"monospace\" font-size=\"10\">VOL: %.1f mm3 | MASS: %.2f g</text>\n", rep.volume_mm3, rep.mass_g);
    fprintf(f, "</svg>\n");
    fclose(f);
    return 0;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_CAD_H */
