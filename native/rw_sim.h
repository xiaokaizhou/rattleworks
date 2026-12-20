/**
 * rw_sim.h — RattleWorks v1.0.0 Multiphysics CAE Simulation & Topology Optimization Engine
 *
 * Portable, zero-dependency C11 single-header library.
 * Dependencies: <math.h>, <stdint.h>, <stdlib.h>, <string.h>
 * Compiles with 0 warnings under: gcc -std=c11 -O3 -Wall -Wextra -lm
 *
 * Solvers included:
 *   1. rw_sim_static    — 3D Q1 Hex Linear Static Structural FEA (Jacobi-PCG)
 *   2. rw_sim_modal     — 3D Modal / Natural Frequency Analysis (Subspace Iteration)
 *   3. rw_sim_buckling  — Linear Eigenvalue Buckling (Pre-stress K_G + Inverse Iteration)
 *   4. rw_sim_thermal   — 3D Steady-State Heat Conduction + Coupled Thermo-Mechanical
 *   5. rw_sim_cfd       — 3D D3Q19 Lattice-Boltzmann (LBM-BGK) CFD + Streamlines
 *   6. rw_sim_fatigue   — High-Cycle Fatigue (Goodman + Basquin S-N + Miner Damage)
 *   7. rw_sim_motion    — Multibody Kinematics & Gear/Spring-Damper Driveline (RK4)
 *   8. rw_sim_drop      — Drop Test / Explicit Elastodynamic Hertzian Impact (Verlet)
 *   9a. rw_sim_topopt   — 3D SIMP Topology Optimization (p=3, r_min filter, OC)
 *   9b. rw_sim_plastics — Hele-Shaw / Eikonal Injection Molding Fill & Cooling
 */

#ifndef RW_SIM_H
#define RW_SIM_H

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef RW_SIM_DEF
#define RW_SIM_DEF static inline
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * 1. Core Data Structures & Geometry Bridge
 * ============================================================================ */

typedef float (*rw_sdf_fn)(float x, float y, float z, void *ctx);

typedef struct {
    int nx, ny, nz;             /* cell counts */
    int nnx, nny, nnz;          /* node counts = (nx+1, ny+1, nz+1) */
    float hx, hy, hz;           /* voxel dimensions (m) */
    float h;                    /* isotropic voxel size (m) */
    float bmin[3], bmax[3];     /* domain bounds (m) */

    int n_cells;                /* nx * ny * nz */
    int n_nodes_total;          /* nnx * nny * nnz */
    int n_active_cells;         /* number of solid cells */
    int n_active_nodes;         /* number of nodes touching >= 1 solid cell */

    uint8_t *solid;             /* [n_cells]: 1 = solid, 0 = void/fluid */
    int32_t *cell_to_active;    /* [n_cells]: active index or -1 */
    int32_t *active_to_cell;    /* [n_active_cells]: flat cell index */
    int32_t *node_to_active;    /* [n_nodes_total]: active node index or -1 */
    int32_t *active_to_node;    /* [n_active_nodes]: flat node index */
} rw_sim_grid;

typedef struct {
    double E;           /* Young's modulus (Pa) */
    double nu;          /* Poisson's ratio */
    double rho;         /* Density (kg/m^3) */
    double yield_pa;    /* Yield strength (Pa) */
    double ult_pa;      /* Ultimate tensile strength (Pa) */
    double k_cond;      /* Thermal conductivity (W/(m*K)) */
    double alpha_exp;   /* Thermal expansion coefficient (1/K) */
    double cp;          /* Specific heat (J/(kg*K)) */
} rw_material;

typedef struct {
    double K0[24][24];          /* Unit cube Q1 hex stiffness (E=1, nu) */
    double B_center[6][24];     /* Strain-displacement matrix at element center */
    double D_unit[6][6];        /* Isotropic elasticity matrix (E=1, nu) */
    double E_cached;
    double nu_cached;
} rw_hex_template;

RW_SIM_DEF int rw_cell_idx(const rw_sim_grid *g, int i, int j, int k) {
    return i + g->nx * (j + g->ny * k);
}

RW_SIM_DEF int rw_node_idx(const rw_sim_grid *g, int i, int j, int k) {
    return i + g->nnx * (j + g->nny * k);
}

RW_SIM_DEF void rw_sim_grid_free(rw_sim_grid *g) {
    if (!g) return;
    free(g->solid);
    free(g->cell_to_active);
    free(g->active_to_cell);
    free(g->node_to_active);
    free(g->active_to_node);
    memset(g, 0, sizeof(*g));
}

RW_SIM_DEF int rw_sim_grid_build_index(rw_sim_grid *g) {
    g->cell_to_active = (int32_t *)malloc((size_t)g->n_cells * sizeof(int32_t));
    g->node_to_active = (int32_t *)malloc((size_t)g->n_nodes_total * sizeof(int32_t));
    if (!g->cell_to_active || !g->node_to_active) return -1;

    for (int i = 0; i < g->n_cells; i++) g->cell_to_active[i] = -1;
    for (int i = 0; i < g->n_nodes_total; i++) g->node_to_active[i] = -1;

    int ac = 0;
    for (int i = 0; i < g->n_cells; i++) {
        if (g->solid[i]) g->cell_to_active[i] = ac++;
    }
    g->n_active_cells = ac;
    g->active_to_cell = (int32_t *)malloc((size_t)(ac > 0 ? ac : 1) * sizeof(int32_t));
    if (!g->active_to_cell) return -1;

    for (int i = 0; i < g->n_cells; i++) {
        if (g->cell_to_active[i] >= 0) g->active_to_cell[g->cell_to_active[i]] = i;
    }

    for (int k = 0; k < g->nz; k++) {
        for (int j = 0; j < g->ny; j++) {
            for (int i = 0; i < g->nx; i++) {
                if (!g->solid[rw_cell_idx(g, i, j, k)]) continue;
                for (int dz = 0; dz <= 1; dz++)
                    for (int dy = 0; dy <= 1; dy++)
                        for (int dx = 0; dx <= 1; dx++)
                            g->node_to_active[rw_node_idx(g, i + dx, j + dy, k + dz)] = 1;
            }
        }
    }

    int an = 0;
    for (int i = 0; i < g->n_nodes_total; i++) {
        if (g->node_to_active[i] > 0) g->node_to_active[i] = an++;
        else g->node_to_active[i] = -1;
    }
    g->n_active_nodes = an;
    g->active_to_node = (int32_t *)malloc((size_t)(an > 0 ? an : 1) * sizeof(int32_t));
    if (!g->active_to_node) return -1;

    for (int i = 0; i < g->n_nodes_total; i++) {
        if (g->node_to_active[i] >= 0) g->active_to_node[g->node_to_active[i]] = i;
    }
    return 0;
}

RW_SIM_DEF int rw_sim_grid_from_sdf(rw_sim_grid *g,
                                    int nx, int ny, int nz,
                                    const float bmin[3], const float bmax[3],
                                    rw_sdf_fn sdf, void *ctx) {
    memset(g, 0, sizeof(*g));
    g->nx = nx; g->ny = ny; g->nz = nz;
    g->nnx = nx + 1; g->nny = ny + 1; g->nnz = nz + 1;
    g->n_cells = nx * ny * nz;
    g->n_nodes_total = g->nnx * g->nny * g->nnz;
    for (int d = 0; d < 3; d++) { g->bmin[d] = bmin[d]; g->bmax[d] = bmax[d]; }
    g->hx = (bmax[0] - bmin[0]) / (float)nx;
    g->hy = (bmax[1] - bmin[1]) / (float)ny;
    g->hz = (bmax[2] - bmin[2]) / (float)nz;
    g->h = g->hx;

    g->solid = (uint8_t *)calloc((size_t)g->n_cells, 1);
    if (!g->solid) return -1;

    for (int k = 0; k < nz; k++) {
        float z = bmin[2] + (k + 0.5f) * g->hz;
        for (int j = 0; j < ny; j++) {
            float y = bmin[1] + (j + 0.5f) * g->hy;
            for (int i = 0; i < nx; i++) {
                float x = bmin[0] + (i + 0.5f) * g->hx;
                if (sdf(x, y, z, ctx) <= 0.0f) {
                    g->solid[rw_cell_idx(g, i, j, k)] = 1;
                }
            }
        }
    }
    return rw_sim_grid_build_index(g);
}

/* Ray-parity voxelizer along +Z for closed triangle 2-manifold */
RW_SIM_DEF int rw_sim_grid_from_mesh(rw_sim_grid *g,
                                     int nx, int ny, int nz,
                                     const float *pos, int v_cnt,
                                     const uint32_t *tris, int t_cnt,
                                     const float bmin[3], const float bmax[3]) {
    (void)v_cnt;
    memset(g, 0, sizeof(*g));
    g->nx = nx; g->ny = ny; g->nz = nz;
    g->nnx = nx + 1; g->nny = ny + 1; g->nnz = nz + 1;
    g->n_cells = nx * ny * nz;
    g->n_nodes_total = g->nnx * g->nny * g->nnz;
    for (int d = 0; d < 3; d++) { g->bmin[d] = bmin[d]; g->bmax[d] = bmax[d]; }
    g->hx = (bmax[0] - bmin[0]) / (float)nx;
    g->hy = (bmax[1] - bmin[1]) / (float)ny;
    g->hz = (bmax[2] - bmin[2]) / (float)nz;
    g->h = g->hx;

    g->solid = (uint8_t *)calloc((size_t)g->n_cells, 1);
    if (!g->solid) return -1;

    for (int j = 0; j < ny; j++) {
        float py = bmin[1] + (j + 0.5f) * g->hy + 1.37e-6f;
        for (int i = 0; i < nx; i++) {
            float px = bmin[0] + (i + 0.5f) * g->hx + 2.11e-6f;
            float z_hits[128];
            int nh = 0;
            for (int t = 0; t < t_cnt; t++) {
                uint32_t i0 = tris[3 * t + 0], i1 = tris[3 * t + 1], i2 = tris[3 * t + 2];
                const float *a = &pos[3 * i0], *b = &pos[3 * i1], *c = &pos[3 * i2];
                float abx = b[0] - a[0], aby = b[1] - a[1];
                float acx = c[0] - a[0], acy = c[1] - a[1];
                float det = abx * acy - aby * acx;
                if (fabsf(det) < 1e-12f) continue;
                float inv = 1.0f / det;
                float apx = px - a[0], apy = py - a[1];
                float u = (apx * acy - apy * acx) * inv;
                float v = (abx * apy - aby * apx) * inv;
                if (u >= 0.0f && v >= 0.0f && (u + v) <= 1.0f) {
                    float z = a[2] + u * (b[2] - a[2]) + v * (c[2] - a[2]);
                    if (nh < 128) z_hits[nh++] = z;
                }
            }
            /* Insertion sort hits */
            for (int a = 1; a < nh; a++) {
                float key = z_hits[a];
                int b = a - 1;
                while (b >= 0 && z_hits[b] > key) { z_hits[b + 1] = z_hits[b]; b--; }
                z_hits[b + 1] = key;
            }
            for (int k = 0; k < nz; k++) {
                float pz = bmin[2] + (k + 0.5f) * g->hz;
                int parity = 0;
                for (int h = 0; h < nh; h++) {
                    if (z_hits[h] > pz) parity ^= 1;
                }
                if (parity) g->solid[rw_cell_idx(g, i, j, k)] = 1;
            }
        }
    }
    return rw_sim_grid_build_index(g);
}

/* Trilinear interpolation from cell-centered scalar field to arbitrary world point */
RW_SIM_DEF float rw_sim_sample_cell_scalar(const rw_sim_grid *g, const float *field,
                                           float x, float y, float z) {
    float fx = (x - g->bmin[0]) / g->hx - 0.5f;
    float fy = (y - g->bmin[1]) / g->hy - 0.5f;
    float fz = (z - g->bmin[2]) / g->hz - 0.5f;
    int i0 = (int)floorf(fx), j0 = (int)floorf(fy), k0 = (int)floorf(fz);
    float tx = fx - (float)i0, ty = fy - (float)j0, tz = fz - (float)k0;
    if (i0 < 0) { i0 = 0; tx = 0.0f; } else if (i0 >= g->nx - 1) { i0 = g->nx - 2; tx = 1.0f; }
    if (j0 < 0) { j0 = 0; ty = 0.0f; } else if (j0 >= g->ny - 1) { j0 = g->ny - 2; ty = 1.0f; }
    if (k0 < 0) { k0 = 0; tz = 0.0f; } else if (k0 >= g->nz - 1) { k0 = g->nz - 2; tz = 1.0f; }
    if (g->nx < 2) { i0 = 0; tx = 0.0f; }
    if (g->ny < 2) { j0 = 0; ty = 0.0f; }
    if (g->nz < 2) { k0 = 0; tz = 0.0f; }
    int i1 = (g->nx > 1) ? i0 + 1 : 0;
    int j1 = (g->ny > 1) ? j0 + 1 : 0;
    int k1 = (g->nz > 1) ? k0 + 1 : 0;

    float c000 = field[rw_cell_idx(g, i0, j0, k0)];
    float c100 = field[rw_cell_idx(g, i1, j0, k0)];
    float c010 = field[rw_cell_idx(g, i0, j1, k0)];
    float c110 = field[rw_cell_idx(g, i1, j1, k0)];
    float c001 = field[rw_cell_idx(g, i0, j0, k1)];
    float c101 = field[rw_cell_idx(g, i1, j0, k1)];
    float c011 = field[rw_cell_idx(g, i0, j1, k1)];
    float c111 = field[rw_cell_idx(g, i1, j1, k1)];

    float c00 = c000 * (1 - tx) + c100 * tx;
    float c10 = c010 * (1 - tx) + c110 * tx;
    float c01 = c001 * (1 - tx) + c101 * tx;
    float c11 = c011 * (1 - tx) + c111 * tx;
    float c0 = c00 * (1 - ty) + c10 * ty;
    float c1 = c01 * (1 - ty) + c11 * ty;
    return c0 * (1 - tz) + c1 * tz;
}

RW_SIM_DEF void rw_sim_map_to_mesh_vertices(const rw_sim_grid *g, const float *cell_field,
                                            const float *pos, int v_cnt, float *out_vtx) {
    for (int v = 0; v < v_cnt; v++) {
        out_vtx[v] = rw_sim_sample_cell_scalar(g, cell_field,
                                               pos[3 * v + 0], pos[3 * v + 1], pos[3 * v + 2]);
    }
}

/* ============================================================================
 * 2. Precomputed 3D Q1 Hexahedral Element Stiffness Template K0(E=1, nu)
 * ============================================================================ */

static const int rw_hex_node_signs[8][3] = {
    {-1, -1, -1}, {+1, -1, -1}, {+1, +1, -1}, {-1, +1, -1},
    {-1, -1, +1}, {+1, -1, +1}, {+1, +1, +1}, {-1, +1, +1}
};

RW_SIM_DEF void rw_hex_eval_B(double xi, double eta, double zeta, double B[6][24]) {
    memset(B, 0, sizeof(double) * 6 * 24);
    for (int a = 0; a < 8; a++) {
        double sx = (double)rw_hex_node_signs[a][0];
        double sy = (double)rw_hex_node_signs[a][1];
        double sz = (double)rw_hex_node_signs[a][2];
        /* For unit cube [0,1]^3 mapped from [-1,1]^3, d/dx = 2 * d/dxi */
        double dNdx = 0.25 * sx * (1.0 + sy * eta) * (1.0 + sz * zeta);
        double dNdy = 0.25 * sy * (1.0 + sx * xi)  * (1.0 + sz * zeta);
        double dNdz = 0.25 * sz * (1.0 + sx * xi)  * (1.0 + sy * eta);
        int c = 3 * a;
        B[0][c + 0] = dNdx;
        B[1][c + 1] = dNdy;
        B[2][c + 2] = dNdz;
        B[3][c + 0] = dNdy; B[3][c + 1] = dNdx;
        B[4][c + 1] = dNdz; B[4][c + 2] = dNdy;
        B[5][c + 0] = dNdz; B[5][c + 2] = dNdx;
    }
}

RW_SIM_DEF void rw_hex_init_template(rw_hex_template *tpl, double nu) {
    memset(tpl, 0, sizeof(*tpl));
    tpl->E_cached = 1.0;
    tpl->nu_cached = nu;

    double c = 1.0 / ((1.0 + nu) * (1.0 - 2.0 * nu));
    double c1 = (1.0 - nu) * c;
    double c2 = nu * c;
    double cs = (1.0 - 2.0 * nu) * 0.5 * c;
    double D[6][6] = {
        {c1, c2, c2, 0,  0,  0 },
        {c2, c1, c2, 0,  0,  0 },
        {c2, c2, c1, 0,  0,  0 },
        {0,  0,  0,  cs, 0,  0 },
        {0,  0,  0,  0,  cs, 0 },
        {0,  0,  0,  0,  0,  cs}
    };
    memcpy(tpl->D_unit, D, sizeof(D));
    rw_hex_eval_B(0.0, 0.0, 0.0, tpl->B_center);

    const double gp = 1.0 / sqrt(3.0);
    const double detJ = 0.125; /* Jacobian for unit cube [0,1]^3 from [-1,1]^3 */
    double B[6][24];
    for (int gz = 0; gz < 2; gz++) {
        double zeta = gz ? gp : -gp;
        for (int gy = 0; gy < 2; gy++) {
            double eta = gy ? gp : -gp;
            for (int gx = 0; gx < 2; gx++) {
                double xi = gx ? gp : -gp;
                rw_hex_eval_B(xi, eta, zeta, B);
                double DB[6][24];
                for (int r = 0; r < 6; r++) {
                    for (int col = 0; col < 24; col++) {
                        double s = 0.0;
                        for (int m = 0; m < 6; m++) s += D[r][m] * B[m][col];
                        DB[r][col] = s;
                    }
                }
                for (int r = 0; r < 24; r++) {
                    for (int col = 0; col < 24; col++) {
                        double s = 0.0;
                        for (int m = 0; m < 6; m++) s += B[m][r] * DB[m][col];
                        tpl->K0[r][col] += detJ * s;
                    }
                }
            }
        }
    }
}

/* Helper to gather 8 active node indices for cell (i,j,k) */
RW_SIM_DEF void rw_cell_nodes(const rw_sim_grid *g, int i, int j, int k, int an[8]) {
    an[0] = g->node_to_active[rw_node_idx(g, i,     j,     k    )];
    an[1] = g->node_to_active[rw_node_idx(g, i + 1, j,     k    )];
    an[2] = g->node_to_active[rw_node_idx(g, i + 1, j + 1, k    )];
    an[3] = g->node_to_active[rw_node_idx(g, i,     j + 1, k    )];
    an[4] = g->node_to_active[rw_node_idx(g, i,     j,     k + 1)];
    an[5] = g->node_to_active[rw_node_idx(g, i + 1, j,     k + 1)];
    an[6] = g->node_to_active[rw_node_idx(g, i + 1, j + 1, k + 1)];
    an[7] = g->node_to_active[rw_node_idx(g, i,     j + 1, k + 1)];
}

/* Matrix-free K*x with optional per-element density^p multiplier (for SIMP) */
RW_SIM_DEF void rw_fem_matvec(const rw_sim_grid *g, const rw_hex_template *tpl,
                              double E, const double *density_pen,
                              const uint8_t *fixed_dof,
                              const double *x, double *y) {
    int ndof = 3 * g->n_active_nodes;
    memset(y, 0, (size_t)ndof * sizeof(double));
    double scale_base = E * (double)g->h;
    int nx = g->nx, ny = g->ny;
    for (int ac = 0; ac < g->n_active_cells; ac++) {
        int cid = g->active_to_cell[ac];
        int i = cid % nx;
        int j = (cid / nx) % ny;
        int k = cid / (nx * ny);
        int an[8];
        rw_cell_nodes(g, i, j, k, an);
        double scale = scale_base * (density_pen ? density_pen[ac] : 1.0);
        double ue[24];
        for (int a = 0; a < 8; a++) {
            int base = 3 * an[a];
            ue[3 * a + 0] = fixed_dof[base + 0] ? 0.0 : x[base + 0];
            ue[3 * a + 1] = fixed_dof[base + 1] ? 0.0 : x[base + 1];
            ue[3 * a + 2] = fixed_dof[base + 2] ? 0.0 : x[base + 2];
        }
        for (int r = 0; r < 8; r++) {
            int yr = 3 * an[r];
            for (int d = 0; d < 3; d++) {
                int gd = yr + d;
                if (fixed_dof[gd]) continue;
                int lr = 3 * r + d;
                double s = 0.0;
                for (int lc = 0; lc < 24; lc++) s += tpl->K0[lr][lc] * ue[lc];
                y[gd] += scale * s;
            }
        }
    }
}

RW_SIM_DEF void rw_fem_diag(const rw_sim_grid *g, const rw_hex_template *tpl,
                            double E, const double *density_pen,
                            const uint8_t *fixed_dof, double *diag) {
    int ndof = 3 * g->n_active_nodes;
    memset(diag, 0, (size_t)ndof * sizeof(double));
    double scale_base = E * (double)g->h;
    int nx = g->nx, ny = g->ny;
    for (int ac = 0; ac < g->n_active_cells; ac++) {
        int cid = g->active_to_cell[ac];
        int i = cid % nx;
        int j = (cid / nx) % ny;
        int k = cid / (nx * ny);
        int an[8];
        rw_cell_nodes(g, i, j, k, an);
        double scale = scale_base * (density_pen ? density_pen[ac] : 1.0);
        for (int a = 0; a < 8; a++) {
            for (int d = 0; d < 3; d++) {
                int gd = 3 * an[a] + d;
                if (!fixed_dof[gd]) diag[gd] += scale * tpl->K0[3 * a + d][3 * a + d];
            }
        }
    }
    for (int i = 0; i < ndof; i++) {
        if (fixed_dof[i] || diag[i] <= 0.0) diag[i] = 1.0;
    }
}

RW_SIM_DEF int rw_fem_pcg(const rw_sim_grid *g, const rw_hex_template *tpl,
                          double E, const double *density_pen,
                          const uint8_t *fixed_dof,
                          const double *b, double *x,
                          double tol, int max_iter, double *out_rel_res) {
    int ndof = 3 * g->n_active_nodes;
    double *diag = (double *)malloc((size_t)ndof * sizeof(double));
    double *r    = (double *)malloc((size_t)ndof * sizeof(double));
    double *z    = (double *)malloc((size_t)ndof * sizeof(double));
    double *p    = (double *)malloc((size_t)ndof * sizeof(double));
    double *Ap   = (double *)malloc((size_t)ndof * sizeof(double));
    if (!diag || !r || !z || !p || !Ap) {
        free(diag); free(r); free(z); free(p); free(Ap);
        return -1;
    }

    rw_fem_diag(g, tpl, E, density_pen, fixed_dof, diag);
    rw_fem_matvec(g, tpl, E, density_pen, fixed_dof, x, Ap);

    double bnorm2 = 0.0, rz = 0.0;
    for (int i = 0; i < ndof; i++) {
        double bi = fixed_dof[i] ? 0.0 : b[i];
        bnorm2 += bi * bi;
        r[i] = bi - (fixed_dof[i] ? 0.0 : Ap[i]);
        z[i] = r[i] / diag[i];
        p[i] = z[i];
        rz += r[i] * z[i];
    }
    double bnorm = sqrt(bnorm2);
    if (bnorm < 1e-30) {
        free(diag); free(r); free(z); free(p); free(Ap);
        if (out_rel_res) *out_rel_res = 0.0;
        return 0;
    }

    int iter = 0;
    double rel_res = 1.0;
    for (iter = 0; iter < max_iter; iter++) {
        rw_fem_matvec(g, tpl, E, density_pen, fixed_dof, p, Ap);
        double pAp = 0.0;
        for (int i = 0; i < ndof; i++) pAp += p[i] * Ap[i];
        if (fabs(pAp) < 1e-30) break;
        double alpha = rz / pAp;
        double rnorm2 = 0.0;
        for (int i = 0; i < ndof; i++) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            rnorm2 += r[i] * r[i];
        }
        rel_res = sqrt(rnorm2) / bnorm;
        if (rel_res < tol) { iter++; break; }
        double rz_new = 0.0;
        for (int i = 0; i < ndof; i++) {
            z[i] = r[i] / diag[i];
            rz_new += r[i] * z[i];
        }
        double beta = rz_new / rz;
        rz = rz_new;
        for (int i = 0; i < ndof; i++) p[i] = z[i] + beta * p[i];
    }
    if (out_rel_res) *out_rel_res = rel_res;
    free(diag); free(r); free(z); free(p); free(Ap);
    return iter;
}

/* ============================================================================
 * 3. Solver 1: 3D Linear Static Structural FEA (rw_sim_static)
 * ============================================================================ */

typedef struct {
    const uint8_t *fixed_dof;   /* [3 * n_active_nodes] */
    const double *force_n;      /* [3 * n_active_nodes] nodal loads (N) */
    double gravity[3];          /* (m/s^2) */
    double omega[3];            /* angular velocity (rad/s) for centrifugal force */
    double omega_origin[3];     /* axis origin (m) */
    double tol;
    int max_iter;
} rw_static_params;

typedef struct {
    double *disp_m;             /* [3 * n_active_nodes] */
    float  *von_mises_mpa;      /* [n_cells] */
    float  *stress6_pa;         /* [n_active_cells * 6] optional (xx,yy,zz,xy,yz,zx) */
    double u_max_mm;
    double von_mises_max_mpa;
    double principal_max_mpa;
    double principal_min_mpa;
    double strain_energy_j;
    double fos;
    double rel_res;
    int iterations;
} rw_static_result;

RW_SIM_DEF void rw_sim_static_free(rw_static_result *res) {
    if (!res) return;
    free(res->disp_m);
    free(res->von_mises_mpa);
    free(res->stress6_pa);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF void rw_principal_stresses(const double s[6], double *s1, double *s2, double *s3) {
    /* Eigenvalues of symmetric 3x3 stress tensor via Cardano/trigonometric formula */
    double I1 = s[0] + s[1] + s[2];
    double m = I1 / 3.0;
    double d00 = s[0] - m, d11 = s[1] - m, d22 = s[2] - m;
    double d01 = s[3], d12 = s[4], d02 = s[5];
    double J2 = 0.5 * (d00 * d00 + d11 * d11 + d22 * d22) + d01 * d01 + d12 * d12 + d02 * d02;
    if (J2 < 1e-24) { *s1 = *s2 = *s3 = m; return; }
    double p = sqrt(J2 / 3.0);
    double detB = d00 * (d11 * d22 - d12 * d12)
                - d01 * (d01 * d22 - d12 * d02)
                + d02 * (d01 * d12 - d11 * d02);
    double q = 0.5 * detB / (p * p * p);
    if (q < -1.0) q = -1.0;
    if (q >  1.0) q =  1.0;
    double phi = acos(q) / 3.0;
    *s1 = m + 2.0 * p * cos(phi);
    *s2 = m + 2.0 * p * cos(phi - 2.0 * M_PI / 3.0);
    *s3 = m + 2.0 * p * cos(phi - 4.0 * M_PI / 3.0);
}

RW_SIM_DEF int rw_sim_static(const rw_sim_grid *g, const rw_material *mat,
                             const rw_static_params *params, rw_static_result *res) {
    memset(res, 0, sizeof(*res));
    int ndof = 3 * g->n_active_nodes;
    res->disp_m = (double *)calloc((size_t)ndof, sizeof(double));
    res->von_mises_mpa = (float *)calloc((size_t)g->n_cells, sizeof(float));
    res->stress6_pa = (float *)calloc((size_t)g->n_active_cells * 6, sizeof(float));
    double *rhs = (double *)calloc((size_t)ndof, sizeof(double));
    if (!res->disp_m || !res->von_mises_mpa || !res->stress6_pa || !rhs) {
        free(rhs); rw_sim_static_free(res); return -1;
    }

    if (params->force_n) memcpy(rhs, params->force_n, (size_t)ndof * sizeof(double));

    /* Add gravity and centrifugal body forces: f_c = rho * omega^2 * r_perp */
    double elem_mass = mat->rho * (double)g->h * (double)g->h * (double)g->h;
    double gx = params->gravity[0], gy = params->gravity[1], gz = params->gravity[2];
    double ox = params->omega[0], oy = params->omega[1], oz = params->omega[2];
    double om2 = ox * ox + oy * oy + oz * oz;
    if (gx != 0.0 || gy != 0.0 || gz != 0.0 || om2 > 0.0) {
        int nx = g->nx, ny = g->ny;
        for (int ac = 0; ac < g->n_active_cells; ac++) {
            int cid = g->active_to_cell[ac];
            int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
            double cx = g->bmin[0] + (i + 0.5) * g->h;
            double cy = g->bmin[1] + (j + 0.5) * g->h;
            double cz = g->bmin[2] + (k + 0.5) * g->h;
            double fx = elem_mass * gx / 8.0;
            double fy = elem_mass * gy / 8.0;
            double fz = elem_mass * gz / 8.0;
            if (om2 > 0.0) {
                double rx = cx - params->omega_origin[0];
                double ry = cy - params->omega_origin[1];
                double rz = cz - params->omega_origin[2];
                double wxr_x = oy * rz - oz * ry;
                double wxr_y = oz * rx - ox * rz;
                double wxr_z = ox * ry - oy * rx;
                /* -omega x (omega x r) = omega^2 * r_perp */
                double ax = -(oy * wxr_z - oz * wxr_y);
                double ay = -(oz * wxr_x - ox * wxr_z);
                double az = -(ox * wxr_y - oy * wxr_x);
                fx += elem_mass * ax / 8.0;
                fy += elem_mass * ay / 8.0;
                fz += elem_mass * az / 8.0;
            }
            int an[8];
            rw_cell_nodes(g, i, j, k, an);
            for (int a = 0; a < 8; a++) {
                rhs[3 * an[a] + 0] += fx;
                rhs[3 * an[a] + 1] += fy;
                rhs[3 * an[a] + 2] += fz;
            }
        }
    }

    rw_hex_template tpl;
    rw_hex_init_template(&tpl, mat->nu);

    double tol = params->tol > 0.0 ? params->tol : 1e-6;
    int max_iter = params->max_iter > 0 ? params->max_iter : 2000;
    res->iterations = rw_fem_pcg(g, &tpl, mat->E, NULL, params->fixed_dof,
                                 rhs, res->disp_m, tol, max_iter, &res->rel_res);

    /* Compute max displacement and strain energy */
    double umax2 = 0.0, U2 = 0.0;
    for (int n = 0; n < g->n_active_nodes; n++) {
        double ux = res->disp_m[3 * n + 0];
        double uy = res->disp_m[3 * n + 1];
        double uz = res->disp_m[3 * n + 2];
        double d2 = ux * ux + uy * uy + uz * uz;
        if (d2 > umax2) umax2 = d2;
    }
    res->u_max_mm = sqrt(umax2) * 1000.0;
    for (int i = 0; i < ndof; i++) {
        if (!params->fixed_dof[i]) U2 += res->disp_m[i] * rhs[i];
    }
    res->strain_energy_j = 0.5 * U2;

    /* Compute element-center stresses, von Mises, and principal stresses */
    double vm_max_pa = 0.0, pmax = -1e30, pmin = 1e30;
    double inv_h = 1.0 / (double)g->h;
    int nx = g->nx, ny = g->ny;
    for (int ac = 0; ac < g->n_active_cells; ac++) {
        int cid = g->active_to_cell[ac];
        int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
        int an[8];
        rw_cell_nodes(g, i, j, k, an);
        double ue[24];
        for (int a = 0; a < 8; a++) {
            ue[3 * a + 0] = res->disp_m[3 * an[a] + 0];
            ue[3 * a + 1] = res->disp_m[3 * an[a] + 1];
            ue[3 * a + 2] = res->disp_m[3 * an[a] + 2];
        }
        double eps[6] = {0}, sig[6] = {0};
        for (int r = 0; r < 6; r++) {
            double s = 0.0;
            for (int c = 0; c < 24; c++) s += tpl.B_center[r][c] * ue[c];
            eps[r] = s * inv_h;
        }
        for (int r = 0; r < 6; r++) {
            double s = 0.0;
            for (int c = 0; c < 6; c++) s += tpl.D_unit[r][c] * eps[c];
            sig[r] = mat->E * s;
            res->stress6_pa[6 * ac + r] = (float)sig[r];
        }
        double vm = sqrt(0.5 * ((sig[0] - sig[1]) * (sig[0] - sig[1]) +
                                (sig[1] - sig[2]) * (sig[1] - sig[2]) +
                                (sig[2] - sig[0]) * (sig[2] - sig[0])) +
                         3.0 * (sig[3] * sig[3] + sig[4] * sig[4] + sig[5] * sig[5]));
        res->von_mises_mpa[cid] = (float)(vm * 1e-6);
        if (vm > vm_max_pa) vm_max_pa = vm;

        double s1, s2, s3;
        rw_principal_stresses(sig, &s1, &s2, &s3);
        if (s1 > pmax) pmax = s1;
        if (s3 < pmin) pmin = s3;
    }
    res->von_mises_max_mpa = vm_max_pa * 1e-6;
    res->principal_max_mpa = pmax * 1e-6;
    res->principal_min_mpa = pmin * 1e-6;
    res->fos = (vm_max_pa > 1e-6) ? (mat->yield_pa / vm_max_pa) : 999.0;

    free(rhs);
    return 0;
}

/* ============================================================================
 * 4. Solver 2: 3D Modal / Natural Frequency Analysis (rw_sim_modal)
 * ============================================================================ */

typedef struct {
    int n_modes;                /* up to 4 */
    double freq_hz[4];
    double *modes;              /* [n_modes * 3 * n_active_nodes] M-normalized */
} rw_modal_result;

RW_SIM_DEF void rw_sim_modal_free(rw_modal_result *res) {
    if (!res) return;
    free(res->modes);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF int rw_sim_modal(const rw_sim_grid *g, const rw_material *mat,
                            const uint8_t *fixed_dof, int n_modes, int max_sub_iter,
                            rw_modal_result *res) {
    memset(res, 0, sizeof(*res));
    if (n_modes < 1) n_modes = 1;
    if (n_modes > 4) n_modes = 4;
    res->n_modes = n_modes;

    int ndof = 3 * g->n_active_nodes;
    res->modes = (double *)calloc((size_t)(n_modes * ndof), sizeof(double));
    double *M = (double *)calloc((size_t)ndof, sizeof(double));
    double *v = (double *)calloc((size_t)ndof, sizeof(double));
    double *rhs = (double *)calloc((size_t)ndof, sizeof(double));
    double *y = (double *)calloc((size_t)ndof, sizeof(double));
    double *Ky = (double *)calloc((size_t)ndof, sizeof(double));
    if (!res->modes || !M || !v || !rhs || !y || !Ky) {
        free(M); free(v); free(rhs); free(y); free(Ky);
        rw_sim_modal_free(res);
        return -1;
    }

    /* Build lumped nodal mass matrix */
    double dm = mat->rho * (double)g->h * (double)g->h * (double)g->h / 8.0;
    int nx = g->nx, ny = g->ny;
    for (int ac = 0; ac < g->n_active_cells; ac++) {
        int cid = g->active_to_cell[ac];
        int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
        int an[8];
        rw_cell_nodes(g, i, j, k, an);
        for (int a = 0; a < 8; a++) {
            M[3 * an[a] + 0] += dm;
            M[3 * an[a] + 1] += dm;
            M[3 * an[a] + 2] += dm;
        }
    }

    rw_hex_template tpl;
    rw_hex_init_template(&tpl, mat->nu);

    /* Inverse power iteration with M-orthogonal Gram-Schmidt deflation */
    for (int m = 0; m < n_modes; m++) {
        /* Deterministic pseudo-random initial guess */
        uint32_t seed = 1337u + (uint32_t)m * 7919u;
        double nrm = 0.0;
        for (int i = 0; i < ndof; i++) {
            if (fixed_dof[i]) { v[i] = 0.0; continue; }
            seed = seed * 1664525u + 1013904223u;
            v[i] = ((double)(seed & 0xFFFFu) / 32768.0) - 1.0;
        }
        /* Deflate against previous modes */
        for (int p = 0; p < m; p++) {
            const double *mp = &res->modes[p * ndof];
            double dot = 0.0;
            for (int i = 0; i < ndof; i++) dot += v[i] * M[i] * mp[i];
            for (int i = 0; i < ndof; i++) v[i] -= dot * mp[i];
        }
        for (int i = 0; i < ndof; i++) nrm += v[i] * M[i] * v[i];
        nrm = sqrt(nrm);
        if (nrm > 0.0) for (int i = 0; i < ndof; i++) v[i] /= nrm;

        double lambda = 0.0;
        for (int it = 0; it < max_sub_iter; it++) {
            for (int i = 0; i < ndof; i++) rhs[i] = fixed_dof[i] ? 0.0 : M[i] * v[i];
            memset(y, 0, (size_t)ndof * sizeof(double));
            rw_fem_pcg(g, &tpl, mat->E, NULL, fixed_dof, rhs, y, (it < 2 ? 2e-3 : 2e-4), 110, NULL);

            /* M-orthogonalize y against previous modes */
            for (int p = 0; p < m; p++) {
                const double *mp = &res->modes[p * ndof];
                double dot = 0.0;
                for (int i = 0; i < ndof; i++) dot += y[i] * M[i] * mp[i];
                for (int i = 0; i < ndof; i++) y[i] -= dot * mp[i];
            }

            double yMy = 0.0;
            for (int i = 0; i < ndof; i++) yMy += y[i] * M[i] * y[i];
            if (yMy < 1e-30) break;
            double inv_n = 1.0 / sqrt(yMy);
            for (int i = 0; i < ndof; i++) v[i] = y[i] * inv_n;

            rw_fem_matvec(g, &tpl, mat->E, NULL, fixed_dof, v, Ky);
            double vKv = 0.0;
            for (int i = 0; i < ndof; i++) vKv += v[i] * Ky[i];
            double lambda_new = vKv > 0.0 ? vKv : 0.0;
            if (it > 1 && fabs(lambda_new - lambda) / (lambda_new + 1e-30) < 1e-4) {
                lambda = lambda_new;
                break;
            }
            lambda = lambda_new;
        }
        memcpy(&res->modes[m * ndof], v, (size_t)ndof * sizeof(double));
        res->freq_hz[m] = sqrt(lambda) / (2.0 * M_PI);
    }

    free(M); free(v); free(rhs); free(y); free(Ky);
    return 0;
}

/* ============================================================================
 * 5. Solver 3: Linear Eigenvalue Buckling (rw_sim_buckling)
 * ============================================================================ */

typedef struct {
    double blf;                 /* Buckling Load Factor lambda_cr */
    double *mode;               /* [3 * n_active_nodes] */
    int iterations;
} rw_buckling_result;

RW_SIM_DEF void rw_sim_buckling_free(rw_buckling_result *res) {
    if (!res) return;
    free(res->mode);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF void rw_fem_kg_matvec(const rw_sim_grid *g, const float *stress6_pa,
                                 const uint8_t *fixed_dof,
                                 const double *v, double *out) {
    int ndof = 3 * g->n_active_nodes;
    memset(out, 0, (size_t)ndof * sizeof(double));
    const double gp = 1.0 / sqrt(3.0);
    const double detJ = 0.125;
    double h = (double)g->h;
    int nx = g->nx, ny = g->ny;

    /* Precompute dN at 8 Gauss points once */
    double dN[8][8][3];
    int gpi = 0;
    for (int gz = 0; gz < 2; gz++) {
        double zeta = gz ? gp : -gp;
        for (int gy = 0; gy < 2; gy++) {
            double eta = gy ? gp : -gp;
            for (int gx = 0; gx < 2; gx++, gpi++) {
                double xi = gx ? gp : -gp;
                for (int a = 0; a < 8; a++) {
                    double sx = (double)rw_hex_node_signs[a][0];
                    double sy = (double)rw_hex_node_signs[a][1];
                    double sz = (double)rw_hex_node_signs[a][2];
                    dN[gpi][a][0] = 0.25 * sx * (1.0 + sy * eta) * (1.0 + sz * zeta);
                    dN[gpi][a][1] = 0.25 * sy * (1.0 + sx * xi)  * (1.0 + sz * zeta);
                    dN[gpi][a][2] = 0.25 * sz * (1.0 + sx * xi)  * (1.0 + sy * eta);
                }
            }
        }
    }

    for (int ac = 0; ac < g->n_active_cells; ac++) {
        int cid = g->active_to_cell[ac];
        int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
        int an[8];
        rw_cell_nodes(g, i, j, k, an);
        const float *s = &stress6_pa[6 * ac];
        double sig[3][3] = {
            {s[0], s[3], s[5]},
            {s[3], s[1], s[4]},
            {s[5], s[4], s[2]}
        };
        double ve[8][3];
        for (int a = 0; a < 8; a++) {
            for (int d = 0; d < 3; d++) {
                int gd = 3 * an[a] + d;
                ve[a][d] = fixed_dof[gd] ? 0.0 : v[gd];
            }
        }
        /* For each Gauss point, accumulate G_ab = dN_a^T * sigma * dN_b * detJ * h */
        for (int p = 0; p < 8; p++) {
            for (int d = 0; d < 3; d++) {
                double grad_u[3] = {0, 0, 0};
                for (int b = 0; b < 8; b++) {
                    grad_u[0] += dN[p][b][0] * ve[b][d];
                    grad_u[1] += dN[p][b][1] * ve[b][d];
                    grad_u[2] += dN[p][b][2] * ve[b][d];
                }
                double s_grad[3] = {
                    sig[0][0] * grad_u[0] + sig[0][1] * grad_u[1] + sig[0][2] * grad_u[2],
                    sig[1][0] * grad_u[0] + sig[1][1] * grad_u[1] + sig[1][2] * grad_u[2],
                    sig[2][0] * grad_u[0] + sig[2][1] * grad_u[1] + sig[2][2] * grad_u[2]
                };
                for (int a = 0; a < 8; a++) {
                    int gd = 3 * an[a] + d;
                    if (fixed_dof[gd]) continue;
                    double dot = dN[p][a][0] * s_grad[0] +
                                 dN[p][a][1] * s_grad[1] +
                                 dN[p][a][2] * s_grad[2];
                    out[gd] += h * detJ * dot;
                }
            }
        }
    }
}

RW_SIM_DEF int rw_sim_buckling(const rw_sim_grid *g, const rw_material *mat,
                               const rw_static_result *prestress,
                               const uint8_t *fixed_dof, int max_iter,
                               rw_buckling_result *res) {
    memset(res, 0, sizeof(*res));
    int ndof = 3 * g->n_active_nodes;
    double *v = (double *)calloc((size_t)ndof, sizeof(double));
    double *rhs = (double *)calloc((size_t)ndof, sizeof(double));
    double *y = (double *)calloc((size_t)ndof, sizeof(double));
    double *Kv = (double *)calloc((size_t)ndof, sizeof(double));
    if (!v || !rhs || !y || !Kv) {
        free(v); free(rhs); free(y); free(Kv);
        return -1;
    }

    rw_hex_template tpl;
    rw_hex_init_template(&tpl, mat->nu);

    /* Initialize with lateral perturbation */
    uint32_t seed = 424242u;
    double nrm = 0.0;
    for (int i = 0; i < ndof; i++) {
        if (fixed_dof[i]) continue;
        seed = seed * 1664525u + 1013904223u;
        v[i] = ((double)(seed & 0xFFFFu) / 32768.0) - 1.0;
        nrm += v[i] * v[i];
    }
    nrm = sqrt(nrm);
    for (int i = 0; i < ndof; i++) v[i] /= nrm;

    double blf = 0.0;
    for (int it = 0; it < max_iter; it++) {
        rw_fem_kg_matvec(g, prestress->stress6_pa, fixed_dof, v, rhs);
        for (int i = 0; i < ndof; i++) rhs[i] = -rhs[i];
        memset(y, 0, (size_t)ndof * sizeof(double));
        rw_fem_pcg(g, &tpl, mat->E, NULL, fixed_dof, rhs, y, (it < 2 ? 2e-3 : 2e-4), 110, NULL);

        double yn = 0.0;
        for (int i = 0; i < ndof; i++) yn += y[i] * y[i];
        yn = sqrt(yn);
        if (yn < 1e-30) break;
        for (int i = 0; i < ndof; i++) v[i] = y[i] / yn;

        rw_fem_matvec(g, &tpl, mat->E, NULL, fixed_dof, v, Kv);
        rw_fem_kg_matvec(g, prestress->stress6_pa, fixed_dof, v, rhs);
        double vKv = 0.0, vKGv = 0.0;
        for (int i = 0; i < ndof; i++) {
            vKv += v[i] * Kv[i];
            vKGv += v[i] * rhs[i];
        }
        double blf_new = (fabs(vKGv) > 1e-30) ? (vKv / (-vKGv)) : 0.0;
        res->iterations = it + 1;
        if (it > 1 && fabs(blf_new - blf) / (fabs(blf_new) + 1e-30) < 1e-4) {
            blf = blf_new;
            break;
        }
        blf = blf_new;
    }

    res->blf = blf;
    res->mode = v;
    free(rhs); free(y); free(Kv);
    return 0;
}

/* ============================================================================
 * 6. Solver 4: 3D Steady-State Heat Conduction + Thermo-Mechanical (rw_sim_thermal)
 * ============================================================================ */

typedef struct {
    const uint8_t *is_dirichlet;    /* [n_cells] */
    const double *dirichlet_temp;   /* [n_cells] (deg C) */
    const double *heat_gen_w_m3;    /* [n_cells] volumetric heat source q''' (W/m^3) */
    double h_conv;                  /* Robin convection coeff (W/(m^2*K)) */
    double t_ambient;               /* Ambient temp T_inf (deg C) */
    double tol;
    int max_iter;
} rw_thermal_params;

typedef struct {
    float *temp_c;                  /* [n_cells] */
    double temp_min_c;
    double temp_max_c;
    double delta_t_c;
    double thermal_stress_mpa;      /* coupled E*alpha*dT/(1-nu) */
    double max_expansion_mm;        /* alpha*dT*L */
    int iterations;
    double rel_res;
} rw_thermal_result;

RW_SIM_DEF void rw_sim_thermal_free(rw_thermal_result *res) {
    if (!res) return;
    free(res->temp_c);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF int rw_sim_thermal(const rw_sim_grid *g, const rw_material *mat,
                              const rw_thermal_params *params, rw_thermal_result *res) {
    memset(res, 0, sizeof(*res));
    int na = g->n_active_cells;
    res->temp_c = (float *)calloc((size_t)g->n_cells, sizeof(float));
    double *x    = (double *)calloc((size_t)na, sizeof(double));
    double *b    = (double *)calloc((size_t)na, sizeof(double));
    double *diag = (double *)calloc((size_t)na, sizeof(double));
    double *r    = (double *)calloc((size_t)na, sizeof(double));
    double *z    = (double *)calloc((size_t)na, sizeof(double));
    double *p    = (double *)calloc((size_t)na, sizeof(double));
    double *Ap   = (double *)calloc((size_t)na, sizeof(double));
    if (!res->temp_c || !x || !b || !diag || !r || !z || !p || !Ap) {
        free(x); free(b); free(diag); free(r); free(z); free(p); free(Ap);
        rw_sim_thermal_free(res);
        return -1;
    }

    double h = (double)g->h;
    double g_cond = mat->k_cond * h;            /* k * A / d = k * h^2 / h = k * h */
    double g_conv = params->h_conv * h * h;     /* h_conv * A */
    double vol = h * h * h;
    int nx = g->nx, ny = g->ny, nz = g->nz;
    static const int dirs[6][3] = {
        {-1,0,0}, {1,0,0}, {0,-1,0}, {0,1,0}, {0,0,-1}, {0,0,1}
    };

    for (int ac = 0; ac < na; ac++) {
        int cid = g->active_to_cell[ac];
        if (params->is_dirichlet && params->is_dirichlet[cid]) {
            diag[ac] = 1.0;
            b[ac] = params->dirichlet_temp[cid];
            x[ac] = b[ac];
            continue;
        }
        int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
        double d = 0.0;
        double rhs = params->heat_gen_w_m3 ? params->heat_gen_w_m3[cid] * vol : 0.0;
        for (int s = 0; s < 6; s++) {
            int ni = i + dirs[s][0], nj = j + dirs[s][1], nk = k + dirs[s][2];
            int inside = (ni >= 0 && ni < nx && nj >= 0 && nj < ny && nk >= 0 && nk < nz);
            int ncid = inside ? rw_cell_idx(g, ni, nj, nk) : -1;
            int nsolid = inside && g->solid[ncid];
            if (nsolid) {
                if (params->is_dirichlet && params->is_dirichlet[ncid]) {
                    d += g_cond;
                    rhs += g_cond * params->dirichlet_temp[ncid];
                } else {
                    d += g_cond;
                }
            } else if (params->h_conv > 0.0) {
                /* Exposed boundary face: Robin convection */
                d += g_conv;
                rhs += g_conv * params->t_ambient;
            }
        }
        diag[ac] = d > 0.0 ? d : 1.0;
        b[ac] = rhs;
        x[ac] = params->t_ambient;
    }

    /* Matrix-vector closure inline */
    double bnorm2 = 0.0, rz = 0.0;
    for (int ac = 0; ac < na; ac++) {
        double Ax = 0.0;
        int cid = g->active_to_cell[ac];
        if (params->is_dirichlet && params->is_dirichlet[cid]) {
            Ax = x[ac];
        } else {
            int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
            Ax = diag[ac] * x[ac];
            for (int s = 0; s < 6; s++) {
                int ni = i + dirs[s][0], nj = j + dirs[s][1], nk = k + dirs[s][2];
                if (ni < 0 || ni >= nx || nj < 0 || nj >= ny || nk < 0 || nk >= nz) continue;
                int ncid = rw_cell_idx(g, ni, nj, nk);
                int nac = g->cell_to_active[ncid];
                if (nac >= 0 && !(params->is_dirichlet && params->is_dirichlet[ncid])) {
                    Ax -= g_cond * x[nac];
                }
            }
        }
        bnorm2 += b[ac] * b[ac];
        r[ac] = b[ac] - Ax;
        z[ac] = r[ac] / diag[ac];
        p[ac] = z[ac];
        rz += r[ac] * z[ac];
    }

    double bnorm = sqrt(bnorm2) > 1e-30 ? sqrt(bnorm2) : 1.0;
    double tol = params->tol > 0.0 ? params->tol : 1e-6;
    int max_iter = params->max_iter > 0 ? params->max_iter : 2000;
    int it = 0;
    for (it = 0; it < max_iter; it++) {
        for (int ac = 0; ac < na; ac++) {
            int cid = g->active_to_cell[ac];
            if (params->is_dirichlet && params->is_dirichlet[cid]) {
                Ap[ac] = p[ac];
                continue;
            }
            int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
            double sum = diag[ac] * p[ac];
            for (int s = 0; s < 6; s++) {
                int ni = i + dirs[s][0], nj = j + dirs[s][1], nk = k + dirs[s][2];
                if (ni < 0 || ni >= nx || nj < 0 || nj >= ny || nk < 0 || nk >= nz) continue;
                int ncid = rw_cell_idx(g, ni, nj, nk);
                int nac = g->cell_to_active[ncid];
                if (nac >= 0 && !(params->is_dirichlet && params->is_dirichlet[ncid])) {
                    sum -= g_cond * p[nac];
                }
            }
            Ap[ac] = sum;
        }
        double pAp = 0.0;
        for (int ac = 0; ac < na; ac++) pAp += p[ac] * Ap[ac];
        if (fabs(pAp) < 1e-30) break;
        double alpha = rz / pAp;
        double r2 = 0.0;
        for (int ac = 0; ac < na; ac++) {
            x[ac] += alpha * p[ac];
            r[ac] -= alpha * Ap[ac];
            r2 += r[ac] * r[ac];
        }
        res->rel_res = sqrt(r2) / bnorm;
        if (res->rel_res < tol) { it++; break; }
        double rz_new = 0.0;
        for (int ac = 0; ac < na; ac++) {
            z[ac] = r[ac] / diag[ac];
            rz_new += r[ac] * z[ac];
        }
        double beta = rz_new / rz;
        rz = rz_new;
        for (int ac = 0; ac < na; ac++) p[ac] = z[ac] + beta * p[ac];
    }
    res->iterations = it;

    double tmin = 1e30, tmax = -1e30;
    for (int ac = 0; ac < na; ac++) {
        int cid = g->active_to_cell[ac];
        res->temp_c[cid] = (float)x[ac];
        if (x[ac] < tmin) tmin = x[ac];
        if (x[ac] > tmax) tmax = x[ac];
    }
    res->temp_min_c = tmin;
    res->temp_max_c = tmax;
    res->delta_t_c = tmax - tmin;
    res->thermal_stress_mpa = (mat->E * mat->alpha_exp * res->delta_t_c / (1.0 - mat->nu)) * 1e-6;
    double L = (double)(g->bmax[0] - g->bmin[0]);
    res->max_expansion_mm = mat->alpha_exp * res->delta_t_c * L * 1000.0;

    free(x); free(b); free(diag); free(r); free(z); free(p); free(Ap);
    return 0;
}

/* ============================================================================
 * 7. Solver 5: 3D D3Q19 Lattice-Boltzmann (LBM-BGK) CFD (rw_sim_cfd)
 * ============================================================================ */

static const int rw_d3q19_c[19][3] = {
    { 0, 0, 0},
    { 1, 0, 0}, {-1, 0, 0}, { 0, 1, 0}, { 0,-1, 0}, { 0, 0, 1}, { 0, 0,-1},
    { 1, 1, 0}, {-1,-1, 0}, { 1,-1, 0}, {-1, 1, 0},
    { 1, 0, 1}, {-1, 0,-1}, { 1, 0,-1}, {-1, 0, 1},
    { 0, 1, 1}, { 0,-1,-1}, { 0, 1,-1}, { 0,-1, 1}
};
static const int rw_d3q19_opp[19] = {
    0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17
};
static const double rw_d3q19_w[19] = {
    12.0/36.0,
    2.0/36.0, 2.0/36.0, 2.0/36.0, 2.0/36.0, 2.0/36.0, 2.0/36.0,
    1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0,
    1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0
};

typedef struct {
    double u_inlet_lat;     /* lattice inlet velocity (e.g. 0.04) */
    double tau;             /* BGK relaxation time (> 0.5, e.g. 0.8) */
    double rho_phys;        /* fluid density (kg/m^3, e.g. 1.225 air or 998 water) */
    double u_inlet_phys;    /* physical inlet velocity (m/s) */
    double char_len_m;      /* characteristic obstacle length (m) */
    int steps;              /* number of LBM timesteps */
} rw_cfd_params;

typedef struct {
    float *vel_mag_m_s;     /* [n_cells] */
    float *vel_xyz_m_s;     /* [n_cells * 3] */
    float *pressure_pa;     /* [n_cells] */
    double peak_vel_m_s;
    double pressure_drop_pa;
    double reynolds;
    double drag_force_n;
    double drag_coeff_cd;
} rw_cfd_result;

RW_SIM_DEF void rw_sim_cfd_free(rw_cfd_result *res) {
    if (!res) return;
    free(res->vel_mag_m_s);
    free(res->vel_xyz_m_s);
    free(res->pressure_pa);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF int rw_sim_cfd(const rw_sim_grid *g, const rw_cfd_params *params,
                          rw_cfd_result *res) {
    memset(res, 0, sizeof(*res));
    int nc = g->n_cells;
    int nx = g->nx, ny = g->ny, nz = g->nz;
    float *f_cur = (float *)calloc((size_t)nc * 19, sizeof(float));
    float *f_nxt = (float *)calloc((size_t)nc * 19, sizeof(float));
    res->vel_mag_m_s = (float *)calloc((size_t)nc, sizeof(float));
    res->vel_xyz_m_s = (float *)calloc((size_t)nc * 3, sizeof(float));
    res->pressure_pa = (float *)calloc((size_t)nc, sizeof(float));
    if (!f_cur || !f_nxt || !res->vel_mag_m_s || !res->vel_xyz_m_s || !res->pressure_pa) {
        free(f_cur); free(f_nxt); rw_sim_cfd_free(res); return -1;
    }

    double u0 = params->u_inlet_lat;
    double tau = params->tau;
    double inv_tau = 1.0 / tau;
    double nu_lat = (tau - 0.5) / 3.0;

    /* Initialize equilibrium distribution moving in +X */
    for (int id = 0; id < nc; id++) {
        for (int q = 0; q < 19; q++) {
            double cu = 3.0 * (rw_d3q19_c[q][0] * u0);
            double feq = rw_d3q19_w[q] * (1.0 + cu + 0.5 * cu * cu - 1.5 * u0 * u0);
            f_cur[19 * id + q] = (float)feq;
        }
    }

    double drag_lat = 0.0;
    for (int step = 0; step < params->steps; step++) {
        double step_drag = 0.0;
        for (int k = 0; k < nz; k++) {
            for (int j = 0; j < ny; j++) {
                for (int i = 0; i < nx; i++) {
                    int id = rw_cell_idx(g, i, j, k);
                    if (g->solid[id]) continue;
                    const float *fq = &f_cur[19 * id];
                    double rho = 0.0, ux = 0.0, uy = 0.0, uz = 0.0;
                    for (int q = 0; q < 19; q++) {
                        double val = (double)fq[q];
                        rho += val;
                        ux += val * rw_d3q19_c[q][0];
                        uy += val * rw_d3q19_c[q][1];
                        uz += val * rw_d3q19_c[q][2];
                    }
                    if (rho > 1e-9) { ux /= rho; uy /= rho; uz /= rho; }
                    if (i == 0) { rho = 1.0; ux = u0; uy = 0.0; uz = 0.0; }
                    double u2 = ux * ux + uy * uy + uz * uz;

                    for (int q = 0; q < 19; q++) {
                        double cu = 3.0 * (rw_d3q19_c[q][0] * ux +
                                           rw_d3q19_c[q][1] * uy +
                                           rw_d3q19_c[q][2] * uz);
                        double feq = rw_d3q19_w[q] * rho * (1.0 + cu + 0.5 * cu * cu - 1.5 * u2);
                        double fpost = (double)fq[q] - inv_tau * ((double)fq[q] - feq);
                        if (i == 0) fpost = feq;

                        int ni = i + rw_d3q19_c[q][0];
                        int nj = j + rw_d3q19_c[q][1];
                        int nk = k + rw_d3q19_c[q][2];
                        /* Open outlet / periodic wrap in Y,Z */
                        if (nj < 0) nj += ny; else if (nj >= ny) nj -= ny;
                        if (nk < 0) nk += nz; else if (nk >= nz) nk -= nz;
                        if (ni < 0) {
                            f_nxt[19 * id + rw_d3q19_opp[q]] = (float)fpost;
                        } else if (ni >= nx) {
                            /* Zero-gradient outlet */
                            f_nxt[19 * id + q] = (float)fpost;
                        } else {
                            int nid = rw_cell_idx(g, ni, nj, nk);
                            if (g->solid[nid]) {
                                /* Half-way bounce-back + momentum exchange drag */
                                f_nxt[19 * id + rw_d3q19_opp[q]] = (float)fpost;
                                step_drag += 2.0 * rw_d3q19_c[q][0] * fpost;
                            } else {
                                f_nxt[19 * nid + q] = (float)fpost;
                            }
                        }
                    }
                }
            }
        }
        float *tmp = f_cur; f_cur = f_nxt; f_nxt = tmp;
        drag_lat = step_drag;
    }

    /* Extract physical fields */
    double vel_scale = (u0 > 1e-12) ? (params->u_inlet_phys / u0) : 1.0;
    double p_scale = params->rho_phys * vel_scale * vel_scale;
    double p_in = 0.0, p_out = 0.0;
    int n_in = 0, n_out = 0;
    double peak_u = 0.0;
    int n_solid_obs = 0;

    for (int k = 0; k < nz; k++) {
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                int id = rw_cell_idx(g, i, j, k);
                if (g->solid[id]) { n_solid_obs++; continue; }
                const float *fq = &f_cur[19 * id];
                double rho = 0.0, ux = 0.0, uy = 0.0, uz = 0.0;
                for (int q = 0; q < 19; q++) {
                    double val = (double)fq[q];
                    rho += val;
                    ux += val * rw_d3q19_c[q][0];
                    uy += val * rw_d3q19_c[q][1];
                    uz += val * rw_d3q19_c[q][2];
                }
                if (rho > 1e-9) { ux /= rho; uy /= rho; uz /= rho; }
                double umag = sqrt(ux * ux + uy * uy + uz * uz) * vel_scale;
                double p_phys = ((rho - 1.0) / 3.0) * p_scale;
                res->vel_mag_m_s[id] = (float)umag;
                res->vel_xyz_m_s[3 * id + 0] = (float)(ux * vel_scale);
                res->vel_xyz_m_s[3 * id + 1] = (float)(uy * vel_scale);
                res->vel_xyz_m_s[3 * id + 2] = (float)(uz * vel_scale);
                res->pressure_pa[id] = (float)p_phys;
                if (umag > peak_u) peak_u = umag;
                if (i == 0) { p_in += p_phys; n_in++; }
                if (i == nx - 1) { p_out += p_phys; n_out++; }
            }
        }
    }

    res->peak_vel_m_s = peak_u;
    res->pressure_drop_pa = (n_in > 0 && n_out > 0) ? (p_in / n_in - p_out / n_out) : 0.0;
    double L_lat = params->char_len_m / (double)g->h;
    res->reynolds = (nu_lat > 1e-12) ? (u0 * L_lat / nu_lat) : 0.0;
    double force_scale = p_scale * (double)g->h * (double)g->h;
    res->drag_force_n = drag_lat * force_scale;
    double A_ref = params->char_len_m * params->char_len_m;
    res->drag_coeff_cd = (n_solid_obs > 0 && A_ref > 1e-12)
        ? (2.0 * fabs(res->drag_force_n) / (params->rho_phys * params->u_inlet_phys * params->u_inlet_phys * A_ref))
        : 0.0;

    free(f_cur); free(f_nxt);
    return 0;
}

/* RK2 3D streamline integrator */
RW_SIM_DEF int rw_sim_cfd_trace_streamline(const rw_sim_grid *g, const float *vel_xyz,
                                           const float seed[3], float dt, int max_pts,
                                           float *out_pts) {
    float x = seed[0], y = seed[1], z = seed[2];
    int count = 0;
    for (int s = 0; s < max_pts; s++) {
        if (x < g->bmin[0] || x > g->bmax[0] ||
            y < g->bmin[1] || y > g->bmax[1] ||
            z < g->bmin[2] || z > g->bmax[2]) break;
        out_pts[3 * count + 0] = x;
        out_pts[3 * count + 1] = y;
        out_pts[3 * count + 2] = z;
        count++;
        int i = (int)((x - g->bmin[0]) / g->hx);
        int j = (int)((y - g->bmin[1]) / g->hy);
        int k = (int)((z - g->bmin[2]) / g->hz);
        if (i < 0 || i >= g->nx || j < 0 || j >= g->ny || k < 0 || k >= g->nz) break;
        int id = rw_cell_idx(g, i, j, k);
        if (g->solid[id]) break;
        float vx = vel_xyz[3 * id + 0], vy = vel_xyz[3 * id + 1], vz = vel_xyz[3 * id + 2];
        float xm = x + 0.5f * dt * vx, ym = y + 0.5f * dt * vy, zm = z + 0.5f * dt * vz;
        int im = (int)((xm - g->bmin[0]) / g->hx);
        int jm = (int)((ym - g->bmin[1]) / g->hy);
        int km = (int)((zm - g->bmin[2]) / g->hz);
        if (im >= 0 && im < g->nx && jm >= 0 && jm < g->ny && km >= 0 && km < g->nz) {
            int idm = rw_cell_idx(g, im, jm, km);
            vx = vel_xyz[3 * idm + 0]; vy = vel_xyz[3 * idm + 1]; vz = vel_xyz[3 * idm + 2];
        }
        x += dt * vx; y += dt * vy; z += dt * vz;
    }
    return count;
}

/* ============================================================================
 * 8. Solver 6: High-Cycle Fatigue & S-N Life (rw_sim_fatigue)
 * ============================================================================ */

typedef struct {
    double stress_ratio_r;      /* R = sigma_min / sigma_max (-1 = fully reversed) */
    double n_req_cycles;        /* required life cycles */
    double endurance_frac;      /* Se / Su, default 0.5 */
} rw_fatigue_params;

typedef struct {
    float *log10_nf;            /* [n_cells] */
    double min_cycles_nf;
    double max_damage_miner;
    double basquin_b;
    double max_goodman_eq_mpa;
} rw_fatigue_result;

RW_SIM_DEF void rw_sim_fatigue_free(rw_fatigue_result *res) {
    if (!res) return;
    free(res->log10_nf);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF int rw_sim_fatigue(const rw_sim_grid *g, const rw_material *mat,
                              const float *von_mises_mpa,
                              const rw_fatigue_params *params,
                              rw_fatigue_result *res) {
    memset(res, 0, sizeof(*res));
    res->log10_nf = (float *)calloc((size_t)g->n_cells, sizeof(float));
    if (!res->log10_nf) return -1;

    double Su = mat->ult_pa * 1e-6;
    double Se = (params->endurance_frac > 0.0 ? params->endurance_frac : 0.5) * Su;
    double S1000 = 0.9 * Su;
    /* Basquin S = a * N^b anchored at (10^3, 0.9*Su) and (10^6, Se) */
    double b = log10(Se / S1000) / 3.0;
    double a = S1000 / pow(1e3, b);
    res->basquin_b = b;

    double R = params->stress_ratio_r;
    double min_nf = 1e12;
    double max_eq = 0.0;

    for (int id = 0; id < g->n_cells; id++) {
        if (!g->solid[id]) { res->log10_nf[id] = 12.0f; continue; }
        double smax = (double)von_mises_mpa[id];
        double smin = R * smax;
        double sa = 0.5 * (smax - smin);
        double sm = 0.5 * (smax + smin);
        double denom = 1.0 - sm / Su;
        double seq = (denom > 1e-6) ? (sa / denom) : (Su * 10.0);
        if (seq > max_eq) max_eq = seq;

        double nf = 1e12;
        if (seq >= Su) nf = 1.0;
        else if (seq > Se) nf = pow(seq / a, 1.0 / b);
        if (nf > 1e12) nf = 1e12;
        if (nf < 1.0) nf = 1.0;
        res->log10_nf[id] = (float)log10(nf);
        if (nf < min_nf) min_nf = nf;
    }

    res->min_cycles_nf = min_nf;
    res->max_damage_miner = params->n_req_cycles / min_nf;
    res->max_goodman_eq_mpa = max_eq;
    return 0;
}

/* ============================================================================
 * 9. Solver 7: Multibody Kinematics & Gear/Spring Dynamics (rw_sim_motion)
 * ============================================================================ */

typedef struct {
    double motor_torque_nm;     /* applied input torque */
    double inertia_kgm2;        /* equivalent rotor + load inertia */
    double stiffness_nm_rad;    /* torsional spring stiffness */
    double damping_nms_rad;     /* torsional damping */
    double gear_ratio;          /* output/input speed reduction (> 1) */
    double mesh_efficiency;     /* per-stage efficiency (0..1) */
    double pitch_radius_m;      /* gear pitch radius (m) */
    double pressure_angle_deg;  /* typically 20 deg */
    double t_end_s;
    double dt_s;
} rw_motion_params;

typedef struct {
    double final_omega_rad_s;
    double peak_omega_rad_s;
    double output_torque_nm;
    double contact_force_n;
    double radial_force_n;
    double mech_efficiency;
    double peak_dlf;            /* Dynamic Load Factor = max(theta)/theta_static */
} rw_motion_result;

RW_SIM_DEF void rw_sim_motion(const rw_motion_params *p, rw_motion_result *res) {
    memset(res, 0, sizeof(*res));
    /* RK4 integration of J*ddtheta + c*dtheta + k*theta = T_motor */
    double th = 0.0, om = 0.0;
    double peak_th = 0.0, peak_om = 0.0;
    int steps = (int)(p->t_end_s / p->dt_s);
    double invJ = 1.0 / p->inertia_kgm2;
    double dt = p->dt_s;

    for (int s = 0; s < steps; s++) {
        double k1_th = om;
        double k1_om = (p->motor_torque_nm - p->damping_nms_rad * om - p->stiffness_nm_rad * th) * invJ;

        double th2 = th + 0.5 * dt * k1_th, om2 = om + 0.5 * dt * k1_om;
        double k2_th = om2;
        double k2_om = (p->motor_torque_nm - p->damping_nms_rad * om2 - p->stiffness_nm_rad * th2) * invJ;

        double th3 = th + 0.5 * dt * k2_th, om3 = om + 0.5 * dt * k2_om;
        double k3_th = om3;
        double k3_om = (p->motor_torque_nm - p->damping_nms_rad * om3 - p->stiffness_nm_rad * th3) * invJ;

        double th4 = th + dt * k3_th, om4 = om + dt * k3_om;
        double k4_th = om4;
        double k4_om = (p->motor_torque_nm - p->damping_nms_rad * om4 - p->stiffness_nm_rad * th4) * invJ;

        th += (dt / 6.0) * (k1_th + 2.0 * k2_th + 2.0 * k3_th + k4_th);
        om += (dt / 6.0) * (k1_om + 2.0 * k2_om + 2.0 * k3_om + k4_om);
        if (fabs(th) > peak_th) peak_th = fabs(th);
        if (fabs(om) > peak_om) peak_om = fabs(om);
    }

    double th_static = p->motor_torque_nm / p->stiffness_nm_rad;
    res->final_omega_rad_s = om;
    res->peak_omega_rad_s = peak_om;
    res->mech_efficiency = p->mesh_efficiency;
    res->output_torque_nm = p->motor_torque_nm * p->gear_ratio * p->mesh_efficiency;
    res->contact_force_n = res->output_torque_nm / p->pitch_radius_m;
    res->radial_force_n = res->contact_force_n * tan(p->pressure_angle_deg * M_PI / 180.0);
    res->peak_dlf = (th_static > 1e-12) ? (peak_th / th_static) : 1.0;
}

/* ============================================================================
 * 10. Solver 8: Drop Test / Explicit Impact Dynamics (rw_sim_drop)
 * ============================================================================ */

typedef struct {
    double drop_height_m;       /* H (m) */
    double mass_kg;             /* impacting mass (kg) */
    double contact_radius_m;    /* effective Hertzian curvature radius R (m) */
    double contact_area_m2;     /* structural impact area (m^2) */
    double damping_ratio;       /* structural damping zeta */
    double dt_s;                /* explicit timestep */
} rw_drop_params;

typedef struct {
    double impact_vel_m_s;      /* v0 = sqrt(2*g*H) */
    double peak_accel_g;        /* peak deceleration in G */
    double peak_force_n;
    double contact_duration_s;
    double peak_stress_mpa;
    double rebound_coeff;
} rw_drop_result;

RW_SIM_DEF void rw_sim_drop(const rw_material *mat, const rw_drop_params *p,
                            rw_drop_result *res) {
    memset(res, 0, sizeof(*res));
    const double g = 9.80665;
    double v0 = sqrt(2.0 * g * p->drop_height_m);
    res->impact_vel_m_s = v0;

    /* Hertzian reduced modulus against rigid floor: E* = E / (1 - nu^2) */
    double E_star = mat->E / (1.0 - mat->nu * mat->nu);
    double k_h = (4.0 / 3.0) * E_star * sqrt(p->contact_radius_m);

    /* Explicit Velocity-Verlet integration during contact */
    double d = 0.0, v = v0;
    double c_eq = 2.0 * p->damping_ratio * sqrt(p->mass_kg * (k_h * sqrt(1e-4)));
    double peak_f = 0.0;
    double t = 0.0;
    double dt = p->dt_s > 0.0 ? p->dt_s : 1e-7;
    int max_steps = 200000;
    int started = 0;

    for (int s = 0; s < max_steps; s++) {
        double f_el = (d > 0.0) ? (k_h * pow(d, 1.5)) : 0.0;
        double f_damp = (d > 0.0) ? (c_eq * v) : 0.0;
        double f_tot = f_el + f_damp;
        if (f_tot < 0.0) f_tot = 0.0;
        if (f_tot > peak_f) peak_f = f_tot;

        double a = -f_tot / p->mass_kg;
        v += 0.5 * a * dt;
        d += v * dt;
        double f_el2 = (d > 0.0) ? (k_h * pow(d, 1.5)) : 0.0;
        double f_damp2 = (d > 0.0) ? (c_eq * v) : 0.0;
        double f_tot2 = f_el2 + f_damp2;
        if (f_tot2 < 0.0) f_tot2 = 0.0;
        double a2 = -f_tot2 / p->mass_kg;
        v += 0.5 * a2 * dt;
        t += dt;

        if (d > 0.0) started = 1;
        if (started && d <= 0.0) break;
    }

    res->peak_force_n = peak_f;
    res->peak_accel_g = (peak_f / p->mass_kg) / g;
    res->contact_duration_s = t;
    res->peak_stress_mpa = (p->contact_area_m2 > 1e-12) ? ((peak_f / p->contact_area_m2) * 1e-6) : 0.0;
    res->rebound_coeff = (v0 > 1e-9) ? (fabs(v) / v0) : 0.0;
}

/* ============================================================================
 * 11. Solver 9a: 3D SIMP Topology Optimization (rw_sim_topopt)
 * ============================================================================ */

typedef struct {
    double vol_frac;            /* target volume fraction (0.25 .. 0.65) */
    double penal;               /* SIMP penalty p = 3.0 */
    double r_min;               /* filter radius in voxels (e.g. 1.5) */
    double rho_cut;             /* iso-density threshold (e.g. 0.5) */
    int max_iters;              /* OC iterations (e.g. 15..25) */
    int pcg_max_iter;
} rw_topopt_params;

typedef struct {
    float *density;             /* [n_cells] in [0, 1] */
    uint8_t *solid_opt;         /* [n_cells] extracted rho >= rho_cut */
    double compliance_init;
    double compliance_final;
    double compliance_hist[32];
    int iters_done;
    double achieved_vol_frac;
} rw_topopt_result;

RW_SIM_DEF void rw_sim_topopt_free(rw_topopt_result *res) {
    if (!res) return;
    free(res->density);
    free(res->solid_opt);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF int rw_sim_topopt(const rw_sim_grid *g, const rw_material *mat,
                             const uint8_t *fixed_dof, const double *force_n,
                             const rw_topopt_params *params,
                             rw_topopt_result *res) {
    memset(res, 0, sizeof(*res));
    int na = g->n_active_cells;
    int ndof = 3 * g->n_active_nodes;
    int nx = g->nx, ny = g->ny, nz = g->nz;

    double *x      = (double *)malloc((size_t)na * sizeof(double));
    double *x_new  = (double *)malloc((size_t)na * sizeof(double));
    double *x_pen  = (double *)malloc((size_t)na * sizeof(double));
    double *dc     = (double *)malloc((size_t)na * sizeof(double));
    double *dc_f   = (double *)malloc((size_t)na * sizeof(double));
    double *u      = (double *)calloc((size_t)ndof, sizeof(double));
    res->density   = (float *)calloc((size_t)g->n_cells, sizeof(float));
    res->solid_opt = (uint8_t *)calloc((size_t)g->n_cells, 1);
    if (!x || !x_new || !x_pen || !dc || !dc_f || !u || !res->density || !res->solid_opt) {
        free(x); free(x_new); free(x_pen); free(dc); free(dc_f); free(u);
        rw_sim_topopt_free(res);
        return -1;
    }

    double emin = 1e-3;
    double p = params->penal > 0.0 ? params->penal : 3.0;
    double vf = params->vol_frac;
    double rmin = params->r_min > 0.0 ? params->r_min : 1.5;
    int r_ceil = (int)ceil(rmin);
    int n_iters = params->max_iters > 0 ? params->max_iters : 18;
    if (n_iters > 32) n_iters = 32;

    for (int ac = 0; ac < na; ac++) x[ac] = vf;

    rw_hex_template tpl;
    rw_hex_init_template(&tpl, mat->nu);

    for (int it = 0; it < n_iters; it++) {
        for (int ac = 0; ac < na; ac++) x_pen[ac] = emin + (1.0 - emin) * pow(x[ac], p);
        rw_fem_pcg(g, &tpl, mat->E, x_pen, fixed_dof, force_n, u, 1e-4,
                   params->pcg_max_iter > 0 ? params->pcg_max_iter : 400, NULL);

        double comp = 0.0;
        for (int ac = 0; ac < na; ac++) {
            int cid = g->active_to_cell[ac];
            int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
            int an[8];
            rw_cell_nodes(g, i, j, k, an);
            double ue[24];
            for (int a = 0; a < 8; a++) {
                ue[3 * a + 0] = u[3 * an[a] + 0];
                ue[3 * a + 1] = u[3 * an[a] + 1];
                ue[3 * a + 2] = u[3 * an[a] + 2];
            }
            double ce = 0.0;
            for (int r = 0; r < 24; r++) {
                double s = 0.0;
                for (int c = 0; c < 24; c++) s += tpl.K0[r][c] * ue[c];
                ce += ue[r] * s;
            }
            ce *= mat->E * (double)g->h;
            comp += x_pen[ac] * ce;
            dc[ac] = -p * (1.0 - emin) * pow(x[ac], p - 1.0) * ce;
        }
        if (it == 0) res->compliance_init = comp;
        res->compliance_final = comp;
        res->compliance_hist[it] = comp;
        res->iters_done = it + 1;

        /* Mesh-independent sensitivity filter */
        for (int ac = 0; ac < na; ac++) {
            int cid = g->active_to_cell[ac];
            int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
            double num = 0.0, den = 0.0;
            for (int dk = -r_ceil; dk <= r_ceil; dk++) {
                int nk = k + dk;
                if (nk < 0 || nk >= nz) continue;
                for (int dj = -r_ceil; dj <= r_ceil; dj++) {
                    int nj = j + dj;
                    if (nj < 0 || nj >= ny) continue;
                    for (int di = -r_ceil; di <= r_ceil; di++) {
                        int ni = i + di;
                        if (ni < 0 || ni >= nx) continue;
                        int nac = g->cell_to_active[rw_cell_idx(g, ni, nj, nk)];
                        if (nac < 0) continue;
                        double dist = sqrt((double)(di * di + dj * dj + dk * dk));
                        double w = rmin - dist;
                        if (w > 0.0) {
                            num += w * x[nac] * dc[nac];
                            den += w;
                        }
                    }
                }
            }
            dc_f[ac] = (den > 0.0 && x[ac] > 1e-6) ? (num / (x[ac] * den)) : dc[ac];
        }

        /* Optimality Criteria (OC) bisection */
        double l1 = 0.0, l2 = 1e9, move = 0.2;
        while ((l2 - l1) / (l1 + l2 + 1e-30) > 1e-3) {
            double lmid = 0.5 * (l1 + l2);
            double sum = 0.0;
            for (int ac = 0; ac < na; ac++) {
                double be = (-dc_f[ac] > 0.0) ? sqrt(-dc_f[ac] / lmid) : 0.0;
                double xn = x[ac] * be;
                if (xn < x[ac] - move) xn = x[ac] - move;
                if (xn > x[ac] + move) xn = x[ac] + move;
                if (xn < 0.001) xn = 0.001;
                if (xn > 1.0) xn = 1.0;
                x_new[ac] = xn;
                sum += xn;
            }
            if (sum > vf * (double)na) l1 = lmid;
            else l2 = lmid;
        }
        memcpy(x, x_new, (size_t)na * sizeof(double));
    }

    int opt_count = 0;
    double cut = params->rho_cut > 0.0 ? params->rho_cut : 0.5;
    for (int ac = 0; ac < na; ac++) {
        int cid = g->active_to_cell[ac];
        res->density[cid] = (float)x[ac];
        if (x[ac] >= cut) {
            res->solid_opt[cid] = 1;
            opt_count++;
        }
    }
    res->achieved_vol_frac = (na > 0) ? ((double)opt_count / (double)na) : 0.0;

    free(x); free(x_new); free(x_pen); free(dc); free(dc_f); free(u);
    return 0;
}

/* ============================================================================
 * 12. Solver 9b: Hele-Shaw Injection Molding Flow (rw_sim_plastics)
 * ============================================================================ */

typedef struct {
    const int *gate_cells;      /* array of flat cell indices */
    int n_gates;
    double flow_speed_m_s;      /* effective melt front speed */
    double viscosity_pa_s;      /* melt viscosity (e.g. 150 Pa*s) */
    double wall_thickness_m;    /* s (m) */
    double t_melt_c;            /* melt temp (e.g. 240 C) */
    double t_mold_c;            /* mold temp (e.g. 60 C) */
    double t_eject_c;           /* ejection temp (e.g. 100 C) */
    double alpha_th_m2_s;       /* thermal diffusivity (e.g. 1.2e-7 m^2/s) */
} rw_plastics_params;

typedef struct {
    float *fill_time_s;         /* [n_cells] */
    uint8_t *weld_line;         /* [n_cells] 1 if two gates meet */
    uint8_t *air_trap;          /* [n_cells] 1 if local maximum of fill time */
    double max_fill_time_s;
    double peak_pressure_mpa;
    double cooling_time_s;
    int weld_line_count;
    int air_trap_count;
} rw_plastics_result;

RW_SIM_DEF void rw_sim_plastics_free(rw_plastics_result *res) {
    if (!res) return;
    free(res->fill_time_s);
    free(res->weld_line);
    free(res->air_trap);
    memset(res, 0, sizeof(*res));
}

RW_SIM_DEF int rw_sim_plastics(const rw_sim_grid *g, const rw_plastics_params *p,
                               rw_plastics_result *res) {
    memset(res, 0, sizeof(*res));
    int nc = g->n_cells;
    int nx = g->nx, ny = g->ny, nz = g->nz;
    res->fill_time_s = (float *)malloc((size_t)nc * sizeof(float));
    res->weld_line   = (uint8_t *)calloc((size_t)nc, 1);
    res->air_trap    = (uint8_t *)calloc((size_t)nc, 1);
    int16_t *gate_id = (int16_t *)malloc((size_t)nc * sizeof(int16_t));
    if (!res->fill_time_s || !res->weld_line || !res->air_trap || !gate_id) {
        free(gate_id); rw_sim_plastics_free(res); return -1;
    }

    for (int i = 0; i < nc; i++) { res->fill_time_s[i] = 1e9f; gate_id[i] = -1; }
    for (int gi = 0; gi < p->n_gates; gi++) {
        int gc = p->gate_cells[gi];
        if (gc >= 0 && gc < nc && g->solid[gc]) {
            res->fill_time_s[gc] = 0.0f;
            gate_id[gc] = (int16_t)gi;
        }
    }

    /* Fast-sweeping Eikonal / geodesic melt front propagation */
    double dt_step = (double)g->h / (p->flow_speed_m_s > 1e-6 ? p->flow_speed_m_s : 0.1);
    static const int dirs[6][3] = {
        {-1,0,0}, {1,0,0}, {0,-1,0}, {0,1,0}, {0,0,-1}, {0,0,1}
    };
    int max_sweeps = 64;
    for (int sw = 0; sw < max_sweeps; sw++) {
        int changed = 0;
        for (int ac = 0; ac < g->n_active_cells; ac++) {
            int cid = g->active_to_cell[ac];
            int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
            float best = res->fill_time_s[cid];
            int16_t best_g = gate_id[cid];
            for (int d = 0; d < 6; d++) {
                int ni = i + dirs[d][0], nj = j + dirs[d][1], nk = k + dirs[d][2];
                if (ni < 0 || ni >= nx || nj < 0 || nj >= ny || nk < 0 || nk >= nz) continue;
                int ncid = rw_cell_idx(g, ni, nj, nk);
                if (!g->solid[ncid]) continue;
                float cand = res->fill_time_s[ncid] + (float)dt_step;
                if (cand < best - 1e-6f) {
                    best = cand;
                    best_g = gate_id[ncid];
                    changed = 1;
                }
            }
            res->fill_time_s[cid] = best;
            gate_id[cid] = best_g;
        }
        if (!changed) break;
    }

    double max_t = 0.0;
    int weld_cnt = 0, trap_cnt = 0;
    for (int ac = 0; ac < g->n_active_cells; ac++) {
        int cid = g->active_to_cell[ac];
        float tc = res->fill_time_s[cid];
        if (tc < 1e8f && tc > max_t) max_t = tc;
        int i = cid % nx, j = (cid / nx) % ny, k = cid / (nx * ny);
        int is_max = 1, is_weld = 0;
        for (int d = 0; d < 6; d++) {
            int ni = i + dirs[d][0], nj = j + dirs[d][1], nk = k + dirs[d][2];
            if (ni < 0 || ni >= nx || nj < 0 || nj >= ny || nk < 0 || nk >= nz) continue;
            int ncid = rw_cell_idx(g, ni, nj, nk);
            if (!g->solid[ncid]) continue;
            if (res->fill_time_s[ncid] > tc + 1e-5f) is_max = 0;
            if (gate_id[ncid] >= 0 && gate_id[cid] >= 0 && gate_id[ncid] != gate_id[cid]) {
                is_weld = 1;
            }
        }
        if (is_weld) { res->weld_line[cid] = 1; weld_cnt++; }
        if (is_max && tc > 0.0f) { res->air_trap[cid] = 1; trap_cnt++; }
    }

    res->max_fill_time_s = max_t;
    res->weld_line_count = weld_cnt;
    res->air_trap_count = trap_cnt;
    /* Hele-Shaw channel pressure drop: dP = 12 * mu * L * V / s^2 */
    double L_flow = max_t * p->flow_speed_m_s;
    double s = p->wall_thickness_m > 1e-5 ? p->wall_thickness_m : 0.002;
    res->peak_pressure_mpa = (12.0 * p->viscosity_pa_s * L_flow * p->flow_speed_m_s / (s * s)) * 1e-6;
    /* Analytical cooling time formula */
    double ratio = (4.0 / M_PI) * (p->t_melt_c - p->t_mold_c) / (p->t_eject_c - p->t_mold_c);
    res->cooling_time_s = (s * s / (M_PI * M_PI * p->alpha_th_m2_s)) * log(ratio > 1.0 ? ratio : 1.001);

    free(gate_id);
    return 0;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_SIM_H */
