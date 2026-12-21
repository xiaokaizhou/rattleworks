/*
 * rw_cae_tet10.h — Zero-dependency C11 single-header C3D10 (10-node quadratic
 * tetrahedral) Nonlinear Structural, Orthotropic Composite, Contact, Modal &
 * Thermo-Mechanical CAE Engine for RattleWorks.
 *
 * Units:
 *   - Internal FEA coordinates & displacements: SI meters (m)
 *   - RwMesh vertex coordinates (input/output): millimeters (mm)
 *   - Material moduli: GPa (converted internally to Pa)
 *   - Stress / strength outputs: MPa
 *   - Forces: Newtons (N)
 *   - Densities: kg/m^3
 *   - Frequencies: Hz
 *
 * Compile requirement:
 *   gcc -std=c11 -O3 -Wall -Wextra -Wpedantic -Werror ... -lm
 */

#ifndef RW_CAE_TET10_H
#define RW_CAE_TET10_H

#include "rw_types.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef RW_TET10_PI
#define RW_TET10_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------------- */
/* 1. Constants & Enumerations                                               */
/* ------------------------------------------------------------------------- */

enum RwTet10MatId {
    RW_MAT_AL_6063_T5 = 0,
    RW_MAT_AL_7075_T6,
    RW_MAT_CFRP_T700S,
    RW_MAT_PA66_GF30,
    RW_MAT_SUS301_SPRING,
    RW_MAT_TI6AL4V,
    RW_MAT_CU_C11000,
    RW_MAT_COUNT
};

enum RwTet10FixFlag {
    RW_TET10_FIX_NONE = 0,
    RW_TET10_FIX_X    = 1,
    RW_TET10_FIX_Y    = 2,
    RW_TET10_FIX_Z    = 4,
    RW_TET10_FIX_ALL  = 7
};

/* ------------------------------------------------------------------------- */
/* 2. Public Data Structures                                                 */
/* ------------------------------------------------------------------------- */

typedef struct {
    char   name[64];
    int    is_orthotropic;   /* 0 = isotropic, 1 = orthotropic/transversely iso */
    double E1_gpa, E2_gpa, E3_gpa;
    double G12_gpa, G23_gpa, G13_gpa;
    double nu12, nu23, nu13;
    RwVec3 axis;             /* Principal fiber axis (direction 1) */
    double density_kg_m3;
    double yield_mpa;
    double Xt_mpa, Xc_mpa;   /* Fiber tensile / compressive strengths */
    double Yt_mpa, Yc_mpa;   /* Transverse tensile / compressive strengths */
    double S12_mpa;          /* In-plane shear strength */
    double alpha1, alpha2, alpha3; /* Thermal expansion coefficients [1/K] */
    double thermal_k;        /* Thermal conductivity [W/(m*K)] */
} RwTet10Material;

typedef struct {
    RwVec3    *nodes;        /* Node coordinates in SI meters */
    uint32_t  (*elems)[10];  /* C3D10 connectivity: 4 corners + 6 mid-edges */
    uint32_t   node_cnt, node_cap;
    uint32_t   elem_cnt, elem_cap;
    double     min_detj;
    uint32_t   bad_elem_cnt;
} RwTet10Mesh;

typedef struct {
    double *u;               /* Displacement vector [3 * node_cnt] (m) */
    double *node_vm_mpa;     /* Volume-weighted nodal von Mises (MPa) */
    double *node_tw;         /* Volume-weighted nodal Tsai-Wu index */
    double *elem_vm_mpa;     /* Element average von Mises (MPa) */
    double *elem_tw;         /* Element average Tsai-Wu index */
    double *elem_vol_m3;     /* Element volume (m^3) */
    double *elem_eps_max;    /* Element max principal strain (dimensionless) */
    uint32_t node_cnt;
    uint32_t elem_cnt;
    double u_max_mm;         /* Max displacement magnitude (mm) */
    double vm_max_mpa;       /* Max von Mises stress (MPa) */
    double vm_p99_mpa;       /* Volume-weighted 99th-percentile von Mises (MPa) */
    double sigma_p1_max_mpa; /* Max principal stress (MPa) */
    double sigma_p3_min_mpa; /* Min principal stress (MPa) */
    double tsai_wu_max;      /* Max Tsai-Wu failure index */
    double fos_p99;          /* yield_mpa / vm_p99_mpa */
    double total_volume_m3;
    double total_mass_kg;
    int    pcg_iters;
    double pcg_rel_res;
    double solve_time_ms;
    int    converged;
} RwTet10StaticRes;

typedef struct {
    double freq_hz[3];       /* First 3 natural frequencies (Hz) */
    double eig_omega2[3];    /* Corresponding omega^2 (rad^2/s^2) */
    double total_mass_kg;
    int    subspace_iters;
    double solve_time_ms;
    int    converged;
} RwTet10ModalRes;

typedef struct {
    int    n_steps;
    double disp_curve_mm[16];
    double force_insert_curve_n[16];
    double force_normal_curve_n[16];
    double F_insert_n;       /* Peak insertion force (N) */
    double F_retain_n;       /* Peak retention force (N) */
    double max_strain_pct;   /* Max principal strain (%) */
    double vm_p99_mpa;
    double vm_max_mpa;
    double fos_p99;
    double friction_mu;
    double insert_angle_deg;
    double retain_angle_deg;
    int    total_pcg_iters;
    double solve_time_ms;
    int    converged;
} RwTet10SnapRes;

/* Internal 3x3 Block-CSR sparse matrix (symmetric graph, full row storage) */
typedef struct {
    uint32_t  n_nodes;
    uint32_t  nnz_blocks;
    uint32_t *row_ptr;       /* [n_nodes + 1] */
    uint32_t *col_idx;       /* [nnz_blocks] */
    uint32_t *diag_pos;      /* [n_nodes] index of diagonal block in vals */
    double   *vals;          /* [nnz_blocks * 9], row-major 3x3 per block */
} RwTet10Bsr;

/* ------------------------------------------------------------------------- */
/* 3. Small Vector / Matrix Math Helpers                                     */
/* ------------------------------------------------------------------------- */

static inline RwVec3 rw_tet10_v3_add(RwVec3 a, RwVec3 b) {
    RwVec3 r = { a.x + b.x, a.y + b.y, a.z + b.z };
    return r;
}

static inline RwVec3 rw_tet10_v3_sub(RwVec3 a, RwVec3 b) {
    RwVec3 r = { a.x - b.x, a.y - b.y, a.z - b.z };
    return r;
}

static inline RwVec3 rw_tet10_v3_scale(RwVec3 a, double s) {
    RwVec3 r = { a.x * s, a.y * s, a.z * s };
    return r;
}

static inline double rw_tet10_v3_dot(RwVec3 a, RwVec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static inline RwVec3 rw_tet10_v3_cross(RwVec3 a, RwVec3 b) {
    RwVec3 r = {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
    return r;
}

static inline double rw_tet10_v3_len(RwVec3 a) {
    return sqrt(rw_tet10_v3_dot(a, a));
}

static inline RwVec3 rw_tet10_v3_norm(RwVec3 a) {
    double l = rw_tet10_v3_len(a);
    if (l < 1e-18) {
        RwVec3 r = { 1.0, 0.0, 0.0 };
        return r;
    }
    return rw_tet10_v3_scale(a, 1.0 / l);
}

static inline int rw_tet10_inv3x3(const double A[9], double inv[9], double *out_det) {
    double c00 =  (A[4]*A[8] - A[5]*A[7]);
    double c01 = -(A[3]*A[8] - A[5]*A[6]);
    double c02 =  (A[3]*A[7] - A[4]*A[6]);
    double det = A[0]*c00 + A[1]*c01 + A[2]*c02;
    if (out_det) *out_det = det;
    if (fabs(det) < 1e-30) return 0;
    double id = 1.0 / det;
    inv[0] = c00 * id;
    inv[1] = -(A[1]*A[8] - A[2]*A[7]) * id;
    inv[2] =  (A[1]*A[5] - A[2]*A[4]) * id;
    inv[3] = c01 * id;
    inv[4] =  (A[0]*A[8] - A[2]*A[6]) * id;
    inv[5] = -(A[0]*A[5] - A[2]*A[3]) * id;
    inv[6] = c02 * id;
    inv[7] = -(A[0]*A[7] - A[1]*A[6]) * id;
    inv[8] =  (A[0]*A[4] - A[1]*A[3]) * id;
    return 1;
}

/* Symmetric 3x3 eigenvalues via Jacobi rotations, returned sorted desc: p1 >= p2 >= p3 */
static inline void rw_tet10_sym3_eig(const double S_in[6], double p[3]) {
    double A[3][3];
    /* Voigt order: xx, yy, zz, xy, yz, zx */
    A[0][0] = S_in[0]; A[1][1] = S_in[1]; A[2][2] = S_in[2];
    A[0][1] = A[1][0] = S_in[3];
    A[1][2] = A[2][1] = S_in[4];
    A[0][2] = A[2][0] = S_in[5];

    for (int iter = 0; iter < 24; ++iter) {
        int ip = 0, iq = 1;
        double mx = fabs(A[0][1]);
        if (fabs(A[0][2]) > mx) { mx = fabs(A[0][2]); ip = 0; iq = 2; }
        if (fabs(A[1][2]) > mx) { mx = fabs(A[1][2]); ip = 1; iq = 2; }
        if (mx < 1e-14 * (fabs(A[0][0]) + fabs(A[1][1]) + fabs(A[2][2]) + 1.0)) break;

        double app = A[ip][ip];
        double aqq = A[iq][iq];
        double apq = A[ip][iq];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
        double c = 1.0 / sqrt(1.0 + t * t);
        double s = t * c;

        A[ip][ip] = app - t * apq;
        A[iq][iq] = aqq + t * apq;
        A[ip][iq] = A[iq][ip] = 0.0;
        for (int r = 0; r < 3; ++r) {
            if (r != ip && r != iq) {
                double arp = A[r][ip];
                double arq = A[r][iq];
                A[r][ip] = A[ip][r] = c * arp - s * arq;
                A[r][iq] = A[iq][r] = s * arp + c * arq;
            }
        }
    }
    p[0] = A[0][0]; p[1] = A[1][1]; p[2] = A[2][2];
    if (p[0] < p[1]) { double tmp = p[0]; p[0] = p[1]; p[1] = tmp; }
    if (p[1] < p[2]) { double tmp = p[1]; p[1] = p[2]; p[2] = tmp; }
    if (p[0] < p[1]) { double tmp = p[0]; p[0] = p[1]; p[1] = tmp; }
}

static inline double rw_tet10_von_mises(const double s[6]) {
    double d0 = s[0] - s[1];
    double d1 = s[1] - s[2];
    double d2 = s[2] - s[0];
    double t2 = s[3]*s[3] + s[4]*s[4] + s[5]*s[5];
    double v = 0.5 * (d0*d0 + d1*d1 + d2*d2) + 3.0 * t2;
    return (v > 0.0) ? sqrt(v) : 0.0;
}

/* ------------------------------------------------------------------------- */
/* 4. Certified Engineering Material Database & Constitutive Matrix          */
/* ------------------------------------------------------------------------- */

static inline RwTet10Material rw_tet10_material_preset(enum RwTet10MatId id) {
    RwTet10Material m;
    memset(&m, 0, sizeof(m));
    m.axis.x = 1.0; m.axis.y = 0.0; m.axis.z = 0.0;

    switch (id) {
    case RW_MAT_AL_6063_T5:
        snprintf(m.name, sizeof(m.name), "Al 6063-T5");
        m.is_orthotropic = 0;
        m.E1_gpa = m.E2_gpa = m.E3_gpa = 68.9;
        m.nu12 = m.nu23 = m.nu13 = 0.33;
        m.G12_gpa = m.G23_gpa = m.G13_gpa = 68.9 / (2.0 * (1.0 + 0.33));
        m.density_kg_m3 = 2700.0;
        m.yield_mpa = 145.0;
        m.Xt_mpa = m.Xc_mpa = m.Yt_mpa = m.Yc_mpa = 186.0;
        m.S12_mpa = 117.0;
        m.alpha1 = m.alpha2 = m.alpha3 = 23.4e-6;
        m.thermal_k = 201.0;
        break;

    case RW_MAT_AL_7075_T6:
        snprintf(m.name, sizeof(m.name), "Al 7075-T6");
        m.is_orthotropic = 0;
        m.E1_gpa = m.E2_gpa = m.E3_gpa = 71.7;
        m.nu12 = m.nu23 = m.nu13 = 0.33;
        m.G12_gpa = m.G23_gpa = m.G13_gpa = 71.7 / (2.0 * (1.0 + 0.33));
        m.density_kg_m3 = 2810.0;
        m.yield_mpa = 503.0;
        m.Xt_mpa = m.Xc_mpa = m.Yt_mpa = m.Yc_mpa = 572.0;
        m.S12_mpa = 331.0;
        m.alpha1 = m.alpha2 = m.alpha3 = 23.6e-6;
        m.thermal_k = 130.0;
        break;

    case RW_MAT_CFRP_T700S:
        snprintf(m.name, sizeof(m.name), "CFRP T700S (Pultruded)");
        m.is_orthotropic = 1;
        m.E1_gpa = 135.0;
        m.E2_gpa = 9.5;
        m.E3_gpa = 9.5;
        m.G12_gpa = 5.0;
        m.G13_gpa = 5.0;
        m.nu12 = 0.28;
        m.nu13 = 0.28;
        m.nu23 = 0.35;
        m.G23_gpa = 9.5 / (2.0 * (1.0 + 0.35));
        m.density_kg_m3 = 1580.0;
        m.yield_mpa = 1250.0; /* Effective compressive limit for FOS summary */
        m.Xt_mpa = 2100.0;
        m.Xc_mpa = 1250.0;
        m.Yt_mpa = 55.0;
        m.Yc_mpa = 180.0;
        m.S12_mpa = 75.0;
        m.alpha1 = -0.4e-6;
        m.alpha2 = 28.0e-6;
        m.alpha3 = 28.0e-6;
        m.thermal_k = 9.5;
        break;

    case RW_MAT_PA66_GF30:
        snprintf(m.name, sizeof(m.name), "PA66+30%%GF");
        m.is_orthotropic = 0;
        m.E1_gpa = m.E2_gpa = m.E3_gpa = 9.5;
        m.nu12 = m.nu23 = m.nu13 = 0.35;
        m.G12_gpa = m.G23_gpa = m.G13_gpa = 9.5 / (2.0 * (1.0 + 0.35));
        m.density_kg_m3 = 1360.0;
        m.yield_mpa = 130.0;
        m.Xt_mpa = 185.0; m.Xc_mpa = 160.0;
        m.Yt_mpa = 130.0; m.Yc_mpa = 150.0;
        m.S12_mpa = 75.0;
        m.alpha1 = m.alpha2 = m.alpha3 = 25.0e-6;
        m.thermal_k = 0.30;
        break;

    case RW_MAT_SUS301_SPRING:
        snprintf(m.name, sizeof(m.name), "SUS301 Spring Steel");
        m.is_orthotropic = 0;
        m.E1_gpa = m.E2_gpa = m.E3_gpa = 193.0;
        m.nu12 = m.nu23 = m.nu13 = 0.29;
        m.G12_gpa = m.G23_gpa = m.G13_gpa = 193.0 / (2.0 * (1.0 + 0.29));
        m.density_kg_m3 = 7880.0;
        m.yield_mpa = 950.0;
        m.Xt_mpa = m.Xc_mpa = m.Yt_mpa = m.Yc_mpa = 1275.0;
        m.S12_mpa = 735.0;
        m.alpha1 = m.alpha2 = m.alpha3 = 16.9e-6;
        m.thermal_k = 16.3;
        break;

    case RW_MAT_TI6AL4V:
        snprintf(m.name, sizeof(m.name), "Ti-6Al-4V");
        m.is_orthotropic = 0;
        m.E1_gpa = m.E2_gpa = m.E3_gpa = 113.8;
        m.nu12 = m.nu23 = m.nu13 = 0.342;
        m.G12_gpa = m.G23_gpa = m.G13_gpa = 113.8 / (2.0 * (1.0 + 0.342));
        m.density_kg_m3 = 4430.0;
        m.yield_mpa = 880.0;
        m.Xt_mpa = m.Xc_mpa = m.Yt_mpa = m.Yc_mpa = 950.0;
        m.S12_mpa = 550.0;
        m.alpha1 = m.alpha2 = m.alpha3 = 8.6e-6;
        m.thermal_k = 6.7;
        break;

    case RW_MAT_CU_C11000:
        snprintf(m.name, sizeof(m.name), "Cu C11000 (ETP)");
        m.is_orthotropic = 0;
        m.E1_gpa = m.E2_gpa = m.E3_gpa = 117.0;
        m.nu12 = m.nu23 = m.nu13 = 0.34;
        m.G12_gpa = m.G23_gpa = m.G13_gpa = 117.0 / (2.0 * (1.0 + 0.34));
        m.density_kg_m3 = 8940.0;
        m.yield_mpa = 220.0;
        m.Xt_mpa = m.Xc_mpa = m.Yt_mpa = m.Yc_mpa = 310.0;
        m.S12_mpa = 180.0;
        m.alpha1 = m.alpha2 = m.alpha3 = 17.0e-6;
        m.thermal_k = 388.0;
        break;

    default:
        return rw_tet10_material_preset(RW_MAT_AL_6063_T5);
    }
    return m;
}

/* Build orthonormal basis R (rows are e1, e2, e3) from principal fiber axis */
static inline void rw_tet10_material_basis(const RwTet10Material *mat, double R[9]) {
    RwVec3 e1 = rw_tet10_v3_norm(mat->axis);
    RwVec3 ref = (fabs(e1.x) < 0.9) ? (RwVec3){1.0, 0.0, 0.0} : (RwVec3){0.0, 1.0, 0.0};
    RwVec3 e2 = rw_tet10_v3_norm(rw_tet10_v3_cross(e1, ref));
    RwVec3 e3 = rw_tet10_v3_cross(e1, e2);
    R[0] = e1.x; R[1] = e1.y; R[2] = e1.z;
    R[3] = e2.x; R[4] = e2.y; R[5] = e2.z;
    R[6] = e3.x; R[7] = e3.y; R[8] = e3.z;
}

/* Transform symmetric 3x3 tensor T_out = R * T * R^T */
static inline void rw_tet10_rot_tensor(const double R[9], const double T[9], double out[9]) {
    double tmp[9];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            tmp[i*3 + j] = R[i*3+0]*T[0*3+j] + R[i*3+1]*T[1*3+j] + R[i*3+2]*T[2*3+j];
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[i*3 + j] = tmp[i*3+0]*R[j*3+0] + tmp[i*3+1]*R[j*3+1] + tmp[i*3+2]*R[j*3+2];
        }
    }
}

/* Build 6x6 elasticity matrix D in SI Pa (Voigt: xx, yy, zz, xy, yz, zx) */
static inline void rw_tet10_build_D(const RwTet10Material *mat, double D_out[36]) {
    memset(D_out, 0, 36 * sizeof(double));

    if (!mat->is_orthotropic) {
        double E = mat->E1_gpa * 1e9;
        double nu = mat->nu12;
        double G = E / (2.0 * (1.0 + nu));
        double lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        double c11 = lam + 2.0 * G;
        D_out[0*6 + 0] = c11; D_out[0*6 + 1] = lam; D_out[0*6 + 2] = lam;
        D_out[1*6 + 0] = lam; D_out[1*6 + 1] = c11; D_out[1*6 + 2] = lam;
        D_out[2*6 + 0] = lam; D_out[2*6 + 1] = lam; D_out[2*6 + 2] = c11;
        D_out[3*6 + 3] = G;
        D_out[4*6 + 4] = G;
        D_out[5*6 + 5] = G;
        return;
    }

    double E1 = mat->E1_gpa * 1e9;
    double E2 = mat->E2_gpa * 1e9;
    double E3 = mat->E3_gpa * 1e9;
    double G12 = mat->G12_gpa * 1e9;
    double G23 = mat->G23_gpa * 1e9;
    double G13 = mat->G13_gpa * 1e9;
    double nu12 = mat->nu12;
    double nu13 = mat->nu13;
    double nu23 = mat->nu23;
    double nu21 = nu12 * (E2 / E1);
    double nu31 = nu13 * (E3 / E1);
    double nu32 = nu23 * (E3 / E2);

    /* Invert compliance in GPa^-1 (det ~ O(1e-4)) to avoid SI Pa^-3 underflow */
    double E1g = mat->E1_gpa;
    double E2g = mat->E2_gpa;
    double E3g = mat->E3_gpa;
    double S3[9] = {
         1.0 / E1g,   -nu21 / E2g, -nu31 / E3g,
        -nu12 / E1g,   1.0 / E2g,  -nu32 / E3g,
        -nu13 / E1g,  -nu23 / E2g,  1.0 / E3g
    };
    double C3[9] = {0};
    double det = 0.0;
    rw_tet10_inv3x3(S3, C3, &det);

    double Cloc[36];
    memset(Cloc, 0, sizeof(Cloc));
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            Cloc[i*6 + j] = C3[i*3 + j] * 1e9;
    Cloc[3*6 + 3] = G12;
    Cloc[4*6 + 4] = G23;
    Cloc[5*6 + 5] = G13;

    double R[9];
    rw_tet10_material_basis(mat, R);

    /* Construct exact engineering strain transformation T_e: eps_loc = T_e * eps_glob */
    double Te[36];
    memset(Te, 0, sizeof(Te));
    for (int c = 0; c < 6; ++c) {
        double E[9] = {0};
        if (c == 0) E[0] = 1.0;
        else if (c == 1) E[4] = 1.0;
        else if (c == 2) E[8] = 1.0;
        else if (c == 3) { E[1] = 0.5; E[3] = 0.5; }
        else if (c == 4) { E[5] = 0.5; E[7] = 0.5; }
        else if (c == 5) { E[2] = 0.5; E[6] = 0.5; }
        double Eloc[9];
        rw_tet10_rot_tensor(R, E, Eloc);
        Te[0*6 + c] = Eloc[0];
        Te[1*6 + c] = Eloc[4];
        Te[2*6 + c] = Eloc[8];
        Te[3*6 + c] = 2.0 * Eloc[1];
        Te[4*6 + c] = 2.0 * Eloc[5];
        Te[5*6 + c] = 2.0 * Eloc[2];
    }

    /* D_glob = T_e^T * Cloc * T_e */
    double tmp[36];
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            double s = 0.0;
            for (int k = 0; k < 6; ++k) s += Cloc[i*6 + k] * Te[k*6 + j];
            tmp[i*6 + j] = s;
        }
    }
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) {
            double s = 0.0;
            for (int k = 0; k < 6; ++k) s += Te[k*6 + i] * tmp[k*6 + j];
            D_out[i*6 + j] = s;
        }
    }
}

/* Global thermal strain engineering Voigt vector for temperature rise dT */
static inline void rw_tet10_thermal_strain(const RwTet10Material *mat, double dT, double eps_th[6]) {
    if (!mat->is_orthotropic) {
        eps_th[0] = mat->alpha1 * dT;
        eps_th[1] = mat->alpha1 * dT;
        eps_th[2] = mat->alpha1 * dT;
        eps_th[3] = eps_th[4] = eps_th[5] = 0.0;
        return;
    }
    double R[9];
    rw_tet10_material_basis(mat, R);
    double Rt[9] = {
        R[0], R[3], R[6],
        R[1], R[4], R[7],
        R[2], R[5], R[8]
    };
    double A_loc[9] = {
        mat->alpha1 * dT, 0.0, 0.0,
        0.0, mat->alpha2 * dT, 0.0,
        0.0, 0.0, mat->alpha3 * dT
    };
    double A_glob[9];
    rw_tet10_rot_tensor(Rt, A_loc, A_glob);
    eps_th[0] = A_glob[0];
    eps_th[1] = A_glob[4];
    eps_th[2] = A_glob[8];
    eps_th[3] = 2.0 * A_glob[1];
    eps_th[4] = 2.0 * A_glob[5];
    eps_th[5] = 2.0 * A_glob[2];
}

/* Compute Tsai-Wu failure index for global stress (in Pa) */
static inline double rw_tet10_tsai_wu(const RwTet10Material *mat, const double sig_pa[6]) {
    double s_loc[6];
    if (mat->is_orthotropic) {
        double R[9];
        rw_tet10_material_basis(mat, R);
        double S[9] = {
            sig_pa[0], sig_pa[3], sig_pa[5],
            sig_pa[3], sig_pa[1], sig_pa[4],
            sig_pa[5], sig_pa[4], sig_pa[2]
        };
        double Sl[9];
        rw_tet10_rot_tensor(R, S, Sl);
        s_loc[0] = Sl[0] * 1e-6;
        s_loc[1] = Sl[4] * 1e-6;
        s_loc[2] = Sl[8] * 1e-6;
        s_loc[3] = Sl[1] * 1e-6;
        s_loc[4] = Sl[5] * 1e-6;
        s_loc[5] = Sl[2] * 1e-6;
    } else {
        for (int i = 0; i < 6; ++i) s_loc[i] = sig_pa[i] * 1e-6;
    }

    double Xt = (mat->Xt_mpa > 1e-6) ? mat->Xt_mpa : mat->yield_mpa;
    double Xc = (mat->Xc_mpa > 1e-6) ? mat->Xc_mpa : mat->yield_mpa;
    double Yt = (mat->Yt_mpa > 1e-6) ? mat->Yt_mpa : mat->yield_mpa;
    double Yc = (mat->Yc_mpa > 1e-6) ? mat->Yc_mpa : mat->yield_mpa;
    double S12 = (mat->S12_mpa > 1e-6) ? mat->S12_mpa : (0.577 * mat->yield_mpa);

    double F1  = (1.0 / Xt) - (1.0 / Xc);
    double F2  = (1.0 / Yt) - (1.0 / Yc);
    double F11 = 1.0 / (Xt * Xc);
    double F22 = 1.0 / (Yt * Yc);
    double F66 = 1.0 / (S12 * S12);
    double F12 = -0.5 * sqrt(F11 * F22);

    double s1 = s_loc[0], s2 = s_loc[1], s3 = s_loc[2];
    double t12 = s_loc[3], t23 = s_loc[4], t13 = s_loc[5];

    double tw = F1 * s1 + F2 * (s2 + s3)
              + F11 * s1 * s1 + F22 * (s2 * s2 + s3 * s3)
              + 2.0 * F12 * s1 * (s2 + s3)
              + F66 * (t12 * t12 + t13 * t13 + t23 * t23);
    return (tw > 0.0) ? tw : 0.0;
}

/* ------------------------------------------------------------------------- */
/* 5. C3D10 Shape Functions & 4-Point Keast Quadrature                       */
/* ------------------------------------------------------------------------- */

/*
 * Standard 10-node quadratic tetrahedron node ordering:
 *   0, 1, 2, 3 : corner nodes (L1, L2, L3, L4)
 *   4 : mid-edge (0, 1)
 *   5 : mid-edge (1, 2)
 *   6 : mid-edge (2, 0)
 *   7 : mid-edge (0, 3)
 *   8 : mid-edge (1, 3)
 *   9 : mid-edge (2, 3)
 */
static const uint8_t RW_TET10_EDGE_NODES[6][2] = {
    {0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}
};

static inline void rw_tet10_shape_N(double L1, double L2, double L3, double N[10]) {
    double L4 = 1.0 - L1 - L2 - L3;
    N[0] = L1 * (2.0 * L1 - 1.0);
    N[1] = L2 * (2.0 * L2 - 1.0);
    N[2] = L3 * (2.0 * L3 - 1.0);
    N[3] = L4 * (2.0 * L4 - 1.0);
    N[4] = 4.0 * L1 * L2;
    N[5] = 4.0 * L2 * L3;
    N[6] = 4.0 * L3 * L1;
    N[7] = 4.0 * L1 * L4;
    N[8] = 4.0 * L2 * L4;
    N[9] = 4.0 * L3 * L4;
}

/* Derivatives dN[a][j] with respect to reference coordinates (L1, L2, L3) */
static inline void rw_tet10_shape_dN(double L1, double L2, double L3, double dN[10][3]) {
    double L4 = 1.0 - L1 - L2 - L3;
    double c4 = 4.0 * L4 - 1.0;

    dN[0][0] = 4.0 * L1 - 1.0; dN[0][1] = 0.0;            dN[0][2] = 0.0;
    dN[1][0] = 0.0;            dN[1][1] = 4.0 * L2 - 1.0; dN[1][2] = 0.0;
    dN[2][0] = 0.0;            dN[2][1] = 0.0;            dN[2][2] = 4.0 * L3 - 1.0;
    dN[3][0] = -c4;            dN[3][1] = -c4;            dN[3][2] = -c4;

    dN[4][0] = 4.0 * L2;       dN[4][1] = 4.0 * L1;       dN[4][2] = 0.0;
    dN[5][0] = 0.0;            dN[5][1] = 4.0 * L3;       dN[5][2] = 4.0 * L2;
    dN[6][0] = 4.0 * L3;       dN[6][1] = 0.0;            dN[6][2] = 4.0 * L1;
    dN[7][0] = 4.0 * (L4 - L1); dN[7][1] = -4.0 * L1;     dN[7][2] = -4.0 * L1;
    dN[8][0] = -4.0 * L2;      dN[8][1] = 4.0 * (L4 - L2); dN[8][2] = -4.0 * L2;
    dN[9][0] = -4.0 * L3;      dN[9][1] = -4.0 * L3;      dN[9][2] = 4.0 * (L4 - L3);
}

/* 4-point Keast degree-2 quadrature points (L1, L2, L3) and weight = 1/24 */
static inline void rw_tet10_keast4(double qp[4][3], double w[4]) {
    const double a = 0.5854101966249685;
    const double b = 0.1381966011250105;
    qp[0][0] = a; qp[0][1] = b; qp[0][2] = b;
    qp[1][0] = b; qp[1][1] = a; qp[1][2] = b;
    qp[2][0] = b; qp[2][1] = b; qp[2][2] = a;
    qp[3][0] = b; qp[3][1] = b; qp[3][2] = b;
    w[0] = w[1] = w[2] = w[3] = 1.0 / 24.0;
}

/* Compute Jacobian J (dX/dxi), inverse, detJ, and physical gradients dNdx[10][3] */
static inline int rw_tet10_jacobian(const RwVec3 X[10], double dN[10][3],
                                    double dNdx[10][3], double *out_detj) {
    double J[9] = {0};
    for (int a = 0; a < 10; ++a) {
        J[0] += X[a].x * dN[a][0]; J[1] += X[a].x * dN[a][1]; J[2] += X[a].x * dN[a][2];
        J[3] += X[a].y * dN[a][0]; J[4] += X[a].y * dN[a][1]; J[5] += X[a].y * dN[a][2];
        J[6] += X[a].z * dN[a][0]; J[7] += X[a].z * dN[a][1]; J[8] += X[a].z * dN[a][2];
    }
    double Jinv[9];
    if (!rw_tet10_inv3x3(J, Jinv, out_detj)) return 0;
    /* dN/dx = dN/dxi * J^-1 */
    for (int a = 0; a < 10; ++a) {
        double g0 = dN[a][0], g1 = dN[a][1], g2 = dN[a][2];
        dNdx[a][0] = g0 * Jinv[0] + g1 * Jinv[3] + g2 * Jinv[6];
        dNdx[a][1] = g0 * Jinv[1] + g1 * Jinv[4] + g2 * Jinv[7];
        dNdx[a][2] = g0 * Jinv[2] + g1 * Jinv[5] + g2 * Jinv[8];
    }
    return 1;
}

/* Compute exact B^T D B contribution for a 10-node tet element Ke[30][30] */
static inline void rw_tet10_elem_ke(const RwVec3 X[10], const double D[36],
                                    double Ke[900], double *out_vol, double *out_min_detj) {
    memset(Ke, 0, 900 * sizeof(double));
    double qp[4][3], qw[4];
    rw_tet10_keast4(qp, qw);
    double vol = 0.0;
    double min_dj = DBL_MAX;

    for (int q = 0; q < 4; ++q) {
        double dN[10][3], dNdx[10][3];
        rw_tet10_shape_dN(qp[q][0], qp[q][1], qp[q][2], dN);
        double detj = 0.0;
        if (!rw_tet10_jacobian(X, dN, dNdx, &detj)) detj = 0.0;
        if (detj < min_dj) min_dj = detj;
        double dv = qw[q] * detj;
        vol += dv;

        /* Precompute D * B_b for each node b: [10][6][3] */
        double DB[10][6][3];
        for (int b = 0; b < 10; ++b) {
            double bx = dNdx[b][0], by = dNdx[b][1], bz = dNdx[b][2];
            for (int r = 0; r < 6; ++r) {
                const double *dr = &D[r * 6];
                DB[b][r][0] = dr[0]*bx + dr[3]*by + dr[5]*bz;
                DB[b][r][1] = dr[1]*by + dr[3]*bx + dr[4]*bz;
                DB[b][r][2] = dr[2]*bz + dr[4]*by + dr[5]*bx;
            }
        }

        for (int a = 0; a < 10; ++a) {
            double ax = dNdx[a][0], ay = dNdx[a][1], az = dNdx[a][2];
            for (int b = a; b < 10; ++b) {
                double K00 = (ax*DB[b][0][0] + ay*DB[b][3][0] + az*DB[b][5][0]) * dv;
                double K01 = (ax*DB[b][0][1] + ay*DB[b][3][1] + az*DB[b][5][1]) * dv;
                double K02 = (ax*DB[b][0][2] + ay*DB[b][3][2] + az*DB[b][5][2]) * dv;
                double K10 = (ay*DB[b][1][0] + ax*DB[b][3][0] + az*DB[b][4][0]) * dv;
                double K11 = (ay*DB[b][1][1] + ax*DB[b][3][1] + az*DB[b][4][1]) * dv;
                double K12 = (ay*DB[b][1][2] + ax*DB[b][3][2] + az*DB[b][4][2]) * dv;
                double K20 = (az*DB[b][2][0] + ay*DB[b][4][0] + ax*DB[b][5][0]) * dv;
                double K21 = (az*DB[b][2][1] + ay*DB[b][4][1] + ax*DB[b][5][1]) * dv;
                double K22 = (az*DB[b][2][2] + ay*DB[b][4][2] + ax*DB[b][5][2]) * dv;

                int ra = a * 3, cb = b * 3;
                Ke[(ra+0)*30 + cb+0] += K00; Ke[(ra+0)*30 + cb+1] += K01; Ke[(ra+0)*30 + cb+2] += K02;
                Ke[(ra+1)*30 + cb+0] += K10; Ke[(ra+1)*30 + cb+1] += K11; Ke[(ra+1)*30 + cb+2] += K12;
                Ke[(ra+2)*30 + cb+0] += K20; Ke[(ra+2)*30 + cb+1] += K21; Ke[(ra+2)*30 + cb+2] += K22;
                if (b != a) {
                    int rb = b * 3, ca = a * 3;
                    Ke[(rb+0)*30 + ca+0] += K00; Ke[(rb+0)*30 + ca+1] += K10; Ke[(rb+0)*30 + ca+2] += K20;
                    Ke[(rb+1)*30 + ca+0] += K01; Ke[(rb+1)*30 + ca+1] += K11; Ke[(rb+1)*30 + ca+2] += K21;
                    Ke[(rb+2)*30 + ca+0] += K02; Ke[(rb+2)*30 + ca+1] += K12; Ke[(rb+2)*30 + ca+2] += K22;
                }
            }
        }
    }
    if (out_vol) *out_vol = vol;
    if (out_min_detj) *out_min_detj = min_dj;
}

/* ------------------------------------------------------------------------- */
/* 6. Mesh Lifecycle & Edge-Hash Tet4 -> C3D10 Promotion                     */
/* ------------------------------------------------------------------------- */

static inline void rw_tet10_mesh_init(RwTet10Mesh *m) {
    memset(m, 0, sizeof(*m));
}

static inline void rw_tet10_mesh_free(RwTet10Mesh *m) {
    if (!m) return;
    free(m->nodes);
    free(m->elems);
    memset(m, 0, sizeof(*m));
}

static inline uint32_t rw_tet10_mesh_add_node(RwTet10Mesh *m, RwVec3 p) {
    if (m->node_cnt >= m->node_cap) {
        uint32_t ncap = m->node_cap ? m->node_cap * 2 : 256;
        RwVec3 *np = (RwVec3 *)realloc(m->nodes, (size_t)ncap * sizeof(RwVec3));
        if (!np) return UINT32_MAX;
        m->nodes = np;
        m->node_cap = ncap;
    }
    m->nodes[m->node_cnt] = p;
    return m->node_cnt++;
}

static inline int rw_tet10_mesh_add_elem(RwTet10Mesh *m, const uint32_t e[10]) {
    if (m->elem_cnt >= m->elem_cap) {
        uint32_t ncap = m->elem_cap ? m->elem_cap * 2 : 256;
        uint32_t (*ne)[10] = (uint32_t (*)[10])realloc(m->elems, (size_t)ncap * sizeof(*m->elems));
        if (!ne) return 0;
        m->elems = ne;
        m->elem_cap = ncap;
    }
    memcpy(m->elems[m->elem_cnt], e, 10 * sizeof(uint32_t));
    m->elem_cnt++;
    return 1;
}

static inline double rw_tet10_tet4_signed_vol6(const RwVec3 *nodes, uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
    /* Matches reference Jacobian J = dX/d(L1,L2,L3) = [p0-p3, p1-p3, p2-p3] */
    RwVec3 e0 = rw_tet10_v3_sub(nodes[a], nodes[d]);
    RwVec3 e1 = rw_tet10_v3_sub(nodes[b], nodes[d]);
    RwVec3 e2 = rw_tet10_v3_sub(nodes[c], nodes[d]);
    return rw_tet10_v3_dot(e0, rw_tet10_v3_cross(e1, e2));
}

static inline void rw_tet10_orient_tet4(const RwVec3 *nodes, uint32_t t[4]) {
    if (rw_tet10_tet4_signed_vol6(nodes, t[0], t[1], t[2], t[3]) < 0.0) {
        uint32_t tmp = t[1]; t[1] = t[2]; t[2] = tmp;
    }
}

/* Open-addressing hash map for edge (u, v) -> mid-edge node index */
typedef struct {
    uint64_t key;
    uint32_t val;
    uint8_t  used;
} RwTet10EdgeEntry;

typedef struct {
    RwTet10EdgeEntry *tab;
    uint32_t cap;
} RwTet10EdgeMap;

static inline uint64_t rw_tet10_edge_key(uint32_t a, uint32_t b) {
    if (a > b) { uint32_t t = a; a = b; b = t; }
    return ((uint64_t)a << 32) | (uint64_t)b;
}

static inline uint64_t rw_tet10_hash64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline int rw_tet10_edgemap_init(RwTet10EdgeMap *em, uint32_t expected) {
    uint32_t cap = 64;
    while (cap < expected * 2) cap <<= 1;
    em->tab = (RwTet10EdgeEntry *)calloc(cap, sizeof(RwTet10EdgeEntry));
    em->cap = em->tab ? cap : 0;
    return em->tab != NULL;
}

static inline void rw_tet10_edgemap_free(RwTet10EdgeMap *em) {
    free(em->tab);
    em->tab = NULL;
    em->cap = 0;
}

static inline uint32_t rw_tet10_edgemap_get_or_add(RwTet10EdgeMap *em, RwTet10Mesh *m,
                                                   uint32_t a, uint32_t b) {
    uint64_t key = rw_tet10_edge_key(a, b);
    uint32_t mask = em->cap - 1;
    uint32_t idx = (uint32_t)(rw_tet10_hash64(key) & mask);
    while (em->tab[idx].used) {
        if (em->tab[idx].key == key) return em->tab[idx].val;
        idx = (idx + 1) & mask;
    }
    RwVec3 mid = rw_tet10_v3_scale(rw_tet10_v3_add(m->nodes[a], m->nodes[b]), 0.5);
    uint32_t nid = rw_tet10_mesh_add_node(m, mid);
    em->tab[idx].key = key;
    em->tab[idx].val = nid;
    em->tab[idx].used = 1;
    return nid;
}

static inline int rw_tet10_mesh_check_jacobian(const RwTet10Mesh *m,
                                               uint32_t *out_bad_cnt,
                                               double *out_min_detj) {
    double qp[4][3], qw[4];
    rw_tet10_keast4(qp, qw);
    uint32_t bad = 0;
    double min_dj = DBL_MAX;

    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        RwVec3 X[10];
        for (int a = 0; a < 10; ++a) X[a] = m->nodes[m->elems[e][a]];
        int ok = 1;
        for (int q = 0; q < 4; ++q) {
            double dN[10][3], dNdx[10][3], dj = 0.0;
            rw_tet10_shape_dN(qp[q][0], qp[q][1], qp[q][2], dN);
            if (!rw_tet10_jacobian(X, dN, dNdx, &dj) || dj <= 0.0) {
                ok = 0;
            }
            if (dj < min_dj) min_dj = dj;
        }
        if (!ok) bad++;
    }
    if (out_bad_cnt) *out_bad_cnt = bad;
    if (out_min_detj) *out_min_detj = (m->elem_cnt > 0) ? min_dj : 0.0;
    return (bad == 0);
}

/* Promote linear Tet4 connectivity list into C3D10 using edge-hash deduplication */
static inline int rw_tet10_promote_from_tet4(RwTet10Mesh *m, uint32_t (*tets4)[4], uint32_t n_tets) {
    RwTet10EdgeMap em;
    if (!rw_tet10_edgemap_init(&em, n_tets * 2 + 64)) return 0;
    for (uint32_t i = 0; i < n_tets; ++i) {
        uint32_t t4[4] = { tets4[i][0], tets4[i][1], tets4[i][2], tets4[i][3] };
        rw_tet10_orient_tet4(m->nodes, t4);
        uint32_t e10[10];
        e10[0] = t4[0]; e10[1] = t4[1]; e10[2] = t4[2]; e10[3] = t4[3];
        for (int k = 0; k < 6; ++k) {
            uint32_t a = t4[RW_TET10_EDGE_NODES[k][0]];
            uint32_t b = t4[RW_TET10_EDGE_NODES[k][1]];
            e10[4 + k] = rw_tet10_edgemap_get_or_add(&em, m, a, b);
        }
        if (!rw_tet10_mesh_add_elem(m, e10)) {
            rw_tet10_edgemap_free(&em);
            return 0;
        }
    }
    rw_tet10_edgemap_free(&em);
    rw_tet10_mesh_check_jacobian(m, &m->bad_elem_cnt, &m->min_detj);
    return 1;
}

/* ------------------------------------------------------------------------- */
/* 7. Parametric Body-Fitted C3D10 Mesh Generators                           */
/* ------------------------------------------------------------------------- */

/* Standard Kuhn 6-tet subdivision of hex cell corners c[0..7] */
static inline void rw_tet10_subdivide_hex(const uint32_t c[8], uint32_t out6[6][4]) {
    out6[0][0] = c[0]; out6[0][1] = c[1]; out6[0][2] = c[2]; out6[0][3] = c[6];
    out6[1][0] = c[0]; out6[1][1] = c[2]; out6[1][2] = c[3]; out6[1][3] = c[6];
    out6[2][0] = c[0]; out6[2][1] = c[3]; out6[2][2] = c[7]; out6[2][3] = c[6];
    out6[3][0] = c[0]; out6[3][1] = c[7]; out6[3][2] = c[4]; out6[3][3] = c[6];
    out6[4][0] = c[0]; out6[4][1] = c[4]; out6[4][2] = c[5]; out6[4][3] = c[6];
    out6[5][0] = c[0]; out6[5][1] = c[5]; out6[5][2] = c[1]; out6[5][3] = c[6];
}

/* Structured box [0..Lx] x [-Ly/2..Ly/2] x [-Lz/2..Lz/2] in SI meters */
static inline int rw_tet10_mesh_box(double Lx, double Ly, double Lz,
                                    int nx, int ny, int nz, RwTet10Mesh *out) {
    rw_tet10_mesh_init(out);
    if (nx < 1 || ny < 1 || nz < 1) return 0;

    int sx = nx + 1, sy = ny + 1, sz = nz + 1;
    for (int k = 0; k < sz; ++k) {
        double z = -0.5 * Lz + Lz * ((double)k / (double)nz);
        for (int j = 0; j < sy; ++j) {
            double y = -0.5 * Ly + Ly * ((double)j / (double)ny);
            for (int i = 0; i < sx; ++i) {
                double x = Lx * ((double)i / (double)nx);
                RwVec3 p = { x, y, z };
                if (rw_tet10_mesh_add_node(out, p) == UINT32_MAX) return 0;
            }
        }
    }

    uint32_t n_tets = (uint32_t)(nx * ny * nz * 6);
    uint32_t (*t4)[4] = (uint32_t (*)[4])malloc((size_t)n_tets * sizeof(*t4));
    if (!t4) { rw_tet10_mesh_free(out); return 0; }
    uint32_t tc = 0;

    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                uint32_t b000 = (uint32_t)((k * sy + j) * sx + i);
                uint32_t c[8] = {
                    b000,
                    b000 + 1,
                    b000 + (uint32_t)sx + 1,
                    b000 + (uint32_t)sx,
                    b000 + (uint32_t)(sy * sx),
                    b000 + (uint32_t)(sy * sx) + 1,
                    b000 + (uint32_t)(sy * sx) + (uint32_t)sx + 1,
                    b000 + (uint32_t)(sy * sx) + (uint32_t)sx
                };
                uint32_t sub[6][4];
                rw_tet10_subdivide_hex(c, sub);
                for (int s = 0; s < 6; ++s) {
                    memcpy(t4[tc++], sub[s], 4 * sizeof(uint32_t));
                }
            }
        }
    }

    int ok = rw_tet10_promote_from_tet4(out, t4, tc);
    free(t4);
    return ok;
}

/*
 * Exact hollow cylinder/tube C3D10 mesher along X axis [0..length].
 * Curved mid-edge nodes are snapped radially to exact cylindrical radii r!
 * All dimensions in SI meters.
 */
static inline int rw_tet10_mesh_tube(double outer_r, double inner_r, double length,
                                     int n_circ, int n_rad, int n_axial,
                                     RwTet10Mesh *out) {
    rw_tet10_mesh_init(out);
    if (outer_r <= inner_r || inner_r <= 0.0 || length <= 0.0) return 0;
    if (n_circ < 6) n_circ = 6;
    if (n_rad < 1) n_rad = 1;
    if (n_axial < 1) n_axial = 1;

    int sr = n_rad + 1, sx = n_axial + 1;
    uint32_t n_corner = (uint32_t)(sx * sr * n_circ);
    for (int ix = 0; ix < sx; ++ix) {
        double x = length * ((double)ix / (double)n_axial);
        for (int ir = 0; ir < sr; ++ir) {
            double r = inner_r + (outer_r - inner_r) * ((double)ir / (double)n_rad);
            for (int it = 0; it < n_circ; ++it) {
                double th = 2.0 * RW_TET10_PI * ((double)it / (double)n_circ);
                RwVec3 p = { x, r * cos(th), r * sin(th) };
                if (rw_tet10_mesh_add_node(out, p) == UINT32_MAX) return 0;
            }
        }
    }

    uint32_t n_tets = (uint32_t)(n_axial * n_rad * n_circ * 6);
    uint32_t (*t4)[4] = (uint32_t (*)[4])malloc((size_t)n_tets * sizeof(*t4));
    if (!t4) { rw_tet10_mesh_free(out); return 0; }
    uint32_t tc = 0;

    for (int ix = 0; ix < n_axial; ++ix) {
        for (int ir = 0; ir < n_rad; ++ir) {
            for (int it = 0; it < n_circ; ++it) {
                int it1 = (it + 1) % n_circ;
                uint32_t c[8] = {
                    (uint32_t)((ix     * sr + ir    ) * n_circ + it ),
                    (uint32_t)((ix     * sr + ir + 1) * n_circ + it ),
                    (uint32_t)((ix     * sr + ir + 1) * n_circ + it1),
                    (uint32_t)((ix     * sr + ir    ) * n_circ + it1),
                    (uint32_t)(((ix+1) * sr + ir    ) * n_circ + it ),
                    (uint32_t)(((ix+1) * sr + ir + 1) * n_circ + it ),
                    (uint32_t)(((ix+1) * sr + ir + 1) * n_circ + it1),
                    (uint32_t)(((ix+1) * sr + ir    ) * n_circ + it1)
                };
                uint32_t sub[6][4];
                rw_tet10_subdivide_hex(c, sub);
                for (int s = 0; s < 6; ++s) {
                    memcpy(t4[tc++], sub[s], 4 * sizeof(uint32_t));
                }
            }
        }
    }

    int ok = rw_tet10_promote_from_tet4(out, t4, tc);
    free(t4);
    if (!ok) return 0;

    /* Snap every mid-edge node onto exact mean radius r and exact midpoint angle */
    RwTet10EdgeMap em;
    if (rw_tet10_edgemap_init(&em, out->elem_cnt * 2 + 64)) {
        for (uint32_t e = 0; e < out->elem_cnt; ++e) {
            for (int k = 0; k < 6; ++k) {
                uint32_t a = out->elems[e][RW_TET10_EDGE_NODES[k][0]];
                uint32_t b = out->elems[e][RW_TET10_EDGE_NODES[k][1]];
                uint32_t mid = out->elems[e][4 + k];
                if (mid < n_corner) continue;
                RwVec3 pa = out->nodes[a], pb = out->nodes[b];
                double ra = hypot(pa.y, pa.z);
                double rb = hypot(pb.y, pb.z);
                double tha = atan2(pa.z, pa.y);
                double thb = atan2(pb.z, pb.y);
                double dth = thb - tha;
                while (dth >  RW_TET10_PI) dth -= 2.0 * RW_TET10_PI;
                while (dth < -RW_TET10_PI) dth += 2.0 * RW_TET10_PI;
                double rm = 0.5 * (ra + rb);
                double thm = tha + 0.5 * dth;
                out->nodes[mid].x = 0.5 * (pa.x + pb.x);
                out->nodes[mid].y = rm * cos(thm);
                out->nodes[mid].z = rm * sin(thm);
            }
        }
        rw_tet10_edgemap_free(&em);
    }

    rw_tet10_mesh_check_jacobian(out, &out->bad_elem_cnt, &out->min_detj);
    return 1;
}

/*
 * Tapered barbed snap-fit cantilever arm + hook geometry C3D10 mesher.
 * Axis along X [0..L_arm], width along Y [-w/2..w/2], thickness along Z [0..h(x)].
 * Barb ramp occupies tip x in [L_arm - barb_len, L_arm] with peak height barb_h.
 * All dimensions in SI meters.
 */
static inline int rw_tet10_mesh_snap_cantilever(double L_arm, double width,
                                                double base_h, double tip_h,
                                                double barb_h, double barb_len,
                                                int nx, int ny, int nz,
                                                RwTet10Mesh *out) {
    rw_tet10_mesh_init(out);
    if (nx < 2 || ny < 1 || nz < 1) return 0;

    int sx = nx + 1, sy = ny + 1, sz = nz + 1;
    double x_barb_start = L_arm - barb_len;
    double x_barb_peak  = L_arm - 0.35 * barb_len;

    for (int k = 0; k < sz; ++k) {
        double fz = (double)k / (double)nz;
        for (int j = 0; j < sy; ++j) {
            double y = -0.5 * width + width * ((double)j / (double)ny);
            for (int i = 0; i < sx; ++i) {
                double fx = (double)i / (double)nx;
                double x = L_arm * fx;
                double h_local = base_h + (tip_h - base_h) * fx;
                double bump = 0.0;
                if (x > x_barb_start) {
                    if (x <= x_barb_peak) {
                        double t = (x - x_barb_start) / (x_barb_peak - x_barb_start + 1e-18);
                        bump = barb_h * t;
                    } else {
                        double t = (L_arm - x) / (L_arm - x_barb_peak + 1e-18);
                        bump = barb_h * t;
                    }
                }
                RwVec3 p = { x, y, (h_local + bump) * fz };
                if (rw_tet10_mesh_add_node(out, p) == UINT32_MAX) return 0;
            }
        }
    }

    uint32_t n_tets = (uint32_t)(nx * ny * nz * 6);
    uint32_t (*t4)[4] = (uint32_t (*)[4])malloc((size_t)n_tets * sizeof(*t4));
    if (!t4) { rw_tet10_mesh_free(out); return 0; }
    uint32_t tc = 0;

    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                uint32_t b000 = (uint32_t)((k * sy + j) * sx + i);
                uint32_t c[8] = {
                    b000,
                    b000 + 1,
                    b000 + (uint32_t)sx + 1,
                    b000 + (uint32_t)sx,
                    b000 + (uint32_t)(sy * sx),
                    b000 + (uint32_t)(sy * sx) + 1,
                    b000 + (uint32_t)(sy * sx) + (uint32_t)sx + 1,
                    b000 + (uint32_t)(sy * sx) + (uint32_t)sx
                };
                uint32_t sub[6][4];
                rw_tet10_subdivide_hex(c, sub);
                for (int s = 0; s < 6; ++s) {
                    memcpy(t4[tc++], sub[s], 4 * sizeof(uint32_t));
                }
            }
        }
    }

    int ok = rw_tet10_promote_from_tet4(out, t4, tc);
    free(t4);
    return ok;
}

/* ------------------------------------------------------------------------- */
/* 8. Arbitrary Closed RwMesh (mm) -> C3D10 (m) Volumetric Mesher            */
/* ------------------------------------------------------------------------- */

/* Closest point on triangle (a, b, c) to point p (Ericson real-time collision) */
static inline RwVec3 rw_tet10_closest_pt_tri(RwVec3 p, RwVec3 a, RwVec3 b, RwVec3 c) {
    RwVec3 ab = rw_tet10_v3_sub(b, a);
    RwVec3 ac = rw_tet10_v3_sub(c, a);
    RwVec3 ap = rw_tet10_v3_sub(p, a);
    double d1 = rw_tet10_v3_dot(ab, ap);
    double d2 = rw_tet10_v3_dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return a;

    RwVec3 bp = rw_tet10_v3_sub(p, b);
    double d3 = rw_tet10_v3_dot(ab, bp);
    double d4 = rw_tet10_v3_dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return b;

    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        double v = d1 / (d1 - d3);
        return rw_tet10_v3_add(a, rw_tet10_v3_scale(ab, v));
    }

    RwVec3 cp = rw_tet10_v3_sub(p, c);
    double d5 = rw_tet10_v3_dot(ab, cp);
    double d6 = rw_tet10_v3_dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return c;

    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        double w = d2 / (d2 - d6);
        return rw_tet10_v3_add(a, rw_tet10_v3_scale(ac, w));
    }

    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return rw_tet10_v3_add(b, rw_tet10_v3_scale(rw_tet10_v3_sub(c, b), w));
    }

    double denom = 1.0 / (va + vb + vc);
    double v = vb * denom;
    double w = vc * denom;
    return rw_tet10_v3_add(a, rw_tet10_v3_add(rw_tet10_v3_scale(ab, v), rw_tet10_v3_scale(ac, w)));
}

static inline int rw_tet10_ray_tri_hit(RwVec3 orig, RwVec3 dir,
                                       RwVec3 v0, RwVec3 v1, RwVec3 v2) {
    RwVec3 e1 = rw_tet10_v3_sub(v1, v0);
    RwVec3 e2 = rw_tet10_v3_sub(v2, v0);
    RwVec3 h = rw_tet10_v3_cross(dir, e2);
    double a = rw_tet10_v3_dot(e1, h);
    if (fabs(a) < 1e-18) return 0;
    double f = 1.0 / a;
    RwVec3 s = rw_tet10_v3_sub(orig, v0);
    double u = f * rw_tet10_v3_dot(s, h);
    if (u < 0.0 || u > 1.0) return 0;
    RwVec3 q = rw_tet10_v3_cross(s, e1);
    double v = f * rw_tet10_v3_dot(dir, q);
    if (v < 0.0 || u + v > 1.0) return 0;
    double t = f * rw_tet10_v3_dot(e2, q);
    return (t > 1e-12);
}

static inline int rw_tet10_point_inside_mesh(RwVec3 p, const RwVec3 *vpos_m,
                                             uint32_t (*tris)[3], uint32_t t_cnt) {
    const RwVec3 dirs[3] = {
        { 0.994521895, 0.087155743, 0.058144829 },
        { 0.072132510, 0.991444861, 0.108866875 },
        { 0.064231891, 0.119023441, 0.990814210 }
    };
    int votes = 0;
    for (int d = 0; d < 3; ++d) {
        int hits = 0;
        for (uint32_t t = 0; t < t_cnt; ++t) {
            if (rw_tet10_ray_tri_hit(p, dirs[d],
                                     vpos_m[tris[t][0]],
                                     vpos_m[tris[t][1]],
                                     vpos_m[tris[t][2]])) {
                hits++;
            }
        }
        if (hits & 1) votes++;
    }
    return (votes >= 2);
}

static inline RwVec3 rw_tet10_closest_pt_mesh(RwVec3 p, const RwVec3 *vpos_m,
                                              uint32_t (*tris)[3], uint32_t t_cnt) {
    double best_d2 = DBL_MAX;
    RwVec3 best_q = p;
    for (uint32_t t = 0; t < t_cnt; ++t) {
        RwVec3 q = rw_tet10_closest_pt_tri(p, vpos_m[tris[t][0]], vpos_m[tris[t][1]], vpos_m[tris[t][2]]);
        RwVec3 diff = rw_tet10_v3_sub(q, p);
        double d2 = rw_tet10_v3_dot(diff, diff);
        if (d2 < best_d2) { best_d2 = d2; best_q = q; }
    }
    return best_q;
}

static inline int rw_tet10_mesh_from_rwmesh(const RwMesh *surf_mm, int target_div, RwTet10Mesh *out) {
    rw_tet10_mesh_init(out);
    if (!surf_mm || !surf_mm->pos || !surf_mm->tris || surf_mm->v_cnt == 0 || surf_mm->t_cnt == 0) {
        return 0;
    }
    if (target_div < 2) target_div = 2;
    if (target_div > 48) target_div = 48;

    /* Convert surface vertices from mm -> SI meters */
    RwVec3 *vp = (RwVec3 *)malloc((size_t)surf_mm->v_cnt * sizeof(RwVec3));
    if (!vp) return 0;
    RwVec3 bmin = { DBL_MAX, DBL_MAX, DBL_MAX };
    RwVec3 bmax = { -DBL_MAX, -DBL_MAX, -DBL_MAX };
    for (uint32_t i = 0; i < surf_mm->v_cnt; ++i) {
        vp[i].x = surf_mm->pos[i].x * 1e-3;
        vp[i].y = surf_mm->pos[i].y * 1e-3;
        vp[i].z = surf_mm->pos[i].z * 1e-3;
        if (vp[i].x < bmin.x) bmin.x = vp[i].x;
        if (vp[i].y < bmin.y) bmin.y = vp[i].y;
        if (vp[i].z < bmin.z) bmin.z = vp[i].z;
        if (vp[i].x > bmax.x) bmax.x = vp[i].x;
        if (vp[i].y > bmax.y) bmax.y = vp[i].y;
        if (vp[i].z > bmax.z) bmax.z = vp[i].z;
    }

    RwVec3 ext = rw_tet10_v3_sub(bmax, bmin);
    double max_ext = ext.x;
    if (ext.y > max_ext) max_ext = ext.y;
    if (ext.z > max_ext) max_ext = ext.z;
    if (max_ext < 1e-9) { free(vp); return 0; }

    double h = max_ext / (double)target_div;
    int nx = (int)ceil(ext.x / h); if (nx < 1) nx = 1;
    int ny = (int)ceil(ext.y / h); if (ny < 1) ny = 1;
    int nz = (int)ceil(ext.z / h); if (nz < 1) nz = 1;
    double hx = ext.x / (double)nx;
    double hy = ext.y / (double)ny;
    double hz = ext.z / (double)nz;

    size_t n_cells = (size_t)nx * (size_t)ny * (size_t)nz;
    uint8_t *active = (uint8_t *)calloc(n_cells, 1);
    if (!active) { free(vp); return 0; }

    uint32_t active_cnt = 0;
    for (int k = 0; k < nz; ++k) {
        double cz = bmin.z + (k + 0.5) * hz;
        for (int j = 0; j < ny; ++j) {
            double cy = bmin.y + (j + 0.5) * hy;
            for (int i = 0; i < nx; ++i) {
                double cx = bmin.x + (i + 0.5) * hx;
                RwVec3 cp = { cx, cy, cz };
                if (rw_tet10_point_inside_mesh(cp, vp, surf_mm->tris, surf_mm->t_cnt)) {
                    active[((size_t)k * (size_t)ny + (size_t)j) * (size_t)nx + (size_t)i] = 1;
                    active_cnt++;
                }
            }
        }
    }

    if (active_cnt == 0) {
        free(active);
        free(vp);
        return 0;
    }

    int sx = nx + 1, sy = ny + 1, sz = nz + 1;
    size_t n_grid = (size_t)sx * (size_t)sy * (size_t)sz;
    int32_t *g2n = (int32_t *)malloc(n_grid * sizeof(int32_t));
    uint8_t *v_inc = (uint8_t *)calloc(n_grid, 1);
    if (!g2n || !v_inc) {
        free(g2n); free(v_inc); free(active); free(vp);
        return 0;
    }
    for (size_t i = 0; i < n_grid; ++i) g2n[i] = -1;

    uint32_t (*t4)[4] = (uint32_t (*)[4])malloc((size_t)active_cnt * 6 * sizeof(*t4));
    if (!t4) {
        free(g2n); free(v_inc); free(active); free(vp);
        return 0;
    }

    uint32_t tc = 0;
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                if (!active[((size_t)k * (size_t)ny + (size_t)j) * (size_t)nx + (size_t)i]) continue;
                int di[8] = {0,1,1,0,0,1,1,0};
                int dj[8] = {0,0,1,1,0,0,1,1};
                int dk[8] = {0,0,0,0,1,1,1,1};
                uint32_t c[8];
                for (int corner = 0; corner < 8; ++corner) {
                    int gi = i + di[corner], gj = j + dj[corner], gk = k + dk[corner];
                    size_t gidx = ((size_t)gk * (size_t)sy + (size_t)gj) * (size_t)sx + (size_t)gi;
                    v_inc[gidx]++;
                    if (g2n[gidx] < 0) {
                        RwVec3 p = { bmin.x + gi * hx, bmin.y + gj * hy, bmin.z + gk * hz };
                        uint32_t nid = rw_tet10_mesh_add_node(out, p);
                        g2n[gidx] = (int32_t)nid;
                    }
                    c[corner] = (uint32_t)g2n[gidx];
                }
                uint32_t sub[6][4];
                rw_tet10_subdivide_hex(c, sub);
                for (int s = 0; s < 6; ++s) {
                    rw_tet10_orient_tet4(out->nodes, sub[s]);
                    memcpy(t4[tc++], sub[s], 4 * sizeof(uint32_t));
                }
            }
        }
    }

    /* Identify boundary nodes and build incident-tet index for Jacobian guard */
    uint32_t n_corner = out->node_cnt;
    uint8_t *is_bnd = (uint8_t *)calloc(n_corner, 1);
    if (is_bnd) {
        for (size_t g = 0; g < n_grid; ++g) {
            if (g2n[g] >= 0 && v_inc[g] < 8) is_bnd[(uint32_t)g2n[g]] = 1;
        }
        /* Damped snapping of boundary corner nodes to closest surface triangle with detJ > 0 guard */
        for (uint32_t nid = 0; nid < n_corner; ++nid) {
            if (!is_bnd[nid]) continue;
            RwVec3 orig = out->nodes[nid];
            RwVec3 target = rw_tet10_closest_pt_mesh(orig, vp, surf_mm->tris, surf_mm->t_cnt);
            RwVec3 delta = rw_tet10_v3_sub(target, orig);
            double dlen = rw_tet10_v3_len(delta);
            double max_step = 0.45 * fmin(hx, fmin(hy, hz));
            if (dlen > max_step && dlen > 1e-18) {
                delta = rw_tet10_v3_scale(delta, max_step / dlen);
            }
            for (double alpha = 0.75; alpha >= 0.05; alpha *= 0.5) {
                out->nodes[nid] = rw_tet10_v3_add(orig, rw_tet10_v3_scale(delta, alpha));
                int ok = 1;
                for (uint32_t e = 0; e < tc; ++e) {
                    if (t4[e][0] == nid || t4[e][1] == nid || t4[e][2] == nid || t4[e][3] == nid) {
                        if (rw_tet10_tet4_signed_vol6(out->nodes, t4[e][0], t4[e][1], t4[e][2], t4[e][3]) <= 1e-18) {
                            ok = 0;
                            break;
                        }
                    }
                }
                if (ok) break;
                out->nodes[nid] = orig;
            }
        }
        free(is_bnd);
    }

    int ok = rw_tet10_promote_from_tet4(out, t4, tc);
    free(t4);
    free(g2n);
    free(v_inc);
    free(active);
    free(vp);
    return ok;
}

/* ------------------------------------------------------------------------- */
/* 9. Block-CSR (BSR-3x3) Sparse Matrix & Jacobi-PCG Solver                  */
/* ------------------------------------------------------------------------- */

static inline int rw_tet10_u32_cmp(const void *a, const void *b) {
    uint32_t ua = *(const uint32_t *)a;
    uint32_t ub = *(const uint32_t *)b;
    return (ua > ub) - (ua < ub);
}

static inline void rw_tet10_bsr_free(RwTet10Bsr *A) {
    if (!A) return;
    free(A->row_ptr);
    free(A->col_idx);
    free(A->diag_pos);
    free(A->vals);
    memset(A, 0, sizeof(*A));
}

/* Build node-level BSR-3x3 sparsity pattern from C3D10 connectivity */
static inline int rw_tet10_bsr_build_pattern(const RwTet10Mesh *m, RwTet10Bsr *A) {
    memset(A, 0, sizeof(*A));
    uint32_t N = m->node_cnt;
    A->n_nodes = N;

    /* Count max pairs per row */
    uint32_t *deg = (uint32_t *)calloc(N, sizeof(uint32_t));
    if (!deg) return 0;
    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        for (int a = 0; a < 10; ++a) deg[m->elems[e][a]] += 10;
    }

    uint32_t *tmp_ptr = (uint32_t *)malloc((size_t)(N + 1) * sizeof(uint32_t));
    if (!tmp_ptr) { free(deg); return 0; }
    tmp_ptr[0] = 0;
    for (uint32_t i = 0; i < N; ++i) tmp_ptr[i + 1] = tmp_ptr[i] + deg[i];
    uint32_t total_raw = tmp_ptr[N];
    uint32_t *raw_col = (uint32_t *)malloc((size_t)total_raw * sizeof(uint32_t));
    if (!raw_col) { free(deg); free(tmp_ptr); return 0; }

    uint32_t *cur = (uint32_t *)malloc((size_t)N * sizeof(uint32_t));
    if (!cur) { free(deg); free(tmp_ptr); free(raw_col); return 0; }
    memcpy(cur, tmp_ptr, (size_t)N * sizeof(uint32_t));

    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        for (int a = 0; a < 10; ++a) {
            uint32_t ra = m->elems[e][a];
            for (int b = 0; b < 10; ++b) {
                raw_col[cur[ra]++] = m->elems[e][b];
            }
        }
    }
    free(cur);
    free(deg);

    /* Sort & deduplicate each row */
    A->row_ptr = (uint32_t *)malloc((size_t)(N + 1) * sizeof(uint32_t));
    A->diag_pos = (uint32_t *)malloc((size_t)N * sizeof(uint32_t));
    if (!A->row_ptr || !A->diag_pos) {
        free(tmp_ptr); free(raw_col); rw_tet10_bsr_free(A); return 0;
    }

    uint32_t nnz = 0;
    A->row_ptr[0] = 0;
    for (uint32_t i = 0; i < N; ++i) {
        uint32_t s = tmp_ptr[i], e = tmp_ptr[i + 1];
        uint32_t len = e - s;
        if (len > 1) qsort(&raw_col[s], len, sizeof(uint32_t), rw_tet10_u32_cmp);
        uint32_t out_w = s;
        for (uint32_t k = s; k < e; ++k) {
            if (out_w == s || raw_col[k] != raw_col[out_w - 1]) {
                raw_col[out_w++] = raw_col[k];
            }
        }
        nnz += (out_w - s);
        A->row_ptr[i + 1] = nnz;
    }

    A->nnz_blocks = nnz;
    A->col_idx = (uint32_t *)malloc((size_t)nnz * sizeof(uint32_t));
    A->vals = (double *)calloc((size_t)nnz * 9, sizeof(double));
    if (!A->col_idx || !A->vals) {
        free(tmp_ptr); free(raw_col); rw_tet10_bsr_free(A); return 0;
    }

    for (uint32_t i = 0; i < N; ++i) {
        uint32_t s = tmp_ptr[i];
        uint32_t dst = A->row_ptr[i];
        uint32_t len = A->row_ptr[i + 1] - dst;
        memcpy(&A->col_idx[dst], &raw_col[s], (size_t)len * sizeof(uint32_t));
        for (uint32_t p = dst; p < dst + len; ++p) {
            if (A->col_idx[p] == i) { A->diag_pos[i] = p; break; }
        }
    }

    free(tmp_ptr);
    free(raw_col);
    return 1;
}

static inline uint32_t rw_tet10_bsr_find(const RwTet10Bsr *A, uint32_t row, uint32_t col) {
    uint32_t lo = A->row_ptr[row];
    uint32_t hi = A->row_ptr[row + 1];
    while (lo < hi) {
        uint32_t mid = lo + ((hi - lo) >> 1);
        uint32_t c = A->col_idx[mid];
        if (c == col) return mid;
        if (c < col) lo = mid + 1;
        else hi = mid;
    }
    return UINT32_MAX;
}

static inline void rw_tet10_bsr_zero(RwTet10Bsr *A) {
    memset(A->vals, 0, (size_t)A->nnz_blocks * 9 * sizeof(double));
}

static inline void rw_tet10_bsr_spmv(const RwTet10Bsr *A, const double *x, double *y) {
    uint32_t N = A->n_nodes;
    for (uint32_t i = 0; i < N; ++i) {
        double y0 = 0.0, y1 = 0.0, y2 = 0.0;
        uint32_t p0 = A->row_ptr[i], p1 = A->row_ptr[i + 1];
        for (uint32_t p = p0; p < p1; ++p) {
            uint32_t j = A->col_idx[p] * 3;
            double x0 = x[j + 0], x1 = x[j + 1], x2 = x[j + 2];
            const double *v = &A->vals[(size_t)p * 9];
            y0 += v[0]*x0 + v[1]*x1 + v[2]*x2;
            y1 += v[3]*x0 + v[4]*x1 + v[5]*x2;
            y2 += v[6]*x0 + v[7]*x1 + v[8]*x2;
        }
        uint32_t ri = i * 3;
        y[ri + 0] = y0;
        y[ri + 1] = y1;
        y[ri + 2] = y2;
    }
}

/* Assemble global stiffness matrix K into BSR-3x3 */
static inline void rw_tet10_assemble_K(const RwTet10Mesh *m, const RwTet10Material *mat,
                                       RwTet10Bsr *K, double *out_total_vol) {
    double D[36];
    rw_tet10_build_D(mat, D);
    rw_tet10_bsr_zero(K);
    double total_vol = 0.0;

    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        RwVec3 X[10];
        for (int a = 0; a < 10; ++a) X[a] = m->nodes[m->elems[e][a]];
        double Ke[900];
        double evol = 0.0;
        rw_tet10_elem_ke(X, D, Ke, &evol, NULL);
        total_vol += evol;

        for (int a = 0; a < 10; ++a) {
            uint32_t ra = m->elems[e][a];
            for (int b = 0; b < 10; ++b) {
                uint32_t cb = m->elems[e][b];
                uint32_t pos = rw_tet10_bsr_find(K, ra, cb);
                if (pos == UINT32_MAX) continue;
                double *dst = &K->vals[(size_t)pos * 9];
                int r0 = a * 3, c0 = b * 3;
                dst[0] += Ke[(r0+0)*30 + c0+0]; dst[1] += Ke[(r0+0)*30 + c0+1]; dst[2] += Ke[(r0+0)*30 + c0+2];
                dst[3] += Ke[(r0+1)*30 + c0+0]; dst[4] += Ke[(r0+1)*30 + c0+1]; dst[5] += Ke[(r0+1)*30 + c0+2];
                dst[6] += Ke[(r0+2)*30 + c0+0]; dst[7] += Ke[(r0+2)*30 + c0+1]; dst[8] += Ke[(r0+2)*30 + c0+2];
            }
        }
    }
    if (out_total_vol) *out_total_vol = total_vol;
}

/* Assemble consistent mass matrix M or HRZ-lumped positive diagonal mass */
static inline void rw_tet10_assemble_mass_hrz(const RwTet10Mesh *m, const RwTet10Material *mat,
                                              double *M_lump_node, double *out_total_mass) {
    memset(M_lump_node, 0, (size_t)m->node_cnt * sizeof(double));
    double qp[4][3], qw[4];
    rw_tet10_keast4(qp, qw);
    double rho = mat->density_kg_m3;
    double total_mass = 0.0;

    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        RwVec3 X[10];
        for (int a = 0; a < 10; ++a) X[a] = m->nodes[m->elems[e][a]];
        double mdiag[10] = {0};
        double evol = 0.0;
        for (int q = 0; q < 4; ++q) {
            double N[10], dN[10][3], dNdx[10][3], detj = 0.0;
            rw_tet10_shape_N(qp[q][0], qp[q][1], qp[q][2], N);
            rw_tet10_shape_dN(qp[q][0], qp[q][1], qp[q][2], dN);
            if (!rw_tet10_jacobian(X, dN, dNdx, &detj)) continue;
            double dv = qw[q] * detj;
            evol += dv;
            for (int a = 0; a < 10; ++a) {
                mdiag[a] += rho * N[a] * N[a] * dv;
            }
        }
        double emass = rho * evol;
        total_mass += emass;
        double dsum = 0.0;
        for (int a = 0; a < 10; ++a) dsum += mdiag[a];
        double scale = (dsum > 1e-30) ? (emass / dsum) : 0.0;
        for (int a = 0; a < 10; ++a) {
            M_lump_node[m->elems[e][a]] += mdiag[a] * scale;
        }
    }
    if (out_total_mass) *out_total_mass = total_mass;
}

/* Assemble thermal load vector f_th = sum_e int(B^T D eps_th dV) */
static inline void rw_tet10_assemble_thermal_load(const RwTet10Mesh *m,
                                                  const RwTet10Material *mat,
                                                  double uniform_dT,
                                                  const double *node_dT,
                                                  double *f_th) {
    double D[36];
    rw_tet10_build_D(mat, D);
    double qp[4][3], qw[4];
    rw_tet10_keast4(qp, qw);
    memset(f_th, 0, (size_t)m->node_cnt * 3 * sizeof(double));

    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        RwVec3 X[10];
        for (int a = 0; a < 10; ++a) X[a] = m->nodes[m->elems[e][a]];
        for (int q = 0; q < 4; ++q) {
            double N[10], dN[10][3], dNdx[10][3], detj = 0.0;
            rw_tet10_shape_N(qp[q][0], qp[q][1], qp[q][2], N);
            rw_tet10_shape_dN(qp[q][0], qp[q][1], qp[q][2], dN);
            if (!rw_tet10_jacobian(X, dN, dNdx, &detj)) continue;
            double dT = uniform_dT;
            if (node_dT) {
                dT = 0.0;
                for (int a = 0; a < 10; ++a) dT += N[a] * node_dT[m->elems[e][a]];
            }
            double eps_th[6];
            rw_tet10_thermal_strain(mat, dT, eps_th);
            double sig_th[6];
            for (int i = 0; i < 6; ++i) {
                double s = 0.0;
                for (int j = 0; j < 6; ++j) s += D[i*6 + j] * eps_th[j];
                sig_th[i] = s;
            }
            double dv = qw[q] * detj;
            for (int a = 0; a < 10; ++a) {
                uint32_t idx = m->elems[e][a] * 3;
                double ax = dNdx[a][0], ay = dNdx[a][1], az = dNdx[a][2];
                f_th[idx + 0] += (ax*sig_th[0] + ay*sig_th[3] + az*sig_th[5]) * dv;
                f_th[idx + 1] += (ay*sig_th[1] + ax*sig_th[3] + az*sig_th[4]) * dv;
                f_th[idx + 2] += (az*sig_th[2] + ay*sig_th[4] + ax*sig_th[5]) * dv;
            }
        }
    }
}

/* Assemble gravity body load f_g = rho * g * V */
static inline void rw_tet10_assemble_gravity_load(const RwTet10Mesh *m,
                                                  const RwTet10Material *mat,
                                                  RwVec3 gravity,
                                                  double *f_g) {
    double qp[4][3], qw[4];
    rw_tet10_keast4(qp, qw);
    double rho = mat->density_kg_m3;
    for (uint32_t e = 0; e < m->elem_cnt; ++e) {
        RwVec3 X[10];
        for (int a = 0; a < 10; ++a) X[a] = m->nodes[m->elems[e][a]];
        for (int q = 0; q < 4; ++q) {
            double N[10], dN[10][3], dNdx[10][3], detj = 0.0;
            rw_tet10_shape_N(qp[q][0], qp[q][1], qp[q][2], N);
            rw_tet10_shape_dN(qp[q][0], qp[q][1], qp[q][2], dN);
            if (!rw_tet10_jacobian(X, dN, dNdx, &detj)) continue;
            double dm = rho * qw[q] * detj;
            for (int a = 0; a < 10; ++a) {
                uint32_t idx = m->elems[e][a] * 3;
                f_g[idx + 0] += N[a] * dm * gravity.x;
                f_g[idx + 1] += N[a] * dm * gravity.y;
                f_g[idx + 2] += N[a] * dm * gravity.z;
            }
        }
    }
}

/* Build 3x3 Block-Jacobi preconditioner M_inv from K diagonal blocks (masked for fixed DOFs) */
static inline void rw_tet10_build_block_jacobi(const RwTet10Bsr *K, const uint8_t *fix_mask,
                                               double *M_inv) {
    uint32_t N = K->n_nodes;
    for (uint32_t i = 0; i < N; ++i) {
        uint8_t fm = fix_mask ? fix_mask[i] : 0;
        const double *d = &K->vals[(size_t)K->diag_pos[i] * 9];
        double A[9] = { d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7], d[8] };
        /* Mask fixed DOFs cleanly */
        for (int c = 0; c < 3; ++c) {
            if (fm & (1u << c)) {
                for (int r = 0; r < 3; ++r) { A[c*3 + r] = 0.0; A[r*3 + c] = 0.0; }
                A[c*3 + c] = 1.0;
            }
        }
        double inv[9], det = 0.0;
        if (!rw_tet10_inv3x3(A, inv, &det)) {
            memset(inv, 0, sizeof(inv));
            inv[0] = (fabs(A[0]) > 1e-30) ? (1.0 / A[0]) : 1.0;
            inv[4] = (fabs(A[4]) > 1e-30) ? (1.0 / A[4]) : 1.0;
            inv[8] = (fabs(A[8]) > 1e-30) ? (1.0 / A[8]) : 1.0;
        }
        memcpy(&M_inv[(size_t)i * 9], inv, 9 * sizeof(double));
    }
}

/* Preconditioned Conjugate Gradient with 3x3 Block-Jacobi & Dirichlet mask */
static inline int rw_tet10_pcg_solve(const RwTet10Bsr *K,
                                     const uint8_t *fix_mask,
                                     const double *b,
                                     double *x,
                                     double tol,
                                     int max_iters,
                                     int *out_iters,
                                     double *out_rel_res) {
    uint32_t N = K->n_nodes;
    size_t ndof = (size_t)N * 3;
    double *r  = (double *)malloc(ndof * sizeof(double));
    double *z  = (double *)malloc(ndof * sizeof(double));
    double *p  = (double *)malloc(ndof * sizeof(double));
    double *Ap = (double *)malloc(ndof * sizeof(double));
    double *Minv = (double *)malloc((size_t)N * 9 * sizeof(double));
    if (!r || !z || !p || !Ap || !Minv) {
        free(r); free(z); free(p); free(Ap); free(Minv);
        return 0;
    }

    rw_tet10_build_block_jacobi(K, fix_mask, Minv);

    /* Ensure fixed DOFs in x are zeroed before initial residual */
    for (uint32_t i = 0; i < N; ++i) {
        uint8_t fm = fix_mask ? fix_mask[i] : 0;
        if (fm & RW_TET10_FIX_X) x[i*3 + 0] = 0.0;
        if (fm & RW_TET10_FIX_Y) x[i*3 + 1] = 0.0;
        if (fm & RW_TET10_FIX_Z) x[i*3 + 2] = 0.0;
    }

    rw_tet10_bsr_spmv(K, x, Ap);
    double bnorm2 = 0.0, rz = 0.0;
    for (uint32_t i = 0; i < N; ++i) {
        uint8_t fm = fix_mask ? fix_mask[i] : 0;
        for (int c = 0; c < 3; ++c) {
            size_t k = (size_t)i * 3 + (size_t)c;
            if (fm & (1u << c)) {
                r[k] = 0.0;
            } else {
                r[k] = b[k] - Ap[k];
                bnorm2 += b[k] * b[k];
            }
        }
        const double *mi = &Minv[(size_t)i * 9];
        double r0 = r[i*3+0], r1 = r[i*3+1], r2 = r[i*3+2];
        z[i*3+0] = mi[0]*r0 + mi[1]*r1 + mi[2]*r2;
        z[i*3+1] = mi[3]*r0 + mi[4]*r1 + mi[5]*r2;
        z[i*3+2] = mi[6]*r0 + mi[7]*r1 + mi[8]*r2;
        if (fm & RW_TET10_FIX_X) z[i*3+0] = 0.0;
        if (fm & RW_TET10_FIX_Y) z[i*3+1] = 0.0;
        if (fm & RW_TET10_FIX_Z) z[i*3+2] = 0.0;
        p[i*3+0] = z[i*3+0]; p[i*3+1] = z[i*3+1]; p[i*3+2] = z[i*3+2];
        rz += r[i*3+0]*z[i*3+0] + r[i*3+1]*z[i*3+1] + r[i*3+2]*z[i*3+2];
    }

    double bnorm = sqrt(bnorm2);
    if (bnorm < 1e-30) {
        if (out_iters) *out_iters = 0;
        if (out_rel_res) *out_rel_res = 0.0;
        free(r); free(z); free(p); free(Ap); free(Minv);
        return 1;
    }

    int iter = 0;
    double rel_res = 1.0;
    for (iter = 1; iter <= max_iters; ++iter) {
        rw_tet10_bsr_spmv(K, p, Ap);
        double pAp = 0.0;
        for (uint32_t i = 0; i < N; ++i) {
            uint8_t fm = fix_mask ? fix_mask[i] : 0;
            if (fm & RW_TET10_FIX_X) Ap[i*3+0] = 0.0;
            if (fm & RW_TET10_FIX_Y) Ap[i*3+1] = 0.0;
            if (fm & RW_TET10_FIX_Z) Ap[i*3+2] = 0.0;
            pAp += p[i*3+0]*Ap[i*3+0] + p[i*3+1]*Ap[i*3+1] + p[i*3+2]*Ap[i*3+2];
        }
        if (pAp <= 1e-30) break;
        double alpha = rz / pAp;

        double rnorm2 = 0.0;
        for (size_t k = 0; k < ndof; ++k) {
            x[k] += alpha * p[k];
            r[k] -= alpha * Ap[k];
            rnorm2 += r[k] * r[k];
        }
        rel_res = sqrt(rnorm2) / bnorm;
        if (rel_res <= tol) break;

        double rz_new = 0.0;
        for (uint32_t i = 0; i < N; ++i) {
            uint8_t fm = fix_mask ? fix_mask[i] : 0;
            const double *mi = &Minv[(size_t)i * 9];
            double r0 = r[i*3+0], r1 = r[i*3+1], r2 = r[i*3+2];
            z[i*3+0] = (fm & RW_TET10_FIX_X) ? 0.0 : (mi[0]*r0 + mi[1]*r1 + mi[2]*r2);
            z[i*3+1] = (fm & RW_TET10_FIX_Y) ? 0.0 : (mi[3]*r0 + mi[4]*r1 + mi[5]*r2);
            z[i*3+2] = (fm & RW_TET10_FIX_Z) ? 0.0 : (mi[6]*r0 + mi[7]*r1 + mi[8]*r2);
            rz_new += r[i*3+0]*z[i*3+0] + r[i*3+1]*z[i*3+1] + r[i*3+2]*z[i*3+2];
        }
        double beta = rz_new / rz;
        rz = rz_new;
        for (size_t k = 0; k < ndof; ++k) {
            p[k] = z[k] + beta * p[k];
        }
    }

    if (out_iters) *out_iters = iter;
    if (out_rel_res) *out_rel_res = rel_res;
    free(r); free(z); free(p); free(Ap); free(Minv);
    return (rel_res <= tol * 10.0);
}

/* ------------------------------------------------------------------------- */
/* 10. Stress Post-Processing & RwMesh Vertex Mapping                        */
/* ------------------------------------------------------------------------- */

typedef struct {
    double vm;
    double vol;
} RwTet10VolPair;

static inline int rw_tet10_volpair_cmp(const void *a, const void *b) {
    double va = ((const RwTet10VolPair *)a)->vm;
    double vb = ((const RwTet10VolPair *)b)->vm;
    return (va > vb) - (va < vb);
}

static inline void rw_tet10_static_res_free(RwTet10StaticRes *r) {
    if (!r) return;
    free(r->u);
    free(r->node_vm_mpa);
    free(r->node_tw);
    free(r->elem_vm_mpa);
    free(r->elem_tw);
    free(r->elem_vol_m3);
    free(r->elem_eps_max);
    memset(r, 0, sizeof(*r));
}

static inline int rw_tet10_postprocess(const RwTet10Mesh *m,
                                       const RwTet10Material *mat,
                                       double uniform_dT,
                                       const double *node_dT,
                                       RwTet10StaticRes *res) {
    uint32_t N = m->node_cnt, E = m->elem_cnt;
    res->node_cnt = N;
    res->elem_cnt = E;
    res->node_vm_mpa  = (double *)calloc(N, sizeof(double));
    res->node_tw      = (double *)calloc(N, sizeof(double));
    res->elem_vm_mpa  = (double *)calloc(E, sizeof(double));
    res->elem_tw      = (double *)calloc(E, sizeof(double));
    res->elem_vol_m3  = (double *)calloc(E, sizeof(double));
    res->elem_eps_max = (double *)calloc(E, sizeof(double));
    double *node_vol  = (double *)calloc(N, sizeof(double));
    RwTet10VolPair *vp = (RwTet10VolPair *)malloc((size_t)E * sizeof(RwTet10VolPair));
    if (!res->node_vm_mpa || !res->node_tw || !res->elem_vm_mpa || !res->elem_tw ||
        !res->elem_vol_m3 || !res->elem_eps_max || !node_vol || !vp) {
        free(node_vol); free(vp);
        return 0;
    }

    double D[36];
    rw_tet10_build_D(mat, D);
    double qp[4][3], qw[4];
    rw_tet10_keast4(qp, qw);

    double umax = 0.0;
    for (uint32_t i = 0; i < N; ++i) {
        double d = sqrt(res->u[i*3+0]*res->u[i*3+0] +
                        res->u[i*3+1]*res->u[i*3+1] +
                        res->u[i*3+2]*res->u[i*3+2]);
        if (d > umax) umax = d;
    }
    res->u_max_mm = umax * 1000.0;

    double vm_max = 0.0, tw_max = 0.0;
    double p1_max = -DBL_MAX, p3_min = DBL_MAX;
    double total_vol = 0.0;

    for (uint32_t e = 0; e < E; ++e) {
        RwVec3 X[10];
        double ue[30];
        for (int a = 0; a < 10; ++a) {
            uint32_t nid = m->elems[e][a];
            X[a] = m->nodes[nid];
            ue[a*3+0] = res->u[nid*3+0];
            ue[a*3+1] = res->u[nid*3+1];
            ue[a*3+2] = res->u[nid*3+2];
        }

        double evol = 0.0, evm = 0.0, etw = 0.0, eeps = 0.0;
        for (int q = 0; q < 4; ++q) {
            double Nv[10], dN[10][3], dNdx[10][3], detj = 0.0;
            rw_tet10_shape_N(qp[q][0], qp[q][1], qp[q][2], Nv);
            rw_tet10_shape_dN(qp[q][0], qp[q][1], qp[q][2], dN);
            if (!rw_tet10_jacobian(X, dN, dNdx, &detj)) continue;
            double dv = qw[q] * detj;
            evol += dv;

            double eps[6] = {0};
            for (int a = 0; a < 10; ++a) {
                double ax = dNdx[a][0], ay = dNdx[a][1], az = dNdx[a][2];
                double ux = ue[a*3+0], uy = ue[a*3+1], uz = ue[a*3+2];
                eps[0] += ax * ux;
                eps[1] += ay * uy;
                eps[2] += az * uz;
                eps[3] += ay * ux + ax * uy;
                eps[4] += az * uy + ay * uz;
                eps[5] += az * ux + ax * uz;
            }

            double dT = uniform_dT;
            if (node_dT) {
                dT = 0.0;
                for (int a = 0; a < 10; ++a) dT += Nv[a] * node_dT[m->elems[e][a]];
            }
            double eps_th[6];
            rw_tet10_thermal_strain(mat, dT, eps_th);
            double eps_el[6];
            for (int i = 0; i < 6; ++i) eps_el[i] = eps[i] - eps_th[i];

            double sig_pa[6];
            for (int i = 0; i < 6; ++i) {
                double s = 0.0;
                for (int j = 0; j < 6; ++j) s += D[i*6 + j] * eps_el[j];
                sig_pa[i] = s;
            }

            double vm_mpa = rw_tet10_von_mises(sig_pa) * 1e-6;
            double tw = rw_tet10_tsai_wu(mat, sig_pa);

            double sig_mpa[6];
            for (int i = 0; i < 6; ++i) sig_mpa[i] = sig_pa[i] * 1e-6;
            double prin[3];
            rw_tet10_sym3_eig(sig_mpa, prin);
            if (prin[0] > p1_max) p1_max = prin[0];
            if (prin[2] < p3_min) p3_min = prin[2];

            double eps_tens[6] = { eps_el[0], eps_el[1], eps_el[2],
                                   0.5*eps_el[3], 0.5*eps_el[4], 0.5*eps_el[5] };
            double eprin[3];
            rw_tet10_sym3_eig(eps_tens, eprin);
            double eabs = fmax(fabs(eprin[0]), fabs(eprin[2]));
            if (eabs > eeps) eeps = eabs;

            evm += vm_mpa * dv;
            etw += tw * dv;
        }

        if (evol > 1e-30) {
            evm /= evol;
            etw /= evol;
        }
        res->elem_vm_mpa[e] = evm;
        res->elem_tw[e] = etw;
        res->elem_vol_m3[e] = evol;
        res->elem_eps_max[e] = eeps;
        vp[e].vm = evm;
        vp[e].vol = evol;
        total_vol += evol;

        if (evm > vm_max) vm_max = evm;
        if (etw > tw_max) tw_max = etw;

        for (int a = 0; a < 10; ++a) {
            uint32_t nid = m->elems[e][a];
            res->node_vm_mpa[nid] += evm * evol;
            res->node_tw[nid] += etw * evol;
            node_vol[nid] += evol;
        }
    }

    for (uint32_t i = 0; i < N; ++i) {
        if (node_vol[i] > 1e-30) {
            res->node_vm_mpa[i] /= node_vol[i];
            res->node_tw[i] /= node_vol[i];
        }
    }

    /* Volume-weighted P99 von Mises stress */
    qsort(vp, E, sizeof(RwTet10VolPair), rw_tet10_volpair_cmp);
    double target = 0.99 * total_vol;
    double acc = 0.0;
    double vm_p99 = vm_max;
    for (uint32_t e = 0; e < E; ++e) {
        acc += vp[e].vol;
        if (acc >= target) { vm_p99 = vp[e].vm; break; }
    }

    res->vm_max_mpa = vm_max;
    res->vm_p99_mpa = vm_p99;
    res->tsai_wu_max = tw_max;
    res->sigma_p1_max_mpa = (p1_max > -DBL_MAX * 0.5) ? p1_max : 0.0;
    res->sigma_p3_min_mpa = (p3_min <  DBL_MAX * 0.5) ? p3_min : 0.0;
    res->fos_p99 = (vm_p99 > 1e-9) ? (mat->yield_mpa / vm_p99) : 999.0;
    res->total_volume_m3 = total_vol;
    res->total_mass_kg = total_vol * mat->density_kg_m3;

    free(node_vol);
    free(vp);
    return 1;
}

/* Map nodal C3D10 von Mises stresses directly onto RwMesh vertices (mm -> m lookup) */
static inline void rw_tet10_map_stress_to_rwmesh(const RwTet10Mesh *tet,
                                                 const RwTet10StaticRes *res,
                                                 const RwMesh *vis_mesh_mm,
                                                 float *out_vertex_mpa,
                                                 float *out_vertex_norm01) {
    if (!tet || !res || !res->node_vm_mpa || !vis_mesh_mm || !vis_mesh_mm->pos) return;
    double scale = (res->vm_p99_mpa > 1e-9) ? (1.0 / res->vm_p99_mpa) : 1.0;

    for (uint32_t v = 0; v < vis_mesh_mm->v_cnt; ++v) {
        RwVec3 p = {
            vis_mesh_mm->pos[v].x * 1e-3,
            vis_mesh_mm->pos[v].y * 1e-3,
            vis_mesh_mm->pos[v].z * 1e-3
        };
        double best_d2 = DBL_MAX;
        uint32_t best_n = 0;
        for (uint32_t n = 0; n < tet->node_cnt; ++n) {
            RwVec3 d = rw_tet10_v3_sub(tet->nodes[n], p);
            double d2 = rw_tet10_v3_dot(d, d);
            if (d2 < best_d2) { best_d2 = d2; best_n = n; }
        }
        double vm = res->node_vm_mpa[best_n];
        if (out_vertex_mpa) out_vertex_mpa[v] = (float)vm;
        if (out_vertex_norm01) {
            double t = vm * scale;
            if (t < 0.0) t = 0.0;
            if (t > 1.0) t = 1.0;
            out_vertex_norm01[v] = (float)t;
        }
    }
}

/* ------------------------------------------------------------------------- */
/* 11. High-Level Solvers: Static, Thermo-Mechanical, Modal, Snap Contact    */
/* ------------------------------------------------------------------------- */

static inline int rw_tet10_solve_static(const RwTet10Mesh *m,
                                        const RwTet10Material *mat,
                                        const uint8_t *fix_mask,
                                        const double *f_ext,
                                        RwVec3 gravity,
                                        double tol,
                                        int max_iters,
                                        RwTet10StaticRes *res) {
    memset(res, 0, sizeof(*res));
    if (!m || m->elem_cnt == 0 || m->node_cnt == 0) return 0;

    RwTet10Bsr K;
    if (!rw_tet10_bsr_build_pattern(m, &K)) return 0;
    rw_tet10_assemble_K(m, mat, &K, NULL);

    size_t ndof = (size_t)m->node_cnt * 3;
    double *rhs = (double *)calloc(ndof, sizeof(double));
    res->u = (double *)calloc(ndof, sizeof(double));
    if (!rhs || !res->u) {
        free(rhs); rw_tet10_static_res_free(res); rw_tet10_bsr_free(&K); return 0;
    }

    if (f_ext) memcpy(rhs, f_ext, ndof * sizeof(double));
    if (fabs(gravity.x) > 0.0 || fabs(gravity.y) > 0.0 || fabs(gravity.z) > 0.0) {
        rw_tet10_assemble_gravity_load(m, mat, gravity, rhs);
    }

    res->converged = rw_tet10_pcg_solve(&K, fix_mask, rhs, res->u, tol, max_iters,
                                        &res->pcg_iters, &res->pcg_rel_res);
    rw_tet10_postprocess(m, mat, 0.0, NULL, res);

    free(rhs);
    rw_tet10_bsr_free(&K);
    return res->converged;
}

/* Coupled thermo-mechanical static solve with uniform or per-node delta-T */
static inline int rw_tet10_solve_thermo_mech(const RwTet10Mesh *m,
                                             const RwTet10Material *mat,
                                             const uint8_t *fix_mask,
                                             const double *f_ext,
                                             double uniform_dT,
                                             const double *node_dT,
                                             double tol,
                                             int max_iters,
                                             RwTet10StaticRes *res) {
    memset(res, 0, sizeof(*res));
    if (!m || m->elem_cnt == 0 || m->node_cnt == 0) return 0;

    RwTet10Bsr K;
    if (!rw_tet10_bsr_build_pattern(m, &K)) return 0;
    rw_tet10_assemble_K(m, mat, &K, NULL);

    size_t ndof = (size_t)m->node_cnt * 3;
    double *rhs = (double *)calloc(ndof, sizeof(double));
    res->u = (double *)calloc(ndof, sizeof(double));
    if (!rhs || !res->u) {
        free(rhs); rw_tet10_static_res_free(res); rw_tet10_bsr_free(&K); return 0;
    }

    rw_tet10_assemble_thermal_load(m, mat, uniform_dT, node_dT, rhs);
    if (f_ext) {
        for (size_t k = 0; k < ndof; ++k) rhs[k] += f_ext[k];
    }

    res->converged = rw_tet10_pcg_solve(&K, fix_mask, rhs, res->u, tol, max_iters,
                                        &res->pcg_iters, &res->pcg_rel_res);
    rw_tet10_postprocess(m, mat, uniform_dT, node_dT, res);

    free(rhs);
    rw_tet10_bsr_free(&K);
    return res->converged;
}

/*
 * Modal NVH solver via inverse subspace iteration with HRZ-lumped C3D10 mass.
 * Extracts the lowest 3 natural frequencies (freq_hz[0..2]) accurately,
 * preserving repeated/close bending modes.
 */
static inline int rw_tet10_solve_modal(const RwTet10Mesh *m,
                                       const RwTet10Material *mat,
                                       const uint8_t *fix_mask,
                                       int max_subspace_iters,
                                       RwTet10ModalRes *res) {
    memset(res, 0, sizeof(*res));
    if (!m || m->elem_cnt == 0 || m->node_cnt == 0) return 0;
    if (max_subspace_iters < 4) max_subspace_iters = 12;

    const int nvec = 6; /* Subspace dimension >= 6 for accurate first 3 modes */
    uint32_t N = m->node_cnt;
    size_t ndof = (size_t)N * 3;

    RwTet10Bsr K;
    if (!rw_tet10_bsr_build_pattern(m, &K)) return 0;
    rw_tet10_assemble_K(m, mat, &K, NULL);

    double *M_node = (double *)calloc(N, sizeof(double));
    double *Q = (double *)calloc((size_t)nvec * ndof, sizeof(double));
    double *Z = (double *)calloc((size_t)nvec * ndof, sizeof(double));
    double *rhs = (double *)calloc(ndof, sizeof(double));
    if (!M_node || !Q || !Z || !rhs) {
        free(M_node); free(Q); free(Z); free(rhs); rw_tet10_bsr_free(&K);
        return 0;
    }

    rw_tet10_assemble_mass_hrz(m, mat, M_node, &res->total_mass_kg);

    /* Deterministic smooth initial subspace spanning all 3 coordinate directions */
    for (int v = 0; v < nvec; ++v) {
        double *qv = &Q[(size_t)v * ndof];
        int dir = v % 3;
        int mode = (v / 3) + 1;
        for (uint32_t i = 0; i < N; ++i) {
            uint8_t fm = fix_mask ? fix_mask[i] : 0;
            if (fm & (1u << dir)) continue;
            double ph = (m->nodes[i].x * 13.7 + m->nodes[i].y * 7.3 + m->nodes[i].z * 19.1) * mode;
            qv[i*3 + dir] = sin(ph + 0.5 * (double)v) + 0.25 * cos(ph * 0.7);
        }
    }

    /* M-orthonormalize initial Q via modified Gram-Schmidt */
    for (int v = 0; v < nvec; ++v) {
        double *qv = &Q[(size_t)v * ndof];
        for (int u = 0; u < v; ++u) {
            double *qu = &Q[(size_t)u * ndof];
            double dot = 0.0;
            for (uint32_t i = 0; i < N; ++i) {
                double mi = M_node[i];
                dot += mi * (qu[i*3+0]*qv[i*3+0] + qu[i*3+1]*qv[i*3+1] + qu[i*3+2]*qv[i*3+2]);
            }
            for (size_t k = 0; k < ndof; ++k) qv[k] -= dot * qu[k];
        }
        double n2 = 0.0;
        for (uint32_t i = 0; i < N; ++i) {
            double mi = M_node[i];
            n2 += mi * (qv[i*3+0]*qv[i*3+0] + qv[i*3+1]*qv[i*3+1] + qv[i*3+2]*qv[i*3+2]);
        }
        double invn = (n2 > 1e-30) ? (1.0 / sqrt(n2)) : 0.0;
        for (size_t k = 0; k < ndof; ++k) qv[k] *= invn;
    }

    double lam_prev[3] = { 0.0, 0.0, 0.0 };
    double lam_curr[3] = { 0.0, 0.0, 0.0 };
    int iter = 0;

    for (iter = 1; iter <= max_subspace_iters; ++iter) {
        /* Z = K^-1 * M * Q */
        for (int v = 0; v < nvec; ++v) {
            const double *qv = &Q[(size_t)v * ndof];
            double *zv = &Z[(size_t)v * ndof];
            for (uint32_t i = 0; i < N; ++i) {
                double mi = M_node[i];
                rhs[i*3+0] = mi * qv[i*3+0];
                rhs[i*3+1] = mi * qv[i*3+1];
                rhs[i*3+2] = mi * qv[i*3+2];
            }
            /* Use previous Z as warm-start */
            int it = 0; double rr = 0.0;
            rw_tet10_pcg_solve(&K, fix_mask, rhs, zv, 1e-7, 2500, &it, &rr);
        }

        /* Rayleigh-Ritz projected stiffness Kr = Z^T K Z = Z^T M Q and mass Mr = Z^T M Z */
        double Kr[36] = {0}, Mr[36] = {0};
        for (int a = 0; a < nvec; ++a) {
            const double *za = &Z[(size_t)a * ndof];
            for (int b = a; b < nvec; ++b) {
                const double *zb = &Z[(size_t)b * ndof];
                const double *qb = &Q[(size_t)b * ndof];
                double sk = 0.0, sm = 0.0;
                for (uint32_t i = 0; i < N; ++i) {
                    double mi = M_node[i];
                    sk += mi * (za[i*3+0]*qb[i*3+0] + za[i*3+1]*qb[i*3+1] + za[i*3+2]*qb[i*3+2]);
                    sm += mi * (za[i*3+0]*zb[i*3+0] + za[i*3+1]*zb[i*3+1] + za[i*3+2]*zb[i*3+2]);
                }
                Kr[a*nvec + b] = Kr[b*nvec + a] = sk;
                Mr[a*nvec + b] = Mr[b*nvec + a] = sm;
            }
        }

        /* Solve generalized eigenproblem on Z subspace via Jacobi after M-orthonormalizing Z */
        for (int v = 0; v < nvec; ++v) {
            double *zv = &Z[(size_t)v * ndof];
            for (int u = 0; u < v; ++u) {
                double *zu = &Z[(size_t)u * ndof];
                double dot = 0.0;
                for (uint32_t i = 0; i < N; ++i) {
                    double mi = M_node[i];
                    dot += mi * (zu[i*3+0]*zv[i*3+0] + zu[i*3+1]*zv[i*3+1] + zu[i*3+2]*zv[i*3+2]);
                }
                for (size_t k = 0; k < ndof; ++k) zv[k] -= dot * zu[k];
            }
            double n2 = 0.0;
            for (uint32_t i = 0; i < N; ++i) {
                double mi = M_node[i];
                n2 += mi * (zv[i*3+0]*zv[i*3+0] + zv[i*3+1]*zv[i*3+1] + zv[i*3+2]*zv[i*3+2]);
            }
            double invn = (n2 > 1e-30) ? (1.0 / sqrt(n2)) : 0.0;
            for (size_t k = 0; k < ndof; ++k) zv[k] *= invn;
        }

        /* Projected stiffness K_tilde = Z^T K Z in M-orthonormal basis */
        double Kt[36] = {0};
        for (int b = 0; b < nvec; ++b) {
            rw_tet10_bsr_spmv(&K, &Z[(size_t)b * ndof], rhs);
            for (int a = 0; a <= b; ++a) {
                const double *za = &Z[(size_t)a * ndof];
                double s = 0.0;
                for (uint32_t i = 0; i < N; ++i) {
                    uint8_t fm = fix_mask ? fix_mask[i] : 0;
                    if (!(fm & RW_TET10_FIX_X)) s += za[i*3+0] * rhs[i*3+0];
                    if (!(fm & RW_TET10_FIX_Y)) s += za[i*3+1] * rhs[i*3+1];
                    if (!(fm & RW_TET10_FIX_Z)) s += za[i*3+2] * rhs[i*3+2];
                }
                Kt[a*nvec + b] = Kt[b*nvec + a] = s;
            }
        }
        (void)Kr; (void)Mr;

        /* Jacobi eigendecomposition of symmetric 6x6 Kt */
        double V[36] = {0};
        for (int a = 0; a < nvec; ++a) V[a*nvec + a] = 1.0;
        for (int ji = 0; ji < 80; ++ji) {
            int ip = 0, iq = 1;
            double mx = 0.0;
            for (int a = 0; a < nvec; ++a) {
                for (int b = a + 1; b < nvec; ++b) {
                    if (fabs(Kt[a*nvec + b]) > mx) { mx = fabs(Kt[a*nvec + b]); ip = a; iq = b; }
                }
            }
            if (mx < 1e-12) break;
            double app = Kt[ip*nvec + ip], aqq = Kt[iq*nvec + iq], apq = Kt[ip*nvec + iq];
            double tau = (aqq - app) / (2.0 * apq);
            double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                    : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
            double c = 1.0 / sqrt(1.0 + t * t), s = t * c;
            Kt[ip*nvec + ip] = app - t * apq;
            Kt[iq*nvec + iq] = aqq + t * apq;
            Kt[ip*nvec + iq] = Kt[iq*nvec + ip] = 0.0;
            for (int r = 0; r < nvec; ++r) {
                if (r != ip && r != iq) {
                    double arp = Kt[r*nvec + ip], arq = Kt[r*nvec + iq];
                    Kt[r*nvec + ip] = Kt[ip*nvec + r] = c * arp - s * arq;
                    Kt[r*nvec + iq] = Kt[iq*nvec + r] = s * arp + c * arq;
                }
                double vrp = V[r*nvec + ip], vrq = V[r*nvec + iq];
                V[r*nvec + ip] = c * vrp - s * vrq;
                V[r*nvec + iq] = s * vrp + c * vrq;
            }
        }

        /* Sort eigenvalues ascending and rotate subspace Q = Z * V */
        int ord[6] = {0, 1, 2, 3, 4, 5};
        for (int a = 0; a < nvec; ++a) {
            for (int b = a + 1; b < nvec; ++b) {
                if (Kt[ord[b]*nvec + ord[b]] < Kt[ord[a]*nvec + ord[a]]) {
                    int tmp = ord[a]; ord[a] = ord[b]; ord[b] = tmp;
                }
            }
        }
        for (int a = 0; a < nvec; ++a) {
            double *qa = &Q[(size_t)a * ndof];
            memset(qa, 0, ndof * sizeof(double));
            int col = ord[a];
            for (int b = 0; b < nvec; ++b) {
                double vb = V[b*nvec + col];
                const double *zb = &Z[(size_t)b * ndof];
                for (size_t k = 0; k < ndof; ++k) qa[k] += vb * zb[k];
            }
        }

        double max_rel = 0.0;
        for (int m3 = 0; m3 < 3; ++m3) {
            lam_curr[m3] = Kt[ord[m3]*nvec + ord[m3]];
            if (iter > 1 && lam_curr[m3] > 0.0) {
                double rel = fabs(lam_curr[m3] - lam_prev[m3]) / (lam_curr[m3] + 1e-18);
                if (rel > max_rel) max_rel = rel;
            }
            lam_prev[m3] = lam_curr[m3];
        }
        if (iter > 2 && max_rel < 1e-5) {
            res->converged = 1;
            break;
        }
    }

    res->subspace_iters = iter;
    for (int m3 = 0; m3 < 3; ++m3) {
        double w2 = (lam_curr[m3] > 0.0) ? lam_curr[m3] : 0.0;
        res->eig_omega2[m3] = w2;
        res->freq_hz[m3] = sqrt(w2) / (2.0 * RW_TET10_PI);
    }

    free(M_node);
    free(Q);
    free(Z);
    free(rhs);
    rw_tet10_bsr_free(&K);
    return 1;
}

/*
 * Incremental penalty contact solver for barbed snap-fit cantilever (P10-B).
 * Simulates rigid lip pressing on the barb apex (max Z face near tip) down by
 * `target_defl_m` over `n_steps` increments with unilateral normal penalty +
 * Coulomb friction `friction_mu`.
 */
static inline int rw_tet10_solve_snap_contact(const RwTet10Mesh *m,
                                              const RwTet10Material *mat,
                                              const uint8_t *fix_mask,
                                              double target_defl_m,
                                              double insert_angle_deg,
                                              double retain_angle_deg,
                                              double friction_mu,
                                              int n_steps,
                                              RwTet10SnapRes *snap_res,
                                              RwTet10StaticRes *last_static) {
    memset(snap_res, 0, sizeof(*snap_res));
    if (last_static) memset(last_static, 0, sizeof(*last_static));
    if (!m || m->elem_cnt == 0 || m->node_cnt == 0) return 0;
    if (n_steps < 5) n_steps = 5;
    if (n_steps > 16) n_steps = 16;

    snap_res->n_steps = n_steps;
    snap_res->friction_mu = friction_mu;
    snap_res->insert_angle_deg = insert_angle_deg;
    snap_res->retain_angle_deg = retain_angle_deg;

    /* Find barb apex Z coordinate (highest Z in the tip region) */
    double xmax = -DBL_MAX, zmax = -DBL_MAX;
    for (uint32_t i = 0; i < m->node_cnt; ++i) {
        if (m->nodes[i].x > xmax) xmax = m->nodes[i].x;
        if (m->nodes[i].z > zmax) zmax = m->nodes[i].z;
    }

    uint32_t *contact_nodes = (uint32_t *)malloc((size_t)m->node_cnt * sizeof(uint32_t));
    uint32_t n_contact = 0;
    if (!contact_nodes) return 0;
    for (uint32_t i = 0; i < m->node_cnt; ++i) {
        if (m->nodes[i].x >= xmax - 0.15 * xmax && m->nodes[i].z >= zmax - 0.25 * target_defl_m) {
            contact_nodes[n_contact++] = i;
        }
    }
    if (n_contact == 0) {
        /* Fallback to top-Z node closest to tip */
        uint32_t best = 0;
        double bz = -DBL_MAX;
        for (uint32_t i = 0; i < m->node_cnt; ++i) {
            if (m->nodes[i].z > bz) { bz = m->nodes[i].z; best = i; }
        }
        contact_nodes[n_contact++] = best;
    }

    RwTet10Bsr Kbase, Kpen;
    if (!rw_tet10_bsr_build_pattern(m, &Kbase) || !rw_tet10_bsr_build_pattern(m, &Kpen)) {
        free(contact_nodes);
        rw_tet10_bsr_free(&Kbase);
        return 0;
    }
    rw_tet10_assemble_K(m, mat, &Kbase, NULL);

    /* Penalty stiffness scaled cleanly to material modulus and mesh size */
    double kp = (mat->E1_gpa * 1e9) * 5.0 * 1e-2 / (double)n_contact;

    size_t ndof = (size_t)m->node_cnt * 3;
    double *u = (double *)calloc(ndof, sizeof(double));
    double *rhs = (double *)calloc(ndof, sizeof(double));
    if (!u || !rhs) {
        free(u); free(rhs); free(contact_nodes);
        rw_tet10_bsr_free(&Kbase); rw_tet10_bsr_free(&Kpen);
        return 0;
    }

    double th_in = insert_angle_deg * (RW_TET10_PI / 180.0);
    double th_ret = retain_angle_deg * (RW_TET10_PI / 180.0);
    double denom_in = cos(th_in) - friction_mu * sin(th_in);
    double denom_ret = cos(th_ret) - friction_mu * sin(th_ret);
    double fac_in = (denom_in > 0.05) ? ((sin(th_in) + friction_mu * cos(th_in)) / denom_in) : 2.5;
    double fac_ret = (denom_ret > 0.05) ? ((sin(th_ret) + friction_mu * cos(th_ret)) / denom_ret) : 3.5;

    double Fz_peak = 0.0, Fi_peak = 0.0;
    int total_iters = 0;

    for (int step = 1; step <= n_steps; ++step) {
        double delta = target_defl_m * ((double)step / (double)n_steps);
        double z_indenter = zmax - delta;

        /* Active-set penalty iteration (augmented unilateral contact) */
        double Fz = 0.0;
        for (int c_iter = 0; c_iter < 6; ++c_iter) {
            memcpy(Kpen.vals, Kbase.vals, (size_t)Kbase.nnz_blocks * 9 * sizeof(double));
            memset(rhs, 0, ndof * sizeof(double));

            int active_cnt = 0;
            Fz = 0.0;
            for (uint32_t c = 0; c < n_contact; ++c) {
                uint32_t nid = contact_nodes[c];
                double z_cur = m->nodes[nid].z + u[nid*3 + 2];
                double pen = z_cur - z_indenter;
                if (pen > 0.0 || c_iter == 0) {
                    active_cnt++;
                    /* Penalty: kp * (u_z - (z_indenter - z0)) = 0 */
                    uint32_t dp = Kpen.diag_pos[nid];
                    Kpen.vals[(size_t)dp * 9 + 8] += kp;
                    rhs[nid*3 + 2] += kp * (z_indenter - m->nodes[nid].z);
                    /* Tangential friction drag opposing insertion along -X */
                    double fn = kp * (z_cur - z_indenter);
                    if (fn < 0.0) fn = 0.0;
                    rhs[nid*3 + 0] -= friction_mu * fn;
                    Fz += fn;
                }
            }
            if (active_cnt == 0) break;

            int it = 0; double rr = 0.0;
            rw_tet10_pcg_solve(&Kpen, fix_mask, rhs, u, 1e-7, 2500, &it, &rr);
            total_iters += it;
        }

        /* Compute exact total contact normal reaction from final active set */
        Fz = 0.0;
        for (uint32_t c = 0; c < n_contact; ++c) {
            uint32_t nid = contact_nodes[c];
            double pen = (m->nodes[nid].z + u[nid*3 + 2]) - z_indenter;
            if (pen > 0.0) Fz += kp * pen;
        }
        double Fi = Fz * fac_in;
        snap_res->disp_curve_mm[step - 1] = delta * 1000.0;
        snap_res->force_normal_curve_n[step - 1] = Fz;
        snap_res->force_insert_curve_n[step - 1] = Fi;
        if (Fz > Fz_peak) Fz_peak = Fz;
        if (Fi > Fi_peak) Fi_peak = Fi;
    }

    snap_res->F_insert_n = Fi_peak;
    snap_res->F_retain_n = Fz_peak * fac_ret;
    snap_res->total_pcg_iters = total_iters;
    snap_res->converged = 1;

    RwTet10StaticRes sres;
    memset(&sres, 0, sizeof(sres));
    sres.u = u;
    sres.converged = 1;
    sres.pcg_iters = total_iters;
    rw_tet10_postprocess(m, mat, 0.0, NULL, &sres);

    double max_eps = 0.0;
    for (uint32_t e = 0; e < sres.elem_cnt; ++e) {
        if (sres.elem_eps_max[e] > max_eps) max_eps = sres.elem_eps_max[e];
    }
    snap_res->max_strain_pct = max_eps * 100.0;
    snap_res->vm_p99_mpa = sres.vm_p99_mpa;
    snap_res->vm_max_mpa = sres.vm_max_mpa;
    snap_res->fos_p99 = sres.fos_p99;

    if (last_static) {
        *last_static = sres;
    } else {
        rw_tet10_static_res_free(&sres);
    }

    free(rhs);
    free(contact_nodes);
    rw_tet10_bsr_free(&Kbase);
    rw_tet10_bsr_free(&Kpen);
    return 1;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_CAE_TET10_H */
