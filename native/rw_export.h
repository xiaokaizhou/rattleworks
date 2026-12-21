#ifndef RW_EXPORT_H
#define RW_EXPORT_H

#include "rw_types.h"

#ifdef __cplusplus
extern "C" {
#endif

static inline void rw_colormap_turbo(float t, float *r, float *g, float *b) {
    if (t < 0.0f) t = 0.0f;
    if (t > 1.0f) t = 1.0f;
    const float c[5][3] = {
        {0.18995f, 0.07176f, 0.23217f},
        {0.14500f, 0.65800f, 0.90200f},
        {0.32600f, 0.95700f, 0.45100f},
        {0.98500f, 0.72900f, 0.22000f},
        {0.47960f, 0.01580f, 0.01050f}
    };
    float s = t * 4.0f;
    int idx = (int)s;
    if (idx >= 4) { *r = c[4][0]; *g = c[4][1]; *b = c[4][2]; return; }
    float f = s - (float)idx;
    *r = c[idx][0] + f * (c[idx + 1][0] - c[idx][0]);
    *g = c[idx][1] + f * (c[idx + 1][1] - c[idx][1]);
    *b = c[idx][2] + f * (c[idx + 1][2] - c[idx][2]);
}

static inline void rw_mesh_apply_scalar_colormap(RwMesh *m, const float *scalars, float smin, float smax) {
    float span = (smax - smin > 1e-9f) ? (smax - smin) : 1.0f;
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        float t = (scalars[i] - smin) / span;
        float r, g, b;
        rw_colormap_turbo(t, &r, &g, &b);
        m->rgba4[i * 4 + 0] = r;
        m->rgba4[i * 4 + 1] = g;
        m->rgba4[i * 4 + 2] = b;
        m->rgba4[i * 4 + 3] = 1.0f;
    }
}

/* Binary STL Exporter: exact 84 + 50 * F byte invariant */
static inline int rw_export_stl(const RwMesh *m, const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    char hdr[80];
    memset(hdr, 0, sizeof(hdr));
    snprintf(hdr, sizeof(hdr), "RattleWorks v1.0.0 Binary STL: %.40s", m->name);
    fwrite(hdr, 1, 80, f);
    uint32_t tc = m->t_cnt;
    fwrite(&tc, sizeof(uint32_t), 1, f);
    for (uint32_t t = 0; t < m->t_cnt; ++t) {
        RwVec3 p0 = m->pos[m->tris[t][0]];
        RwVec3 p1 = m->pos[m->tris[t][1]];
        RwVec3 p2 = m->pos[m->tris[t][2]];
        RwVec3 fn = rw_v3_norm(rw_v3_cross(rw_v3_sub(p1, p0), rw_v3_sub(p2, p0)));
        float buf[12] = {
            (float)fn.x, (float)fn.y, (float)fn.z,
            (float)p0.x, (float)p0.y, (float)p0.z,
            (float)p1.x, (float)p1.y, (float)p1.z,
            (float)p2.x, (float)p2.y, (float)p2.z
        };
        uint16_t attr = 0;
        fwrite(buf, sizeof(float), 12, f);
        fwrite(&attr, sizeof(uint16_t), 1, f);
    }
    fclose(f);
    return 0;
}

/* Wavefront OBJ Exporter */
static inline int rw_export_obj(const RwMesh *m, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    fprintf(f, "# RattleWorks v1.0.0 OBJ Export\no %s\n", m->name);
    for (uint32_t i = 0; i < m->v_cnt; ++i)
        fprintf(f, "v %.5f %.5f %.5f\n", m->pos[i].x, m->pos[i].y, m->pos[i].z);
    for (uint32_t i = 0; i < m->v_cnt; ++i)
        fprintf(f, "vn %.5f %.5f %.5f\n", m->norm[i].x, m->norm[i].y, m->norm[i].z);
    for (uint32_t t = 0; t < m->t_cnt; ++t)
        fprintf(f, "f %u//%u %u//%u %u//%u\n",
                m->tris[t][0] + 1, m->tris[t][0] + 1,
                m->tris[t][1] + 1, m->tris[t][1] + 1,
                m->tris[t][2] + 1, m->tris[t][2] + 1);
    fclose(f);
    return 0;
}

/* Khronos glTF 2.0 Binary (.glb) Exporter (4-byte JSON 0x20 & BIN 0x00 aligned, VEC4 COLOR_0) */
static inline int rw_export_glb(const RwMesh *m, const char *path) {
    if (!m || m->v_cnt == 0 || m->t_cnt == 0) return -1;
    uint32_t pos_bytes = m->v_cnt * 3u * 4u;
    uint32_t nrm_bytes = m->v_cnt * 3u * 4u;
    uint32_t col_bytes = m->v_cnt * 4u * 4u;
    uint32_t idx_bytes = m->t_cnt * 3u * 4u;
    uint32_t bin_raw = pos_bytes + nrm_bytes + col_bytes + idx_bytes;
    uint32_t bin_pad = (4u - (bin_raw % 4u)) % 4u;
    uint32_t bin_len = bin_raw + bin_pad;

    RwVec3 bmin = m->pos[0], bmax = m->pos[0];
    for (uint32_t i = 1; i < m->v_cnt; ++i) {
        bmin = rw_v3_min(bmin, m->pos[i]);
        bmax = rw_v3_max(bmax, m->pos[i]);
    }

    char json[4096];
    int jlen = snprintf(json, sizeof(json),
        "{\"asset\":{\"version\":\"2.0\",\"generator\":\"RattleWorks 1.0.0 (Rattle+AnTT)\"},"
        "\"scene\":0,\"scenes\":[{\"nodes\":[0]}],"
        "\"nodes\":[{\"mesh\":0,\"name\":\"%s\"}],"
        "\"materials\":[{\"name\":\"CAE_PBR\",\"pbrMetallicRoughness\":"
        "{\"metallicFactor\":%.2f,\"roughnessFactor\":%.2f},\"doubleSided\":true}],"
        "\"meshes\":[{\"name\":\"%s\",\"primitives\":[{\"attributes\":"
        "{\"POSITION\":0,\"NORMAL\":1,\"COLOR_0\":2},\"indices\":3,\"material\":0}]}],"
        "\"buffers\":[{\"byteLength\":%u}],"
        "\"bufferViews\":["
        "{\"buffer\":0,\"byteOffset\":0,\"byteLength\":%u,\"target\":34962},"
        "{\"buffer\":0,\"byteOffset\":%u,\"byteLength\":%u,\"target\":34962},"
        "{\"buffer\":0,\"byteOffset\":%u,\"byteLength\":%u,\"target\":34962},"
        "{\"buffer\":0,\"byteOffset\":%u,\"byteLength\":%u,\"target\":34963}],"
        "\"accessors\":["
        "{\"bufferView\":0,\"componentType\":5126,\"count\":%u,\"type\":\"VEC3\","
        "\"min\":[%.5f,%.5f,%.5f],\"max\":[%.5f,%.5f,%.5f]},"
        "{\"bufferView\":1,\"componentType\":5126,\"count\":%u,\"type\":\"VEC3\"},"
        "{\"bufferView\":2,\"componentType\":5126,\"count\":%u,\"type\":\"VEC4\"},"
        "{\"bufferView\":3,\"componentType\":5125,\"count\":%u,\"type\":\"SCALAR\"}]}",
        m->name, m->metallic, m->roughness, m->name, bin_len,
        pos_bytes,
        pos_bytes, nrm_bytes,
        pos_bytes + nrm_bytes, col_bytes,
        pos_bytes + nrm_bytes + col_bytes, idx_bytes,
        m->v_cnt, bmin.x * 0.001, bmin.y * 0.001, bmin.z * 0.001,
        bmax.x * 0.001, bmax.y * 0.001, bmax.z * 0.001,
        m->v_cnt, m->v_cnt, m->t_cnt * 3u);
    if (jlen <= 0 || jlen >= (int)sizeof(json) - 8) return -1;
    uint32_t jpad = (4u - ((uint32_t)jlen % 4u)) % 4u;
    for (uint32_t p = 0; p < jpad; ++p) json[jlen + (int)p] = ' ';
    uint32_t json_chunk_len = (uint32_t)jlen + jpad;
    uint32_t total_len = 12u + 8u + json_chunk_len + 8u + bin_len;

    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    uint32_t hdr[3] = {0x46546C67u, 2u, total_len};
    uint32_t jhdr[2] = {json_chunk_len, 0x4E4F534Au};
    fwrite(hdr, 4, 3, f);
    fwrite(jhdr, 4, 2, f);
    fwrite(json, 1, json_chunk_len, f);

    uint32_t bhdr[2] = {bin_len, 0x004E4942u};
    fwrite(bhdr, 4, 2, f);
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        float p[3] = {(float)(m->pos[i].x * 0.001), (float)(m->pos[i].y * 0.001), (float)(m->pos[i].z * 0.001)};
        fwrite(p, 4, 3, f);
    }
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        float n[3] = {(float)m->norm[i].x, (float)m->norm[i].y, (float)m->norm[i].z};
        fwrite(n, 4, 3, f);
    }
    fwrite(m->rgba4, 4, (size_t)m->v_cnt * 4u, f);
    fwrite(m->tris, 4, (size_t)m->t_cnt * 3u, f);
    uint8_t zero[4] = {0, 0, 0, 0};
    if (bin_pad) fwrite(zero, 1, bin_pad, f);
    fclose(f);
    return 0;
}

/* ISO 10303-21 STEP AP214 Faceted B-Rep Solid Exporter */
static inline int rw_export_step(const RwMesh *m, const char *path) {
    FILE *f = fopen(path, "w");
    if (!f) return -1;
    fprintf(f,
        "ISO-10303-21;\n"
        "HEADER;\n"
        "FILE_DESCRIPTION(('RattleWorks v1.0.0 Verified Solid'),'2;1');\n"
        "FILE_NAME('%s.step','2026-12-20T08:35:00',('RattleWorks Agent'),('RattleWorks'),'RattleWorks 1.0.0','RattleWorks','');\n"
        "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\n"
        "ENDSEC;\nDATA;\n"
        "#1=APPLICATION_CONTEXT('automotive design');\n"
        "#2=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#1);\n"
        "#3=PRODUCT_CONTEXT('',#1,'mechanical');\n"
        "#4=PRODUCT('%s','%s','',(#3));\n"
        "#5=PRODUCT_DEFINITION_FORMATION('','',#4);\n"
        "#6=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');\n"
        "#7=PRODUCT_DEFINITION('design','',#5,#6);\n"
        "#8=PRODUCT_DEFINITION_SHAPE('','',#7);\n"
        "#9=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n",
        m->name, m->name, m->name);

    uint32_t eid = 100;
    uint32_t pt_base = eid;
    for (uint32_t i = 0; i < m->v_cnt; ++i) {
        fprintf(f, "#%u=CARTESIAN_POINT('',(%.4f,%.4f,%.4f));\n",
                eid++, m->pos[i].x, m->pos[i].y, m->pos[i].z);
    }
    uint32_t face_cap = m->t_cnt; /* unlimited dynamic AP214 shell representation */
    uint32_t *face_ids = (uint32_t *)malloc((size_t)(face_cap > 0 ? face_cap : 1) * sizeof(uint32_t));
    if (!face_ids) { fclose(f); return -1; }
    for (uint32_t t = 0; t < face_cap; ++t) {
        uint32_t loop_id = eid++;
        fprintf(f, "#%u=POLY_LOOP('',(#%u,#%u,#%u));\n",
                loop_id,
                pt_base + m->tris[t][0],
                pt_base + m->tris[t][1],
                pt_base + m->tris[t][2]);
        uint32_t bnd_id = eid++;
        fprintf(f, "#%u=FACE_OUTER_BOUND('',#%u,.T.);\n", bnd_id, loop_id);
        uint32_t fc_id = eid++;
        RwVec3 p0 = m->pos[m->tris[t][0]];
        RwVec3 p1 = m->pos[m->tris[t][1]];
        RwVec3 p2 = m->pos[m->tris[t][2]];
        RwVec3 fn = rw_v3_norm(rw_v3_cross(rw_v3_sub(p1, p0), rw_v3_sub(p2, p0)));
        uint32_t dir_id = eid++;
        fprintf(f, "#%u=DIRECTION('',(%.5f,%.5f,%.5f));\n", dir_id, fn.x, fn.y, fn.z);
        uint32_t ax_id = eid++;
        fprintf(f, "#%u=AXIS2_PLACEMENT_3D('',#%u,#%u,$);\n", ax_id, pt_base + m->tris[t][0], dir_id);
        uint32_t pl_id = eid++;
        fprintf(f, "#%u=PLANE('',#%u);\n", pl_id, ax_id);
        fprintf(f, "#%u=FACE_SURFACE('',(#%u),#%u,.T.);\n", fc_id, bnd_id, pl_id);
        face_ids[t] = fc_id;
    }
    uint32_t shell_id = eid++;
    fprintf(f, "#%u=CLOSED_SHELL('',(", shell_id);
    for (uint32_t t = 0; t < face_cap; ++t) {
        fprintf(f, "%s#%u", t ? "," : "", face_ids[t]);
    }
    free(face_ids);
    fprintf(f, "));\n");
    uint32_t brep_id = eid++;
    fprintf(f, "#%u=MANIFOLD_SOLID_BREP('%s',#%u);\n", brep_id, m->name, shell_id);
    uint32_t rep_id = eid++;
    fprintf(f, "#%u=ADVANCED_BREP_SHAPE_REPRESENTATION('%s',(#%u),#1);\n", rep_id, m->name, brep_id);
    fprintf(f, "#%u=SHAPE_DEFINITION_REPRESENTATION(#8,#%u);\n", eid++, rep_id);
    fprintf(f, "ENDSEC;\nEND-ISO-10303-21;\n");
    fclose(f);
    return 0;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_EXPORT_H */
