#ifndef RW_SYNC_H
#define RW_SYNC_H

#include "rw_types.h"
#include <time.h>
#include <unistd.h>
#include <fcntl.h>
#include <errno.h>
#include <signal.h>
#include <sys/stat.h>
#include <sys/socket.h>
#include <netinet/in.h>
#include <arpa/inet.h>

#ifdef __cplusplus
extern "C" {
#endif

static inline const char *rw_sync_default_path(void) {
    const char *env = getenv("RW_SYNC_FILE");
    return (env && env[0]) ? env : ".rattleworks_live_state.json";
}

static inline uint64_t rw_sync_now_epoch_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    return (uint64_t)ts.tv_sec * 1000ULL + (uint64_t)(ts.tv_nsec / 1000000ULL);
}

static inline void rw_json_write_escaped(FILE *f, const char *s) {
    if (!s) return;
    for (const char *p = s; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '"') fputs("\\\"", f);
        else if (c == '\\') fputs("\\\\", f);
        else if (c == '\n') fputs("\\n", f);
        else if (c == '\r') fputs("\\r", f);
        else if (c == '\t') fputs("\\t", f);
        else if (c >= 0x20) fputc((int)c, f);
    }
}

/* Atomically writes the current Agent operation, topology, CAE metrics, and 3D WebGL2 mesh buffers */
static inline int rw_sync_publish_state(
    const char *sync_path,
    uint64_t seq,
    const char *tool_name,
    const char *summary,
    int showcase_idx,
    const char *dsl_code,
    const RwMesh *mesh,
    const float *vertex_scalars_norm,
    const char *unit,
    double fmin,
    double fmax,
    double fos,
    double cad_ms,
    double sim_ms
) {
    const char *target = (sync_path && sync_path[0]) ? sync_path : rw_sync_default_path();
    char tmp_path[512];
    snprintf(tmp_path, sizeof(tmp_path), "%s.tmp.%d", target, (int)getpid());
    FILE *f = fopen(tmp_path, "w");
    if (!f) return -1;

    RwTopologyReport rep;
    memset(&rep, 0, sizeof(rep));
    if (mesh && mesh->v_cnt > 0 && mesh->t_cnt > 0) {
        rep = rw_analyze_topology(mesh);
    }
    int manifold_ok = (rep.boundary_edges == 0 && rep.non_manifold_edges == 0 && (3u * rep.t_cnt == 2u * rep.e_cnt));

    fprintf(f, "{\"seq\":%llu,\"ts_ms\":%llu,\"tool\":\"",
            (unsigned long long)seq, (unsigned long long)rw_sync_now_epoch_ms());
    rw_json_write_escaped(f, tool_name ? tool_name : "rw_model");
    fprintf(f, "\",\"summary\":\"");
    rw_json_write_escaped(f, summary ? summary : "Agent live CAD/CAE update");
    fprintf(f, "\",\"showcase_idx\":%d,\"dsl\":\"", showcase_idx);
    rw_json_write_escaped(f, dsl_code ? dsl_code : "");
    fprintf(f, "\",\"topology\":{\"V\":%u,\"E\":%u,\"F\":%u,\"manifold\":%s,\"mass_g\":%.2f,\"volume_mm3\":%.2f},",
            rep.v_cnt, rep.e_cnt, rep.t_cnt, manifold_ok ? "true" : "false", rep.mass_g, rep.volume_mm3);
    fprintf(f, "\"cae\":{\"unit\":\"");
    rw_json_write_escaped(f, unit ? unit : "MPa");
    fprintf(f, "\",\"min\":%.4f,\"max\":%.4f,\"fos\":%.3f,\"cad_ms\":%.3f,\"sim_ms\":%.3f}",
            fmin, fmax, fos, cad_ms, sim_ms);

    if (mesh && mesh->v_cnt > 0 && mesh->v_cnt <= 3500 && mesh->t_cnt > 0) {
        double cx = 0.5 * (rep.bmin.x + rep.bmax.x);
        double cy = 0.5 * (rep.bmin.y + rep.bmax.y);
        double cz = 0.5 * (rep.bmin.z + rep.bmax.z);
        double sx = rep.bmax.x - rep.bmin.x;
        double sy = rep.bmax.y - rep.bmin.y;
        double sz = rep.bmax.z - rep.bmin.z;
        double max_dim = sx > sy ? (sx > sz ? sx : sz) : (sy > sz ? sy : sz);
        double inv_s = (max_dim > 1e-9) ? (1.75 / max_dim) : 1.0;

        fputs(",\"mesh\":{\"pos\":[", f);
        for (uint32_t i = 0; i < mesh->v_cnt; ++i) {
            double px = (mesh->pos[i].x - cx) * inv_s;
            double py = (mesh->pos[i].z - cz) * inv_s;
            double pz = -(mesh->pos[i].y - cy) * inv_s;
            fprintf(f, "%s%.4f,%.4f,%.4f", i ? "," : "", px, py, pz);
        }
        fputs("],\"norm\":[", f);
        for (uint32_t i = 0; i < mesh->v_cnt; ++i) {
            fprintf(f, "%s%.3f,%.3f,%.3f", i ? "," : "",
                    mesh->norm[i].x, mesh->norm[i].z, -mesh->norm[i].y);
        }
        fputs("],\"sca\":[", f);
        for (uint32_t i = 0; i < mesh->v_cnt; ++i) {
            float sc = vertex_scalars_norm ? vertex_scalars_norm[i]
                     : (0.25f + 0.65f * (float)((mesh->pos[i].z - rep.bmin.z) / (sz > 1e-6 ? sz : 1.0)));
            if (sc < 0.0f) sc = 0.0f;
            if (sc > 1.0f) sc = 1.0f;
            fprintf(f, "%s%.3f", i ? "," : "", sc);
        }
        fputs("],\"idx\":[", f);
        for (uint32_t t = 0; t < mesh->t_cnt; ++t) {
            fprintf(f, "%s%u,%u,%u", t ? "," : "",
                    mesh->tris[t][0], mesh->tris[t][1], mesh->tris[t][2]);
        }
        fputs("]}", f);
    }
    fputs("}\n", f);
    fclose(f);
    return rename(tmp_path, target);
}

static inline char *rw_read_entire_file(const char *path, size_t *out_len) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long sz = ftell(f);
    if (sz < 0) { fclose(f); return NULL; }
    rewind(f);
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf) { fclose(f); return NULL; }
    size_t rd = fread(buf, 1, (size_t)sz, f);
    buf[rd] = '\0';
    if (out_len) *out_len = rd;
    fclose(f);
    return buf;
}

static inline int rw_send_all(int fd, const char *buf, size_t len) {
    size_t off = 0;
    while (off < len) {
        ssize_t n = send(fd, buf + off, len - off, 0);
        if (n <= 0) return -1;
        off += (size_t)n;
    }
    return 0;
}

/* Zero-dependency POSIX C11 Live GUI & SSE Sync Server (`rattleworks serve 7860`) */
static inline int rw_serve_live_studio(int port, const char *studio_html_path, const char *sync_file_path) {
    signal(SIGPIPE, SIG_IGN);
    int srv = socket(AF_INET, SOCK_STREAM, 0);
    if (srv < 0) { perror("socket"); return 1; }
    int opt = 1;
    setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof(opt));

    struct sockaddr_in addr;
    memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = htons((uint16_t)port);

    if (bind(srv, (struct sockaddr *)&addr, sizeof(addr)) < 0) {
        perror("bind"); close(srv); return 1;
    }
    if (listen(srv, 32) < 0) {
        perror("listen"); close(srv); return 1;
    }
    fcntl(srv, F_SETFL, O_NONBLOCK);

    int sse_clients[16];
    for (int i = 0; i < 16; ++i) sse_clients[i] = -1;

    time_t last_mtime = 0;
    long last_nsec = 0;
    char *cached_state = NULL;
    size_t cached_len = 0;

    printf("[RattleWorks Live Sync] Studio GUI on 127.0.0.1:%d | SSE: /api/events | Sync File: %s\n",
           port, sync_file_path);
    fflush(stdout);

    for (;;) {
        struct sockaddr_in cli_addr;
        socklen_t cli_len = sizeof(cli_addr);
        int cfd = accept(srv, (struct sockaddr *)&cli_addr, &cli_len);
        if (cfd >= 0) {
            char req[2048];
            ssize_t rlen = recv(cfd, req, sizeof(req) - 1, 0);
            if (rlen > 0) {
                req[rlen] = '\0';
                if (strncmp(req, "GET /api/events", 15) == 0) {
                    const char *hdr =
                        "HTTP/1.1 200 OK\r\n"
                        "Content-Type: text/event-stream; charset=utf-8\r\n"
                        "Cache-Control: no-cache\r\n"
                        "Connection: keep-alive\r\n"
                        "Access-Control-Allow-Origin: *\r\n\r\n";
                    if (rw_send_all(cfd, hdr, strlen(hdr)) == 0) {
                        if (cached_state && cached_len > 0) {
                            rw_send_all(cfd, "event: sync\ndata: ", 18);
                            rw_send_all(cfd, cached_state, cached_len);
                            rw_send_all(cfd, "\n\n", 2);
                        }
                        int placed = 0;
                        for (int i = 0; i < 16; ++i) {
                            if (sse_clients[i] < 0) { sse_clients[i] = cfd; placed = 1; break; }
                        }
                        if (!placed) close(cfd);
                    } else {
                        close(cfd);
                    }
                } else if (strncmp(req, "GET /api/state", 14) == 0) {
                    size_t slen = 0;
                    char *sdata = rw_read_entire_file(sync_file_path, &slen);
                    const char *body = sdata ? sdata : "{\"seq\":0,\"tool\":\"idle\"}\n";
                    size_t blen = sdata ? slen : strlen(body);
                    char hdr[256];
                    int hlen = snprintf(hdr, sizeof(hdr),
                        "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\n"
                        "Cache-Control: no-store\r\nAccess-Control-Allow-Origin: *\r\n"
                        "Content-Length: %zu\r\n\r\n", blen);
                    rw_send_all(cfd, hdr, (size_t)hlen);
                    rw_send_all(cfd, body, blen);
                    free(sdata);
                    close(cfd);
                } else {
                    size_t h_sz = 0;
                    char *html = rw_read_entire_file(studio_html_path, &h_sz);
                    if (!html) {
                        const char *nf = "HTTP/1.1 404 Not Found\r\nContent-Length: 9\r\n\r\nNot Found";
                        rw_send_all(cfd, nf, strlen(nf));
                    } else {
                        char hdr[256];
                        int hlen = snprintf(hdr, sizeof(hdr),
                            "HTTP/1.1 200 OK\r\nContent-Type: text/html; charset=utf-8\r\n"
                            "Cache-Control: no-cache\r\nContent-Length: %zu\r\n\r\n", h_sz);
                        rw_send_all(cfd, hdr, (size_t)hlen);
                        rw_send_all(cfd, html, h_sz);
                        free(html);
                    }
                    close(cfd);
                }
            } else {
                close(cfd);
            }
        }

        struct stat st;
        if (stat(sync_file_path, &st) == 0) {
#if defined(__APPLE__)
            long cur_nsec = st.st_mtimespec.tv_nsec;
#else
            long cur_nsec = st.st_mtim.tv_nsec;
#endif
            if (st.st_mtime != last_mtime || cur_nsec != last_nsec) {
                last_mtime = st.st_mtime;
                last_nsec = cur_nsec;
                size_t nlen = 0;
                char *ndata = rw_read_entire_file(sync_file_path, &nlen);
                if (ndata && nlen > 0) {
                    while (nlen > 0 && (ndata[nlen - 1] == '\n' || ndata[nlen - 1] == '\r')) {
                        ndata[--nlen] = '\0';
                    }
                    free(cached_state);
                    cached_state = ndata;
                    cached_len = nlen;

                    for (int i = 0; i < 16; ++i) {
                        if (sse_clients[i] >= 0) {
                            if (rw_send_all(sse_clients[i], "event: sync\ndata: ", 18) < 0 ||
                                rw_send_all(sse_clients[i], cached_state, cached_len) < 0 ||
                                rw_send_all(sse_clients[i], "\n\n", 2) < 0) {
                                close(sse_clients[i]);
                                sse_clients[i] = -1;
                            }
                        }
                    }
                }
            }
        }
        struct timespec slp = {0, 12000000L};
        nanosleep(&slp, NULL);
    }
    free(cached_state);
    close(srv);
    return 0;
}

#ifdef __cplusplus
}
#endif

#endif /* RW_SYNC_H */
