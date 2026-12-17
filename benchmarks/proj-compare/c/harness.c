// PROJ 9.x core timing: proj_trans_array over the same points as the Rust harness.
#include <proj.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>
#define KEEP 50000
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec * 1e9 + t.tv_nsec; }

static void run(PJ_CONTEXT* ctx, const char* task, const char* method, PJ* P, double create_us, const double* in, size_t n, const char* outdir, int* first) {
    PJ_COORD* w = malloc(n * sizeof(PJ_COORD)); PJ_COORD* fw = malloc(n * sizeof(PJ_COORD));
    for (size_t i = 0; i < n; i++) { w[i].v[0] = in[2*i]; w[i].v[1] = in[2*i+1]; w[i].v[2] = 0; w[i].v[3] = HUGE_VAL; }
    PJ_COORD* orig = malloc(n * sizeof(PJ_COORD)); memcpy(orig, w, n * sizeof(PJ_COORD));
    proj_trans_array(P, PJ_FWD, n, w); memcpy(fw, w, n * sizeof(PJ_COORD));
    char path[512]; snprintf(path, sizeof path, "%s/proj_%s_%s.f64", outdir, method, task);
    FILE* o = fopen(path, "wb"); for (size_t i = 0; i < KEEP; i++) { fwrite(&fw[i].v[0], 8, 1, o); fwrite(&fw[i].v[1], 8, 1, o); } fclose(o);
    PJ_COORD* bk = malloc(n * sizeof(PJ_COORD)); memcpy(bk, fw, n * sizeof(PJ_COORD));
    proj_trans_array(P, PJ_INV, n, bk);
    double rt = 0; for (size_t i = 0; i < n; i++) { double lat = in[2*i+1];
        double e = hypot((bk[i].v[0] - in[2*i]) * 111320.0 * fmax(cos(lat * M_PI / 180), 0.01), (bk[i].v[1] - lat) * 110574.0); if (isfinite(e) && e > rt) rt = e; }
    double bf = 1e30, bi = 1e30;
    for (int r = 0; r < 7; r++) { memcpy(w, orig, n * sizeof(PJ_COORD)); double t0 = now(); proj_trans_array(P, PJ_FWD, n, w); double d = (now() - t0) / n; if (d < bf) bf = d; }
    for (int r = 0; r < 7; r++) { memcpy(bk, fw, n * sizeof(PJ_COORD)); double t0 = now(); proj_trans_array(P, PJ_INV, n, bk); double d = (now() - t0) / n; if (d < bi) bi = d; }
    printf("%s  {\"task\": \"%s\", \"method\": \"%s\", \"create_us\": %.1f, \"fwd_ns_per_pt\": %.1f, \"inv_ns_per_pt\": %.1f, \"roundtrip_max_m\": %.3e}", *first ? "" : ",\n", task, method, create_us, bf, bi, rt);
    *first = 0; fflush(stdout); free(w); free(fw); free(bk); free(orig);
}
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); const char* outdir = argv[2];
    FILE* tf = fopen(argv[3], "r"); char name[64]; int se, de;
    uint32_t nt; fread(&nt, 4, 1, f);
    PJ_CONTEXT* ctx = proj_context_create();
    printf("[\n"); int first = 1;
    for (uint32_t ti = 0; ti < nt; ti++) {
        uint32_t s, d, n; fread(&s, 4, 1, f); fread(&d, 4, 1, f); fread(&n, 4, 1, f);
        double* in = malloc((size_t)n * 16); fread(in, 16, n, f);
        fscanf(tf, "%63s %d %d", name, &se, &de);
        char a[32], b[32]; snprintf(a, sizeof a, "EPSG:%u", s); snprintf(b, sizeof b, "EPSG:%u", d);
        // creation latency (first call includes proj.db open; report best of 5 after that)
        double first_us = 0, best = 1e30; PJ* P = NULL;
        for (int r = 0; r < 6; r++) {
            double t0 = now(); PJ* x = proj_create_crs_to_crs(ctx, a, b, NULL); PJ* y = proj_normalize_for_visualization(ctx, x); double us = (now() - t0) / 1e3;
            proj_destroy(x); if (r == 0) first_us = us; else if (us < best) best = us; if (P) proj_destroy(P); P = y;
        }
        (void)first_us;
        run(ctx, name, "PROJ", P, best, in, n, outdir, &first);
        proj_destroy(P);
        if (!strncmp(name, "utm10", 5)) {
            const char* variants[][2] = {
                {"PROJ_approx", "+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=utm +zone=10 +ellps=WGS84 +approx"},
                {"PROJ_etmerc", "+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=etmerc +lon_0=-123 +k=0.9996 +x_0=500000 +y_0=0 +ellps=WGS84"},
                {"PROJ_pipeline", "+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad +step +proj=utm +zone=10 +ellps=WGS84"},
            };
            for (int v = 0; v < 3; v++) {
                double bt = 1e30; PJ* Q = NULL;
                for (int r = 0; r < 6; r++) { double t0 = now(); PJ* q = proj_create(ctx, variants[v][1]); double us = (now() - t0) / 1e3; if (r && us < bt) bt = us; if (Q) proj_destroy(Q); Q = q; }
                run(ctx, name, variants[v][0], Q, bt, in, n, outdir, &first);
                proj_destroy(Q);
            }
        }
        free(in);
    }
    printf("\n]\n");
}
