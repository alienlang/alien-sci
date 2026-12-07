#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "geodesic.h"
#include "kernels.inc"

static double *load(const char *name, size_t lanes) {
    FILE *f = fopen(name, "rb");
    double *p = malloc(lanes * sizeof(*p));
    if (!f || !p || fread(p, sizeof(*p), lanes, f) != lanes || fgetc(f) != EOF) {
        fprintf(stderr, "invalid fixture %s\n", name);
        exit(2);
    }
    fclose(f);
    return p;
}

static double scan(const struct geod_geodesic *g, const double *p, size_t count, int mode) {
    double sum = 0;
    for (size_t i = 0; i < count; ++i) {
        if (mode == 0) {
            double s, a, b, m, k1, k2, area;
            geod_geninverse(g, p[0], p[1], p[2], p[3], &s, &a, &b, &m, &k1, &k2, &area);
            sum += s + 0.25*m + 0.125*(a+2.0*b) + 3.0*(k1+k2) + 1e-9*area;
            p += 4;
        } else if (mode == 1) {
            sum += utm_value(p[0], p[1]);
            p += 2;
        } else {
            sum += ecef_value(p[0], p[1], p[2]);
            p += 3;
        }
    }
    return sum;
}

static int64_t ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) exit(3);
    return (int64_t)t.tv_sec * INT64_C(1000000000) + t.tv_nsec;
}

static int64_t quantize(double x) { return (int64_t)(x/16.0); }

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    int mode = !strcmp(argv[1], "inverse") ? 0 : !strcmp(argv[1], "utm") ? 1 : !strcmp(argv[1], "ecef") ? 2 : -1;
    if (mode < 0) return 2;
    size_t n = mode == 0 ? 50000 : 250000;
    size_t stride = mode == 0 ? 4 : mode == 1 ? 2 : 3;
    double *points = load(argv[2], n*stride), *polygon = mode == 2 ? load(argv[3], 20000) : NULL;
    struct geod_geodesic w;
    geod_init(&w, 6378137.0, 1.0/298.257223563);
    double warm = scan(&w, points, 4096, mode) + scan(&w, points+4096*stride, 4096, mode);
    if (!isfinite(warm)) return 3;
    int64_t start = ns();
    double total = scan(&w, points, n, mode), area = 0, perimeter = 0;
    if (mode == 2) {
        struct geod_polygon p;
        geod_polygon_init(&p, 0);
        for (size_t i = 0; i < 20000; i += 2) geod_polygon_addpoint(&w, &p, polygon[i], polygon[i+1]);
        geod_polygon_compute(&w, &p, 0, 1, &area, &perimeter);
    }
    int64_t elapsed = ns() - start;
    free(points);
    free(polygon);
    if (!isfinite(total) || !isfinite(area) || !isfinite(perimeter)) return 3;
    printf("RESULT %" PRId64 " %" PRId64 " ", elapsed, quantize(total));
    if (mode == 2) printf("%" PRId64 ":%" PRId64 "\n", quantize(area*0.001), quantize(perimeter));
    else puts("-");
    return 0;
}
