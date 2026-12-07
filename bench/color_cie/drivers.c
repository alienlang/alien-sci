/* Standalone C trial driver. Kernels are emitted above this driver. */
enum { PAIRS = 500000, CAM = 200000, CCT = 50000, LANES = 3700000 };

static void *allocate(size_t n, size_t width) {
    void *p = malloc(n * width);
    if (!p) abort();
    return p;
}

static uint64_t now_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (uint64_t)t.tv_sec * 1000000000u + (uint64_t)t.tv_nsec;
}

static uint32_t lane_hash(uint32_t h, double x, double scale) {
    if (!isfinite(x) || fabs(x) * scale >= 2147483647.0) abort();
    uint32_t q = (uint32_t)(fabs(x) * scale + 0.5);
    return (h ^ (x < 0.0 ? 0u - q : q)) * 16777619u;
}

static T3 *lab_batch(const double *rgb) {
    T3 *out = allocate(PAIRS, sizeof *out);
    for (size_t i = 0; i < PAIRS; i++) {
        size_t j = i * 3;
        out[i] = rgb_lab(rgb[j], rgb[j + 1], rgb[j + 2]);
    }
    return out;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    double *a = allocate(LANES, sizeof *a);
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(a, sizeof *a, LANES, f) != LANES || fgetc(f) != EOF || fclose(f)) abort();
    const double *b = a + PAIRS * 3, *xyz = b + PAIRS * 3, *uv = xyz + CAM * 3;
    uint64_t t0 = now_ns();
    T3 *p = lab_batch(a), *q = lab_batch(b);
    double *d = allocate(PAIRS, sizeof *d);
    for (size_t i = 0; i < PAIRS; i++) d[i] = de(p[i], q[i]);
    uint64_t t1 = now_ns();
    T8 ctx = context();
    T3 *app = allocate(CAM, sizeof *app), *back = allocate(CAM, sizeof *back);
    for (size_t i = 0; i < CAM; i++) {
        size_t j = i * 3;
        app[i] = xyz_ucs(xyz[j], xyz[j+1], xyz[j+2], ctx);
    }
    for (size_t i = 0; i < CAM; i++) back[i] = ucs_xyz(app[i], ctx);
    uint64_t t2 = now_ns();
    T2 *k = allocate(CCT, sizeof *k);
    for (size_t i = 0; i < CCT; i++) k[i] = cct(uv[2*i], uv[2*i+1]);
    uint64_t t3 = now_ns();
    uint32_t h1 = 2166136261u, h2 = h1, h3 = h1, h4 = h1;
    for (size_t i = 0; i < PAIRS; i++) h1 = lane_hash(h1, d[i], 16384.0);
    for (size_t i = 0; i < CAM; i++) for (size_t j = 0; j < 3; j++) {
        h2 = lane_hash(h2, app[i].v[j], 4096.0);
        h3 = lane_hash(h3, back[i].v[j], 1048576.0);
    }
    for (size_t i = 0; i < CCT; i++) {
        if (k[i].v[0] < 1000.0 || k[i].v[0] > 40000.0) abort();
        h4 = lane_hash(lane_hash(h4, k[i].v[0], 128.0), k[i].v[1], 1048576.0);
    }
    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n",
           t1-t0, t2-t1, t3-t2, h1, h2, h3, h4);
    free(k); free(back); free(app); free(d); free(q); free(p); free(a);
    return 0;
}
