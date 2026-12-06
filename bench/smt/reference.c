/* Six-language SMT workload reference. See README.md for shared case generation. */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <inttypes.h>

static int root(const int *p, int x) {
    while (p[x] != x) x = p[x];
    return x;
}
static bool merge(int *p, int x, int y) {
    x = root(p, x); y = root(p, y);
    if (x == y) return false;
    p[y] = x;
    return true;
}
static bool euf(int k) {
    int p[400], a[132], b[132];
    for (int i = 0; i < 400; ++i) p[i] = i;
    merge(p, 0, 1);
    for (int i = 0, prev = 0; i < 66; ++i) {
        int x = 4 + 6*i;
        merge(p, x, x+1); merge(p, x, x+2);
        if (!(k%2 && i == 65)) { merge(p, x+1, x+3); merge(p, x+2, x+3); }
        a[2*i] = x; a[2*i+1] = x+3;
        b[2*i] = prev; b[2*i+1] = prev+1;
        prev = x+4;
    }
    bool changed;
    do {
        changed = false;
        for (int i = 0; i < 132; ++i)
            for (int j = 0; j < i; ++j)
                if (root(p,a[i]) == root(p,a[j]) && root(p,b[i]) == root(p,b[j]))
                    changed |= merge(p, 8+6*(i/2)+i%2, 8+6*(j/2)+j%2);
    } while (changed);
    return root(p,398) != root(p,399);
}

struct edge { int u, v, w; };
static uint32_t step(uint32_t *s) { return *s = *s*UINT32_C(1664525) + UINT32_C(1013904223); }
static int pot(int i, int k) { return (19*i+k)%11-5; }
static bool lra(int k) {
    struct edge es[24];
    uint32_t s = (uint32_t)k+1;
    for (int i = 0; i < 24; ++i) {
        if (k%2 && i >= 22) {
            es[i] = i == 22 ? (struct edge){0,1,0} : (struct edge){1,0,-1};
        } else {
            int u = (int)((step(&s)>>16)%12), v = (u+1+(int)((step(&s)>>16)%11))%12;
            unsigned c = step(&s), extra = (c>>16)&3;
            int w = pot(v,k)-pot(u,k)+(int)extra;
            es[i] = (struct edge){u,v,65536*w-(int)(extra && ((c>>20)&1))};
        }
    }
    int d[12] = {0};
    for (int i = 0; i < 12; ++i) {
        bool changed = false;
        for (int j = 0; j < 24; ++j) {
            struct edge e = es[j];
            if (d[e.u]+e.w < d[e.v]) { d[e.v] = d[e.u]+e.w; changed = true; }
        }
        if (!changed) return true;
    }
    return false;
}

static bool combined(int k) {
    int a = k%7, b = a+2+(k/4)%3, c = (5*k)%11, d = c+1+(k/5)%4, gap = (k/3)%4;
    int ds[] = {d-b, c-b, d-a};
    for (int i = 0; i < 3; ++i) if (ds[i] > 0 && ds[i] >= gap) return true;
    return false;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    int n; bool (*solve)(int);
    if (!strcmp(argv[1],"euf")) { n=50; solve=euf; }
    else if (!strcmp(argv[1],"lra")) { n=100; solve=lra; }
    else if (!strcmp(argv[1],"combined")) { n=40; solve=combined; }
    else return 2;
    int count = 0; uint32_t h = UINT32_C(2166136261);
    for (int i=0; i<n; ++i) { bool yes=solve(i); count+=yes; h=(h^(uint32_t)yes)*UINT32_C(16777619); }
    printf("%s %d %d %" PRIu32 "\n",argv[1],n,count,h);
    return 0;
}
