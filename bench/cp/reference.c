/* Specialized reference kernels for the CP benchmark. No solver dependency. */
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t mix(uint32_t h, int x) {
    return ((h ^ (uint32_t)(x + 17)) * UINT32_C(65599)) & UINT32_C(1073741823);
}

static int box(int i) { return 3 * (i / 27) + i % 9 / 3; }

static int sudoku(int *x, unsigned *r, unsigned *c, unsigned *b) {
    int v = -1, best = 10;
    unsigned opts = 0;
    for (int i = 0; i < 81; ++i) if (!x[i]) {
        unsigned m = 511u & ~(r[i / 9] | c[i % 9] | b[box(i)]);
        int count = __builtin_popcount(m);
        if (!count) return 0;
        if (count < best) { v = i; opts = m; best = count; }
    }
    if (v < 0) return 1;
    while (opts) {
        unsigned bit = opts & -opts;
        opts ^= bit;
        x[v] = __builtin_ctz(bit) + 1;
        r[v / 9] ^= bit; c[v % 9] ^= bit; b[box(v)] ^= bit;
        if (sudoku(x, r, c, b)) return 1;
        r[v / 9] ^= bit; c[v % 9] ^= bit; b[box(v)] ^= bit;
        x[v] = 0;
    }
    return 0;
}

static void sudoku_witness(const char *s, const int *x) {
    for (int i = 0; i < 81; ++i) {
        assert(x[i] >= 1 && x[i] <= 9 && (s[i] == '0' || s[i] - '0' == x[i]));
        for (int j = 0; j < i; ++j)
            assert(x[i] != x[j] || (i / 9 != j / 9 && i % 9 != j % 9 && box(i) != box(j)));
    }
}

static void sudokus(void) {
    FILE *f = fopen("bench/cp/sudoku.txt", "r");
    assert(f);
    char s[84];
    uint32_t h = 1;
    for (int k = 0; k < 200; ++k) {
        assert(fgets(s, sizeof s, f) && strlen(s) == 82 && s[81] == '\n');
        int x[81];
        unsigned r[9] = {0}, c[9] = {0}, b[9] = {0};
        for (int i = 0; i < 81; ++i) {
            x[i] = s[i] - '0';
            if (x[i]) {
                assert(x[i] > 0 && x[i] <= 9);
                unsigned bit = 1u << (x[i] - 1);
                assert(!(bit & (r[i / 9] | c[i % 9] | b[box(i)])));
                r[i / 9] |= bit; c[i % 9] |= bit; b[box(i)] |= bit;
            }
        }
        assert(sudoku(x, r, c, b));
        sudoku_witness(s, x);
        for (int i = 0; i < 81; ++i) h = mix(h, x[i]);
    }
    assert(fgetc(f) == EOF);
    fclose(f);
    printf("sudoku 200 %" PRIu32 "\n", h);
}

static void queen_witness(const int *x, int n) {
    for (int i = 0; i < n; ++i) {
        assert(x[i] >= 0 && x[i] < n);
        for (int j = 0; j < i; ++j) assert(x[i] != x[j] && abs(x[i] - x[j]) != i - j);
    }
}

static void queen_enum(int *x, int i, unsigned rows, unsigned left, unsigned right, int *n, uint32_t *h) {
    if (i == 11) {
        queen_witness(x, 11);
        uint32_t v = 1;
        for (int k = 0; k < 11; ++k) v = mix(v, x[k]);
        *h = (*h + v) & UINT32_C(1073741823);
        ++*n;
        return;
    }
    unsigned options = 2047u & ~(rows | left | right);
    while (options) {
        unsigned bit = options & -options;
        options ^= bit;
        x[i] = __builtin_ctz(bit);
        queen_enum(x, i + 1, rows | bit, (left | bit) << 1, (right | bit) >> 1, n, h);
    }
}

static void queens(void) {
    int x[100], n = 0;
    uint32_t h = 0;
    /* Standard even-then-odd construction applies because 100 mod 6 = 4. */
    for (int i = 0; i < 100; ++i) x[i] = i < 50 ? 2 * i + 1 : 2 * (i - 50);
    queen_witness(x, 100);
    queen_enum(x, 0, 0, 0, 0, &n, &h);
    assert(n == 2680);
    printf("queens 100 %d %" PRIu32 "\n", n, h);
}

static int makespan(int a, int b, int c, int d) {
    int best = 11;
    for (int w = 0; w <= 6; ++w) for (int x = w + a; x <= 6; ++x)
        for (int y = 0; y <= 6; ++y) for (int z = y + c; z <= 6; ++z) {
            int end = x + b > z + d ? x + b : z + d;
            if (end < best && (w + a <= z || z + d <= w) && (x + b <= y || y + c <= x)) best = end;
        }
    assert(best <= 10);
    return best;
}

static void jobs(void) {
    uint32_t h = 1;
    for (int i = 0; i < 200; ++i)
        h = mix(h, makespan(1 + i % 3, 1 + i / 3 % 3, 1 + i / 9 % 3, 1 + i / 27 % 3));
    printf("job 200 %" PRIu32 "\n", h);
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    if (!strcmp(argv[1], "sudoku")) sudokus();
    else if (!strcmp(argv[1], "queens")) queens();
    else if (!strcmp(argv[1], "job")) jobs();
    else return 2;
    return 0;
}
