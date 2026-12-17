#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 26
#define WID 64

typedef struct { int w, h, ac; uint32_t r[MAXN]; } Ori;
typedef struct { int k, a, b; } Rect;

static int n, task, ntasks, splitDepth = 10;
static uint8_t seen[WID * (MAXN + 3)];
static int U[4 * MAXN + 16], cells[MAXN];
static uint64_t prefixCounter, nFixed, nFree, nRectShape, nCorner, nSearched, nTriples, nNodes, nHits, maxNodes;
static FILE *hitf;
static Rect rects[256];
static int nrects;
static Ori ori[8];
static int nori;
static uint32_t B[600], FULL;
static int W, H;
static int py[64], po[64], ps[64];
static uint64_t nodes;

static inline uint32_t rev(uint32_t v, int w) {
    v = ((v >> 1) & 0x55555555u) | ((v & 0x55555555u) << 1);
    v = ((v >> 2) & 0x33333333u) | ((v & 0x33333333u) << 2);
    v = ((v >> 4) & 0x0F0F0F0Fu) | ((v & 0x0F0F0F0Fu) << 4);
    v = __builtin_bswap32(v);
    return v >> (32 - w);
}

static void gen(const uint32_t *R, int w, int h, int t, Ori *o) {
    uint32_t S[MAXN];
    int sw = w, sh = h;
    if (t & 4) {
        sw = h; sh = w;
        for (int x = 0; x < w; x++) {
            uint32_t m = 0;
            for (int y = 0; y < h; y++) m |= ((R[y] >> x) & 1u) << y;
            S[x] = m;
        }
    } else {
        for (int y = 0; y < h; y++) S[y] = R[y];
    }
    for (int y = 0; y < sh; y++) {
        uint32_t v = S[(t & 2) ? sh - 1 - y : y];
        o->r[y] = (t & 1) ? rev(v, sw) : v;
    }
    o->w = sw; o->h = sh;
    o->ac = __builtin_ctz(o->r[0]);
}

static int canonical(const uint32_t *R, int w, int h) {
    int i;
    for (i = 0; i < h; i++) { uint32_t a = R[i], b = R[h - 1 - i]; if (a != b) { if (b < a) return 0; break; } }
    for (i = 0; i < h; i++) { uint32_t a = R[i], b = rev(R[i], w); if (a != b) { if (b < a) return 0; break; } }
    for (i = 0; i < h; i++) { uint32_t a = R[i], b = rev(R[h - 1 - i], w); if (a != b) { if (b < a) return 0; break; } }
    if (w == h) {
        Ori o;
        for (int t = 4; t < 8; t++) {
            gen(R, w, h, t, &o);
            for (i = 0; i < h; i++) { uint32_t a = R[i], b = o.r[i]; if (a != b) { if (b < a) return 0; break; } }
        }
    }
    return 1;
}

static int solve(int y) {
    while (y < H && B[y] == FULL) y++;
    if (y == H) return 1;
    nodes++;
    int c = __builtin_ctz(~B[y]);
    for (int o = 0; o < nori; o++) {
        Ori *p = &ori[o];
        int s = c - p->ac;
        if (s < 0 || s + p->w > W || y + p->h > H) continue;
        int i;
        for (i = 0; i < p->h; i++) if (B[y + i] & (p->r[i] << s)) break;
        if (i < p->h) continue;
        for (i = 0; i < p->h; i++) B[y + i] |= p->r[i] << s;
        if (solve(y)) { int z = 0; while (py[z] >= 0) z++; py[z] = y; po[z] = o; ps[z] = s; return 1; }
        for (i = 0; i < p->h; i++) B[y + i] ^= p->r[i] << s;
    }
    return 0;
}

static void record(const uint32_t *R, int w, int h, const Rect *rc) {
    static int grid[600][32];
    for (int z = 0; z < rc->k; z++) {
        Ori *p = &ori[po[z]];
        for (int i = 0; i < p->h; i++)
            for (int x = 0; x < p->w; x++)
                if ((p->r[i] >> x) & 1u) grid[py[z] + i][ps[z] + x] = z;
    }
    fprintf(hitf, "{\"n\":%d,\"k\":%d,\"a\":%d,\"b\":%d,\"shape\":[", n, rc->k, rc->a, rc->b);
    for (int y = 0; y < h; y++) {
        fputc('"', hitf);
        for (int x = 0; x < w; x++) fputc(((R[y] >> x) & 1u) ? '#' : '.', hitf);
        fputc('"', hitf);
        if (y < h - 1) fputc(',', hitf);
    }
    fprintf(hitf, "],\"tiling\":[");
    for (int y = 0; y < H; y++) {
        fputc('[', hitf);
        for (int x = 0; x < W; x++) fprintf(hitf, x ? ",%d" : "%d", grid[y][x]);
        fputs(y < H - 1 ? "]," : "]", hitf);
    }
    fprintf(hitf, "]}\n");
    fflush(hitf);
    fprintf(stderr, "HIT n=%d k=%d rect=%dx%d task=%d\n", n, rc->k, rc->a, rc->b, task);
}

static void process(const uint32_t *R, int w, int h) {
    if (!((R[0] & 1u) | ((R[0] >> (w - 1)) & 1u) | (R[h - 1] & 1u) | ((R[h - 1] >> (w - 1)) & 1u))) return;
    nCorner++;
    int built = 0;
    for (int q = 0; q < nrects; q++) {
        Rect *rc = &rects[q];
        if (h > rc->a || w > rc->b) continue;
        if (!built) {
            built = 1;
            nori = 0;
            for (int t = 0; t < 8; t++) {
                Ori o;
                gen(R, w, h, t, &o);
                int dup = 0;
                for (int j = 0; j < nori && !dup; j++)
                    if (ori[j].w == o.w && ori[j].h == o.h && !memcmp(ori[j].r, o.r, sizeof(uint32_t) * o.h)) dup = 1;
                if (!dup) ori[nori++] = o;
            }
            nSearched++;
        }
        nTriples++;
        W = rc->a; H = rc->b;
        FULL = (1u << W) - 1u;
        memset(B, 0, sizeof(uint32_t) * H);
        for (int z = 0; z <= rc->k; z++) py[z] = -1;
        nodes = 0;
        int ok = solve(0);
        nNodes += nodes;
        if (nodes > maxNodes) maxNodes = nodes;
        if (ok) { nHits++; record(R, w, h, rc); }
    }
}

static void leaf(void) {
    nFixed++;
    int minx = 99, maxx = -99, maxy = 0;
    for (int i = 0; i < n; i++) {
        int x = (cells[i] & 63) - 32, y = (cells[i] >> 6) - 1;
        if (x < minx) minx = x;
        if (x > maxx) maxx = x;
        if (y > maxy) maxy = y;
    }
    int w = maxx - minx + 1, h = maxy + 1;
    if (h > w) return;
    uint32_t R[MAXN];
    for (int y = 0; y < h; y++) R[y] = 0;
    for (int i = 0; i < n; i++) R[(cells[i] >> 6) - 1] |= 1u << ((cells[i] & 63) - 32 - minx);
    if (!canonical(R, w, h)) return;
    nFree++;
    if (w * h == n) { nRectShape++; return; }
    process(R, w, h);
}

static const int DIRS[4] = {1, WID, -1, -WID};

static void rec(int size, int us, int ue) {
    for (int i = us; i < ue; i++) {
        int c = U[i];
        cells[size] = c;
        if (size + 1 == n) { leaf(); continue; }
        if (ntasks > 1 && size + 1 == splitDepth && (int)(prefixCounter++ % (uint64_t)ntasks) != task) continue;
        int ne = ue;
        for (int d = 0; d < 4; d++) {
            int nb = c + DIRS[d];
            if (!seen[nb]) { seen[nb] = 1; U[ne++] = nb; }
        }
        rec(size + 1, i + 1, ne);
        for (int j = ue; j < ne; j++) seen[U[j]] = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: oi n task ntasks k1,k2,... hitsfile\n"); return 2; }
    n = atoi(argv[1]); task = atoi(argv[2]); ntasks = atoi(argv[3]);
    if (n < 1 || n > 24 || ntasks < 1 || task < 0 || task >= ntasks) { fprintf(stderr, "bad args\n"); return 2; }
    if (ntasks > 1 && n <= splitDepth) { fprintf(stderr, "split needs n > %d\n", splitDepth); return 2; }
    char *s = argv[4];
    while (*s) {
        int k = (int)strtol(s, &s, 10);
        if (*s == ',') s++;
        int m = k * n;
        for (int a = 2; a * a <= m; a++)
            if (m % a == 0) {
                if (m / a >= 590 || nrects >= 256 || k >= 62) { fprintf(stderr, "rect too large\n"); return 2; }
                rects[nrects].k = k; rects[nrects].a = a; rects[nrects].b = m / a; nrects++;
            }
    }
    hitf = fopen(argv[5], "w");
    if (!hitf) { perror("hits"); return 2; }
    for (int x = 0; x < WID; x++) seen[x] = 1;
    for (int x = 0; x < 32; x++) seen[WID + x] = 1;
    int start = WID + 32;
    seen[start] = 1;
    U[0] = start;
    clock_t t0 = clock();
    rec(0, 0, 1);
    double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fclose(hitf);
    printf("{\"n\":%d,\"task\":%d,\"ntasks\":%d,\"ks\":\"%s\",\"fixed\":%llu,\"free\":%llu,\"rect_shapes\":%llu,\"corner_shapes\":%llu,\"searched_shapes\":%llu,\"triples\":%llu,\"nodes\":%llu,\"max_nodes\":%llu,\"hits\":%llu,\"cpu_s\":%.2f}\n",
           n, task, ntasks, argv[4], (unsigned long long)nFixed, (unsigned long long)nFree, (unsigned long long)nRectShape,
           (unsigned long long)nCorner, (unsigned long long)nSearched, (unsigned long long)nTriples, (unsigned long long)nNodes,
           (unsigned long long)maxNodes, (unsigned long long)nHits, el);
    return 0;
}
