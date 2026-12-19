/*
 * cubesolver.c - modern solver for a handmade 25-piece 5x5x5 pentacube puzzle.
 *
 * Compatible with the original 1992 program (cub.cpp):
 *   - reads the same CUBPUZC.INP rotation table
 *   - fills cells in the same order (x fastest, then y, then z) and tries
 *     pieces 1..25 and rotations in the same order, so it finds solutions
 *     in exactly the same sequence and with the same piece/rotation numbers
 *   - reads the original .ANS answer files and .RST restart files
 *
 * Speedups over the original: the whole cube is one 128-bit bitmask, all
 * piece placements are precomputed, dead-pocket pruning is done with
 * bit-parallel flood fill, and work is spread over all CPU cores.
 *
 * Build:   gcc -O3 -march=native -fopenmp -o cubesolver cubesolver.c -lm
 *
 * Usage:
 *   cubesolver verify                      check CUBPUZC.INP and the piece set
 *   cubesolver decode FILE.ANS FIRSTNUM [N] decode an answer file, check every solution, show N
 *   cubesolver find N [SEED]               print N random solutions (different every run)
 *   cubesolver count PREFIX                exact count of all solutions starting with PREFIX
 *   cubesolver count-rst FILE.RST K        exact count of solutions sharing the first K pieces
 *                                          of the original program's current position
 *   cubesolver next FILE.ANS FIRSTNUM      re-derive each solution in the file from the one
 *                                          before it (proves identical search order)
 *   cubesolver estimate MINUTES [POP]      statistical estimate of the total, with error bars
 *                                          (POP = population size per run, default 100000)
 *
 * PREFIX is a comma list of piece:rotation (1-based, as cub/cubdisp display them),
 * e.g. "1:1,2:1,3:1,5:2,4:3".
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef unsigned __int128 u128;
#define NPC 25
#define NCELL 125
#define FULL ((1u << NPC) - 1)

static int nrot[NPC];
static int off[NPC][24][4][3];          /* CUBPUZC.INP offsets (x,y,z) */

typedef struct { u128 mask; int8_t pc, rot; } Place;
static Place *plist[NCELL];             /* placements anchored at each cell, in original order */
static int nplist[NCELL];

static u128 ALL, notX4, notX0, notY4, notY0;

/* ------------------------------------------------------------------ setup */

static int load_inp(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", fn); return 0; }
    for (int p = 0; p < NPC; p++) {
        int n, num;
        if (fscanf(f, "%d %d", &n, &num) != 2) { fprintf(stderr, "bad %s at piece %d\n", fn, p + 1); return 0; }
        nrot[p] = n;
        for (int r = 0; r < n; r++)
            for (int k = 0; k < 4; k++)
                if (fscanf(f, "%d %d %d", &off[p][r][k][0], &off[p][r][k][1], &off[p][r][k][2]) != 3) return 0;
    }
    fclose(f);
    return 1;
}

static void build(void) {
    for (int i = 0; i < NCELL; i++) {
        int x = i % 5, y = i / 5 % 5;
        u128 b = (u128)1 << i;
        ALL |= b;
        if (x != 4) notX4 |= b;
        if (x != 0) notX0 |= b;
        if (y != 4) notY4 |= b;
        if (y != 0) notY0 |= b;
    }
    static Place tmp[NCELL][4000];
    for (int c = 0; c < NCELL; c++) {
        int x = c % 5, y = c / 5 % 5, z = c / 25;
        for (int p = 0; p < NPC; p++)
            for (int r = 0; r < nrot[p]; r++) {
                u128 m = (u128)1 << c; int ok = 1;
                for (int k = 0; k < 4; k++) {
                    int a = x + off[p][r][k][0], b = y + off[p][r][k][1], d = z + off[p][r][k][2];
                    if (a < 0 || a > 4 || b < 0 || b > 4 || d < 0 || d > 4) { ok = 0; break; }
                    int j = d * 25 + b * 5 + a;
                    if (j <= c) { ok = 0; break; }   /* anchor must be the lowest cell */
                    m |= (u128)1 << j;
                }
                if (ok) { tmp[c][nplist[c]].mask = m; tmp[c][nplist[c]].pc = p; tmp[c][nplist[c]].rot = r; nplist[c]++; }
            }
        plist[c] = malloc(sizeof(Place) * (nplist[c] + 1));
        memcpy(plist[c], tmp[c], sizeof(Place) * nplist[c]);
    }
}

/* -------------------------------------------------------------- bit tools */

static inline int popc(u128 x) { return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64)); }
static inline int lowest(u128 x) {
    uint64_t lo = (uint64_t)x;
    return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((uint64_t)(x >> 64));
}
static inline u128 grow(u128 r) {
    return r | ((r & notX4) << 1) | ((r & notX0) >> 1) | ((r & notY4) << 5) | ((r & notY0) >> 5)
             | ((r << 25) & ALL) | (r >> 25);
}
/* After placing m: every empty pocket touching the new piece must hold a multiple of 5 cells. */
static inline int pockets_ok(u128 occ, u128 m) {
    u128 empty = ALL & ~occ;
    u128 seeds = grow(m) & empty;
    while (seeds) {
        u128 r = (u128)1 << lowest(seeds), prev;
        do { prev = r; r = grow(r) & empty; } while (r != prev);
        if (popc(r) % 5) return 0;
        seeds &= ~r;
    }
    return 1;
}

/* ---------------------------------------------------------------- search */

static uint64_t count_from(u128 occ, uint32_t used) {
    if (used == FULL) return 1;
    int c = lowest(~occ & ALL);
    uint64_t n = 0;
    const Place *L = plist[c];
    for (int i = 0, e = nplist[c]; i < e; i++) {
        if (used >> L[i].pc & 1) continue;
        if (L[i].mask & occ) continue;
        u128 o2 = occ | L[i].mask;
        if (!pockets_ok(o2, L[i].mask)) continue;
        n += count_from(o2, used | 1u << L[i].pc);
    }
    return n;
}

/* apply a list of (piece,rot) choices in fill order; returns 0 if illegal */
static int apply(const int (*seq)[2], int k, u128 *occ, uint32_t *used) {
    *occ = 0; *used = 0;
    for (int j = 0; j < k; j++) {
        int c = lowest(~*occ & ALL), found = 0;
        for (int i = 0; i < nplist[c]; i++)
            if (plist[c][i].pc == seq[j][0] && plist[c][i].rot == seq[j][1]) {
                if ((plist[c][i].mask & *occ) || (*used >> seq[j][0] & 1)) return 0;
                *occ |= plist[c][i].mask; *used |= 1u << seq[j][0]; found = 1; break;
            }
        if (!found) return 0;
    }
    return 1;
}

static void print_solution(const int (*seq)[2], long long num) {
    u128 occ = 0; int grid[NCELL];
    for (int j = 0; j < NPC; j++) {
        int c = lowest(~occ & ALL);
        for (int i = 0; i < nplist[c]; i++)
            if (plist[c][i].pc == seq[j][0] && plist[c][i].rot == seq[j][1]) {
                for (int b = 0; b < NCELL; b++) if (plist[c][i].mask >> b & 1) grid[b] = seq[j][0] + 1;
                occ |= plist[c][i].mask; break;
            }
    }
    if (num >= 0) printf("Solution # = %lld\n", num);
    for (int j = 0; j < NPC; j++) printf("%3d", seq[j][0] + 1); printf("\n");
    for (int j = 0; j < NPC; j++) printf("%3d", seq[j][1] + 1); printf("\n\n");
    for (int y = 0; y < 5; y++) {                 /* same layout as cubdisp: z blocks side by side */
        for (int z = 0; z < 5; z++) {
            for (int x = 0; x < 5; x++) printf("%3d", grid[z * 25 + y * 5 + x]);
            printf(z < 4 ? " |" : "\n");
        }
    }
    printf("\n");
}

/* ------------------------------------------------------------ randomness */

static inline uint64_t rng(uint64_t *s) { uint64_t x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return *s = x; }

/* ---------------------------------------------------------- answer files */

typedef struct { int n; int (*seq)[25][2]; } AnsFile;

static int read_ans(const char *fn, AnsFile *a) {
    FILE *f = fopen(fn, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", fn); return 0; }
    fseek(f, 0, SEEK_END); long len = ftell(f); fseek(f, 0, SEEK_SET);
    int16_t base[240][16], r[16];
    if (fread(base, 32, 240, f) != 240) return 0;
    a->n = (int)((len - 240 * 32) / 32);
    a->seq = malloc(sizeof(*a->seq) * a->n);
    for (int s = 0; s < a->n; s++) {
        if (fread(r, 32, 1, f) != 1) return 0;
        int16_t *b = base[r[0] - 1];
        for (int k = 0; k < 10; k++) { a->seq[s][k][0] = (uint16_t)b[6 + k] >> 8; a->seq[s][k][1] = b[6 + k] & 255; }
        for (int k = 0; k < 15; k++) { a->seq[s][10 + k][0] = (uint16_t)r[1 + k] >> 8; a->seq[s][10 + k][1] = r[1 + k] & 255; }
    }
    fclose(f);
    return 1;
}

/* Find the next solution after `cur` in the original program's order. Returns 0 if none. */
static int next_after(int (*cur)[2], int depth, u128 occ, uint32_t used, int (*out)[2], int strict) {
    if (depth == NPC) return !strict;               /* reached a full solution that is not `cur` itself */
    int c = lowest(~occ & ALL);
    const Place *L = plist[c];
    for (int i = 0; i < nplist[c]; i++) {
        int pc = L[i].pc, rot = L[i].rot;
        int st = strict;
        if (strict) {                                   /* still on cur's path: skip earlier choices */
            if (pc < cur[depth][0] || (pc == cur[depth][0] && rot < cur[depth][1])) continue;
            if (!(pc == cur[depth][0] && rot == cur[depth][1])) st = 0;
        }
        if ((used >> pc & 1) || (L[i].mask & occ)) continue;
        u128 o2 = occ | L[i].mask;
        if (!pockets_ok(o2, L[i].mask)) continue;
        out[depth][0] = pc; out[depth][1] = rot;
        if (next_after(cur, depth + 1, o2, used | 1u << pc, out, st)) return 1;
    }
    return 0;
}

/* --------------------------------------------------------------- estimate */
/*
 * Population ("go with the winners") estimator.
 * One run: start with the empty cube. At each of the 25 steps, extend every partial fill in
 * the population by every legal next piece. If there are more than P children, keep P of them
 * chosen at random (without replacement) and multiply the weight by children/P. Dead ends simply
 * have no children, so they vanish instead of wasting samples. The weight times the number of
 * complete fills at the last step is an unbiased estimate of the total. Many independent runs
 * give the mean and an honest error bar.
 */
typedef struct { u128 occ; uint32_t used; int8_t corner; } St;
typedef struct { u128 occ; uint32_t used; } Node;      /* used by count's job splitter */
static Node *front; static long nfront, capfront;
static void enum_front(u128 occ, uint32_t used, int d, int D0) {
    if (d == D0) {
        if (nfront == capfront) { capfront = capfront ? capfront * 2 : 1 << 16; front = realloc(front, sizeof(Node) * capfront); }
        front[nfront].occ = occ; front[nfront].used = used; nfront++; return;
    }
    int c = lowest(~occ & ALL);
    for (int i = 0; i < nplist[c]; i++) {
        const Place *P = &plist[c][i];
        if ((used >> P->pc & 1) || (P->mask & occ)) continue;
        u128 o2 = occ | P->mask;
        if (!pockets_ok(o2, P->mask)) continue;
        enum_front(o2, used | 1u << P->pc, d + 1, D0);
    }
}

static double pop_run(int P, uint64_t *rs, St *cur, St *nxt, St *kids, double *perset) {
    int n = 1; cur[0].occ = 0; cur[0].used = 0; cur[0].corner = -1;
    double w = 1;
    for (int d = 0; d < NPC; d++) {
        long M = 0;
        for (int i = 0; i < n; i++) {
            u128 occ = cur[i].occ; uint32_t used = cur[i].used;
            int c = lowest(~occ & ALL); const Place *L = plist[c];
            for (int j = 0; j < nplist[c]; j++) {
                if ((used >> L[j].pc & 1) || (L[j].mask & occ)) continue;
                u128 o2 = occ | L[j].mask;
                if (!pockets_ok(o2, L[j].mask)) continue;
                if (d == NPC - 1) { perset[cur[i].corner] += w; M++; continue; }
                kids[M].occ = o2; kids[M].used = used | 1u << L[j].pc;
                kids[M].corner = d == 0 ? L[j].pc : cur[i].corner; M++;
            }
        }
        if (d == NPC - 1) return w * M;
        if (M == 0) return 0;
        if (M <= P) { memcpy(nxt, kids, sizeof(St) * M); n = (int)M; }
        else {
            for (int i = 0; i < P; i++) { long j = i + (long)(rng(rs) % (uint64_t)(M - i)); St t = kids[i]; kids[i] = kids[j]; kids[j] = t; nxt[i] = kids[i]; }
            w *= (double)M / P; n = P;
        }
        St *t = cur; cur = nxt; nxt = t;
    }
    return 0;
}

static void estimate(double minutes, int P) {
    int T = omp_get_max_threads();
    printf("Population estimator: population %d per run, %d threads, %.0f minutes\n\n", P, T, minutes);
    double S = 0, S2 = 0, setS[NPC] = {0}; long N = 0;
    double t0 = omp_get_wtime(), next_report = t0 + 300;
    #pragma omp parallel
    {
        uint64_t rs = 0x9E3779B97F4A7C15ull * (omp_get_thread_num() + 7) ^ (uint64_t)time(NULL) * 2654435761u;
        if (!rs) rs = 1;
        long kcap = (long)P * 300 + 1000;
        St *cur = malloc(sizeof(St) * P), *nxt = malloc(sizeof(St) * P), *kids = malloc(sizeof(St) * kcap);
        while (omp_get_wtime() - t0 < minutes * 60) {
            double ps[NPC] = {0};
            double v = pop_run(P, &rs, cur, nxt, kids, ps);
            #pragma omp critical
            {
                S += v; S2 += v * v; N++;
                for (int p = 0; p < NPC; p++) setS[p] += ps[p];
                if (omp_get_wtime() > next_report && N > 1) {
                    next_report += 300;
                    double m = S / N, se = sqrt(fmax(S2 / N - m * m, 0) / (N - 1));
                    printf("  %5.1f min: %ld runs, estimate %.4e +/- %.1f%%\n", (omp_get_wtime() - t0) / 60, N, m, 100 * se / m);
                    fflush(stdout);
                }
            }
        }
        free(cur); free(nxt); free(kids);
    }
    double m = S / N, se = sqrt(fmax(S2 / N - m * m, 0) / (N - 1));
    printf("\nIndependent runs: %ld\n", N);
    printf("Estimated total solutions (every orientation of the cube counted): %.4e  +/- %.1f%% (1 std. error)\n", m, 100 * se / m);
    printf("95%% range: %.3e to %.3e\n", m - 1.96 * se, m + 1.96 * se);
    printf("Physically different solutions (divided by the 24 ways to turn the cube): about %.3e\n\n", m / 24);
    printf("Per answer set (which piece fills the starting corner):\n");
    for (int p = 0; p < NPC; p++) if (setS[p] > 0) printf("  set %c (piece %2d): %.3e  (%.1f%%)\n", 'A' + p, p + 1, setS[p] / N, 100 * setS[p] / N / m);
}

/* randomized depth-first search used by `find` */
static int rand_dfs(u128 occ, uint32_t used, int d, int (*seq)[2], long *nodes, long budget, uint64_t *rs) {
    if (d == NPC) return 1;
    if (++*nodes > budget) return 0;
    int c = lowest(~occ & ALL), idx[600], k = 0;
    for (int i = 0; i < nplist[c]; i++) {
        const Place *P = &plist[c][i];
        if ((used >> P->pc & 1) || (P->mask & occ) || !pockets_ok(occ | P->mask, P->mask)) continue;
        idx[k++] = i;
    }
    for (int i = k - 1; i > 0; i--) { int j = (int)(rng(rs) % (uint64_t)(i + 1)), t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
    for (int i = 0; i < k && *nodes <= budget; i++) {
        const Place *P = &plist[c][idx[i]];
        seq[d][0] = P->pc; seq[d][1] = P->rot;
        if (rand_dfs(occ | P->mask, used | 1u << P->pc, d + 1, seq, nodes, budget, rs)) return 1;
    }
    return 0;
}

/* ------------------------------------------------------------------- main */

static int parse_prefix(const char *s, int (*seq)[2]) {
    int k = 0; const char *p = s;
    while (*p && k < NPC) {
        int a, b, n;
        if (sscanf(p, "%d:%d%n", &a, &b, &n) != 2) break;
        seq[k][0] = a - 1; seq[k][1] = b - 1; k++; p += n; if (*p == ',') p++;
    }
    return k;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: cubesolver verify | decode F.ANS FIRST [N] | find N [SEED] | count PREFIX |\n"
                        "       count-rst F.RST K | next F.ANS FIRST | estimate MINUTES [POP]\n");
        return 1;
    }
    const char *inp = getenv("CUBPUZC") ? getenv("CUBPUZC") : "CUBPUZC.INP";
    if (!load_inp(inp)) return 1;
    build();
    const char *cmd = argv[1];

    if (!strcmp(cmd, "verify")) {
        printf("Rotations per piece:"); for (int p = 0; p < NPC; p++) printf(" %d", nrot[p]); printf("\n");
        long tot = 0; for (int c = 0; c < NCELL; c++) tot += nplist[c];
        printf("Total placements in the cube: %ld\n", tot);
        printf("Pieces that can sit in the first corner:");
        int seen[NPC] = {0}; for (int i = 0; i < nplist[0]; i++) seen[plist[0][i].pc] = 1;
        for (int p = 0; p < NPC; p++) if (seen[p]) printf(" %c", 'A' + p); printf("\n");
        return 0;
    }
    if (!strcmp(cmd, "decode") && argc >= 4) {
        AnsFile a; if (!read_ans(argv[2], &a)) return 1;
        long long first = atoll(argv[3]); int show = argc > 4 ? atoi(argv[4]) : 1, bad = 0;
        for (int s = 0; s < a.n; s++) {
            u128 occ; uint32_t used;
            if (!apply((const int (*)[2])a.seq[s], NPC, &occ, &used) || used != FULL) bad++;
            if (s < show) print_solution((const int (*)[2])a.seq[s], first + s);
        }
        printf("%s: %d solutions (#%lld to #%lld), %d invalid\n", argv[2], a.n, first, first + a.n - 1, bad);
        return 0;
    }
    if (!strcmp(cmd, "next") && argc >= 4) {
        AnsFile a; if (!read_ans(argv[2], &a)) return 1;
        int ok = 0;
        for (int s = 0; s + 1 < a.n; s++) {
            int out[NPC][2];
            if (next_after(a.seq[s], 0, 0, 0, out, 1) && !memcmp(out, a.seq[s + 1], sizeof out)) ok++;
            else { printf("MISMATCH after solution %lld\n", atoll(argv[3]) + s); break; }
        }
        printf("%d of %d consecutive solutions reproduced exactly in the original program's order\n", ok, a.n - 1);
        return 0;
    }
    if (!strcmp(cmd, "find") && argc >= 3) {
        /* randomized backtracking: shuffled piece order, restart after 10,000 steps */
        int n = atoi(argv[2]); uint64_t rs = argc > 3 ? strtoull(argv[3], 0, 10) : (uint64_t)time(NULL) * 2654435761u;
        if (!rs) rs = 1;
        for (int found = 0; found < n;) {
            int seq[NPC][2]; long nodes = 0;
            if (rand_dfs(0, 0, 0, seq, &nodes, 10000, &rs)) { print_solution((const int (*)[2])seq, -1); found++; }
        }
        return 0;
    }
    if ((!strcmp(cmd, "count") && argc >= 3) || (!strcmp(cmd, "count-rst") && argc >= 4)) {
        int seq[NPC][2], k;
        if (!strcmp(cmd, "count")) k = parse_prefix(argv[2], seq);
        else {
            FILE *f = fopen(argv[2], "r"); char line[256]; if (!f) { perror(argv[2]); return 1; }
            if (!fgets(line, sizeof line, f) || !fgets(line, sizeof line, f)) return 1;
            for (int j = 0; j < NPC; j++) { int a, b, c; if (fscanf(f, "%d %d %d", &a, &b, &c) != 3) return 1; seq[j][0] = a - 1; seq[j][1] = b - 1; }
            fclose(f); k = atoi(argv[3]);
        }
        u128 occ; uint32_t used;
        if (!apply((const int (*)[2])seq, k, &occ, &used)) { fprintf(stderr, "prefix is not a legal position\n"); return 1; }
        printf("Prefix (%d pieces):", k); for (int j = 0; j < k; j++) printf(" %d:%d", seq[j][0] + 1, seq[j][1] + 1); printf("\n");
        /* split into parallel jobs a few levels down */
        front = NULL; nfront = capfront = 0;
        int split = NPC - k > 12 ? 3 : (NPC - k > 8 ? 2 : 0);
        enum_front(occ, used, 0, split);
        double t0 = omp_get_wtime(); uint64_t total = 0; long done = 0;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:total)
        for (long j = 0; j < nfront; j++) {
            total += count_from(front[j].occ, front[j].used);
            #pragma omp atomic
            done++;
        }
        printf("Exact number of solutions: %llu   (%.1f s, %d threads)\n", (unsigned long long)total, omp_get_wtime() - t0, omp_get_max_threads());
        return 0;
    }
    if (!strcmp(cmd, "estimate") && argc >= 3) {
        estimate(atof(argv[2]), argc > 3 ? atoi(argv[3]) : 100000);
        return 0;
    }
    fprintf(stderr, "unknown command or missing arguments\n");
    return 1;
}
