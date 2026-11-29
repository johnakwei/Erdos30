/*
 * prove_fejer_patched_mt.c — Patched 12-Thread AVX2-Branchless NW=7 Unidirectional L-Mirrored
 * Fejer-Ban Exact Prover with Mandatory Full-Ruler-Count Brute-Force Regression Suite!
 *
 * CRITICAL SOUNDNESS FIX (28 Nov 2026 audit):
 *   In the earlier unpatched prove_fejer_v27_avx_mt.c (lines 311-348) and prove_fejer_v29_N447_full_mt.c,
 *   when `valid_ends` collapsed to a singleton `{pinned_end}`, `final_fixed_by_deg1 = 1` was set without
 *   excluding `pinned_end` from `d2m = deg2_mask & ~cands`. Whenever `pinned_end` had degree 2 in `rem`,
 *   it was unsoundly treated as a forced interior vertex (silently dropping ~1.1%-1.6% of valid rulers).
 *   This patched prover fixes that bug (`if (pinned_end >= 0) d2m &= ~(1U << pinned_end);`) and enforces
 *   a mandatory startup verification proving exact 1-to-1 solution-count equivalence against a zero-pruning
 *   brute-force solver on multiple gap sets (F420 K=10: 7,728; F420 K=11: 7,486; F380 K=10: exact) plus
 *   N=234 (FOUND 16), N=274 (FOUND 17), N=296 (UNSAT), and N=323 (UNSAT) before running any target proof.
 *
 * Build:  gcc -O3 -march=native prove_fejer_patched_mt.c -o prove_fejer_patched_mt -lpthread -lm
 * Usage:  ./prove_fejer_patched_mt [420 | 447 | both | selftest]   (default: both)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <assert.h>
#include <pthread.h>

#define NW 7
#define MAXK 28
#define N_THREADS 12

typedef struct { uint64_t w[NW]; } Bits;

static inline void b_zero(Bits *b) {
    b->w[0]=0; b->w[1]=0; b->w[2]=0; b->w[3]=0; b->w[4]=0; b->w[5]=0; b->w[6]=0;
}
static inline void b_set(Bits *b, int i) { b->w[i >> 6] |= (1ULL << (i & 63)); }
static inline int  b_get(const Bits *b, int i) { return (int)((b->w[i >> 6] >> (i & 63)) & 1ULL); }

static inline void b_shl7(const Bits *src, int s, Bits *dst) {
    int r = 64 - s;
    dst->w[0] = (src->w[0] << s);
    dst->w[1] = (src->w[1] << s) | (src->w[0] >> r);
    dst->w[2] = (src->w[2] << s) | (src->w[1] >> r);
    dst->w[3] = (src->w[3] << s) | (src->w[2] >> r);
    dst->w[4] = (src->w[4] << s) | (src->w[3] >> r);
    dst->w[5] = (src->w[5] << s) | (src->w[4] >> r);
    dst->w[6] = (src->w[6] << s) | (src->w[5] >> r);
}
static inline void b_shr7(const Bits *src, int s, Bits *dst) {
    int l = 64 - s;
    dst->w[0] = (src->w[0] >> s) | (src->w[1] << l);
    dst->w[1] = (src->w[1] >> s) | (src->w[2] << l);
    dst->w[2] = (src->w[2] >> s) | (src->w[3] << l);
    dst->w[3] = (src->w[3] >> s) | (src->w[4] << l);
    dst->w[4] = (src->w[4] >> s) | (src->w[5] << l);
    dst->w[5] = (src->w[5] >> s) | (src->w[6] << l);
    dst->w[6] = (src->w[6] >> s);
}
static inline int b_intersects7(const Bits *a, const Bits *b) {
    uint64_t acc = (a->w[0] & b->w[0]) | (a->w[1] & b->w[1]) | (a->w[2] & b->w[2])
                 | (a->w[3] & b->w[3]) | (a->w[4] & b->w[4]) | (a->w[5] & b->w[5])
                 | (a->w[6] & b->w[6]);
    return acc != 0ULL;
}
static inline void b_or7(const Bits *a, const Bits *b, Bits *out) {
    out->w[0] = a->w[0] | b->w[0]; out->w[1] = a->w[1] | b->w[1];
    out->w[2] = a->w[2] | b->w[2]; out->w[3] = a->w[3] | b->w[3];
    out->w[4] = a->w[4] | b->w[4]; out->w[5] = a->w[5] | b->w[5];
    out->w[6] = a->w[6] | b->w[6];
}

static int build_fejer_F(int N, int *F_out, int *is_forb, int max_d) {
    int ell = (int)ceil(sqrt((double)N) - 1e-12);
    int s = (int)ceil(sqrt((double)N) / 2.0 - 1e-12);
    memset(is_forb, 0, (size_t)(max_d + 1) * sizeof(int));
    int prev = 0;
    for (int j = 1; j <= s; j++) {
        double u = (j - 0.5) / (double)s;
        int d = (int)floor(ell * (1.0 - sqrt(1.0 - u)) + 0.5);
        if (d <= prev) d = prev + 1;
        if (F_out) F_out[j - 1] = d;
        if (d <= max_d) is_forb[d] = 1;
        prev = d;
    }
    return s;
}
static int gap_bound(int N, const int *is_forb, int *smin_out) {
    int sum = 0, K = 0;
    for (int d = 1; d < N; d++) if (!is_forb[d]) {
        if (sum + d <= N - 1) { sum += d; K++; } else break;
    }
    if (smin_out) *smin_out = sum;
    return K + 1;
}
static int verify_ruler(int N, int k, const int *marks, const int *is_forb) {
    int seen[1024] = {0};
    if (marks[0] < 0 || marks[k - 1] >= N) return 0;
    for (int i = 0; i < k; i++) {
        if (i > 0 && marks[i] <= marks[i - 1]) return 0;
        for (int j = i + 1; j < k; j++) {
            int d = marks[j] - marks[i];
            if (d <= 0 || d >= N || is_forb[d] || seen[d]) return 0;
            seen[d] = 1;
        }
    }
    return 1;
}

/* ---------- Self-proved exact shortest-ruler lower-bound table G_F(m) ---------- */
static int GF_k, GF_L, GF_found, GF_lb[MAXK + 2], GF_marks[MAXK + 2];
static Bits GF_forb;
static long long GF_nodes;
static void gf_dfs(int idx, int cur_pos, const Bits *used) {
    if (GF_found || GF_nodes > 50000000LL) return;
    GF_nodes++;
    int rem_gaps = GF_k - 1 - idx;
    if (rem_gaps == 0) { GF_found = 1; return; }
    int max_next = GF_L - GF_lb[rem_gaps];
    if (cur_pos >= max_next) return;
    int start_nx = (rem_gaps == 1) ? GF_L : (cur_pos + 1);
    int upper = (idx == 0 && GF_k >= 3 && GF_L / 2 < max_next) ? (GF_L / 2) : max_next;
    for (int nx = start_nx; nx <= upper; nx++) {
        if (b_get(used, nx - cur_pos)) continue;
        int ok = 1;
        for (int i = 0; i < idx; i++) {
            int df = nx - GF_marks[i];
            if (b_get(used, df) || df < GF_lb[idx + 2 - i]) { ok = 0; break; }
        }
        if (!ok) continue;
        Bits nused = *used;
        for (int i = 0; i <= idx; i++) b_set(&nused, nx - GF_marks[i]);
        GF_marks[idx + 1] = nx;
        gf_dfs(idx + 1, nx, &nused);
        if (GF_found) return;
    }
}
static void compute_GF_table(const int *is_forb, int max_m, int max_L) {
    memset(GF_lb, 0, sizeof(GF_lb));
    b_zero(&GF_forb);
    for (int d = 1; d <= max_L; d++) if (is_forb[d]) b_set(&GF_forb, d);
    int gsum = 0, cnt = 0;
    for (int d = 1; d <= max_L && cnt < MAXK; d++) if (!is_forb[d]) { gsum += d; cnt++; GF_lb[cnt + 1] = gsum; }
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    for (int m = 2; m <= max_m; m++) {
        int L_start = GF_lb[m]; if (m > 2 && GF_lb[m - 1] + 1 > L_start) L_start = GF_lb[m - 1] + 1;
        GF_k = m; GF_found = 0; GF_nodes = 0;
        for (int L = L_start; L <= max_L; L++) {
            GF_L = L; GF_marks[0] = 0; Bits u = GF_forb; gf_dfs(0, 0, &u);
            if (GF_found) {
                if (!verify_ruler(max_L + 1, m, GF_marks, is_forb)) { printf("FATAL GF VERIFY!\n"); exit(1); }
                GF_lb[m] = L; break;
            }
            if (GF_nodes > 50000000LL) { GF_lb[m] = L; break; }
        }
        if (!GF_found && GF_nodes <= 50000000LL) GF_lb[m] = max_L + 1;
    }
    for (int m = 3; m <= MAXK + 1; m++) if (GF_lb[m] < GF_lb[m - 1] + 1) GF_lb[m] = GF_lb[m - 1] + 1;
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    printf("  Self-proved G_F(2..%d) (%.2fs): ", max_m, dt);
    for (int m = 2; m <= max_m; m++) printf("%d ", GF_lb[m]);
    printf("\n"); fflush(stdout);
}

/* ---------- Patched AVX2-Branchless Unidirectional Prover ---------- */
typedef struct { uint8_t u, v; } EdgeUV;
typedef struct {
    int K, L, max_2sum;
    int g[MAXK];
    uint32_t init_adj[MAXK];
    int edge_cnt[128];
    EdgeUV edge_list[128][16];
    uint64_t edge_mask0, edge_mask1;
    Bits used0;
    int gf_lb[MAXK + 2];
} GapSetData;

typedef struct { int i0, i1, i2; } PrefixTask;
typedef struct {
    const GapSetData *G;
    const PrefixTask *tasks;
    int ntasks;
    pthread_mutex_t mtx;
    int next_task;
    volatile int found;
    int count_all;
    long long total_sols;
    int sol_seq[MAXK];
} SharedSearch;

static inline void update_adj_one(const GapSetData *G, int s, uint32_t *adj) {
    if (s <= G->max_2sum) {
        int cnt = G->edge_cnt[s];
        if (cnt > 0) {
            const EdgeUV *el = G->edge_list[s];
            for (int e = 0; e < cnt; e++) {
                int u = el[e].u, v = el[e].v;
                adj[u] &= ~(1U << v);
                adj[v] &= ~(1U << u);
            }
        }
    }
}
static inline void update_adj_from_nd(const GapSetData *G, const Bits *nd, uint32_t *adj) {
    uint64_t m0 = nd->w[0] & G->edge_mask0;
    while (m0) {
        int b = __builtin_ctzll(m0); m0 &= m0 - 1;
        const EdgeUV *el = G->edge_list[b];
        int cnt = G->edge_cnt[b];
        for (int e = 0; e < cnt; e++) { int u = el[e].u, v = el[e].v; adj[u] &= ~(1U << v); adj[v] &= ~(1U << u); }
    }
    uint64_t m1 = nd->w[1] & G->edge_mask1;
    while (m1) {
        int b = __builtin_ctzll(m1); m1 &= m1 - 1;
        int d = 64 + b;
        const EdgeUV *el = G->edge_list[d];
        int cnt = G->edge_cnt[d];
        for (int e = 0; e < cnt; e++) { int u = el[e].u, v = el[e].v; adj[u] &= ~(1U << v); adj[v] &= ~(1U << u); }
    }
}

static void dfs_patched(SharedSearch *SS, const GapSetData *G, int depth, int first_idx, int last_idx,
                        uint32_t rem, int rem_sum, const Bits *used, const Bits *dist, const Bits *cL,
                        const uint32_t *adj, int *seq, int *marks, long long *loc_nodes, long long *loc_sols) {
    if (!SS->count_all && SS->found) return;
    (*loc_nodes)++;
    int K = G->K;
    int nrem = K - depth;

    if (rem_sum < G->gf_lb[nrem + 1]) return;

    if (nrem == 2) {
        int a = __builtin_ctz(rem);
        int b = __builtin_ctz(rem ^ (1U << a));
        int pairs[2][2] = { {a, b}, {b, a} };
        for (int ip = 0; ip < 2; ip++) {
            int g1 = pairs[ip][0], g2 = pairs[ip][1];
            if (g2 < first_idx) continue;
            if (!((adj[last_idx] >> g1) & 1U)) continue;
            int gv1 = G->g[g1];
            Bits nd1; b_shl7(dist, gv1, &nd1);
            if (b_intersects7(&nd1, used)) continue;
            (*loc_sols)++;
            if (!SS->count_all) {
                seq[depth] = gv1; seq[depth + 1] = G->g[g2];
                pthread_mutex_lock(&SS->mtx);
                if (!SS->found) { SS->found = 1; memcpy(SS->sol_seq, seq, (size_t)K * sizeof(int)); }
                pthread_mutex_unlock(&SS->mtx);
                return;
            }
        }
        return;
    }

    uint32_t valid_ends = rem & (~((1U << (first_idx + 1)) - 1U));
    if (!valid_ends) return;

    uint32_t raw_cands = rem & adj[last_idx];
    if (!raw_cands) return;
    uint32_t cands = 0;
    Bits cand_nd[MAXK];
    int cur_pos = marks[depth];
    int gf_next = G->gf_lb[nrem];
    while (raw_cands) {
        int j = __builtin_ctz(raw_cands); raw_cands &= raw_cands - 1;
        int gj = G->g[j];
        int d_end = rem_sum - gj;
        if (d_end < gf_next || b_get(used, d_end)) continue;
        Bits nd; b_shl7(dist, gj, &nd);
        if (b_get(&nd, d_end) || b_intersects7(&nd, used)) continue;
        int npos = cur_pos + gj, wok = 1;
        for (int i = (depth >= 12 ? depth - 12 : 0); i < depth; i++) {
            if (npos - marks[i] < G->gf_lb[depth + 2 - i]) { wok = 0; break; }
        }
        if (!wok) continue;
        cands |= (1U << j);
        cand_nd[j] = nd;
    }
    if (!cands) return;

    uint32_t deg1_mask = 0, forced_start = 0, deg2_mask = 0;
    int deg1_cnt = 0;
    uint32_t m = rem;
    while (m) {
        int u = __builtin_ctz(m); m &= m - 1;
        uint32_t nb = adj[u] & rem;
        int deg = __builtin_popcount(nb);
        if (deg == 0) return;
        if (deg == 1) {
            deg1_mask |= (1U << u);
            if (++deg1_cnt > 2) return;
            if (u < first_idx) forced_start |= (1U << u);
        } else if (deg == 2 && nrem >= 4) {
            deg2_mask |= (1U << u);
        }
    }
    if (forced_start) {
        if (__builtin_popcount(forced_start) > 1) return;
        cands &= forced_start;
        if (!cands) return;
    } else if (deg1_cnt == 2) {
        cands &= deg1_mask;
        if (!cands) return;
    }

    int pinned_end = -1;
    int final_fixed = 0;
    if (deg1_cnt == 2) {
        final_fixed = 1;
        if (!(cands & (cands - 1))) {
            pinned_end = __builtin_ctz(deg1_mask ^ cands);
            if (pinned_end < first_idx) return;
        }
    } else if (deg1_cnt == 1 && (cands & deg1_mask) == 0) {
        pinned_end = __builtin_ctz(deg1_mask);
        if (pinned_end < first_idx) return;
        final_fixed = 1;
    } else if (!(valid_ends & (valid_ends - 1))) {
        pinned_end = __builtin_ctz(valid_ends);
        final_fixed = 1;
    }

    if (pinned_end >= 0) {
        int ge = G->g[pinned_end];
        if (rem_sum - ge < gf_next) return;
        Bits end_nd; b_shr7(cL, ge, &end_nd);
        if (b_intersects7(&end_nd, used)) return;
        cands &= ~(1U << pinned_end);
        if (!cands) return;
    } else if (nrem == 3) {
        uint32_t ve = valid_ends, good_ve = 0;
        while (ve) {
            int e = __builtin_ctz(ve); ve &= ve - 1;
            int ge = G->g[e];
            if (rem_sum - ge < gf_next) continue;
            Bits end_nd; b_shr7(cL, ge, &end_nd);
            if (!b_intersects7(&end_nd, used)) good_ve |= (1U << e);
        }
        if (!good_ve) return;
        if (!(good_ve & (good_ve - 1))) {
            cands &= ~good_ve;
            if (!cands) return;
        }
    }

    /* PATCHED forced-degree-2 3-sum & 4-sum pruning: MUST exclude pinned_end from d2m! */
    if (nrem >= 4 && deg2_mask) {
        uint32_t forced_int = 0;
        uint32_t d2m = deg2_mask & ~cands;
        if (pinned_end >= 0) d2m &= ~(1U << pinned_end);
        Bits f3_seen; int has_f3 = 0;
        while (d2m) {
            int u = __builtin_ctz(d2m); d2m &= d2m - 1;
            if (u < first_idx || final_fixed) {
                uint32_t nb = adj[u] & rem;
                int v = __builtin_ctz(nb);
                int w = __builtin_ctz(nb ^ (1U << v));
                int s3 = G->g[v] + G->g[u] + G->g[w];
                if (s3 >= rem_sum || b_get(used, s3) || s3 < G->gf_lb[4]) return;
                if (!has_f3) { b_zero(&f3_seen); has_f3 = 1; }
                else if (b_get(&f3_seen, s3)) return;
                b_set(&f3_seen, s3);
                forced_int |= (1U << u);
            }
        }
        if (nrem >= 5 && __builtin_popcount(forced_int) >= 2) {
            uint32_t fm = forced_int;
            while (fm) {
                int u = __builtin_ctz(fm); fm &= fm - 1;
                uint32_t nb_u = adj[u] & rem;
                uint32_t adj_f = nb_u & fm;
                while (adj_f) {
                    int v = __builtin_ctz(adj_f); adj_f &= adj_f - 1;
                    uint32_t nb_v = adj[v] & rem;
                    int w = __builtin_ctz(nb_u ^ (1U << v));
                    int t = __builtin_ctz(nb_v ^ (1U << u));
                    if (t == w) return;
                    int s4 = G->g[t] + G->g[v] + G->g[u] + G->g[w];
                    if (s4 >= rem_sum || b_get(used, s4) || s4 < G->gf_lb[5]) return;
                }
            }
        }
    }

    if (nrem >= 4) {
        uint32_t vis = cands, front = cands;
        while (front) {
            int u = __builtin_ctz(front); front &= front - 1;
            uint32_t nxt = (adj[u] & rem) & ~vis;
            vis |= nxt; front |= nxt;
        }
        if (vis != rem) return;
    }

    while (cands) {
        int j = __builtin_ctz(cands); cands &= cands - 1;
        int gj = G->g[j];
        int d_end = rem_sum - gj;
        Bits nused, ndist, ncL;
        b_or7(used, &cand_nd[j], &nused);
        b_set(&nused, d_end);
        ndist = cand_nd[j]; b_set(&ndist, gj);
        ncL = *cL; b_set(&ncL, d_end);
        uint32_t nadj[MAXK]; memcpy(nadj, adj, (size_t)K * sizeof(uint32_t));
        update_adj_from_nd(G, &cand_nd[j], nadj);
        if (nrem >= 4) update_adj_one(G, d_end, nadj);
        seq[depth] = gj;
        marks[depth + 1] = cur_pos + gj;
        dfs_patched(SS, G, depth + 1, first_idx, j, rem ^ (1U << j), d_end,
                    &nused, &ndist, &ncL, nadj, seq, marks, loc_nodes, loc_sols);
        if (!SS->count_all && SS->found) return;
    }
}

typedef struct { SharedSearch *SS; int tid; long long nodes; long long sols; } WorkerArg;
static void *avx_worker(void *arg) {
    WorkerArg *W = (WorkerArg *)arg;
    SharedSearch *SS = W->SS; const GapSetData *G = SS->G;
    int K = G->K, L = G->L;
    uint32_t all = (1U << K) - 1U;
    long long loc_nodes = 0, loc_sols = 0;
    int seq[MAXK], marks[MAXK + 1];

    while (SS->count_all || !SS->found) {
        pthread_mutex_lock(&SS->mtx);
        int ti = SS->next_task++;
        if (!SS->count_all && SS->ntasks >= 500 && ti > 0 && ti % (SS->ntasks / 10) == 0 && ti < SS->ntasks) {
            printf("    [Patched %d/%d (%.0f%%), t%d_nodes=%.2fM]\n",
                   ti, SS->ntasks, 100.0 * ti / SS->ntasks, W->tid, loc_nodes / 1e6);
            fflush(stdout);
        }
        pthread_mutex_unlock(&SS->mtx);
        if (ti >= SS->ntasks) break;

        int i0 = SS->tasks[ti].i0, i1 = SS->tasks[ti].i1, i2 = SS->tasks[ti].i2;
        int g0 = G->g[i0], g1 = G->g[i1], g2 = G->g[i2];
        int p1 = g0, p2 = g0 + g1, p3 = g0 + g1 + g2;
        Bits used = G->used0;
        int init_diffs[7] = { L, L - p1, L - p2, L - p3, p2, g1 + g2, p3 };
        int ok = 1;
        for (int i = 0; i < 7; i++) {
            if (init_diffs[i] <= 0 || b_get(&used, init_diffs[i])) { ok = 0; break; }
            b_set(&used, init_diffs[i]);
        }
        if (!ok) continue;
        if (p2 < G->gf_lb[3] || (g1 + g2) < G->gf_lb[3] || p3 < G->gf_lb[4]) continue;

        Bits dist; b_zero(&dist); b_set(&dist, g2); b_set(&dist, g1 + g2); b_set(&dist, p3);
        Bits cL;   b_zero(&cL);   b_set(&cL, L); b_set(&cL, L - p1); b_set(&cL, L - p2); b_set(&cL, L - p3);
        uint32_t adj[MAXK]; memcpy(adj, G->init_adj, (size_t)K * sizeof(uint32_t));
        for (int i = 0; i < 7; i++) update_adj_one(G, init_diffs[i], adj);

        seq[0] = g0; seq[1] = g1; seq[2] = g2;
        marks[0] = 0; marks[1] = p1; marks[2] = p2; marks[3] = p3;
        uint32_t rem = all ^ (1U << i0) ^ (1U << i1) ^ (1U << i2);
        dfs_patched(SS, G, 3, i0, i2, rem, L - p3, &used, &dist, &cL, adj, seq, marks, &loc_nodes, &loc_sols);
    }
    W->nodes = loc_nodes;
    W->sols = loc_sols;
    return NULL;
}

static long long solve_gap_set(const int *is_forb, int N, const int *gaps, int K, int L,
                               const int *gf_lb, int count_all, int *sol_seq_out, long long *nodes_out) {
    assert(L < NW * 64);
    assert(gaps[K - 1] < 64);
    GapSetData G; memset(&G, 0, sizeof(G));
    G.K = K; G.L = L;
    for (int m = 0; m <= MAXK + 1; m++) G.gf_lb[m] = gf_lb[m];
    for (int i = 0; i < K; i++) G.g[i] = gaps[i];
    G.max_2sum = G.g[K - 1] + G.g[K - 2];
    assert(G.max_2sum < 128);
    b_zero(&G.used0);
    for (int d = 1; d < N; d++) if (is_forb[d]) b_set(&G.used0, d);
    for (int i = 0; i < K; i++) b_set(&G.used0, G.g[i]);
    for (int i = 0; i < K; i++) for (int j = i + 1; j < K; j++) {
        int sm = G.g[i] + G.g[j];
        if (sm <= L && !b_get(&G.used0, sm)) {
            G.init_adj[i] |= (1U << j); G.init_adj[j] |= (1U << i);
            int c = G.edge_cnt[sm];
            assert(c < 16);
            G.edge_list[sm][c].u = (uint8_t)i; G.edge_list[sm][c].v = (uint8_t)j; G.edge_cnt[sm] = c + 1;
            if (sm < 64) G.edge_mask0 |= (1ULL << sm); else G.edge_mask1 |= (1ULL << (sm - 64));
        }
    }
    PrefixTask *tasks = (PrefixTask *)malloc((size_t)K * K * K * sizeof(PrefixTask));
    int ntasks = 0;
    for (int i0 = 0; i0 < K - 1; i0++)
        for (int i1 = 0; i1 < K; i1++) if (i1 != i0 && ((G.init_adj[i0] >> i1) & 1U))
            for (int i2 = 0; i2 < K; i2++) if (i2 != i0 && i2 != i1 && ((G.init_adj[i1] >> i2) & 1U))
                tasks[ntasks++] = (PrefixTask){i0, i1, i2};

    SharedSearch SS; memset(&SS, 0, sizeof(SS));
    SS.G = &G; SS.tasks = tasks; SS.ntasks = ntasks; SS.count_all = count_all;
    pthread_mutex_init(&SS.mtx, NULL);
    pthread_t th[N_THREADS]; WorkerArg wa[N_THREADS];
    for (int t = 0; t < N_THREADS; t++) { wa[t].SS = &SS; wa[t].tid = t; wa[t].nodes = 0; wa[t].sols = 0; pthread_create(&th[t], NULL, avx_worker, &wa[t]); }
    long long tot_nodes = 0, tot_sols = 0;
    for (int t = 0; t < N_THREADS; t++) { pthread_join(th[t], NULL); tot_nodes += wa[t].nodes; tot_sols += wa[t].sols; }
    pthread_mutex_destroy(&SS.mtx); free(tasks);
    if (nodes_out) *nodes_out = tot_nodes;
    if (SS.found && sol_seq_out) memcpy(sol_seq_out, SS.sol_seq, (size_t)K * sizeof(int));
    return count_all ? tot_sols : (SS.found ? 1 : 0);
}

/* ---------- Independent Zero-Pruning Brute-Force Reference Counter ---------- */
static int BF_K, BF_G[16], BF_marks[17];
static Bits BF_used0;
static long long BF_sols;
static void bf_dfs(int depth, int first_idx, uint32_t rem, Bits used) {
    if (depth == BF_K) { BF_sols++; return; }
    int cur = BF_marks[depth];
    uint32_t m = rem;
    while (m) {
        int i = __builtin_ctz(m); m &= m - 1;
        if (depth == BF_K - 1 && i < first_idx) continue;
        int nx = cur + BF_G[i];
        Bits nu = used; int ok = 1;
        for (int p = 0; p <= depth; p++) {
            int d = nx - BF_marks[p];
            if (b_get(&nu, d)) { ok = 0; break; }
            b_set(&nu, d);
        }
        if (!ok) continue;
        BF_marks[depth + 1] = nx;
        bf_dfs(depth + 1, (depth == 0) ? i : first_idx, rem ^ (1U << i), nu);
    }
}
static long long brute_count_rulers(const int *is_forb, int N, const int *gaps, int K) {
    BF_K = K; for (int i = 0; i < K; i++) BF_G[i] = gaps[i];
    b_zero(&BF_used0); for (int d = 1; d < N; d++) if (is_forb[d]) b_set(&BF_used0, d);
    BF_marks[0] = 0; BF_sols = 0;
    bf_dfs(0, 0, (1U << K) - 1U, BF_used0);
    return BF_sols;
}

static int G_sets[256][MAXK], G_setL[256], G_nsets = 0;
static int G_avail[512], G_navail = 0, G_cur_set[MAXK];
static void gen_gap_sets_rec(int start, int picked, int K, int cur_sum, int max_sum) {
    if (picked == K) {
        if (G_nsets < 256) { memcpy(G_sets[G_nsets], G_cur_set, (size_t)K * sizeof(int)); G_setL[G_nsets] = cur_sum; G_nsets++; }
        return;
    }
    int need = K - picked;
    if (start + need > G_navail) return;
    int min_add = 0; for (int i = 0; i < need; i++) min_add += G_avail[start + i];
    if (cur_sum + min_add > max_sum) return;
    for (int i = start; i <= G_navail - need; i++) {
        int ma = 0; for (int j = 0; j < need; j++) ma += G_avail[i + j];
        if (cur_sum + ma > max_sum) break;
        G_cur_set[picked] = G_avail[i];
        gen_gap_sets_rec(i + 1, picked + 1, K, cur_sum + G_avail[i], max_sum);
    }
}

static int run_fejer_target(int N, int gf_max_m) {
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    int is_forb[1024], F[64];
    int s = build_fejer_F(N, F, is_forb, N);
    int smin = 0, B = gap_bound(N, is_forb, &smin);
    int K = B - 1, slack = (N - 1) - smin;
    G_navail = 0; for (int d = 1; d < N; d++) if (!is_forb[d]) G_avail[G_navail++] = d;
    G_nsets = 0; gen_gap_sets_rec(0, 0, K, 0, N - 1);
    printf("\n=== N=%d (s=%d, B=%d, K=%d, smin=%d, slack=%d, #gap_sets=%d) ===\n  F = {", N, s, B, K, smin, slack, G_nsets);
    for (int i = 0; i < s; i++) printf("%d%s", F[i], (i + 1 < s) ? "," : "}\n");
    compute_GF_table(is_forb, gf_max_m, N - 1);

    long long grand_nodes = 0;
    int any_found = 0;
    for (int iset = 0; iset < G_nsets && !any_found; iset++) {
        struct timespec ts0, ts1; clock_gettime(CLOCK_MONOTONIC, &ts0);
        int sol_seq[MAXK]; long long tot_nodes = 0;
        long long res = solve_gap_set(is_forb, N, G_sets[iset], K, G_setL[iset], GF_lb, 0, sol_seq, &tot_nodes);
        grand_nodes += tot_nodes;
        clock_gettime(CLOCK_MONOTONIC, &ts1);
        double dts = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
        if (res > 0) {
            any_found = 1;
            int marks[MAXK + 1]; marks[0] = 0;
            for (int i = 0; i < K; i++) marks[i + 1] = marks[i] + sol_seq[i];
            int ok = verify_ruler(N, K + 1, marks, is_forb);
            printf("  >>> Gap set %d/%d (L=%d): FOUND h_Fej(%d)=%d [VERIFY=%s] | nodes=%.2fM | %.3fs (%dT) <<<\n",
                   iset + 1, G_nsets, G_setL[iset], N, B, ok ? "PASS" : "FAIL", tot_nodes / 1e6, dts, N_THREADS);
        } else {
            printf("  >>> Gap set %d/%d (L=%d, top3=%d,%d,%d): UNSAT | nodes=%lld (%.2fM) | %.3fs (%dT, %.2fM/s) <<<\n",
                   iset + 1, G_nsets, G_setL[iset], G_sets[iset][K-3], G_sets[iset][K-2], G_sets[iset][K-1],
                   tot_nodes, tot_nodes / 1e6, dts, N_THREADS, tot_nodes / (dts * 1e6));
        }
        fflush(stdout);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    if (!any_found) {
        printf("  *** N=%d ALL %d/%d GAP SETS PROVED UNSAT (PATCHED)! h_Fej(%d) <= %d | total=%lld (%.2fM) | %.2fs (%dT) ***\n",
               N, G_nsets, G_nsets, N, B - 1, grand_nodes, grand_nodes / 1e6, dt, N_THREADS);
    }
    return any_found;
}

static void mandatory_brute_regression(void) {
    printf("=== 1. MANDATORY FULL-RULER-COUNT BRUTE-FORCE REGRESSION SUITE ===\n");
    int is_forb[512], F[64];
    /* Test A: F420 K=10 L=152 (unpatched dropped 121/7728!) */
    build_fejer_F(420, F, is_forb, 420);
    compute_GF_table(is_forb, 11, 200);
    int g420_10[10] = {7,10,12,14,15,16,18,19,20,21};
    long long bf10 = brute_count_rulers(is_forb, 420, g420_10, 10);
    long long pt10 = solve_gap_set(is_forb, 420, g420_10, 10, 152, GF_lb, 1, NULL, NULL);
    printf("  F420 K=10 L=152: brute=%lld, patched=%lld -> %s\n", bf10, pt10, (bf10 == pt10 && bf10 == 7728) ? "EXACT PASS" : "FAIL!");
    if (bf10 != pt10 || bf10 != 7728) exit(1);

    /* Test B: F420 K=11 L=174 (unpatched dropped 80/7486!) */
    int g420_11[11] = {7,10,12,14,15,16,18,19,20,21,22};
    long long bf11 = brute_count_rulers(is_forb, 420, g420_11, 11);
    long long pt11 = solve_gap_set(is_forb, 420, g420_11, 11, 174, GF_lb, 1, NULL, NULL);
    printf("  F420 K=11 L=174: brute=%lld, patched=%lld -> %s\n", bf11, pt11, (bf11 == pt11 && bf11 == 7486) ? "EXACT PASS" : "FAIL!");
    if (bf11 != pt11 || bf11 != 7486) exit(1);

    /* Test C: F380 K=10 L=142 */
    build_fejer_F(380, F, is_forb, 380);
    compute_GF_table(is_forb, 11, 200);
    int g380_10[10] = {6,9,11,13,14,15,17,18,19,20};
    long long bf380 = brute_count_rulers(is_forb, 380, g380_10, 10);
    long long pt380 = solve_gap_set(is_forb, 380, g380_10, 10, 142, GF_lb, 1, NULL, NULL);
    printf("  F380 K=10 L=142: brute=%lld, patched=%lld -> %s\n", bf380, pt380, (bf380 == pt380) ? "EXACT PASS" : "FAIL!");
    if (bf380 != pt380) exit(1);

    printf("\n=== 2. MANDATORY SANITY BENCHMARKS (N=234, 274 FOUND; N=296, 323 UNSAT) ===\n");
    if (run_fejer_target(234, 12) != 1) { printf("FATAL N=234!\n"); exit(1); }
    if (run_fejer_target(274, 13) != 1) { printf("FATAL N=274!\n"); exit(1); }
    if (run_fejer_target(296, 13) != 0) { printf("FATAL N=296!\n"); exit(1); }
    if (run_fejer_target(323, 14) != 0) { printf("FATAL N=323!\n"); exit(1); }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *mode = (argc >= 2) ? argv[1] : "both";
    printf("=== PATCHED 12-THREAD FEJER-BAN EXACT PROVER (mode=%s) ===\n", mode);
    mandatory_brute_regression();
    if (!strcmp(mode, "selftest")) return 0;
    if (!strcmp(mode, "420") || !strcmp(mode, "both")) run_fejer_target(420, 14);
    if (!strcmp(mode, "447") || !strcmp(mode, "both")) run_fejer_target(447, 15);
    return 0;
}
