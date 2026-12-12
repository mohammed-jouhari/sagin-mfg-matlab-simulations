#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef REAL
#define REAL double
#endif
#define NQMAX 512
#define KMAX 4

static long long flops = 0;

typedef struct {
    int Nq, Nt, K;
    REAL dt, dq, lambda, sigma, wq, wT;
    REAL b[KMAX];
    REAL *a;
    REAL *umax;
} Prob;

typedef struct {
    REAL V[NQMAX], Vn[NQMAX], p[NQMAX], u[KMAX][NQMAX], drift[NQMAX];
    REAL lo[NQMAX], di[NQMAX], up[NQMAX], rhs[NQMAX], cp[NQMAX];
} Work;

static REAL clip(REAL x, REAL lo, REAL hi) { flops += 2; return x < lo ? lo : (x > hi ? hi : x); }

static void hjb_step(const Prob *P, Work *w, int n)
{
    const int Nq = P->Nq, K = P->K;
    const REAL dq = P->dq, inv2dq = (REAL)0.5 / dq, invdq = (REAL)1 / dq;
    const REAL D = (REAL)0.5 * P->sigma * P->sigma / (dq * dq);
    const REAL invdt = (REAL)1 / P->dt;
    int j, k;

    w->p[0] = 0;
    for (j = 1; j < Nq - 1; j++) w->p[j] = (w->V[j + 1] - w->V[j - 1]) * inv2dq;
    w->p[Nq - 1] = (w->V[Nq - 1] - w->V[Nq - 2]) * invdq;
    flops += 2 * (Nq - 1);

    for (k = 0; k < K; k++) {
        const REAL ak = P->a[n + P->Nt * k], ib = (REAL)1 / P->b[k], um = P->umax[n + P->Nt * k];
        for (j = 0; j < Nq; j++) w->u[k][j] = clip((w->p[j] - ak) * ib, 0, um);
        flops += 2 * Nq;
    }
    for (j = 0; j < Nq; j++) {
        REAL s = 0;
        for (k = 0; k < K; k++) s += w->u[k][j];
        w->drift[j] = P->lambda - s;
    }
    flops += (long long)(K + 1) * Nq;

    for (j = 0; j < Nq; j++) {
        REAL dr = w->drift[j];
        REAL r_up = (dr > 0 ? dr : 0) * invdq + D;
        REAL r_dn = (dr < 0 ? -dr : 0) * invdq + D;
        if (j == Nq - 1) r_up = 0;
        if (j == 0) r_dn = 0;
        w->di[j] = invdt + r_up + r_dn;
        w->up[j] = -r_up;
        w->lo[j] = -r_dn;

        REAL L = P->wq * (dq * j);
        for (k = 0; k < K; k++) {
            REAL uk = w->u[k][j];
            L += uk * (P->a[n + P->Nt * k] + (REAL)0.5 * P->b[k] * uk);
        }
        w->rhs[j] = w->V[j] * invdt + L;
        flops += 12 + 5 * K;
    }

    w->cp[0] = w->up[0] / w->di[0];
    w->Vn[0] = w->rhs[0] / w->di[0];
    for (j = 1; j < Nq; j++) {
        REAL m = (REAL)1 / (w->di[j] - w->lo[j] * w->cp[j - 1]);
        w->cp[j] = w->up[j] * m;
        w->Vn[j] = (w->rhs[j] - w->lo[j] * w->Vn[j - 1]) * m;
    }
    for (j = Nq - 2; j >= 0; j--) w->Vn[j] -= w->cp[j] * w->Vn[j + 1];
    flops += 2 + 7 * (Nq - 1) + 2 * (Nq - 1);
    memcpy(w->V, w->Vn, sizeof(REAL) * Nq);
}

static double *read_bin(const char *f, size_t *n)
{
    FILE *fp = fopen(f, "rb");
    if (!fp) { perror(f); exit(1); }
    fseek(fp, 0, SEEK_END); *n = ftell(fp) / sizeof(double); rewind(fp);
    double *x = malloc(*n * sizeof(double));
    if (fread(x, sizeof(double), *n, fp) != *n) { fprintf(stderr, "read error\n"); exit(1); }
    fclose(fp);
    return x;
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: %s in.bin ref.bin [reps] [out.bin]\n", argv[0]); return 1; }
    size_t nin, nref;
    double *in = read_bin(argv[1], &nin), *ref = read_bin(argv[2], &nref);
    int reps = argc > 3 ? atoi(argv[3]) : 1;
    Prob P;
    P.Nq = (int)in[0]; P.Nt = (int)in[1]; P.K = (int)in[2];
    P.dt = in[3]; P.dq = in[4]; P.lambda = in[5]; P.sigma = in[6]; P.wq = in[7]; P.wT = in[8];
    for (int k = 0; k < P.K; k++) P.b[k] = in[9 + k];
    const int Nt = P.Nt, Nq = P.Nq, K = P.K;
    P.a = malloc(sizeof(REAL) * Nt * K); P.umax = malloc(sizeof(REAL) * Nt * K);
    for (int i = 0; i < Nt * K; i++) { P.a[i] = in[9 + K + i]; P.umax[i] = in[9 + K + Nt * K + i]; }

    const double *Uref = ref, *Vref = ref + (size_t)Nt * Nq * K;

    static Work w;
    float *Uout = malloc(sizeof(float) * Nt * Nq * K);
    double errU = 0, errV = 0;
    clock_t t0 = clock();
    for (int r = 0; r < reps; r++) {
        flops = 0;
        for (int j = 0; j < Nq; j++) w.V[j] = P.wT * (P.dq * j);
        for (int n = Nt - 1; n >= 0; n--) {
            hjb_step(&P, &w, n);
            if (r == 0) {
                for (int k = 0; k < K; k++)
                    for (int j = 0; j < Nq; j++) {
                        double e = fabs((double)w.u[k][j] - Uref[n + (size_t)Nt * (j + (size_t)Nq * k)]);
                        if (e > errU) errU = e;
                        Uout[n + (size_t)Nt * (j + (size_t)Nq * k)] = (float)w.u[k][j];
                    }
                for (int j = 0; j < Nq; j++) {
                    double e = fabs((double)w.V[j] - Vref[j + (size_t)Nq * n]);
                    if (e > errV) errV = e;
                }
            }
        }
    }
    double sec = (double)(clock() - t0) / CLOCKS_PER_SEC / reps;
    printf("precision=%s  Nq=%d Nt=%d K=%d\n", sizeof(REAL) == 4 ? "single" : "double", Nq, Nt, K);
    printf("flops per sweep = %lld (%.2f per grid point and tier)\n", flops, (double)flops / ((double)Nt * Nq * K));
    printf("time per sweep  = %.3f ms (this machine, one core)\n", 1e3 * sec);
    printf("working memory  = %zu bytes (sweep) + %zu bytes (price and limit paths)\n",
           sizeof(REAL) * (size_t)(9 + K) * Nq, sizeof(REAL) * (size_t)2 * Nt * K);
    printf("max |u - u_ref| = %.3e Mbit/s,  max |V - V_ref| = %.3e c.u.\n", errU, errV);

    {
        const int C = 25, NB = (Nt + C - 1) / C;
        static REAL ck[64][NQMAX], blk[64][NQMAX];
        long long f0 = flops; flops = 0;
        for (int j = 0; j < Nq; j++) w.V[j] = P.wT * (P.dq * j);
        for (int n = Nt - 1; n >= 0; n--) {
            if ((n + 1) % C == 0 || n == Nt - 1) memcpy(ck[(n + 1) / C], w.V, sizeof(REAL) * Nq);
            hjb_step(&P, &w, n);
        }
        double errC = 0;
        for (int bI = 0; bI < NB; bI++) {
            int n0 = bI * C, n1 = (n0 + C < Nt ? n0 + C : Nt);
            if (n1 == Nt) for (int j = 0; j < Nq; j++) w.V[j] = P.wT * (P.dq * j);
            else memcpy(w.V, ck[n1 / C], sizeof(REAL) * Nq);
            for (int n = n1 - 1; n >= n0; n--) {
                hjb_step(&P, &w, n);
                for (int k = 0; k < K; k++) for (int j = 0; j < Nq; j++) {
                    double e = fabs((double)w.u[k][j] - (double)Uout[n + (size_t)Nt * (j + (size_t)Nq * k)]);
                    if (e > errC) errC = e;
                }
                memcpy(blk[n - n0], w.p, sizeof(REAL) * Nq);
            }
        }
        printf("checkpointing C=%d: flops = %lld, stored values = %d (%zu bytes), max |u - u_full| = %.2e\n",
               C, flops, (NB + C) * Nq, sizeof(REAL) * (size_t)(NB + C) * Nq, errC);
        flops = f0;
    }
    if (argc > 4) { FILE *fo = fopen(argv[4], "wb"); fwrite(Uout, sizeof(float), (size_t)Nt * Nq * K, fo); fclose(fo); }
    return 0;
}
