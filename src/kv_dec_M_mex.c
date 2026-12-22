#include "mex.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define MAX_Q 64

typedef struct {
    int q;
    int nfull;
    int exp_tab[256];
    int log_tab[MAX_Q];
    unsigned char mul_tab[MAX_Q][MAX_Q];
    unsigned char inv_tab[MAX_Q];
} GF;

static void init_gf(GF *gf, int q, int prim) {
    int i, a, b, e = 1;
    gf->q = q;
    gf->nfull = q - 1;
    for (i = 0; i < q; i++) gf->log_tab[i] = -1;
    for (i = 0; i < q - 1; i++) {
        gf->exp_tab[i] = e;
        gf->log_tab[e] = i;
        e <<= 1;
        if (e >= q) e ^= prim;
    }
    for (i = q - 1; i < 2 * q + 2; i++) {
        gf->exp_tab[i] = gf->exp_tab[i - (q - 1)];
    }
    memset(gf->mul_tab, 0, sizeof(gf->mul_tab));
    for (a = 1; a < q; a++) {
        for (b = 1; b < q; b++) {
            gf->mul_tab[a][b] = (unsigned char)gf->exp_tab[gf->log_tab[a] + gf->log_tab[b]];
        }
    }
    gf->inv_tab[0] = 0;
    for (a = 1; a < q; a++) {
        int idx = (gf->nfull - gf->log_tab[a]) % gf->nfull;
        if (idx < 0) idx += gf->nfull;
        gf->inv_tab[a] = (unsigned char)gf->exp_tab[idx];
    }
}

static int mod_pos(int a, int m) {
    int r = a % m;
    return (r < 0) ? (r + m) : r;
}

static unsigned char gf_polyval(const GF *gf, const unsigned char *p, int len, int x) {
    unsigned char y = 0;
    int i;
    for (i = len - 1; i >= 0; i--) {
        y = gf->mul_tab[y][x] ^ p[i];
    }
    return y;
}

typedef struct {
    int D;      /* rows */
    int B1;     /* cols */
    unsigned char *data; /* D * B1, col-major: data[r + c*D] */
} Poly2D;

static Poly2D poly_alloc(int D, int B1) {
    Poly2D P;
    P.D = D;
    P.B1 = B1;
    P.data = (unsigned char *)mxCalloc((size_t)(D * B1 > 0 ? D * B1 : 1), sizeof(unsigned char));
    return P;
}

static void poly_free(Poly2D *P) {
    if (P->data) {
        mxFree(P->data);
        P->data = NULL;
    }
}

static Poly2D yshift(const GF *gf, const Poly2D *Q, int a) {
    int D = Q->D;
    int B1 = Q->B1;
    int B = B1 - 1;
    Poly2D Q2 = poly_alloc(D + B, B1);
    int j, b, t, r;
    for (j = 0; j <= B; j++) {
        for (b = j; b <= B; b++) {
            if (((b & j) != j)) continue; /* nchoosek(b,j) mod 2 == 0 */
            unsigned char pw = 1;
            for (t = 0; t < b - j; t++) pw = gf->mul_tab[pw][a];
            if (pw != 0 || b == j) {
                const unsigned char *qcol = Q->data + b * D;
                unsigned char *dst = Q2.data + j * (D + B) + j;
                for (r = 0; r < D; r++) {
                    dst[r] ^= gf->mul_tab[qcol[r]][pw];
                }
            }
        }
    }
    return Q2;
}

static Poly2D xdivide(const Poly2D *Q, int *empty) {
    int D = Q->D;
    int B1 = Q->B1;
    int j, r, e = 1000000000;
    Poly2D Q3;
    *empty = 1;
    for (j = 0; j < B1; j++) {
        const unsigned char *qcol = Q->data + j * D;
        for (r = 0; r < D; r++) {
            if (qcol[r] != 0) {
                if (r < e) e = r;
                break;
            }
        }
    }
    if (e == 1000000000) {
        Q3.D = 0; Q3.B1 = 0; Q3.data = NULL;
        return Q3;
    }
    *empty = 0;
    Q3 = poly_alloc(D, B1);
    if (e < D) {
        for (j = 0; j < B1; j++) {
            memcpy(Q3.data + j * D, Q->data + j * D + e, (size_t)(D - e));
        }
    }
    return Q3;
}

static void conv_trunc(const GF *gf, const unsigned char *a, int n1,
                       const unsigned char *b, int n2, unsigned char *c, int L) {
    int j, i;
    memset(c, 0, (size_t)L);
    for (j = 0; j < n2; j++) {
        unsigned char bj = b[j];
        if (bj == 0) continue;
        if (j >= L) break;
        int lim = L - j;
        if (n1 < lim) lim = n1;
        for (i = 0; i < lim; i++) {
            c[j + i] ^= gf->mul_tab[a[i]][bj];
        }
    }
}

static int check_root(const GF *gf, const Poly2D *Qm, const unsigned char *fc, int k) {
    int B = Qm->B1;
    int D = Qm->D;
    int L = D + k;
    int b, i;
    unsigned char *fb_prev = (unsigned char *)mxCalloc((size_t)L, 1);
    unsigned char *fb_curr = (unsigned char *)mxCalloc((size_t)L, 1);
    unsigned char *R = (unsigned char *)mxCalloc((size_t)L, 1);
    unsigned char *tmp = (unsigned char *)mxCalloc((size_t)L, 1);

    fb_prev[0] = 1;
    conv_trunc(gf, Qm->data, D, fb_prev, 1, tmp, L);
    for (i = 0; i < L; i++) R[i] ^= tmp[i];

    for (b = 1; b < B; b++) {
        int len_prev = (b == 1) ? 1 : L;
        conv_trunc(gf, fb_prev, len_prev, fc, k, fb_curr, L);
        memcpy(fb_prev, fb_curr, (size_t)L);
        conv_trunc(gf, Qm->data + b * D, D, fb_curr, L, tmp, L);
        for (i = 0; i < L; i++) R[i] ^= tmp[i];
    }
    int ok = 1;
    for (i = 0; i < L; i++) {
        if (R[i] != 0) { ok = 0; break; }
    }
    mxFree(fb_prev);
    mxFree(fb_curr);
    mxFree(R);
    mxFree(tmp);
    return ok;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    if (nrhs < 5) {
        mexErrMsgIdAndTxt("kv_dec_M_mex:args", "Expected 5 inputs: (G, n, k, Pi, M)");
    }
    int n = (int)mxGetScalar(prhs[1]);
    int k = (int)mxGetScalar(prhs[2]);
    const double *Pi = mxGetPr(prhs[3]);
    const double *M  = mxGetPr(prhs[4]);
    int q = (int)mxGetN(prhs[3]);

    GF gf;
    init_gf(&gf, q, 37);

    int i, j, u, v, c, r;
    int nCond = 0;
    for (i = 0; i < n; i++) {
        for (j = 0; j < q; j++) {
            int mm = (int)M[i + j * n];
            if (mm > 0) nCond += mm * (mm + 1) / 2;
        }
    }

    if (nCond == 0) {
        plhs[0] = mxCreateDoubleMatrix(0, 0, mxREAL);
        if (nlhs > 1) plhs[1] = mxCreateDoubleMatrix(0, n, mxREAL);
        if (nlhs > 2) plhs[2] = mxCreateDoubleMatrix(1, 0, mxREAL);
        return;
    }

    int D = 0;
    while (1) {
        int bmax = D / (k - 1);
        int cnt = 0;
        int b;
        for (b = 0; b <= bmax; b++) {
            int t = D - (k - 1) * b + 1;
            if (t > 0) cnt += t;
        }
        if (cnt >= nCond + 2) break;
        D++;
    }

    int bmax = D / (k - 1);
    int maxMono = (D + 1) * (bmax + 1);
    int *A = (int *)mxMalloc((size_t)maxMono * sizeof(int));
    int *B = (int *)mxMalloc((size_t)maxMono * sizeof(int));
    int nMono = 0;
    for (int b = 0; b <= bmax; b++) {
        for (int a = 0; a <= D - (k - 1) * b; a++) {
            A[nMono] = a;
            B[nMono] = b;
            nMono++;
        }
    }

    unsigned char *R = (unsigned char *)mxCalloc((size_t)nCond * (size_t)nMono, 1);
    int row = 0;
    for (i = 0; i < n; i++) {
        for (j = 0; j < q; j++) {
            int mm = (int)M[i + j * n];
            if (mm <= 0) continue;
            int yv = j;
            int log_yv = (yv > 0) ? gf.log_tab[yv] : 0;
            for (u = 0; u < mm; u++) {
                for (v = 0; v < mm - u; v++) {
                    unsigned char *Rrow = R + (size_t)row * (size_t)nMono;
                    for (int m = 0; m < nMono; m++) {
                        int am = A[m];
                        int bm = B[m];
                        if (am < u || ((am & u) != u)) continue;
                        unsigned char c2;
                        if (yv == 0) {
                            if (bm != v) continue;
                            c2 = 1;
                        } else {
                            if (bm < v || ((bm & v) != v)) continue;
                            c2 = (unsigned char)gf.exp_tab[mod_pos((bm - v) * log_yv, gf.nfull)];
                        }
                        unsigned char c1 = (unsigned char)gf.exp_tab[mod_pos((am - u) * i, gf.nfull)];
                        Rrow[m] = gf.mul_tab[c1][c2];
                    }
                    row++;
                }
            }
        }
    }

    int nR = nCond, nC = nMono;
    int rowp = 0;
    int *pivCol = (int *)mxMalloc((size_t)nR * sizeof(int));
    unsigned char *isPiv = (unsigned char *)mxCalloc((size_t)nC, 1);
    unsigned char *tmpRow = (unsigned char *)mxMalloc((size_t)nC);

    for (c = 0; c < nC && rowp < nR; c++) {
        int idx = -1;
        for (r = rowp; r < nR; r++) {
            if (R[(size_t)r * nC + c] != 0) { idx = r; break; }
        }
        if (idx < 0) continue;
        if (idx != rowp) {
            memcpy(tmpRow, R + (size_t)rowp * nC, (size_t)nC);
            memcpy(R + (size_t)rowp * nC, R + (size_t)idx * nC, (size_t)nC);
            memcpy(R + (size_t)idx * nC, tmpRow, (size_t)nC);
        }
        unsigned char *prow = R + (size_t)rowp * nC;
        if (prow[c] != 1) {
            unsigned char invv = gf.inv_tab[prow[c]];
            for (int col = c; col < nC; col++) {
                prow[col] = gf.mul_tab[invv][prow[col]];
            }
        }
        for (r = 0; r < nR; r++) {
            if (r == rowp) continue;
            unsigned char *rrow = R + (size_t)r * nC;
            unsigned char f = rrow[c];
            if (f != 0) {
                const unsigned char *mt = gf.mul_tab[f];
                for (int col = c; col < nC; col++) {
                    rrow[col] ^= mt[prow[col]];
                }
            }
        }
        pivCol[rowp] = c;
        isPiv[c] = 1;
        rowp++;
    }

    int nFree = nC - rowp;
    if (nFree <= 0) {
        mxFree(A); mxFree(B); mxFree(R); mxFree(pivCol); mxFree(isPiv); mxFree(tmpRow);
        plhs[0] = mxCreateDoubleMatrix(0, 0, mxREAL);
        if (nlhs > 1) plhs[1] = mxCreateDoubleMatrix(0, n, mxREAL);
        if (nlhs > 2) plhs[2] = mxCreateDoubleMatrix(1, 0, mxREAL);
        return;
    }

    int *freeCols = (int *)mxMalloc((size_t)nFree * sizeof(int));
    int nf = 0;
    for (c = 0; c < nC; c++) {
        if (!isPiv[c]) freeCols[nf++] = c;
    }

    unsigned char *bestx = (unsigned char *)mxCalloc((size_t)nC, 1);
    unsigned char *x = (unsigned char *)mxCalloc((size_t)nC, 1);
    int bestw = 1000000000;

    for (int fi = 0; fi < nFree; fi++) {
        int ff = freeCols[fi];
        memset(x, 0, (size_t)nC);
        x[ff] = 1;
        for (r = rowp - 1; r >= 0; r--) {
            /* In reduced row echelon form, x is only non-zero at ff among freeCols! */
            unsigned char val = R[(size_t)r * nC + ff];
            x[pivCol[r]] = val;
        }
        int w = -1;
        for (int m = 0; m < nC; m++) {
            if (x[m] != 0) {
                int wm = A[m] + (k - 1) * B[m];
                if (wm > w) w = wm;
            }
        }
        if (w < bestw) {
            bestw = w;
            memcpy(bestx, x, (size_t)nC);
        }
    }

    Poly2D Qm = poly_alloc(D + 1, bmax + 1);
    for (int m = 0; m < nMono; m++) {
        Qm.data[A[m] + B[m] * (D + 1)] = bestx[m];
    }

    mxFree(A); mxFree(B); mxFree(R); mxFree(pivCol); mxFree(isPiv); mxFree(tmpRow);
    mxFree(freeCols); mxFree(bestx); mxFree(x);

    /* Roth-Ruckenstein root finding */
    Poly2D *br = (Poly2D *)mxCalloc(256, sizeof(Poly2D));
    unsigned char *fc = (unsigned char *)mxCalloc(256 * (size_t)k, 1);
    Poly2D *nbr = (Poly2D *)mxCalloc(256 * (size_t)q, sizeof(Poly2D));
    unsigned char *nfc = (unsigned char *)mxCalloc(256 * (size_t)q * (size_t)k, 1);
    unsigned char *p0 = (unsigned char *)mxMalloc((size_t)(bmax + 1));

    br[0] = poly_alloc(Qm.D, Qm.B1);
    memcpy(br[0].data, Qm.data, (size_t)(Qm.D * Qm.B1));
    int n_br = 1;

    for (int step = 0; step < k; step++) {
        int n_nbr = 0;
        for (int s = 0; s < n_br; s++) {
            Poly2D *Q = &br[s];
            for (int b = 0; b < Q->B1; b++) {
                p0[b] = Q->data[0 + b * Q->D];
            }
            for (int a = 0; a < q; a++) {
                if (gf_polyval(&gf, p0, Q->B1, a) == 0) {
                    Poly2D Q2 = yshift(&gf, Q, a);
                    int empty = 0;
                    Poly2D Q3 = xdivide(&Q2, &empty);
                    poly_free(&Q2);
                    if (!empty) {
                        nbr[n_nbr] = Q3;
                        if (step > 0) {
                            memcpy(nfc + (size_t)n_nbr * k, fc + (size_t)s * k, (size_t)step);
                        }
                        nfc[(size_t)n_nbr * k + step] = (unsigned char)a;
                        n_nbr++;
                    }
                }
            }
        }
        for (int s = 0; s < n_br; s++) poly_free(&br[s]);
        if (n_nbr == 0) { n_br = 0; break; }
        int keep = (n_nbr > 256) ? 256 : n_nbr;
        for (int s = keep; s < n_nbr; s++) poly_free(&nbr[s]);
        for (int s = 0; s < keep; s++) {
            br[s] = nbr[s];
            memcpy(fc + (size_t)s * k, nfc + (size_t)s * k, (size_t)(step + 1));
        }
        n_br = keep;
    }
    for (int s = 0; s < n_br; s++) poly_free(&br[s]);

    int nRoots = 0;
    unsigned char *valid_fc = (unsigned char *)mxCalloc((size_t)(n_br > 0 ? n_br : 1) * (size_t)k, 1);
    for (int s = 0; s < n_br; s++) {
        if (check_root(&gf, &Qm, fc + (size_t)s * k, k)) {
            memcpy(valid_fc + (size_t)nRoots * k, fc + (size_t)s * k, (size_t)k);
            nRoots++;
        }
    }

    poly_free(&Qm);
    mxFree(br); mxFree(fc); mxFree(nbr); mxFree(nfc); mxFree(p0);

    if (nRoots == 0) {
        mxFree(valid_fc);
        plhs[0] = mxCreateDoubleMatrix(0, 0, mxREAL);
        if (nlhs > 1) plhs[1] = mxCreateDoubleMatrix(0, n, mxREAL);
        if (nlhs > 2) plhs[2] = mxCreateDoubleMatrix(1, 0, mxREAL);
        return;
    }

    mxArray *Ls_arr = mxCreateDoubleMatrix(nRoots, n, mxREAL);
    mxArray *sc_arr = mxCreateDoubleMatrix(1, nRoots, mxREAL);
    double *Ls_ptr = mxGetPr(Ls_arr);
    double *sc_ptr = mxGetPr(sc_arr);

    int best_idx = 0;
    double best_sc = -1e308;

    for (int s = 0; s < nRoots; s++) {
        const unsigned char *msg = valid_fc + (size_t)s * k;
        double score = 0.0;
        for (i = 0; i < n; i++) {
            unsigned char cw_i = 0;
            for (j = 0; j < k; j++) {
                int p_ij = gf.exp_tab[(i * j) % gf.nfull];
                cw_i ^= gf.mul_tab[msg[j]][p_ij];
            }
            Ls_ptr[s + i * nRoots] = (double)cw_i;
            score += log(Pi[i + (int)cw_i * n] + 1e-300);
        }
        sc_ptr[s] = score;
        if (score > best_sc) {
            best_sc = score;
            best_idx = s;
        }
    }

    mxArray *best_arr = mxCreateDoubleMatrix(1, n, mxREAL);
    double *best_ptr = mxGetPr(best_arr);
    for (i = 0; i < n; i++) {
        best_ptr[i] = Ls_ptr[best_idx + i * nRoots];
    }

    plhs[0] = best_arr;
    if (nlhs > 1) plhs[1] = Ls_arr; else mxDestroyArray(Ls_arr);
    if (nlhs > 2) plhs[2] = sc_arr; else mxDestroyArray(sc_arr);
    mxFree(valid_fc);
}
