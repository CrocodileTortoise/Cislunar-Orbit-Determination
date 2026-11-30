#include "EnKF_serial.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

void solve_symmetric_system(const double* S, const double* C_xy, double* K, int n, int m);

void enkf_init(EnKF_Context* ctx, int n, int m, int N, double alpha, PhysicsModel f, ObservationModel h) {
    ctx->n = n; ctx->m = m; ctx->N = N; ctx->alpha = alpha; 
    ctx->f = f; ctx->h = h;
    
    ctx->X       = (double*)calloc(n * N, sizeof(double));
    ctx->Y       = (double*)calloc(m * N, sizeof(double));
    ctx->R       = (double*)calloc(m * m, sizeof(double));
    ctx->X_mean  = (double*)calloc(n, sizeof(double));
    ctx->Y_mean  = (double*)calloc(m, sizeof(double));
    ctx->X_prime = (double*)calloc(n * N, sizeof(double));
    ctx->Y_prime = (double*)calloc(m * N, sizeof(double));
    ctx->C_xy    = (double*)calloc(n * m, sizeof(double));
    ctx->S       = (double*)calloc(m * m, sizeof(double));
    ctx->K       = (double*)calloc(n * m, sizeof(double));
}

void enkf_free(EnKF_Context* ctx) {
    free(ctx->X); free(ctx->Y); free(ctx->R);
    free(ctx->X_mean); free(ctx->Y_mean); free(ctx->X_prime); free(ctx->Y_prime);
    free(ctx->C_xy); free(ctx->S); free(ctx->K);
}

void enkf_forecast(EnKF_Context* ctx, double dt) {
    for (int i = 0; i < ctx->N; i++) {
        (void)ctx->f(&ctx->X[i * ctx->n], ctx->n, dt);
        ctx->h(&ctx->X[i * ctx->n], &ctx->Y[i * ctx->m], ctx->n, ctx->m);
    }
}

void enkf_analysis(EnKF_Context* ctx, const double* y_obs) {
    int n = ctx->n; int m = ctx->m; int N = ctx->N;
    
    memset(ctx->X_mean, 0, n * sizeof(double));
    memset(ctx->Y_mean, 0, m * sizeof(double));

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < n; j++) ctx->X_mean[j] += ctx->X[i*n + j];
        for (int k = 0; k < m; k++) ctx->Y_mean[k] += ctx->Y[i*m + k];
    }

    for (int j = 0; j < n; j++) ctx->X_mean[j] /= N;
    for (int k = 0; k < m; k++) ctx->Y_mean[k] /= N;

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < n; j++) 
            ctx->X_prime[i*n + j] = ctx->alpha * (ctx->X[i*n + j] - ctx->X_mean[j]);
        for (int k = 0; k < m; k++) 
            ctx->Y_prime[i*m + k] = ctx->Y[i*m + k] - ctx->Y_mean[k];
    }

    memset(ctx->C_xy, 0, n * m * sizeof(double));
    memset(ctx->S,    0, m * m * sizeof(double));

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < m; k++) {
                ctx->C_xy[j*m + k] += ctx->X_prime[i*n + j] * ctx->Y_prime[i*m + k];
            }
        }
        for (int k1 = 0; k1 < m; k1++) {
            for (int k2 = 0; k2 < m; k2++) {
                ctx->S[k1*m + k2] += ctx->Y_prime[i*m + k1] * ctx->Y_prime[i*m + k2];
            }
        }
    }

    for (int idx = 0; idx < n*m; idx++) ctx->C_xy[idx] /= (N - 1);
    for (int idx = 0; idx < m*m; idx++) ctx->S[idx] = ctx->S[idx] / (N - 1) + ctx->R[idx];

    solve_symmetric_system(ctx->S, ctx->C_xy, ctx->K, n, m);

    for (int i = 0; i < N; i++) {
        double y_pert[m]; 
        for (int k = 0; k < m; k++) {
            y_pert[k] = y_obs[k] + sqrt(ctx->R[k*m + k]) * rand_normal(); 
        }

        for (int j = 0; j < n; j++) {
            double update = 0.0;
            for (int k = 0; k < m; k++) {
                update += ctx->K[j*m + k] * (y_pert[k] - ctx->Y[i*m + k]);
            }
            ctx->X[i*n + j] = ctx->X_mean[j] + ctx->X_prime[i*n + j] + update;
        }
    }
}

void solve_symmetric_system(const double* S, const double* C_xy, double* K, int n, int m) {
    if (m != 3) return; 

    double det = S[0]*(S[4]*S[8] - S[5]*S[7]) - S[1]*(S[3]*S[8] - S[5]*S[6]) + S[2]*(S[3]*S[7] - S[4]*S[6]);
    double invDet = 1.0 / det;

    double S_inv[9];
    S_inv[0] = (S[4]*S[8] - S[5]*S[7]) * invDet; S_inv[1] = (S[2]*S[7] - S[1]*S[8]) * invDet; S_inv[2] = (S[1]*S[5] - S[2]*S[4]) * invDet;
    S_inv[3] = (S[5]*S[6] - S[3]*S[8]) * invDet; S_inv[4] = (S[0]*S[8] - S[2]*S[6]) * invDet; S_inv[5] = (S[2]*S[3] - S[0]*S[5]) * invDet;
    S_inv[6] = (S[3]*S[7] - S[4]*S[6]) * invDet; S_inv[7] = (S[1]*S[6] - S[0]*S[7]) * invDet; S_inv[8] = (S[0]*S[4] - S[1]*S[3]) * invDet;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < 3; j++) {
            K[i*3 + j] = C_xy[i*3 + 0] * S_inv[0*3 + j] + C_xy[i*3 + 1] * S_inv[1*3 + j] + C_xy[i*3 + 2] * S_inv[2*3 + j];
        }
    }
}