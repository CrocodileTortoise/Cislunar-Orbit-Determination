#include "EnKF_hybrid_static.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>

// Thread-safe PRNG to prevent race conditions during parallel noise generation
static double rand_normal_r(unsigned int *seedp) {
    double u1 = ((double)rand_r(seedp) / RAND_MAX);
    double u2 = ((double)rand_r(seedp) / RAND_MAX);
    if (u1 <= 1e-15) u1 = 1e-15; 
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

void solve_symmetric_system(const double* S, const double* C_xy, double* K, int n, int m);

void enkf_init(EnKF_Context* ctx, int n, int m, int N_global, int N_local, double alpha, MPI_Comm comm, PhysicsModel f, ObservationModel h) {
    ctx->n = n; ctx->m = m; ctx->N_global = N_global; ctx->N_local = N_local; 
    ctx->alpha = alpha; ctx->comm = comm;
    ctx->f = f; ctx->h = h;
    MPI_Comm_rank(comm, &ctx->rank_id);
    
    ctx->X       = (double*)calloc(n * N_local, sizeof(double));
    ctx->Y       = (double*)calloc(m * N_local, sizeof(double));
    ctx->R       = (double*)calloc(m * m, sizeof(double));
    ctx->X_mean  = (double*)calloc(n, sizeof(double));
    ctx->Y_mean  = (double*)calloc(m, sizeof(double));
    ctx->X_prime = (double*)calloc(n * N_local, sizeof(double));
    ctx->Y_prime = (double*)calloc(m * N_local, sizeof(double));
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
    // CRITICAL DIFFERENCE: Static scheduling deliberately leaves the load imbalance unmitigated
    // to prove that threading alone does not solve the RK45 step variance problem.
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ctx->N_local; i++) {
        (void)ctx->f(&ctx->X[i * ctx->n], ctx->n, dt);
        ctx->h(&ctx->X[i * ctx->n], &ctx->Y[i * ctx->m], ctx->n, ctx->m);
    }
}

void enkf_analysis(EnKF_Context* ctx, const double* y_obs) {
    int n = ctx->n; int m = ctx->m; 
    int N_global = ctx->N_global; int N_local = ctx->N_local;
    
    int mean_size = n + m;
    double sum_buf[mean_size];
    memset(sum_buf, 0, mean_size * sizeof(double));

    // Thread-local accumulations to prevent cache false-sharing
    #pragma omp parallel 
    {
        double t_sum[mean_size];
        memset(t_sum, 0, mean_size * sizeof(double));

        #pragma omp for nowait
        for (int i = 0; i < N_local; i++) {
            for (int j = 0; j < n; j++) t_sum[j] += ctx->X[i*n + j];
            for (int k = 0; k < m; k++) t_sum[n + k] += ctx->Y[i*m + k];
        }

        #pragma omp critical
        for (int j = 0; j < mean_size; j++) sum_buf[j] += t_sum[j];
    }

    MPI_Allreduce(MPI_IN_PLACE, sum_buf, mean_size, MPI_DOUBLE, MPI_SUM, ctx->comm);

    for (int j = 0; j < n; j++) ctx->X_mean[j] = sum_buf[j] / N_global;
    for (int k = 0; k < m; k++) ctx->Y_mean[k] = sum_buf[n + k] / N_global;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N_local; i++) {
        for (int j = 0; j < n; j++) 
            ctx->X_prime[i*n + j] = ctx->alpha * (ctx->X[i*n + j] - ctx->X_mean[j]);
        for (int k = 0; k < m; k++) 
            ctx->Y_prime[i*m + k] = ctx->Y[i*m + k] - ctx->Y_mean[k];
    }

    int cov_size = (n * m) + (m * m);
    double cov_buf[cov_size];
    memset(cov_buf, 0, cov_size * sizeof(double));

    #pragma omp parallel 
    {
        double t_cov[cov_size];
        memset(t_cov, 0, cov_size * sizeof(double));

        #pragma omp for nowait
        for (int i = 0; i < N_local; i++) {
            for (int j = 0; j < n; j++) {
                for (int k = 0; k < m; k++) {
                    t_cov[j*m + k] += ctx->X_prime[i*n + j] * ctx->Y_prime[i*m + k];
                }
            }
            for (int k1 = 0; k1 < m; k1++) {
                for (int k2 = 0; k2 < m; k2++) {
                    t_cov[n*m + k1*m + k2] += ctx->Y_prime[i*m + k1] * ctx->Y_prime[i*m + k2];
                }
            }
        }

        #pragma omp critical
        for (int j = 0; j < cov_size; j++) cov_buf[j] += t_cov[j];
    }

    MPI_Allreduce(MPI_IN_PLACE, cov_buf, cov_size, MPI_DOUBLE, MPI_SUM, ctx->comm);

    for (int idx = 0; idx < n*m; idx++) ctx->C_xy[idx] = cov_buf[idx] / (N_global - 1);
    for (int idx = 0; idx < m*m; idx++) ctx->S[idx] = cov_buf[n*m + idx] / (N_global - 1) + ctx->R[idx];

    solve_symmetric_system(ctx->S, ctx->C_xy, ctx->K, n, m);

    #pragma omp parallel
    {
        // Unique seed per MPI rank AND OpenMP thread
        unsigned int seed = (ctx->rank_id * 1000) + omp_get_thread_num() + 42;

        #pragma omp for schedule(static)
        for (int i = 0; i < N_local; i++) {
            double y_pert[m]; 
            for (int k = 0; k < m; k++) {
                y_pert[k] = y_obs[k] + sqrt(ctx->R[k*m + k]) * rand_normal_r(&seed); 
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