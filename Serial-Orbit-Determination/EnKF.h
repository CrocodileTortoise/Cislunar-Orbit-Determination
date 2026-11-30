#ifndef ENKF_SERIAL_H
#define ENKF_SERIAL_H

#include <stddef.h>

// Function ptrs for models
typedef int (*PhysicsModel)(double* state, int n, double dt);
typedef void (*ObservationModel)(const double* state, double* obs, int n, int m);

typedef struct {
    int n;          // State vector dimension
    int m;          // Observation vector dimension
    int N;          // Total ensemble members
    double alpha;   // Multiplicative covariance inflation factor (>= 1.0)
    
    double* X;      // Ensemble state matrix [n * N] (column-major)
    double* R;      // Observation noise covariance matrix [m * m]
    
    double* Y;      // Predicted observations matrix [m * N]
    double* X_mean; // State mean vector [n]
    double* Y_mean; // Observation mean vector [m]
    double* X_prime;// State perturbations [n * N]
    double* Y_prime;// Observation perturbations [m * N]
    double* C_xy;   // Cross-covariance [n * m]
    double* S;      // Innovation covariance [m * m]
    double* K;      // Kalman Gain [n * m]
    
    PhysicsModel f;      
    ObservationModel h;  
} EnKF_Context;

void enkf_init(EnKF_Context* ctx, int n, int m, int N, double alpha, PhysicsModel f, ObservationModel h);
void enkf_free(EnKF_Context* ctx);
void enkf_forecast(EnKF_Context* ctx, double dt);
void enkf_analysis(EnKF_Context* ctx, const double* y_obs);

double rand_normal();

#endif