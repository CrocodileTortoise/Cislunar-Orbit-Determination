/*
    Mitigating Bottlenecks and Load Imbalance in 
    Computing Ensemble Kalman Filtering for Cislunar Orbit Determination
    ---
    PURE SERIAL BASELINE
*/
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "EnKF_serial.h"

typedef struct {
    double px, py, pz, vx, vy, vz;
} SatelliteState;

SatelliteState fromArray(const double satelliteValue[6]) {
    SatelliteState state;
    state.px = satelliteValue[0]; state.py = satelliteValue[1]; state.pz = satelliteValue[2];
    state.vx = satelliteValue[3]; state.vy = satelliteValue[4]; state.vz = satelliteValue[5];
    return state;
}

void makeArray(const SatelliteState *state, double satelliteValue[6]) {
    satelliteValue[0] = state->px; satelliteValue[1] = state->py; satelliteValue[2] = state->pz;
    satelliteValue[3] = state->vx; satelliteValue[4] = state->vy; satelliteValue[5] = state->vz;
}

void radar_observation(const double* state, double* obs, int n, int m) {
    SatelliteState sat = fromArray(state);
    obs[0] = sat.px; obs[1] = sat.py; obs[2] = sat.pz;
}

void cr3bp_rhs(const double* s, double* dsdt) {
    const double mu = 0.0121505856; 
    double x = s[0], y = s[1], z = s[2];
    double vx = s[3], vy = s[4], vz = s[5];

    double r1 = sqrt((x + mu)*(x + mu) + y*y + z*z);
    double r2 = sqrt((x - 1.0 + mu)*(x - 1.0 + mu) + y*y + z*z);
    double r1_3 = r1 * r1 * r1;
    double r2_3 = r2 * r2 * r2;

    dsdt[0] = vx; dsdt[1] = vy; dsdt[2] = vz;
    dsdt[3] =  2.0*vy + x - (1.0 - mu)*(x + mu)/r1_3 - mu*(x - 1.0 + mu)/r2_3;
    dsdt[4] = -2.0*vx + y - (1.0 - mu)*y/r1_3        - mu*y/r2_3;
    dsdt[5] =             - (1.0 - mu)*z/r1_3        - mu*z/r2_3;
}

int adaptive_rk45_step(double* state, int n, double dt_total, double tol) {
    double t = 0.0;
    double h = dt_total / 10.0; 
    
    const double a21 = 1.0/5.0;
    const double a31 = 3.0/40.0, a32 = 9.0/40.0;
    const double a41 = 44.0/45.0, a42 = -56.0/15.0, a43 = 32.0/9.0;
    const double a51 = 19372.0/6561.0, a52 = -25360.0/2187.0, a53 = 64448.0/6561.0, a54 = -212.0/729.0;
    const double a61 = 9017.0/3168.0, a62 = -355.0/33.0, a63 = 46732.0/5247.0, a64 = 49.0/176.0, a65 = -5103.0/18656.0;
    const double a71 = 35.0/384.0, a72 = 0.0, a73 = 500.0/1113.0, a74 = 125.0/192.0, a75 = -2187.0/6784.0, a76 = 11.0/84.0;
    const double e1 = 71.0/57600.0, e3 = -71.0/16695.0, e4 = 71.0/1920.0, e5 = -17253.0/339200.0, e6 = 22.0/525.0, e7 = -1.0/40.0;

    double k1[n], k2[n], k3[n], k4[n], k5[n], k6[n], k7[n], tmp[n];
    cr3bp_rhs(state, k1);

    int step_count = 0; 
    while (t < dt_total) {
        step_count++;
        if (t + h > dt_total) h = dt_total - t; 

        for (int i = 0; i < n; i++) tmp[i] = state[i] + h * (a21*k1[i]);
        cr3bp_rhs(tmp, k2);
        for (int i = 0; i < n; i++) tmp[i] = state[i] + h * (a31*k1[i] + a32*k2[i]);
        cr3bp_rhs(tmp, k3);
        for (int i = 0; i < n; i++) tmp[i] = state[i] + h * (a41*k1[i] + a42*k2[i] + a43*k3[i]);
        cr3bp_rhs(tmp, k4);
        for (int i = 0; i < n; i++) tmp[i] = state[i] + h * (a51*k1[i] + a52*k2[i] + a53*k3[i] + a54*k4[i]);
        cr3bp_rhs(tmp, k5);
        for (int i = 0; i < n; i++) tmp[i] = state[i] + h * (a61*k1[i] + a62*k2[i] + a63*k3[i] + a64*k4[i] + a65*k5[i]);
        cr3bp_rhs(tmp, k6);
        for (int i = 0; i < n; i++) tmp[i] = state[i] + h * (a71*k1[i] + a73*k3[i] + a74*k4[i] + a75*k5[i] + a76*k6[i]);
        cr3bp_rhs(tmp, k7);

        double max_err = 0.0;
        for (int i = 0; i < n; i++) {
            double err = fabs(h * (e1*k1[i] + e3*k3[i] + e4*k4[i] + e5*k5[i] + e6*k6[i] + e7*k7[i]));
            if (err > max_err) max_err = err;
        }

        if (max_err <= tol || h <= 1e-12) {
            t += h; 
            for (int i = 0; i < n; i++) {
                state[i] = tmp[i];
                k1[i] = k7[i]; 
            }
        }

        double scale = 0.9 * pow(tol / (max_err + 1e-15), 0.2);
        if (scale < 0.2) scale = 0.2; 
        if (scale > 5.0) scale = 5.0; 
        h *= scale;
    }
    return step_count;
}

int cr3bp_forecast(double* state, int n, double dt) {
    SatelliteState sat = fromArray(state);
    int steps = adaptive_rk45_step((double*)&sat, n, dt, 1e-9);
    makeArray(&sat, state);
    return steps;
}

double rand_normal() {
    double u1 = ((double)rand() / RAND_MAX);
    double u2 = ((double)rand() / RAND_MAX);
    if (u1 <= 1e-15) u1 = 1e-15; 
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

int main(int argc, char** argv) {
    int n = 6;       
    int m = 3;       
    int N = 1000; 

    if (argc > 1) {
        N = atoi(argv[1]);
    }
    
    double alpha = 1.05; 

    EnKF_Context filter;
    enkf_init(&filter, n, m, N, alpha, cr3bp_forecast, radar_observation);

    double obs_variance = 1e-6; 
    filter.R[0] = obs_variance; filter.R[4] = obs_variance; filter.R[8] = obs_variance; 
    
    SatelliteState true_state;
    true_state.px = 0.8369; true_state.py = 0.0; true_state.pz = 0.0;
    true_state.vx = 0.0;    true_state.vy = 0.1263; true_state.vz = 0.0;
    double true_array[6];
    makeArray(&true_state, true_array);

    srand(42); 
    for (int i = 0; i < N; i++) {
        SatelliteState init_sat;
        init_sat.px = true_state.px + 0.05 + 0.01 * rand_normal(); 
        init_sat.py = true_state.py - 0.02 + 0.01 * rand_normal();
        init_sat.pz = true_state.pz + 0.01 * rand_normal();
        init_sat.vx = true_state.vx + 0.001 * rand_normal();
        init_sat.vy = true_state.vy + 0.001 * rand_normal();
        init_sat.vz = true_state.vz + 0.001 * rand_normal();
        makeArray(&init_sat, &filter.X[i * n]);
    }

    double dt = 3600.0 / 375190.0; 

    int is_scaling_test = (argc > 1);
    int num_steps = 50; 

    if (!is_scaling_test) {
        printf("step,true_x,mean_x,rmse_pos,ensemble_spread\n");
    }

    for (int step = 1; step <= num_steps; step++) {
        cr3bp_forecast(true_array, n, dt);
        
        double y_incoming[3];
        radar_observation(true_array, y_incoming, n, m);
        y_incoming[0] += sqrt(obs_variance) * rand_normal();
        y_incoming[1] += sqrt(obs_variance) * rand_normal();
        y_incoming[2] += sqrt(obs_variance) * rand_normal();

        enkf_forecast(&filter, dt);
        enkf_analysis(&filter, y_incoming);

        if (!is_scaling_test) {
            double rmse_pos = 0.0;
            double spread = 0.0;
            for (int k = 0; k < 3; k++) {
                double err = filter.X_mean[k] - true_array[k];
                rmse_pos += err * err;
            }
            rmse_pos = sqrt(rmse_pos);
            
            for (int i = 0; i < N; i++) {
                for (int k = 0; k < 3; k++) {
                    double diff = filter.X[i*n + k] - filter.X_mean[k];
                    spread += diff * diff;
                }
            }
            spread = sqrt(spread / (N - 1));

            printf("%d,%f,%f,%f,%f\n", step, true_array[0], filter.X_mean[0], rmse_pos, spread);
        }
    }

    if (!is_scaling_test) {
        int min_steps = 999999, max_steps = 0;
        for (int i = 0; i < N; i++) {
            int steps = cr3bp_forecast(&filter.X[i * n], n, dt);
            if (steps < min_steps) min_steps = steps;
            if (steps > max_steps) max_steps = steps;
        }
        printf("Load Imbalance Proof -> Min RK Steps: %d, Max RK Steps: %d\n", min_steps, max_steps);
    }

    if (is_scaling_test) {
        printf("Checksum: %f\n", filter.X_mean[0]);
    }

    enkf_free(&filter);
    return 0;
}