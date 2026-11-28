/*
    
    Mitigating Bottlenecks 
    and Load Imbalance in 
    Computing Ensemble Kalman 
    Filtering for Cislunar Orbit Determination

*/


#include <stdio.h>

typedef struct {
    // Position of satellite
    double px, py, pz;

    // Velocity of satellite
    double vx, vy, vz;
} SatelliteState;


//Unsure if we are using arrays so I added handlers in the struct

// Convert an array into a SatelliteState struct
SatelliteState fromArray(const double satelliteValue[6]) {
    SatelliteState state;

    state.px = satelliteValue[0];
    state.py = satelliteValue[1];
    state.pz = satelliteValue[2];

    state.vx = satelliteValue[3];
    state.vy = satelliteValue[4];
    state.vz = satelliteValue[5];

    return state;
}

// Convert a SatelliteState struct into an array
void makeArray(const SatelliteState *state, double satelliteValue[6]) {
    satelliteValue[0] = state->px;
    satelliteValue[1] = state->py;
    satelliteValue[2] = state->pz;

    satelliteValue[3] = state->vx;
    satelliteValue[4] = state->vy;
    satelliteValue[5] = state->vz;
}
