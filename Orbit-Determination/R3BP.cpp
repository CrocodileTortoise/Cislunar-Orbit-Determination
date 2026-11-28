/*
    
    Mitigating Bottlenecks 
    and Load Imbalance in 
    Computing Ensemble Kalman 
    Filtering for Cislunar Orbit Determination

*/

#include <array>
using namespace std;

struct SatelliteState {

    // position of satellite
    double px = 0, py = 0, pz = 0;
    // velocity of satellite
    double vx = 0, vy = 0, vz = 0; 

    //Unsure if we are using arrays so I added handlers in the struct
    static SatelliteState fromArray(const array<double, 6>& satelliteValue) {
        return {satelliteValue[0], satelliteValue[1], satelliteValue[2], satelliteValue[3], satelliteValue[4], satelliteValue[5]};
    }

    array<double, 6> makeArray() const {
        return {px, py, pz, vx, vy, vz};
    }
}