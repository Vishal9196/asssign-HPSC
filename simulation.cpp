#include <iostream>
#include <vector>
using namespace std;

struct Particle {
    double z, vz;
};

int main() {
    double g = -9.81;
    double dt = 0.01;
    int steps = 1000;

    Particle p;
    p.z = 10.0;
    p.vz = 0.0;

    for (int i = 0; i < steps; i++) {
        double force = g;

        // update velocity
        p.vz += force * dt;

        // update position
        p.z += p.vz * dt;

        // bounce condition
        if (p.z < 0) {
            p.z = 0;
            p.vz = -0.8 * p.vz; // damping
        }

        cout << i*dt << " " << p.z << endl;
    }

    return 0;
}