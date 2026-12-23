#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>

using namespace std;

// I am using separate arrays for position, velocity, and force.
// This keeps the particle data easy to access and simple to compare with the parallel versions.
struct ParticleSystem {
    vector<double> x, y;
    vector<double> vx, vy;
    vector<double> fx, fy;
    int N;

    ParticleSystem(int n) : N(n),
        x(n), y(n), vx(n), vy(n), fx(n, 0.0), fy(n, 0.0) {}
};

// These settings define the size of the simulation and the time step.
// I keep these values the same in all versions so the results are fair.
const double BOX_SIZE = 80.0;
const double DT = 0.0005;
const double EPSILON = 1.0;
const double MIN_R2 = 0.0001;

// I place the particles on a grid instead of fully random positions.
// This avoids particles starting too close together, which can create unstable forces.
void initializeParticles(ParticleSystem& ps) {
    mt19937 gen(42);
    uniform_real_distribution<double> velDist(-1.5, 1.5);

    int gridSize = ceil(sqrt(ps.N));
    double spacing = BOX_SIZE / gridSize;

    for (int i = 0; i < ps.N; i++) {
        int row = i / gridSize;
        int col = i % gridSize;

        ps.x[i] = (col + 0.5) * spacing;
        ps.y[i] = (row + 0.5) * spacing;

        // Random velocities give the particles some motion at the start.
        ps.vx[i] = velDist(gen);
        ps.vy[i] = velDist(gen);

        ps.fx[i] = 0.0;
        ps.fy[i] = 0.0;
    }

    cout << "Particles initialized with stable grid positions and random velocities.\n";
}

// This calculates the force between every particle pair.
// I use Newton's third law so each pair is only calculated once.
void computeForces(ParticleSystem& ps) {
    fill(ps.fx.begin(), ps.fx.end(), 0.0);
    fill(ps.fy.begin(), ps.fy.end(), 0.0);

    for (int i = 0; i < ps.N - 1; i++) {
        for (int j = i + 1; j < ps.N; j++) {
            double dx = ps.x[j] - ps.x[i];
            double dy = ps.y[j] - ps.y[i];
            double r2 = dx * dx + dy * dy + MIN_R2;

            double invR2 = 1.0 / r2;
            double invR6 = invR2 * invR2 * invR2;

            // Lennard-Jones style force.
            // This gives attraction/repulsion behavior between particles.
            double force = 24.0 * EPSILON * invR2 * invR6 * (2.0 * invR6 - 1.0);

            double dfx = force * dx;
            double dfy = force * dy;

            // The force on one particle is equal and opposite to the force on the other.
            ps.fx[i] += dfx;
            ps.fy[i] += dfy;

            ps.fx[j] -= dfx;
            ps.fy[j] -= dfy;
        }
    }
}

// This moves the particles forward by one time step.
// If a particle reaches the wall, it bounces back into the box.
void updateParticles(ParticleSystem& ps) {
    for (int i = 0; i < ps.N; i++) {
        ps.vx[i] += ps.fx[i] * DT;
        ps.vy[i] += ps.fy[i] * DT;

        ps.x[i] += ps.vx[i] * DT;
        ps.y[i] += ps.vy[i] * DT;

        if (ps.x[i] < 0) {
            ps.x[i] = 0;
            ps.vx[i] *= -1;
        }

        if (ps.x[i] > BOX_SIZE) {
            ps.x[i] = BOX_SIZE;
            ps.vx[i] *= -1;
        }

        if (ps.y[i] < 0) {
            ps.y[i] = 0;
            ps.vy[i] *= -1;
        }

        if (ps.y[i] > BOX_SIZE) {
            ps.y[i] = BOX_SIZE;
            ps.vy[i] *= -1;
        }
    }
}

// Kinetic energy tells how much motion the particles have.
// I assume particle mass is 1 to keep the model simple.
double kineticEnergy(const ParticleSystem& ps) {
    double ke = 0.0;

    for (int i = 0; i < ps.N; i++) {
        double v2 = ps.vx[i] * ps.vx[i] + ps.vy[i] * ps.vy[i];
        ke += 0.5 * v2;
    }

    return ke;
}

// Potential energy comes from the particle interactions.
// This is useful for checking whether the simulation behaves consistently.
double potentialEnergy(const ParticleSystem& ps) {
    double pe = 0.0;

    for (int i = 0; i < ps.N - 1; i++) {
        for (int j = i + 1; j < ps.N; j++) {
            double dx = ps.x[j] - ps.x[i];
            double dy = ps.y[j] - ps.y[i];
            double r2 = dx * dx + dy * dy + MIN_R2;

            double invR2 = 1.0 / r2;
            double invR6 = invR2 * invR2 * invR2;

            pe += 4.0 * EPSILON * (invR6 * invR6 - invR6);
        }
    }

    return pe;
}

// This is a reduced/unitless temperature.
// It is not Celsius or Kelvin; I use it only as a simulation indicator.
double temperature(const ParticleSystem& ps) {
    return kineticEnergy(ps) / ps.N;
}

int main(int argc, char* argv[]) {
    int N = 1000;
    int steps = 100;

    if (argc >= 2) {
        N = stoi(argv[1]);
    }

    if (argc >= 3) {
        steps = stoi(argv[2]);
    }

    ParticleSystem ps(N);
    initializeParticles(ps);

    cout << "=== Serial MD Simulation ===\n";
    cout << "Particles: " << N << ", Steps: " << steps << endl;

    auto start = chrono::high_resolution_clock::now();

    for (int step = 0; step < steps; step++) {
        computeForces(ps);
        updateParticles(ps);

        // I print these values every 10 steps to show that the simulation is stable.
        if (step % 10 == 0) {
            double ke = kineticEnergy(ps);
            double pe = potentialEnergy(ps);
            double temp = temperature(ps);

            cout << "Step " << step
                 << "  Kinetic Energy=" << ke
                 << "  Potential Energy=" << pe
                 << "  Total Energy=" << ke + pe
                 << "  Temperature (reduced)=" << temp
                 << endl;
        }
    }

    auto end = chrono::high_resolution_clock::now();

    cout << "\nTotal wall time: "
         << chrono::duration<double>(end - start).count()
         << " seconds\n";

    return 0;
}