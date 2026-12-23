#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>
#include <omp.h>

using namespace std;

// This uses the same particle storage as the serial program.
// Keeping the same structure makes the serial and parallel versions easier to compare.
struct ParticleSystem {
    vector<double> x, y;
    vector<double> vx, vy;
    vector<double> fx, fy;
    int N;

    ParticleSystem(int n) : N(n),
        x(n), y(n), vx(n), vy(n), fx(n, 0.0), fy(n, 0.0) {}
};

const double BOX_SIZE = 80.0;
const double DT = 0.0005;
const double EPSILON = 1.0;
const double MIN_R2 = 0.0001;

// Same initialization as the serial version.
// This is important because I want timing differences to come from parallelism, not different input data.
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

        ps.vx[i] = velDist(gen);
        ps.vy[i] = velDist(gen);

        ps.fx[i] = 0.0;
        ps.fy[i] = 0.0;
    }

    cout << "Particles initialized with stable grid positions and random velocities.\n";
}

// This is the main OpenMP force calculation.
// Since Newton's third law updates both particles in a pair, direct shared updates could race.
// To avoid that, each thread first writes into its own private force arrays.
void computeForcesParallel(ParticleSystem& ps, int threads) {
    int N = ps.N;

    vector<vector<double>> fx_private(threads, vector<double>(N, 0.0));
    vector<vector<double>> fy_private(threads, vector<double>(N, 0.0));

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();

        // Some loop rows have more work than others, so dynamic scheduling helps balance threads.
        #pragma omp for schedule(dynamic, 4)
        for (int i = 0; i < N - 1; i++) {
            for (int j = i + 1; j < N; j++) {
                double dx = ps.x[j] - ps.x[i];
                double dy = ps.y[j] - ps.y[i];
                double r2 = dx * dx + dy * dy + MIN_R2;

                double invR2 = 1.0 / r2;
                double invR6 = invR2 * invR2 * invR2;

                double force = 24.0 * EPSILON * invR2 * invR6 * (2.0 * invR6 - 1.0);

                double dfx = force * dx;
                double dfy = force * dy;

                // These updates are safe because each thread writes only to its own buffers.
                fx_private[tid][i] += dfx;
                fy_private[tid][i] += dfy;

                fx_private[tid][j] -= dfx;
                fy_private[tid][j] -= dfy;
            }
        }
    }

    // Now I combine the private buffers into the real force arrays.
    // This gives the final force for each particle without using locks or atomics.
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (int i = 0; i < N; i++) {
        double sumFx = 0.0;
        double sumFy = 0.0;

        for (int t = 0; t < threads; t++) {
            sumFx += fx_private[t][i];
            sumFy += fy_private[t][i];
        }

        ps.fx[i] = sumFx;
        ps.fy[i] = sumFy;
    }
}

// Updating particles is straightforward to parallelize because each particle is independent here.
void updateParticlesParallel(ParticleSystem& ps, int threads) {
    #pragma omp parallel for num_threads(threads) schedule(static)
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

double kineticEnergy(const ParticleSystem& ps) {
    double ke = 0.0;

    for (int i = 0; i < ps.N; i++) {
        double v2 = ps.vx[i] * ps.vx[i] + ps.vy[i] * ps.vy[i];
        ke += 0.5 * v2;
    }

    return ke;
}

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

// Reduced temperature is used as a simple scientific measurement of particle motion.
double temperature(const ParticleSystem& ps) {
    return kineticEnergy(ps) / ps.N;
}

int main(int argc, char* argv[]) {
    int N = 1000;
    int steps = 100;
    int threads = 4;

    if (argc >= 2) {
        N = stoi(argv[1]);
    }

    if (argc >= 3) {
        steps = stoi(argv[2]);
    }

    if (argc >= 4) {
        threads = stoi(argv[3]);
    }

    ParticleSystem ps(N);
    initializeParticles(ps);

    cout << "=== Parallel MD Simulation (OpenMP) ===\n";
    cout << "Particles: " << N
         << ", Steps: " << steps
         << ", Threads: " << threads << endl;

    auto start = chrono::high_resolution_clock::now();

    for (int step = 0; step < steps; step++) {
        computeForcesParallel(ps, threads);
        updateParticlesParallel(ps, threads);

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

    cout << "Threads used: " << threads << endl;

    return 0;
}