#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>
#include <omp.h>

using namespace std;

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

const double CUTOFF = 10.0;
const double CUTOFF2 = CUTOFF * CUTOFF;

// The cell list is the main optimization in this version.
// It groups particles by location so the code only checks nearby particles.
struct CellList {
    int numCellsX;
    int numCellsY;
    double cellSize;
    vector<vector<int>> cells;

    CellList(double boxSize, double cutoff) {
        numCellsX = max(1, (int)(boxSize / cutoff));
        numCellsY = max(1, (int)(boxSize / cutoff));
        cellSize = boxSize / numCellsX;

        cells.resize(numCellsX * numCellsY);
    }

    void clear() {
        for (auto& cell : cells) {
            cell.clear();
        }
    }

    // Find which cell a particle belongs to based on its position.
    int cellIndex(double px, double py) const {
        int cx = min((int)(px / cellSize), numCellsX - 1);
        int cy = min((int)(py / cellSize), numCellsY - 1);

        return cy * numCellsX + cx;
    }

    // The cell list is rebuilt every step because particles move.
    void build(const ParticleSystem& ps) {
        clear();

        for (int i = 0; i < ps.N; i++) {
            int index = cellIndex(ps.x[i], ps.y[i]);
            cells[index].push_back(i);
        }
    }
};

// Same starting positions and velocities as the other versions.
// This keeps the comparison fair.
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

// This version uses the cell list plus OpenMP.
// Instead of checking every pair, it checks only neighboring cells.
void computeForcesParallelCellList(ParticleSystem& ps, CellList& cl, int threads) {
    int N = ps.N;

    cl.build(ps);

    fill(ps.fx.begin(), ps.fx.end(), 0.0);
    fill(ps.fy.begin(), ps.fy.end(), 0.0);

    vector<vector<double>> fx_private(threads, vector<double>(N, 0.0));
    vector<vector<double>> fy_private(threads, vector<double>(N, 0.0));

    int totalCells = cl.numCellsX * cl.numCellsY;

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();

        #pragma omp for schedule(dynamic, 4)
        for (int cellA = 0; cellA < totalCells; cellA++) {
            int cax = cellA % cl.numCellsX;
            int cay = cellA / cl.numCellsX;

            // Check this cell and its surrounding cells.
            for (int dcy = -1; dcy <= 1; dcy++) {
                for (int dcx = -1; dcx <= 1; dcx++) {
                    int cbx = cax + dcx;
                    int cby = cay + dcy;

                    if (cbx < 0 || cbx >= cl.numCellsX) {
                        continue;
                    }

                    if (cby < 0 || cby >= cl.numCellsY) {
                        continue;
                    }

                    int cellB = cby * cl.numCellsX + cbx;

                    // This avoids doing the same cell pair twice.
                    if (cellB < cellA) {
                        continue;
                    }

                    const vector<int>& listA = cl.cells[cellA];
                    const vector<int>& listB = cl.cells[cellB];

                    for (size_t ii = 0; ii < listA.size(); ii++) {
                        int i = listA[ii];

                        size_t jStart = 0;

                        // If both particles are in the same cell, skip pairs already handled.
                        if (cellA == cellB) {
                            jStart = ii + 1;
                        }

                        for (size_t jj = jStart; jj < listB.size(); jj++) {
                            int j = listB[jj];

                            double dx = ps.x[j] - ps.x[i];
                            double dy = ps.y[j] - ps.y[i];
                            double r2 = dx * dx + dy * dy + MIN_R2;

                            // Far particles are ignored in the cutoff version.
                            if (r2 > CUTOFF2) {
                                continue;
                            }

                            double invR2 = 1.0 / r2;
                            double invR6 = invR2 * invR2 * invR2;

                            double force = 24.0 * EPSILON * invR2 * invR6 * (2.0 * invR6 - 1.0);

                            double dfx = force * dx;
                            double dfy = force * dy;

                            // Store in private buffers first so parallel writes are safe.
                            fx_private[tid][i] += dfx;
                            fy_private[tid][i] += dfy;

                            fx_private[tid][j] -= dfx;
                            fy_private[tid][j] -= dfy;
                        }
                    }
                }
            }
        }
    }

    // Combine all private force arrays after the parallel work is done.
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

// This step updates each particle independently, so it is safe to parallelize.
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

// For the cutoff version, I only count potential energy from particles inside the cutoff.
double potentialEnergyCutoff(const ParticleSystem& ps) {
    double pe = 0.0;

    for (int i = 0; i < ps.N - 1; i++) {
        for (int j = i + 1; j < ps.N; j++) {
            double dx = ps.x[j] - ps.x[i];
            double dy = ps.y[j] - ps.y[i];
            double r2 = dx * dx + dy * dy + MIN_R2;

            if (r2 > CUTOFF2) {
                continue;
            }

            double invR2 = 1.0 / r2;
            double invR6 = invR2 * invR2 * invR2;

            pe += 4.0 * EPSILON * (invR6 * invR6 - invR6);
        }
    }

    return pe;
}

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

    CellList cl(BOX_SIZE, CUTOFF);

    cout << "=== Parallel MD Simulation with Cell List ===\n";
    cout << "Particles: " << N
         << ", Steps: " << steps
         << ", Threads: " << threads << endl;
    cout << "Cutoff radius: " << CUTOFF << endl;
    cout << "Cell grid: " << cl.numCellsX << " x " << cl.numCellsY << endl;

    auto start = chrono::high_resolution_clock::now();

    for (int step = 0; step < steps; step++) {
        computeForcesParallelCellList(ps, cl, threads);
        updateParticlesParallel(ps, threads);

        if (step % 10 == 0) {
            double ke = kineticEnergy(ps);
            double pe = potentialEnergyCutoff(ps);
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