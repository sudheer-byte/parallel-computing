# Parallel molecular dynamics in C++ and OpenMP

**Sudheer Sunkara** · Concurrent and Parallel Programming · Spring 2026 · Individual project

I built three versions of a 2D Lennard-Jones particle simulator to explore two questions. How can multiple threads update the same particles safely? How much work can we avoid by checking only nearby particles?

## Benchmark

For **1,000 particles over 500 steps**, the optimized version completed the simulation in **0.108 seconds**, a **15.27× speedup** over the serial baseline.

| Version | Wall time | Interactions evaluated |
| --- | ---: | --- |
| Serial baseline | 1.64871 s | All unique particle pairs |
| OpenMP with cell lists | 0.108 s | Pairs within a 10-unit cutoff |

The optimized version changes both the execution strategy and the physical approximation. It omits distant interactions, so the timing comparison includes the effect of doing less work. To isolate the benefit of threading, compare the serial and OpenMP all-pairs versions with the same initial state.

These timings come from the original course project. Results vary with hardware, compiler settings and thread count.

## Build and run

Use a Linux or WSL environment with GCC and OpenMP support. The [serial baseline](serial_md.cpp) needs only a C++17 compiler. The [parallel all-pairs version](parallel_md.cpp) and [cell-list version](parallel_md_cutoff.cpp) require OpenMP.

```bash
git clone https://github.com/sudheer-byte/parallel-computing.git
cd parallel-computing

g++ -std=c++17 -O3 serial_md.cpp -o serial_md
g++ -std=c++17 -O3 -fopenmp parallel_md.cpp -o parallel_md
g++ -std=c++17 -O3 -fopenmp parallel_md_cutoff.cpp -o parallel_md_cutoff

./serial_md 1000 500
./parallel_md 1000 500 4
./parallel_md_cutoff 1000 500 4
```

The first two arguments set particle count and time steps. The last argument on parallel runs sets the thread count. Four threads is an example for comparison. Start with 200 particles and 20 steps for a quick check.

Compare total energy at the same step across the two all-pairs runs. Small differences can arise from floating-point summation order. The cutoff version intentionally changes which forces are included.

## How the three implementations work

### 1. Serial baseline

Each pair contributes equal and opposite forces. Computing each pair once means checking 499,500 pairs per step for 1,000 particles. The serial version updates both particles immediately.

### 2. Parallel force calculation

Two threads working on different pairs can still update the same particle. I gave each thread a private force buffer and combined the buffers in a second parallel loop. This avoids locks in the pair loop at the cost of extra memory proportional to the particle count times the thread count.

I used dynamic scheduling for the uneven pair workload and static scheduling for particle updates.

### 3. Spatial filtering

I divided the 80 × 80 box into an 8 × 8 grid. Each cell is 10 units wide, matching the cutoff radius. A particle only needs candidates in its own cell and adjacent cells. A distance check then excludes pairs beyond the cutoff. Dense clusters can still require many pair checks.

## Experiment settings

| Parameter | Value |
| --- | --- |
| Particle counts | 200, 500, 1,000, 2,000 |
| OpenMP threads | 1, 2, 4, 8, 16 |
| Initialization | Grid positions and pseudorandom velocities, seed 42 |
| Integration | Euler, time step 0.0005 |
| Boundaries | Reflective walls |
| Mass and Lennard-Jones energy parameter | 1 in reduced units |
| Minimum squared distance | 0.0001 |
| Diagnostics every 10 steps | Kinetic, potential and total energy, plus reduced temperature |

## Limits and validation

Runs with 5,000 or more particles became unstable at the original density and time step. For larger systems, I would test smaller time steps and track energy drift before interpreting performance results.

For a repeat benchmark, I would report the CPU, compiler flags, thread count and median of repeated runs. I would also compare the cell-list implementation against a serial reference using the same cutoff to separate numerical differences from parallelization errors.
