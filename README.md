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

This repository documents the design and results. The C++ source files and report are outside this repository. The timings are from the original course project.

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
