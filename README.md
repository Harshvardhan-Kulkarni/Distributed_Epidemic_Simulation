# Distributed Epidemic Simulation using MPI

## Overview
This project implements a distributed epidemic simulation using MPI to analyse scalability, performance, and parallel efficiency. The simulation models the spread of infection across multiple independent runs, leveraging distributed processes to accelerate computation.

The focus of this project is on designing an efficient parallel system, minimising communication overhead, and evaluating strong scaling behaviour.

---

## Technologies Used
- C
- MPI (Message Passing Interface)
- OpenMPI / MPICH
- Linux

---

## Key Concepts
- Distributed computing
- Load balancing
- Parallel reduction
- Strong scaling
- Communication vs computation trade-offs

---

## Implementation Details

### Parallelisation Strategy
The simulation distributes independent runs across multiple MPI processes. Each process is responsible for executing a subset of simulations and computing local statistics.

Workload distribution is balanced by dividing runs evenly across processes, with any remainder assigned to lower-ranked processes to minimise idle time.

### MPI Routines Used
- `MPI_Init` – initialise MPI environment  
- `MPI_Comm_rank` – identify process rank  
- `MPI_Comm_size` – determine number of processes  
- `MPI_Reduce` – aggregate global statistics  
- `MPI_Wtime` – measure execution time  

Each process computes:
- Total infected count  
- Maximum infections  
- Sum of squares (for standard deviation)

Global aggregation is performed using:
- `MPI_SUM` for totals  
- `MPI_MAX` for peak infection  

### Performance Optimisation
- Computation is performed locally within each process  
- Communication is minimised and only occurs at the end  
- Random seeds incorporate process rank to ensure independence  

This design reduces communication overhead and improves scalability.

---

## Results

### Strong Scaling Performance

| Processes (p) | Time (s) | Speedup | Efficiency |
|--------------|---------|--------|-----------|
| 1            | 146.81  | 0.99   | 0.99      |
| 2            | 74.04   | 1.97   | 0.99      |
| 4            | 36.96   | 3.94   | 0.99      |
| 8            | 18.91   | 7.71   | 0.96      |
| 16           | 9.37    | 15.56  | 0.97      |
| 32           | 4.85    | 30.08  | 0.94      |

### Observations
- Near-linear speedup achieved up to 32 processes  
- High parallel efficiency maintained (>94%)  
- Slight deviation due to communication and system overhead  

---

## Analysis

The program achieves near-linear strong scaling because:
- Each simulation run is independent  
- Minimal communication is required during execution  
- Aggregation occurs only at the end  

Deviations from ideal scaling are explained by:
- Synchronisation overhead during `MPI_Reduce`  
- Resource contention (memory bandwidth, cache)  
- Amdahl’s Law limiting perfect scalability  

---

## Alternative Approach: Halo Exchange

An alternative design would parallelise within a single simulation using domain decomposition.

### Concept:
- Divide grid into subdomains  
- Each process handles a portion of the grid  
- Exchange boundary ("halo") data between neighbours  

### MPI Routines:
- `MPI_Send` / `MPI_Recv`  
- `MPI_Isend` / `MPI_Irecv` (non-blocking)

### Trade-offs:
- Increased parallelism within runs  
- Higher communication overhead  
- Reduced scalability for this problem  

This approach is more suitable for tightly coupled simulations but less efficient for independent workloads.

---

## How to Run

Compile:
```bash
mpicc main_distributed.c -o simulation
