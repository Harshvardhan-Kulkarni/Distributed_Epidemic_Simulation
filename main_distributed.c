/*Harshvardhan Kulkarni
Student ID: 201928937*/

#include <stdio.h>
#include<stdlib.h>
#include <math.h>
#include<stdbool.h>
#include <time.h>
#include <mpi.h>

int product(const int *dims, int num_dims);
int read_num_dims(const char *filename);
int *read_dims(const char *filename, int num_dims);
float *read_array(const char *filename, const int *dims, int num_dims);
int write_to_output_file(const char *filename, float *output, int *dims, int num_dims);

#define HEALTHY 0
#define INFECTED 1
#define IMMUNE 2

int indexx(int i, int j, int N){
    return i*N+j;   //Index stored in row major format
}

int run_simulation(float *pop_density, int R, int N, int rec_time){
    int total_cells = N*N;

    int *state = malloc(total_cells * sizeof(int));
    int *next_state = malloc(total_cells * sizeof(int));
    int *infection_duration = malloc(total_cells * sizeof(int));
    int *next_infection_duration = malloc(total_cells *sizeof(int));    // Let's dynamically allocate memory to these.

    if (state == NULL || next_state == NULL || infection_duration == NULL || next_infection_duration == NULL){  // Some guardrails just in case allocation fails.
        printf("Malloc error\n");
        exit(1);
    }

    //Now to assign an initial state to the grid to replace the garbage values and set the timer to 0.

    for (int a = 0; a < total_cells; a++){
        state[a] = HEALTHY;
        infection_duration[a] = 0;
    }

    // Randomly pick patient zero

    int patient_i = rand() % N;
    int patient_j = rand() % N;
    int patient_indexx = indexx(patient_i, patient_j, N);

    state[patient_indexx] = INFECTED;
    infection_duration[patient_indexx] = 0;

    bool epidemic = true;

    while (epidemic == true){
        for (int x = 0; x < total_cells; x++){  // So newly affected cells can't infect their neighbours until the next time step.
            next_state[x] = state[x];
            next_infection_duration[x] = infection_duration[x];
        }

        for(int i = 0; i <N; i++){
            for (int j = 0; j < N; j++){
                int source = indexx(i, j, N);

                if (state[source] != INFECTED){
                    continue;
                }
                // Check all the cells within the radius
                for (int delx = -R;delx <= R; delx++){      // delx and del y are offsets between coordinates
                    for (int dely = -R; dely <= R; dely++){
                        int dist = abs(delx) + abs(dely);

                        if (dist == 0 || dist > R){
                            continue;
                        }

                        // Let us now declare the coordinates of the target cell using the offsets above
                        int ni = i + delx;
                        int nj = j + dely;

                        if (ni<0 ||ni>=N||nj<0|| nj>=N){    //If it is out of bounds
                            continue;
                        }

                        int target = indexx(ni, nj, N);     // Target cell

                        if (state[target] != HEALTHY){
                            continue;
                        }

                        float probability = pop_density[target] / (float) dist;

                        //Clamp it down to 1 if probability exceeds it, as mentioned in Explanation.md
                        if (probability>1.0f){
                            probability = 1.0f;
                        }
                        float r = (float)rand()/RAND_MAX;   // Generate random number between 0 and 1

                        if (probability > r){
                            next_state[target] = INFECTED;
                            next_infection_duration[target] = 0;
                        }
                    }
                }
            }
        }
        // Infection recovery logic
        for (int k = 0; k<total_cells; k++){
            if (state[k] == INFECTED){
                next_infection_duration[k] = infection_duration[k] + 1;

                if (next_infection_duration[k] >= rec_time) {
                next_state[k] = IMMUNE;
                }
            }
        }
    // Progress a time step by assigning the next step's values to the current
    for (int k = 0; k<total_cells; k++){
        state[k] = next_state[k];
        infection_duration[k] = next_infection_duration[k];
    }
    epidemic = false;
    for (int x = 0; x < total_cells; x++){      // To check if there remain any infected cells in the populace.
        if (state[x] == INFECTED){
            epidemic = true;
            break;
        }
    }
    
    }
    int count = 0;
    for (int i = 0; i< total_cells;i++){
        if (state[i] == IMMUNE){
            count+=1;
        }
    }

    free(state);
    free(next_state);
    free(infection_duration);
    free(next_infection_duration);

    return count;
}

// Everything above this remains unchanged from the serial version.

int main(int argc, char *argv[])
{
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (argc != 5){
        if (rank == 0){
            printf("The parameters go in this order: %s, R, rec_time, runs, filename\n", argv[0]);
        }
        MPI_Finalize();
        return 1;
    }

    int R = atoi(argv[1]);
    int rec_time = atoi(argv[2]);
    int runs = atoi(argv[3]);
    char *filename = argv[4];

    int num_dims = read_num_dims(filename);
    int *dims = read_dims(filename, num_dims);
    int N = dims[0];
    float *pop_density = read_array(filename, dims, num_dims);

    int base_runs = runs / size;    // Divide work evenly among the ranks
    int remainder = runs % size;
    int local_runs = base_runs;
    if (rank < remainder){
        local_runs = local_runs + 1;    // Split the remaining runs for even load balancing
    }

    srand((unsigned int)(time(NULL) + rank * 1000));    // Rank and time dependent seed to ensure different results

    long long local_sum = 0;    // Sum of infected cells
    long long local_max = 0;    // Max inection count
    double local_sum_of_squares = 0.0;  // Sum of squares. All three of these are local with no sharing involved.

    double start = MPI_Wtime();

    for (int i = 0; i < local_runs; i++){   // Run simulations for each rank
        int result = run_simulation(pop_density, R, N, rec_time);
        local_sum += result;
        if (result > local_max) {
            local_max = result;
        }
        local_sum_of_squares += (double)result * result;
    }

    long long global_sum;
    long long max_infected;
    double global_sum_of_squares;

    MPI_Reduce(&local_sum, &global_sum, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_max, &max_infected, 1, MPI_LONG_LONG, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_sum_of_squares, &global_sum_of_squares, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);   // Aggregate all local values to rank 0 to get the global one.

    double end = MPI_Wtime();

    if (rank == 0){
        double mean = (double)global_sum / runs;
        double variance = (global_sum_of_squares / runs) - (mean * mean);
        double stddev = sqrt(variance);    // Final results

        printf("TOTAL TIME TAKEN: %f\n", end - start);
        printf("AVERAGE CELLS INFECTED: %.4f\n", mean);
        printf("MAX INFECTED: %d\n", max_infected);
        printf("STANDARD DEVIATION: %f\n", stddev);
    }

    free(dims);
    free(pop_density);

    MPI_Finalize();
    return 0;
}