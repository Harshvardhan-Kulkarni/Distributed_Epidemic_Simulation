#!/bin/bash -l

#SBATCH --job-name=main_distributed
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --time=00:30:00
#SBATCH --output=mpi_%j.out
#SBATCH --error=mpi_%j.err
#SBATCH --export=ALL

module load gcc
module load openmpi

make gccdistributed

echo "----------------------------------"

TASKS=(1 2 4 8 16 32)

for t in "${TASKS[@]}"; do
    echo "MPI processes = $t"
    mpirun -np $t ./main_distributed 4 3 10000 pop_128_128.dat
    echo "----------------------------------"
done