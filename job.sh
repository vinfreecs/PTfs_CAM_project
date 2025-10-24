#!/bin/bash -l            
#SBATCH --nodes=1                  
#SBATCH --output=my_job_output.txt  
#SBATCH --ntasks=1                
#SBATCH --time=00:15:00            
#SBATCH --job-name=job123 
#SBATCH --export=NONE              
unset SLURM_EXPORT_ENV             # enable export of environment from this script to srun

module load likwid intel            # Setup job environment (load modules, stage data, ...)

make

./leaderboard.sh "" "likwid-pin -c 0-71 -q "        

make clean
