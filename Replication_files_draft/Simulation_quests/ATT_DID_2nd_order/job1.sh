#!/bin/bash
#SBATCH -A b1048 
#SBATCH -p b1048 
#SBATCH --mem=22G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=28
#SBATCH -t 3:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=amilcare@u.northwestern.edu
#SBATCH --job-name=main_case1



# unload any modules that carried over from your command line session
module purge

# load modules you need to use
module load matlab/r2018a


# A command you actually want to execute:
matlab -nosplash -nodesktop -singleCompThread -r main_case1