#! /bin/bash
#SBATCH --time=10-00:00:000
#SBATCH --mem=50G
#SBATCH --cpus-per-task=1
#SBATCH --account=marth-rw
#SBATCH --partition=marth-rw
#SBATCH --job-name=similarity_calc
#SBATCH -o sim_calc_%j_%N.out
#SBATCH -e sim_calc_%j_%N.err

set -eou pipefail

METHOD=$1
FILE_NAME=$2
DATA_INFO=$3
KIND=$4
TERM_ROW=$5
ID_ROW=$6
SCRIPT_PATH='/your/path/to/script/'

python $SCRIPT_PATH/jaccard_similarity_calc.py $METHOD $FILE_NAME $DATA_INFO $KIND $TERM_ROW $ID_ROW

