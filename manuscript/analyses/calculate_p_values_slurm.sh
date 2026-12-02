#!/bin/bash
#SBATCH --job-name=clin_p_val
#SBATCH --time=10:00:00
#SBATCH --account=marth-rw 
#SBATCH --partition=marth-shared-rw

#SBATCH -o ./slurm_out/%j.out 
#SBATCH -e ./slurm_out/%j.err
#SBATCH -a 0-900

IN_FILE=hits_table.tsv

NUM_HEADER_LINES=1
PYTHON_SCRIPT=calculate_p_values.py

# get data only lines
DATA_FILE="$SLURM_ARRAY_TASK_ID.temp.data_only.lines"
START_POINT=$(( $NUM_HEADER_LINES + 1 ))
cat $IN_FILE | tail -n +$START_POINT > $DATA_FILE

# find out how many lines we need to process
LINES_IN_FILE=$(cat $DATA_FILE | wc -l)
LINES_PER_JOB=$(( $LINES_IN_FILE / 900 + 1 )) # divisor must match upper array bound in header 

# do the work
ACTUAL_LAST_LINE=$(( $LINES_IN_FILE + $NUM_HEADER_LINES ))
for i in $(seq 1 $LINES_PER_JOB); do
    adj_idx=$(( $SLURM_ARRAY_TASK_ID * $LINES_PER_JOB + $i ))
    if [ $adj_idx -ge $ACTUAL_LAST_LINE ]; then
        rm $DATA_FILE
        exit
    else 
        head -n $adj_idx $DATA_FILE | tail -n 1 | python $PYTHON_SCRIPT >> out_$SLURM_ARRAY_TASK_ID.line # note: you might have to change this python point of call
    
    fi  
done

rm $DATA_FILE