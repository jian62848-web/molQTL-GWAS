#!/bin/bash
#SBATCH -J svlearn

cd ~/SVLearn/out/alt_align
ls *.sorted.bam | xargs -n 1 basename -s .sorted.bam > ~/SVLearn/svlearn_samples.txt

## All ids
SAMPLE_LIST="svlearn_samples.txt"

# back to pipeline path
cd /public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn

for i in $(cat $SAMPLE_LIST); do
    
    JOB1=$(sbatch --parsable 01alignFeature.sh $i)
    echo "Sample $i: Job 01 submitted, ID: $JOB1"

    JOB_REF=$(sbatch --parsable --dependency=afterok:$JOB1 02call_ref.sh $i)
    echo "Sample $i: Job 02 (Ref) submitted, ID: $JOB_REF"

    JOB_ALT=$(sbatch --parsable --dependency=afterok:$JOB1 03call_alt.sh $i)
    echo "Sample $i: Job 02 (Alt) submitted, ID: $JOB_ALT"

    JOB_Merge=$(sbatch --parsable --dependency=afterok:$JOB_REF:$JOB_ALT 04merge.sh $i)
    echo "Sample $i: Job Merge submitted, ID: $JOB_Merge"

    JOB_GT=$(sbatch --parsable --dependency=afterok:$JOB_Merge 05genotype.sh $i)
    echo "Sample $i: Job Genotype submitted, ID: $JOB_GT"
    
    echo "Sample $i: Pipeline chain submitted successfully."
    echo "------------------------------------------------"
done
