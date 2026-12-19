#!/bin/bash
#SBATCH -p Cnode_all
#SBATCH -c 25 
#SBATCH --mem=160G
#SBATCH -J bwa_array
#SBATCH --array=0-420%10
#SBATCH --exclude=cnode2041

REF="/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn/03.mapping/02.AltGenome/index/alt.fasta"
DATA_DIR="/public/home/99017/00data/900cow-wgs/F25A040003830_COWlfjkR_20250807111623"
WORKSPACE="/public/home/99017/02users/sj/SV_GTEx/01SV_call/SVLearn/out/alt_align"

SAMPLES=($(ls -d ${DATA_DIR}/*/ | xargs -n 1 basename))
SAMPLE_ID=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
echo "Current Task ID: $SLURM_ARRAY_TASK_ID"
echo "Processing Sample: $SAMPLE_ID"

if [ -z "$SAMPLE_ID" ]; then echo "No sample for index $SLURM_ARRAY_TASK_ID"; exit 0; fi

FQ1="${DATA_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_1.fq.gz"
FQ2="${DATA_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_2.fq.gz"
OUTPUT_BAM="${WORKSPACE}/${SAMPLE_ID}.sorted.bam"

echo "Processing Sample: $SAMPLE_ID on $(hostname)"

bwa-mem2 mem -t 16 -M -Y \
    -R "@RG\tID:${SAMPLE_ID}\tSM:${SAMPLE_ID}\tPL:ILLUMINA" \
    $REF $FQ1 $FQ2 | \
    samtools view -Shb - | \
    samtools sort -@ 8 -m 2G -o $OUTPUT_BAM

samtools index $OUTPUT_BAM
echo "Sample $SAMPLE_ID completed at $(date)"