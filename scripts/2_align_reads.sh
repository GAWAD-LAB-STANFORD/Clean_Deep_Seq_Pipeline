#!/bin/bash
#
#SBATCH --job-name=2_align_reads
#SBATCH --mem=15GB
#SBATCH --cpus-per-task=1
#SBATCH --time=23:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
REF_FASTA=$2
SAMPLE_ARRAY=( $(echo $3 | sed 's/:/ /g') )
FASTQ_ARRAY=()
for SAMPLE in ${SAMPLE_ARRAY[@]}; do
    FASTQ_ARRAY+=( $(ls split_aligning_${SAMPLE}/${SAMPLE}_R1_split_[0-9]*.fastq) )
done
FASTQ=${FASTQ_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}
SPLIT_DIR=$(dirname $FASTQ)
FASTQ_R1=$(basename $FASTQ)
FASTQ_R2=$(echo $FASTQ_R1 | sed "s/_R1_split_/_R2_split_/")
SPLIT_NUM=$(echo $FASTQ_R1 | sed "s/.*_R1_split_//" | sed "s/.fastq//")
ALIGNED_BAM=$(echo $FASTQ_R1 | sed "s/_R1_split_.*/_split_${SPLIT_NUM}.bam/")

echo -e "START: $(date)\nClean Deep Seq Pipeline\nSlurm ID: $SLURM_ARRAY_TASK_ID\nSplit dir: $SPLIT_DIR\nFastq R1: $FASTQ_R1\nSplit num: $SPLIT_NUM"
cd $RESULTS_DIR

ml biology bwa samtools

bwa mem -M $REF_FASTA ${SPLIT_DIR}/${FASTQ_R1} ${SPLIT_DIR}/${FASTQ_R2} | \
    samtools view -b - | samtools sort -o ${SPLIT_DIR}/${ALIGNED_BAM} -
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"