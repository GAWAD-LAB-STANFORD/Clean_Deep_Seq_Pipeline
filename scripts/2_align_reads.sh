#!/bin/bash
#
#SBATCH --job-name=2_align_reads
#SBATCH --mem=15GB
#SBATCH --cpus-per-task=1
#SBATCH --time=1-00:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
REF_FASTA=$2
TOOLS_DIR=$3
SKIP_TRIMMOMATIC=$4
FASTQ_ARRAY=( $(echo $5 | sed 's/:/ /g') )
FASTQ=${FASTQ_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}

SPLIT_DIR=$(dirname $FASTQ)
R1_FASTQ=$(basename $FASTQ)
R2_FASTQ=$(echo $R1_FASTQ | sed "s/_R1_split_/_R2_split_/")
SPLIT_NUM=$(echo $R1_FASTQ | sed "s/.*_R1_split_//" | sed "s/.fastq//")
SAMPLE=$(echo $R1_FASTQ | sed "s/_R1_split_.*//")
ALIGNED_BAM=$(echo $R1_FASTQ | sed "s/_R1_split_.*/_split_${SPLIT_NUM}.bam/")

echo -e "START: $(date)\nWGS WES Pipeline\nSlurm ID: $SLURM_ARRAY_TASK_ID\nSplit dir: $SPLIT_DIR\nR1 fastq: $R1_FASTQ\nSplit num: $SPLIT_NUM\nSample: $SAMPLE"
cd $RESULTS_DIR

ml biology bwa samtools java gsl

if [ $SKIP_TRIMMOMATIC -eq 0 ]; then
    UNTRIMMED_R1_FASTQ=$R1_FASTQ
    UNTRIMMED_R2_FASTQ=$R2_FASTQ
    R1_FASTQ=$(echo $UNTRIMMED_R1_FASTQ | sed "s/_R1_split_/_R1_trimmed_split_/")
    R2_FASTQ=$(echo $UNTRIMMED_R2_FASTQ | sed "s/_R2_split_/_R2_trimmed_split_/")
    UNPAIRED_R1_FASTQ=$(echo $UNTRIMMED_R1_FASTQ | sed "s/_R1_split_/_R1_trimmed_unpaired_split_/")
    UNPAIRED_R2_FASTQ=$(echo $UNTRIMMED_R2_FASTQ | sed "s/_R2_split_/_R2_trimmed_unpaired_split_/")

    echo "### Trimming fastqs ### - START: $(date)"
    java -jar ${TOOLS_DIR}/Trimmomatic-0.35/trimmomatic-0.35.jar PE -phred33 -trimlog \
        ${SAMPLE}_${SPLIT_NUM}_trimmomatic_log.txt \
        ${SPLIT_DIR}/${UNTRIMMED_R1_FASTQ} ${SPLIT_DIR}/${UNTRIMMED_R2_FASTQ} \
        ${SPLIT_DIR}/${R1_FASTQ} ${SPLIT_DIR}/${UNPAIRED_R1_FASTQ} \
        ${SPLIT_DIR}/${R2_FASTQ} ${SPLIT_DIR}/${UNPAIRED_R2_FASTQ} \
        ILLUMINACLIP:${TOOLS_DIR}/Trimmomatic-0.35/adapters/TruSeq3-PE-2.fa:2:30:10:2:keepBothReads \
        LEADING:3 TRAILING:3 MINLEN:36
    echo "### Trimming fastqs ### - END: $(date)"
fi

bwa mem -M $REF_FASTA ${SPLIT_DIR}/${R1_FASTQ} ${SPLIT_DIR}/${R2_FASTQ} | \
    samtools view -b - | samtools sort -o ${SPLIT_DIR}/${ALIGNED_BAM} -

if [ $SKIP_TRIMMOMATIC -eq 0 ]; then
    rm ${SAMPLE}_${SPLIT_NUM}_trimmomatic_log.txt
    rm ${SPLIT_DIR}/${R1_FASTQ} ${SPLIT_DIR}/${R2_FASTQ}
    rm ${SPLIT_DIR}/${UNPAIRED_R1_FASTQ} ${SPLIT_DIR}/${UNPAIRED_R2_FASTQ}
fi
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"