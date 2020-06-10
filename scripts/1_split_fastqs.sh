#!/bin/bash
#
#SBATCH --job-name=1_split_fastqs
#SBATCH --mem=32GB
#SBATCH --cpus-per-task=2
#SBATCH --time=3-00:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
FASTQ_DIR=$1
RESULTS_DIR=$2
R1_SUFFIX=$3
R2_SUFFIX=$4
READS_PER_SPLIT=$5
TOOLS_DIR=$6

echo -e "START: $(date)\nClean Deep Seq Pipeline\nSlurm ID: $SLURM_ARRAY_TASK_ID\nFastq dir: $FASTQ_DIR\nResults dir: $RESULTS_DIR"
cd $RESULTS_DIR

ml R/3.6.1 java gsl python/3.6.1 perl

echo "START: $(date)"
SAMPLE=$(find ${FASTQ_DIR}/ -maxdepth 1 -name "*${R1_SUFFIX}" -exec basename {} \; | \
    grep -v "Undetermined" | sed "s/${R1_SUFFIX}//" | sed -n ${SLURM_ARRAY_TASK_ID}p)

R1_FASTQ="${FASTQ_DIR}/${SAMPLE}${R1_SUFFIX}"
R2_FASTQ="${FASTQ_DIR}/${SAMPLE}${R2_SUFFIX}"


SPLIT_DIR="${RESULTS_DIR}/split_aligning_$SAMPLE"
echo "Sample: $SAMPLE"


echo "### Trimming fastqs ### - START: $(date)"
java -jar ${TOOLS_DIR}/Trimmomatic-0.35/trimmomatic-0.35.jar PE -phred33 -trimlog \
    ${SAMPLE}_trimmomatic_log.txt $R1_FASTQ $R2_FASTQ \
    ${SAMPLE}_trimmed${R1_SUFFIX} ${SAMPLE}_unpaired_trimmed${R1_SUFFIX} \
    ${SAMPLE}_trimmed${R2_SUFFIX} ${SAMPLE}_unpaired_trimmed${R2_SUFFIX} \
    ILLUMINACLIP:${TOOLS_DIR}/Trimmomatic-0.35/adapters/TruSeq3-PE-2.fa:2:30:10:2:keepBothReads \
    LEADING:3 TRAILING:3 MINLEN:36
echo "### Trimming fastqs ### - END: $(date)"


echo "### Counting fastq read counts ### - START: $(date)"
PRE_TRIM_READ_COUNT=$(echo $(zcat $R1_FASTQ | wc -l ) \
    $(zcat $R2_FASTQ | wc -l) | awk '{ print ($1 + $2) / 4 }' )
PAIR_TRIM_READ_COUNT=$(echo $(zcat ${SAMPLE}_trimmed${R1_SUFFIX} | wc -l ) \
    $(zcat ${SAMPLE}_trimmed${R2_SUFFIX} | wc -l) | awk '{ print ($1 + $2) / 4 }' )
UNPAIR_TRIM_READ_COUNT=$(echo $(zcat ${SAMPLE}_unpaired_trimmed${R1_SUFFIX} | wc -l ) \
    $(zcat ${SAMPLE}_unpaired_trimmed${R2_SUFFIX} | wc -l) | awk '{ print ($1 + $2) / 4 }' )
echo -e "sample\tread_count\ttrimmed_read_count\tunpaired_trimmed_read_count" > ${SAMPLE}.read_counts.tsv
echo -e "$SAMPLE\t$PRE_TRIM_READ_COUNT\t$PAIR_TRIM_READ_COUNT\t$UNPAIR_TRIM_READ_COUNT" >> ${SAMPLE}.read_counts.tsv
echo "### Counting fastq read counts ### - END: $(date)"


echo "### Splitting Fastqs ### - START: $(date)"
if [ ! -d $SPLIT_DIR ]; then
    mkdir $SPLIT_DIR
    echo "Made directory to split fastqs: $SPLIT_DIR"
fi
LINES_PER_SPLIT=$(($READS_PER_SPLIT * 4))
zcat ${SAMPLE}_trimmed${R1_SUFFIX} | split --suffix-length=3 --numeric-suffixes=1 -l $LINES_PER_SPLIT - ${SPLIT_DIR}/${SAMPLE}_R1_split_
zcat ${SAMPLE}_trimmed${R2_SUFFIX} | split --suffix-length=3 --numeric-suffixes=1 -l $LINES_PER_SPLIT - ${SPLIT_DIR}/${SAMPLE}_R2_split_
for file in ${SPLIT_DIR}/${SAMPLE}*; do 
    mv $file ${file}.fastq; 
done
echo "### Splitting Fastqs ### - END: $(date)"

if [ $(ls split_aligning_${SAMPLE}/${SAMPLE}_R1_split_[0-9]*.fastq | wc -l) -eq 0 ]; then
    echo "No split fastqs found. Exiting with code 1"
    exit 1
fi
rm ${SAMPLE}_trimmomatic_log.txt
rm ${SAMPLE}_trimmed${R1_SUFFIX} ${SAMPLE}_trimmed${R2_SUFFIX}
rm ${SAMPLE}_unpaired_trimmed${R1_SUFFIX} ${SAMPLE}_unpaired_trimmed${R2_SUFFIX}
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"