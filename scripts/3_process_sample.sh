#!/bin/bash
#
#SBATCH --job-name=3_process_sample
#SBATCH --mem=32GB
#SBATCH --cpus-per-task=2
#SBATCH --time=24:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
BED_INTERVAL=$2
TARGETS_INTERVAL=$3
REFERENCE_DIR=$4
CLEAN_DEEP_SEQ_TOOL_DIR=$5
PROJECT=$6

echo -e "START: $(date)\nClean Deep Seq Pipeline\nErr out dir: $STD_ERR_OUT_DIR\nFastq dir: $FASTQ_DIR\nResults dir: $RESULTS_DIR\nBed interval: $BED_INTERVAL\nTargets interval: $TARGETS_INTERVAL"
cd $RESULTS_DIR

ml perl R/3.6.1
ml biology bwa bedtools samtools gatk

SAMPLE=$(find ${FASTQ_DIR}/ -maxdepth 1 -name "*${R1_SUFFIX}" -exec basename {} \; | \
    grep -v "Undetermined" | sed "s/${R1_SUFFIX}//" | sed -n ${SLURM_ARRAY_TASK_ID}p)
SPLIT_DIR="${RESULTS_DIR}/split_aligning_$SAMPLE"

# File and directory paths (reference files available in /oak/stanford/groups/cgawag/Reference_Files/)
MIN_VISUAL_COVERAGE=10000
READS_PER_SPLIT=5000000
REF_GENOME="${REFERENCE_DIR}/Homo_sapiens_assembly38_bedtools.genome" # .genome or .fai file produced from samtools faidx function
COVERAGE_OUT="${SAMPLE}.targets_coverage.tsv"
INTERSECTION_OUT="${SAMPLE}.targets_intersections.txt"
HS_METRICS="${SAMPLE}.targets_interval_hs_metrics.txt"

echo "Sample: $SAMPLE"

echo "### Combining BAMs ### - START: $(date)"
BAM_FILENAMES=( $(ls split_aligning_${SAMPLE}/${SAMPLE}_split_[0-9]*.bam) )
if [ ${#BAM_FILENAMES[@]} -eq 1 ]; then # A single bam entry, so no merging is occurring
    mv ${BAM_FILENAMES[@]} ${SAMPLE}.bam
else
    samtools merge ${SAMPLE}.bam ${BAM_FILENAMES[@]}
fi
samtools index ${SAMPLE}.bam
echo "### Combining BAMs ### - END: $(date)"

echo "### Running CleanDeepSeq ### - START: $(date)"
sh ${CLEAN_DEEP_SEQ_TOOL_DIR}/countbam_slim.sh ${SAMPLE}.bam $MIN_VISUAL_COVERAGE $RESULTS_DIR
echo "### Running CleanDeepSeq ### - END: $(date)"

echo "### Calculating QC metrics ### - START: $(date)"
# I don't think -mean from bedtools coverage should be here, I don't think it's supported anymore
echo -e "chr\tstart\tend\tcovered_features\tcovered_bases\tbed_length\tbreadth_coverage_fraction" > $COVERAGE_OUT
bedtools coverage -g $REF_GENOME -sorted -a ${PROJECT}.temporary_3_column_bed_interval_file -b ${SAMPLE}.bam >> $COVERAGE_OUT
echo "Coverage calculated"
bedtools intersect -u -sorted -g $REF_GENOME -a ${SAMPLE}.bam -b $BED_INTERVAL | samtools sort -n - | cut -f 1 | uniq | wc -l > $INTERSECTION_OUT
echo "Intersect calculated"
gatk CollectHsMetrics -I ${SAMPLE}.bam -O $HS_METRICS -BI $TARGETS_INTERVAL -TI $TARGETS_INTERVAL --VALIDATION_STRINGENCY SILENT
echo "HS metrics calculated"
echo "### Calculating QC Metrics ### - END: $(date)"

if [ -f ${SAMPLE}.bam ]; then
    echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"
    rm -r split_aligning_${SAMPLE}
else
    echo "Final file ${SAMPLE}.bam not found. Exiting with code 1"
    exit 1
fi