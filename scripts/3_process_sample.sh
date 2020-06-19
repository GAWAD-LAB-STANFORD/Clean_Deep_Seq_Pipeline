#!/bin/bash
#
#SBATCH --job-name=3_process_sample
#SBATCH --mem=32GB
#SBATCH --cpus-per-task=2
#SBATCH --time=24:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
PANEL_BED=$2
PANEL_INTERVAL_LIST=$3
REFERENCE_DIR=$4
CLEAN_DEEP_SEQ_TOOL_DIR=$5
PROJECT=$6
SAMPLE_ARRAY=( $(echo $7 | sed 's/:/ /g') )
SAMPLE=${SAMPLE_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}

echo -e "START: $(date)\nClean Deep Seq Pipeline\nSlurm ID: $SLURM_ARRAY_TASK_ID\nSample: $SAMPLE"
echo "Results dir: $RESULTS_DIR\nPanel bed: $PANEL_BED\nPanel interval list: $PANEL_INTERVAL_LIST"
cd $RESULTS_DIR

ml perl R/3.6.1
ml biology bwa bedtools samtools gatk

# File and directory paths (reference files available in /oak/stanford/groups/cgawag/Reference_Files/)
MIN_VISUAL_COVERAGE=10000
READS_PER_SPLIT=5000000
REF_GENOME="${REFERENCE_DIR}/Homo_sapiens_assembly38_bedtools.genome" # .genome or .fai file produced from samtools faidx function
COVERAGE_OUT="${SAMPLE}.targets_coverage.tsv"
INTERSECTION_OUT="${SAMPLE}.targets_intersections.txt"
HS_METRICS="${SAMPLE}.targets_interval_hs_metrics.txt"

echo ""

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
bedtools bamtobed -i ${SAMPLE}.bam | cut -f 1-3 > ${SAMPLE}.bed
echo "Bam to bed conversion done"
echo -e "chr\tstart\tend\tcovered_features\tcovered_bases\tbed_length\tbreadth_coverage_fraction" > $COVERAGE_OUT
bedtools coverage -g $REF_GENOME -sorted -a ${PROJECT}.temporary_3_column_bed_interval_file -b ${SAMPLE}.bed >> $COVERAGE_OUT
echo "Coverage calculated"
bedtools intersect -u -sorted -g $REF_GENOME -a $PANEL_BED -b ${SAMPLE}.bed | samtools sort -n - | cut -f 1 | uniq | wc -l > $INTERSECTION_OUT
echo "Intersect calculated"
gatk CollectHsMetrics -I ${SAMPLE}.bam -O $HS_METRICS -BI $PANEL_INTERVAL_LIST -TI $PANEL_INTERVAL_LIST --VALIDATION_STRINGENCY SILENT
echo "HS metrics calculated"
echo "### Calculating QC Metrics ### - END: $(date)"

if [ ! -f ${SAMPLE}.bam ]; then
    echo "Final file ${SAMPLE}.bam not found. Exiting with code 1"
    exit 1
fi
rm -r split_aligning_${SAMPLE} ${SAMPLE}.bed
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"