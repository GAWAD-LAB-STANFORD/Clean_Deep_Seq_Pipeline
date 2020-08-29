#!/bin/bash
#
#SBATCH --job-name=3_process_sample
#SBATCH --mem=32GB
#SBATCH --cpus-per-task=2
#SBATCH --time=24:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
TARGETS_BED=$2
INTERVAL_LIST=$3
REFERENCE_DIR=$4
CLEAN_DEEP_SEQ_TOOL_DIR=$5
PROJECT=$6
ONLY_CALL_VARIANTS=$7
BAM_SUFFIX=$8
SAMPLE_ARRAY=( $(echo $9 | sed 's/:/ /g') )
SAMPLE=${SAMPLE_ARRAY[$(( $SLURM_ARRAY_TASK_ID - 1 ))]}

echo -e "START: $(date)\nClean Deep Seq Pipeline\nSlurm ID: $SLURM_ARRAY_TASK_ID\nSample: $SAMPLE"
echo -e "Results dir: $RESULTS_DIR\nTargets bed: $TARGETS_BED\nInterval list: $INTERVAL_LIST"
cd $RESULTS_DIR

ml perl R/4.0.2
ml biology bwa bedtools samtools gatk

# File and directory paths (reference files available in /oak/stanford/groups/cgawag/Reference_Files/)
MIN_VISUAL_COVERAGE=10000
READS_PER_SPLIT=5000000
REF_GENOME="${REFERENCE_DIR}/Homo_sapiens_assembly38_bedtools.genome" # .genome or .fai file produced from samtools faidx function

if [ $ONLY_CALL_VARIANTS -eq 0 ]; then
    echo "### Combining BAMs ### - START: $(date)"
    BAM_FILENAMES=( $(ls split_aligning_${SAMPLE}/${SAMPLE}_split_[0-9]*${BAM_SUFFIX}) )
    if [ ${#BAM_FILENAMES[@]} -eq 1 ]; then # A single bam entry, so no merging is occurring
        mv ${BAM_FILENAMES[@]} ${SAMPLE}${BAM_SUFFIX}
    else
        samtools merge ${SAMPLE}${BAM_SUFFIX} ${BAM_FILENAMES[@]}
    fi
    echo "### Combining BAMs ### - END: $(date)"
fi
if [ ! -f ${SAMPLE}${BAM_SUFFIX}.bai ]; then
    samtools index ${SAMPLE}${BAM_SUFFIX}
fi

echo "### Running CleanDeepSeq ### - START: $(date)"
sh ${CLEAN_DEEP_SEQ_TOOL_DIR}/countbam_slim.sh ${SAMPLE}${BAM_SUFFIX} $MIN_VISUAL_COVERAGE $RESULTS_DIR
echo "### Running CleanDeepSeq ### - END: $(date)"

echo "### Calculating QC metrics ### - START: $(date)"
# I don't think -mean from bedtools coverage should be here, I don't think it's supported anymore
bedtools bamtobed -i ${SAMPLE}${BAM_SUFFIX} | cut -f 1-3 > ${SAMPLE}.bed
echo "Bam to bed conversion done"
echo -e "chr\tstart\tend\tcovered_features\tcovered_bases\tbed_length\tbreadth_coverage_fraction" > ${SAMPLE}.targets_coverage.tsv
bedtools coverage -g $REF_GENOME -sorted -a ${PROJECT}.temporary_3_column_bed_interval_file -b ${SAMPLE}.bed >> ${SAMPLE}.targets_coverage.tsv
echo "Coverage calculated"
bedtools intersect -u -sorted -g $REF_GENOME -a $TARGETS_BED -b ${SAMPLE}.bed | samtools sort -n - | cut -f 1 | uniq | wc -l > ${SAMPLE}.targets_intersections.txt
echo "Intersect calculated"
gatk CollectHsMetrics -I ${SAMPLE}${BAM_SUFFIX} -O ${SAMPLE}.targets_interval_hs_metrics.txt -BI $INTERVAL_LIST -TI $INTERVAL_LIST --VALIDATION_STRINGENCY SILENT
echo "HS metrics calculated"
echo "### Calculating QC Metrics ### - END: $(date)"

if [ $ONLY_CALL_VARIANTS -eq 0 ]; then
    if [ ! -f ${SAMPLE}${BAM_SUFFIX} ]; then
        echo "Final file ${SAMPLE}${BAM_SUFFIX} not found. Exiting with code 1"
        exit 1
    fi
    rm -r split_aligning_${SAMPLE}
fi
if [ ! -f counts.${SAMPLE}${BAM_SUFFIX}.txt ]; then
    echo "Final file counts.${SAMPLE}${BAM_SUFFIX}.txt not found. Exiting with code 1"
    exit 1
fi
rm ${SAMPLE}.bed
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"