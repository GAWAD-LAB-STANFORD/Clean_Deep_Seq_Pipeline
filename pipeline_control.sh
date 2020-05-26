#!/bin/bash
#
#SBATCH --job-name=pipeline_control
#SBATCH --mem=15GB
#SBATCH --cpus-per-task=1
#SBATCH --time=2-00:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
PIPELINE_DIR="$( cd "$( dirname "$0" )" && pwd )"
HELP="\
Purpose: \n\t\
    This pipeline is built to call all single nucleotide variants from targeted deep sequencing panel pair-end fastq.gz files using the CleanDeepSeq tool \n\n\
Get detailed help from the submit_all.sh script: \n\t\
    sh ${PIPELINE_DIR}/submit_all.sh --help \n\n\
For more information, read the README.md"
PIPELINE_DIR=

# Reads in command line option arguments and assigns them to variables
while [ "$1" != "" ]; do
    case $1 in
        -h | --help )               echo -e $HELP
                                    exit 0
                                    ;;
        -b | --run_dir )            shift
                                    RUN_DIR=$1
                                    ;;
        --sample_sheet )            shift
                                    SAMPLE_SHEET=$1
                                    ;;
        --R1_suffix )               shift
                                    R1_SUFFIX=$1
                                    ;;
        --R2_suffix )               shift
                                    R2_SUFFIX=$1
                                    ;;
        --err_out_dir )             shift
                                    STD_ERR_OUT_DIR=$1
                                    ;;
        -f | --fastq_dir )          shift
                                    FASTQ_DIR=$1
                                    ;;
        -r | --results_dir )        shift
                                    RESULTS_DIR=$1
                                    ;;
        -i | --bed_interval )       shift
                                    BED_INTERVAL=$1
                                    ;;
        -t | --targets_interval)    shift
                                    TARGETS_INTERVAL=$1
                                    ;;
        -d | --pipeline_dir )       shift
                                    PIPELINE_DIR=$1
                                    ;;
        -p | --project )            shift
                                    PROJECT=$1
                                    ;;
    esac
    shift
done
REFERENCE_DIR="/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38"
SCRIPT_DIR="${PIPELINE_DIR}/scripts"
CLEAN_DEEP_SEQ_TOOL_DIR="${PIPELINE_DIR}/CleanDeepSeq_Tool"
ANNOVAR_DIR="/oak/stanford/groups/cgawad/Reference_Files/ANNOVAR"
READS_PER_SPLIT=5000000


# Ensure variables are set, set undefined variables, and enter results directory
if [ -z $STD_ERR_OUT_DIR ] || [ -z $FASTQ_DIR ] || [ -z $RESULTS_DIR ] || [ -z $BED_INTERVAL ] || [ -z $TARGETS_INTERVAL ] || [ -z $PROJECT ] || [ -z $PIPELINE_DIR ]; then
    echo "Variables not supplied correctly. Use -h/--help options for assistance. Exiting with code 1"
    exit 1
fi
echo -e "START: $(date)\nClean Deep Seq Pipeline\nErr out dir: $STD_ERR_OUT_DIR\nFastq dir: $FASTQ_DIR\nResults dir: $RESULTS_DIR\nBed interval: $BED_INTERVAL\nTargets interval: $TARGETS_INTERVAL\nProject: $PROJECT"
cd $RESULTS_DIR

ml R/3.6.1


# Demultiplexing option
if [ ! -z $RUN_DIR ]; then
    echo "### Demultiplexing ### - START: $(date)"
    if [ -z $SAMPLE_SHEET ]; then
        SAMPLE_SHEET="${RUN_DIR}/SampleSheet.csv"
    fi
    if [ ! -f $SAMPLE_SHEET ]; then
        echo "Sample sheet $SAMPLE_SHEET not found. Exiting with code 1"
        exit 1
    fi
    echo -e "Run dir: $RUN_DIR\nSample sheet: $SAMPLE_SHEET"
    sbatch --wait -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
        ${SCRIPT_DIR}/0_demultiplexer.sh --run_dir $RUN_DIR --sample_sheet $SAMPLE_SHEET --fastq_dir $FASTQ_DIR
    if [ $(find $FASTQ_DIR -name "*.fastq.gz" | wc -l) -eq 0 ]; then
        echo "No fastq.gz files found in fastq dir. Exiting with code 1"
        exit 1
    fi
    find $FASTQ_DIR -name "*.fastq.gz" -exec mv {} ${FASTQ_DIR}/ \;
    BCL_SIZE=$(du -sh $RUN_DIR | cut -f 1)
    UND_SIZE=$(du -shc ${FASTQ_DIR}/Undetermined*.fastq.gz | tail -n 1 | cut -f 1)
    FASTQ_SIZE=$(ls ${FASTQ_DIR}/*.fastq.gz | grep -v "Undetermined\|extracted" | xargs du -shc | tail -n 1 | cut -f 1)
    echo -e "$BCL_SIZE run dir produced $UND_SIZE of undetermined fastq.gz and $FASTQ_SIZE of determined fastq.gz"
    echo "### Demultiplexing ### - END: $(date)"
fi


if [ -z $R1_SUFFIX ] || [ -z $R2_SUFFIX ]; then
    R1_SUFFIX="_L001_R1_001.fastq.gz"
    R2_SUFFIX="_L001_R2_001.fastq.gz"
    if [ $(find ${FASTQ_DIR}/ -maxdepth 1 -name "*${R1_SUFFIX}" | wc -l) -eq 0 ]; then
        R1_SUFFIX="_R1_001.fastq.gz"
        R2_SUFFIX="_R2_001.fastq.gz"
    fi
fi
SAMPLE_ARRAY=( $(find ${FASTQ_DIR}/ -maxdepth 1 -name "*${R1_SUFFIX}" -exec basename {} \; | \
    grep -v "Undetermined" | sed "s/${R1_SUFFIX}//") )
if [ ${#SAMPLE_ARRAY[@]} -eq 0 ]; then
    echo "No fastq.gz files found in the sample directory. Exiting with code 1"
    exit 1
else
    echo -e "Number of samples: ${#SAMPLE_ARRAY[@]}\nSamples: ${SAMPLE_ARRAY[@]}"
fi


cut -f 1,2,3 $BED_INTERVAL > ${PROJECT}.temporary_3_column_bed_interval_file


echo "### Splitting Fastqs ### - START: $(date)"
JOB_COUNT=${#SAMPLE_ARRAY[@]}
echo -e "Reads per align job: $READS_PER_SPLIT\nSplit jobs to run: $JOB_COUNT"
SPLIT_JOB=$(sbatch --parsable --wait -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
    --array=1-${JOB_COUNT} ${SCRIPT_DIR}/1_split_fastqs.sh \
    $FASTQ_DIR $RESULTS_DIR $R1_SUFFIX $R2_SUFFIX $READS_PER_SPLIT $TOOLS_DIR)
if [ $(ls -d split_aligning* | wc -l) -eq $JOB_COUNT ]; then
    rm ${STD_ERR_OUT_DIR}/${SPLIT_JOB}*1_split_fastqs.out ${STD_ERR_OUT_DIR}/${SPLIT_JOB}*1_split_fastqs.err
else
    echo "$(ls -d split_aligning* | wc -l) split dirs found but expected $JOB_COUNT. Exiting with code 1"
    exit 1
fi
echo "### Splitting Fastqs ### - END: $(date)"


echo "### Aligning Fastqs ### - START: $(date)"
SAMPLES_STRING=$( IFS=$':'; echo "${SAMPLE_ARRAY[*]}" )
JOB_COUNT=0
for SAMPLE in ${SAMPLE_ARRAY[@]}; do
    JOB_COUNT=$(echo $JOB_COUNT $(ls split_aligning_${SAMPLE}/${SAMPLE}_R1_split_[0-9]*.fastq | wc -l) | awk '{print $1 + $2 }')
done
echo -e "Align jobs to run: $JOB_COUNT"
ALIGN_JOB=$(sbatch --dependency=afterok:$SPLIT_JOB --parsable --wait -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
    --array=1-$JOB_COUNT ${SCRIPT_DIR}/2_align_reads.sh $RESULTS_DIR $REF_FASTA $SAMPLES_STRING)
echo "Submitted batch job $ALIGN_JOB"
ALIGNED_BAMS_FOUND=0
for SAMPLE in ${SAMPLE_ARRAY[@]}; do
    ALIGNED_BAMS_FOUND=$(echo $ALIGNED_BAMS_FOUND $(ls split_aligning_${SAMPLE}/${SAMPLE}_split_[0-9]*.bam | wc -l) | awk '{print $1 + $2 }')
done
if [ $ALIGNED_BAMS_FOUND -eq $JOB_COUNT ]; then
    rm ${STD_ERR_OUT_DIR}/${ALIGN_JOB}*2_align_reads.out ${STD_ERR_OUT_DIR}/${ALIGN_JOB}*2_align_reads.err
else
    echo "$ALIGNED_BAMS_FOUND BAM files found but expected $JOB_COUNT. Exiting with code 1"
    exit 1
fi
echo "### Aligning Fastqs ### - END: $(date)"


echo "### Processing samples ### - START: $(date)"
SAMPLES_STRING=$( IFS=$':'; echo "${SAMPLE_ARRAY[*]}" )
JOB_COUNT=${#SAMPLE_ARRAY[@]}
echo "Process sample jobs to run: $JOB_COUNT"
SAMPLE_JOB=$(sbatch --dependency=afterok:$ALIGN_JOB --parsable --wait -e $STD_ERR_OUT_DIR/%A_%a_%x.err -o $STD_ERR_OUT_DIR/%A_%a_%x.out \
    --array=1-${JOB_COUNT} ${SCRIPT_DIR}/3_process_sample.sh \
    $RESULTS_DIR $BED_INTERVAL $TARGETS_INTERVAL $REFERENCE_DIR $CLEAN_DEEP_SEQ_TOOL_DIR $PROJECT)
echo "Submitted batch job $SAMPLE_JOB"
if [ $(ls *.bam | wc -l) -ne $JOB_COUNT ]; then
    echo "$(ls *.bam | wc -l) BAM files found but expected $JOB_COUNT. Exiting with code 1"
    exit 1
fi
echo "### Processing samples ### - END: $(date)"


echo "### Summarizing metrics ### - START: $(date)"
SAMPLE_READ_COUNTS="${PROJECT}.sample_read_counts.tsv"
READ_COUNT_SUFFIX=".read_counts.tsv"
READ_COUNT_FILENAMES=( $(ls *${READ_COUNT_SUFFIX}) )
head -n 1 ${READ_COUNT_FILENAMES[0]} > $SAMPLE_READ_COUNTS
for i in ${READ_COUNT_FILENAMES[@]}; do tail -n +2 $i; done >> $SAMPLE_READ_COUNTS
rm ${READ_COUNT_FILENAMES[@]}
if [ ! -z $RUN_DIR ]; then
    DESIRED_CLUSTER_DENSITY=$(sed -n $(grep -n "Lane" $SAMPLE_SHEET | sed "s/:Lane.*//" | \
        awk '{print $1 + 1}')p $SAMPLE_SHEET | cut -d , -f $(grep "Lane" $SAMPLE_SHEET | \
        sed "s/,/\n/g" | nl | grep "Desired_Cluster_Density" | cut -f 1))
    INITAL_CONCENTRATION_COLUMN=$(grep "Initial_Concentration" $SAMPLE_SHEET | tr , "\n" | nl | grep "Initial_Concentration" | cut -f 1)
    LIBRARY_GROUP_COLUMN=$(grep "Library_Group" $SAMPLE_SHEET | tr , "\n" | nl | grep "Library_Group" | cut -f 1)
    if [ ! -z $INITAL_CONCENTRATION_COLUMN ] && [ ! -z $DESIRED_CLUSTER_DENSITY ]; then
        echo "### Calculating library concentration corrections ### - START: $(date)"
        cat $SAMPLE_READ_COUNTS > ${SAMPLE_READ_COUNTS}.temp
        tail -n +$(cat -n $SAMPLE_SHEET | grep "Initial_Concentration" | cut -f 1 | tr -d '[:blank:]') $SAMPLE_SHEET | \
            cut -d , -f $INITAL_CONCENTRATION_COLUMN | awk '{print tolower($0)}' | \
            paste ${SAMPLE_READ_COUNTS}.temp - > $SAMPLE_READ_COUNTS
        if [ ! -z $LIBRARY_GROUP_COLUMN ]; then
            cat $SAMPLE_READ_COUNTS > ${SAMPLE_READ_COUNTS}.temp
            tail -n +$(cat -n $SAMPLE_SHEET | grep "Library_Group" | cut -f 1 | tr -d '[:blank:]') $SAMPLE_SHEET | \
                cut -d , -f $LIBRARY_GROUP_COLUMN | awk '{print tolower($0)}' | \
                paste ${SAMPLE_READ_COUNTS}.temp - > $SAMPLE_READ_COUNTS
        fi
        rm ${SAMPLE_READ_COUNTS}.temp
        Rscript ${SCRIPT_DIR}/correct_library_concentrations.R \
            "${RUN_DIR}/RunCompletionStatus.xml" $DESIRED_CLUSTER_DENSITY $SAMPLE_READ_COUNTS $PROJECT
        echo "### Calculating library concentration corrections ### - END: $(date)"
    fi
fi

HS_METRICS_SUFFIX=".targets_interval_hs_metrics.txt"
HS_METRICS_FILENAMES=( $(ls *${HS_METRICS_SUFFIX}) )
echo -e sample"\t"$(head -n 7 ${HS_METRICS_FILENAMES[0]} | tail -n 1) | sed 's/ /\t/g' > ${PROJECT}.merged_hs_metrics.tsv
for i in ${HS_METRICS_FILENAMES[@]}; do echo -e $(echo $i | sed "s/$HS_METRICS_SUFFIX//")"\t"$(head -n 8 $i | tail -n 1); done | sed 's/ /\t/g' >> ${PROJECT}.merged_hs_metrics.tsv
rm ${HS_METRICS_FILENAMES[@]}

INTERSECT_SUFFIX=".targets_intersections.txt"
INTERSECT_FILENAMES=( $(ls *$INTERSECT_SUFFIX) )
echo -e "sample\tn_intersecting_reads" > ${PROJECT}.merged_intersecting_reads.tsv
for i in ${INTERSECT_FILENAMES[@]}; do echo -e $(echo $i | sed "s/$INTERSECT_SUFFIX//")"\t"$(cat $i); done >> ${PROJECT}.merged_intersecting_reads.tsv
rm ${INTERSECT_FILENAMES[@]}

COVERAGE_SUFFIX=".targets_coverage.tsv"
COVERAGE_FILENAMES=( $(ls *$COVERAGE_SUFFIX) )
for i in ${COVERAGE_FILENAMES[@]}; do
    SAMPLE=$(echo $i | sed "s/$COVERAGE_SUFFIX//")
    cut -f 4,7 $i | sed "s/covered_features/${SAMPLE}_depth/" | \
        sed "s/breadth_coverage_fraction/${SAMPLE}_breadth/" > ${SAMPLE}.temp_coverage.tsv
done
TEMP_COVERAGE_FILENAMES=( $(ls *.temp_coverage.tsv) )
cut -f 1,2,3,6 ${COVERAGE_FILENAMES[0]} | paste - ${TEMP_COVERAGE_FILENAMES[@]} > ${PROJECT}.merged_coverage.tsv
rm ${COVERAGE_FILENAMES[@]} ${TEMP_COVERAGE_FILENAMES[@]}

Rscript ${SCRIPT_DIR}/graph_coverage.R ${PROJECT}.merged_coverage.tsv $PROJECT
rm ${PROJECT}.temporary_3_column_bed_interval_file
echo "### Summarizing metrics ### - END: $(date)"


echo "### Processing variants ### - START: $(date)"
sbatch --dependency=afterok:$PHASE1 --wait -e $STD_ERR_OUT_DIR/%A_%x.err -o $STD_ERR_OUT_DIR/%A_%x.out \
    ${SCRIPT_DIR}/4_process_variants.sh \
    $RESULTS_DIR $BED_INTERVAL $PROJECT $SCRIPT_DIR $REFERENCE_DIR $ANNOVAR_DIR
echo "### Processing variants ### - END: $(date)"


echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"