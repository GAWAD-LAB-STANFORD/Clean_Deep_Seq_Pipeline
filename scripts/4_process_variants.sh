#!/bin/bash
#
#SBATCH --job-name=4_process_variants
#SBATCH --mem=64GB
#SBATCH --cpus-per-task=4
#SBATCH --time=24:00:00
#SBATCH --partition=cgawad

START_TIME=$(date +%s)
RESULTS_DIR=$1
PANEL_BED=$2
PROJECT=$3
SCRIPT_DIR=$4
REFERENCE_DIR=$5
ANNOVAR_DIR=$6

echo -e "START: $(date)\nClean Deep Seq Pipeline\nResults dir: $RESULTS_DIR\nPanel bed: $PANEL_BED"
cd $RESULTS_DIR

ml R/3.6.1 java python/3.6.1 perl
ml biology bedtools py-biopython/1.70_py27
ml python/3.6.1 py-pandas/0.23.0_py36 py-numpy/1.14.3_py36

# Additional CleanDeepSeq filtering
MIN_READS_FOR_BASE_CALL=2
MIN_COVERAGE=1

# File and directory paths (reference files available in /oak/stanford/groups/cgawag/Reference_Files/)
REF_FASTA="${REFERENCE_DIR}/Homo_sapiens_assembly38.fasta"
TARGET_BASES_DETAILED="${PROJECT}.target_base_calls_detailed.tsv"
TARGET_BASES="${PROJECT}.target_base_calls.tsv"
FASTA_QUERY="${PROJECT}.target_fasta_query.bed"
REF_SEQ="${PROJECT}.target_base_calls_ref_seq.fa"
UNANNOTATED_VARIANTS_W_REF="${PROJECT}.unannotated_variants_with_ref.tsv"
AV_FILE="${PROJECT}.variants.avinput"
ANNOTATED_VARIANTS="${PROJECT}.annotated_variants.tsv"
FILTERED_VARIANTS="${PROJECT}.final_variants.tsv"
FILTERED_VARIANTS_SUMMARIZED="${PROJECT}.final_variants_summarized.tsv"

echo "START: $(date)"
echo "### Processing CleanDeepSeq counts ### - START: $(date)"
Rscript ${SCRIPT_DIR}/process_cleandeepseq_counts.R $PANEL_BED $TARGET_BASES_DETAILED \
    $TARGET_BASES $FASTA_QUERY $MIN_READS_FOR_BASE_CALL $MIN_COVERAGE
echo "### Processing CleanDeepSeq counts ### - END: $(date)"

echo "### Acquiring reference sequences ### - START: $(date)"
bedtools getfasta -fi $REF_FASTA -bed $FASTA_QUERY -fo $REF_SEQ
echo "### Acquiring reference sequences ### - END: $(date)"

echo "### Merging cleandeepseq and reference bases, removing reference matching base calls, and formating for avinput ### - START: $(date)"
python3 ${SCRIPT_DIR}/create_avinput_from_filtered_cleandeepseq.py $REF_SEQ $TARGET_BASES $UNANNOTATED_VARIANTS_W_REF $AV_FILE
echo "### Merging cleandeepseq and reference bases, removing reference matching base calls, and formating for avinput ### - END: $(date)"

echo "### Annotating the avinput files ### - START: $(date)"
perl ${ANNOVAR_DIR}/table_annovar.pl $AV_FILE -vcfinput -operation g,f,f,f,f,f,f \
        ${ANNOVAR_DIR}/humandb -buildver hg38 -nastring . -remove -otherinfo \
        -protocol refGene,avsnp150,dbnsfp35c,clinvar_20190305,cosmic91_coding,cosmic91_noncoding,gnomad211_exome
echo "### Annotating the avinput files ### - END: $(date)"

echo "### Adding characteristics to variants ### - START: $(date)"
Rscript ${SCRIPT_DIR}/add_characteristics_to_variants.R $UNANNOTATED_VARIANTS_W_REF \
    ${AV_FILE}.hg38_multianno.txt $TARGET_BASES_DETAILED $ANNOTATED_VARIANTS
echo "### Adding characteristics to variants ### - END: $(date)"

# echo "### Graphing and analyzing variants ### - START: $(date)"
# Rscript ${SCRIPT_DIR}/analyze_variants.R $ANNOTATED_VARIANTS $FILTERED_VARIANTS $FILTERED_VARIANTS_SUMMARIZED
# echo "### Graphing and analyzing variants ### - END: $(date)"

if [ ! -f $ANNOTATED_VARIANTS ]; then
    echo "$ANNOTATED_VARIANTS not found. Exiting with code 1"
    exit 1
fi
rm $FASTA_QUERY $REF_SEQ $UNANNOTATED_VARIANTS_W_REF $TARGET_BASES $TARGET_BASES_DETAILED ${AV_FILE}*
echo -e "END: $(date)\nRuntime: $(($(date +%s)-$START_TIME)) seconds"