#!/bin/bash

ROOT_DIR=$(dirname $0)
bam=$1
VisMinCvg=$2
RESULTS_DIR=$3

if [ $# -ne 3 ]; then
  echo "Usage: sh ~ <bam.ifn> <visual_cvg> <results_dir>"
  exit 1
fi
cd $RESULTS_DIR

echo -e "ROOT_DIR: $ROOT_DIR\nbam: $bam\nVisMinCvg: $VisMinCvg\nRESULTS_DIR: $RESULTS_DIR"

CODEDIR=${ROOT_DIR}
COUNTER=${CODEDIR}/cleandeepseq.pl
GENOTYPER=${CODEDIR}/genotyper_slim.pl
MAPPING=${CODEDIR}/add_mappability_score.r
CPG=${CODEDIR}/add_CpGIsland_score.r
Vis1Flank=${CODEDIR}/do_plot_1flank_slim.R
Vis3Flank=${CODEDIR}/do_plot_3flank_slim.R
deepSNV=${CODEDIR}/proc_deepSNV/go_deepSNV.R

DATADIR=${ROOT_DIR}/reference_files
# MARKERFN=${DATADIR}/markers.txt
MARKERFN=${DATADIR}/hg38_markers.txt
# mappable=${ROOT_DIR}/umap_s100_GRCh38_slim.bed
mappable=${DATADIR}/hg38_wgEncodeCrgMapabilityAlign100mer_slim.wg
# cpgisland=${ROOT_DIR}/cpg_islands_GRCh38.bed
cpgisland=${DATADIR}/hg38_cpgIslandExt_slim.bed


### CleanDeepSeq Perl counter script parameters
QCUTS=30 # DNA sequencing Phred score quality cutoff 0-40 (>=30 is high quality)
mCVG=30 # minimum coverage
readQcut=20 # defines poor quality bases
readFcut=0.05 # percentage of poor quality bases (readQcut) the determines if a read is low quality
TRIMLEN=5 # number of bases to trim off each read end

### CleanDeepSeq Perl genotyper script parameters
GenoCvgCut=50 # minimum coverage for genotyping
GenoMinMAF=0.05 # minimum Mutation Allele Fraction to make a call
GenoMinMut=5 # minimum mutant alleles to make a call
Flank=5 # number of bases to provide upstream and downstream of a read to include in output
oCut=100 # minimum coverage for output
Qcut=30 # minimum Phred score cutoff

IFN=`echo ${bam} | awk -F'/' '{print $NF}'`
ofn=counts.$IFN.txt
genoofn=geno_Q${Qcut}.${ofn}
mappofn=mapp.${genoofn}
cpgofn=cpg.${mappofn}

echo "### Running Counter ### - START: $(date)"
perl ${COUNTER} ${bam} ${ofn} ${QCUTS} ${mCVG} ${readQcut} ${readFcut} ${TRIMLEN}
echo "### Running Counter ### - END: $(date)"

echo "### Running Genotyper ### - START: $(date)"
perl ${GENOTYPER} ${ofn} ${GenoCvgCut} ${GenoMinMAF} ${GenoMinMut} ${Flank} ${oCut} ${Qcut} ${genoofn}
echo "### Running Genotyper ### - END: $(date)"

echo "### Calculating Mappability ### - START: $(date)"
Rscript ${MAPPING} ${genoofn} ${mappable} ${mappofn}
echo "### Calculating Mappability ### - END: $(date)"

echo "### Calculating CpG Islands ### - START: $(date)"
Rscript ${CPG} ${mappofn} ${cpgisland} ${cpgofn}
echo "### Calculating CpG Islands ### - END: $(date)"
rm ${genoofn} ${mappofn}

echo "### Making Visual Flanks ### - START: $(date)"
Rscript ${Vis1Flank} ${MARKERFN}  ${cpgofn} ${VisMinCvg}
Rscript ${Vis3Flank} ${MARKERFN}  ${cpgofn} ${VisMinCvg}
echo "### Making Visual Flanks ### - END: $(date)"