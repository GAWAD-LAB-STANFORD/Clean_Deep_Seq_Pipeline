# This pipeline is deprecated, not used, and not updated 

# Guide to Clean_Deep_Seq_Pipeline

- [Purpose](#purpose)
- [How To Run](#how-to-run)
- [What It Does Exactly](#what-it-does-exactly)
- [Resources](#resources)
- [TODO and Notes](#todo-and-notes)

## Purpose
- This pipeline is built to call all single nucleotide variants from targeted deep sequencing panel pair-end fastq.gz files using the CleanDeepSeq tool

## How To Run
- All scripts are controlled by the master script, pipeline_control.sh
- To make job submission easier, use the submit_all.sh script to submit the master script
    - For help, use the *-h* or *--help* option like:

    ```bash
    sh submit_all.sh --help
    ```

- You can use ~ if your file or folder is in your home directory, and you can exclude a path if your file or folder is in the results directory, but otherwise use absolute paths
- You can have '/' or nothing at the end of a directory path, either is fine:
    - -r /home/groups/cgawad/results/
    - -r /home/groups/cgawad/results

### submit_all.sh
- **Run this script in order to run the entire pipeline**
- Required arguments: -p/--project, and either -f/--fastq_dir or -r/--results_dir
    - Specify where your fastq.gz files are located (or will be put after you opt for the auto-demultiplexing) using *-f* or *--fastq_dir* and/or specify where to output the results using *-r* or *--results_dir*
        - If you do not specify a fastq directory, the program will assume the fastq.gz files are in the results directory you specified, and will end the program if no fastq.gz files are found
        - If you do not specify a results directory, the program will make a new folder with the current date in the name within the fastq directory 
- Optional arguments: -b/--run_dir, --sample_sheet, --R1_suffix, --R2_suffix, --err_out_dir, --no_trimming, --panel_bed, --panel_interval_list, --only_call_variants, --bam_suffix, --slurm
    - You can have the script demultiplex your BCL files into fastq.gz files by specifying a run folder using *-b* or *--run_dir*. The program will look for a sample sheet called SampleSheet.csv in the first level within the run_dir or you can specify a different sample sheet with *--sample_sheet*. The program will make the fastq directory if it does not exist and tell you the sizes of undeteremined vs fully demultiplexed reads
    - If your read 1 and read 2 fastq.gz files differentiate themselves by some pattern other than _L001_R1_001.fastq.gz and _L001_R2_001.fastq.gz or _R1_001.fastq.gz and _R2_001.fastq.gz, use *--R1_suffix* and *--R2_suffix* options to let the pipeline know
    - You can specify a directory to output the standard error and out print statements of all jobs to using *--err_out_dir*
    - If you don't want trimmomatic to run, add the *--no_trimming* option
    - If you want to further restrict the analysis to a smaller subset of genes than whole exome sequencing, you need to provide a bed file and interval list file using *--panel_bed* and *--panel_interval_list*. Your data will be the exome output files
    - If you want to just call variants on already existing BAM files, you can use the *--only_call_variants*. If your BAMs do not end in ".bqsr.marked.bam" then specify their suffix with *--bam_suffix*
    - Besides the already implemented job name and standard error and output print statements, you can specify additional slurm commands for the pipeline job following the use of the *--slurm* option. If you use this option, **make sure it is the last one you use**
        - A useful example would be setting a future time to run the job and asking for email notifications like so:

        ```
        ... --slurm --begin=now+12hours --mail-type=ALL 
        ```

- Get some example submissions by using *-h* or *--help* options like:

    ```bash
    sh submit_all.sh --help
    ```

## What It Does Exactly

![Pipeline Graphic](pipeline_graphic.png)

### submit_all.sh
Will submit the pipeline_control.sh master script to run the entire pipeline. Why have an additional script instead of just submitting pipeline_control.sh directly? It makes it just a little easier for a novice Slurm user

### pipeline_control.sh
- **0_demultiplexer.sh** - Demultiplexing will be done if specified
- **1_split_fastqs.sh** - For each sample, a job will be run to split the fastqs into smaller fastqs of 5 million reads per fastq
    - This job will count the reads before trimming, the reads left after trimming, and the reads that were removed after trimming
- **2_align_reads.sh** - For each split fastq, a job will be run to align the reads of these split fastqs to the human genome
- **3_process_sample.sh** - For each sample, a job will be run to:
    - Combine the aligned BAMs
    - Run the CleanDeepSeq tool on the combined BAM
        - This tool will filter out low quality reads and output high quality filtered bases
        - This tool will identify possible errors from NGS process before DNA sequencing step and output error profile figures
    - Coverage will be calculated using bedtools
    - Intersecting reads will be calculated using bedtools
    - General metrics will be collected using GATK
- **4_process_variants.sh** - A single job will be submitted to process all the counts files from all the samples produced by the CleanDeepSeq tool
    - Bases will be removed if they have less than 3 reads, are outside the targeted gene regions, or if the site has less than 2 reads covering it
    - Reference base will be added
    - Bases that match the reference base will be removed, leaving only variants
    - ANNOVAR will annotate the variants
    - The annotated variants will be combined with the extra data related to the variant
        - The number of samples sharing each variant will be calculated

## Resources

### Creating input files: gene panel BED and interval list file
- If targets.bed file (aka gene panel BED file) is indexed based on
    another reference genome
    - Use UCSC genome LifeOver tool to change indexing
        - https://genome.ucsc.edu/cgi-bin/hgLiftOver
    - Common errors that occur without matching genome indexing include:
        - differing chromosome lengths during creation of .interval_list file
        - unusually high number of uncovered targets after bedtools coverage analysis
        - .sai file creating errors in indexing when run with mismatching genome or .interval_list during bedtoolscoverage analysis
- If .interval_list file (aka gene panel interval list file) does not exist
    - Sort targets.bed file (aka BED Interval file) if needed

    ```bash
    sort -V -k1,1 -k2,2 targets.bed > targets_sorted.bed
    ```

    - Create .interval_list with Picard from .dict file

    ```bash
    java -jar picard.jar BedToIntervalList I=targets.bed O=targets.interval_list SD=ref_genome.dict SORT=true
    ```

    - Notice: the Picard syntax may be changing in the near future

### Other files you probably don't need to make
- If .fai/.genome file does not exist
    - Create .fai/.genome file from .fasta reference genome

    ```bash
    samtools faidx ref_genome.fasta
    ```

    - Separate out first two columns to new file

    ```bash
    awk -v OFS='\t' {'print $1,$2'} ref_genome.fasta.fai > ref_genome.genome
    ```

    - Source: https://www.biostars.org/p/70795/
- If .dict file does not exist
    - Create .dict with Picard from .fasta reference genome

    ```bash
    java -jar picard.jar CreateSequenceDictionary R=ref_genome.fasta O=ref_genome.dict
    ```

### Reading
- CleanDeepSeq
    - Package download
        - https://www.stjuderesearch.org/site/lab/zhang/cleandeepseq
        - https://github.com/xiaotuma/CleanDeepSeqProg
    - Research paper
        - Analysis of error profiles in deep next-generation sequencing data
            - https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6417284/
            - https://dx.doi.org/10.1186%2Fs13059-019-1659-6
- Genomic and CpG Island Mappability and Scoring
    - Resource download
        - http://hgdownload.cse.ucsc.edu/goldenpath/hg38/database/
        - https://bismap.hoffmanlab.org/
    - Research paper
        - Umap and Bismap: quantifying genome and methylome mappability
            - https://www.ncbi.nlm.nih.gov/pubmed/30169659
            - https://doi.org/10.1093/nar/gky677

## TODO and Notes
- Final R script for processing samples, summarizing them, and graphing them, is not set up to deal with time series data yet
    - Set it up to deal with time series data so we can auto-produce nice graphs
