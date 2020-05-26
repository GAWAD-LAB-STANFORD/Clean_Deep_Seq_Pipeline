suppressPackageStartupMessages({
  library(ggbio)
  library(tidyverse)
  library(GenomicRanges)
  library(karyoploteR)
})
args <- commandArgs(trailingOnly = TRUE)
annotated_variants_filename <- args[1]
filtered_variants_filename <- args[2]
filtered_variants_summarized_filename <- args[3]

#######################################################
#
#  Variant functions
#
#######################################################
restrict_variants <- function(data, min_sharing, max_sharing, min_reads, max_reads, min_freq, max_freq) {
  stringent_variants_df <- subset(data, data$n_samples_sharing_variant >= min_sharing &
                                    data$n_samples_sharing_variant <= max_sharing &
                                    data$reads >= min_reads & data$reads <= max_reads &
                                    data$base_freq >= min_freq & data$base_freq <= max_freq &
                                    (!is.na(data$AAChange.refGene)) & data$AAChange.refGene != "UNKNOWN" 
                                    & variants_df$AAChange.refGene != ".")
  return(stringent_variants_df)
}
summarize_variants <- function(data) {
  # Create dataframe that summarizes the read counts and base freq for each variant across all the patients that share that variant and graph that data
  slim_data <- data[, c('chr', 'start', 'end', 'Alt', 'reads', 'base_freq', 'sample')]
  summarized_variants <- dplyr::group_by(slim_data, chr, start, end, Alt) %>% dplyr::summarise(read_total = sum(reads), read_max = max(reads), read_mean = mean(reads), read_median = median(reads), base_freq_max = max(base_freq), base_freq_mean = mean(base_freq), base_freq_median = median(base_freq), samples_passing_filter = list(sample), n_samples_passing_filter = length(sample)) %>% dplyr::ungroup()
  summarized_variants_w_duplicates <- dplyr::left_join(summarized_variants, data[,c('chr', 'start', 'end', 'Ref', 'Alt', 'GeneDetail.refGene', 'AAChange.refGene', 'n_samples_sharing_variant')], by = c('chr', 'start', 'end', 'Alt'))
  summarized_variants <- unique(summarized_variants_w_duplicates)
  summarized_variants$samples_passing_filter <- vapply(summarized_variants$samples_passing_filter, paste, collapse = ", ", character(1L))
  return(summarized_variants)
}
parse_annotation <- function(data) {
  start_cols <- ncol(data)
  for (row in 1:nrow(data)) {
    AAChange.refGene <- strsplit(as.character(data[row, "AAChange.refGene"]), c(":|\\,"))
    col_sets <- lengths(AAChange.refGene)/5
    for (set in 1:col_sets) {
      if (ncol(data) < start_cols+(set*5)) {
        data[c(sprintf("Gene%s",set), sprintf("Locus%s",set), sprintf("Exon%s",set), sprintf("cDNA_variant%s",set), sprintf("Protein_variant%s",set))] <- NA
      }
      data[row,sprintf("Gene%s",set)] <- AAChange.refGene[[1]][1+((set-1)*5)]
      data[row,sprintf("Locus%s",set)] <- AAChange.refGene[[1]][2+((set-1)*5)]
      data[row,sprintf("Exon%s",set)] <- AAChange.refGene[[1]][3+((set-1)*5)]
      data[row,sprintf("cDNA_notation%s",set)] <- AAChange.refGene[[1]][4+((set-1)*5)]
      data[row,sprintf("Protein_notation%s",set)] <- AAChange.refGene[[1]][4+((set-1)*5)]
    }
  }
  return(data)
}
karyogram_of_variants <- function(data, title_suffix) { # Takes un-summarized data!
  # Rename sample names
  data$sample <- gsub("_.*", "", gsub("^.*?\\.", "", data$sample))
  # Create genomic range (gr/grange) data type variable (object) from dataframe, 
  gr <- makeGRangesFromDataFrame(data, keep.extra.columns=FALSE, ignore.strand=FALSE,
                                 seqinfo=NULL, seqnames.field=c("chr"),
                                 start.field="start", end.field="end", starts.in.df.are.0based=FALSE)
  # Add column of meta data to grange object
  values(gr) <- DataFrame(sample = data$sample)
  # Add the chromosomal length from the reference genome data
  data(ideoCyto, package = "biovizBase")
  biovizBase::isIdeogram(ideoCyto$hg19)
  seqlengths(gr) <- seqlengths(ideoCyto$hg19)[names(seqlengths(gr))]
  
  autoplot(gr, layout = "karyogram", aes(color = sample, fill = sample), main = sprintf("Karyogram of variants %s", title_suffix))
  ggsave("fig_karyogram_of_shared_variants.pdf", width = 11, height = 8.5)
}
karyogram_of_variants <- function(data, title_suffix) { # Takes un-summarized data!
  # Rename sample names
  data$sample <- gsub("_.*", "", gsub("^.*?\\.", "", data$sample))
  # Create genomic range (gr/grange) data type variable (object) from dataframe, 
  gr <- makeGRangesFromDataFrame(data, keep.extra.columns=FALSE, ignore.strand=FALSE,
                                 seqinfo=NULL, seqnames.field=c("chr"),
                                 start.field="start", end.field="end", starts.in.df.are.0based=FALSE)
  # Add column of meta data to grange object
  values(gr) <- DataFrame(sample = data$sample)
  # Add the chromosomal length from the reference genome data
  data(ideoCyto, package = "biovizBase")
  biovizBase::isIdeogram(ideoCyto$hg19)
  seqlengths(gr) <- seqlengths(ideoCyto$hg19)[names(seqlengths(gr))]
  
  autoplot(gr, layout = "karyogram", aes(color = sample, fill = sample), main = sprintf("Karyogram of variants %s", title_suffix))
  ggsave("fig_karyogram_of_shared_variants.pdf", width = 11, height = 8.5)
}
karyoploter_ideogram_for_read_density <- function(sum_data, max_reads, title_suffix) { # Takes summarized data!
  # Duplicate rows by the number of reads for each variant
  duplicated_reads <- data.frame(sum_data[rep(seq_len(dim(sum_data)[1]), sum_data$read_total), , drop = FALSE], row.names=NULL)
  # Convert dataframe to genomic ranges data type object
  gr <- toGRanges(data.frame(chr=duplicated_reads$chr, start=duplicated_reads$start, limited_end=duplicated_reads$end))
  pdf("fig_karyoploter_ideogram_of_read_density.pdf")
  kp <- plotKaryotype(genome = "hg38", plot.type=2)
  kpDataBackground(kp)
  # kpPlotDensity(kp, data = gr, ymax = max_reads, border="blue") # For spike trend line density
  # bin_size <- 10000
  kpPlotDensity(kp, data = gr, window.size = 10000) # For bins of bin_size base length
  kpAddBaseNumbers(kp, tick.dist = 25000000, tick.len = 10, tick.col="red", cex=0.5)
  kpAddMainTitle(kp, cex=0.5, sprintf("%s ymax - Density of reads for variants %s", max_reads, title_suffix))
  dev.off()
}
mutation_type_bar_plot <- function(sum_data, title_suffix) {
  ggplot(data = sum_data, aes(x = GeneDetail.refGene)) + geom_bar() + xlab("Mutation type") +
    geom_text(stat='count', aes(label=..count..), size = 5, position = position_dodge(width=0.9), vjust=-0.25) +
    ggtitle(sprintf("Counts of mutation types for variants %s", title_suffix)) +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title = element_text(size=20))
  ggsave("fig_mutation_type_bar_plot.pdf", width = 11, height = 8.5)
}
read_count_histogram <- function(sum_data, title_suffix) {
  # Graph summarized median and mean read counts for each variant across all patients sharing that variant
  ggplot(data = sum_data, aes(x = read_mean)) + 
    geom_histogram() + coord_cartesian(ylim=c(0, 50)) + xlab("Mean read count for each variant across patients") + ylab("Number of unique variants") +
    ggtitle(sprintf("Mean read counts for variants %s", title_suffix)) +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title = element_text(size=20))
  ggsave("fig_read_count_means_histogram.pdf", width = 11, height = 8.5)
  ggplot(data = sum_data, aes(x = read_median)) + 
    geom_histogram() + coord_cartesian(ylim=c(0, 50)) + xlab("Median read count for each variant across patient") + ylab("Number of variants") +
    ggtitle(sprintf("Median read counts for variants %s", title_suffix)) +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title = element_text(size=20))
  ggsave("fig_read_count_medians_histogram.pdf", width = 11, height = 8.5)
  ggplot(data = sum_data, aes(x = read_max)) + 
    geom_histogram() + coord_cartesian(ylim=c(0, 50)) + xlab("Max read count for each variant across patient") + ylab("Number of variants") +
    ggtitle(sprintf("Max read counts for variants %s", title_suffix)) +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title = element_text(size=20))
  ggsave("fig_read_count_max_histogram.pdf", width = 11, height = 8.5)
}
shared_variant_bar_plot <- function(sum_data, title_suffix) {
  ggplot(sum_data, aes(n_samples_sharing_variant)) + 
    geom_bar() + ggtitle(sprintf("Variants shared between patients %s", title_suffix)) +
    xlab("Number of patients sharing variant") + ylab("Number of variants") +
    geom_text(stat='count', aes(label=..count..), size = 5, position = position_dodge(width=0.9), vjust=-0.25) +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title = element_text(size=20))
  ggsave("fig_shared_variant_bar_plot.pdf", width = 11, height = 8.5)
}
base_freq_violin_plot <- function(sum_data, title_suffix) {
  ggplot(sum_data, aes(x=Gene, y=base_freq_median, fill=Gene)) + 
    geom_violin() + ggtitle(sprintf("Median base frequencies for variants %s", title_suffix)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1), breaks = c(0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0)) +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title= element_text(size=20))
  ggsave("fig_base_freq_median_violin_plot.pdf", width = 11, height = 8.5)
}
base_freq_density_plot <- function(sum_data, title_suffix) {
  ggplot(sum_data, aes(x=base_freq_median)) + geom_density(fill="lightblue", adjust=2) +
    ggtitle(sprintf("Median base frequencies for variants %s", title_suffix)) + 
    scale_x_continuous(expand = c(0, 0), limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
    geom_vline(aes(xintercept=median(base_freq_median)), color = "darkblue", linetype="dashed") +
    theme(axis.line.y = element_line(size=.1,color = "black"), axis.text.x = element_text(angle = 45, hjust = 1, size=10, lineheight=0.2, color="black"),
          panel.grid.major = element_line(color = "black"), legend.text=element_text(size=15), 
          panel.background = element_rect(fill="white"), panel.grid.major.x = element_blank() , 
          panel.grid.major.y = element_line( size=.1, color="black" ), plot.title= element_text(size=20))
  ggsave("fig_base_freq_median_density_plot.pdf", width = 11, height = 8.5)
}

#######################################################
#
#  Variant filtering
#
#######################################################
cat("Further processing variants\n")
variants_df <- read.table(annotated_variants_filename, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
title_suffix <- ""

# Add information on how many samples share each variant
slim_variants_df <- variants_df[, c('chr', 'start', 'end', 'Alt')]
slim_variants_df <- dplyr::group_by(slim_final_variants_df, chr, start, end, Alt) %>% dplyr::summarize(n_samples_sharing_variant = length(chr)) %>% dplyr::ungroup()
variants_df <- dplyr::left_join(variants_df, slim_variants_df)
rm(slim_variants_df)

filtered_variants_df <- subset(variants_df, (!is.na(variants_df$AAChange.refGene)) & variants_df$AAChange.refGene != "UNKNOWN" & variants_df$AAChange.refGene != ".")
write.table(filtered_variants_df, filtered_variants_filename, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
filtered_variants_summarized_df <- summarize_variants(filtered_variants_df)
write.table(filtered_variants_summarized_df, filtered_variants_summarized_filename, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)


### Filtering of variants
# Unique variants filtered based on command line arguments
# filtered_variants_df <- restrict_variants(annotated_variants_df, min_n_samples_sharing_variant, max_n_samples_sharing_variant, min_reads, max_reads, min_base_freq, max_base_freq)
# Summarized filtered variants
# filtered_summarized_variants_df <- summarize_variants(filtered_variants_df)
# Parsing annotation to multiple new columns
# filtered_summarized_annotation_parsed_variants_df <- parse_annotation(filtered_summarized_variants_df)

#######################################################
#
#  Variant graphing
#
#######################################################
cat("Making graphs\n")
karyogram_of_variants(filtered_variants_df, title_suffix)
karyoploter_ideogram_for_read_density(filtered_variants_summarized_df, max(filtered_variants_summarized_df[,"read_total"]), title_suffix)
mutation_type_bar_plot(filtered_variants_summarized_df, title_suffix)
read_count_histogram(filtered_variants_summarized_df, title_suffix)
shared_variant_bar_plot(filtered_variants_summarized_df, title_suffix)
base_freq_density_plot(filtered_variants_summarized_df, title_suffix)

#######################################################
#
#  Writing out variant data
#
#######################################################
# cat("Writing out dataframes\n")
# Unique variants filtered based on command line arguments
# write.table(filtered_variants_df, filtered_variants_filename, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
# Unique variants filtered based on command line arguments and summarized across samples
# write.table(filtered_summarized_variants_df, filtered_summarized_variants_filename, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)