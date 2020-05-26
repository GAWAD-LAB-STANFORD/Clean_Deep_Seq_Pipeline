suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
target_intervals_filename <- args[1]
detailed_output_filename <- args[2]
output_filename <- args[3]
output_bed <- args[4]
min_reads_for_base_call <- as.integer(args[5])
min_cov <- as.integer(args[6])


# Functions for filtering CleanDeepSeq counts
remove_bases_below_minimum_read_count <- function(cleandeepseq_counts_df, min_reads_for_base_call) {
    colnames(cleandeepseq_counts_df)[colnames(cleandeepseq_counts_df)=="N_Q_30"] <- "coverage"
    cleandeepseq_filtered_counts_df <- mutate(cleandeepseq_counts_df, num_unique_bases = (A_Q_30 >= 1) + (C_Q_30 >= 1) + (G_Q_30 >= 1) + (T_Q_30 >= 1))
    melted_df <- cleandeepseq_filtered_counts_df %>%
      reshape2::melt(cleandeepseq_filtered_counts_df, id.vars = c('Chr.Pos', 'Pos', 'file_name', 'coverage', 'num_unique_bases'), 
                     measure.vars = c('A_Q_30','C_Q_30','G_Q_30','T_Q_30'), variable.name = 'base', value.name = 'reads') %>%
      group_by(Chr.Pos, file_name) %>% 
      mutate(base_freq = reads / sum(reads)) %>% 
      ungroup()
    melted_filtered_df <- melted_df %>% filter(reads > min_reads_for_base_call)
    if (str_count(melted_filtered_df$file_name, "_")[1] == 6) {
      melted_filtered_df <- melted_filtered_df %>%
        separate(file_name, sep = "_", c("project", "cell_type", "tissue_origin", "sequencing_type", "TBID", "sample", "sample_number")) %>%
        select(-file_name, -sample_number)
    } else {
      melted_filtered_df <- melted_filtered_df %>%
        dplyr::rename(sample = file_name) %>%
        mutate(sample = gsub("_S.*", "", sample))
    }
    return(melted_filtered_df)
}
remove_bases_outside_targeted_interval <- function(melted_filtered_df, target_intervals_filename) {
    counts_gr <- GRanges(
      seqnames = sub("\\..+", "", melted_filtered_df$Chr.Pos),
      ranges = IRanges(start = melted_filtered_df$Pos, end = melted_filtered_df$Pos),
      Chr.Pos = melted_filtered_df$Chr.Pos
    )
    target_intervals_df <- read.table(target_intervals_filename, sep = "\t", header = FALSE)
    target_intervals_gr <- GRanges(
      seqnames = target_intervals_df$V1,
      ranges = IRanges(
        start = target_intervals_df$V2 + 1 - 150,
        end = target_intervals_df$V3 + 150
      )
    )
    on_target_granges_inds <- overlapsAny(query = counts_gr, subject = target_intervals_gr, ignore.strand = TRUE, type = "any", minoverlap = 1 )
    counts_ontarget_gr <- counts_gr[on_target_granges_inds]
    melted_filtered_on_target_df <- inner_join(melted_filtered_df, data.frame(Chr.Pos = unique(mcols(counts_ontarget_gr)$Chr.Pos), stringsAsFactors = FALSE))
    return(melted_filtered_on_target_df)
}
remove_bases_below_coverage_threshold <- function(melted_filtered_on_target_df, min_cov) {
    melted_filtered_on_target_high_cov_df <- filter(melted_filtered_on_target_df, coverage >= min_cov)
    filtered_detailed_counts_df <- melted_filtered_on_target_high_cov_df %>% 
      mutate(chr = sub("\\..+", "", Chr.Pos), 
                    start = as.integer(sub("^.+\\.", "", Chr.Pos)) - 1, 
                    Alt = sub("_.+", "", base))
    colnames(filtered_detailed_counts_df)[colnames(filtered_detailed_counts_df)=="Pos"] <- "end"
    filtered_detailed_counts_df <- filtered_detailed_counts_df[ , !(names(filtered_detailed_counts_df) %in% c("Chr.Pos"))]
    return(filtered_detailed_counts_df)
}


cleandeepseq_filenames = dir(pattern = "^counts.*txt$", full.names = TRUE)
cat(sprintf("Number of samples: %i\nSamples:\n", length(cleandeepseq_filenames)))
cat(cleandeepseq_filenames, "\n")
filtered_detailed_counts_df <- data.frame()
for (i in 1:length(cleandeepseq_filenames)) {
    parsed_filename <- gsub("./counts.", "", gsub(".bam.txt", "", cleandeepseq_filenames[i]))
    sample_df <- read.table(cleandeepseq_filenames[i], sep = "\t", header = TRUE) %>% mutate(file_name = basename(parsed_filename))
    cat(sprintf("Sample %i of %i: %s\n\tRows remaining: %i\n", i, length(cleandeepseq_filenames), parsed_filename, nrow(sample_df)))
    if (nrow(sample_df) > 0) {
      sample_df <- remove_bases_below_minimum_read_count(sample_df, min_reads_for_base_call)
      cat(sprintf("\t\tRemoved bases below minimum read count\n\tRows remaining: %i\n", nrow(sample_df)))
      sample_df <- remove_bases_outside_targeted_interval(sample_df, target_intervals_filename)
      cat(sprintf("\t\tRemoved bases outside targeted interval\n\tRows remaining: %i\n", nrow(sample_df)))
      sample_df <- remove_bases_below_coverage_threshold(sample_df, min_cov)
      cat(sprintf("\t\tRemoved bases below coverage threshold\n\tRows remaining: %i\n", nrow(sample_df)))
      filtered_detailed_counts_df <- rbind(filtered_detailed_counts_df, sample_df)
    }
}
cat(sprintf("Completed filtering\nRows: %i\n", nrow(filtered_detailed_counts_df)))


write.table(filtered_detailed_counts_df, detailed_output_filename, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
cat("Wrote out detailed filtered bases\n")
filtered_detailed_counts_df <- filtered_detailed_counts_df[, c('chr', 'start', 'end', 'Alt', 'sample')]
write.table(filtered_detailed_counts_df, output_filename, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
cat("Wrote out filtered bases\n")
filtered_detailed_counts_df <- filtered_detailed_counts_df[, c('chr', 'start', 'end')]
filtered_detailed_counts_df <- distinct_all(filtered_detailed_counts_df, .keep_all = TRUE)
cat(sprintf("Unique base locations kept\nRows: %i\n", nrow(filtered_detailed_counts_df)))
write.table(filtered_detailed_counts_df[, c('chr', 'start', 'end')], output_bed, sep ="\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat("Wrote out unique base locations\n")