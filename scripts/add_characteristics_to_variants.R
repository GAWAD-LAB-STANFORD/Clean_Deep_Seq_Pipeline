suppressPackageStartupMessages({
    library(tidyverse)
})
args <- commandArgs(trailingOnly = TRUE)

variants_with_ref_filename <- args[1]
annovar_multianno_filename <- args[2]
detailed_base_calls_filename <- args[3]
final_variants_filename <- args[4]

# Add annotations to variants with reference base
variants_with_ref_df <- read.table(variants_with_ref_filename,
    sep = "\t", header = TRUE, stringsAsFactors = FALSE)
annovar_multianno_df <- read.table(annovar_multianno_filename,
    sep = "\t", header = TRUE, stringsAsFactors = FALSE)
annotated_variants_df <- dplyr::left_join(variants_with_ref_df, annovar_multianno_df, 
    by = c('chr' = 'Chr', 'start' = 'Start', 'end' = 'End', 'Ref', 'Alt'))
rm(annovar_multianno_df, variants_with_ref_df)


# Filter out variants without annotations
cat(sprintf("Added annotations to variants\nRows: %i\n", nrow(annotated_variants_df)))
annotated_variants_df <- filter(annotated_variants_df, AAChange.refGene != ".")
cat(sprintf("Removed variants where annotations could not be found\nRows: %i\n", nrow(annotated_variants_df)))
# Calculate how many samples share each variant and save those sample names as string separated by commas
annotated_variants_df <- annotated_variants_df %>% 
  group_by(chr, start, end, Ref, Alt) %>% 
  mutate(n_samples_sharing_variant = length(unique(sample)), 
          samples_sharing_variant = paste((unique(sample)), collapse= ",")) %>% 
  ungroup()
cat("Calculated how many samples share each variant\n")


# Add reads, base_freq, and sample information to each variant
detailed_base_calls_df <- read.table(detailed_base_calls_filename,
    sep = "\t", header = TRUE, stringsAsFactors = FALSE)
detailed_base_calls_df$start <- detailed_base_calls_df$start + 1
if ("project" %in% colnames(detailed_base_calls_df)) {
  final_variants_df <- dplyr::left_join(annotated_variants_df, detailed_base_calls_df[, 
      c('chr', 'start', 'end', 'Alt', 'reads', 'base_freq', 'coverage', 'num_unique_bases', 
          'project', 'cell_type', 'tissue_origin', 'sequencing_type', 'TBID', 'sample')], 
      by = c('chr', 'start', 'end', 'Alt', 'sample'))
} else {
  final_variants_df <- dplyr::left_join(annotated_variants_df, detailed_base_calls_df[, 
    c('chr', 'start', 'end', 'Alt', 'reads', 'base_freq', 'coverage', 'num_unique_bases', 'sample')], 
    by = c('chr', 'start', 'end', 'Alt', 'sample'))
}
rm(annotated_variants_df, detailed_base_calls_df)
cat("Added detailed base information to variants\n")

if ("project" %in% colnames(final_variants_df) && grepl("-", final_variants_df$sample[1])) {
  final_variants_df <- final_variants_df %>% 
    separate(sample, sep = "-", c("sample", "day")) %>%
    str_remove_all(day, "[Day]")
}

write.table(final_variants_df, final_variants_filename, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
cat("Wrote out annotated variants\n")