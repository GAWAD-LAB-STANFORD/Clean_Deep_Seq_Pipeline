from Bio import SeqIO
import numpy
import pandas as pd
import sys

base_calls_fasta_filename = sys.argv[1]
base_calls_filename = sys.argv[2]
merged_variants_outfile = sys.argv[3]
merged_variants_avinput_outfile = sys.argv[4]

seq_box = SeqIO.parse(base_calls_fasta_filename, format = 'fasta')
bases_with_ref_df = pd.DataFrame()
for _sr in seq_box:
    _chr, _loc = (_sr.id.split(":"))
    _start, _end = _loc.split("-")
    bases_with_ref_df = bases_with_ref_df.append(pd.Series([_chr, _start, _end, str(_sr.seq)]), ignore_index=True)
bases_with_ref_df.columns = ['chr', 'start', 'end', 'Ref']
bases_with_ref_df['start'] = bases_with_ref_df['start'].astype(int)
bases_with_ref_df['end'] = bases_with_ref_df['end'].astype(int)
print("Unique base locations with ref: (Rows, Columns)", bases_with_ref_df.shape)

bases_df = pd.read_csv(base_calls_filename, sep = "\t", header = 0, dtype = {'start':int, 'end':int})
bases_df['Alt'] = bases_df['Alt'].str.replace("_.+$", "")

bases_vcf_df = pd.merge(bases_df, bases_with_ref_df.loc[:, ['chr', 'start', 'end', 'Ref']].drop_duplicates(), how = 'left')
bases_vcf_df['start'] = bases_vcf_df['start'] + 1

print("Bases: (Rows, Columns)", bases_vcf_df.shape)
vars_vcf_df = bases_vcf_df[bases_vcf_df['Alt'] != bases_vcf_df['Ref']]
print("Removed bases matching reference genome")
print("Variants: (Rows, Columns)", vars_vcf_df.shape)

vars_vcf_df.loc[:, ['chr', 'start', 'end', 'Ref', 'Alt', 'sample']].to_csv(
    merged_variants_outfile,
    sep = "\t",
    header = 1,
    index = None)

vars_vcf_df.loc[:, ['chr', 'start', 'end', 'Ref', 'Alt']].drop_duplicates().to_csv(
    merged_variants_avinput_outfile,
    sep = "\t",
    header = None,
    index = None)