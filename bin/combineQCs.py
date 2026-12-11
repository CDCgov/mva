#!/usr/bin/env python3

import pandas as pd
import sys
import argparse

parser=argparse.ArgumentParser()
parser.add_argument("--organism")
parser.add_argument('rest', nargs=argparse.REMAINDER)
args=parser.parse_args()

print(args.organism)
print(args.rest)

inputs = list(args.rest)
print(inputs)
"""
def readFunc(csvFile, sample_num):

    Read one per-sample qc_table.csv written by compileQCs.py.

    compileQCs.py writes a single data row per file (header = raw internal
    field names, one row = that sample's actual values). We simply
    transpose the single row.

    Returns a single-column DataFrame: index = raw field names, column = sample_num.

    raw = pd.read_csv(csvFile)               # columns = raw field names, 1 data row
    inpFile = raw.T                           # index = raw field names, column = 0
    inpFile.columns = [sample_num]            # give each sample its own unique, stable column label

    # cosmetic separator rows, added once per sample column so they merge cleanly
    dict_add = {'General QC': 'General QC',
                'Detailed QC': 'Detailed QC',
                'blank1': '',
                'blank2': '',
                'blank3': '',
                'blank4': ''}
    new_add = pd.DataFrame(dict_add, index=[sample_num]).T  # index = cosmetic labels, column = sample_num

    report_sheet = pd.concat([inpFile, new_add])
    return report_sheet

dfs = list()
for i, csvFile in enumerate(inputs):
    dfs.append(readFunc(csvFile, i))

# Concatenate all samples side-by-side on columns, aligning on the (shared) row index.
all_desc = pd.concat([d[0] for d in dfs])
all_desc = all_desc[~all_desc.index.duplicated(keep = 'first')]

df_merged = dfs[0][[1]]
del dfs[0]

for num in range(len(dfs)):
    df_merged = df_merged.merge(
        dfs[num][1],
        right_index=True,
        left_index=True,
        how='outer',
        suffixes=(f'_x{num}',f'_y{num}')
    )
df_merged.insert(0, 0, all_desc.reindex(df_merged.index))
"""
def read_qc_report(csv_file):
    report = pd.read_csv(csv_file)
    if {'Description', 'Value'}.issubset(report.columns):
        return report.set_index('Description')['Value'].to_frame().T.reset_index(drop=True)
    return report


rows = [read_qc_report(csvFile) for csvFile in inputs]
df_merged = pd.concat(rows, ignore_index=True, sort=False)

newOrder = ['sample_id','organism_detected', 'reference_name', 'outcome', 'median_depth',
            'minor_alleles_above_threshold', 'total_non_acgtns',
            'total_non_acgtns_in_spike', 'spike_n_runs_meeting_threshold_status',
            'frameshifts_in_genes_of_interest',
            'ambiguous_amino_acids_in_genes_of_interest',
            'consecutive_ambiguous_amino_acids_in_genes_of_interest',
            'pangolin_lineage', 'nextclade_pango_partial_alias', 'nextstrain_clade', 'nextclade_module_name', 'nextclade_dataset_tag',
            'nextclade_version', 'organism_subtype', 'total_non_acgtns_val',
            'pangolin_module_lineage', 'pangolin_module_data_version', 'pangolin_module_software_version',
            'pangolin_module_qc_status', 'pangolin_module_qc_notes', 'pangolin_module_note',
            'non_acgtn_locations', 'frameshift_locations', 'unknown_amino_acids',
            'missing_locations', 'location_of_missing_data_in_spike', 'deletion_locations',
            'alignment_score', 'total_private_substitutions', 'total_private_deletions',
            'total_non_acgtns_in_spike_val',
            'spike_n_runs_meeting_threshold',
            'private_unlabeled_substitutions', 'private_labeled_substitutions', 'private_reversion_substitutions',
            'clade_founder_substitutions', 'clade_founder_deletions',
            'nextclade_pango_founder_substitutions', 'nextclade_pango_founder_deletions',
            'query_vs_founder_match_status',
            'median_depth_val',
            'minor_alleles_above_threshold_val',
            'minor_alleles_location_frequency',
            'frameshifts_in_genes_of_interest_val',
            'ambiguous_amino_acids_in_genes_of_interest_val',
            'consecutive_ambiguous_amino_acids_in_genes_of_interest_val',
            'aa_substitutions_all', 'aa_deletions_all', 'aa_insertions_all',
            'overall_qc_score', 'overall_qc_status',
            'nextclade_qc_missing_data_score', 'nextclade_qc_missing_data_status', 'nextclade_qc_missing_data_total_missing',
            'nextclade_qc_mixed_sites_score', 'nextclade_qc_mixed_sites_status', 'nextclade_qc_mixed_sites_total_mixed_sites',
            'nextclade_qc_private_mutations_score', 'nextclade_qc_private_mutations_status', 'nextclade_qc_private_mutations_total',
            'nextclade_qc_private_mutations_excess', 'nextclade_qc_private_mutations_cutoff',
            'nextclade_qc_snp_clusters_score', 'nextclade_qc_snp_clusters_status', 'nextclade_qc_snp_clusters_total_snps',
            'nextclade_qc_frame_shifts_score', 'nextclade_qc_frame_shifts_status', 'nextclade_qc_frame_shifts_total',
            'nextclade_qc_stop_codons_score', 'nextclade_qc_stop_codons_status', 'nextclade_qc_stop_codons_total',
            'align_start', 'align_end', 'genome_coverage',
            'G_coverage', 'F_coverage', 'alignment_length', 'total_raw_reads', 'average_read_quality', 'reads_passing_qc',
            'reads_mapped', 'mapping_rate_pct', 'mean_depth', 'breadth_of_coverage_5x_pct',
            'breadth_of_coverage_10x_pct', 'breadth_of_coverage_20x_pct', 'breadth_of_coverage_30x_pct',
            'breadth_of_coverage_100x_pct', 'terminal_completeness_prime5', 'terminal_completeness_prime3', 'total_bases_unique_amplicon_Ns_below_10X',
            'total_amplicons_unique_Ns_below_10X', 'locations_amplicons_unique_Ns_below_10X', 'errors']

"""
if args.organism != 'SARS-CoV-2':
    newOrder.remove('pangolin_lineage')
    newOrder.remove('location_of_missing_data_in_spike')
    for spike_field in ('total_non_acgtns_in_spike', 'total_non_acgtns_in_spike_val', 'spike_n_runs_meeting_threshold_status', 'spike_n_runs_meeting_threshold'):
        newOrder.remove(spike_field)
    for pangolin_module_fields in ('pangolin_module_lineage', 'pangolin_module_data_version', 'pangolin_module_software_version',
                           'pangolin_module_qc_status', 'pangolin_module_qc_notes', 'pangolin_module_note'):
        newOrder.remove(pangolin_module_fields)


#nextclade deprecated g_clade, removing from output
newOrder.remove('customNodeAttributes.G_clade')
"""
orgs = set(a.strip() for a in args.organism.split(',')if a.strip())

if 'SARS-CoV-2' not in orgs:
    for col in ('pangolin_lineage', 'location_of_missing_data_in_spike', 'total_non_acgtns_in_spike',
                'total_non_acgtns_in_spike_val', 'spike_n_runs_meeting_threshold_status', 'spike_n_runs_meeting_threshold',
                'pangolin_module_lineage', 'pangolin_module_data_version', 'pangolin_module_software_version',
                'pangolin_module_qc_status', 'pangolin_module_qc_notes', 'pangolin_module_note'):
        if col in newOrder:
            newOrder.remove(col)

if orgs == {'SARS-CoV-2'} :
    for col in ('Subtype', 'G_coverage', 'F_coverage'):
        if col in newOrder:
            newOrder.remove(col)

df_merged = df_merged.reindex(columns=newOrder)
df_merged = df_merged.fillna("NA")
df_merged.to_csv('qc_report.csv', index=False, header=True)
