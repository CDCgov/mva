#!/usr/bin/env python3

import pandas as pd
import json
import sys
import argparse
import warnings
from itertools import groupby
from itertools import chain
warnings.filterwarnings("ignore")
import re
import pysam

#Settle command line business
parser=argparse.ArgumentParser()
parser.add_argument("--jsonFile", default=None) # nextclade pango json
parser.add_argument("--coverageFile", default=None) # irma coverage txt
parser.add_argument("--minoralleleFile", default=None)
parser.add_argument("--nonACGTNsThreshold")
parser.add_argument("--medDepthThreshold")
parser.add_argument("--minorFrequencyThreshold")
parser.add_argument("--minorCountThreshold")
parser.add_argument("--frameShiftThreshold")
parser.add_argument("--ambigAaThreshold")
parser.add_argument("--consecAmbigAaThreshold")
parser.add_argument("--sampleID")
parser.add_argument("--organism")
parser.add_argument("--subtype")
parser.add_argument("--gff")
parser.add_argument("--fastpJson")
parser.add_argument("--pangolinFile", default=None) # pangolin csv file from pangolin output
parser.add_argument("--datasetDir")
parser.add_argument("--nextcladeVersionsFile") # nextclade versions.yml
parser.add_argument("--bamFile", default=None) # irma bam file for read mapping stats
parser.add_argument("--breadthThreshold")
parser.add_argument("--nonACGTNsSpikeThreshold")
parser.add_argument("--consecutiveNsSpikeThreshold")
parser.add_argument("--ampliconCovFile", default=None)  # amplicov coverage txt
parser.add_argument("--outPrefix", default=None)


args=parser.parse_args()



def check_key_exists(dct, keys):
    if isinstance(keys, (list, tuple, set)):
        return all(k in dct for k in keys)
    return keys in dct

#parse dataset pulled in nextclade module for metadata in pathogen.json
def get_nextclade_dataset_tag(dataset_dir):
    if not dataset_dir:
        return 'NA'
    try:
        with open(f"{dataset_dir}/pathogen.json") as f:
            pathogen_data = json.load(f)
        return pathogen_data.get('version', {}).get('tag', 'NA')
    except (FileNotFoundError, json.JSONDecodeError):
        return 'NA'

#parse versions.yml to find nextclade version based on consistent regex pattern
def get_nextclade_version(versions_file):
    if not versions_file:
        return 'NA'
    try:
        with open(versions_file) as f:
            content = f.read()
        match = re.search(r'nextclade:\s*(\S+)', content)
        if match:
            return match.group(1)
        else:
            return 'NA'
    except FileNotFoundError:
        return 'NA'

#make function to read and parse jsons
def readParse(jsonFile):
    with open(jsonFile) as json_data:
        data = json.load(json_data)

    # Sequences Nextclade couldn't align land in 'errors' with an empty 'results' list.
    if not data.get('results'):
        df = pd.json_normalize(data['errors']).T
        return df.loc[["seqName", "errors"]]

    try:
        df = pd.json_normalize(data['results']).T

        query = ['seqName','refName','customNodeAttributes.Nextclade_pango','clade',
                'totalNonACGTNs','nonACGTNs','qc.frameShifts.frameShifts','missing',
                'deletions','alignmentScore', 'privateNucMutations.totalPrivateSubstitutions',
                'privateNucMutations.totalPrivateDeletions', 'privateNucMutations.unlabeledSubstitutions',
                'privateNucMutations.labeledSubstitutions', 'unknownAaRanges',
                'qc.overallScore', 'qc.overallStatus', 'alignmentRange.begin', 'alignmentRange.end', 'coverage']

        # Founder mutations for the clade founder and the Nextclade_pango-lineage founder
        founder_fields = [
            'cladeFounderInfo.nucMutations.privateSubstitutions',
            'cladeFounderInfo.nucMutations.privateDeletionRanges',
            'cladeNodeAttrFounderInfo.Nextclade_pango.nucMutations.privateSubstitutions',
            'cladeNodeAttrFounderInfo.Nextclade_pango.nucMutations.privateDeletionRanges',
        ]
        for field in founder_fields + ['privateNucMutations.reversionSubstitutions', 'datasetName']:
            if field not in df.index:
                df.loc[field] = None
            query.append(field)

        if args.organism != 'SARS-CoV-2':
            query.remove('customNodeAttributes.Nextclade_pango')

        #adding RSV functionality
        if args.organism == 'RSV' :
            if 'customNodeAttributes.G_clade' in df.index:
                query.append('customNodeAttributes.G_clade')
            else:
                df.loc['customNodeAttributes.G_clade'] = None  #null if missing
                query.append('customNodeAttributes.G_clade')

        # Not every dataset's cladeNodeAttrKeys includes partiallyAliased (e.g. RSV)
        if 'customNodeAttributes.partiallyAliased' not in df.index:
            df.loc['customNodeAttributes.partiallyAliased'] = None
        query.append('customNodeAttributes.partiallyAliased')

        # Constituent QC sub-metrics: some pathogen datasets disable individual rules
        # (e.g. qc.snpClusters), in which case Nextclade nulls the whole sub-object and
        # these nested fields never appear in the flattened JSON. Default to None rather
        # than letting a missing field raise KeyError and get misread as a failed sample.
        qc_submetric_fields = [
            'qc.missingData.score', 'qc.missingData.status', 'qc.missingData.totalMissing',
            'qc.mixedSites.score', 'qc.mixedSites.status', 'qc.mixedSites.totalMixedSites',
            'qc.privateMutations.score', 'qc.privateMutations.status', 'qc.privateMutations.total',
            'qc.privateMutations.excess', 'qc.privateMutations.cutoff',
            'qc.snpClusters.score', 'qc.snpClusters.status', 'qc.snpClusters.totalSNPs',
            'qc.frameShifts.score', 'qc.frameShifts.status', 'qc.frameShifts.totalFrameShifts',
            'qc.stopCodons.score', 'qc.stopCodons.status', 'qc.stopCodons.totalStopCodons',
        ]
        for field in qc_submetric_fields:
            if field not in df.index:
                df.loc[field] = None
            query.append(field)

        for field in ('aaSubstitutions', 'aaDeletions', 'aaInsertions'):
            if field not in df.index:
                df.loc[field] = None
            query.append(field)

        exportdf = df.loc[query].copy()
    except KeyError:
        df = pd.json_normalize(data['errors']).T
        query= ["seqName","errors"]
        errors = df.loc[query]
        return errors

    def process_deletion_ranges(deletion_data):
        """
        Process deletion ranges from exportdf data.

        Args:
            deletion_data: List of dictionaries containing deletion range information

        Returns:
            list: List of deletion ranges in 'start-end' string format
        """
        interval_list = []
        for entry in deletion_data:
            start = entry['range']['begin']
            stop = entry['range']['end']
            interval_list.append(f"{start}-{stop}")
        return interval_list

    # Process deletions and update exportdf
    deletion_ranges = process_deletion_ranges(exportdf.loc['deletions'][0])
    exportdf.at['deletions', 0] = deletion_ranges

    # Process private nucleotide substitutions
    def process_substitutions(sub_data):
        """
        Convert a list of substitutions into strings
        e.g. {'pos': 8769, 'refNuc': 'C', 'qryNuc': 'T'} -> 'C8770T'.
        """
        if not isinstance(sub_data, list):
            return None
        results = []
        for entry in sub_data:
            if not isinstance(entry, dict):
                print(f"Warning: skipping non-dict substitution entry: {entry}", file=sys.stderr)
                continue
            # labeledSubstitutions wraps the actual mutation under 'substitution'
            sub = entry.get('substitution', entry)
            if isinstance(sub, dict) and all(k in sub for k in ('refNuc', 'pos', 'qryNuc')):
                results.append(f"{sub['refNuc']}{sub['pos'] + 1}{sub['qryNuc']}")
            else:
                print(f"Warning: skipping malformed substitution entry: {entry}", file=sys.stderr)
        return results

    unlabeled_subs = process_substitutions(exportdf.loc['privateNucMutations.unlabeledSubstitutions'][0])
    exportdf.at['privateNucMutations.unlabeledSubstitutions', 0] = unlabeled_subs

    labeled_subs = process_substitutions(exportdf.loc['privateNucMutations.labeledSubstitutions'][0])
    exportdf.at['privateNucMutations.labeledSubstitutions', 0] = labeled_subs

    exportdf.at['privateNucMutations.reversionSubstitutions', 0] = process_substitutions(
        exportdf.at['privateNucMutations.reversionSubstitutions', 0]
    )

    def process_founder_deletions(deletion_data):
        if not isinstance(deletion_data, list):
            return None
        intervals = []
        for entry in deletion_data:
            start = entry['range']['begin'] + 1
            end = entry['range']['end']
            intervals.append(str(start) if start == end else f"{start}-{end}")
        return intervals

    clade_founder_substitutions = process_substitutions(exportdf.at[founder_fields[0], 0])
    clade_founder_deletion_ranges = exportdf.at[founder_fields[1], 0]

    if clade_founder_substitutions is None or not isinstance(clade_founder_deletion_ranges, list):
        founder_match_status = "NA"
    else:
        substitution_count = len(clade_founder_substitutions)
        deleted_base_count = sum(
            entry['range']['end'] - entry['range']['begin'] for entry in clade_founder_deletion_ranges
        )
        if substitution_count == 0 and deleted_base_count == 0:
            founder_match_status = "no_detected_substitutions_or_deletions_relative_to_founder"
        else:
            substitution_label = "substitution" if substitution_count == 1 else "substitutions"
            deletion_label = "deleted base" if deleted_base_count == 1 else "deleted bases"
            founder_match_status = (
                f"differs_from_founder ({substitution_count} {substitution_label}, "
                f"{deleted_base_count} {deletion_label})"
            )

    for field in founder_fields:
        if field.endswith('.privateSubstitutions'):
            exportdf.at[field, 0] = process_substitutions(exportdf.at[field, 0])
        else:
            exportdf.at[field, 0] = process_founder_deletions(exportdf.at[field, 0])
    exportdf.loc['founder_match_status'] = founder_match_status

    def process_nonACGTN_ranges(nonACGTN_data):

        """
        Process non-ACGTN ranges from exportdf data.

        Args:
            nonACGTN_data: List of dictionaries containing non-ACGTN range information

        Returns:
            tuple: (nonACList, nonACspikecheck) where:
                - nonACList: List of ranges in 'start-end' string format
                - nonACspikecheck: List of lists containing individual positions
        """
        nonACList = []
        nonACspikecheck = []

        for entry in nonACGTN_data:
            start = entry['range']['begin']
            stop = entry['range']['end']
            nonACList.append(f"{start}-{stop}")
            nonACspikecheck.append(list(range(start, stop)))

        return nonACList, nonACspikecheck

    # Process non-ACGTN ranges
    nonACList, nonACspikecheck = process_nonACGTN_ranges(exportdf.loc['nonACGTNs'][0])

    exportdf.at['nonACGTNs', 0] = nonACList

    def process_missing_ranges(missing_data):
        """
        Process missing ranges from exportdf data.

        Args:
            missing_data: List of dictionaries containing missing range information

        Returns:
            tuple: (missingList, missspikecheck) where:
                - missingList: List of ranges in 'start-end' string format
                - missspikecheck: List of lists containing individual positions
        """
        missing_list = []
        miss_spike_check = []

        for entry in missing_data:
            start = entry['range']['begin']
            stop = entry['range']['end']
            missing_list.append(f"{start}-{stop}")
            miss_spike_check.append(list(range(start, stop)))

        return missing_list, miss_spike_check

    # Process missing ranges
    missingList, missspikecheck = process_missing_ranges(exportdf.loc['missing'][0])
    exportdf.at['missing', 0] = missingList


    #Find missing in spike (SARS Only)
    spike = list(range(21562, 25384))
    def process_spike_missing_ranges(missing_list, miss_spike_check, spike_range=(21562, 25384)):
        """
        Process missing ranges that overlap with spike protein region.

        Args:
            missing_list (list): List of missing ranges in 'start-end' string format
            miss_spike_check (list): List of lists containing individual positions
            spike_range (tuple): Start and end positions of spike protein region

        Returns:
            list: List of missing ranges that overlap with spike region
        """
        spike = list(range(spike_range[0], spike_range[1]))
        miss_spike_list = []

        for index, entry in enumerate(missing_list):
            if len(set(miss_spike_check[index]) & set(spike)) > 0:
                miss_spike_list.append(entry)

        return miss_spike_list

    # Use the function and update exportdf
    miss_spike_list = process_spike_missing_ranges(missingList, missspikecheck)
    exportdf = pd.concat([exportdf, pd.DataFrame([[miss_spike_list]], index=['Missing_in_spike'])])

    #Find nonACGTN in spike
    nonACspikeCount = len(set(sum(nonACspikecheck, [])) & set(spike))
    exportdf = pd.concat([exportdf, pd.DataFrame([nonACspikeCount], index=['nonACGTN_in_spike'])])

    missing_spike_positions = sorted(set(sum(missspikecheck, [])) & set(spike))
    consecutive_Ns_spike_count = 0
    current_run = 0
    previous_position = None
    for position in missing_spike_positions:
        if previous_position is not None and position != previous_position + 1:
            consecutive_Ns_spike_count += current_run >= int(args.consecutiveNsSpikeThreshold)
            current_run = 0
        current_run += 1
        previous_position = position
    consecutive_Ns_spike_count += current_run >= int(args.consecutiveNsSpikeThreshold)
    exportdf = pd.concat([exportdf, pd.DataFrame([consecutive_Ns_spike_count],
                        index=['spike_n_runs_meeting_threshold'])])


    #Specify genes of interest for the unknown and frameshifts below
    genesofinterest = ['S','F','G']

    #Find frameshifts in genes of interest
    fsdf = exportdf.loc['qc.frameShifts.frameShifts']
    fsdatf = pd.DataFrame(fsdf[0])
    if len(fsdatf) > 0 :
        fsdatf = fsdatf.set_index('cdsName')

    def process_frameshifts(fsdatf, genesofinterest):
        """
        Process frameshift data for genes of interest.

        Args:
            fsdatf (pd.DataFrame): DataFrame containing frameshift data
            genesofinterest (list): List of genes to analyze

        Returns:
            int: Total number of frameshifts in genes of interest
        """
        fslist = []

        for gene in genesofinterest:
            if gene in list(fsdatf.index):
                if isinstance(fsdatf.loc[gene]['codon'], dict):
                    fsranglist = list(range(
                        fsdatf.loc[gene]['codon']['begin'],
                        fsdatf.loc[gene]['codon']['end']
                    ))
                    fslist.append(fsranglist)
                else:
                    for entry in fsdatf.loc[gene]['codon']:
                        fsranglist = list(range(entry['begin'], entry['end']))
                        fslist.append(fsranglist)

        return len(sum(fslist, []))

    # Use the function and update exportdf
    frameshift_count = process_frameshifts(fsdatf, genesofinterest)
    exportdf = pd.concat([exportdf, pd.DataFrame([frameshift_count],
                        index=['frameshifts_in_genes_of_interest'])])


    #Find unknown AAs in genes of interest
    ukdf = exportdf.loc['unknownAaRanges']
    ukdatf = pd.DataFrame(ukdf[0])
    if len(ukdatf) > 0 :
        ukdatf = ukdatf.set_index('cdsName')


    def process_ambiguous_aa(ukdatf, genesofinterest=['S', 'F', 'G']):
        """
        Process ambiguous amino acids and find consecutive ones in genes of interest.

        Args:
            ukdatf (pd.DataFrame): DataFrame containing unknown amino acid ranges
            genesofinterest (list): List of genes to analyze, defaults to ['S', 'F', 'G']

        Returns:
            tuple: (ambig_count, consec_count) where:
                - ambig_count: Total number of ambiguous amino acids
                - consec_count: Total number of consecutive ambiguous amino acids
        """
        ambiglist = []
        conseclist = []

        for gene in genesofinterest:
            if gene in list(ukdatf.index):
                rang2list = []
                for y in range(len(ukdatf.loc[gene]['ranges'])):
                    ranglist = list(range(
                        ukdatf.loc[gene]['ranges'][y]['range']['begin'],
                        ukdatf.loc[gene]['ranges'][y]['range']['end']
                    ))
                    rang2list.append(ranglist)
                ambiglist.append(sum(rang2list, []))

                gb = groupby(enumerate(ranglist), key=lambda x: x[0]-x[1])
                all_groups = ([i[1] for i in g] for _, g in gb)
                returnlist = list(filter(lambda x: len(x) > 1, all_groups))
                conseclist.append(returnlist)

        ambig_count = len(sum(ambiglist, []))
        consec_count = len(sum(sum(conseclist, []), []))

        return ambig_count, consec_count

    # Use the function and update exportdf
    ambig_count, consec_count = process_ambiguous_aa(ukdatf)

    exportdf = pd.concat([
        exportdf,
        pd.DataFrame([ambig_count], index=['ambiguous_AA_in_genes_of_interest']),
        pd.DataFrame([consec_count], index=['consecutive_ambiguous_AA_in_genes_of_interest'])
    ])

    #Calculate alignment length from alignmentRange begin/end
    align_begin = exportdf.loc['alignmentRange.begin'][0]
    align_end = exportdf.loc['alignmentRange.end'][0]
    alignment_length = align_end - align_begin
    exportdf = pd.concat([exportdf, pd.DataFrame([alignment_length], index=['alignment_length'])])

    #get all nextclade amino acid substitutions, deletions, and insertions
    def process_aa_changes(data, kind):
        """
        Convert Nextclade amino acid change lists into 'CDS:...' strings.
        Nextclade pos is 0-based, so +1 for conventional numbering.
          substitution: {'cdsName':'F','pos':210,'refAa':'S','qryAa':'N'} -> 'F:S211N'
          deletion:     {'cdsName':'G','pos':99,'refAa':'S'}              -> 'G:S100-'
          insertion:    {'cdsName':'G','pos':99,'ins':'AA'}               -> 'G:100:AA'
        Returns 'none' for an empty list and 'NA' if the field is missing.
        """
        if not isinstance(data, list):
            return 'NA'
        required = {'substitution': ('cdsName', 'pos', 'refAa', 'qryAa'),
                    'deletion':     ('cdsName', 'pos', 'refAa'),
                    'insertion':    ('cdsName', 'pos', 'ins')}[kind]
        results = []
        for entry in data:
            if not (isinstance(entry, dict) and all(k in entry for k in required)):
                print(f"Warning: skipping malformed aa {kind} entry: {entry}", file=sys.stderr)
                continue
            cds, pos = entry['cdsName'], entry['pos'] + 1
            if kind == 'substitution':
                results.append(f"{cds}:{entry['refAa']}{pos}{entry['qryAa']}")
            elif kind == 'deletion':
                results.append(f"{cds}:{entry['refAa']}{pos}-")
            else:
                results.append(f"{cds}:{pos}:{entry['ins']}")
        return ','.join(results) if results else 'none'

    exportdf = pd.concat([
        exportdf,
        pd.DataFrame([process_aa_changes(exportdf.at['aaSubstitutions', 0], 'substitution')],
                     index=['aa_substitutions_all']),
        pd.DataFrame([process_aa_changes(exportdf.at['aaDeletions', 0], 'deletion')],
                     index=['aa_deletions_all']),
        pd.DataFrame([process_aa_changes(exportdf.at['aaInsertions', 0], 'insertion')],
                     index=['aa_insertions_all']),
    ])

    if args.organism == 'RSV' and args.gff:
        def get_F_and_G_info(gff3_file):
            """
            Get G and F start and end coordinates from genome_annotation.gff3 file.

            Args:
                gff3_file: path to the genome_annotation.gff3 file.

            Returns:
                dic: {'G': {'start': , 'end': }, 'F': {'start': , 'end': }}
            """
            f_and_g_info = {} #to hold final vals

            with open(gff3_file, 'r') as file:
                for line in file:
                    # skip lines starting with '##'
                    if line.startswith('##'):
                        continue

                    columns = line.strip().split('\t') #split the line into columns
                    attributes = columns[8] #get the column with "Names"

                    #get 'Name' value from the attributes field
                    attribute_dict = dict(item.split('=') for item in attributes.split(';') if '=' in item)
                    name = attribute_dict.get('Name')

                    #select if the Name is 'F' or 'G'
                    if name in ['F', 'G']:
                        f_and_g_info[name] = {
                            'start': int(columns[3]),  #start
                            'end': int(columns[4])     #end
                        }

                return f_and_g_info

        f_and_g_cord = get_F_and_G_info(args.gff)

        def calculate_coverage(missing_list, f_and_g_info):
            """
            Calculate G and F coverage based on missing ranges.

            Args:
                missing_list: List of ranges in 'start-end' string format
                f_and_g_info: Dictionary with 'F' and 'G' start and end positions

            Returns:
                tuple: (G_coverage, F_coverage, G_missing, F_missing)
            """
            G_coverage, F_coverage = None, None

            #get G and F ranges
            G_start, G_end = f_and_g_info.get('G', {}).get('start'), f_and_g_info.get('G', {}).get('end')
            F_start, F_end = f_and_g_info.get('F', {}).get('start'), f_and_g_info.get('F', {}).get('end')

            #calculate the number of missing bases in F and G
            def calculate_missing_coverage(start, end, missing_list):
                total_missing = 0
                for item in missing_list:
                    missing_start, missing_end = map(int, item.split('-'))
                    overlap_start = max(start, missing_start)
                    overlap_end = min(end, missing_end)
                    if overlap_start < overlap_end:
                        total_missing += (overlap_end - overlap_start)
                return total_missing

            if G_start is not None and G_end is not None:
                G_range = G_end - G_start
                G_missing = calculate_missing_coverage(G_start, G_end, missing_list)
                G_coverage = (G_range - G_missing) / G_range if G_range > 0 else 0

            if F_start is not None and F_end is not None:
                F_range = F_end - F_start
                F_missing = calculate_missing_coverage(F_start, F_end, missing_list)
                F_coverage = (F_range - F_missing) / F_range if F_range > 0 else 0

            return G_coverage, F_coverage, G_missing, F_missing

        G_coverage, F_coverage, G_missing, F_missing = calculate_coverage(missingList, f_and_g_cord)

        exportdf = pd.concat([
            exportdf,
            pd.DataFrame([[G_coverage]], index=['G_coverage']),
            pd.DataFrame([[F_coverage]], index=['F_coverage']),
            pd.DataFrame([[G_missing]], index=['G_missing']),
            pd.DataFrame([[F_missing]], index=['F_missing'])
        ])

    return exportdf[0]


#Make a matching parser for coverage csvs
def covParse(csvFile):
    """
    Parse the per-base coverage for depth and breadth metrics: MedianDepth, MeanDepth,
    Breadth_5X, Breadth_10X, Breadth_20X, Breadth_30X, Breadth_100X (% of positions with depth >= threshold)
    Assumes the coverage file lists EVERY position (including
    zero-coverage ones), if not, breadth needs a reference-length denominator from a .fai index.
    """
    covInpt = pd.read_csv(csvFile, sep="\t")
    covInpt.columns = [c.strip() for c in covInpt.columns]

    depth_col = covInpt['Coverage Depth']

    def breadth_pct(depths, threshold):
        if len(depths) == 0:
            return 0.0
        return round((depths >= threshold).sum() / len(depths) * 100, 3)

    expCovDf = pd.concat([
        pd.DataFrame([int(depth_col.median())], index=['MedianDepth']),
        pd.DataFrame([round(depth_col.mean(), 3)], index=['MeanDepth']),
        pd.DataFrame([breadth_pct(depth_col, 5)], index=['Breadth_5X']),
        pd.DataFrame([breadth_pct(depth_col, 10)], index=['Breadth_10X']),
        pd.DataFrame([breadth_pct(depth_col, 20)], index=['Breadth_20X']),
        pd.DataFrame([breadth_pct(depth_col, 30)], index=['Breadth_30X']),
        pd.DataFrame([breadth_pct(depth_col, 100)], index=['Breadth_100X']),
    ])

    return expCovDf

#Pull minor alleles csv
def minParse(csvFile, minThresh=float(args.minorFrequencyThreshold) ):
    minInpt = pd.read_csv(csvFile, sep = "\t")

    minorv = minInpt['Minority_Frequency']
    minorloc = minInpt['Position']

    #count minor alleles above threshold
    minAbvThresh = sum(minorv > minThresh)

    #return a complex list of position and frequency
    posFreqList = list()
    for x in range(len(minorv)) :
        posFreqList.append([str(minorloc[x]) + ':' + str(minorv[x])])

    mindf = pd.DataFrame([[posFreqList]],index=['MinorVariantsFreqs'])
    mindf.loc['minorAboveThreshold'] = minAbvThresh

    return mindf

def _extract_avg_phred(payload: dict):
    """
    Compute average Phred quality from fastp JSON, before filtering.
    Averages the per-cycle 'mean' quality curves across read1 and read2
    (paired-end), falling back to single-read / summary fields for
    other fastp-family tools (e.g. fastplong).
    """
    # fastp-style paired-end: read1_before_filtering / read2_before_filtering
    read1 = payload.get('read1_before_filtering', {})
    read2 = payload.get('read2_before_filtering', {})

    values = []
    for read in (read1, read2):
        mean_curve = read.get('quality_curves', {}).get('mean')
        if isinstance(mean_curve, list):
            values.extend([float(x) for x in mean_curve if x is not None])

    if values:
        return round(sum(values) / len(values), 3)

    # fastplong-style single-read quality curves
    read_before = payload.get('read_before_filtering', {})
    mean_curve = read_before.get('quality_curves', {}).get('mean')
    if isinstance(mean_curve, list):
        values = [float(x) for x in mean_curve if x is not None]
        if values:
            return round(sum(values) / len(values), 3)

    # fallback for single-read summaries (e.g. fastplong)
    before = payload.get('summary', {}).get('before_filtering', {})
    for key in ('mean_qual', 'mean_quality', 'average_quality', 'avg_quality'):
        value = before.get(key)
        if value is not None:
            return round(value, 3)

    return None


def _extract_trim_avg_phred(payload: dict):
    """
    Same as _extract_avg_phred, but for the after_filtering (post-trim) data.
    """
    read1 = payload.get('read1_after_filtering', {})
    read2 = payload.get('read2_after_filtering', {})

    values = []
    for read in (read1, read2):
        mean_curve = read.get('quality_curves', {}).get('mean')
        if isinstance(mean_curve, list):
            values.extend([float(x) for x in mean_curve if x is not None])

    if values:
        return round(sum(values) / len(values), 3)

    read_after = payload.get('read_after_filtering', {})
    mean_curve = read_after.get('quality_curves', {}).get('mean')
    if isinstance(mean_curve, list):
        values = [float(x) for x in mean_curve if x is not None]
        if values:
            return round(sum(values) / len(values), 3)

    after = payload.get('summary', {}).get('after_filtering', {})
    for key in ('mean_qual', 'mean_quality', 'average_quality', 'avg_quality'):
        value = after.get(key)
        if value is not None:
            return round(value, 3)

    return None


def fastpParse(jsonFile):
    """
    Parse fastp JSON report for read-level QC metrics.
    """
    with open(jsonFile) as f:
        data = json.load(f)

    after = data.get('summary', {}).get('after_filtering', {})
    before = data.get('summary', {}).get('before_filtering', {})

    # total_reads: raw input read count, before fastp trimming/filtering.
    total_raw_reads = before.get('total_reads')

    # Reads passing QC using post-filtered count
    reads_passing_qc = data.get('filtering_result', {}).get('passed_filter_reads')

    # True mean Phred score, averaged across read1/read2 per-cycle quality curves.
    # Swap to _extract_trim_avg_phred(data) if you want the post-filter value instead.
    ave_read_quality = _extract_avg_phred(data)

    fastp_df = pd.DataFrame(
        [total_raw_reads, ave_read_quality, reads_passing_qc],
        index=['total_raw_reads', 'ave_read_quality', 'reads_passing_qc'])

    return fastp_df


def pangolinParse(csvFile):
    """
    Parse the pangolin csv output file for lineage call and QC info.
    """
    pangoInpt = pd.read_csv(csvFile, sep=",")

    # Pangolin reports one row per sample; grab the first (only) row.
    row = pangoInpt.iloc[0]

    def get(col, default="NA"):
        if col not in pangoInpt.columns:
            return default
        val = row[col]
        return val if pd.notna(val) else default

    pango_df = pd.DataFrame(
        [get("lineage"), get("version"), get("pangolin_version"), get("qc_status"), get("qc_notes"), get("note")],
        index=["pangolin_lineage", "pangolin_data_version", "pangolin_version",
               "pangolin_qc_status", "pangolin_qc_notes", "pangolin_note"],
    )

    return pango_df

def bamParse(bamFile):
    """
    Get mapped read count from a BAM file using pysam.
    """
    mapped_reads = 0

    # pysam can read an unindexed BAM in a straight streaming pass;
    # an index (.bai) is not required for counting.
    with pysam.AlignmentFile(bamFile, 'rb', check_sq=False) as bam:
        for read in bam:
            if not read.is_unmapped:
                mapped_reads += 1

            # --- Alternative: primary-only mapped count ---
            # if not read.is_unmapped and not read.is_secondary and not read.is_supplementary:
            #     mapped_reads += 1

    bam_df = pd.DataFrame([mapped_reads], index=['reads_mapped'])
    return bam_df


def mappedRatePct(merge_df):
    """
    Mapping rate = reads_mapped / total_reads (fastp's pre-filtering read count).
    """
    if not check_key_exists(merge_df.index, ['reads_mapped', 'total_raw_reads']):
        return None

    reads_mapped_val = merge_df.loc['reads_mapped'][0]
    total_reads_val = merge_df.loc['total_raw_reads'][0]
    if not isinstance(reads_mapped_val, (int, float)) or not isinstance(total_reads_val, (int, float)) or not total_reads_val:
        return None

    return round((reads_mapped_val / total_reads_val) * 100, 3)


def buildPerRefCoverageTable(csvFile):
    """
    Build a wide, single-row table of per-Reference_Name coverage metrics.
    Columns are generated dynamically based on whatever Reference_Name
    values are present in this sample's coverage file, so segment sets
    can vary freely from sample to sample.

    Returns a pandas DataFrame with a single row (index 0) and columns like:
      '<RefName>_MedianDepth', '<RefName>_MeanDepth',
      '<RefName>_Breadth_1X', '<RefName>_Breadth_5X', '<RefName>_Breadth_10X'
    """
    covInpt = pd.read_csv(csvFile, sep="\t")
    covInpt.columns = [c.strip() for c in covInpt.columns]

    def breadth_pct(depths, threshold):
        if len(depths) == 0:
            return 0.0
        return round((depths >= threshold).sum() / len(depths) * 100, 3)

    row_data = {}
    for ref_name, group in covInpt.groupby('Reference_Name'):
        d = group['Coverage Depth']
        row_data[f'{ref_name}_MedianDepth'] = int(d.median())
        row_data[f'{ref_name}_MeanDepth'] = round(d.mean(), 3)
        row_data[f'{ref_name}_Breadth_5X'] = breadth_pct(d, 5)
        row_data[f'{ref_name}_Breadth_10X'] = breadth_pct(d, 10)
        row_data[f'{ref_name}_Breadth_20X'] = breadth_pct(d, 20)
        row_data[f'{ref_name}_Breadth_30X'] = breadth_pct(d, 30)
        row_data[f'{ref_name}_Breadth_100X'] = breadth_pct(d, 100)

    return pd.DataFrame([row_data])

def diStat(csvFile, length=300):
    """
    Calculate 5' and 3' terminal completeness ratios from a coverage file.
    Compares mean coverage depth at each terminus (first/last `length` bases)
    against mean coverage depth in the middle of the genome.
    """
    covInpt = pd.read_csv(csvFile, sep="\t")
    covInpt.columns = [c.strip() for c in covInpt.columns]
    data = covInpt['Coverage Depth'].tolist()

    if len(data) < length * 2:
        return pd.DataFrame(["NA", "NA"], index=['terminal_completeness_prime5', 'terminal_completeness_prime3'])

    mid = len(data) // 2
    mid_start = max(0, mid - length // 2)
    mid_end = mid + length // 2

    mid_slice = data[mid_start:mid_end]
    mid_mean = sum(mid_slice) / len(mid_slice)

    if mid_mean == 0.0:
        return pd.DataFrame([0.0, 0.0], index=['terminal_completeness_prime5', 'terminal_completeness_prime3'])

    prime5_mean = sum(data[:length]) / length
    prime3_mean = sum(data[len(data) - length:]) / length

    prime5_ratio = round(prime5_mean / mid_mean, 3)
    prime3_ratio = round(prime3_mean / mid_mean, 3)

    return pd.DataFrame([prime5_ratio, prime3_ratio], index=['terminal_completeness_prime5', 'terminal_completeness_prime3'])

def ampliconParse(csvFile):
    """
    Parse amplicon-level coverage table to extract total unique Ns (cov<10), number of SC2 amplicons with low coverage.
    """
    ampInpt = pd.read_csv(csvFile, sep="\t")
    ampInpt.columns = [c.strip() for c in ampInpt.columns]

    unique_ns_col = 'Unique_Amplicon_Ns(cov<10)'

    total_unique_ns = ampInpt[unique_ns_col].sum()

    # Per-amplicon breakdown, e.g. "MN908947.3_8_2229-2629:30.0"
    per_amplicon = [
        f"{row['ID']}:{row[unique_ns_col]}"
        for _, row in ampInpt.iterrows()
        if row[unique_ns_col] > 0
    ]

    # Number of amplicons that have any low-coverage (<10x) unique bases
    amplicons_with_low_cov = int((ampInpt[unique_ns_col] > 0).sum())

    amp_df = pd.DataFrame(
        [total_unique_ns, amplicons_with_low_cov, per_amplicon],
        index=['total_bases_unique_amplicon_Ns_below_10X',
               'total_amplicons_unique_Ns_below_10X',
               'locations_amplicons_unique_Ns_below_10X']
    )

    return amp_df

# amplicov coverage table
if args.ampliconCovFile:
    ampTabl = ampliconParse(args.ampliconCovFile)
else:
    ampTabl = pd.DataFrame(
        [0, 0, []],
        index=['total_bases_unique_amplicon_Ns_below_10X',
               'total_amplicons_unique_Ns_below_10X',
               'locations_amplicons_unique_Ns_below_10X']
    )

#coverage table
if args.coverageFile:
    covTabl = covParse(args.coverageFile)
    perRefCovTabl = buildPerRefCoverageTable(args.coverageFile)
    termCompTabl = diStat(args.coverageFile)
else:
    covTabl = pd.DataFrame(
        [0, 0, 0, 0, 0, 0, 0],
        index=['MedianDepth', 'MeanDepth', 'Breadth_5X',
               'Breadth_10X', 'Breadth_20X', 'Breadth_30X', 'Breadth_100X']
    )
    perRefCovTabl = pd.DataFrame()
    termCompTabl = pd.DataFrame(["NA", "NA"], index=['terminal_completeness_prime5', 'terminal_completeness_prime3'])

#json table
if args.jsonFile:
    jsonTabl = readParse(args.jsonFile)
else:
    jsonTabl = pd.DataFrame([args.sampleID, 'no_data'], index=['seqName', 'errors'])

#minor alleles table
if args.minoralleleFile:
    minTabl = minParse(args.minoralleleFile)
else:
    minTabl = pd.DataFrame([[[]]], index=['MinorVariantsFreqs'])
    minTabl.loc['minorAboveThreshold'] = 0

#fastp table
fastpTabl = fastpParse(args.fastpJson)

# pangolin table and pagolin lineage gate if Breadth_10X meets --breadthThreshold from nextflow.config (e.g. 70.0)
breadth_threshold = float(args.breadthThreshold)
breadth_10x_val = covTabl.loc['Breadth_10X'][0] if 'Breadth_10X' in covTabl.index else 0.0
breadth_10x_passes = breadth_10x_val >= breadth_threshold
suppression_note = (
    f"Lineage suppressed: breadth of coverage {breadth_10x_val}% "
    f"at 10X depth of coverage is less than the {breadth_threshold}% threshold"
)
suppressed_lineage = f"NA ({suppression_note})"

if args.pangolinFile and breadth_10x_passes:
    pangoTabl = pangolinParse(args.pangolinFile)
elif args.pangolinFile and not breadth_10x_passes:
    # Pangolin ran, but 10X breadth is below threshold -- suppress the
    # lineage call itself but keep a note explaining why, so this is
    # distinguishable from "pangolin was never run" (NA/NA).
    pangoTabl = pd.DataFrame(
        [suppressed_lineage, "NA", "NA", "NA", suppression_note, "NA"],
        index=["pangolin_lineage", "pangolin_data_version", "pangolin_version",
               "pangolin_qc_status", "pangolin_qc_notes", "pangolin_note"],
    )
else:
    # No pangolin file provided at all (e.g. RSV branch)
    pangoTabl = pd.DataFrame(
        ["NA", "NA", "NA", "NA", "NA", "NA"],
        index=["pangolin_lineage", "pangolin_data_version", "pangolin_version",
               "pangolin_qc_status", "pangolin_qc_notes", "pangolin_note"],
    )

nextclade_pango_fields = ['customNodeAttributes.Nextclade_pango', 'customNodeAttributes.partiallyAliased']

if args.organism != 'SARS-CoV-2':
    for field in nextclade_pango_fields:
        jsonTabl.loc[field] = 'NA'
elif not breadth_10x_passes:
    for field in nextclade_pango_fields:
        if field in jsonTabl.index:
            jsonTabl.loc[field] = suppressed_lineage

if not breadth_10x_passes and 'clade' in jsonTabl.index:
    jsonTabl.loc['clade'] = (
        f"NA (Clade suppressed: breadth of coverage {breadth_10x_val}% "
        f"at 10X depth of coverage is less than the {breadth_threshold}% threshold)"
    )

#bam table
if args.bamFile:
    bamTabl = bamParse(args.bamFile)
else:
    bamTabl = pd.DataFrame(["NA"], index=['reads_mapped'])

#nextclade version table
nextclade_version = get_nextclade_version(args.nextcladeVersionsFile)
nextcladeVerTabl = pd.DataFrame([nextclade_version], index=['nextclade_version'])

#nextclade dataset tag table
nextclade_dataset_tag = get_nextclade_dataset_tag(args.datasetDir)
nextcladeTagTabl = pd.DataFrame([nextclade_dataset_tag], index=['nextclade_dataset_tag'])

merge_df = pd.concat([jsonTabl, covTabl, minTabl, fastpTabl, pangoTabl, nextcladeVerTabl, nextcladeTagTabl, bamTabl, termCompTabl, ampTabl])
merge_df.loc['mapped_rate_pct'] = mappedRatePct(merge_df)

# Ensure seqName is always present (needed for downstream merge)
if 'seqName' not in merge_df.index:
    merge_df.loc['seqName'] = args.sampleID


#now do booleans for pass/fails
NonACTGNs_pf = (merge_df.loc['totalNonACGTNs'] < int(args.nonACGTNsThreshold) ).map({False:'Fail',True:'Pass'}) if check_key_exists(merge_df.index, 'totalNonACGTNs') else pd.Series(data='Fail', index=[0], name='totalNonACGTNs', dtype='object')
medDepth_pf = (merge_df.loc['MedianDepth'] > int(args.medDepthThreshold) ).map({False:'Fail',True:'Pass'}) if check_key_exists(merge_df.index, 'MedianDepth') else pd.Series(data='Fail', index=[0], name='MedianDepth', dtype='object')
minCount_pf = (merge_df.loc['minorAboveThreshold'] < int(args.minorCountThreshold) ).map({False:'Fail',True:'Pass'}) if check_key_exists(merge_df.index, 'minorAboveThreshold') else pd.Series(data='Fail', index=[0], name='minorAboveThreshold', dtype='object')
frameShift_pf = (merge_df.loc['frameshifts_in_genes_of_interest'] >= int(args.frameShiftThreshold) ).map({False:'Pass',True:'Review'}) if check_key_exists(merge_df.index, 'frameshifts_in_genes_of_interest') else pd.Series(data='Review', index=[0], name='frameshifts_in_genes_of_interest', dtype='object')
ambigAa_pf = (merge_df.loc['ambiguous_AA_in_genes_of_interest'] >= int(args.ambigAaThreshold) ).map({False:'Pass',True:'Review'}) if check_key_exists(merge_df.index, 'ambiguous_AA_in_genes_of_interest') else pd.Series(data='Review', index=[0], name='ambiguous_AA_in_genes_of_interest', dtype='object')
consecAa_pf = (merge_df.loc['consecutive_ambiguous_AA_in_genes_of_interest'] >= int(args.consecAmbigAaThreshold) ).map({False:'Pass',True:'Review'}) if check_key_exists(merge_df.index, 'consecutive_ambiguous_AA_in_genes_of_interest') else pd.Series(data='Review', index=[0], name='consecutive_ambiguous_AA_in_genes_of_interest', dtype='object')
nonACGTN_spike_pf = pd.Series(data='Pass', index=[0], name='nonACGTN_in_spike', dtype='object')
consecutive_Ns_spike_pf = pd.Series(data='Pass', index=[0], name='spike_n_runs_meeting_threshold', dtype='object')
if args.organism == 'SARS-CoV-2':
    if 'nonACGTN_in_spike' in merge_df.index and merge_df.loc['nonACGTN_in_spike'][0] >= int(args.nonACGTNsSpikeThreshold):
        nonACGTN_spike_pf[0] = 'Review'
    if 'spike_n_runs_meeting_threshold' in merge_df.index and merge_df.loc['spike_n_runs_meeting_threshold'][0] >= 1:
        consecutive_Ns_spike_pf[0] = 'Review'

nc_ok = 'totalNonACGTNs' in merge_df.index
if not nc_ok:
    mk = lambda n: pd.Series(data='NA', index = [0], name=n, dtype='object')
    NonACTGNs_pf = mk('totalNonACGTNs')
    nonACGTN_spike_pf = mk('nonACGTN_in_spike')
    frameShift_pf = mk('frameshifts_in_genes_of_interest')
    ambigAa_pf = mk('ambiguous_AA_in_genes_of_interest')
    consecAa_pf = mk('consecutive_ambiguous_AA_in_genes_of_interest')

nc_ok = 'totalNonACGTNs' in merge_df.index
if not nc_ok:
    mk = lambda n: pd.Series(data='NA', index = [0], name=n, dtype='object')
    NonACTGNs_pf = mk('totalNonACGTNs')
    NonACTGNS_spike_pf = mk('nonACGTN_in_spike')
    frameShift_pf = mk('frameshifts_in_genes_of_interest')
    ambigAa_pf = mk('ambiguous_AA_in_genes_of_interest')
    consecAa_pf = mk('consecutive_ambiguous_AA_in_genes_of_interest')


#now put together overall/omnibus pass fail
fields = [NonACTGNs_pf[0],medDepth_pf[0],minCount_pf[0],frameShift_pf[0],ambigAa_pf[0],consecAa_pf[0]]
##if args.organism == 'RSV' :
if args.organism == 'SARS-CoV-2':
    fields.append(nonACGTN_spike_pf[0])
    ##fields = [NonACTGNs_pf[0],medDepth_pf[0],minCount_pf[0],frameShift_pf[0],ambigAa_pf[0],consecAa_pf[0]]


omnibus_pf = pd.Series(data='PASS', name = 'Omnibus_pf', dtype='object')
if not nc_ok:
    organism_key = (args.organism or '').upper()
    is_adenovirus = organism_key == 'ADV' or organism_key.startswith('ADV_')
    if is_adenovirus:
        available_qc_checks = []
        if args.coverageFile:
            available_qc_checks.append(medDepth_pf[0])
        if args.minoralleleFile:
            available_qc_checks.append(minCount_pf[0])

        if 'Fail' in available_qc_checks:
            omnibus_pf = pd.Series(data='FAIL', name='Omnibus_pf', dtype='object')
        elif args.coverageFile and args.minoralleleFile:
            omnibus_pf = pd.Series(data='PASS', name='Omnibus_pf', dtype='object')
        else:
            omnibus_pf = pd.Series(data='NA', name='Omnibus_pf', dtype='object')
    else:
        omnibus_pf = pd.Series(data='NA', name='Omnibus_pf', dtype='object')
elif 'Fail' in fields:
    omnibus_pf = pd.Series(data='FAIL', name = 'Omnibus_pf',dtype='object')

subtype_map = {'RSV_A':'rsv_a','RSV_AD':'rsv_a','RSV_B':'rsv_b','RSV_BD':'rsv_b','SARS-CoV-2':'SARS-CoV-2'}
subtype = subtype_map.get(args.subtype, args.subtype)

subtype = pd.Series(data=subtype, name = 'Subtype',dtype='object')

organism_col = pd.Series(data=args.organism or 'UNKNOWN', name='Organism', dtype='object')

bool_tabl = pd.DataFrame([omnibus_pf,organism_col,NonACTGNs_pf,medDepth_pf,minCount_pf,frameShift_pf,ambigAa_pf,consecAa_pf,nonACGTN_spike_pf,consecutive_Ns_spike_pf,subtype,merge_df.loc['seqName']])

bool_merge = pd.merge(merge_df.T,bool_tabl.T,on='seqName').T

#Now build a report sheet
#Going to attack this by first adding a Description column
#Do this with a mapping dict
descript_dict = {'seqName':'sample_id', 'Organism':'organism_detected', 'refName':'reference_name',
                'customNodeAttributes.Nextclade_pango':'pangolin_lineage',
                'customNodeAttributes.partiallyAliased': 'nextclade_pango_partial_alias',
                'clade':'nextstrain_clade',
                'datasetName': 'nextclade_module_name',
                'nextclade_dataset_tag': 'nextclade_dataset_tag',
                'nextclade_version': 'nextclade_version',
                'pangolin_lineage': 'pangolin_module_lineage',
                'pangolin_data_version': 'pangolin_module_data_version',
                'pangolin_version': 'pangolin_module_software_version',
                'pangolin_qc_status': 'pangolin_module_qc_status',
                'pangolin_qc_notes': 'pangolin_module_qc_notes',
                'pangolin_note': 'pangolin_module_note',
                'totalNonACGTNs_x':'total_non_acgtns_val', 'totalNonACGTNs_y':'total_non_acgtns',
                'nonACGTNs':'non_acgtn_locations',
                'qc.frameShifts.frameShifts':'frameshift_locations', 'missing':'missing_locations',
                'deletions':'deletion_locations', 'alignmentScore':'alignment_score',
                'unknownAaRanges': 'unknown_amino_acids',
                'privateNucMutations.totalPrivateSubstitutions':'total_private_substitutions',
                'privateNucMutations.totalPrivateDeletions':'total_private_deletions',
                'nonACGTN_in_spike_x': 'total_non_acgtns_in_spike_val',
                'nonACGTN_in_spike_y': 'total_non_acgtns_in_spike',
                'spike_n_runs_meeting_threshold_x': 'spike_n_runs_meeting_threshold',
                'spike_n_runs_meeting_threshold_y': 'spike_n_runs_meeting_threshold_status',
                'privateNucMutations.unlabeledSubstitutions': 'private_unlabeled_substitutions',
                'privateNucMutations.labeledSubstitutions': 'private_labeled_substitutions',
                'privateNucMutations.reversionSubstitutions': 'private_reversion_substitutions',
                'cladeFounderInfo.nucMutations.privateSubstitutions': 'clade_founder_substitutions',
                'cladeFounderInfo.nucMutations.privateDeletionRanges': 'clade_founder_deletions',
                'cladeNodeAttrFounderInfo.Nextclade_pango.nucMutations.privateSubstitutions': 'nextclade_pango_founder_substitutions',
                'cladeNodeAttrFounderInfo.Nextclade_pango.nucMutations.privateDeletionRanges': 'nextclade_pango_founder_deletions',
                'founder_match_status': 'query_vs_founder_match_status',
                'frameshifts_in_genes_of_interest_x':'frameshifts_in_genes_of_interest_val',
                'ambiguous_AA_in_genes_of_interest_x': 'ambiguous_amino_acids_in_genes_of_interest_val',
                'consecutive_ambiguous_AA_in_genes_of_interest_x': 'consecutive_ambiguous_amino_acids_in_genes_of_interest_val',
                'aa_substitutions_all': 'aa_substitutions_all',
                'aa_deletions_all': 'aa_deletions_all',
                'aa_insertions_all': 'aa_insertions_all',
                'Omnibus_pf': 'outcome',
                'MedianDepth_x':'median_depth_val',
                'minorAboveThreshold_x':'minor_alleles_above_threshold_val',
                'MedianDepth_y': 'median_depth',
                'frameshifts_in_genes_of_interest_y': 'frameshifts_in_genes_of_interest',
                'ambiguous_AA_in_genes_of_interest_y': 'ambiguous_amino_acids_in_genes_of_interest',
                'consecutive_ambiguous_AA_in_genes_of_interest_y': 'consecutive_ambiguous_amino_acids_in_genes_of_interest',
                'minorAboveThreshold_y':'minor_alleles_above_threshold',
                'MinorVariantsFreqs': 'minor_alleles_location_frequency',
                'Missing_in_spike': 'location_of_missing_data_in_spike',
                'Subtype': 'organism_subtype',
                'qc.overallScore': 'overall_qc_score',
                'qc.overallStatus': 'overall_qc_status',
                'qc.missingData.score': 'nextclade_qc_missing_data_score',
                'qc.missingData.status': 'nextclade_qc_missing_data_status',
                'qc.missingData.totalMissing': 'nextclade_qc_missing_data_total_missing',
                'qc.mixedSites.score': 'nextclade_qc_mixed_sites_score',
                'qc.mixedSites.status': 'nextclade_qc_mixed_sites_status',
                'qc.mixedSites.totalMixedSites': 'nextclade_qc_mixed_sites_total_mixed_sites',
                'qc.privateMutations.score': 'nextclade_qc_private_mutations_score',
                'qc.privateMutations.status': 'nextclade_qc_private_mutations_status',
                'qc.privateMutations.total': 'nextclade_qc_private_mutations_total',
                'qc.privateMutations.excess': 'nextclade_qc_private_mutations_excess',
                'qc.privateMutations.cutoff': 'nextclade_qc_private_mutations_cutoff',
                'qc.snpClusters.score': 'nextclade_qc_snp_clusters_score',
                'qc.snpClusters.status': 'nextclade_qc_snp_clusters_status',
                'qc.snpClusters.totalSNPs': 'nextclade_qc_snp_clusters_total_snps',
                'qc.frameShifts.score': 'nextclade_qc_frame_shifts_score',
                'qc.frameShifts.status': 'nextclade_qc_frame_shifts_status',
                'qc.frameShifts.totalFrameShifts': 'nextclade_qc_frame_shifts_total',
                'qc.stopCodons.score': 'nextclade_qc_stop_codons_score',
                'qc.stopCodons.status': 'nextclade_qc_stop_codons_status',
                'qc.stopCodons.totalStopCodons': 'nextclade_qc_stop_codons_total',
                'alignmentRange.begin': 'align_start',
                'alignmentRange.end': 'align_end',
                'coverage': 'genome_coverage',
                'customNodeAttributes.G_clade': 'G_clade',
                'G_coverage': 'G_coverage',
                'F_coverage': 'F_coverage',
                'G_missing': 'missing_bases_G',
                'F_missing': 'missing_bases_F',
                'alignment_length': 'alignment_length',
                'total_raw_reads': 'total_raw_reads',
                'ave_read_quality': 'average_read_quality',
                'reads_passing_qc': 'reads_passing_qc',
                'reads_mapped': 'reads_mapped',
                'mapped_rate_pct': 'mapping_rate_pct',
                'MeanDepth': 'mean_depth',
                'Breadth_5X': 'breadth_of_coverage_5x_pct',
                'Breadth_10X': 'breadth_of_coverage_10x_pct',
                'Breadth_20X': 'breadth_of_coverage_20x_pct',
                'Breadth_30X': 'breadth_of_coverage_30x_pct',
                'Breadth_100X': 'breadth_of_coverage_100x_pct',
                'terminal_completeness_prime5': 'terminal_completeness_prime5',
                'terminal_completeness_prime3': 'terminal_completeness_prime3',
                'total_bases_unique_amplicon_Ns_below_10X': 'total_bases_unique_amplicon_Ns_below_10X',
                'total_amplicons_unique_Ns_below_10X': 'total_amplicons_unique_Ns_below_10X',
                'locations_amplicons_unique_Ns_below_10X': 'locations_amplicons_unique_Ns_below_10X',
                'errors': 'errors',
                }

# Build output from all expected keys so missing sample fields remain blank.
all_keys = list(descript_dict.keys())
desc_table = pd.DataFrame({'Description': list(descript_dict.values())}, index=all_keys)

sample_values = bool_merge.reindex(all_keys)
if sample_values.shape[1] > 0:
    desc_table['Value'] = sample_values.iloc[:, 0]
else:
    desc_table['Value'] = ""

format_table = desc_table.fillna("NA")

#Define the columns you want in an RSV report and a SARS report here

qc_fields = all_keys.copy()

if args.organism != 'SARS-CoV-2' :
    for field in ('Missing_in_spike', 'nonACGTN_in_spike_x', 'nonACGTN_in_spike_y',
                'spike_n_runs_meeting_threshold_x', 'spike_n_runs_meeting_threshold_y',
                'pangolin_lineage', 'pangolin_data_version', 'pangolin_version',
                'pangolin_qc_status', 'pangolin_qc_notes', 'pangolin_note'):
        if field in qc_fields:
            qc_fields.remove(field)

if args.organism =='SARS-CoV-2' :
    if 'Subtype' in qc_fields:
        qc_fields.remove('Subtype')
    # qc_fields.remove('customNodeAttributes.G_clade')
    # qc_fields.remove('G_coverage')
    # qc_fields.remove('F_coverage')
    # qc_fields.remove('G_missing')
    # qc_fields.remove('F_missing')

format_table = format_table.loc[qc_fields]
output_row = format_table['Value'].to_frame().T
output_row = output_row.rename(columns=descript_dict) # keep new column names

# Append per-reference coverage columns (varies per sample)
if not perRefCovTabl.empty:
    perRefCovTabl.index = output_row.index  # align on row 0 for concat
    output_row = pd.concat([output_row, perRefCovTabl], axis=1)
qct = (args.outPrefix or str(args.sampleID)) + '_qc_table.csv'
format_table.to_csv(qct,index=False)
