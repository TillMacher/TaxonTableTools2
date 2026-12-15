"""
Haplotype diversity profile (Hill numbers) - exported from TaxonTableTools2 (2026-12-14)

Effective number of haplotypes of one taxon for the orders q = 0 to 3, one line per site. Flat line = equally common haplotypes, steep drop = one dominant haplotype.
Taxon Table: Hap_test_taxon_table.xlsx

This script repeats the analysis that was performed in TaxonTableTools2 with the same settings.
It shows step by step what happens in the background. The plots are kept simple (TTT adds its own layout).
To run it: activate your TTT environment and type: python <name of this script>.py
Change the variables at the beginning of the function to try other settings.

Please cite: Macher, Beermann & Leese (2021) TaxonTableTools - Molecular Ecology Resources. https://doi.org/10.1111/1755-0998.13358
"""

import numpy as np
import pandas as pd
import plotly.graph_objects as go

def load_taxon_table(taxon_table_file):
    """ Load a Taxon Table: the sheets "Taxon Table" and "Metadata Table" and the list of samples """

    # Excel file (.xlsx) or HDF5 file (.h5)
    if str(taxon_table_file).endswith('.xlsx'):
        df_taxon_table = pd.read_excel(taxon_table_file, sheet_name='Taxon Table')
        df_metadata_table = pd.read_excel(taxon_table_file, sheet_name='Metadata Table')
    else:
        df_taxon_table = pd.read_hdf(taxon_table_file, key='Taxon Table')
        df_metadata_table = pd.read_hdf(taxon_table_file, key='Metadata Table')

    # Empty cells (e.g. no species assignment) become empty text
    df_taxon_table = df_taxon_table.fillna('')
    df_metadata_table = df_metadata_table.fillna('')

    # The sample columns are all columns after the column "Seq"
    seq_position = df_taxon_table.columns.tolist().index('Seq')
    table_samples = df_taxon_table.columns.tolist()[seq_position + 1:]

    # The Metadata Table defines the order of the samples
    # (only samples that are also in the Taxon Table are used)
    samples = [sample for sample in df_metadata_table['Samples'] if sample in table_samples]

    return df_taxon_table, df_metadata_table, samples

def samples_with_metadata(df_metadata_table, metadata, samples):
    """ Only the samples that have a value for this metadata category (e.g. samples without a site are removed) """

    # "Samples" is not a metadata category: all samples are used
    if metadata == 'Samples' or metadata == 'None':
        return list(samples)

    # Value of each sample in this metadata category
    values = dict(zip(df_metadata_table['Samples'], df_metadata_table[metadata]))

    # Keep the samples with a value (not empty)
    return [sample for sample in samples if str(values.get(sample, '')).strip() != '']

def merge_samples_by_metadata(df_reads, df_metadata_table, metadata, samples):
    """ Sum up the reads of all samples of the same metadata group (e.g. all samples of one site) """

    # Metadata group of each sample
    groups = df_metadata_table.set_index('Samples').loc[samples, metadata]

    # Transpose (samples become rows), sum the rows of each group, transpose back (groups become columns)
    df_merged = df_reads[samples].T.groupby(groups).sum().T

    return df_merged

def hill_number(frequencies, q):
    """ Effective number of haplotypes of order q (Hill number)
        q=0: richness, q=1: exp(Shannon), q=2: inverse Simpson (1 / sum of the squared frequencies) """

    # Only frequencies above 0
    p = np.array([f for f in frequencies if f > 0])

    # q=1 is a special case (the general formula would divide by zero)
    if q == 1:
        return np.exp(-(p * np.log(p)).sum())

    # General formula: (sum of p^q) ^ (1 / (1 - q))
    return (p ** q).sum() ** (1 / (1 - q))

def haplotype_frequencies(df_taxon_table, df_metadata_table, samples, taxon_level, site_level, min_reads, min_frequency):
    """ Haplotype (ESV) frequencies of each taxon at each site
        returns a dictionary: (taxon, site) -> frequencies (the frequencies of one taxon at one site sum up to 1) """

    # Sites: single samples, or metadata groups (e.g. all samples of one site, their reads are summed)
    samples = samples_with_metadata(df_metadata_table, site_level, samples)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    if site_level == 'Samples':
        reads = df[samples]
    else:
        reads = merge_samples_by_metadata(df, df_metadata_table, site_level, samples)

    frequencies = {}
    for taxon in df[taxon_level].unique():
        # Reads of all haplotypes (ESVs) of this taxon
        taxon_reads = reads[df[taxon_level] == taxon]
        for site in reads.columns:
            total = taxon_reads[site].sum()
            # Taxa with too few reads at a site are not used there (frequencies would be unreliable)
            if total < min_reads:
                continue
            # Frequency of each haplotype = its share of the reads of this taxon at this site
            f = taxon_reads[site] / total
            # Rare haplotypes are removed (e.g. sequencing errors) and the rest is re-scaled to 1
            f = f[f >= max(min_frequency / 100, 1e-12)]
            frequencies[(taxon, site)] = (f / f.sum()).values

    return frequencies

def save_plotly(fig, output_file):
    """ Save a plotly figure as interactive html and as pdf (pdf requires the package kaleido) """
    fig.write_html(f'{output_file}.html')
    try:
        fig.write_image(f'{output_file}.pdf')
    except Exception as error:
        print(f'The pdf could not be saved ({error}) - the html file was saved.')

def run_hill_profile():

    ############################################################################
    # Variables (the settings that were used in TTT)
    # Path to the Taxon Table (Excel .xlsx or .h5)
    taxon_table_file = '/home/claude/testdata/TTT_projects/Test/TaXon_tables/Hap_test_taxon_table.xlsx'
    # Folder for the results
    output_folder = '/home/claude/testdata/TTT_projects/Test/Haplotype_diversity/Hap_test_taxon_table'
    # Taxonomic level, e.g. "Species"
    taxon_level = 'Species'
    # Taxon of the profile (e.g. "Salmo trutta")
    taxon = 'Salmo trutta'
    # "Samples" or a metadata category (e.g. "Site"): the reads of all samples of a site are summed
    site_level = 'River km'
    # Minimum number of reads of the taxon at a site
    min_reads = 100
    # Minimum frequency of a haplotype in % (rarer haplotypes are removed)
    min_frequency = 1.0
    ############################################################################

    # 1) Load the Taxon Table and calculate the haplotype frequencies of each taxon at each site
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    frequencies = haplotype_frequencies(df_taxon_table, df_metadata_table, samples, taxon_level, site_level, min_reads, min_frequency)

    # 2) Hill numbers of this taxon for q = 0, 0.05, 0.10, ... 3 at each site
    q_values = np.round(np.arange(0, 3.01, 0.05), 2)
    profiles = {}
    for (t, site), p in frequencies.items():
        if t == taxon:
            profiles[site] = [hill_number(p, q) for q in q_values]
    df_profiles = pd.DataFrame(profiles, index=q_values)
    df_profiles.index.name = 'q'
    print(df_profiles.loc[[0.0, 1.0, 2.0]])

    # 3) Plot: one line per site
    fig = go.Figure()
    for site in df_profiles.columns:
        fig.add_trace(go.Scatter(x=q_values, y=df_profiles[site], mode='lines', name=str(site)))
    fig.update_xaxes(title='Order q (0 = richness, 1 = exp. Shannon, 2 = inverse Simpson)', tickvals=[0, 1, 2, 3])
    fig.update_yaxes(title='Effective number of haplotypes', rangemode='tozero')
    fig.update_layout(template='simple_white', title=f'Haplotype diversity profile of {taxon}')

    # 4) Save
    save_plotly(fig, f'{output_folder}/hill_profile_{taxon}')
    df_profiles.to_excel(f'{output_folder}/hill_profile_{taxon}.xlsx')


if __name__ == '__main__':
    run_hill_profile()
