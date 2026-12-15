"""
TaxonTableTools2 - Python script export

TTT can save a small, stand-alone Python script next to the results of an analysis (Settings -> "Export Python scripts").
The script repeats the analysis with the same settings, without the graphical interface. It is meant as a guide:
interested users can see (and change) what TTT does in the background.

This file contains the building blocks of these scripts:
    HELPERS     simple functions that several scripts need (e.g. loading a Taxon Table)
    TEMPLATES   one template per analysis (variables, imports, helpers and the analysis code)
    build_script() puts everything together

Rules for the templates: comments always on their own line (never behind a line of code), simple and readable code.

Every analysis or tool in TTT has a template here (also new ones!). To add a new tool:
    1) add a template to TEMPLATES (title, description, imports, helpers, variables, body)
    2) call export_analysis_script(folder, suffix, '<template key>', {variables}) after the results are saved
       (tools that create a new Taxon Table: export_processing_script(output_file, '<template key>', {variables}))
    3) run the exported script once and compare its numbers with the TTT output
"""

import datetime

########################################################################################################################
# Simple functions that are used by several scripts

HELPERS = {

'load_taxon_table': '''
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
''',

'samples_with_metadata': '''
def samples_with_metadata(df_metadata_table, metadata, samples):
    """ Only the samples that have a value for this metadata category (e.g. samples without a site are removed) """

    # "Samples" is not a metadata category: all samples are used
    if metadata == 'Samples' or metadata == 'None':
        return list(samples)

    # Value of each sample in this metadata category
    values = dict(zip(df_metadata_table['Samples'], df_metadata_table[metadata]))

    # Keep the samples with a value (not empty)
    return [sample for sample in samples if str(values.get(sample, '')).strip() != '']
''',

'merge_samples_by_metadata': '''
def merge_samples_by_metadata(df_reads, df_metadata_table, metadata, samples):
    """ Sum up the reads of all samples of the same metadata group (e.g. all samples of one site) """

    # Metadata group of each sample
    groups = df_metadata_table.set_index('Samples').loc[samples, metadata]

    # Transpose (samples become rows), sum the rows of each group, transpose back (groups become columns)
    df_merged = df_reads[samples].T.groupby(groups).sum().T

    return df_merged
''',

'hill_number': '''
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
''',

'haplotype_frequencies': '''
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
''',

'jaccard_turnover_nestedness': '''
def jaccard_turnover_nestedness(s1, s2):
    """ Jaccard distance between two samples, split into turnover and nestedness (Baselga 2010)
        s1, s2: presence (1) / absence (0) of all taxa in the two samples """

    # Jaccard distance: share of the taxa that are not shared
    jaccard = distance.jaccard(s1, s2)

    # a = shared taxa, b = taxa only in sample 1, c = taxa only in sample 2
    s1 = np.array(s1) != 0
    s2 = np.array(s2) != 0
    a = np.sum(s1 & s2)
    b = np.sum(s1 & ~s2)
    c = np.sum(~s1 & s2)

    # Not defined if no taxa are shared and one sample is empty
    if a + 2 * min(b, c) == 0:
        return jaccard, np.nan, np.nan

    # Turnover: replacement of taxa
    turnover = 2 * min(b, c) / (a + 2 * min(b, c))
    # Nestedness: differences in richness, where the poorer sample is a subset of the richer one
    nestedness = (abs(b - c) / (a + b + c)) * a / (a + 2 * min(b, c))

    return jaccard, turnover, nestedness
''',

'select_sequences': '''
def select_sequences(df_taxon_table, samples, selection_level, selected_taxa, label_level, id_length):
    """ ESVs (sequences) of the selected taxa with reads, and a unique label for each ESV (shortened hash + taxon name) """
    df = df_taxon_table[df_taxon_table[selection_level].isin(selected_taxa)]
    df = df[df[samples].sum(axis=1) != 0]
    labels = []
    for _, row in df.iterrows():
        label = str(row['Hash'])[:id_length]
        if label_level != 'None' and row[label_level] != '':
            label = f'{label} {row[label_level]}'
        # Labels must be unique (e.g. if the hashes are shortened too much)
        if label in labels:
            label = f'{label} ({labels.count(label) + 1})'
        labels.append(label)
    sequences = [str(seq).upper().replace(' ', '') for seq in df['Seq']]
    return labels, sequences
''',

'align_and_count_differences': '''
def align_and_count_differences(sequences, alignment):
    """ Number of differences (mismatches + gaps) and p-distance between all pairs of sequences
        MAFFT: one multiple alignment / Pairwise (Biopython): one global alignment per pair (no extra software needed) """
    n = len(sequences)
    n_diff = np.zeros((n, n))
    p_dist = np.zeros((n, n))
    aligned = None

    if alignment == 'MAFFT' and shutil.which('mafft') is not None:
        # Multiple alignment with MAFFT (the sequences are numbered 0, 1, 2 ...)
        with open('mafft_input.fasta', 'w') as f:
            for i, seq in enumerate(sequences):
                f.write(f'>{i}\\n{seq}\\n')
        result = subprocess.run(['mafft', '--auto', '--quiet', 'mafft_input.fasta'], capture_output=True, text=True)
        Path('mafft_input.fasta').unlink()
        with open('mafft_output.fasta', 'w') as f:
            f.write(result.stdout)
        records = {int(r.id): str(r.seq).upper() for r in SeqIO.parse('mafft_output.fasta', 'fasta')}
        Path('mafft_output.fasta').unlink()
        aligned = [records[i] for i in range(n)]
        # Count the differences (positions where both sequences have a gap are ignored)
        arr = np.array([list(seq) for seq in aligned])
        for i in range(n):
            both_gaps = (arr == '-') & (arr[i] == '-')
            n_diff[i] = ((arr != arr[i]) & ~both_gaps).sum(axis=1)
            p_dist[i] = n_diff[i] / (~both_gaps).sum(axis=1)
    else:
        # Pairwise global alignments
        aligner = Align.PairwiseAligner(mode='global', match_score=1, mismatch_score=-1, open_gap_score=-3, extend_gap_score=-1)
        for i in range(n):
            for j in range(i + 1, n):
                counts = aligner.align(sequences[i], sequences[j])[0].counts()
                differences = counts.mismatches + counts.gaps
                n_diff[i, j] = n_diff[j, i] = differences
                p_dist[i, j] = p_dist[j, i] = differences / (counts.identities + differences)

    return n_diff, p_dist, aligned
''',

'save_taxon_table': '''
def save_taxon_table(df_taxon_table, df_metadata_table, output_file):
    """ Save a Taxon Table like TTT does: ESVs without reads are removed, the rows are sorted by taxonomy, two sheets """

    # Sample columns: all columns after "Seq"
    samples = df_taxon_table.columns.tolist()[df_taxon_table.columns.tolist().index('Seq') + 1:]

    # Remove ESVs without reads in any sample
    df_taxon_table = df_taxon_table[(df_taxon_table[samples] != 0).any(axis=1)]

    # Sort the ESVs by their taxonomy
    sort_columns = [c for c in ['Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Similarity'] if c in df_taxon_table.columns]
    df_taxon_table = df_taxon_table.sort_values(by=sort_columns)

    # Two sheets: "Taxon Table" and "Metadata Table"
    with pd.ExcelWriter(output_file) as writer:
        df_taxon_table.to_excel(writer, sheet_name='Taxon Table', index=False)
        df_metadata_table.to_excel(writer, sheet_name='Metadata Table', index=False)
    print(f'Saved: {output_file} ({len(df_taxon_table)} ESVs, {len(samples)} samples)')
''',

'simple_taxon_table': '''
def simple_taxon_table(df_taxon_table):
    """ Merge all ESVs with identical taxonomy into one row (the reads are summed, the ESV with the most reads is the representative) """
    df = df_taxon_table.copy()
    if 'Similarity' not in df.columns:
        df['Similarity'] = 0

    # Taxonomy columns (between "Hash" and "Species") and sample columns (after "Seq")
    columns = df.columns.tolist()
    taxonomy = columns[columns.index('Hash') + 1:columns.index('Species') + 1]
    samples = columns[columns.index('Seq') + 1:]

    # One key per taxonomy, e.g. "Animalia|Chordata|...|Salmo trutta"
    df['taxon_key'] = df[taxonomy].astype(str).agg('|'.join, axis=1)

    # Sort by reads: the first row of each taxonomy is the ESV with the most reads
    df['total_reads'] = df[samples].sum(axis=1)
    df = df.sort_values('total_reads', ascending=False, kind='stable')
    df['similarity_number'] = pd.to_numeric(df['Similarity'], errors='coerce')

    # One row per taxonomy: representative ESV, highest similarity, number of merged ESVs, summed reads
    grouped = df.groupby('taxon_key', sort=False)
    df_simple = pd.concat([grouped[['Hash'] + taxonomy + ['Seq']].first(),
                           grouped['similarity_number'].max().rename('Similarity'),
                           grouped.size().rename('N_hashes'),
                           grouped[samples].sum()], axis=1)
    return df_simple[['Hash'] + taxonomy + ['Similarity', 'N_hashes', 'Seq'] + samples].reset_index(drop=True)
''',

'count_open_reading_frames': '''
def count_open_reading_frames(seq, genetic_code):
    """ Number of forward reading frames (0, 1, 2) without a stop codon: 0 = no open reading frame """
    seq = seq.upper().replace(' ', '')
    # Stop codons of the genetic code (e.g. TAA, TAG, AGA, AGG for vertebrate mitochondria)
    stop_codons = set(CodonTable.unambiguous_dna_by_id[genetic_code].stop_codons)
    n_orfs = 0
    for frame in [0, 1, 2]:
        # All codons of this reading frame
        codons = [seq[i:i + 3] for i in range(frame, len(seq) - 2, 3)]
        if not any(codon in stop_codons for codon in codons):
            n_orfs += 1
    return n_orfs
''',

'gbif_accepted_species': '''
def gbif_accepted_species(name, checklist):
    """ GBIF key of a species, its accepted name (synonyms resolve to the accepted species) and the key of its genus
        Only exact matches are used; names with special characters (e.g. "Salmo sp.") are skipped """
    if not re.fullmatch(r'[A-Za-z ]+', name):
        return None, None, None
    try:
        result = gbif_species.name_backbone(scientificName=name, strict=True, checklistKey=checklist)
    except Exception:
        return None, None, None
    if result.get('diagnostics', {}).get('matchType', result.get('matchType', '')) != 'EXACT':
        return None, None, None
    # Classification: rank -> taxon (e.g. "SPECIES" -> accepted species)
    classification = {c.get('rank'): c for c in result.get('classification', [])}
    species = classification.get('SPECIES', {})
    species_key = species.get('key') or result.get('speciesKey')
    accepted_name = species.get('name') or result.get('species') or name
    genus_key = classification.get('GENUS', {}).get('key') or result.get('genusKey')
    return (str(species_key) if species_key else None), accepted_name, (str(genus_key) if genus_key else None)
''',

'save_plotly': '''
def save_plotly(fig, output_file):
    """ Save a plotly figure as interactive html and as pdf (pdf requires the package kaleido) """
    fig.write_html(f'{output_file}.html')
    try:
        fig.write_image(f'{output_file}.pdf')
    except Exception as error:
        print(f'The pdf could not be saved ({error}) - the html file was saved.')
''',
}

########################################################################################################################
# One template per analysis
# variables: (name, explanation) - the values are filled in by TTT
# body: the analysis (inside the function, indented by 4 spaces)

TEMPLATES = {

'alpha_diversity': {
    'title': 'Alpha diversity',
    'description': 'Alpha diversity (richness, Shannon diversity or evenness) of each sample, shown per sample (bar) or per metadata group (box/violin).',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go', 'from skbio.diversity.alpha import shannon, heip_e, pielou_e'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" (richness = number of species) or "Hash" (number of ESVs)'),
        ('measure', 'Alpha diversity measure: "Richness", "Shannon Diversity", "Heip Evenness" or "Pielou Evenness"'),
        ('quantification', 'Only for Shannon/evenness: calculated from the "Rel. Reads" or from the number of ESVs per taxon'),
        ('display_mode', 'Plot: "Bar" or "Scatter" (one value per sample), "Box" or "Violin" (one box per metadata group)'),
        ('sample_level', 'Metadata category for the groups of the box/violin plot (e.g. "Site")'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Remove the ESVs without an assignment at the selected taxonomic level (e.g. no species name)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']

    # 3) Number of ESVs and reads per taxon (rows) and sample (columns)
    esvs_per_taxon = (df[samples] != 0).groupby(df[taxon_level]).sum()
    reads_per_taxon = df[samples].groupby(df[taxon_level]).sum()

    # 4) One value per sample
    if measure == 'Richness':
        # Richness = number of taxa found in the sample (taxa with at least one ESV with reads)
        values = (esvs_per_taxon > 0).sum()
    else:
        # Shannon and evenness need an amount per taxon: relative reads (%) or the number of ESVs
        if quantification == 'Rel. Reads':
            counts = reads_per_taxon.div(reads_per_taxon.sum(axis=0), axis=1).fillna(0) * 100
        else:
            counts = esvs_per_taxon
        # The functions of scikit-bio calculate the measure for one sample (one column)
        functions = {'Shannon Diversity': shannon, 'Heip Evenness': heip_e, 'Pielou Evenness': pielou_e}
        values = counts.apply(functions[measure])
    print(values)

    # 5) Plot
    fig = go.Figure()
    if display_mode in ['Bar', 'Scatter']:
        # One value per sample
        if display_mode == 'Bar':
            fig.add_trace(go.Bar(x=values.index, y=values.values))
        else:
            fig.add_trace(go.Scatter(x=values.index, y=values.values, fill='tozeroy'))
    else:
        # One box (or violin) per metadata group - samples without a value for this category are excluded
        group_samples = samples_with_metadata(df_metadata_table, sample_level, samples)
        groups = df_metadata_table.set_index('Samples').loc[group_samples, sample_level]
        for group in groups.unique():
            group_values = values[groups[groups == group].index]
            if display_mode == 'Box':
                fig.add_trace(go.Box(y=group_values, name=str(group), boxpoints='all'))
            else:
                fig.add_trace(go.Violin(y=group_values, name=str(group), points='all'))
    fig.update_yaxes(title=f'{taxon_level} {measure}', rangemode='tozero')
    fig.update_layout(template='simple_white', title=f'{measure} ({taxon_level})', showlegend=False)

    # 6) Save the plot and the values
    save_plotly(fig, f'{output_folder}/{measure}_{taxon_level}')
    values.to_frame(measure).to_excel(f'{output_folder}/{measure}_{taxon_level}_values.xlsx')
''',
},

'beta_diversity_matrix': {
    'title': 'Beta diversity matrix',
    'description': 'Pairwise (dis)similarity between all samples (or metadata groups): Jaccard (presence/absence) or Bray-Curtis (reads).',
    'imports': ['import pandas as pd', 'import plotly.express as px', 'from scipy.spatial.distance import pdist, squareform'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" or "Hash" (single ESVs)'),
        ('calculation', '"Jaccard (qualitative)" = presence/absence, "Bray-Curtis (quantitative)" = based on the reads'),
        ('measure', '"Similarity" or "Dissimilarity" (= 1 - similarity)'),
        ('sample_level', '"Samples" or a metadata category (e.g. "Site"): the reads of all samples of a group are summed'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Reads per taxon (rows) and sample (columns) - ESVs without an assignment at this level are removed
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()

    # 3) Optional: merge the samples of each metadata group (samples without a value are removed)
    if sample_level != 'Samples':
        samples = samples_with_metadata(df_metadata_table, sample_level, samples)
        reads = merge_samples_by_metadata(reads, df_metadata_table, sample_level, samples)

    # 4) Distance between all pairs of samples (pdist expects one row per sample -> transpose)
    data = reads.T.to_numpy(dtype=float)
    if calculation == 'Jaccard (qualitative)':
        # Jaccard: only presence (reads > 0) or absence counts
        distances = squareform(pdist(data != 0, metric='jaccard'))
    else:
        # Bray-Curtis: based on the number of reads
        distances = squareform(pdist(data, metric='braycurtis'))
    df_distances = pd.DataFrame(distances, index=reads.columns, columns=reads.columns).fillna(0)

    # 5) Similarity = 1 - dissimilarity
    if measure == 'Similarity':
        df_distances = 1 - df_distances
    df_distances = df_distances.round(2)
    print(df_distances)

    # 6) Plot as heatmap and save
    fig = px.imshow(df_distances, text_auto=True)
    fig.update_layout(template='simple_white', title=f'{calculation} {measure} ({taxon_level})')
    save_plotly(fig, f'{output_folder}/{calculation}_{measure}_{taxon_level}')
    df_distances.to_excel(f'{output_folder}/{calculation}_{measure}_{taxon_level}.xlsx')
''',
},

'pcoa': {
    'title': 'PCoA (Principal Coordinate Analysis)',
    'description': 'Ordination of the samples based on Jaccard or Bray-Curtis distances, with an ANOSIM test between metadata groups.',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go', 'from scipy.spatial.distance import pdist, squareform',
                'from skbio import DistanceMatrix', 'from skbio.stats.ordination import pcoa', 'from skbio.stats.distance import anosim'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" or "Hash" (single ESVs)'),
        ('calculation', '"Jaccard (qualitative)" = presence/absence, "Bray-Curtis (quantitative)" = based on the reads'),
        ('group_level', '"Samples" or a metadata category (e.g. "Site") for the colors and the ANOSIM test'),
    ],
    'body': '''
    # 1) Load the Taxon Table (samples without a value for the metadata category are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, group_level, samples)

    # 2) Reads per taxon (rows) and sample (columns)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()

    # 3) Distance matrix between all samples
    data = reads.T.to_numpy(dtype=float)
    if calculation == 'Jaccard (qualitative)':
        distances = squareform(pdist(data != 0, metric='jaccard'))
    else:
        distances = squareform(pdist(data, metric='braycurtis'))
    df_distances = pd.DataFrame(distances, index=samples, columns=samples).fillna(0)

    # 4) PCoA: places the samples in a few dimensions (axes), so that their distances are kept as well as possible
    result = pcoa(df_distances)
    # Share of the variation that each axis explains (in %)
    explained = result.proportion_explained * 100
    df_pcoa = result.samples
    df_pcoa.index = samples
    print(explained.head())

    # 5) ANOSIM: are the samples of one group more similar to each other than to samples of other groups?
    #    R close to 1 = groups clearly different, R close to 0 = no difference
    title = 'PCoA'
    if group_level != 'Samples':
        groups = df_metadata_table.set_index('Samples').loc[samples, group_level].astype(str).tolist()
        test = anosim(DistanceMatrix(df_distances.values, ids=samples), groups, permutations=999)
        title = f'{group_level}: ANOSIM R={round(test["test statistic"], 3)}, p={test["p-value"]}'
        print(title)
    else:
        groups = ['Samples'] * len(samples)

    # 6) Plot the first two axes, one color per group
    fig = go.Figure()
    for group in sorted(set(groups)):
        rows = [i for i, g in enumerate(groups) if g == group]
        fig.add_trace(go.Scatter(x=df_pcoa.iloc[rows, 0], y=df_pcoa.iloc[rows, 1], mode='markers', name=group, text=df_pcoa.index[rows]))
    fig.update_xaxes(title=f'PC1 ({explained.iloc[0]:.1f}%)')
    fig.update_yaxes(title=f'PC2 ({explained.iloc[1]:.1f}%)')
    fig.update_layout(template='simple_white', title=title)

    # 7) Save
    save_plotly(fig, f'{output_folder}/{calculation}_{taxon_level}_PCoA')
    df_pcoa.to_excel(f'{output_folder}/{calculation}_{taxon_level}_PCoA.xlsx')
''',
},

'venn_diagram': {
    'title': 'Venn diagram',
    'description': 'Shared and unique taxa between 2 or 3 metadata groups (e.g. sites or methods).',
    'imports': ['import pandas as pd', 'import matplotlib.pyplot as plt', 'from matplotlib_venn import venn2, venn3'],
    'helpers': ['load_taxon_table', 'samples_with_metadata'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" or "Hash" (single ESVs)'),
        ('metadata', 'Metadata category with 2 or 3 groups (e.g. "Season")'),
    ],
    'body': '''
    # 1) Load the Taxon Table (samples without a value for the metadata category are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, metadata, samples)
    groups = df_metadata_table.set_index('Samples').loc[samples, metadata]

    # 2) Taxa found in each group: taxa with reads in at least one sample of the group
    taxa_per_group = {}
    for group in sorted(groups.unique(), key=str):
        group_samples = groups[groups == group].index.tolist()
        found = df_taxon_table[df_taxon_table[group_samples].sum(axis=1) > 0]
        taxa_per_group[str(group)] = set([taxon for taxon in found[taxon_level] if taxon != ''])
        print(group, len(taxa_per_group[str(group)]), 'taxa')

    # 3) Venn diagram (2 or 3 groups)
    plt.figure()
    if len(taxa_per_group) == 2:
        venn2(list(taxa_per_group.values()), set_labels=list(taxa_per_group.keys()))
    elif len(taxa_per_group) == 3:
        venn3(list(taxa_per_group.values()), set_labels=list(taxa_per_group.keys()))
    else:
        print(f'Venn diagrams need 2 or 3 groups, but "{metadata}" has {len(taxa_per_group)} groups.')
        return
    plt.title(f'{taxon_level} ({metadata})')
    plt.savefig(f'{output_folder}/Venn_{taxon_level}_{metadata}.pdf', bbox_inches='tight')

    # 4) Table: which taxon was found in which group
    all_taxa = sorted(set().union(*taxa_per_group.values()), key=str)
    df_out = pd.DataFrame({taxon_level: all_taxa})
    for group, taxa in taxa_per_group.items():
        df_out[group] = ['Yes' if taxon in taxa else 'No' for taxon in all_taxa]
    df_out.to_excel(f'{output_folder}/Venn_{taxon_level}_{metadata}.xlsx', index=False)
''',
},

'haplotype_diversity': {
    'title': 'Haplotype diversity',
    'description': 'Diversity of the haplotype (ESV) frequencies per taxon and site: richness, effective number of haplotypes (Hill numbers q=1 and q=2), haplotype diversity, evenness and the frequency of the dominant haplotype.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go', 'from scipy import stats'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'hill_number', 'haplotype_frequencies', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('site_level', '"Samples" or a metadata category (e.g. "Site", "River km"): the reads of all samples of a site are summed'),
        ('min_reads', 'Minimum number of reads of a taxon at a site (fewer reads = not used at this site)'),
        ('min_frequency', 'Minimum frequency of a haplotype in % (rarer haplotypes are removed, e.g. sequencing errors)'),
        ('heatmap_measure', 'Measure shown in the heatmap (a column of the results table)'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Haplotype frequencies of each taxon at each site (see the function haplotype_frequencies)
    frequencies = haplotype_frequencies(df_taxon_table, df_metadata_table, samples, taxon_level, site_level, min_reads, min_frequency)

    # 3) Diversity measures for each taxon and site
    rows = []
    for (taxon, site), p in frequencies.items():
        rows.append({
            'Taxon': taxon,
            'Site': site,
            # Haplotype richness = number of haplotypes (Hill number q=0)
            'Haplotypes': len(p),
            # Effective number of haplotypes: number of equally common haplotypes with the same diversity
            'Effective haplotypes (q=1)': round(hill_number(p, 1), 3),
            'Effective haplotypes (q=2)': round(hill_number(p, 2), 3),
            # Haplotype diversity: probability that two random reads belong to different haplotypes
            'Haplotype diversity': round(1 - (p ** 2).sum(), 3),
            # Evenness: 1 = all haplotypes equally common (not defined for a single haplotype)
            'Evenness': round(hill_number(p, 2) / len(p), 3) if len(p) > 1 else np.nan,
            # Frequency of the most common haplotype
            'Dominant haplotype': round(p.max(), 3),
        })
    df_results = pd.DataFrame(rows)
    print(df_results)

    # 4) Heatmap: taxa (rows) x sites (columns), colors relative to the highest value of each taxon
    matrix = df_results.pivot(index='Taxon', columns='Site', values=heatmap_measure)
    relative = matrix.div(matrix.max(axis=1), axis=0)
    fig = go.Figure(go.Heatmap(z=relative.values, x=[str(i) for i in matrix.columns], y=matrix.index,
                               text=matrix.round(2).values, texttemplate='%{text}', colorscale='Blues', xgap=1, ygap=1, showscale=False))
    fig.update_yaxes(autorange='reversed')
    fig.update_layout(template='simple_white', title=f'{heatmap_measure} per {taxon_level} and {site_level}')

    # 5) Spearman correlation per taxon: does the measure change along the sites (e.g. river km)?
    #    (only if the sites are numbers, e.g. river km)
    site_numbers = pd.to_numeric(pd.Series(matrix.columns), errors='coerce')
    if site_numbers.notna().all():
        for taxon in matrix.index:
            values = matrix.loc[taxon]
            found = values.notna().values
            if found.sum() >= 3 and values[found].nunique() > 1:
                rho, p_value = stats.spearmanr(site_numbers[found], values[found])
                print(f'{taxon}: rho={rho:.3f}, p={p_value:.2e}')

    # 6) Save
    save_plotly(fig, f'{output_folder}/haplotype_diversity_{taxon_level}_{site_level}')
    df_results.to_excel(f'{output_folder}/haplotype_diversity_{taxon_level}_{site_level}.xlsx', index=False)
''',
},

'hill_profile': {
    'title': 'Haplotype diversity profile (Hill numbers)',
    'description': 'Effective number of haplotypes of one taxon for the orders q = 0 to 3, one line per site. Flat line = equally common haplotypes, steep drop = one dominant haplotype.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'hill_number', 'haplotype_frequencies', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('taxon', 'Taxon of the profile (e.g. "Salmo trutta")'),
        ('site_level', '"Samples" or a metadata category (e.g. "Site"): the reads of all samples of a site are summed'),
        ('min_reads', 'Minimum number of reads of the taxon at a site'),
        ('min_frequency', 'Minimum frequency of a haplotype in % (rarer haplotypes are removed)'),
    ],
    'body': '''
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
''',
},

'richness_vs_hill': {
    'title': 'Haplotype richness vs. effective number of haplotypes',
    'description': 'Does the haplotype (ESV) richness reflect the frequency-based diversity? All taxa and sites, with the 1:1 line and Spearman correlation.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go', 'from scipy import stats'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'hill_number', 'haplotype_frequencies', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('site_level', '"Samples" or a metadata category (e.g. "Site"): the reads of all samples of a site are summed'),
        ('min_reads', 'Minimum number of reads of a taxon at a site'),
        ('min_frequency', 'Minimum frequency of a haplotype in % (rarer haplotypes are removed)'),
        ('q', 'Order of the Hill number that is compared with the richness (1 or 2)'),
    ],
    'body': '''
    # 1) Load the Taxon Table and calculate the haplotype frequencies of each taxon at each site
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    frequencies = haplotype_frequencies(df_taxon_table, df_metadata_table, samples, taxon_level, site_level, min_reads, min_frequency)

    # 2) Richness (q=0) and effective number (q) for each taxon and site
    df = pd.DataFrame([{'Taxon': taxon, 'Site': site, 'Richness': len(p), 'Effective number': hill_number(p, q)}
                       for (taxon, site), p in frequencies.items()])

    # 3) Spearman correlation: all taxa and sites, and only those with at least 2 haplotypes
    #    (a single haplotype always has richness 1 and effective number 1 - this increases rho)
    for name, subset in [('All', df), ('>= 2 haplotypes', df[df['Richness'] >= 2])]:
        rho, p_value = stats.spearmanr(subset['Richness'], subset['Effective number'])
        print(f'{name} (n={len(subset)}): rho={rho:.3f}, p={p_value:.2e}')

    # 4) Plot: points below the 1:1 line = the richness overestimates the diversity
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=[0, df['Richness'].max()], y=[0, df['Richness'].max()], mode='lines', line=dict(dash='dash', color='grey'), name='1:1'))
    for taxon in sorted(df['Taxon'].unique()):
        subset = df[df['Taxon'] == taxon]
        fig.add_trace(go.Scatter(x=subset['Richness'], y=subset['Effective number'], mode='markers', name=taxon, text=subset['Site']))
    fig.update_xaxes(title='Haplotype richness (q=0)', dtick=1)
    fig.update_yaxes(title=f'Effective number of haplotypes (q={q})')
    fig.update_layout(template='simple_white', title=f'Haplotype richness vs. effective number (q={q})')

    # 5) Save
    save_plotly(fig, f'{output_folder}/richness_vs_hill_q{q}')
    df.to_excel(f'{output_folder}/richness_vs_hill_q{q}.xlsx', index=False)
''',
},

'time_series_plot': {
    'title': 'Time series plot',
    'description': 'One value per sample (e.g. richness) over time (e.g. Year), colored by a sample group (e.g. Site). Mean and standard deviation per time point.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('time_column', 'Metadata column with the time points (x-axis), e.g. "Year"'),
        ('group_column', 'Metadata column with the sample groups (colors), e.g. "Site" - or "None"'),
        ('measure', 'Value per sample: "Richness", "Shannon diversity", "Reads of selected taxa", "Rel. reads of selected taxa (%)", "ESVs of selected taxa" or "Metadata column"'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('selected_taxa', 'Only for the measures "... of selected taxa": the taxa that are summed up'),
        ('metadata_value_column', 'Only for the measure "Metadata column": a metadata column with numbers (e.g. "Temperature")'),
        ('display_mode', '"Lines + mean", "Scatter (all samples)", "Box", "Violin" or "Bar (mean)"'),
    ],
    'body': '''
    # 1) Load the Taxon Table (samples without a time point or group are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, time_column, samples)
    samples = samples_with_metadata(df_metadata_table, group_column, samples)

    # 2) Reads per taxon (rows) and sample (columns) - ESVs without an assignment at this level are removed
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()

    # 3) One value per sample
    if measure == 'Richness':
        # Number of taxa with reads
        values = (reads > 0).sum()
    elif measure == 'Shannon diversity':
        # Shannon index H = -sum(p * ln(p)), p = share of the reads of each taxon
        shares = reads / reads.sum()
        values = -(shares * np.log(shares.where(shares > 0))).sum()
    elif measure == 'Metadata column':
        # A value from the Metadata Table (e.g. water temperature)
        values = pd.to_numeric(df_metadata_table.set_index('Samples').loc[samples, metadata_value_column], errors='coerce')
    elif measure == 'Reads of selected taxa':
        values = reads.loc[[t for t in selected_taxa if t in reads.index]].sum()
    elif measure == 'Rel. reads of selected taxa (%)':
        # Share of the selected taxa in all reads of the sample
        values = reads.loc[[t for t in selected_taxa if t in reads.index]].sum() / df_taxon_table[samples].sum() * 100
    else:
        # Number of ESVs of the selected taxa
        values = (df_taxon_table[df_taxon_table[taxon_level].isin(selected_taxa)][samples] > 0).sum()

    # 4) Table with one row per sample: time point, group and value
    meta = df_metadata_table.set_index('Samples').loc[samples]
    df_values = pd.DataFrame({'Sample': samples,
                              'Time': meta[time_column].astype(str).values,
                              'Group': meta[group_column].astype(str).values if group_column != 'None' else 'All samples',
                              'Value': values.values})
    time_points = sorted(df_values['Time'].unique())

    # 5) Mean and standard deviation per group and time point
    summary = df_values.groupby(['Group', 'Time'])['Value'].agg(['mean', 'std']).reset_index()
    print(summary)

    # 6) Plot: one color per group
    fig = go.Figure()
    for group in sorted(df_values['Group'].unique()):
        values = df_values[df_values['Group'] == group]
        means = summary[summary['Group'] == group]
        if display_mode == 'Box':
            fig.add_trace(go.Box(x=values['Time'], y=values['Value'], name=group, boxpoints='all'))
        elif display_mode == 'Violin':
            fig.add_trace(go.Violin(x=values['Time'], y=values['Value'], name=group, points='all'))
        elif display_mode == 'Scatter (all samples)':
            fig.add_trace(go.Scatter(x=values['Time'], y=values['Value'], mode='markers', name=group, text=values['Sample']))
        elif display_mode == 'Bar (mean)':
            fig.add_trace(go.Bar(x=means['Time'], y=means['mean'], error_y=dict(type='data', array=means['std'].fillna(0)), name=group))
        else:
            fig.add_trace(go.Scatter(x=means['Time'], y=means['mean'], error_y=dict(type='data', array=means['std'].fillna(0)), mode='lines+markers', name=group))
    fig.update_xaxes(title=time_column, type='category', categoryorder='array', categoryarray=time_points)
    fig.update_yaxes(title=measure, rangemode='tozero')
    fig.update_layout(template='simple_white', boxmode='group', violinmode='group', barmode='group', title=f'{measure} per {time_column}')

    # 7) Save
    save_plotly(fig, f'{output_folder}/time_series_{time_column}')
    df_values.to_excel(f'{output_folder}/time_series_{time_column}.xlsx', index=False)
''',
},

'read_distribution': {
    'title': 'Read distribution',
    'description': 'Stacked bars: reads (relative or absolute) or number of ESVs of each taxon per sample or metadata group.',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level of the bar segments, e.g. "Family"'),
        ('sample_level', '"Samples" or a metadata category (e.g. "Site"): the reads of all samples of a group are summed'),
        ('display_mode', '"Relative Reads", "Absolute Reads" or the number of ESVs per taxon (e.g. "ESVs")'),
        ('missing_taxonomy', '"Exclude" or "Include" (ESVs without assignment at this level are shown as "Unassigned")'),
        ('other_threshold', 'Taxa below this share (%) of a sample are combined into "Other" (0 = off)'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Optional: merge the samples of each metadata group (the reads of all samples of a group are summed)
    df = df_taxon_table.copy()
    if sample_level != 'Samples':
        samples = samples_with_metadata(df_metadata_table, sample_level, samples)
        merged = merge_samples_by_metadata(df, df_metadata_table, sample_level, samples)
        samples = list(merged.columns)
        df = pd.concat([df[[taxon_level]], merged], axis=1)

    # 3) ESVs without an assignment at this level: remove them or call them "Unassigned"
    if missing_taxonomy == 'Exclude':
        df = df[df[taxon_level] != '']
    taxa = df[taxon_level].replace('', 'Unassigned')

    # 4) One value per taxon and sample: the sum of the reads, or the number of ESVs with reads
    if display_mode in ['Relative Reads', 'Absolute Reads']:
        df_data = df[samples].groupby(taxa).sum()
    else:
        df_data = (df[samples] != 0).groupby(taxa).sum()

    # 5) Optional: taxa with less than X% of the reads of a sample are combined into "Other" (separately for each sample)
    if other_threshold > 0:
        shares = df_data.div(df_data.sum(axis=0), axis=1) * 100
        below = shares < other_threshold
        other = df_data.where(below, 0).sum(axis=0)
        df_data = df_data.where(~below, 0)
        df_data = df_data[(df_data != 0).any(axis=1)]
        df_data.loc['Other'] = other

    # 6) Relative values: each sample sums up to 100%
    df_relative = df_data.div(df_data.sum(axis=0), axis=1).fillna(0) * 100
    print(df_relative.round(2))

    # 7) Stacked bar chart: one bar segment per taxon
    fig = go.Figure()
    plot_data = df_relative if display_mode == 'Relative Reads' else df_data
    for taxon in plot_data.index:
        fig.add_trace(go.Bar(x=samples, y=plot_data.loc[taxon], name=str(taxon)))
    fig.update_yaxes(title='Reads (%)' if display_mode == 'Relative Reads' else display_mode)
    fig.update_layout(template='simple_white', barmode='stack', title=f'Distribution of {display_mode} ({taxon_level})')

    # 8) Save
    save_plotly(fig, f'{output_folder}/read_distribution_{taxon_level}')
    df_relative.to_excel(f'{output_folder}/read_distribution_{taxon_level}.xlsx')
''',
},

'read_autocorrelation': {
    'title': 'Read / ESV auto-correlation',
    'description': 'Do samples with more reads also have more ESVs? Reads vs. number of ESVs per sample, with a linear regression line and Spearman correlation.',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go', 'from scipy import stats'],
    'helpers': ['load_taxon_table', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Per sample: total number of reads and number of ESVs with reads
    reads = df_taxon_table[samples].sum()
    esvs = (df_taxon_table[samples] != 0).sum()

    # 3) Linear regression (for the line) and Spearman correlation (rank-based, for the strength of the relation)
    regression = stats.linregress(reads, esvs)
    rho, p = stats.spearmanr(reads, esvs)
    print(f'Spearman rho={rho:.3f}, p={p:.2e}')

    # 4) Plot: one point per sample and the regression line
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=reads, y=esvs, mode='markers', text=samples, name='Samples'))
    fig.add_trace(go.Scatter(x=reads, y=regression.intercept + regression.slope * reads, mode='lines', name='Regression line'))
    fig.update_xaxes(title='Reads')
    fig.update_yaxes(title='ESVs')
    fig.update_layout(template='simple_white', title=f'Read/ESV auto-correlation rho={rho:.3f} (p={p:.2e})')

    # 5) Save
    save_plotly(fig, f'{output_folder}/read_esv_autocorrelation')
    pd.DataFrame({'Sample': samples, 'Reads': reads.values, 'ESVs': esvs.values}).to_excel(f'{output_folder}/read_esv_autocorrelation.xlsx', index=False)
''',
},

'read_rarefaction': {
    'title': 'Read-based rarefaction curves',
    'description': 'How many taxa would have been found with fewer reads? Reads are drawn randomly (without replacement) from each sample, and the detected taxa are counted.',
    'imports': ['import math', 'import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level that is counted, e.g. "Species" or "Hash" (ESVs)'),
        ('sampling_points', 'Number of sampling depths (points on the x-axis)'),
        ('repetitions', 'Number of random draws per sampling depth (the mean is plotted)'),
        ('y_axis', '"Absolute" (number of taxa) or "Relative" (% of all taxa of the sample)'),
    ],
    'body': '''
    # 1) Load the Taxon Table (ESVs without an assignment at this level are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']

    # Random number generator (results differ slightly between runs, because the draws are random)
    rng = np.random.default_rng()
    fig = go.Figure()
    results = []
    for sample in samples:
        # 2) Reads per taxon in this sample
        reads_per_taxon = df[df[sample] != 0].groupby(taxon_level)[sample].sum().to_numpy().astype(np.int64)
        total_reads = reads_per_taxon.sum()
        n_taxa_total = len(reads_per_taxon)

        # 3) Sampling depths: 0, 1/10, 2/10 ... of all reads of the sample
        x_values, y_values = [], []
        for step in range(sampling_points + 1):
            n_reads = min(math.ceil(total_reads / sampling_points * step), total_reads)
            found = []
            for repetition in range(repetitions):
                if n_taxa_total == 0:
                    found.append(0)
                    continue
                # Draw n_reads reads without replacement and count the taxa with at least one read
                sub_sample = rng.multivariate_hypergeometric(reads_per_taxon, n_reads)
                n_taxa = np.count_nonzero(sub_sample)
                if y_axis == 'Relative':
                    n_taxa = n_taxa / n_taxa_total * 100
                found.append(n_taxa)
            x_values.append(n_reads)
            y_values.append(np.mean(found))
            results.append({'Sample': sample, 'Reads': n_reads, taxon_level: np.mean(found), 'STDEV': np.std(found)})

        # 4) One curve per sample (a curve that reaches a plateau = the sequencing depth was sufficient)
        fig.add_trace(go.Scatter(x=x_values, y=y_values, mode='lines', name=sample))

    fig.update_xaxes(title='Reads')
    fig.update_yaxes(title=f'{taxon_level} (%)' if y_axis == 'Relative' else taxon_level, rangemode='tozero')
    fig.update_layout(template='simple_white', title=f'Read-based rarefaction ({taxon_level})')

    # 5) Save
    save_plotly(fig, f'{output_folder}/read_rarefaction_{taxon_level}')
    pd.DataFrame(results).to_excel(f'{output_folder}/read_rarefaction_{taxon_level}.xlsx', index=False)
''',
},

'upset_chart': {
    'title': 'UpSet chart',
    'description': 'Shared and unique taxa between any number of metadata groups (like a Venn diagram, but for more than 3 groups).',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go', 'from plotly.subplots import make_subplots'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" or "Hash" (single ESVs)'),
        ('metadata', 'Metadata category with the groups (e.g. "Site")'),
        ('max_bars', 'Maximum number of intersections (bars) that are shown'),
        ('min_size', 'Minimum number of taxa of an intersection'),
    ],
    'body': '''
    # 1) Load the Taxon Table (samples without a value for the metadata category are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, metadata, samples)
    groups = df_metadata_table.set_index('Samples').loc[samples, metadata]
    group_names = sorted(groups.unique(), key=str)

    # 2) Taxa found in each group: taxa with reads in at least one sample of the group
    taxa_per_group = {}
    for group in group_names:
        group_samples = groups[groups == group].index.tolist()
        found = df_taxon_table[df_taxon_table[group_samples].sum(axis=1) != 0]
        taxa_per_group[group] = set([taxon for taxon in found[taxon_level] if taxon != ''])

    # 3) Intersections: for each taxon, the combination of groups it was found in
    intersections = {}
    for taxon in sorted(set().union(*taxa_per_group.values()), key=str):
        combination = tuple([group for group in group_names if taxon in taxa_per_group[group]])
        intersections.setdefault(combination, []).append(taxon)

    # 4) Table: largest intersections first
    rows = [[' & '.join(map(str, combination)), len(combination), len(taxa), ', '.join(map(str, taxa))] for combination, taxa in intersections.items()]
    df_results = pd.DataFrame(rows, columns=['Intersection', 'Number of groups', 'Number of taxa', 'Taxa'])
    df_results = df_results.sort_values(['Number of taxa', 'Number of groups'], ascending=[False, True]).reset_index(drop=True)
    print(df_results[['Intersection', 'Number of taxa']])

    # 5) Plot: bars (number of taxa) on top, dots (which groups) below
    df_plot = df_results[df_results['Number of taxa'] >= min_size].head(max_bars)
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.7, 0.3], vertical_spacing=0.02)
    fig.add_trace(go.Bar(x=list(range(len(df_plot))), y=df_plot['Number of taxa'], text=df_plot['Number of taxa'], showlegend=False), row=1, col=1)
    for x, intersection in enumerate(df_plot['Intersection']):
        included = [str(g) for g in group_names if str(g) in intersection.split(' & ')]
        excluded = [str(g) for g in group_names if str(g) not in included]
        # grey dots = group not included, black dots with a line = groups of this intersection
        fig.add_trace(go.Scatter(x=[x] * len(excluded), y=excluded, mode='markers', marker_color='lightgrey', showlegend=False), row=2, col=1)
        fig.add_trace(go.Scatter(x=[x] * len(included), y=included, mode='markers+lines', marker_color='black', showlegend=False), row=2, col=1)
    fig.update_xaxes(showticklabels=False)
    fig.update_yaxes(title=f'{taxon_level} (n)', row=1, col=1)
    fig.update_layout(template='simple_white', title=f'{taxon_level} intersections ({metadata})')

    # 6) Save
    save_plotly(fig, f'{output_folder}/upset_{taxon_level}_{metadata}')
    df_results.to_excel(f'{output_folder}/upset_{taxon_level}_{metadata}.xlsx', index=False)
''',
},

'circos': {
    'title': 'Circle (circos) diagram',
    'description': 'Taxonomic overview as a circle: outer groups (e.g. Class) are split into inner groups (e.g. Order); for each inner group the richness (e.g. number of species) and the share of the reads are shown.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import matplotlib.pyplot as plt', 'from pycirclize import Circos'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('outer_level', 'Taxonomic level of the outer groups (sectors), e.g. "Class"'),
        ('inner_level', 'Taxonomic level of the inner groups, e.g. "Order"'),
        ('richness_level', 'Taxonomic level that is counted (richness), e.g. "Species" or "Hash"'),
        ('missing_taxonomy', '"Exclude": ESVs without an assignment at the richness level are removed'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    df = df_taxon_table.copy()
    if missing_taxonomy == 'Exclude':
        df = df[df[richness_level] != '']

    # 2) For each outer group: richness and share of the reads (%) of each inner group
    results = {}
    for outer in [i for i in df[outer_level].unique() if i != '']:
        sub_df = df[df[outer_level] == outer]
        total_reads = sub_df[samples].sum().sum()
        rows = []
        for inner in [i for i in sub_df[inner_level].unique() if i != '']:
            inner_df = sub_df[sub_df[inner_level] == inner]
            # Richness = number of different taxa (at the richness level) within the inner group
            richness = len([i for i in inner_df[richness_level].unique() if i != ''])
            reads = inner_df[samples].sum().sum() / total_reads * 100
            rows.append([inner, richness, reads])
        if rows != []:
            results[outer] = pd.DataFrame(rows, columns=['Taxon', 'Richness', 'Reads (%)'])

    # 3) Circle diagram: one sector per outer group, one position per inner group
    circos = Circos({outer: len(table) for outer, table in results.items()}, space=1)
    for sector in circos.sectors:
        table = results[sector.name]
        x = np.arange(sector.start, sector.end) + 0.5
        # Outer track: richness (heatmap + labels with the inner group names)
        track = sector.add_track((51, 71))
        track.heatmap(np.array([table['Richness'].values]), cmap='Blues', vmin=0, vmax=table['Richness'].max())
        track.xticks(x, labels=table['Taxon'].tolist(), label_orientation='vertical', label_size=8)
        # Middle track: share of the reads (%)
        track = sector.add_track((28, 48))
        track.heatmap(np.array([table['Reads (%)'].values]), cmap='Blues', vmin=0, vmax=100)
        # Inner track: name of the outer group
        track = sector.add_track((21, 26))
        track.text(sector.name, size=9)
        track.axis(alpha=0.5)
    fig = circos.plotfig()
    fig.suptitle(f'{outer_level} - {inner_level} ({richness_level} richness, reads %)')

    # 4) Save the plot and one table per outer group
    fig.savefig(f'{output_folder}/circos_{outer_level}_{inner_level}.pdf', bbox_inches='tight')
    with pd.ExcelWriter(f'{output_folder}/circos_{outer_level}_{inner_level}.xlsx') as writer:
        for outer, table in results.items():
            table.to_excel(writer, sheet_name=str(outer)[:31], index=False)
''',
},

'nmds': {
    'title': 'NMDS (non-metric multidimensional scaling)',
    'description': 'Ordination of the samples based on Jaccard or Bray-Curtis distances. Unlike the PCoA, the NMDS only keeps the rank order of the distances. Stress < 0.2 = acceptable.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import inspect', 'import plotly.graph_objects as go',
                'from scipy.spatial.distance import pdist, squareform', 'from sklearn.manifold import MDS',
                'from skbio import DistanceMatrix', 'from skbio.stats.distance import anosim'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" or "Hash" (single ESVs)'),
        ('calculation', '"Jaccard (qualitative)" = presence/absence, "Bray-Curtis (quantitative)" = based on the reads'),
        ('group_level', '"Samples" or a metadata category (e.g. "Site") for the colors and the ANOSIM test'),
        ('n_axes', 'Number of NMDS dimensions (2 or 3)'),
    ],
    'body': '''
    # 1) Load the Taxon Table (samples without a value for the metadata category are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, group_level, samples)

    # 2) Reads per taxon (rows) and sample (columns)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()

    # 3) Distance matrix between all samples
    data = reads.T.to_numpy(dtype=float)
    if calculation == 'Jaccard (qualitative)':
        distances = squareform(pdist(data != 0, metric='jaccard'))
    else:
        distances = squareform(pdist(data, metric='braycurtis'))
    distances = np.nan_to_num(distances, nan=0.0)

    # 4) NMDS: samples with identical composition (distance 0) are given a tiny distance, otherwise the NMDS can fail
    nmds_distances = distances.copy()
    nmds_distances[~np.eye(len(samples), dtype=bool) & (nmds_distances == 0)] = 1e-6
    # (newer scikit-learn versions use different parameter names)
    if 'metric_mds' in inspect.signature(MDS.__init__).parameters:
        nmds = MDS(n_components=n_axes, metric_mds=False, metric='precomputed', init='random', random_state=42, n_init=10, max_iter=3000)
    else:
        nmds = MDS(n_components=n_axes, metric=False, dissimilarity='precomputed', random_state=42, n_init=10, max_iter=3000)
    coordinates = nmds.fit_transform(nmds_distances)
    df_nmds = pd.DataFrame(coordinates, index=samples, columns=[f'NMDS{i + 1}' for i in range(n_axes)])
    # Stress: how well the distances are represented (lower = better)
    print(f'Stress: {nmds.stress_:.3}')

    # 5) ANOSIM: are the samples of one group more similar to each other than to samples of other groups?
    title = f'Stress: {nmds.stress_:.3}'
    if group_level != 'Samples':
        groups = df_metadata_table.set_index('Samples').loc[samples, group_level].astype(str).tolist()
        test = anosim(DistanceMatrix(distances, ids=samples), groups, permutations=999)
        title += f' | {group_level}: ANOSIM R={round(test["test statistic"], 3)}, p={test["p-value"]}'
        print(title)
    else:
        groups = ['Samples'] * len(samples)

    # 6) Plot the first two axes, one color per group
    fig = go.Figure()
    for group in sorted(set(groups)):
        rows = [i for i, g in enumerate(groups) if g == group]
        fig.add_trace(go.Scatter(x=df_nmds.iloc[rows, 0], y=df_nmds.iloc[rows, 1], mode='markers', name=group, text=df_nmds.index[rows]))
    fig.update_xaxes(title='NMDS1')
    fig.update_yaxes(title='NMDS2')
    fig.update_layout(template='simple_white', title=title)

    # 7) Save
    save_plotly(fig, f'{output_folder}/{calculation}_{taxon_level}_NMDS')
    df_nmds.to_excel(f'{output_folder}/{calculation}_{taxon_level}_NMDS.xlsx')
''',
},

'nestedness_turnover': {
    'title': 'Nestedness and turnover',
    'description': 'Splits the Jaccard distance between two samples into turnover (taxa are replaced by other taxa) and nestedness (one sample is a subset of the other), after Baselga (2010).',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go', 'from scipy.spatial import distance'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'jaccard_turnover_nestedness', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species" or "Hash" (single ESVs)'),
        ('sample_level', '"Samples" or a metadata category (e.g. "Site"): the reads of all samples of a group are summed'),
        ('comparison', '"Starting point" (first sample vs. all others), "Adjacent samples" or "All pairwise"'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Reads per taxon (rows) and sample (columns), optionally merged per metadata group
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()
    if sample_level != 'Samples':
        samples = samples_with_metadata(df_metadata_table, sample_level, samples)
        reads = merge_samples_by_metadata(reads, df_metadata_table, sample_level, samples)
        samples = list(reads.columns)

    # 3) Presence (1) or absence (0) of each taxon
    presence = (reads > 0).astype(int)

    # 4) Pairs of samples that are compared
    if comparison == 'Starting point':
        pairs = [(samples[0], sample) for sample in samples[1:]]
    elif comparison == 'Adjacent samples':
        pairs = list(zip(samples[:-1], samples[1:]))
    else:
        pairs = [(s1, s2) for i, s1 in enumerate(samples) for s2 in samples[i + 1:]]

    # 5) Jaccard distance, turnover and nestedness of each pair
    rows = []
    for s1, s2 in pairs:
        jaccard, turnover, nestedness = jaccard_turnover_nestedness(presence[s1].values, presence[s2].values)
        rows.append({'Sample 1': s1, 'Sample 2': s2, 'Jaccard distance': jaccard, 'Turnover': turnover, 'Nestedness': nestedness})
    df_results = pd.DataFrame(rows)
    print(df_results[['Jaccard distance', 'Turnover', 'Nestedness']].agg(['mean', 'std']).round(2))

    # 6) Plot: lines along the samples, or the distribution of all pairwise values
    fig = go.Figure()
    for measure in ['Jaccard distance', 'Turnover', 'Nestedness']:
        if comparison == 'All pairwise':
            counts, bin_edges = np.histogram(df_results[measure].dropna(), bins=50, range=(0, 1))
            fig.add_trace(go.Scatter(x=(bin_edges[:-1] + bin_edges[1:]) / 2, y=counts, mode='lines', name=measure))
        else:
            fig.add_trace(go.Scatter(x=df_results['Sample 2'], y=df_results[measure], mode='lines+markers', name=measure))
    fig.update_layout(template='simple_white', title=f'Nestedness and turnover ({comparison})')

    # 7) Save
    save_plotly(fig, f'{output_folder}/nestedness_turnover_{taxon_level}')
    df_results.to_excel(f'{output_folder}/nestedness_turnover_{taxon_level}.xlsx', index=False)
''',
},

'rda': {
    'title': 'RDA (redundancy analysis)',
    'description': 'How much of the community composition is explained by environmental variables (numeric metadata)? Samples, taxa and variables are shown in one plot (triplot).',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go', 'from skbio.stats.ordination import rda'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('measure', '"Reads" (Hellinger-transformed) or the number of ESVs per taxon (square root transformed)'),
        ('variables', 'Explanatory variables: numeric columns of the Metadata Table'),
        ('color_level', '"Samples" or a metadata category for the colors of the samples'),
        ('top_taxa', 'Number of taxa arrows (taxa with the longest arrows)'),
        ('arrow_scale', 'Length of the arrows (scaling factor)'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Explanatory variables: only samples with numbers for all variables (and with reads) can be used
    meta = df_metadata_table.set_index('Samples').loc[samples, variables].apply(pd.to_numeric, errors='coerce')
    samples = [s for s in meta.dropna().index if df_taxon_table[s].sum() != 0]
    samples = samples_with_metadata(df_metadata_table, color_level, samples)
    meta = meta.loc[samples]

    # 3) Community table: samples (rows) x taxa (columns)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    if measure == 'Reads':
        # Hellinger transformation: square root of the relative reads (reduces the influence of very abundant taxa)
        community = df.groupby(taxon_level)[samples].sum().T
        community = np.sqrt(community.div(community.sum(axis=1), axis=0).astype(float))
    else:
        # Number of ESVs per taxon, square root transformed
        community = np.sqrt((df[samples] != 0).groupby(df[taxon_level]).sum().T.astype(float))
    community.columns = [str(i) for i in community.columns]

    # 4) Standardise the variables (mean = 0, standard deviation = 1), so that their units do not matter
    meta_scaled = (meta - meta.mean()) / meta.std(ddof=0)

    # 5) RDA
    result = rda(community, meta_scaled)
    explained = result.proportion_explained * 100
    print(f'Constrained variance (explained by the variables): {explained.iloc[:len(variables)].sum():.1f}%')

    # 6) Plot: samples (points), taxa (grey arrows) and variables (black arrows)
    groups = df_metadata_table.set_index('Samples').loc[samples, color_level].astype(str).tolist() if color_level != 'Samples' else ['Samples'] * len(samples)
    fig = go.Figure()
    for group in sorted(set(groups)):
        group_samples = [s for s, g in zip(samples, groups) if g == group]
        fig.add_trace(go.Scatter(x=result.samples.loc[group_samples].iloc[:, 0], y=result.samples.loc[group_samples].iloc[:, 1], mode='markers', name=group, text=group_samples))
    # Taxa with the longest arrows (strongest relation to the ordination axes)
    taxa = result.features.iloc[:, :2]
    length = (taxa.iloc[:, 0] ** 2 + taxa.iloc[:, 1] ** 2) ** 0.5
    for taxon in length.nlargest(top_taxa).index:
        x, y = taxa.loc[taxon].iloc[0] * arrow_scale, taxa.loc[taxon].iloc[1] * arrow_scale
        fig.add_annotation(x=x, y=y, ax=0, ay=0, axref='x', ayref='y', showarrow=True, arrowcolor='grey', text=taxon)
    for variable in result.biplot_scores.index:
        x, y = result.biplot_scores.loc[variable].iloc[0] * arrow_scale, result.biplot_scores.loc[variable].iloc[1] * arrow_scale
        fig.add_annotation(x=x, y=y, ax=0, ay=0, axref='x', ayref='y', showarrow=True, arrowcolor='black', text=f'<b>{variable}</b>')
    fig.update_xaxes(title=f'RDA1 ({explained.iloc[0]:.1f}%)')
    fig.update_yaxes(title=f'RDA2 ({explained.iloc[1]:.1f}%)')
    fig.update_layout(template='simple_white', title=f'RDA: {taxon_level} ({measure})')

    # 7) Save the plot and the scores
    save_plotly(fig, f'{output_folder}/RDA_{taxon_level}')
    with pd.ExcelWriter(f'{output_folder}/RDA_{taxon_level}.xlsx') as writer:
        result.samples.to_excel(writer, sheet_name='Samples')
        result.features.to_excel(writer, sheet_name='Taxa')
        result.biplot_scores.to_excel(writer, sheet_name='Variables')
''',
},

'cooccurrence_network': {
    'title': 'Co-occurrence network',
    'description': 'Network of the most abundant taxa: two taxa are connected when they occur together in at least X samples.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import networkx as nx', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level of the nodes, e.g. "Species"'),
        ('max_taxa', 'Number of taxa (the most abundant ones)'),
        ('min_shared', 'Edge threshold: minimum number of samples in which both taxa occur'),
        ('color_level', 'Metadata category of the samples (samples without a value are removed) - or "None"'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, color_level, samples)

    # 2) Reads per taxon and sample; share of all reads (%) per taxon
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()
    reads = reads[reads.sum(axis=1) > 0]
    rel_reads = reads.sum(axis=1) / reads.values.sum() * 100

    # 3) Only the most abundant taxa (otherwise the network is not readable)
    taxa = rel_reads.sort_values(ascending=False).index[:max_taxa].tolist()
    presence = (reads.loc[taxa] > 0).astype(int)

    # 4) Number of samples in which two taxa occur together (matrix product of presence/absence)
    shared = presence.values @ presence.values.T

    # 5) Network: one node per taxon, one edge per pair with enough shared samples
    G = nx.Graph()
    G.add_nodes_from(taxa)
    for i in range(len(taxa)):
        for j in range(i + 1, len(taxa)):
            if shared[i, j] >= min_shared:
                G.add_edge(taxa[i], taxa[j], weight=int(shared[i, j]))
    # Taxa without edges are removed
    G.remove_nodes_from(list(nx.isolates(G)))
    print(f'{G.number_of_nodes()} taxa, {G.number_of_edges()} edges')

    # 6) Layout: taxa that often occur together are placed close to each other
    pos = nx.spring_layout(G, weight='weight', seed=1)

    # 7) Plot: edges (lines) and nodes (size = share of the reads)
    fig = go.Figure()
    for taxon_1, taxon_2 in G.edges():
        fig.add_trace(go.Scatter(x=[pos[taxon_1][0], pos[taxon_2][0]], y=[pos[taxon_1][1], pos[taxon_2][1]], mode='lines', line=dict(color='lightgrey'), showlegend=False))
    nodes = list(G.nodes())
    sizes = 10 + 40 * np.sqrt(rel_reads.loc[nodes].values / rel_reads.loc[nodes].max())
    fig.add_trace(go.Scatter(x=[pos[n][0] for n in nodes], y=[pos[n][1] for n in nodes], mode='markers+text', text=nodes,
                             textposition='top center', marker=dict(size=sizes), showlegend=False))
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False)
    fig.update_layout(template='simple_white', title=f'Co-occurrence network (edges = at least {min_shared} shared samples)')

    # 8) Save the plot, the nodes and the edges
    save_plotly(fig, f'{output_folder}/cooccurrence_{taxon_level}')
    with pd.ExcelWriter(f'{output_folder}/cooccurrence_{taxon_level}.xlsx') as writer:
        pd.DataFrame({'Taxon': nodes, 'Rel. reads (%)': rel_reads.loc[nodes].values, 'Connected taxa': [G.degree(n) for n in nodes]}).to_excel(writer, sheet_name='Nodes', index=False)
        pd.DataFrame([[a, b, d['weight']] for a, b, d in G.edges(data=True)], columns=['Taxon 1', 'Taxon 2', 'Shared samples']).to_excel(writer, sheet_name='Edges', index=False)
''',
},

'haplotype_frequencies': {
    'title': 'Haplotype frequencies',
    'description': 'Frequency (%) of each haplotype (ESV) of one taxon at each site (stacked bars, 100% per site).',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('taxon', 'Taxon whose haplotypes are shown (e.g. "Salmo trutta")'),
        ('site_level', '"Samples" or a metadata category (e.g. "Site"): the reads of all samples of a site are summed'),
        ('min_reads', 'Sites with fewer reads of this taxon are not shown'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) All haplotypes (ESVs) of this taxon
    df = df_taxon_table[df_taxon_table[taxon_level] == taxon].set_index('Hash')

    # 3) Reads per haplotype and site (samples of a site are summed)
    samples = samples_with_metadata(df_metadata_table, site_level, samples)
    if site_level == 'Samples':
        reads = df[samples]
    else:
        reads = merge_samples_by_metadata(df, df_metadata_table, site_level, samples)

    # 4) Remove haplotypes without reads and sites with too few reads
    reads = reads.loc[reads.sum(axis=1) > 0, reads.sum() >= min_reads]

    # 5) Frequency (%) of each haplotype at each site; most common haplotype first
    frequencies = reads / reads.sum() * 100
    frequencies = frequencies.loc[frequencies.mean(axis=1).sort_values(ascending=False).index]
    print(frequencies.round(1))

    # 6) Stacked bars (the first 8 characters of the hash are used as name)
    fig = go.Figure()
    for haplotype in frequencies.index:
        fig.add_trace(go.Bar(x=[str(i) for i in frequencies.columns], y=frequencies.loc[haplotype], name=str(haplotype)[:8]))
    fig.update_yaxes(title='Haplotype frequency (%)')
    fig.update_xaxes(title=site_level)
    fig.update_layout(template='simple_white', barmode='stack', title=f'Haplotype frequencies of {taxon}')

    # 7) Save
    save_plotly(fig, f'{output_folder}/haplotype_frequencies_{taxon}')
    with pd.ExcelWriter(f'{output_folder}/haplotype_frequencies_{taxon}.xlsx') as writer:
        frequencies.round(3).to_excel(writer, sheet_name='Frequencies (%)')
        reads.loc[frequencies.index].to_excel(writer, sheet_name='Reads')
''',
},

'haplotype_distribution': {
    'title': 'Haplotype distribution',
    'description': 'Number of haplotypes (ESVs) of selected taxa in each sample.',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level of the selected taxa, e.g. "Species"'),
        ('selected_taxa', 'Taxa that are shown'),
        ('display_mode', '"Bar" (stacked) or "Scatter"'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Number of ESVs with reads per taxon and sample
    rows = []
    fig = go.Figure()
    for taxon in selected_taxa:
        sub_df = df_taxon_table[df_taxon_table[taxon_level] == taxon]
        n_esvs = (sub_df[samples] != 0).sum()
        rows.append([taxon] + n_esvs.tolist())
        # 3) One trace per taxon
        if display_mode == 'Bar':
            fig.add_trace(go.Bar(x=samples, y=n_esvs, name=taxon))
        else:
            fig.add_trace(go.Scatter(x=samples, y=n_esvs, name=taxon))
    df_results = pd.DataFrame(rows, columns=['Taxon'] + samples)
    print(df_results)

    fig.update_yaxes(title='ESVs', rangemode='tozero')
    fig.update_layout(template='simple_white', barmode='stack', title=f'Haplotypes per sample ({taxon_level})')

    # 4) Save
    save_plotly(fig, f'{output_folder}/haplotype_distribution_{taxon_level}')
    df_results.to_excel(f'{output_folder}/haplotype_distribution_{taxon_level}.xlsx', index=False)
''',
},

'phylogenetic_tree': {
    'title': 'Phylogenetic tree',
    'description': 'Tree of the selected ESVs: Neighbor-Joining (p-distances) or Maximum Likelihood with IQ-TREE (best model + 1000 ultrafast bootstraps). The alignment is calculated with MAFFT, or with pairwise alignments (Biopython) if MAFFT is not installed.',
    'imports': ['import shutil', 'import subprocess', 'from pathlib import Path', 'import numpy as np', 'import pandas as pd', 'import matplotlib.pyplot as plt',
                'from Bio import Phylo, SeqIO, Align', 'from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor'],
    'helpers': ['load_taxon_table', 'select_sequences', 'align_and_count_differences'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('selection_level', 'Taxonomic level used to select the ESVs, e.g. "Family"'),
        ('selected_taxa', 'Taxa whose ESVs are included'),
        ('label_level', 'Taxonomic level added to the tip labels (e.g. "Species") - or "None"'),
        ('id_length', 'Number of characters of the hash used in the tip labels'),
        ('alignment', '"MAFFT" (multiple alignment, requires MAFFT) or "Pairwise (Biopython)"'),
        ('tree_method', '"Neighbor-Joining" or "Maximum Likelihood (IQ-TREE)" (requires IQ-TREE and MAFFT)'),
    ],
    'body': '''
    # 1) Load the Taxon Table and select the ESVs (sequences) of the selected taxa
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    labels, sequences = select_sequences(df_taxon_table, samples, selection_level, selected_taxa, label_level, id_length)
    print(f'{len(sequences)} sequences')

    # 2) Alignment and number of differences between all pairs of sequences
    n_diff, p_dist, aligned = align_and_count_differences(sequences, alignment)

    # 3) Tree
    iqtree = shutil.which('iqtree3') or shutil.which('iqtree2') or shutil.which('iqtree')
    if tree_method == 'Maximum Likelihood (IQ-TREE)' and iqtree is not None and aligned is not None:
        # IQ-TREE needs a multiple alignment; simple IDs are used, because IQ-TREE changes special characters
        aln_fasta = f'{output_folder}/iqtree_input.fasta'
        with open(aln_fasta, 'w') as f:
            for i, seq in enumerate(aligned):
                f.write(f'>seq{i}\\n{seq}\\n')
        # -m MFP: find the best substitution model; -B 1000: ultrafast bootstraps (needs at least 4 sequences)
        command = [iqtree, '-s', aln_fasta, '-m', 'MFP', '-T', 'AUTO', '--prefix', f'{output_folder}/iqtree', '-redo']
        if len(labels) >= 4:
            command += ['-B', '1000']
        subprocess.run(command)
        tree = Phylo.read(f'{output_folder}/iqtree.treefile', 'newick')
        # Replace the simple IDs by the tip labels
        for tip in tree.get_terminals():
            tip.name = labels[int(tip.name.replace('seq', ''))]
        x_label = 'Substitutions per site'
    else:
        # Neighbor-Joining from the p-distances (Biopython needs the lower triangle of the distance matrix)
        lower_triangle = [p_dist[i, :i + 1].tolist() for i in range(len(labels))]
        tree = DistanceTreeConstructor().nj(DistanceMatrix(names=labels, matrix=lower_triangle))
        x_label = 'Branch length (p-distance)'
    # Root the tree in the middle of the longest path and sort the branches
    tree.root_at_midpoint()
    tree.ladderize()
    # Inner nodes have no names
    for clade in tree.get_nonterminals():
        clade.name = None

    # 4) Plot (bootstrap values are shown at the inner nodes, if available)
    fig, ax = plt.subplots(figsize=(8, max(4, len(labels) * 0.25)))
    Phylo.draw(tree, axes=ax, do_show=False,
               branch_labels=lambda clade: f'{clade.confidence:.0f}' if clade.confidence is not None and not clade.is_terminal() else None)
    ax.set_xlabel(x_label)
    ax.set_yticks([])
    ax.set_ylabel('')

    # 5) Save the plot and the tree (Newick format, e.g. for iTOL or FigTree)
    fig.savefig(f'{output_folder}/phylogenetic_tree.pdf', bbox_inches='tight')
    Phylo.write(tree, f'{output_folder}/phylogenetic_tree.nwk', 'newick')
''',
},

'haplotype_network': {
    'title': 'Haplotype network',
    'description': 'Minimum spanning network of the selected ESVs: haplotypes are connected with the smallest number of mutations; node size = reads.',
    'imports': ['import shutil', 'import subprocess', 'from pathlib import Path', 'import numpy as np', 'import pandas as pd', 'import networkx as nx',
                'import plotly.graph_objects as go', 'from scipy.sparse.csgraph import minimum_spanning_tree', 'from Bio import SeqIO, Align'],
    'helpers': ['load_taxon_table', 'select_sequences', 'align_and_count_differences', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('selection_level', 'Taxonomic level used to select the ESVs, e.g. "Species"'),
        ('selected_taxa', 'Taxa whose ESVs are included'),
        ('label_level', 'Taxonomic level added to the labels (e.g. "Species") - or "None"'),
        ('id_length', 'Number of characters of the hash used in the labels'),
        ('alignment', '"MAFFT" (multiple alignment, requires MAFFT) or "Pairwise (Biopython)"'),
    ],
    'body': '''
    # 1) Load the Taxon Table and select the ESVs (sequences) of the selected taxa
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    labels, sequences = select_sequences(df_taxon_table, samples, selection_level, selected_taxa, label_level, id_length)
    df = df_taxon_table[df_taxon_table[selection_level].isin(selected_taxa)]
    reads = df[df[samples].sum(axis=1) != 0][samples].sum(axis=1).values

    # 2) Number of differences (mutations) between all pairs of sequences
    n_diff, p_dist, aligned = align_and_count_differences(sequences, alignment)

    # 3) Minimum spanning network: connect all haplotypes with as few mutations as possible
    #    (identical sequences have 0 differences -> a tiny value is used so that they are still connected)
    mst = minimum_spanning_tree(np.where(n_diff == 0, 1e-6, n_diff)).toarray()
    G = nx.Graph()
    G.add_nodes_from(range(len(labels)))
    for i, j in zip(*np.nonzero(mst)):
        G.add_edge(int(i), int(j), mutations=int(round(n_diff[i, j])), length=1 + np.log1p(n_diff[i, j]))

    # 4) Layout: line length grows with the number of mutations (log scale)
    pos = nx.kamada_kawai_layout(G, weight='length')

    # 5) Plot: lines with the number of mutations, nodes with size ~ reads
    fig = go.Figure()
    for i, j, data in G.edges(data=True):
        fig.add_trace(go.Scatter(x=[pos[i][0], pos[j][0]], y=[pos[i][1], pos[j][1]], mode='lines', line=dict(color='grey'), showlegend=False))
        fig.add_annotation(x=(pos[i][0] + pos[j][0]) / 2, y=(pos[i][1] + pos[j][1]) / 2, text=str(data['mutations']), showarrow=False)
    sizes = 10 + 40 * np.sqrt(reads / reads.max())
    fig.add_trace(go.Scatter(x=[pos[n][0] for n in G.nodes()], y=[pos[n][1] for n in G.nodes()], mode='markers+text', text=labels,
                             textposition='top center', marker=dict(size=sizes, line=dict(color='black', width=1)), showlegend=False))
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False, scaleanchor='x')
    fig.update_layout(template='simple_white', title=f'Haplotype network ({len(labels)} ESVs, numbers = mutations)')

    # 6) Save the plot and the lines (mutations)
    save_plotly(fig, f'{output_folder}/haplotype_network')
    edges = pd.DataFrame([[labels[i], labels[j], d['mutations']] for i, j, d in G.edges(data=True)], columns=['Haplotype 1', 'Haplotype 2', 'Mutations'])
    edges.to_excel(f'{output_folder}/haplotype_network_edges.xlsx', index=False)
''',
},

'richness_over_time': {
    'title': 'Richness over time',
    'description': 'Richness per sample (in the order of the samples) with a LOESS smoothing line, a bootstrapped confidence interval and Spearman correlations.',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go', 'import statsmodels.api as sm', 'from scipy import stats'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'merge_samples_by_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level that is counted, e.g. "Species"'),
        ('sample_level', '"Samples" or a metadata category (e.g. "Year"): the reads of all samples of a group are summed'),
        ('confidence_interval', 'Confidence interval (%) of the LOESS line'),
        ('bootstraps', 'Number of bootstrap repetitions for the confidence interval'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Reads per taxon and sample (optionally merged per metadata group)
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()
    if sample_level != 'Samples':
        samples = samples_with_metadata(df_metadata_table, sample_level, samples)
        reads = merge_samples_by_metadata(reads, df_metadata_table, sample_level, samples)
        samples = list(reads.columns)

    # 3) Richness = number of taxa with reads; x = position of the sample (0, 1, 2 ...)
    richness = (reads > 0).sum().values
    x = np.arange(len(samples))

    # 4) LOESS: smoothed line through the points (frac = share of the points used for each local fit)
    loess = sm.nonparametric.lowess(endog=richness, exog=x, frac=0.3)

    # 5) Bootstrap: repeat the LOESS with randomly resampled points to get a confidence interval
    fits = []
    for repetition in range(bootstraps):
        idx = np.random.choice(x, size=len(x), replace=True)
        fit = sm.nonparametric.lowess(endog=richness[idx], exog=x[idx], frac=0.3)
        fits.append(np.interp(x, fit[:, 0], fit[:, 1]))
    lower = np.percentile(fits, (100 - confidence_interval) / 2, axis=0)
    upper = np.percentile(fits, 100 - (100 - confidence_interval) / 2, axis=0)

    # 6) Spearman correlation: does the richness increase or decrease along the samples?
    rho, p = stats.spearmanr(x, richness)
    print(f'Spearman (original data): rho={rho:.3f}, p={p:.2e}')

    # 7) Plot
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=samples + samples[::-1], y=np.concatenate([upper, lower[::-1]]), fill='toself', fillcolor='rgba(0,100,80,0.2)',
                             line=dict(color='rgba(0,0,0,0)'), name=f'{confidence_interval}% confidence interval'))
    fig.add_trace(go.Scatter(x=samples, y=richness, mode='markers', name='Richness'))
    fig.add_trace(go.Scatter(x=samples, y=loess[:, 1], mode='lines', name='LOESS'))
    fig.update_yaxes(title=f'{taxon_level} richness')
    fig.update_layout(template='simple_white', title=f'{taxon_level} richness (Spearman rho={rho:.3f}, p={p:.2e})')

    # 8) Save
    save_plotly(fig, f'{output_folder}/richness_over_time_{taxon_level}')
    pd.DataFrame({'Samples (in order)': samples, 'Richness': richness, 'Richness (LOESS)': loess[:, 1]}).to_excel(f'{output_folder}/richness_over_time_{taxon_level}.xlsx', index=False)
''',
},

'timeline': {
    'title': 'Timeline (richness or selected taxa per time point)',
    'description': 'Richness (one line per group) or the reads of selected taxa (one line per taxon) per time point. TTT can also create an animated video of this plot (not part of this script).',
    'imports': ['import numpy as np', 'import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('time_column', 'Metadata column with the time points (x-axis), e.g. "Month"'),
        ('time_order', '"Metadata Table order", "Alphabetical / numerical" or "Months (Jan-Dec)"'),
        ('mode', '"Richness" or "Selected taxa"'),
        ('calculation', '"Pooled samples" (all samples of a time point together) or "Mean per sample"'),
        ('taxon_level', 'Richness: taxonomic level that is counted / Selected taxa: level of the selected taxa'),
        ('line_column', 'Richness only: metadata column for one line per group (e.g. "Site") - or "None"'),
        ('selected_taxa', 'Selected taxa only: one line per taxon'),
        ('measure', 'Selected taxa only: "Rel. Reads (%)", "Reads" or the number of ESVs'),
    ],
    'body': '''
    # 1) Load the Taxon Table (samples without a time point or group are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, time_column, samples)
    if mode == 'Richness':
        samples = samples_with_metadata(df_metadata_table, line_column, samples)
    meta = df_metadata_table.set_index('Samples').loc[samples].copy()

    # 2) Time points and their order
    months = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
    if time_order == 'Months (Jan-Dec)':
        # Month numbers (1-12), names or abbreviations -> full month names
        def month_name(value):
            number = pd.to_numeric(value, errors='coerce')
            if pd.notna(number):
                return months[int(number) - 1]
            return [m for m in months if m.lower().startswith(str(value).strip().lower()[:3])][0]
        meta['Time'] = meta[time_column].map(month_name)
        time_points = [m for m in months if m in meta['Time'].values]
    elif time_order == 'Alphabetical / numerical':
        meta['Time'] = meta[time_column]
        time_points = sorted(meta['Time'].unique(), key=lambda i: (pd.to_numeric(i, errors='coerce'), str(i)))
    else:
        meta['Time'] = meta[time_column]
        time_points = list(meta['Time'].unique())

    # 3) Lines: one per group (richness) or one per selected taxon
    if mode == 'Richness':
        meta['Line'] = meta[line_column] if line_column != 'None' else f'{taxon_level} richness'
        lines = list(meta['Line'].unique())
    else:
        lines = selected_taxa
    df_taxa = df_taxon_table[df_taxon_table[taxon_level] != '']

    # 4) One value per time point and line
    results = pd.DataFrame(index=time_points, columns=lines, dtype=float)
    for time_point in time_points:
        for line in lines:
            if mode == 'Richness':
                line_samples = meta[(meta['Time'] == time_point) & (meta['Line'] == line)].index.tolist()
            else:
                line_samples = meta[meta['Time'] == time_point].index.tolist()
            if line_samples == []:
                continue
            # Pooled: all samples together; mean: each sample separately, then the mean
            sample_groups = [line_samples] if calculation == 'Pooled samples' else [[s] for s in line_samples]
            values = []
            for group in sample_groups:
                if mode == 'Richness':
                    # Number of taxa with reads
                    values.append(df_taxa.loc[df_taxa[group].sum(axis=1) != 0, taxon_level].nunique())
                else:
                    taxon_df = df_taxon_table[df_taxon_table[taxon_level] == line]
                    taxon_reads = taxon_df[group].sum().sum()
                    if measure.startswith('Rel. Reads'):
                        total = df_taxon_table[group].sum().sum()
                        values.append(taxon_reads / total * 100 if total != 0 else 0)
                    elif measure == 'Reads':
                        values.append(taxon_reads)
                    else:
                        values.append((taxon_df[group].sum(axis=1) != 0).sum())
            results.loc[time_point, line] = np.mean(values)
    print(results)

    # 5) Plot: one line per group or taxon
    fig = go.Figure()
    for line in lines:
        fig.add_trace(go.Scatter(x=[str(i) for i in results.index], y=results[line], mode='lines+markers', name=str(line)))
    fig.update_xaxes(title=time_column)
    fig.update_yaxes(title=f'{taxon_level} richness' if mode == 'Richness' else measure, rangemode='tozero')
    fig.update_layout(template='simple_white', title=f'Timeline ({time_column})')

    # 6) Save
    save_plotly(fig, f'{output_folder}/timeline_{time_column}')
    results.to_excel(f'{output_folder}/timeline_{time_column}.xlsx')
''',
},

'sample_map': {
    'title': 'Map of the sampling sites',
    'description': 'Sampling sites (columns "Latitude" and "Longitude" of the Metadata Table) on a map, with a buffer of X km around each site.',
    'imports': ['import pandas as pd', 'import geopandas as gpd', 'import plotly.graph_objects as go', 'from shapely.geometry import Polygon'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('radius_km', 'Radius of the buffer around each site (km)'),
        ('color_level', '"Samples" or a metadata category for the colors of the sites'),
        ('map_style', 'Map style, e.g. "open-street-map", "carto-positron"'),
        ('zoom', 'Zoom level of the map'),
    ],
    'body': '''
    # 1) Load the Taxon Table: GPS coordinates of the samples (samples without coordinates are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    samples = samples_with_metadata(df_metadata_table, color_level, samples)
    sites = df_metadata_table.set_index('Samples').loc[samples].copy()
    sites['lat'] = pd.to_numeric(sites['Latitude'], errors='coerce')
    sites['lon'] = pd.to_numeric(sites['Longitude'], errors='coerce')
    sites = sites.dropna(subset=['lat', 'lon'])

    # 2) Buffers: projected to meters (EPSG:3035, Europe), buffered, back to GPS coordinates (EPSG:4326)
    gdf = gpd.GeoDataFrame(sites, geometry=gpd.points_from_xy(sites['lon'], sites['lat']), crs='EPSG:4326')
    buffers = gdf.to_crs('EPSG:3035').buffer(radius_km * 1000).to_crs('EPSG:4326')
    # Overlapping buffers are merged
    merged = buffers.union_all().simplify(0.001)
    polygons = [merged] if isinstance(merged, Polygon) else list(merged.geoms)

    # 3) Map: buffers (grey areas) and sites (points, one color per group)
    fig = go.Figure()
    for polygon in polygons:
        lon, lat = polygon.exterior.coords.xy
        fig.add_trace(go.Scattermap(lat=list(lat), lon=list(lon), mode='lines', fill='toself', fillcolor='rgba(0,0,0,0.1)', showlegend=False))
    groups = sites[color_level].astype(str) if color_level != 'Samples' else pd.Series('Samples', index=sites.index)
    for group in groups.unique():
        sub = sites[groups == group]
        fig.add_trace(go.Scattermap(lat=sub['lat'], lon=sub['lon'], text=sub.index, mode='markers+text', textposition='top center', name=group))
    fig.update_layout(map=dict(style=map_style, zoom=zoom, center=dict(lat=sites['lat'].mean(), lon=sites['lon'].mean())),
                      title=f'Sampling sites ({radius_km} km)')

    # 4) Save
    save_plotly(fig, f'{output_folder}/sample_map')
''',
},

'distribution_map': {
    'title': 'Taxon distribution map',
    'description': 'Map of the samples: in which samples was a taxon found, and how many reads (%) or ESVs did it have?',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go'],
    'helpers': ['load_taxon_table', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('taxon_level', 'Taxonomic level, e.g. "Species"'),
        ('taxon', 'Taxon that is shown'),
        ('measure', '"Rel. Reads" (% of the reads of each sample) or the number of ESVs'),
        ('map_style', 'Map style, e.g. "open-street-map", "carto-positron"'),
        ('zoom', 'Zoom level of the map'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Value of the taxon in each sample
    taxon_df = df_taxon_table[df_taxon_table[taxon_level] == taxon]
    if measure == 'Rel. Reads':
        # Share of the reads of the taxon in all reads of the sample (%)
        values = taxon_df[samples].sum() / df_taxon_table[samples].sum() * 100
    else:
        # Number of ESVs of the taxon with reads
        values = (taxon_df[samples] != 0).sum()

    # 3) GPS coordinates of the samples (samples without coordinates are not shown)
    sites = df_metadata_table.set_index('Samples').loc[samples].copy()
    sites['lat'] = pd.to_numeric(sites['Latitude'], errors='coerce')
    sites['lon'] = pd.to_numeric(sites['Longitude'], errors='coerce')
    sites['value'] = values.fillna(0)
    sites = sites.dropna(subset=['lat', 'lon'])
    print(sites[['lat', 'lon', 'value']])

    # 4) Map: white = not detected, colored = detected (color = value)
    fig = go.Figure()
    absent = sites[sites['value'] == 0]
    present = sites[sites['value'] > 0]
    fig.add_trace(go.Scattermap(lat=absent['lat'], lon=absent['lon'], text=absent.index, mode='markers', marker=dict(size=15, color='white', opacity=0.5), name='Not detected'))
    fig.add_trace(go.Scattermap(lat=present['lat'], lon=present['lon'], text=present.index, mode='markers',
                                marker=dict(size=15, color=present['value'], colorscale='Viridis', colorbar=dict(title=measure)), name='Detected'))
    fig.update_layout(map=dict(style=map_style, zoom=zoom, center=dict(lat=sites['lat'].mean(), lon=sites['lon'].mean())), title=f'{taxon} ({measure})')

    # 5) Save
    save_plotly(fig, f'{output_folder}/distribution_map_{taxon}')
    sites[['lat', 'lon', 'value']].to_excel(f'{output_folder}/distribution_map_{taxon}.xlsx')
''',
},

'metadata_comparison': {
    'title': 'Metadata comparison',
    'description': 'Compare two (or three) columns of the Metadata Table, e.g. temperature per site, with Spearman correlations between numeric columns.',
    'imports': ['import pandas as pd', 'import plotly.graph_objects as go', 'from scipy import stats'],
    'helpers': ['load_taxon_table', 'samples_with_metadata', 'save_plotly'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('x_column', 'Metadata column on the x-axis'),
        ('y_column', 'Metadata column on the y-axis'),
        ('z_column', 'Metadata column on the z-axis (3D scatter plot) - or "None"'),
        ('display_mode', '"Box", "Violin", "Scatter" or "Bar" (mean ± standard deviation); not used for 3D'),
    ],
    'body': '''
    # 1) Load the Metadata Table (samples without values in the selected columns are removed)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    columns = [c for c in [x_column, y_column, z_column] if c != 'None']
    for column in columns:
        samples = samples_with_metadata(df_metadata_table, column, samples)
    df = df_metadata_table.set_index('Samples').loc[samples, list(dict.fromkeys(columns))]

    # 2) Columns with only numbers are used as numbers, all others as text (groups)
    for column in df.columns:
        numbers = pd.to_numeric(df[column], errors='coerce')
        df[column] = numbers if numbers.notna().all() else df[column].astype(str)

    # 3) Spearman correlation between all pairs of numeric columns
    for a, b in [(x_column, y_column), (x_column, z_column), (y_column, z_column)]:
        if 'None' not in [a, b] and pd.api.types.is_numeric_dtype(df[a]) and pd.api.types.is_numeric_dtype(df[b]):
            rho, p = stats.spearmanr(df[a], df[b])
            print(f'{a} vs. {b}: rho={rho:.3f}, p={p:.2e}')

    # 4) Plot
    fig = go.Figure()
    if z_column != 'None':
        fig.add_trace(go.Scatter3d(x=df[x_column], y=df[y_column], z=df[z_column], mode='markers', text=df.index))
    elif display_mode == 'Box':
        fig.add_trace(go.Box(x=df[x_column].astype(str), y=df[y_column], boxpoints='all', text=df.index))
    elif display_mode == 'Violin':
        fig.add_trace(go.Violin(x=df[x_column].astype(str), y=df[y_column], points='all', box_visible=True, text=df.index))
    elif display_mode == 'Bar':
        means = df.groupby(x_column)[y_column].agg(['mean', 'std'])
        fig.add_trace(go.Bar(x=means.index.astype(str), y=means['mean'], error_y=dict(type='data', array=means['std'].fillna(0))))
    else:
        fig.add_trace(go.Scatter(x=df[x_column], y=df[y_column], mode='markers', text=df.index))
    fig.update_xaxes(title=x_column)
    fig.update_yaxes(title=y_column)
    fig.update_layout(template='simple_white', title=f'{y_column} vs. {x_column}')

    # 5) Save
    save_plotly(fig, f'{output_folder}/metadata_{"_".join(columns)}')
''',
},

'table_comparison': {
    'title': 'Table comparison',
    'description': 'Compare the active Taxon Table with 1-2 other Taxon Tables (e.g. different markers or filter settings): basic information and shared taxa (Venn diagram).',
    'imports': ['import pandas as pd', 'import matplotlib.pyplot as plt', 'from matplotlib_venn import venn2, venn3'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('other_table_files', 'Paths to the other Taxon Tables (1 or 2)'),
        ('taxon_level', 'Taxonomic level that is compared, e.g. "Species"'),
    ],
    'body': '''
    # 1) Load all tables and collect basic information (only ESVs with reads)
    summaries, taxa = {}, {}
    for file in [taxon_table_file] + list(other_table_files):
        df_taxon_table, df_metadata_table, samples = load_taxon_table(file)
        name = file.split('/')[-1].rsplit('.', 1)[0]
        # All sample columns of the table (after the column "Seq")
        all_samples = df_taxon_table.columns.tolist()[df_taxon_table.columns.tolist().index('Seq') + 1:]
        reads = df_taxon_table[all_samples].sum(axis=1)
        df = df_taxon_table[reads > 0]
        summaries[name] = {'Samples': len(all_samples), 'ESVs': len(df), 'Reads': int(reads.sum()),
                           taxon_level: len([t for t in df[taxon_level].unique() if t != ''])}
        # Taxa of this table
        taxa[name] = set([t for t in df[taxon_level].unique() if t != ''])
    df_summary = pd.DataFrame(summaries)
    print(df_summary)

    # 2) Venn diagram of the taxa (2 or 3 tables)
    plt.figure()
    names = list(taxa.keys())
    if len(names) == 2:
        venn2(list(taxa.values()), set_labels=names)
    else:
        venn3(list(taxa.values()), set_labels=names)
    plt.title(f'{taxon_level} overlap')
    plt.savefig(f'{output_folder}/table_comparison_{taxon_level}.pdf', bbox_inches='tight')

    # 3) Table: which taxon is in which table
    all_taxa = sorted(set().union(*taxa.values()), key=str)
    df_taxa = pd.DataFrame({taxon_level: all_taxa})
    for name in names:
        df_taxa[name] = ['Yes' if t in taxa[name] else 'No' for t in all_taxa]
    with pd.ExcelWriter(f'{output_folder}/table_comparison_{taxon_level}.xlsx') as writer:
        df_summary.to_excel(writer, sheet_name='Basic information')
        df_taxa.to_excel(writer, sheet_name='Taxa', index=False)
''',
},

'replicate_merging': {
    'title': 'Replicate merging',
    'description': 'Merges PCR/extraction replicates (e.g. Sample1_A, Sample1_B) into one sample. Reads of an ESV are only kept if the ESV is present in at least X replicates.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('suffixes', 'Replicate suffixes: the sample names end with _<suffix> (e.g. Sample1_A, Sample1_B)'),
        ('min_replicates', 'An ESV must be present in at least this number of replicates (otherwise its reads are set to 0)'),
        ('missing_replicates', '"Keep" or "Remove" samples with missing replicates'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Sample names without the replicate suffix (Sample1_A -> Sample1) and the expected replicates of each sample
    clean_samples = sorted(set([s.rsplit('_', 1)[0] for s in samples]))
    expected = {s: [f'{s}_{suffix}' for suffix in suffixes] for s in clean_samples}

    # 3) Samples with missing replicates: optionally remove them
    incomplete = [s for s, reps in expected.items() if not all(r in df_taxon_table.columns for r in reps)]
    print(f'{len(incomplete)} sample(s) with missing replicates')
    if missing_replicates == 'Remove':
        df_taxon_table = df_taxon_table.drop(columns=[r for s in incomplete for r in expected[s] if r in df_taxon_table.columns])

    # 4) Merge the replicates of each sample
    merged = {}
    for sample, replicates in expected.items():
        if sample in incomplete and missing_replicates != 'Remove':
            continue
        replicates = [r for r in replicates if r in df_taxon_table.columns]
        if replicates == []:
            continue
        # Number of replicates in which each ESV has reads
        n_present = (df_taxon_table[replicates] != 0).sum(axis=1)
        # Sum of the reads, but 0 if the ESV is found in too few replicates
        merged[sample] = df_taxon_table[replicates].sum(axis=1).where(n_present >= min_replicates, 0)
        df_taxon_table = df_taxon_table.drop(columns=replicates)
    df_taxon_table = pd.concat([df_taxon_table, pd.DataFrame(merged)], axis=1)

    # 5) Metadata Table: one row per merged sample (the metadata of the first replicate is kept)
    replicate_to_sample = {r: s for s, reps in expected.items() if s in merged for r in reps}
    df_metadata_table['Samples'] = [replicate_to_sample.get(s, s) for s in df_metadata_table['Samples']]
    df_metadata_table = df_metadata_table.drop_duplicates(subset='Samples', keep='first')
    final_samples = df_taxon_table.columns.tolist()[df_taxon_table.columns.tolist().index('Seq') + 1:]
    df_metadata_table = df_metadata_table.set_index('Samples').reindex(final_samples).fillna('').reset_index()

    # 6) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'nc_subtraction': {
    'title': 'Negative control subtraction',
    'description': 'Removes contamination: the reads of the negative controls are subtracted from all field samples (sum, maximum or mean), or ESVs found in a negative control are removed completely.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('negative_controls', 'Names of the negative control samples'),
        ('handling', '"Subtract Sum", "Subtract Max", "Subtract Mean" or "Remove ..." (remove all ESVs found in a negative control)'),
    ],
    'body': '''
    # 1) Load the Taxon Table; field samples = all samples that are not negative controls
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    field_samples = [s for s in samples if s not in negative_controls]

    # 2) Reads that are subtracted from each ESV (sum, maximum or mean of the negative controls)
    if handling == 'Subtract Sum':
        subtract = df_taxon_table[negative_controls].sum(axis=1)
    elif handling == 'Subtract Max':
        subtract = df_taxon_table[negative_controls].max(axis=1)
    elif handling == 'Subtract Mean':
        subtract = df_taxon_table[negative_controls].mean(axis=1)
    else:
        # Remove all ESVs with reads in any negative control
        df_taxon_table = df_taxon_table[df_taxon_table[negative_controls].sum(axis=1) == 0]
        subtract = None

    # 3) Subtract the reads from every field sample (negative values become 0)
    if subtract is not None:
        df_taxon_table[field_samples] = df_taxon_table[field_samples].sub(subtract, axis=0).clip(lower=0)

    # 4) Remove the negative controls from both tables
    df_taxon_table = df_taxon_table.drop(columns=negative_controls)
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(field_samples)]

    # 5) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'read_filter': {
    'title': 'Read filter',
    'description': 'Removes reads below a threshold: absolute reads per sample, relative reads (%) per sample, or ESVs with less than X% of all reads.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('filter_type', '"Absolute Reads" or "Relative Reads"'),
        ('filter_mode', 'Relative reads only: "Per Sample (column)" or per ESV (row)'),
        ('threshold', 'Threshold: number of reads, or % for relative reads'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    df = df_taxon_table.copy()

    if filter_type == 'Absolute Reads':
        # 2a) Read counts below the threshold are set to 0 (separately for each sample)
        df[samples] = df[samples].where(df[samples] >= threshold, 0)
    elif 'column' in filter_mode:
        # 2b) Relative reads per sample (%): ESVs with less than X% of the reads of a sample are set to 0 in this sample
        relative = df[samples].div(df[samples].sum(axis=0), axis=1) * 100
        df[samples] = df[samples].where(relative >= threshold, 0)
    else:
        # 2c) Relative reads per ESV (%): ESVs with less than X% of all reads of the table are removed
        relative = df[samples].sum(axis=1) / df[samples].sum().sum() * 100
        df = df[relative >= threshold]

    # 3) Save the new Taxon Table (ESVs without reads are removed)
    save_taxon_table(df, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'normalisation': {
    'title': 'Normalisation (rarefaction)',
    'description': 'All samples are sub-sampled to the same number of reads (random draws without replacement), so that samples with different sequencing depth become comparable.',
    'imports': ['import numpy as np', 'import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('sub_sample_size', 'Number of reads per sample after the normalisation'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # Random number generator (the result differs slightly between runs)
    rng = np.random.default_rng()
    for sample in samples:
        reads = df_taxon_table[sample].to_numpy().astype(np.int64)
        # 2) Samples with fewer reads than the sub-sample size are kept unchanged
        if reads.sum() < sub_sample_size:
            print(f'{sample}: only {reads.sum()} reads - kept unchanged')
            continue
        # 3) Draw sub_sample_size reads without replacement
        #    (like putting all reads into a bag and drawing them one by one)
        df_taxon_table[sample] = rng.multivariate_hypergeometric(reads, sub_sample_size)

    # 4) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'taxonomic_filter': {
    'title': 'Taxonomic filter',
    'description': 'Keeps or removes selected taxa, optionally with a minimum similarity and maximum e-value of the taxonomic assignment.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('taxon_level', 'Taxonomic level of the selected taxa, e.g. "Class"'),
        ('selected_taxa', 'Selected taxa'),
        ('action', '"Keep" (and remove all other taxa) or "Remove"'),
        ('min_similarity', 'Minimum similarity (%) of the assignment - or None (no threshold)'),
        ('max_evalue', 'Maximum e-value of the assignment - or None (no threshold)'),
        ('evalue_column', 'Column with the e-values - or None'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Keep or remove the ESVs of the selected taxa
    if action == 'Keep':
        df = df_taxon_table[df_taxon_table[taxon_level].isin(selected_taxa)]
    else:
        df = df_taxon_table[~df_taxon_table[taxon_level].isin(selected_taxa)]

    # 3) Optional: remove assignments with a low similarity or a high e-value
    if min_similarity is not None:
        df = df[pd.to_numeric(df['Similarity'], errors='coerce') >= min_similarity]
    if max_evalue is not None and evalue_column is not None:
        df = df[pd.to_numeric(df[evalue_column], errors='coerce') <= max_evalue]
    print(f'{len(df_taxon_table)} -> {len(df)} ESVs')

    # 4) Save the new Taxon Table
    save_taxon_table(df, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'sample_filter': {
    'title': 'Sample filter',
    'description': 'Keeps or removes selected samples.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('selected_samples', 'Selected samples'),
        ('action', '"Keep" (and remove all other samples) or "Remove"'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Samples that stay in the table
    if action == 'Keep':
        keep = list(selected_samples)
    else:
        keep = [s for s in samples if s not in selected_samples]

    # 3) Columns of the Taxon Table: everything up to "Seq" (taxonomy, traits, sequence) + the remaining samples
    info_columns = df_taxon_table.columns.tolist()[:df_taxon_table.columns.tolist().index('Seq') + 1]
    df_taxon_table = df_taxon_table[info_columns + keep]
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(keep)]

    # 4) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'empty_sample_removal': {
    'title': 'Remove samples with low sequencing depth',
    'description': 'Removes all samples with X reads or less.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('min_reads', 'Samples with this number of reads or less are removed'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Total reads per sample
    reads = df_taxon_table[samples].sum()
    remove = reads[reads <= min_reads].index.tolist()
    print(f'Removed samples: {remove}')

    # 3) Remove these samples from both tables
    df_taxon_table = df_taxon_table.drop(columns=remove)
    df_metadata_table = df_metadata_table[~df_metadata_table['Samples'].isin(remove)]

    # 4) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'trait_filter': {
    'title': 'Trait filter',
    'description': 'Keeps or removes ESVs based on a trait column (e.g. "ORF found" = No, or a minimum value of a numeric trait).',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('trait', 'Trait column'),
        ('trait_type', '"string" (text values) or "numeric"'),
        ('trait_values', 'Text trait: list of selected values / numeric trait: minimum value'),
        ('action', '"Keep" or "Remove" the ESVs with the selected values (numeric: values >= minimum)'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) ESVs that match the selection
    if trait_type == 'string':
        selected = df_taxon_table[trait].astype(str).isin(trait_values)
    else:
        selected = pd.to_numeric(df_taxon_table[trait], errors='coerce') >= trait_values

    # 3) Keep or remove them
    df = df_taxon_table[selected] if action == 'Keep' else df_taxon_table[~selected]
    print(f'{len(df_taxon_table)} -> {len(df)} ESVs')

    # 4) Save the new Taxon Table
    save_taxon_table(df, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'merge_tables': {
    'title': 'Combine Taxon Tables',
    'description': 'Combines two Taxon Tables with different samples (e.g. two sequencing runs). ESVs found in both tables get the taxonomy with the higher similarity.',
    'imports': ['import numpy as np', 'import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('second_table_file', 'Path to the second Taxon Table'),
    ],
    'body': '''
    # 1) Load both tables (sample names must be different)
    df1, meta1, samples1 = load_taxon_table(taxon_table_file)
    df2, meta2, samples2 = load_taxon_table(second_table_file)

    # 2) Columns: taxonomy (Hash ... Species, Similarity), traits that are in both tables, sequence
    species_position = df1.columns.get_loc('Species')
    taxonomy_columns = list(df1.columns[:species_position + 2])
    traits1 = list(df1.columns[species_position + 2:df1.columns.get_loc('Seq')])
    traits2 = list(df2.columns[df2.columns.get_loc('Species') + 2:df2.columns.get_loc('Seq')])
    info_columns = taxonomy_columns + [t for t in traits1 if t in traits2] + ['Seq']

    # 3) All ESVs of both tables (one row per hash)
    hashes1, hashes2 = set(df1['Hash']), set(df2['Hash'])
    all_hashes = sorted(hashes1 | hashes2)
    print(f'Shared ESVs: {len(hashes1 & hashes2)}, only table 1: {len(hashes1 - hashes2)}, only table 2: {len(hashes2 - hashes1)}')
    info1 = df1[info_columns].set_index('Hash').reindex(all_hashes)
    info2 = df2[info_columns].set_index('Hash').reindex(all_hashes)

    # 4) Taxonomy: table 2 is used for ESVs only in table 2, or found in both tables with a higher similarity in table 2
    in_1 = info1.index.isin(list(hashes1))
    in_2 = info2.index.isin(list(hashes2))
    similarity1 = pd.to_numeric(info1['Similarity'], errors='coerce').fillna(0)
    similarity2 = pd.to_numeric(info2['Similarity'], errors='coerce').fillna(0)
    use_table2 = (~in_1) | (in_1 & in_2 & (similarity2 > similarity1))
    info = info1.copy()
    info.loc[use_table2] = info2.loc[use_table2]
    # Origin of each ESV
    info.insert(info.columns.get_loc('Seq'), 'ESV merge', np.where(in_1 & in_2, 'Shared', np.where(in_1, 'Original', 'Added')))

    # 5) Reads of both tables (ESVs missing in one table have 0 reads there)
    reads1 = df1.set_index('Hash')[samples1].reindex(all_hashes).fillna(0)
    reads2 = df2.set_index('Hash')[samples2].reindex(all_hashes).fillna(0)
    df_merged = pd.concat([info, reads1, reads2], axis=1).reset_index().rename(columns={'index': 'Hash'})

    # 6) Metadata Table: the metadata columns that are in both tables
    shared_metadata = [c for c in meta1.columns if c in meta2.columns]
    meta = pd.concat([meta1[shared_metadata], meta2[shared_metadata]], ignore_index=True)
    meta['ESV merge'] = ['Original'] * len(meta1) + ['Added'] * len(meta2)

    # 7) Save the new Taxon Table
    save_taxon_table(df_merged, meta, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'simplify_table': {
    'title': 'Simplify Taxon Table',
    'description': 'Merges all ESVs with identical taxonomy into one row (the reads are summed, the ESV with the most reads is kept as representative).',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'simple_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Merge ESVs with identical taxonomy (see the function simple_taxon_table)
    df_simple = simple_taxon_table(df_taxon_table)
    print(f'{len(df_taxon_table)} ESVs -> {len(df_simple)} taxa')

    # 3) Save the new Taxon Table
    save_taxon_table(df_simple, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'add_traits': {
    'title': 'Add traits from a file',
    'description': 'Adds trait columns (e.g. feeding type, Red List category) from an Excel file. The first column of the file is a taxonomic level (e.g. "Species").',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table (TTT updates the original table)'),
        ('trait_file', 'Excel file with the traits (first column = taxon, other columns = traits)'),
    ],
    'body': '''
    # 1) Load the Taxon Table and the trait file
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    df_traits = pd.read_excel(trait_file).fillna('')
    taxon_level = df_traits.columns[0]
    trait_columns = df_traits.columns.tolist()[1:]

    # 2) Only one row per taxon (otherwise ESVs would be duplicated); existing traits with the same name are replaced
    df_traits = df_traits.drop_duplicates(subset=taxon_level, keep='first')
    df_taxon_table = df_taxon_table.drop(columns=[c for c in trait_columns if c in df_taxon_table.columns])

    # 3) Add the traits to each ESV (by the taxon name)
    df = df_taxon_table.merge(df_traits, how='left', on=taxon_level)
    df[trait_columns] = df[trait_columns].fillna('')

    # 4) The traits are placed before the column "Seq"
    columns = df.columns.tolist()
    seq_position = columns.index('Seq')
    df = df[[c for c in columns[:seq_position] if c not in trait_columns] + trait_columns + ['Seq'] + [c for c in columns[seq_position + 1:] if c not in trait_columns]]

    # 5) Save the new Taxon Table
    save_taxon_table(df, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'sort_samples': {
    'title': 'Sort samples',
    'description': 'Sorts the sample columns of the Taxon Table in the order of the Metadata Table.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table (TTT updates the original table)'),
    ],
    'body': '''
    # 1) Load the Taxon Table (the samples are already in the order of the Metadata Table)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) New column order: everything up to "Seq", then the samples in the order of the Metadata Table
    info_columns = df_taxon_table.columns.tolist()[:df_taxon_table.columns.tolist().index('Seq') + 1]
    df_taxon_table = df_taxon_table[info_columns + samples]

    # 3) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'rename_samples': {
    'title': 'Rename samples',
    'description': 'Renames the samples with the values of a metadata column (the old names are kept in the column "Old Sample Names").',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table (TTT updates the original table)'),
        ('name_column', 'Metadata column with the new sample names (must be unique and not empty)'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Old name -> new name
    new_names = dict(zip(df_metadata_table['Samples'], df_metadata_table[name_column].astype(str)))

    # 3) Rename the sample columns and the Metadata Table
    df_taxon_table = df_taxon_table.rename(columns=new_names)
    df_metadata_table['Old Sample Names'] = df_metadata_table['Samples']
    df_metadata_table['Samples'] = df_metadata_table['Samples'].map(new_names)

    # 4) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'export_fasta': {
    'title': 'Export FASTA',
    'description': 'Saves all ESV sequences as a FASTA file (header = hash).',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the FASTA file'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Write one entry per ESV: ">hash" in the first line, the sequence in the second line
    with open(f'{output_folder}/hashes.fasta', 'w') as f:
        for hash_id, sequence in zip(df_taxon_table['Hash'], df_taxon_table['Seq']):
            f.write(f'>{hash_id}\\n{sequence}\\n')
    print(f'{len(df_taxon_table)} sequences saved')
''',
},

'orf_check': {
    'title': 'ORF check',
    'description': 'Counts the open reading frames (forward reading frames without a stop codon) of each sequence of a protein-coding marker (e.g. COI). Adds the columns "ORFs" and "ORF found".',
    'imports': ['import pandas as pd', 'from Bio.Data import CodonTable'],
    'helpers': ['load_taxon_table', 'count_open_reading_frames', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table (TTT updates the original table)'),
        ('genetic_code', 'NCBI genetic code number (e.g. 5 = invertebrate mitochondrial, 2 = vertebrate mitochondrial)'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    # 2) Number of reading frames without a stop codon (0-3) for each sequence
    n_orfs = [count_open_reading_frames(str(seq), genetic_code) for seq in df_taxon_table['Seq']]
    print(pd.Series(n_orfs).value_counts().sort_index())

    # 3) Two new columns before "Seq" (old results are replaced)
    df_taxon_table = df_taxon_table.drop(columns=['ORFs', 'ORF found'], errors='ignore')
    seq_position = df_taxon_table.columns.get_loc('Seq')
    df_taxon_table.insert(seq_position, 'ORFs', n_orfs)
    df_taxon_table.insert(seq_position + 1, 'ORF found', ['Yes' if n > 0 else 'No' for n in n_orfs])

    # 4) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'numt_filter': {
    'title': 'NUMT filter',
    'description': 'Removes putative NUMTs (nuclear copies of mitochondrial DNA) and other artefacts from protein-coding markers (e.g. COI), with the criteria of metaMATE (Andujar et al. 2021): stop codons, length (frameshift) and abundance.',
    'imports': ['import pandas as pd', 'from Bio.Data import CodonTable'],
    'helpers': ['load_taxon_table', 'count_open_reading_frames', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('genetic_code', 'NCBI genetic code number (e.g. 5 = invertebrate mitochondrial)'),
        ('use_stop_codons', 'Remove sequences without a reading frame free of stop codons'),
        ('use_length', 'Remove sequences whose length differs from the expected length by a number that is not a multiple of 3 (frameshift)'),
        ('expected_length', 'Expected length (bp)'),
        ('use_abundance', 'Remove sequences that are much rarer than the most abundant ESV of the same taxon'),
        ('abundance_level', 'Taxonomic level for the abundance criterion, e.g. "Species"'),
        ('abundance_threshold', 'Minimum abundance (% of the most abundant ESV of the same taxon)'),
        ('use_reference', 'Never remove sequences with a (near) perfect reference match'),
        ('reference_similarity', 'Similarity (%) of a (near) perfect reference match'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    sequences = [str(seq).upper().replace(' ', '') for seq in df_taxon_table['Seq']]
    reads = df_taxon_table[samples].sum(axis=1)

    # 2) Collect the reasons for each ESV (an ESV with at least one reason is removed)
    reasons = [[] for seq in sequences]
    for i, seq in enumerate(sequences):
        # Stop codons in all three reading frames
        if use_stop_codons and count_open_reading_frames(seq, genetic_code) == 0:
            reasons[i].append('stop codon')
        # Length: an indel that is not a multiple of 3 shifts the reading frame
        if use_length and (len(seq) - expected_length) % 3 != 0:
            reasons[i].append(f'length {len(seq)} bp (frameshift)')

    # 3) Abundance: reads of the ESV compared to the most abundant ESV of the same taxon (%)
    if use_abundance:
        relative = reads / reads.groupby(df_taxon_table[abundance_level]).transform('max') * 100
        for i, (taxon, value) in enumerate(zip(df_taxon_table[abundance_level], relative)):
            if taxon != '' and value < abundance_threshold:
                reasons[i].append(f'{value:.2f}% of the most abundant ESV of {taxon}')

    # 4) ESVs with a (near) perfect reference match are kept
    if use_reference:
        similarity = pd.to_numeric(df_taxon_table['Similarity'], errors='coerce').fillna(0).values
        reasons = [[] if s >= reference_similarity else r for s, r in zip(similarity, reasons)]

    # 5) Remove the putative NUMTs and save the list of removed ESVs
    remove = [len(r) > 0 for r in reasons]
    df_removed = df_taxon_table[remove][['Hash', 'Seq']].copy()
    df_removed['NUMT filter'] = ['; '.join(r) for r in reasons if len(r) > 0]
    df_removed['Reads'] = reads[remove].values
    print(f'Removed {len(df_removed)} putative NUMTs ({df_removed["Reads"].sum() / reads.sum() * 100:.2f}% of the reads)')
    df_removed.to_excel(f'{output_folder}/removed_NUMTs.xlsx', index=False)

    # 6) Save the new Taxon Table
    df_filtered = df_taxon_table[[not r for r in remove]]
    save_taxon_table(df_filtered, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'create_taxon_table': {
    'title': 'Create Taxon Table',
    'description': 'Creates a Taxon Table from a read table (hash, sequence, samples) and a taxonomy table (APSCALE-blast or BOLDigger format).',
    'imports': ['import pandas as pd'],
    'helpers': [],
    'variables': [
        ('read_table_file', 'Read table (.xlsx or .parquet) with the columns "hash", "sequence" and one column per sample'),
        ('taxonomy_table_file', 'Taxonomy table (.xlsx or .parquet)'),
        ('taxonomy_format', '"APSCALE" (APSCALE-blast) or BOLDigger'),
        ('output_file', 'The new Taxon Table (.xlsx)'),
    ],
    'body': '''
    # 1) Load the read table and the taxonomy table
    if str(read_table_file).endswith('.xlsx'):
        read_table = pd.read_excel(read_table_file)
    else:
        read_table = pd.read_parquet(read_table_file)
    if str(taxonomy_table_file).endswith('.xlsx'):
        taxonomy_table = pd.read_excel(taxonomy_table_file)
    else:
        taxonomy_table = pd.read_parquet(taxonomy_table_file)

    # 2) Combine both tables by the hash (one row per ESV: taxonomy, sequence, reads per sample)
    if taxonomy_format == 'APSCALE':
        # The sequence is placed right after the hash
        sequence = read_table.pop('sequence')
        read_table.insert(1, 'sequence', sequence)
        df = taxonomy_table.merge(read_table, left_on='unique ID', right_on='hash', how='inner').drop(columns=['hash'])
        df = df.rename(columns={'unique ID': 'Hash', 'sequence': 'Seq', 'evalue': 'Evalue'})
    else:
        # BOLDigger: lower-case column names, no kingdom
        df = taxonomy_table.merge(read_table, left_on='id', right_on='hash', how='inner').drop(columns=['hash'])
        df = df.rename(columns={'id': 'Hash', 'sequence': 'Seq', 'pct_identity': 'Similarity', 'status': 'Status', 'records_ratio': 'Records ratio',
                                'selected_level': 'Selected level', 'flags': 'Flags', 'phylum': 'Phylum', 'class': 'Class', 'order': 'Order',
                                'family': 'Family', 'genus': 'Genus', 'species': 'Species'})
        df.insert(df.columns.get_loc('Hash') + 1, 'Kingdom', '')

    # 3) Metadata Table: one row per sample; the parts of the sample name (split at "_") become columns
    samples = df.columns.tolist()[df.columns.tolist().index('Seq') + 1:]
    metadata = pd.DataFrame([[s] + s.split('_') for s in samples]).rename(columns={0: 'Samples'})
    metadata.insert(1, 'Date', '')
    metadata.insert(1, 'Longitude', '')
    metadata.insert(1, 'Latitude', '')

    # 4) Save: two sheets, "Taxon Table" and "Metadata Table"
    with pd.ExcelWriter(output_file) as writer:
        df.to_excel(writer, sheet_name='Taxon Table', index=False)
        metadata.to_excel(writer, sheet_name='Metadata Table', index=False)
    print(f'Saved: {output_file} ({len(df)} ESVs, {len(samples)} samples)')
''',
},

'gbif_validation': {
    'title': 'GBIF validation',
    'description': 'Validates the species assignments with GBIF: synonyms are replaced by accepted names (F8); in a region, the most abundant of ambiguous taxa is chosen (F5), species without occurrences are removed (F6) or optionally replaced by the most abundant species of the genus (F7).',
    'imports': ['import re', 'import time', 'import pandas as pd', 'from pygbif import species as gbif_species', 'from pygbif import occurrences as gbif_occurrences'],
    'helpers': ['load_taxon_table', 'gbif_accepted_species', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table'),
        ('region', 'Search region for the occurrences, e.g. {"country": ["DE"]}, {"continent": "EUROPE"} or {"geometry": "POLYGON(...)"} - or None (synonyms only)'),
        ('similarity_threshold', 'Only assignments with at least this similarity (%) are validated'),
        ('use_flag_7', 'Replace species without occurrences by the most abundant species of the genus (F7)'),
    ],
    'body': '''
    # GBIF taxonomy (Catalogue of Life eXtended Release)
    checklist = '7ddf754f-d193-4cc9-b351-99906754a03b'

    # 1) Load the Taxon Table (APSCALE tables have the columns "Flag" and "Ambiguous taxa")
    df, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    for column in ['Flag', 'Ambiguous taxa']:
        if column not in df.columns:
            df[column] = ''
    similarity = pd.to_numeric(df['Similarity'], errors='coerce').fillna(0)

    # Ambiguous taxa: 'Species a (99.1), Species b (98.7)' -> ['Species a', 'Species b']
    def split_ambiguous(text):
        return [x.strip() for x in re.sub(r'\\s*\\([^)]*\\)', '', str(text)).split(',') if x.strip() != '']

    # 2) GBIF key and accepted name of every species (assigned and ambiguous taxa)
    all_species = set([s for s in df['Species'] if s != ''])
    for text in df['Ambiguous taxa']:
        all_species.update(split_ambiguous(text))
    keys, accepted = {}, {}
    for name in sorted(all_species):
        species_key, accepted_name, genus_key = gbif_accepted_species(name, checklist)
        if species_key is not None:
            keys[name], accepted[name] = species_key, accepted_name
            keys[accepted_name] = species_key
        if genus_key is not None:
            keys[name.split(' ')[0]] = genus_key
        time.sleep(0.2)

    # 3) Synonyms are replaced by the accepted names (the original assignment is kept)
    df['Species (original)'] = df['Species']
    df['Species'] = [accepted.get(s, s) for s in df['Species']]
    synonym = df['Species'] != df['Species (original)']
    df.loc[synonym, 'Genus'] = df.loc[synonym, 'Species'].str.split().str[0]

    # 4) Number of GBIF occurrences of a taxon in the region
    occurrence_cache = {}
    def occurrences(name):
        if region is None or keys.get(name) is None:
            return 0
        if name not in occurrence_cache:
            occurrence_cache[name] = gbif_occurrences.search(taxonKey=keys[name], checklistKey=checklist, hasGeospatialIssue=False, limit=0, **region)['count']
        return occurrence_cache[name]

    # Most abundant species of a genus in the region (None if there is none or a tie)
    def top_species_of_genus(genus):
        if keys.get(genus) is None:
            return None
        result = gbif_occurrences.search(taxonKey=keys[genus], checklistKey=checklist, hasGeospatialIssue=False, facet='speciesKey', facetLimit=2, limit=0, **region)
        top = result['facets'][0]['counts'] if result['facets'] else []
        if top == [] or (len(top) == 2 and top[0]['count'] == top[1]['count']):
            return None
        return gbif_species.name_backbone(scientificName='', usageKey=str(top[0]['name']), checklistKey=checklist).get('usage', {}).get('canonicalName')

    # 5) Validate each ESV
    new_species, new_flags, occurrence_text = [], [], []
    for i, row in enumerate(df.to_dict('records')):
        species, flag = row['Species'], str(row['Flag'])
        ambiguous = list(dict.fromkeys([accepted.get(s, s) for s in split_ambiguous(row['Ambiguous taxa'])]))
        text = ''
        if similarity.iloc[i] >= similarity_threshold:
            if flag != '' and len(ambiguous) == 1:
                # All ambiguous taxa are synonyms of one species (F8)
                species, flag = ambiguous[0], f'{flag}, F8 (GBIF: synonym replaced by accepted name)'
            elif flag != '' and len(ambiguous) > 1 and region is not None:
                # Ambiguous taxa: the taxon with the most occurrences in the region is chosen (F5)
                counts = {s: occurrences(s) for s in ambiguous}
                ranked = sorted(counts.items(), key=lambda item: item[1], reverse=True)
                text = ', '.join([f'{s} (o={n})' for s, n in counts.items()])
                if ranked[0][1] == 0:
                    top = top_species_of_genus(row['Genus']) if use_flag_7 else None
                    species, flag = (top, f'{flag}, F7 (GBIF: replaced by most abundant species of genus)') if top else ('', f'{flag}, F6 (GBIF: no occurrence in region)')
                elif ranked[0][1] > ranked[1][1]:
                    species, flag = ranked[0][0], f'{flag}, F5 (GBIF: most abundant of ambiguous taxa)'
            elif flag == '' and species != '' and region is not None:
                # Species without occurrences in the region are removed (F6) or replaced (F7)
                n = occurrences(species)
                text = f'{species} (o={n})'
                if n == 0:
                    top = top_species_of_genus(row['Genus']) if use_flag_7 else None
                    species, flag = (top, 'F7 (GBIF: replaced by most abundant species of genus)') if top else ('', 'F6 (GBIF: no occurrence in region)')
        if synonym.iloc[i] and 'F8' not in flag:
            flag = f'{flag}, F8 (GBIF: synonym replaced by accepted name)' if flag != '' else 'F8 (GBIF: synonym replaced by accepted name)'
        new_species.append(species)
        new_flags.append(flag)
        occurrence_text.append(text)
    df['Species'], df['Flag'] = new_species, new_flags
    if region is not None:
        df['GBIF occ.'] = occurrence_text

    # 6) The new columns are placed before "Seq"
    new_columns = [c for c in ['Species (original)', 'Flag', 'Ambiguous taxa', 'GBIF occ.'] if c in df.columns]
    columns = [c for c in df.columns if c not in new_columns]
    seq_position = columns.index('Seq')
    df = df[columns[:seq_position] + new_columns + columns[seq_position:]]

    # 7) Save the new Taxon Table
    save_taxon_table(df, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'gbif_traits': {
    'title': 'GBIF traits',
    'description': 'Adds GBIF species data as traits: accepted name, species key, link to gbif.org, habitat and IUCN Red List category.',
    'imports': ['import re', 'import time', 'import requests', 'import pandas as pd', 'from pygbif import species as gbif_species'],
    'helpers': ['load_taxon_table', 'gbif_accepted_species', 'save_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the new Taxon Table'),
        ('new_table_name', 'Name of the new Taxon Table (TTT updates the original table)'),
        ('add_habitat', 'Add the habitat (freshwater, marine, terrestrial)'),
        ('add_iucn', 'Add the IUCN Red List category'),
    ],
    'body': '''
    # GBIF taxonomy (Catalogue of Life eXtended Release)
    checklist = '7ddf754f-d193-4cc9-b351-99906754a03b'

    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)

    traits = {}
    for species in sorted([s for s in df_taxon_table['Species'].unique() if s != '']):
        # 2) GBIF key and accepted name (synonyms resolve to the accepted species)
        species_key, accepted_name, genus_key = gbif_accepted_species(species, checklist)
        # Habitat, IUCN category and the gbif.org link need the old GBIF Backbone key (a number)
        backbone_key = ''
        if species_key is not None:
            match = gbif_species.name_backbone(scientificName=accepted_name, strict=True)
            key = {c.get('rank'): c for c in match.get('classification', [])}.get('SPECIES', {}).get('key') or match.get('speciesKey') or ''
            backbone_key = str(key) if str(key).isdigit() else ''
        species_traits = {'GBIF accepted name': accepted_name or '', 'GBIF speciesKey': species_key or '',
                          'GBIF': f'https://www.gbif.org/species/{backbone_key}' if backbone_key != '' else ''}

        # 3) Habitat from the species profiles
        if add_habitat:
            found = set()
            if backbone_key != '':
                for profile in gbif_species.name_usage(key=backbone_key, data='speciesProfiles', limit=100).get('results', []):
                    for habitat in ['freshwater', 'marine', 'terrestrial']:
                        if habitat in (profile.get('habitat') or '').lower() or profile.get(habitat):
                            found.add(habitat)
            species_traits['Habitat'] = ', '.join([h for h in ['freshwater', 'marine', 'terrestrial'] if h in found])

        # 4) IUCN Red List category (e.g. LC = least concern, EN = endangered)
        if add_iucn:
            iucn = ''
            if backbone_key != '':
                response = requests.get(f'https://api.gbif.org/v1/species/{backbone_key}/iucnRedListCategory', timeout=30)
                if response.status_code == 200:
                    iucn = response.json().get('code', '')
            species_traits['IUCN Red List'] = iucn
        traits[species] = species_traits
        time.sleep(0.2)

    # 5) Add the traits (before "Seq")
    trait_columns = list(next(iter(traits.values())).keys())
    df_taxon_table = df_taxon_table.drop(columns=[c for c in trait_columns if c in df_taxon_table.columns])
    seq_position = df_taxon_table.columns.get_loc('Seq')
    for i, column in enumerate(trait_columns):
        df_taxon_table.insert(seq_position + i, column, [traits.get(s, {}).get(column, '') for s in df_taxon_table['Species']])

    # 6) Save the new Taxon Table
    save_taxon_table(df_taxon_table, df_metadata_table, f'{output_folder}/{new_table_name}.xlsx')
''',
},

'gbif_upload': {
    'title': 'GBIF upload table',
    'description': 'Converts the Taxon Table into the GBIF metabarcoding data template (sheets OTU_table, Taxonomy, Samples and Study) for the GBIF Metabarcoding Data Toolkit.',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the GBIF upload table'),
        ('date_column', 'Metadata column with the sampling date - or "None"'),
        ('latitude_column', 'Metadata column with the latitude - or "None"'),
        ('longitude_column', 'Metadata column with the longitude - or "None"'),
        ('target_gene', 'Target gene, e.g. "COI"'),
        ('forward_primer_name', 'Name of the forward primer'),
        ('forward_primer', 'Sequence of the forward primer'),
        ('reverse_primer_name', 'Name of the reverse primer'),
        ('reverse_primer', 'Sequence of the reverse primer'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    meta = df_metadata_table.set_index('Samples').loc[samples]

    # 2) OTU table: reads per ESV (rows) and sample (columns)
    otu_table = df_taxon_table[samples].copy()
    otu_table.index = df_taxon_table['Hash']
    otu_table.index.name = ''

    # 3) Taxonomy: one row per ESV with the GBIF column names
    taxonomy = df_taxon_table[['Hash', 'Seq', 'Species', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus']].copy()
    taxonomy.columns = ['id', 'DNA_sequence', 'scientificName', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus']

    # 4) Samples: coordinates and date
    sample_table = pd.DataFrame({'id': samples})
    sample_table['decimalLatitude'] = meta[latitude_column].values if latitude_column != 'None' else ''
    sample_table['decimalLongitude'] = meta[longitude_column].values if longitude_column != 'None' else ''
    sample_table['eventDate'] = meta[date_column].values if date_column != 'None' else ''

    # 5) Study: marker and primers
    study = pd.DataFrame([['target_gene', target_gene], ['pcr_primer_forward', forward_primer], ['pcr_primer_name_forward', forward_primer_name],
                          ['pcr_primer_reverse', reverse_primer], ['pcr_primer_name_reverse', reverse_primer_name]], columns=['term', 'value'])

    # 6) Save all four sheets in one file
    with pd.ExcelWriter(f'{output_folder}/GBIF_upload.xlsx') as writer:
        otu_table.to_excel(writer, sheet_name='OTU_table')
        taxonomy.to_excel(writer, sheet_name='Taxonomy', index=False)
        sample_table.to_excel(writer, sheet_name='Samples', index=False)
        study.to_excel(writer, sheet_name='Study', index=False)
''',
},

'gbif_conversion': {
    'title': 'Convert GBIF occurrences to a Taxon Table',
    'description': 'Converts a GBIF occurrence download (csv) into a Taxon Table: one row per species, one column per sample (e.g. locality + year), values = number of individuals.',
    'imports': ['import pandas as pd'],
    'helpers': [],
    'variables': [
        ('gbif_file', 'GBIF occurrence download (tab-separated csv)'),
        ('sample_definition', 'Columns that define a sample: "countryCode", "locality", "locality+eventDate", "locality+month", "locality+year", "year" or "month"'),
        ('output_file', 'The new Taxon Table (.xlsx)'),
    ],
    'body': '''
    # 1) Load the GBIF download (records without a species are removed)
    gbif = pd.read_csv(gbif_file, sep='\\t', low_memory=False)
    gbif = gbif[gbif['species'].notna()]
    taxonomy = ['kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species']

    # 2) Sample name: the values of the selected columns, joined by "_" (e.g. "locality+year" -> "locality+year_Trier_2020")
    columns = sample_definition.split('+')
    gbif['sample'] = f'{sample_definition}_' + gbif[columns].astype(str).agg('_'.join, axis=1)

    # 3) Number of individuals (missing = 1 individual), summed per species and sample
    gbif['individualCount'] = pd.to_numeric(gbif['individualCount'], errors='coerce').fillna(1)
    table = gbif.pivot_table(index=taxonomy, columns='sample', values='individualCount', aggfunc='sum', fill_value=0).reset_index()
    table.columns.name = None
    samples = sorted(gbif['sample'].unique())

    # 4) Taxon Table: hash = GBIF speciesKey, no sequence
    species_key = gbif.groupby('species')['speciesKey'].first().astype(str)
    table['Hash'] = table['species'].map(species_key)
    table['Seq'] = 'GBIF'
    table['Similarity'] = 100
    table = table[['Hash'] + taxonomy + ['Similarity', 'Seq'] + samples].rename(columns={c: c.capitalize() for c in taxonomy})
    metadata = pd.DataFrame({'Samples': samples, 'Placeholder': samples})

    # 5) Save
    with pd.ExcelWriter(output_file) as writer:
        table.to_excel(writer, sheet_name='Taxon Table', index=False)
        metadata.to_excel(writer, sheet_name='Metadata Table', index=False)
    print(f'Saved: {output_file} ({len(table)} species, {len(samples)} samples)')
''',
},

'gbif_occurrence_check': {
    'title': 'GBIF occurrences around the samples',
    'description': 'Number of GBIF occurrences of each species within X km of each sample, next to its relative reads: species with reads but no occurrences nearby may be wrong assignments.',
    'imports': ['import time', 'import pandas as pd', 'import geopandas as gpd', 'from shapely.geometry.polygon import orient', 'from pygbif import occurrences as gbif_occurrences'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('radius_km', 'Radius around each sample (km)'),
    ],
    'body': '''
    # 1) Load the Taxon Table: samples with GPS coordinates
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    sites = df_metadata_table[['Samples', 'Latitude', 'Longitude']].copy()
    sites['Latitude'] = pd.to_numeric(sites['Latitude'], errors='coerce')
    sites['Longitude'] = pd.to_numeric(sites['Longitude'], errors='coerce')
    sites = sites.dropna()

    # 2) Circle of radius_km around each sample (projected to meters, buffered, back to GPS coordinates)
    gdf = gpd.GeoDataFrame(sites, geometry=gpd.points_from_xy(sites['Longitude'], sites['Latitude']), crs='EPSG:4326')
    circles = gdf.to_crs('EPSG:3035').buffer(radius_km * 1000).to_crs('EPSG:4326')
    # GBIF needs simple polygons in counter-clockwise order (WKT text)
    sites['polygon'] = [orient(circle.simplify(0.01, preserve_topology=True), sign=1.0).wkt for circle in circles]

    # 3) Number of GBIF occurrences of each species in each circle
    rows = []
    for species in [s for s in df_taxon_table['Species'].unique() if s != '']:
        for sample, polygon in zip(sites['Samples'], sites['polygon']):
            count = gbif_occurrences.search(scientificName=species, geometry=polygon, limit=0)['count']
            rows.append({'Species': species, 'Sample': sample, 'GBIF (occ.)': count})
            time.sleep(0.1)
    gbif_counts = pd.DataFrame(rows)

    # 4) Relative reads (%) of each species in each sample
    reads = df_taxon_table[df_taxon_table['Species'] != ''].groupby('Species')[samples].sum()
    relative = (reads / reads.sum() * 100).round(4)
    relative = relative.reset_index().melt(id_vars='Species', var_name='Sample', value_name='Reads (%)')

    # 5) Combine and save
    df = relative.merge(gbif_counts, on=['Species', 'Sample']).sort_values(['Species', 'Sample'])
    df.to_excel(f'{output_folder}/gbif_occurrences_{radius_km}km.xlsx', index=False)
    print(df[(df['Reads (%)'] > 0) & (df['GBIF (occ.)'] == 0)])
''',
},

'picrust2': {
    'title': 'PICRUSt2 (predicted functions of bacteria and archaea)',
    'description': 'Predicts the functions (MetaCyc pathways, enzymes, KEGG orthologs) of bacteria and archaea from 16S rRNA sequences with PICRUSt2. Requires PICRUSt2 (conda install -c bioconda picrust2).',
    'imports': ['import subprocess', 'from pathlib import Path', 'import pandas as pd'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('threads', 'Number of CPU cores'),
        ('conda_env', 'Conda environment with PICRUSt2 - or "" (PICRUSt2 is installed in the current environment)'),
    ],
    'body': '''
    # 1) Load the Taxon Table (only ESVs with reads)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    df = df_taxon_table[df_taxon_table[samples].sum(axis=1) != 0]

    # 2) Input files for PICRUSt2: sequences (FASTA) and read table (tab-separated)
    with open(f'{output_folder}/sequences.fasta', 'w') as f:
        for hash_id, sequence in zip(df['Hash'], df['Seq']):
            f.write(f'>{hash_id}\\n{sequence}\\n')
    df[['Hash'] + samples].rename(columns={'Hash': 'sequence'}).to_csv(f'{output_folder}/read_table.tsv', sep='\\t', index=False)

    # 3) Run PICRUSt2 (the output folder must not exist yet)
    #    TTT starts PICRUSt2 with a higher Python recursion limit, because large reference trees can otherwise fail
    command = ['picrust2_pipeline.py', '-s', f'{output_folder}/sequences.fasta', '-i', f'{output_folder}/read_table.tsv',
               '-o', f'{output_folder}/picrust2_output', '-p', str(threads)]
    if conda_env != '':
        command = ['conda', 'run', '-n', conda_env] + command
    subprocess.run(command, check=True)

    # 4) Per ESV: predicted 16S copy number and NSTI (distance to the closest reference genome; > 2 = no prediction)
    marker_file = Path(f'{output_folder}/picrust2_output/combined_marker_predicted_and_nsti.tsv.gz')
    if not marker_file.exists():
        marker_file = Path(f'{output_folder}/picrust2_output/marker_predicted_and_nsti.tsv.gz')
    print(pd.read_csv(marker_file, sep='\\t', index_col=0).head())

    # 5) Per sample: predicted functions (absolute and relative = % of all functions of a sample)
    result_files = {'Pathways (MetaCyc)': 'pathways_out/path_abun_unstrat.tsv.gz',
                    'Enzymes (EC)': 'EC_metagenome_out/pred_metagenome_unstrat.tsv.gz',
                    'KEGG orthologs (KO)': 'KO_metagenome_out/pred_metagenome_unstrat.tsv.gz'}
    with pd.ExcelWriter(f'{output_folder}/PICRUSt2_predictions.xlsx') as writer:
        for sheet, file in result_files.items():
            result = pd.read_csv(f'{output_folder}/picrust2_output/{file}', sep='\\t')
            sample_columns = [c for c in result.columns if c in samples]
            result.head(1048575).to_excel(writer, sheet_name=sheet, index=False)
            relative = result.copy()
            relative[sample_columns] = result[sample_columns] / result[sample_columns].sum() * 100
            relative.head(1048575).to_excel(writer, sheet_name=f'{sheet} %', index=False)
''',
},

'diathor': {
    'title': 'Diatom indices (Diathor)',
    'description': 'Calculates diatom indices with the R package diathor from the species list of each sample. Requires R with the package diathor.',
    'imports': ['import subprocess', 'import pandas as pd'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('measure', '"Presence/Absence", "Rel. Reads" or the number of ESVs per species'),
        ('r_script', 'The R script of TTT that runs diathor (TTT folder/Rscripts/diathor.R)'),
    ],
    'body': '''
    # 1) Load the Taxon Table (only ESVs with a species name)
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    df = df_taxon_table[df_taxon_table['Species'] != '']

    # 2) One value per species and sample
    reads = df.groupby('Species')[samples].sum()
    if measure == 'Presence/Absence':
        values = (reads > 0).astype(int)
    elif measure == 'Rel. Reads':
        values = reads / df[samples].sum() * 100
    else:
        values = (df[samples] != 0).groupby(df['Species']).sum()

    # 3) Input file for diathor: column "species" + samples (empty samples are removed)
    values = values.loc[:, values.sum() != 0].sort_index()
    values.insert(0, 'species', values.index)
    input_csv = f'{output_folder}/diathor_input.csv'
    values.to_csv(input_csv, index=False)

    # 4) Run diathor in R
    subprocess.run(['Rscript', r_script, '-i', input_csv, '-o', f'{output_folder}/diathor_results.xlsx'], check=True)
''',
},

'efi': {
    'title': 'European Fish Index (EFI+)',
    'description': 'Prepares the EFI+ input (species per sample with the required site data from the Metadata Table, columns starting with "EFI_") and calculates the index in R.',
    'imports': ['import subprocess', 'import pandas as pd'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the results'),
        ('measure', '"Presence/Absence", "Rel. Reads" or the number of ESVs per species'),
        ('r_folder', 'Folder with the R scripts of TTT (TTT folder/Rscripts)'),
        ('efi_dummy_file', 'Example rows that TTT adds (otherwise the EFI calculation can crash): TTT folder/WFD_conversion/efi_table.xlsx'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    taxonomy = [c for c in ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'] if c in df_taxon_table.columns]

    # 2) EFI site data (metadata columns starting with "EFI_"); only samples with complete data are used
    efi_columns = ['EFI_Day', 'EFI_Month', 'EFI_Year', 'EFI_Longitude', 'EFI_Latitude', 'EFI_Actual.river.slope', 'EFI_Temp.jul', 'EFI_Temp.jan',
                   'EFI_Floodplain.site', 'EFI_Water.source.type', 'EFI_Geomorph.river.type', 'EFI_Distance.from.source', 'EFI_Area.ctch',
                   'EFI_Natural.sediment', 'EFI_Ecoreg', 'EFI_Eft.type', 'EFI_Fished.area', 'EFI_Method']
    meta = df_metadata_table.set_index('Samples')[efi_columns]
    samples = [s for s in samples if '' not in meta.loc[s].astype(str).tolist()]

    # 3) One row per taxon and sample
    rows = []
    code = 1
    for sample in samples:
        if measure in ['Presence/Absence', 'Rel. Reads']:
            # Reads per lowest assigned taxon (e.g. the genus if the species is missing)
            lowest_taxon = df_taxon_table[taxonomy].replace('', pd.NA).ffill(axis=1).iloc[:, -1]
            counts = df_taxon_table[sample].groupby(lowest_taxon).sum()
        else:
            # Number of ESVs per species
            counts = df_taxon_table[(df_taxon_table[sample] != 0) & (df_taxon_table['Species'] != '')]['Species'].value_counts()
        total = df_taxon_table[sample].sum()
        for taxon, value in counts.items():
            if value == 0:
                continue
            # EFI expects numbers of fish: presence = 1, relative reads (%) or number of ESVs are used instead
            if measure == 'Presence/Absence':
                number = 1
            elif measure == 'Rel. Reads':
                number = round(value / total * 100, 3)
            else:
                number = value
            rows.append([sample] + meta.loc[sample].tolist() + [0, taxon, number, number, 0, 'abc', code, taxon])
            code += 1
    columns = ['Sample.code'] + [c.replace('EFI_', '') for c in efi_columns] + ['Medit', 'Species', 'Total.number.run1', 'Number.length.below.150',
                                                                             'Number.length.over.150', 'Sampling.location', 'code', 'species']
    efi_df = pd.DataFrame(rows, columns=columns)

    # 4) Add the example rows of TTT and renumber
    efi_df = pd.concat([efi_df, pd.read_excel(efi_dummy_file, sheet_name='Sheet3').fillna('')[columns]], ignore_index=True)
    efi_df['code'] = range(1, len(efi_df) + 1)
    efi_input = f'{output_folder}/efi_input.xlsx'
    efi_df.to_excel(efi_input, index=False)

    # 5) Calculate the EFI+ in R
    subprocess.run(['Rscript', f'{r_folder}/EFI.R', '-d', r_folder, '-i', efi_input, '-o', f'{output_folder}/efi_results.xlsx'], check=True)
''',
},

'perlodes': {
    'title': 'Perlodes input (macroinvertebrate assessment)',
    'description': 'Converts the Taxon Table into the input format of Perlodes (German assessment of rivers with macroinvertebrates). Requires the metadata columns "Perlodes_river_type", "Perlodes_taxa_list" and "Perlodes_usage".',
    'imports': ['import pandas as pd'],
    'helpers': ['load_taxon_table'],
    'variables': [
        ('taxon_table_file', 'Path to the Taxon Table (Excel .xlsx or .h5)'),
        ('output_folder', 'Folder for the Perlodes input file'),
        ('measure', '"Presence/Absence", "Rel. Reads" or the number of ESVs per taxon'),
    ],
    'body': '''
    # 1) Load the Taxon Table
    df_taxon_table, df_metadata_table, samples = load_taxon_table(taxon_table_file)
    taxonomy = ['Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']

    # 2) Lowest assigned taxon of each ESV (e.g. the genus if the species is missing)
    lowest_taxon = df_taxon_table[taxonomy].replace('', pd.NA).ffill(axis=1).iloc[:, -1]
    df = df_taxon_table[lowest_taxon.notna()]
    lowest_taxon = lowest_taxon[lowest_taxon.notna()]

    # 3) One value per taxon and sample
    reads = df[samples].groupby(lowest_taxon, sort=False).sum()
    if measure == 'Presence/Absence':
        values = (reads != 0).astype(int)
    elif measure == 'Rel. Reads':
        values = reads / df[samples].sum() * 100
    else:
        values = (df[samples] != 0).groupby(lowest_taxon, sort=False).sum()

    # 4) Perlodes format: 3 rows with the site information, then one row per taxon (ID_ART = 1, TAXON_NAME)
    meta = df_metadata_table.set_index('Samples').loc[samples]
    rows = [['Gewässertyp', ''] + meta['Perlodes_river_type'].tolist(),
            ['Taxaliste', ''] + meta['Perlodes_taxa_list'].tolist(),
            ['Nutzung', ''] + meta['Perlodes_usage'].tolist()]
    for taxon in values.index:
        rows.append([1, taxon] + values.loc[taxon].tolist())
    perlodes_df = pd.DataFrame(rows, columns=['ID_ART', 'TAXON_NAME'] + samples)

    # 5) Save
    perlodes_df.to_excel(f'{output_folder}/perlodes_input.xlsx', index=False)
''',
},
}

########################################################################################################################
# Put a script together

def build_script(template_key, values, table_name=''):
    """ Returns the text of a stand-alone Python script for one analysis, with the values of the variables filled in """
    template = TEMPLATES[template_key]
    function_name = f'run_{template_key}'

    lines = []
    # Header: what the script does and how to use it
    lines.append('"""')
    lines.append(f'{template["title"]} - exported from TaxonTableTools2 ({datetime.date.today()})')
    lines.append('')
    lines.append(template['description'])
    if table_name != '':
        lines.append(f'Taxon Table: {table_name}')
    lines.append('')
    lines.append('This script repeats the analysis that was performed in TaxonTableTools2 with the same settings.')
    lines.append('It shows step by step what happens in the background. The plots are kept simple (TTT adds its own layout).')
    lines.append('To run it: activate your TTT environment and type: python <name of this script>.py')
    lines.append('Change the variables at the beginning of the function to try other settings.')
    lines.append('')
    lines.append('Please cite: Macher, Beermann & Leese (2021) TaxonTableTools - Molecular Ecology Resources. https://doi.org/10.1111/1755-0998.13358')
    lines.append('"""')
    lines.append('')

    # Imports
    lines += template['imports']
    lines.append('')

    # Simple helper functions
    for helper in template['helpers']:
        lines.append(HELPERS[helper].strip('\n'))
        lines.append('')

    # The analysis: one function, variables at the beginning
    lines.append(f'def {function_name}():')
    lines.append('')
    lines.append('    ' + '#' * 76)
    lines.append('    # Variables (the settings that were used in TTT)')
    for name, explanation in template['variables']:
        lines.append(f'    # {explanation}')
        lines.append(f'    {name} = {values[name]!r}')
    lines.append('    ' + '#' * 76)
    lines.append(template['body'].rstrip('\n'))
    lines.append('')
    lines.append('')
    lines.append("if __name__ == '__main__':")
    lines.append(f'    {function_name}()')
    lines.append('')
    return '\n'.join(lines)
