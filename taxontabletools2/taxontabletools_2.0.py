import streamlit as st
import pandas as pd
import numpy as np
import subprocess
import glob, sys, time, statistics, os.path, random
from pathlib import Path
import plotly.graph_objects as go
import plotly.colors as pc
import os
import math
import webbrowser
import requests, json
import re
import plotly.express as px
from matplotlib import pyplot as plt
from matplotlib_venn import venn2
from matplotlib_venn import venn2_unweighted
from matplotlib_venn import venn3
from matplotlib_venn import venn3_unweighted
from scipy.spatial import distance
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist, squareform
import platform
from skbio.stats.ordination import pcoa
from skbio.stats.ordination import rda
from sklearn.manifold import MDS
from skbio import DistanceMatrix
from skbio.stats.distance import anosim
from pycirclize import Circos
import plotly.io as pio
from update_checker import UpdateChecker
import importlib.metadata
import statsmodels.api as sm
from scipy import stats
from skbio.diversity.alpha import heip_e
from skbio.diversity.alpha import pielou_e
from skbio.diversity.alpha import shannon
from stqdm import stqdm
from pygbif import occurrences as occ
import geopandas as gpd
from shapely.geometry import Polygon, MultiPolygon
from shapely.geometry.polygon import orient
from itertools import product
import shapely.wkt as wkt
from pygbif import maps
import warnings
try:
    from Bio.Data import CodonTable
except ImportError:
    CodonTable = None # Biopython is only needed for the ORF check
import tables
# Templates for the optional Python script export (file ttt_scripts.py in the same folder)
try:
    import ttt_scripts
except ImportError:
    from taxontabletools2 import ttt_scripts

########################################################################################################################
## supress table warning (for now)
warnings.filterwarnings("ignore", category=tables.NaturalNameWarning)
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)

########################################################################################################################
## session state cheat sheet

# active_project_path
# table_display_name <- full path to table
# df_taxon_table
# df_taxon_table_uniq <- merge unique taxa to a single entry
# df_metadata_table
# df_samples
# df_traits_table
# df_hashes
# taxa_cols
# taxa_cols2

# TTT_input_path_to_projects
# TTT_height
# TTT_width
# TTT_showlegend
# TTT_template
# TTT_fontsize
# TTT_hash
# TTT_scattersize
# TTT_color1
# TTT_color2
# TTT_colorsequence
# TTT_colorscale

if 'test' == 'pass':
    table_display_name = Path('/Users/tillmacher/Desktop/TTT_projects/AA_test/TaXon_tables/LL_fwh_taxon_table_NCsub_cons_invertebrates_merged_perlodes.xlsx')
    df_taxon_table = pd.read_excel(table_display_name).fillna('')
    seq_loc = df_taxon_table.columns.tolist().index('Seq')
    hash_loc = df_taxon_table.columns.tolist().index('Hash')
    species_loc = df_taxon_table.columns.tolist().index('Species')
    df_taxon_cols = df_taxon_table.columns.tolist()[hash_loc+1:species_loc+1]
    trait_cols = ['Hash'] + df_taxon_table.columns.tolist()[species_loc+1:seq_loc]
    df_traits_table = df_taxon_table[trait_cols]
    taxon = df_taxon_table[df_taxon_cols]
    taxon_string = (df_taxon_table[df_taxon_cols].astype(str).agg(";".join, axis=1))
    similarity_loc = df_taxon_table.columns.get_loc("Similarity") + 1
    df_metadata_table = pd.read_excel(table_display_name, sheet_name='Metadata Table').fillna('')
    df_samples = df_metadata_table['Samples'].values.tolist()
    selected_metadata = 'Season'


def default_data_handling(): # just for copying
    # Handle Metadata
    if fig_level != 'Samples':
        df_taxon_table, df_samples = concatenate_by_metadata(fig_level)

    if fig_taxon != 'Hash':
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)
    else:
        df_taxon_table_simple = df_taxon_table.copy()

    if fig_nan == 'Exclude':
        df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']

########################################################################################################################
# Page Setup
st.set_page_config(
    page_title="TaxonTableTools2",
    layout="wide",
    initial_sidebar_state="expanded"
)

########################################################################################################################
## TTT template

TaxonTableTools = go.layout.Template(pio.templates["simple_white"])

# enable grid lines everywhere
TaxonTableTools.layout.xaxis.update(
    showgrid=True,
    gridcolor="lightgrey",
    gridwidth=1
)

TaxonTableTools.layout.yaxis.update(
    showgrid=True,
    gridcolor="lightgrey",
    gridwidth=1
)

# also apply to subplot axes automatically
TaxonTableTools.layout.update(
    xaxis2=dict(showgrid=True, gridcolor="lightgrey"),
    yaxis2=dict(showgrid=True, gridcolor="lightgrey")
)

# register template
pio.templates["TaxonTableTools"] = TaxonTableTools

########################################################################################################################
# help text
format_help_text = (
    "Excel files (.xlsx) are easy to inspect and edit manually, but can be slow to import, "
    "especially for large taxon tables. The HDF5 format (.h5) loads much faster and is "
    "recommended for large datasets, but it is not intended for manual editing."
)

help_alphadiv = """
                ### Evenness
                **Evenness** describes how evenly reads (or individuals) are distributed among taxa in a sample.
                
                **High evenness (≈1)**  
                - Taxa have similar abundances  
                - The community is balanced
                
                **Low evenness (≈0)**  
                - A few taxa dominate  
                - Many taxa occur at low abundance
                
                **Interpretation guide**
                - **≈1.0** → very even community  
                - **0.5–0.8** → moderately even  
                - **<0.5** → strong dominance by few taxa  
                
                Evenness measures the **distribution of abundances**, **not the number of taxa**.
                
                ---
                
                ### Shannon Index
                The **Shannon Index** combines **richness (number of taxa)** and **evenness (distribution of abundances)** into a single diversity measure.
                
                **Higher values**
                - Many taxa present
                - Abundances are relatively even
                
                **Lower values**
                - Few taxa present **or**
                - Strong dominance by a few taxa
                
                **Interpretation tips**
                - Shannon values increase with both **more taxa** and **more even communities**
                - Communities with the same richness can have different Shannon values if their **evenness differs**
                """

########################################################################################################################
# general functions

# taxon level plurals
tax_level_plurals = {'Kingdom':'Kingdoms', 'Phylum':'Phyla', 'Class':'Classes', 'Order':'Orders', 'Family':'Families',
                     'Genus':'Genera', 'Species':'Species', 'Hash':'Hashes'}
st.session_state['tax_level_plurals'] = tax_level_plurals
showlabels_options = ['Hide', 'top left', 'top center', 'top right', 'middle left', 'middle center', 'middle right', 'bottom left', 'bottom center', 'bottom right']

@st.cache_data(ttl=86400, show_spinner=False)
def get_update_messages(packages):
    # The update check needs internet: run it only once per day (cached) instead of on every click
    messages = []
    for pkg in packages:
        try:
            installed_version = importlib.metadata.version(pkg)
            checker = UpdateChecker()
            result = checker.check(package_name=pkg, package_version=installed_version)
            if result:
                print(f'\n{result}\n$ pip install --upgrade {pkg}\n')
                messages.append(f'{result}\n\n$ pip install --upgrade {pkg}')
        except Exception:
            pass # offline or package not installed via pip
    return messages

def check_package_update(packages):
    for message in get_update_messages(packages):
        st.sidebar.info(message)

def get_package_versions(pkg):
    try:
        version = importlib.metadata.version(pkg)
        return version
    except importlib.metadata.PackageNotFoundError:
        return

def open_folder(folder_path):
    # Get the current operating system
    current_os = platform.system()

    # Open the folder based on the OS
    try:
        if current_os == "Windows":
            subprocess.Popen(f'explorer "{folder_path}"')
        elif current_os == "Darwin":  # macOS
            subprocess.Popen(['open', folder_path])
        else:  # Linux
            subprocess.Popen(['xdg-open', folder_path])
    except Exception as e:
        print(f"Failed to open folder: {e}")

def open_file(path: Path):
    path = str(path)
    if platform.system() == "Darwin":
        subprocess.run(["open", path])
    elif platform.system() == "Windows":
        os.startfile(path)
    else:
        subprocess.run(["xdg-open", path])

def export_taxon_table(table_display_name, df_taxon_table, df_metadata_table, suffix, format='.xlsx'):

    # work on copies (never change the loaded table by accident)
    df_taxon_table = df_taxon_table.copy()
    df_metadata_table = df_metadata_table.copy()

    ## collect remaining samples and filter metadata_df
    seq_loc = df_taxon_table.columns.tolist().index('Seq')
    samples = df_taxon_table.columns.tolist()[seq_loc+1::]

    # Fix mixed cols (only text columns can be mixed -> much faster than checking every sample column)
    mixed_cols = [col for col in df_taxon_table.select_dtypes(include='object').columns if df_taxon_table[col].map(type).nunique() > 1]
    df_taxon_table[mixed_cols] = df_taxon_table[mixed_cols].astype(str)
    mixed_cols = [col for col in df_metadata_table.select_dtypes(include='object').columns if df_metadata_table[col].map(type).nunique() > 1]
    df_metadata_table[mixed_cols] = df_metadata_table[mixed_cols].astype(str)

    ## Calculate the number of empty OTUs
    mask = (df_taxon_table[samples] != 0).any(axis=1)
    empty_otus_count = (~mask).sum()

    ## Remove empty OTUs from dataframe
    df_taxon_table = df_taxon_table[mask]

    if empty_otus_count != 0:
        st.warning(f'Warning: Removed {empty_otus_count} {st.session_state["TTT_hash"]} where all samples were empty (zero reads).')

    ## create a new file name
    if suffix == '':
        output_xlsx = table_display_name.parent / Path(f'{Path(table_display_name).stem}.xlsx')
    else:
        output_xlsx = table_display_name.parent / Path(f'{Path(table_display_name).stem}_{suffix}.xlsx')

    ## sort taxon table (only by the columns that exist)
    sort_cols = [i for i in ['Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Similarity'] if i in df_taxon_table.columns]
    df_taxon_table = df_taxon_table.sort_values(by=sort_cols)

    ## export the dataframe
    saving_message = st.empty()
    saving_message.info(f'Saving the table ({len(df_taxon_table):,} rows)...')
    if format == '.h5':
        output_file = output_xlsx.with_suffix('.h5')
        df_taxon_table.to_hdf(output_file, key='Taxon Table', mode='w')
        df_metadata_table.to_hdf(output_file, key='Metadata Table')
    else:
        output_file = output_xlsx
        with pd.ExcelWriter(output_file, engine='xlsxwriter') as writer: # xlsxwriter is much faster than openpyxl
            df_taxon_table.to_excel(writer, sheet_name='Taxon Table', index=False)
            df_metadata_table.to_excel(writer, sheet_name='Metadata Table', index=False)
    saving_message.empty()

    return output_file

@st.cache_resource(show_spinner=False)
def start_kaleido_server():
    # Kaleido starts a new Chrome for every exported plot (~2 sec).
    # Keeping one Chrome running in the background makes the pdf export ~5x faster.
    try:
        import kaleido
        if hasattr(kaleido, 'start_sync_server'):
            warnings.filterwarnings("ignore", message="The kopts argument is ignored")
            kaleido.start_sync_server(silence_warnings=True)
            return True
    except Exception:
        pass
    return False

def analysis_folder(folder_name):
    # Results are saved in one sub-folder per Taxon Table: <project>/<analysis>/<table name>/
    # e.g. TTT_projects/MyProject/Alpha_diversity/Fish_taxon_table/
    folder = st.session_state['active_project_path'] / folder_name / st.session_state['table_display_name'].stem
    os.makedirs(folder, exist_ok=True)
    return folder

def export_plot(folder_name, suffix, fig, lib):

    folder = analysis_folder(folder_name)

    if lib == 'matplot':
        file_pdf = folder / f'{suffix}.pdf'
        fig.savefig(file_pdf, dpi=300, bbox_inches="tight")
        st.success(f'Saved plot as pdf!')

    if lib == 'plotly':
        file_pdf = folder / f'{suffix}.pdf'
        file_html = folder / f'{suffix}.html'
        TTT_plotly_style(fig, y_axis='keep')
        fig.update_layout(height=st.session_state['TTT_height'], width=st.session_state['TTT_width'])
        start_kaleido_server()
        fig.write_image(file_pdf)
        fig.write_html(file_html)
        st.success(f'Saved plot as pdf and html!')

def export_table(folder_name, suffix, df, format, index=False):
    folder = analysis_folder(folder_name)

    if format == 'xlsx':
        file_xlsx = folder / f'{suffix}.xlsx'
        df.to_excel(file_xlsx, index=index)
        return file_xlsx

    if format == 'csv':
        file_csv = folder / f'{suffix}.csv'
        df.to_csv(file_csv, index=index)
        return file_csv

    if format == 'parquet':
        file_parquet = folder / f'{suffix}.parquet.snappy'
        df.to_parquet(file_parquet)
        return file_parquet

def export_analysis_script(folder_name, suffix, template_key, values):
    # Optional (Settings -> "Export Python scripts"): save a stand-alone Python script that repeats the analysis
    # The script is saved next to the plot: <project>/<analysis>/<table name>/<suffix>.py
    if not st.session_state['TTT_export_scripts']:
        return
    folder = analysis_folder(folder_name)
    # Variables that every script needs: the Taxon Table and the output folder
    values = dict(values)
    values['taxon_table_file'] = str(Path(st.session_state['table_display_name']).resolve())
    values['output_folder'] = str(folder)
    script = ttt_scripts.build_script(template_key, values, st.session_state['table_display_name'].name)
    file_py = folder / f'{suffix}.py'
    with open(file_py, 'w', encoding='utf-8') as f:
        f.write(script)
    st.success(f'Saved Python script: {file_py.name}')

def export_processing_script(output_file, template_key, values):
    # Scripts of the Table Processing / Conversion tools: <project>/Table_processing/<table name>/<new table name>.py
    values = dict(values)
    values['new_table_name'] = Path(output_file).stem
    export_analysis_script('Table_processing', Path(output_file).stem, template_key, values)

def rel_taxon_table(df_taxon_table):
    seq_loc = df_taxon_table.columns.tolist().index('Seq')
    df_samples = df_taxon_table.columns.tolist()[seq_loc+1:]
    df = df_taxon_table.copy()
    # Calculate column sums (per sample)
    col_sums = df[df_samples].sum(axis=0)
    # Avoid division by zero
    col_sums = col_sums.replace(0, np.nan)
    # Convert to relative abundance (%)
    df[df_samples] = df[df_samples].div(col_sums, axis=1) * 100
    # Replace NaN (from zero columns) back with 0
    df[df_samples] = df[df_samples].fillna(0)
    return df

def simple_taxon_table(df_taxon_table):
    """ Merge all hashes with identical taxonomy into one row (representative = hash with most reads) """

    df = df_taxon_table.copy()

    # Ensure Similarity exists; if not, create placeholder
    if "Similarity" not in df.columns:
        df["Similarity"] = 0

    seq_loc = df.columns.tolist().index('Seq')
    hash_loc = df.columns.tolist().index('Hash')
    species_loc = df.columns.tolist().index('Species')
    df_taxon_cols = df.columns.tolist()[hash_loc+1:species_loc+1]
    df_samples = df.columns.tolist()[seq_loc+1:]

    # Create unique taxon key
    df["taxon_key"] = (df[df_taxon_cols].astype(str).agg("|".join, axis=1))

    # Sort by total reads, so that the first row of each group is the representative row (highest total reads)
    df["_total_reads"] = df[df_samples].sum(axis=1)
    df = df.sort_values("_total_reads", ascending=False, kind="stable")
    df["_similarity"] = pd.to_numeric(df["Similarity"], errors="coerce")

    # Group and collapse (vectorised = much faster than looping over the groups)
    grouped = df.groupby("taxon_key", sort=False)
    simple_df = pd.concat([
        grouped[["Hash"] + df_taxon_cols + ["Seq"]].first(),
        grouped["_similarity"].max().rename("Similarity"),
        grouped.size().rename("N_hashes"),  # number of merged hashes
        grouped[df_samples].sum()
    ], axis=1)

    final_cols = (["Hash"] + df_taxon_cols + ["Similarity", "N_hashes", "Seq"] + df_samples)
    simple_df = simple_df[final_cols].reset_index(drop=True)

    return simple_df

def italic_species(value, species_names):
    # species_names: all genus and species names of the table
    # "Salmo trutta" -> "<i>Salmo trutta</i>", "a1b2c3 Salmo trutta" (ID + name) -> "a1b2c3 <i>Salmo trutta</i>"
    # and "Salmo trutta (12)" (name + count) -> "<i>Salmo trutta</i> (12)"
    if not isinstance(value, str) or '<i>' in value:
        return value
    count = ''
    match = re.fullmatch(r'(.+) (\(\d+\))', value)
    if match:
        value, count = match.group(1), ' ' + match.group(2)
    if value in species_names:
        return f'<i>{value}</i>{count}'
    if ' ' in value:
        head, rest = value.split(' ', 1)
        if rest in species_names:
            return f'{head} <i>{rest}</i>{count}'
    return value + count

def TTT_plotly_style(fig, default_title=None, y_axis='zero'):
    """ Applied to every plotly figure before it is shown and saved:
        bold title, x/y grid (Settings), y-axis range and genus/species names in italic
        y_axis: 'zero' = y-axis starts at 0 | 'percent' = 0 to 100 | 'fraction' = 0 to 1 | 'keep' = not changed (e.g. PCoA) """

    # Y-axis range (categorical axes, e.g. in the UpSet chart, are not changed)
    for axis in fig.select_yaxes():
        if axis.type == 'category' or axis.categoryarray is not None or axis.visible is False:
            continue
        if y_axis == 'zero':
            axis.rangemode = 'tozero'
        elif y_axis == 'percent':
            axis.range = [0, 100]
        elif y_axis == 'fraction':
            axis.range = [0, 1]

    # Bold title (plots without a title get a default title)
    title = fig.layout.title.text
    if title in [None, ''] and default_title is not None:
        title = default_title
    if title not in [None, ''] and not str(title).startswith('<b>'):
        fig.update_layout(title_text=f'<b>{title}</b>')

    # X and Y grid (axes that explicitly have no grid, e.g. in the UpSet chart, are not changed)
    template_layout = pio.templates[st.session_state['TTT_template']].layout
    for axes, show, template_gridcolor in [(fig.select_xaxes(), st.session_state['TTT_xgrid'], template_layout.xaxis.gridcolor),
                                           (fig.select_yaxes(), st.session_state['TTT_ygrid'], template_layout.yaxis.gridcolor)]:
        for axis in axes:
            if axis.visible is False:
                continue
            if show == False:
                axis.showgrid = False
            elif axis.showgrid is None:
                axis.showgrid = True
                if axis.gridcolor is None and template_gridcolor is None:
                    axis.gridcolor = 'lightgrey'
    fig.update_scenes(xaxis_showgrid=st.session_state['TTT_xgrid'], yaxis_showgrid=st.session_state['TTT_ygrid'])

    # Species names in italic (legend, axis labels, text labels)
    if 'df_taxon_table' in st.session_state:
        df_taxon_table = st.session_state['df_taxon_table']
        species_names = set([i for i in df_taxon_table['Species'].unique().tolist() + df_taxon_table['Genus'].unique().tolist() if re.fullmatch(r'[A-Z][a-z-]+( .+)?', str(i))])
        for trace in fig.data:
            if getattr(trace, 'name', None) is not None:
                trace.name = italic_species(trace.name, species_names)
            for attribute in ['x', 'y', 'text', 'hovertext']:
                values = getattr(trace, attribute, None)
                if isinstance(values, (list, tuple)) and len(values) > 0 and isinstance(values[0], str):
                    setattr(trace, attribute, [italic_species(i, species_names) for i in values])
        for axis in list(fig.select_xaxes()) + list(fig.select_yaxes()):
            if axis.categoryarray is not None:
                axis.categoryarray = [italic_species(i, species_names) for i in axis.categoryarray]

    return fig

def get_colors_from_scale(scale_name, n):
    if n == 1:
        return [pc.sample_colorscale(scale_name, [0.5])[0]]

    positions = [i / (n - 1) for i in range(n)]
    return pc.sample_colorscale(scale_name, positions)

def get_colors_from_sequence(sequence_name, n):
    available_colorsequences = st.session_state['available_colorsequences']
    color_sequence = available_colorsequences[sequence_name]

    # repeat the sequence enough times to cover all n
    repeats = (n // len(color_sequence)) + 1
    full_list = color_sequence * repeats
    return full_list[:n]

def colors_to_metadata(df_metadata_table, metadata, colors):
    df_metadata_table = df_metadata_table.copy()
    groups = list(df_metadata_table[metadata].unique())
    colors_dict = {group:color for color, group in zip(colors, groups)}
    res = [colors_dict[sample_color] for sample_color in df_metadata_table[metadata].values.tolist()]
    df_metadata_table['TTT_metadatacolor'] = res
    return df_metadata_table

def concatenate_by_metadata(selected_metadata):

    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()

    # taxonomy columns
    seq_loc = df_taxon_table.columns.get_loc('Seq')
    cols_p1 = df_taxon_table.columns[:seq_loc + 1]

    output_df = df_taxon_table.loc[:, cols_p1].copy()

    # sample → metadata mapping (samples without a value are excluded)
    keep = samples_with_metadata(selected_metadata, df_metadata_table['Samples'].values.tolist())
    sample_to_meta = df_metadata_table.set_index('Samples').loc[keep, selected_metadata]

    # keep only shared samples
    valid_samples = sample_to_meta.index.intersection(df_taxon_table.columns)

    # column grouping
    grouped_reads = (
        df_taxon_table[valid_samples]
        .T
        .groupby(sample_to_meta.loc[valid_samples])
        .sum()
        .T
    )

    merged_df = pd.concat([output_df, grouped_reads], axis=1)
    updated_samples = merged_df.columns.tolist()[seq_loc+1:]

    return merged_df, updated_samples

def samples_with_metadata(metadata, samples):
    # Samples that have a value for this metadata category - samples with an empty value are excluded from the analysis.
    # Used by all tools that group or color samples by metadata, so that empty samples are handled the same everywhere.
    df_metadata_table = st.session_state['df_metadata_table']
    if metadata in [None, 'None', 'Samples'] or metadata not in df_metadata_table.columns:
        return list(samples)
    values = dict(zip(df_metadata_table['Samples'], df_metadata_table[metadata]))
    keep = [i for i in samples if str(values.get(i, '')).strip() != '']
    if len(keep) < len(samples):
        st.info(f'{len(samples) - len(keep)} sample(s) without a value for "{metadata}" were excluded from the analysis.')
    return keep

def metadata_for_samples(df_metadata_table, samples, metadata):
    # Returns the metadata values in the same order as the samples (the Metadata Table can be sorted differently!)
    sample_to_meta = dict(zip(df_metadata_table['Samples'], df_metadata_table[metadata]))
    return [sample_to_meta.get(sample, '') for sample in samples]

def lump_other(df_data, other_threshold):
    # df_data: taxa (rows) x samples (columns)
    # All taxa that make up less than X% of a sample are lumped into "Other" (separately for each sample)
    if other_threshold <= 0:
        return df_data
    col_sums = df_data.sum(axis=0).replace(0, np.nan)
    df_rel = df_data.div(col_sums, axis=1) * 100
    below = df_rel.lt(other_threshold)
    other_row = df_data.where(below, 0).sum(axis=0)
    df_data = df_data.where(~below, 0)
    df_data = df_data[(df_data != 0).any(axis=1)]  # drop taxa that are "Other" in all samples
    df_data.loc['Other'] = other_row
    return df_data

def load_new_table(output_file):
    # callback: select the new table in the sidebar and load it
    st.session_state['selected_table_xlsx'] = Path(output_file).name
    load_taxon_table(Path(output_file))

def new_table_message(output_file, text):
    st.success(f'{text} The new table was saved as "{Path(output_file).name}".')
    st.button(f'📥 Continue with "{Path(output_file).name}"', on_click=load_new_table, args=(output_file,), key=f'load_{Path(output_file).name}')

def convert_r_p(r, p):
    r = round(r, 3)
    if p >= 0.05:
        p = round(p, 3)
    elif p < 0.05 and p >= 0.001:
        p = round(p, 3)
    elif p < 0.001:
        p = format(p, ".1e")
    return r, p

def check_reads():
    df_taxon_table = st.session_state['df_taxon_table']
    df_samples = st.session_state['df_samples']

    reads = df_taxon_table[df_samples]

    # Convert to numeric, non-numeric values become NaN
    numeric_reads = reads.apply(pd.to_numeric, errors='coerce')

    # Check if any NaN appeared where there was data
    is_numeric = numeric_reads.notna().all().all()

    return is_numeric

########################################################################################################################
# Title (shown in the sidebar, see below)
TTT_version = get_package_versions("taxontabletools2")

########################################################################################################################
# Create Taxon Table
def create_taxon_table():
    # import read table
    selected_read_table = st.session_state['import_folder_files'][st.session_state['selected_read_table']]
    if str(selected_read_table).endswith('.xlsx'):
        read_table_df = pd.read_excel(selected_read_table)
    else:
        read_table_df = pd.read_parquet(selected_read_table)

    # import taxonomy table
    selected_taxonomy_table = st.session_state['import_folder_files'][st.session_state['selected_taxonomy_table']]
    if str(selected_taxonomy_table).endswith('.xlsx'):
        taxonomy_table_df = pd.read_excel(selected_taxonomy_table)
    else:
        taxonomy_table_df = pd.read_parquet(selected_taxonomy_table)

    # make sure the output folder exists
    os.makedirs(st.session_state['active_project_path'] / 'TaXon_tables', exist_ok=True)

    # verify tables
    # read table
    expected_columns = ['hash', 'sequence']
    for col in expected_columns:
        if col not in read_table_df.columns:
            st.error(f'Could not find the column "{col}" in the Read Table!')
            return

    # taxonomy table
    if st.session_state['taxonomy_table_import_format'] == 'APSCALE':
        expected_columns = ["unique ID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "Similarity", "E-value", "Flag", "Ambiguous taxa", "Status"]

        for col in expected_columns:
            if col not in taxonomy_table_df.columns:
                st.error(f'Could not find the column "{col}" in the Taxonomy Table!')
                return

        # check if IDs match
        hashes = sorted(read_table_df['hash'].values.tolist())
        unique_IDs = sorted(taxonomy_table_df['unique ID'].values.tolist())
        if hashes != unique_IDs:
            st.error(f'The hashes between the tables do not match!')
            return

        #  Reorder sequence col
        col = read_table_df.pop("sequence")
        read_table_df.insert(1, "sequence", col)

        # Create "Taxon Table" sheet
        merged_df = (taxonomy_table_df.merge(
            read_table_df,
            left_on="unique ID",
            right_on="hash",
            how="inner").drop(columns=["hash"]))
        merged_df.rename(columns={"unique ID": "Hash"}, inplace=True)
        merged_df.rename(columns={"sequence": "Seq"}, inplace=True)
        merged_df.rename(columns={"evalue": "Evalue"}, inplace=True)

        # Create "Metadata Table" sheet
        seq_loc = merged_df.columns.tolist().index('Seq') + 1
        samples = merged_df.columns.tolist()[seq_loc:]
        metadata_df = pd.DataFrame([[i] + i.split('_') for i in samples])
        metadata_df.rename(columns={0: "Samples"}, inplace=True)
        metadata_df.insert(loc=1, column="Date", value="")
        metadata_df.insert(loc=1, column="Longitude", value="")
        metadata_df.insert(loc=1, column="Latitude", value="")

        # Write table
        if st.session_state['taxon_table_export_format'] == '.h5':
            to_h5_path = st.session_state['active_project_path'] / 'TaXon_tables' / str(st.session_state['taxon_table_creation_name'] + '_taxon_table.h5')
            merged_df.to_hdf(to_h5_path, key='Taxon Table')
            metadata_df.to_hdf(to_h5_path, key='Metadata Table')
            st.success(f'Saved Taxon Table as: {to_h5_path}')
        else:
            to_excel_path = st.session_state['active_project_path'] / 'TaXon_tables' / str(st.session_state['taxon_table_creation_name'] + '_taxon_table.xlsx')
            with pd.ExcelWriter(to_excel_path, engine="xlsxwriter") as writer:
                merged_df.to_excel(writer, sheet_name="Taxon Table", index=False)
                metadata_df.to_excel(writer, sheet_name="Metadata Table", index=False)
            st.success(f'Saved Taxon Table as: {to_excel_path}')

    else:
        expected_columns = ["id", "phylum", "class", "order", "family", "genus", "species", "pct_identity", "status", "records", "records_ratio", "selected_level", "BIN", "flags"]

        for col in expected_columns:
            if col not in taxonomy_table_df.columns:
                st.error(f'Could not find the column "{col}" in the Taxonomy Table!')
                return

        # check if IDs match
        hashes = sorted(read_table_df['hash'].values.tolist())
        unique_IDs = sorted(taxonomy_table_df['id'].values.tolist())
        if hashes != unique_IDs:
            st.error(f'The hashes between the tables do not match!')
            return

        # Create "Taxon Table" sheet
        merged_df = (taxonomy_table_df.merge(
            read_table_df,
            left_on="id",
            right_on="hash",
            how="inner").drop(columns=["hash"]))
        merged_df.rename(columns={"id": "Hash"}, inplace=True)
        merged_df.rename(columns={"sequence": "Seq"}, inplace=True)
        merged_df.rename(columns={"pct_identity": "Similarity"}, inplace=True)
        merged_df.rename(columns={"status": "Status"}, inplace=True)
        merged_df.rename(columns={"records_ratio": "Records ratio"}, inplace=True)
        merged_df.rename(columns={"selected_level": "Selected level"}, inplace=True)
        merged_df.rename(columns={"flags": "Flags"}, inplace=True)
        merged_df.rename(columns={"phylum": "Phylum"}, inplace=True)
        merged_df.rename(columns={"class": "Class"}, inplace=True)
        merged_df.rename(columns={"order": "Order"}, inplace=True)
        merged_df.rename(columns={"family": "Family"}, inplace=True)
        merged_df.rename(columns={"genus": "Genus"}, inplace=True)
        merged_df.rename(columns={"species": "Species"}, inplace=True)
        merged_df.insert(merged_df.columns.get_loc("Hash") + 1, "Kingdom", "")

        # Create "Metadata Table" sheet
        samples = merged_df.columns.tolist()[merged_df.columns.tolist().index('Seq') + 1:]
        metadata_df = pd.DataFrame([[i] + i.split('_') for i in samples])
        metadata_df.rename(columns={0: "Samples"}, inplace=True)
        metadata_df.insert(loc=1, column="Date", value="")
        metadata_df.insert(loc=1, column="Longitude", value="")
        metadata_df.insert(loc=1, column="Latitude", value="")

        # Write table
        if st.session_state['taxon_table_export_format'] == '.h5':
            to_h5_path = st.session_state['active_project_path'] / 'TaXon_tables' / str(st.session_state['taxon_table_creation_name'] + '_taxon_table.h5')
            merged_df.to_hdf(to_h5_path, key='Taxon Table')
            metadata_df.to_hdf(to_h5_path, key='Metadata Table')
            st.success(f'Saved Taxon Table as: {to_h5_path}')
        else:
            to_excel_path = st.session_state['active_project_path'] / 'TaXon_tables' / str(st.session_state['taxon_table_creation_name'] + '_taxon_table.xlsx')
            with pd.ExcelWriter(to_excel_path, engine="xlsxwriter") as writer:
                merged_df.to_excel(writer, sheet_name="Taxon Table", index=False)
                metadata_df.to_excel(writer, sheet_name="Metadata Table", index=False)
            st.success(f'Saved Taxon Table as: {to_excel_path}')

    # Optional: Python script (Settings -> "Export Python scripts")
    if st.session_state['TTT_export_scripts']:
        new_table_name = st.session_state['taxon_table_creation_name'] + '_taxon_table'
        folder = st.session_state['active_project_path'] / 'Table_processing' / new_table_name
        os.makedirs(folder, exist_ok=True)
        values = {'read_table_file': str(Path(selected_read_table).resolve()), 'taxonomy_table_file': str(Path(selected_taxonomy_table).resolve()),
                  'taxonomy_format': st.session_state['taxonomy_table_import_format'],
                  'output_file': str((st.session_state['active_project_path'] / 'TaXon_tables' / f'{new_table_name}.xlsx').resolve())}
        with open(folder / f'{new_table_name}.py', 'w', encoding='utf-8') as f:
            f.write(ttt_scripts.build_script('create_taxon_table', values))
        st.success(f'Saved Python script: {new_table_name}.py')

########################################################################################################################
# Tutorial

@st.cache_data(show_spinner=False)
def read_example_tables():
    path_to_ttt = Path(__file__).resolve().parent
    read_table_df = pd.read_excel(path_to_ttt / 'read_table_example.xlsx').fillna('')
    taxonomy_table_df = pd.read_excel(path_to_ttt / 'taxonomy_table_example.xlsx').fillna('').round(5)
    return read_table_df, taxonomy_table_df

def TTTutorial():

    st.markdown(
        """
        This short tutorial will guide you through your first steps in **TaxonTableTools2**.
        Follow the steps below to set up and analyze your first project.
        """
    )

    st.markdown("### 1️⃣ Create or Select a Project")

    st.markdown(
        """
        - Enter the path to your **TTT projects directory** in the sidebar ("📂 Working directory").
        - TTT2 will automatically create a folder called **`TTT_projects`**.
        - Select your project in the sidebar (or create a new one).
        - Click **"📂 Open folder"** to access the project folder (and **"🔄 Refresh"** after copying new files into it).

        Each project contains two subfolders:
        - 📂 `Import`
        - 📂 `TaXon_tables`
        """
    )

    st.markdown("### 2️⃣ Import Your Data")

    st.markdown(
        """
        Copy your:
        - **Read Table**
        - **Taxonomy Table**

        into the `Import` folder.

        Supported formats:
        - `.xlsx`
        - `.parquet.snappy`
        """
    )

    read_table_df, taxonomy_table_df = read_example_tables()

    with st.expander("Example: Read Table"):
        st.dataframe(read_table_df)

    with st.expander("Example: Taxonomy Table"):
        st.dataframe(taxonomy_table_df)

    st.markdown("### 3️⃣ Create a Taxon Table")

    st.markdown(
        """
        Go to the page **"🧬 Create Taxon Table"**:
        - Select your Read Table
        - Select your Taxonomy Table
        - Choose the correct file formats

        TTT2 will automatically merge them into a new **Taxon Table**.

        All Taxon Tables are stored in:
        📂 `TaXon_tables`
        """
    )

    st.markdown("### 4️⃣ Load and Process Tables")

    st.markdown(
        """
        - Select a table in the sidebar and click **"📥 Load Table"**.

        On the page **"🛠️ Table Processing"**, you can perform:
        - Replicate merging
        - Negative control subtraction
        - Additional preprocessing steps

        Each processing step creates a new Taxon Table version.
        Click **"📥 Continue with ..."** (or load it in the sidebar) to continue working with the new table.
        """
    )

    st.markdown("### 5️⃣ Create and Export Plots")

    st.markdown(
        """
        - All visualization modules automatically save plots:
            - as `.pdf`
            - as interactive `.html`

        - The data underlying each plot is also exported as a separate table.
        - Plot appearance (fonts, colors, layout) can be customized on the page **"⚙️ Settings"**.
        """
    )

    st.info(
        "⚠️ TaxonTableTools2 is still under active development. "
        "Please verify your results carefully and report any unexpected behaviour or bugs."
    )

########################################################################################################################
# Basic Stats

def basic_stats_reads():

    """ Calculate the number of reads per sample """
    samples = st.session_state['df_samples']
    df_taxon_table = st.session_state['df_taxon_table']
    y_values = df_taxon_table[samples].sum().to_dict()
    y_values = dict(sorted(y_values.items(), reverse=True, key=lambda item: item[1]))
    x_values = list(y_values.keys())

    max_reads = max(y_values.values())
    min_reads = min(y_values.values())
    avg_reads = round(statistics.mean(y_values.values()), 2)
    try:
        stdev = round(statistics.stdev(y_values.values()), 2)
    except:
        stdev = 0

    fig = go.Figure()
    fig = fig.add_trace(go.Bar(marker_color=st.session_state['TTT_color1'], x=x_values,y=list(y_values.values())))
    fig.update_yaxes(title='Reads', title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))
    fig.update_xaxes(title='Samples', title_font=dict(size=st.session_state['TTT_fontsize']), showticklabels=False, tickfont=dict(size=st.session_state['TTT_fontsize']))
    fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], title='Distribution of Reads')

    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    st.write(
        f"Max: {max_reads:,.0f} | "
        f"Min: {min_reads:,.0f} | "
        f"Mean: {avg_reads:,.2f} | "
        f"SD: {stdev:,.2f}"
    )

def basic_stats_OTUs():

    """ Calculate the number of OTUs per sample """
    samples = st.session_state['df_samples']
    df_taxon_table = st.session_state['df_taxon_table']
    y_values = (df_taxon_table[samples] != 0).sum().to_dict()
    y_values = dict(sorted(y_values.items(), reverse=True, key=lambda item: item[1]))
    x_values = list(y_values.keys())

    max_OTUs, min_OTUs, avg_OTUs = max(y_values.values()), min(y_values.values()), round(statistics.mean(y_values.values()), 2)

    fig = go.Figure()
    fig = fig.add_trace(go.Bar(marker_color=st.session_state['TTT_color1'], x=x_values, y=list(y_values.values())))
    fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], title=f'Distribution of {st.session_state["TTT_hash"]}')
    fig.update_yaxes(title = st.session_state['TTT_hash'], title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))
    fig.update_xaxes(title='Samples', title_font=dict(size=st.session_state['TTT_fontsize']), showticklabels=False, tickfont=dict(size=st.session_state['TTT_fontsize']))

    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    st.write(
        f"Max: {max_OTUs:,.0f} | "
        f"Min: {min_OTUs:,.0f} | "
        f"Mean: {avg_OTUs:,.2f}"
    )

def top_n_taxa_plot(n=15):
    df_taxon_table = st.session_state['df_taxon_table']
    samples = st.session_state['df_samples']

    # Get top-N taxa
    df_species = df_taxon_table[df_taxon_table['Species'] != '']
    all_species = df_species['Species'].unique().tolist()
    # occurrence = number of samples in which a species was detected
    species_occurrence = (df_species.groupby('Species')[samples].sum() != 0).sum(axis=1)
    species_occurrence_dict = species_occurrence.sort_values(ascending=False).to_dict()

    # Plotly bar chart
    x_values = [f'<i>{i}</i>' for i in list(species_occurrence_dict.keys())[:n]]
    fig = go.Figure()
    fig.add_trace(go.Bar(
        x=x_values,  # Taxon names on x-axis
        y=list(species_occurrence_dict.values())[:n],
        marker_color=st.session_state['TTT_color1'],
        text=x_values,
        textangle=-90
    ))

    fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], title=f'Top {n} Species')
    fig.update_yaxes(title = 'Occurrence', title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))
    fig.update_xaxes(title_font=dict(size=st.session_state['TTT_fontsize']), showticklabels=False, title='Species', tickfont=dict(size=st.session_state['TTT_fontsize']*0.6))

    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    st.write(f'{len(all_species)} species across {len(samples)} samples')

def tax_res_plot():
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    taxa_cols = st.session_state['taxa_cols']
    color = st.session_state['TTT_color1']

    y_values = []
    for taxon in taxa_cols:
        n_taxa = len([i for i in df_taxon_table[taxon].unique() if i != ''])
        y_values.append(n_taxa)

    fig = go.Figure()
    fig = fig.add_trace(go.Bar(x=taxa_cols, y=y_values, text=y_values, textposition='outside', cliponaxis=False, marker=dict(color=color)))
    fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], title=f'Taxonomic resolution')
    fig.update_yaxes(title = "Taxa", title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))
    fig.update_xaxes(title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))

    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    st.write(f'{sum(y_values):,.0f} total taxa')

def collect_sample_stats():
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_samples = st.session_state['df_samples']

    ## information about the table
    n_OTUs = len(df_taxon_table['Hash'])
    n_kingdoms = len(set([i for i in df_taxon_table['Kingdom'].values.tolist() if i != '']))
    n_phyla = len(set([i for i in df_taxon_table['Phylum'].values.tolist() if i != '']))
    n_classes = len(set([i for i in df_taxon_table['Class'].values.tolist() if i != '']))
    n_orders = len(set([i for i in df_taxon_table['Order'].values.tolist() if i != '']))
    n_families = len(set([i for i in df_taxon_table['Family'].values.tolist() if i != '']))
    n_genera = len(set([i for i in df_taxon_table['Genus'].values.tolist() if i != '']))
    n_species = len(set([i for i in df_taxon_table['Species'].values.tolist() if i != '']))
    n_reads = df_taxon_table[df_samples].sum().sum()
    first_row = [n_OTUs, n_kingdoms, n_phyla, n_classes, n_orders, n_families, n_genera, n_species, n_reads]

    samples_info_list = []
    presence = df_taxon_table[df_samples].values != 0
    for i, sample in enumerate(stqdm(df_samples, desc='Calculating sample statistics')):
        sub_df = df_taxon_table.loc[presence[:, i], ['Hash', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']]
        row = [sample, len(sub_df)]
        for taxon in ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']:
            row.append(sub_df.loc[sub_df[taxon] != '', taxon].nunique())
        row.append(df_taxon_table[sample].sum())
        samples_info_list.append(row)

    sample_stats_df = pd.DataFrame(samples_info_list,
                                   columns=['Samples', 'Hash', 'Kingdoms', 'Phyla', 'Classes', 'Orders', 'Families', 'Genera', 'Species', 'Reads'])

    # Calculate the mean for each numeric column
    averages = sample_stats_df.select_dtypes(include=[np.number]).mean()
    # Append the averages to the DataFrame using pandas.concat
    sample_stats_df = pd.concat([pd.DataFrame(averages).T, sample_stats_df], ignore_index=True)
    # Set the 'Samples' column of the first row to 'Average'
    sample_stats_df.loc[0, 'Samples'] = 'Average'
    # Replace the index with the 'Samples' column
    sample_stats_df.set_index('Samples', inplace=True)

    # Function to format numbers
    def format_numbers(row):
        if row.name == 'Average':
            return row.round(2).astype(str)
        else:
            return row.astype(int).astype(str)

    # Apply the function to each row
    sample_stats_df = sample_stats_df.apply(format_numbers, axis=1)

    # Insert Dataset information
    # (the index is set as a whole - changing single index values is not allowed in pandas 3)
    sample_stats_df = pd.concat(
        [pd.DataFrame([first_row], columns=sample_stats_df.columns, index=['Dataset']), sample_stats_df],
        ignore_index=False)

    st.dataframe(sample_stats_df)

########################################################################################################################
# Table Processing

def sum_if_less_than_X_zeros(row, cutoff):
    if (row != 0).sum() < cutoff:
        return 0
    else:
        return row.sum()

def replicate_merging():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    cutoff_value = st.session_state['cutoff_value']
    missing_mode = st.session_state['missing_replicates_handling']
    suffixes = st.session_state['suffixes']
    df_samples = st.session_state['df_samples']

    # --- derive unique clean sample names ---
    clean_samples = sorted({s.rsplit('_', 1)[0] for s in df_samples})

    # Expected replicate structure
    expected = {
        s: [f"{s}_{suffix}" for suffix in suffixes]
        for s in clean_samples
    }

    # --- detect incomplete replicate groups ---
    incomplete = {
        s: reps for s, reps in expected.items()
        if not all(r in df_taxon_table.columns for r in reps)
    }

    if incomplete:
        st.warning(f"{len(incomplete)} sample(s) have missing replicates.")

        if missing_mode == "Remove":
            cols_to_remove = [
                r for reps in incomplete.values()
                for r in reps if r in df_taxon_table.columns
            ]
            df_taxon_table.drop(columns=cols_to_remove, inplace=True)

    # --- merge complete replicate groups ---
    replicate_cols_to_drop = []
    merged_columns = {}

    for s, reps in stqdm(expected.items(), total=len(expected), desc='Merging replicates'):

        # Skip incomplete if we keep them
        if s in incomplete and missing_mode != "Remove":
            continue

        existing_reps = [r for r in reps if r in df_taxon_table.columns]
        if not existing_reps:
            continue

        sub_df = df_taxon_table[existing_reps]

        # Sum the replicates, but only keep reads of hashes that are present in >= cutoff replicates
        # (vectorised version of sum_if_less_than_X_zeros -> much faster)
        n_present = (sub_df != 0).sum(axis=1)
        merged_reads = sub_df.sum(axis=1).where(n_present >= cutoff_value, 0)

        merged_columns[s] = merged_reads
        replicate_cols_to_drop.extend(existing_reps)

    # Drop replicate columns and add merged columns
    df_taxon_table = df_taxon_table.drop(columns=replicate_cols_to_drop)
    df_taxon_table = pd.concat([df_taxon_table, pd.DataFrame(merged_columns)], axis=1)

    # --- rebuild metadata based on actual remaining columns (keep the metadata of the first replicate) ---
    seq_loc = df_taxon_table.columns.get_loc('Seq')
    final_samples = df_taxon_table.columns[seq_loc + 1:].tolist()

    df_metadata_table = st.session_state['df_metadata_table'].copy()
    replicate_to_sample = {r: s for s, reps in expected.items() if s in merged_columns for r in reps}
    df_metadata_table['Samples'] = [replicate_to_sample.get(i, i) for i in df_metadata_table['Samples']]
    df_metadata_table = df_metadata_table.drop_duplicates(subset='Samples', keep='first')
    df_metadata_table = df_metadata_table.set_index('Samples').reindex(final_samples).fillna('').reset_index()

    # --- export ---
    output_file = export_taxon_table(
        table_display_name,
        df_taxon_table,
        df_metadata_table,
        "merged",
        st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, f'Replicates of {len(merged_columns)} samples were merged.')
    export_processing_script(output_file, 'replicate_merging', {'suffixes': list(suffixes), 'min_replicates': cutoff_value, 'missing_replicates': missing_mode})

def NC_subtraction():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    df_NC_samples = st.session_state['df_NC_samples']
    NC_handling = st.session_state['NC_handling']
    df_samples = st.session_state['df_samples']
    field_samples = [i for i in df_samples if i not in df_NC_samples] # keep the original sample order

    # --- Safety check ---
    if not df_NC_samples:
        st.warning("No negative controls selected.")
        return

    # --- Compute subtraction values per row ---
    if NC_handling == 'Subtract Sum':
        subtract_values = df_taxon_table[df_NC_samples].sum(axis=1)

    elif NC_handling == 'Subtract Max':
        subtract_values = df_taxon_table[df_NC_samples].max(axis=1)

    elif NC_handling == 'Subtract Mean':
        subtract_values = df_taxon_table[df_NC_samples].mean(axis=1)

    else: # 'Remove ESVs/OTUs/...'
        # Remove rows where any NC has > 0 reads
        mask = df_taxon_table[df_NC_samples].sum(axis=1) == 0
        df_taxon_table = df_taxon_table.loc[mask]
        subtract_values = None

    # Subtract row-wise from field samples
    if subtract_values is not None:
        df_taxon_table[field_samples] = (df_taxon_table[field_samples].sub(subtract_values, axis=0).clip(lower=0))

    # Drop NCs
    df_taxon_table = df_taxon_table.drop(columns=df_NC_samples, errors="ignore")

    # Keep the metadata of the field samples
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(field_samples)]

    # Export
    suffix = "NCsub"
    output_file = export_taxon_table(
        table_display_name,
        df_taxon_table,
        df_metadata_table,
        suffix, st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, f'{len(df_NC_samples)} negative controls were processed ({NC_handling}).')
    export_processing_script(output_file, 'nc_subtraction', {'negative_controls': list(df_NC_samples), 'handling': NC_handling})

def before_after_comparison():
    import pandas as pd
    import plotly.graph_objs as go
    from plotly.subplots import make_subplots
    import numpy as np

    df1 = pd.read_excel('/Users/tillmacher/Desktop/TTT_projects/AA_test/est/Lippe_eRNA_tele02_taxon_table.xlsx').fillna('')
    df2 = pd.read_excel('/Users/tillmacher/Desktop/TTT_projects/AA_test/est/Lippe_eRNA_tele02_taxon_table_cons.xlsx').fillna('')

    seq_loc = df1.columns.get_loc('seq')
    df_samples = df1.columns.tolist()[seq_loc+1:]
    clean_samples = sorted({s.rsplit('_', 1)[0] for s in df_samples})

    fig = make_subplots(cols=2, rows=3, shared_xaxes=True, subplot_titles=['A)', 'B)', 'C)', 'D)', 'E)', 'F)'])

    ####################################################################################################################
    # Reads
    y1_values, y2_values = [], []
    replicate_suffixes = ['A', 'B']
    for sample in clean_samples:
        sample_replicates = [f'{sample}_{i}' for i in replicate_suffixes]
        y1 = df1[sample_replicates].sum(axis=0).sum()
        y2 = df2[sample].sum()
        y1_values.append(y1)
        y2_values.append(y2)
    fig.add_trace(go.Box(y=y1_values, name='0', boxpoints='all'), row=1, col=1)
    fig.add_trace(go.Box(y=y2_values, name='1', boxpoints='all'), row=1, col=1)
    d_values = {sample:i - j for sample,i, j in zip(clean_samples, y1_values, y2_values)}
    d_values = dict(sorted(d_values.items(), key=lambda item: item[1]))
    d_avg = np.mean(list(d_values.values()))
    fig.add_trace(go.Bar(y=list(d_values.values()), x=clean_samples), row=1, col=2)
    fig.add_hline(y=d_avg, line_width=3, fillcolor='grey', row=1, col=2)
    fig.add_annotation(x=0.4, y=0.8, xref="x2 domain", yref="y2 domain", xanchor="right", yanchor="top", text=f"⌀ {d_avg:.2f} discarded reads", showarrow=False)
    fig.update_yaxes(title='Reads', row=1, col=1)

    ####################################################################################################################
    # ESVs
    y1_values, y2_values = [], []
    replicate_suffixes = ['A', 'B']
    for sample in clean_samples:
        sample_replicates = [f'{sample}_{i}' for i in replicate_suffixes]
        y1 = (df1[sample_replicates].sum(axis=1) != 0).sum()
        y2 = (df2[sample] != 0).sum()
        y1_values.append(y1)
        y2_values.append(y2)
    fig.add_trace(go.Box(y=y1_values, name='0', boxpoints='all'), row=2, col=1)
    fig.add_trace(go.Box(y=y2_values, name='1', boxpoints='all'), row=2, col=1)
    d_values = {sample:i - j for sample,i, j in zip(clean_samples, y1_values, y2_values)}
    d_values = dict(sorted(d_values.items(), key=lambda item: item[1]))
    d_avg = np.mean(list(d_values.values()))
    fig.add_trace(go.Bar(y=list(d_values.values()), x=clean_samples), row=2, col=2)
    fig.add_hline(y=d_avg, line_width=3, fillcolor='grey', row=2, col=2)
    fig.add_annotation(x=0.4, y=0.8, xref="x4 domain", yref="y4 domain", xanchor="right", yanchor="top", text=f"⌀ {d_avg:.2f} discarded ESVs", showarrow=False)
    fig.update_yaxes(title='ESVs', row=2, col=1)

    ####################################################################################################################
    # Species
    y1_values, y2_values = [], []
    df1_species = df1[df1['Species'] != '']
    df2_species = df2[df2['Species'] != '']
    replicate_suffixes = ['A', 'B']
    for sample in clean_samples:
        sample_replicates = [f'{sample}_{i}' for i in replicate_suffixes]
        y1 = df1_species[df1_species[sample_replicates].sum(axis=1) != 0]['Species'].nunique()
        y2 = df2_species[df2_species[sample] != 0]['Species'].nunique()
        y1_values.append(y1)
        y2_values.append(y2)
    fig.add_trace(go.Box(y=y1_values, name='0', boxpoints='all'), row=3, col=1)
    fig.add_trace(go.Box(y=y2_values, name='1', boxpoints='all'), row=3, col=1)
    d_values = {sample:i - j for sample,i, j in zip(clean_samples, y1_values, y2_values)}
    d_values = dict(sorted(d_values.items(), key=lambda item: item[1]))
    d_avg = np.mean(list(d_values.values()))
    fig.add_trace(go.Bar(y=list(d_values.values()), x=clean_samples), row=3, col=2)
    fig.add_hline(y=d_avg, line_width=3, fillcolor='grey', row=3, col=2)
    fig.add_annotation(x=0.4, y=0.8, xref="x6 domain", yref="y6 domain", xanchor="right", yanchor="top", text=f"⌀ {d_avg:.2f} discarded species", showarrow=False)
    fig.update_yaxes(title='Species', row=3, col=1)

    fig.update_xaxes(dtick='linear')
    fig.update_yaxes(rangemode='tozero')
    fig.update_layout(template='simple_white', showlegend=False)
    fig.show()

def read_based_filter():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_samples = st.session_state['df_samples']

    read_filter = st.session_state['read_filter'] # absolute or relative
    read_filter_mode = st.session_state['read_filter_mode'] # col or row
    read_filter_value = st.session_state['read_filter_value'] # threshold value, can be absolute or relative reads (0-100)

    df = df_taxon_table.copy()
    if read_filter == 'Absolute Reads':
        # Set values below threshold to zero (per sample column)
        df[df_samples] = df[df_samples].where(df[df_samples] >= read_filter_value, 0)
    elif read_filter == 'Relative Reads' and 'column' in read_filter_mode:
        # Convert to relative abundance per column
        col_sums = df[df_samples].sum(axis=0)
        rel_df = df[df_samples].div(col_sums, axis=1) * 100
        df[df_samples] = df[df_samples].where(rel_df >= read_filter_value, 0)
    elif read_filter == 'Relative Reads' and 'row' in read_filter_mode:
        # Relative abundance per row (across all samples)
        total_reads = df[df_samples].sum().sum()
        row_rel = df[df_samples].sum(axis=1) / total_reads * 100
        df = df.loc[row_rel >= read_filter_value]

    # Export
    df_taxon_table = df.copy()
    suffix = "read-filter"
    output_file = export_taxon_table(
        table_display_name,
        df_taxon_table,
        st.session_state['df_metadata_table'],
        suffix, st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, 'Table was filtered according to the read threshold.')
    export_processing_script(output_file, 'read_filter', {'filter_type': read_filter, 'filter_mode': read_filter_mode, 'threshold': read_filter_value})

def read_based_normalisation():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    sub_sample_size = int(st.session_state['sub_sample_size'])

    df = df_taxon_table.copy()
    rng = np.random.default_rng()
    n_too_small = 0

    for sample in df_samples:
        reads = df[sample].to_numpy().astype(np.int64)
        total_reads = reads.sum()

        if sub_sample_size <= total_reads:
            # Random subsample of reads without replacement
            # (same result as expanding all reads into a list and drawing from it, but much faster and memory-friendly)
            df[sample] = rng.multivariate_hypergeometric(reads, sub_sample_size)
        else:
            # Keep original reads if too few
            n_too_small += 1

    if n_too_small != 0:
        st.warning(f'{n_too_small} sample(s) have fewer reads than the sub-sample size and were kept unchanged.')

    # Export
    suffix = "norm"
    output_file = export_taxon_table(
        table_display_name,
        df,
        df_metadata_table,
        suffix, st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, f"Table was normalised (sub-sample size = {sub_sample_size:,} reads).")
    export_processing_script(output_file, 'normalisation', {'sub_sample_size': sub_sample_size})

def taxonomic_filter():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    taxon_filter_suffix = st.session_state['taxon_filter_suffix']
    taxon_select = st.session_state['taxon_select'] # taxonomic level
    selected_taxa = st.session_state['selected_taxa'] # list of taxa
    taxon_filter_action = st.session_state['taxon_filter_action']
    min_similarity = st.session_state['taxon_filter_similarity'] # None = no threshold
    max_evalue = st.session_state['taxon_filter_evalue'] # None = no threshold
    evalue_col = st.session_state['taxon_filter_evalue_col'] # None if the table has no e-value column

    if len(selected_taxa) == 0:
        st.warning('Please select at least one taxon!')
        return

    # filter table
    if taxon_filter_action == 'Keep': # and remove the rest
        df = df_taxon_table.copy()
        df_filtered = df[df[taxon_select].isin(selected_taxa)]
    elif taxon_filter_action == 'Remove':
        df = df_taxon_table.copy()
        df_filtered = df[~df[taxon_select].isin(selected_taxa)]

    # Similarity threshold: remove hits below the minimum similarity
    if min_similarity is not None:
        similarity = pd.to_numeric(df_filtered['Similarity'], errors='coerce')
        df_filtered = df_filtered[similarity >= min_similarity]

    # E-value threshold: remove hits above the maximum e-value
    if max_evalue is not None and evalue_col is not None:
        evalue = pd.to_numeric(df_filtered[evalue_col], errors='coerce')
        df_filtered = df_filtered[evalue <= max_evalue]

    # Export
    output_file = export_taxon_table(
        table_display_name,
        df_filtered,
        st.session_state['df_metadata_table'],
        taxon_filter_suffix, st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, f'Table was filtered according to {len(selected_taxa)} selected taxa ({taxon_filter_action}): {len(df_taxon_table)} → {len(df_filtered)} {st.session_state["TTT_hash"]}.')
    export_processing_script(output_file, 'taxonomic_filter', {'taxon_level': taxon_select, 'selected_taxa': list(selected_taxa), 'action': taxon_filter_action,
                                                           'min_similarity': min_similarity, 'max_evalue': max_evalue, 'evalue_column': evalue_col})

def sample_filter():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    sample_filter_suffix = st.session_state['sample_filter_suffix']
    sample_filter_action = st.session_state['sample_filter_action']
    samples_to_filter = st.session_state['samples_to_filter']

    if len(samples_to_filter) == 0:
        st.warning('Please select at least one sample!')
        return

    # filter table
    df = df_taxon_table.copy()
    seq_loc = df.columns.tolist().index('Seq')
    keep_cols = df.columns.tolist()[:seq_loc+1]

    if sample_filter_action == 'Keep': # and remove the rest
        keepers = keep_cols + samples_to_filter
        df_filtered = df[keepers]
    elif sample_filter_action == 'Remove': # and keep the rest
        keepers = [i for i in st.session_state['df_samples'] if i not in samples_to_filter] # keep the sample order
        df_filtered = df[keep_cols + keepers]

    # Update Metadata Table
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(keepers)]

    # Export
    output_file = export_taxon_table(
        table_display_name,
        df_filtered,
        df_metadata_table,
        sample_filter_suffix, st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, f'Table was filtered according to {len(samples_to_filter)} selected samples ({sample_filter_action}).')
    export_processing_script(output_file, 'sample_filter', {'selected_samples': list(samples_to_filter), 'action': sample_filter_action})

def empty_sample_remove():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    lc_threshold = st.session_state['lc_threshold']

    reads_total = df_taxon_table[df_samples].sum()
    remove_samples = reads_total[reads_total <= lc_threshold].index.tolist()

    if remove_samples == []:
        st.info('No Samples to Remove!')
        return
    else:
        out_df1 = df_taxon_table.copy()
        out_df1 = out_df1.drop(columns=remove_samples)
        out_df2 = df_metadata_table.copy()
        out_df2 = out_df2[~out_df2['Samples'].isin(remove_samples)]
        output_file = export_taxon_table(table_display_name, out_df1, out_df2, f'min_{lc_threshold}', st.session_state['TTT_tableformat'])
        new_table_message(output_file, f'Removed {len(remove_samples)} sample(s) with <= {lc_threshold} reads.')
        export_processing_script(output_file, 'empty_sample_removal', {'min_reads': lc_threshold})

def trait_filter():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    trait_filter_suffix = st.session_state['trait_filter_suffix']
    selected_trait = st.session_state['selected_trait'] # taxonomic level
    selected_trait_values = st.session_state['selected_trait_values'] # list of taxa
    trait_filter_action = st.session_state['trait_filter_action']

    if selected_trait is None:
        st.warning('Please select a trait!')
        return

    if st.session_state['trait_type'] == 'string':
        # filter table
        df = df_taxon_table.copy()
        if trait_filter_action == 'Keep': # and remove the rest
            df_filtered = df[df[selected_trait].astype(str).isin(selected_trait_values)]
        elif trait_filter_action == 'Remove':
            df_filtered = df[~df[selected_trait].astype(str).isin(selected_trait_values)]
    else:
        # filter table
        df = df_taxon_table.copy()
        trait_values = pd.to_numeric(df[selected_trait], errors='coerce')
        if trait_filter_action == 'Keep': # and remove the rest
            df_filtered = df[trait_values >= selected_trait_values]
        elif trait_filter_action == 'Remove':
            df_filtered = df[~(trait_values >= selected_trait_values)]

    # Export
    output_file = export_taxon_table(
        table_display_name,
        df_filtered,
        st.session_state['df_metadata_table'],
        trait_filter_suffix, st.session_state['TTT_tableformat']
    )

    new_table_message(output_file, f'Table was filtered according to the trait "{selected_trait}".')
    trait_values = list(selected_trait_values) if st.session_state['trait_type'] == 'string' else selected_trait_values
    export_processing_script(output_file, 'trait_filter', {'trait': selected_trait, 'trait_type': st.session_state['trait_type'], 'trait_values': trait_values, 'action': trait_filter_action})

########################################################################################################################
# Table conversion

def merge_taxon_tables():

    # General
    TTT_hash = st.session_state['TTT_hash']

    # Load second table
    df2_taxon_table_file = st.session_state['df2_taxon_table_file']

    if df2_taxon_table_file is None:
        st.warning('Please provide a second Taxon Table first!')
        return
    elif str(df2_taxon_table_file.name).endswith('.xlsx'):
        df2_taxon_table = pd.read_excel(df2_taxon_table_file, sheet_name='Taxon Table').fillna('')
        df2_metadata_table = pd.read_excel(df2_taxon_table_file, sheet_name='Metadata Table').fillna('')
    else:
        st.warning('Please provide a table in .xlsx format!')
        return

    # Load first table
    df1_taxon_table = st.session_state['df_taxon_table']
    df1_metadata_table = st.session_state['df_metadata_table']
    df1_samples = st.session_state['df_samples']
    table_display_name = st.session_state['table_display_name']
    table_merge_suffix = st.session_state['table_merge_suffix']

    # Identify column structure
    species_loc1 = df1_taxon_table.columns.get_loc('Species')
    seq_loc1 = df1_taxon_table.columns.get_loc('Seq')
    trait_cols1 = list(df1_taxon_table.columns[species_loc1+2:seq_loc1])
    taxonomy_cols = list(df1_taxon_table.columns[:species_loc1+2]) # Hash, Kingdom ... Species, Similarity

    species_loc2 = df2_taxon_table.columns.get_loc('Species')
    seq_loc2 = df2_taxon_table.columns.get_loc('Seq')
    trait_cols2 = list(df2_taxon_table.columns[species_loc2+2:seq_loc2])
    df2_samples = df2_taxon_table.columns[seq_loc2+1:].tolist()

    ## calculate shared traits (keep the order of table 1)
    shared_traits = [i for i in trait_cols1 if i in trait_cols2]

    if len(set(df1_samples) & set(df2_samples)) != 0:
        st.error('Error: Cannot merge tables with overlapping sample names!')
        return

    ## Collect some stats
    ESVs_1 = set(df1_taxon_table['Hash'])
    ESVs_2 = set(df2_taxon_table['Hash'])
    a_only = len(ESVs_1 - ESVs_2)
    shared = len(ESVs_1 & ESVs_2)
    b_only = len(ESVs_2 - ESVs_1)
    total = a_only + shared + b_only
    all_hashes = sorted(ESVs_1 | ESVs_2)

    st.markdown(f"""
    **Shared {TTT_hash}:** {shared}  
    **Original exclusive {TTT_hash}:** {a_only}  
    **Added exclusive {TTT_hash}:** {b_only}  
    **Total {TTT_hash}:** {total}
    """)

    ## Taxonomy + shared traits + sequence of both tables (one row per hash)
    info_cols = taxonomy_cols + shared_traits + ['Seq']
    info1 = df1_taxon_table[info_cols].set_index('Hash').reindex(all_hashes)
    info2 = df2_taxon_table[info_cols].set_index('Hash').reindex(all_hashes)

    ## Case 1: Present in both datasets: select the taxonomy with the higher similarity
    ## Case 2/3: Present in only one dataset: take the taxonomy of that dataset
    in_1 = info1.index.isin(list(ESVs_1))
    in_2 = info2.index.isin(list(ESVs_2))
    similarity1 = pd.to_numeric(info1['Similarity'], errors='coerce').fillna(0)
    similarity2 = pd.to_numeric(info2['Similarity'], errors='coerce').fillna(0)
    use_table2 = (~in_1) | (in_1 & in_2 & (similarity2 > similarity1))
    merged_info = info1.copy()
    merged_info.loc[use_table2] = info2.loc[use_table2]

    ## Mark the origin of each hash
    merge_status = np.where(in_1 & in_2, 'Shared', np.where(in_1, 'Original', 'Added'))
    merged_info.insert(merged_info.columns.get_loc('Seq'), 'ESV merge', merge_status)

    ## Reads of both tables (missing hashes = 0 reads)
    reads1 = df1_taxon_table.set_index('Hash')[df1_samples].reindex(all_hashes).fillna(0)
    reads2 = df2_taxon_table.set_index('Hash')[df2_samples].reindex(all_hashes).fillna(0)

    merged_taxon_table_df = pd.concat([merged_info, reads1, reads2], axis=1).reset_index()
    merged_taxon_table_df = merged_taxon_table_df.rename(columns={'index': 'Hash'})

    ## the merged_df is the new Taxon Table
    ## now create the Metadata Table
    ## calculate shared metadata
    shared_metadata = [i for i in df1_metadata_table.columns.tolist() if i in df2_metadata_table.columns.tolist()]
    export_metadata_table_df = pd.concat([df1_metadata_table[shared_metadata], df2_metadata_table[shared_metadata]], ignore_index=True)
    export_metadata_table_df['ESV merge'] = ['Original'] * len(df1_metadata_table) + ['Added'] * len(df2_metadata_table)

    ## export df
    output_file = export_taxon_table(table_display_name, merged_taxon_table_df, export_metadata_table_df, table_merge_suffix, st.session_state['TTT_tableformat'])

    new_table_message(output_file, 'Tables were successfully merged!')
    # the second table was uploaded: only its file name is known (please adjust the path in the script)
    export_processing_script(output_file, 'merge_tables', {'second_table_file': str(df2_taxon_table_file.name)})

def simplify_table(save=True):

    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table']

    # Merge hashes with identical taxonomy (same function as used for the plots)
    collapsed_df = simple_taxon_table(df_taxon_table)

    if save == True:
        ## export the dataframe
        output_file = export_taxon_table(table_display_name, collapsed_df, df_metadata_table, 'simplified', st.session_state['TTT_tableformat'])
        new_table_message(output_file, f'Table was simplified: {len(df_taxon_table)} {st.session_state["TTT_hash"]} → {len(collapsed_df)} taxa.')
        export_processing_script(output_file, 'simplify_table', {})
    else:
        return collapsed_df

def add_traits_from_file():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    trait_import_df = st.session_state['trait_import_df'].copy()
    trait_import_taxon = st.session_state['trait_import_taxon']
    trait_cols = trait_import_df.columns.tolist()[1:]

    if trait_import_taxon not in st.session_state['taxa_cols']:
        st.error(f'Please choose a vaild taxon as first column: {", ".join(st.session_state["taxa_cols"])}')
        return

    # Only one row per taxon in the trait table (otherwise rows would be duplicated)
    trait_import_df = trait_import_df.drop_duplicates(subset=trait_import_taxon, keep='first').fillna('')

    # Existing traits with the same name are replaced
    df_taxon_table = df_taxon_table.drop(columns=[i for i in trait_cols if i in df_taxon_table.columns])

    # Merge first
    df_merged = df_taxon_table.merge(
        trait_import_df,
        how='left',
        left_on=trait_import_taxon,
        right_on=trait_import_taxon
    )

    # Reorder columns: all columns up to 'Seq', then traits, then 'Seq', then rest
    cols = df_merged.columns.tolist()
    seq_idx = cols.index('Seq')
    # Exclude traits already in the list
    new_cols = cols[:seq_idx] + trait_cols + ['Seq'] + [c for c in cols[seq_idx + 1:] if c not in trait_cols]
    df_merged = df_merged[new_cols]
    df_merged[trait_cols] = df_merged[trait_cols].fillna('')

    # Export
    export_taxon_table(
        table_display_name,
        df_merged,
        st.session_state['df_metadata_table'],
        '', st.session_state['TTT_tableformat']
    )
    st.session_state['df_taxon_table'] = df_merged.copy()
    species_loc = df_merged.columns.tolist().index('Species')
    st.session_state['df_traits_table'] = df_merged.columns.tolist()[species_loc+1:df_merged.columns.tolist().index('Seq')]
    st.success(f'{len(trait_cols)} trait(s) were added and the original table was updated!')
    # the trait file was uploaded: only its file name is known (please adjust the path in the script)
    trait_file_name = st.session_state['trait_import_table'].name if st.session_state.get('trait_import_table') is not None else 'traits.xlsx'
    export_processing_script(f'{table_display_name.stem}_traits_added', 'add_traits', {'trait_file': trait_file_name})

def sort_samples():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table']
    sorted_samples = [item[0] for item in df_metadata_table[['Samples']].values.tolist()]

    seq_loc = df_taxon_table.columns.tolist().index('Seq')
    new_col_sort = df_taxon_table.columns.tolist()[:seq_loc+1] + sorted_samples
    df_sorted = df_taxon_table[new_col_sort]

    # Export
    export_taxon_table(
        table_display_name,
        df_sorted,
        st.session_state['df_metadata_table'],
        '', st.session_state['TTT_tableformat']
    )
    st.session_state['df_taxon_table'] = df_sorted.copy()
    st.success(f'Samples were sorted and the original table was updated!')
    export_processing_script(f'{table_display_name.stem}_sorted', 'sort_samples', {})

def sample_rename():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    sample_rename_metadata = st.session_state['sample_rename_metadata']
    rename_dict = {i: str(j) for i, j in df_metadata_table[['Samples', sample_rename_metadata]].values.tolist()}

    # Check the new names
    new_names = list(rename_dict.values())
    if '' in new_names:
        st.error(f'Some samples have no value in "{sample_rename_metadata}". Please fill out all values first!')
        return
    if len(set(new_names)) != len(new_names):
        st.error(f'The values in "{sample_rename_metadata}" are not unique. Sample names must be unique!')
        return

    df_taxon_table = df_taxon_table.rename(columns=rename_dict)
    df_metadata_table['Old Sample Names'] = list(rename_dict.keys())
    df_metadata_table['Samples'] = list(rename_dict.values())

    # Export
    export_taxon_table(
        table_display_name,
        df_taxon_table,
        df_metadata_table,
        '', st.session_state['TTT_tableformat']
    )
    st.session_state['df_taxon_table'] = df_taxon_table.copy()
    st.session_state['df_metadata_table'] = df_metadata_table.copy()
    st.session_state['df_samples'] = df_metadata_table['Samples'].values.tolist()
    st.success(f'Samples were renamed and the original table was updated!')
    export_processing_script(f'{table_display_name.stem}_renamed', 'rename_samples', {'name_column': sample_rename_metadata})

def export_fasta():
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    hashes = df_taxon_table['Hash'].values.tolist()
    sequences = df_taxon_table['Seq'].values.tolist()

    output_folder = analysis_folder('FASTA')
    table_display_name = st.session_state['table_display_name']
    output_file = output_folder / f'{table_display_name.stem}_hashes.fasta'

    with open(output_file, 'w') as f:
        for header, seq in zip(hashes, sequences):
            f.write(f'>{header}\n')
            f.write(f'{seq}\n')

    st.success(f'Hashes were saved as .FASTA file!')
    export_analysis_script('FASTA', f'{table_display_name.stem}_hashes', 'export_fasta', {})

genetic_codes = {
    "Standard": 1,
    "Vertebrate Mitochondrial": 2,
    "Yeast Mitochondrial": 3,
    "Mold Protozoan and Coelenterate Mitochondrial and Mycoplasma/Spiroplasma": 4,
    "Invertebrate Mitochondrial": 5,
    "Ciliate Dasycladacean and Hexamita Nuclear": 6,
    "Echinoderm and Flatworm Mitochondrial": 9,
    "Euplotid Nuclear": 10,
    "Bacterial Archaeal and Plant Plastid": 11,
    "Alternative Yeast Nuclear": 12,
    "Ascidian Mitochondrial": 13,
    "Alternative Flatworm Mitochondrial": 14,
    "Chlorophycean Mitochondrial": 16,
    "Trematode Mitochondrial": 21,
    "Scenedesmus obliquus Mitochondrial": 22,
    "Thraustochytrium Mitochondrial": 23,
    "Rhabdopleuridae Mitochondrial": 24,
    "Candidate Division SR1 and Gracilibacteria": 25,
    "Pachysolen tannophilus Nuclear": 26,
    "Karyorelict Nuclear": 27
}

def count_clean_orfs(seq, codon_table_for_orf_check="Invertebrate Mitochondrial"):
    """
    Returns the number of reading frames (0,1,2) with zero stop codons (0-3).
    0 = no open reading frame was found.
    """

    try:
        codon_table_id = genetic_codes[codon_table_for_orf_check]
    except:
        codon_table_id = 1

    seq = seq.upper().replace(" ", "")
    stop_codons = set(CodonTable.unambiguous_dna_by_id[codon_table_id].stop_codons)

    # Check all three forward reading frames
    n_orfs = 0
    for frame in (0, 1, 2):
        count = 0
        for i in range(frame, len(seq) - 2, 3):
            if seq[i:i+3] in stop_codons:
                count += 1
        if count == 0:
            n_orfs += 1  # Found a reading frame with no stop codons

    return n_orfs

def orf_check():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    orf_codon_table = st.session_state['orf_codon_table']

    if CodonTable is None:
        st.error('The ORF check requires Biopython. Please install it in your TTT environment: pip install biopython')
        return

    # Check each sequence
    n_orfs = [count_clean_orfs(str(seq), orf_codon_table) for seq in df_taxon_table['Seq'].values.tolist()]
    orf_found = ['Yes' if i > 0 else 'No' for i in n_orfs]

    # Add the results as two new trait columns (before "Seq"); old results are replaced
    df_taxon_table = df_taxon_table.drop(columns=['ORFs', 'ORF found'], errors='ignore')
    seq_loc = df_taxon_table.columns.get_loc('Seq')
    df_taxon_table.insert(seq_loc, 'ORFs', n_orfs)
    df_taxon_table.insert(seq_loc + 1, 'ORF found', orf_found)

    # Export (the active table is updated)
    export_taxon_table(
        table_display_name,
        df_taxon_table,
        st.session_state['df_metadata_table'],
        '', st.session_state['TTT_tableformat']
    )
    st.session_state['df_taxon_table'] = df_taxon_table.copy()
    species_loc = df_taxon_table.columns.tolist().index('Species')
    st.session_state['df_traits_table'] = df_taxon_table.columns.tolist()[species_loc+1:df_taxon_table.columns.tolist().index('Seq')]

    # Summary
    n_hashes = len(n_orfs)
    n_found = orf_found.count('Yes')
    export_processing_script(f'{table_display_name.stem}_ORF_check', 'orf_check', {'genetic_code': genetic_codes.get(orf_codon_table, 1)})
    st.success(f'ORF check finished ({orf_codon_table}): {n_found} of {n_hashes} {st.session_state["TTT_hash"]} have at least one open reading frame. '
               f'The columns "ORFs" and "ORF found" were added to the active table.')
    summary_df = pd.DataFrame({'ORFs': [0, 1, 2, 3], st.session_state['TTT_hash']: [n_orfs.count(i) for i in [0, 1, 2, 3]]})
    st.dataframe(summary_df, hide_index=True)
    if n_found < n_hashes:
        st.info(f'Tip: use "🛠️ Table Processing → Trait Filter" with the trait "ORF found" to remove {st.session_state["TTT_hash"]} without an open reading frame.')

########################################################################################################################
# NUMT Filter: removes putative NUMTs (nuclear copies of mtDNA) and other artefacts from protein-coding markers (e.g. COI)
# Criteria as in metaMATE (Andújar et al. 2021, Molecular Ecology Resources, https://doi.org/10.1111/1755-0998.13337):
# 1) Stop codons: no reading frame without a stop codon
# 2) Length: the length differs from the expected length by a number that is not a multiple of 3 (indel -> frameshift)
# 3) Abundance: much rarer than the most abundant ESV of the same taxon (optional)

def numt_filter():
    table_display_name = st.session_state['table_display_name']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    codon_table = st.session_state['numt_codon_table']
    use_stop = st.session_state['numt_use_stop']
    use_length = st.session_state['numt_use_length']
    expected_length = st.session_state['numt_expected_length']
    use_abundance = st.session_state['numt_use_abundance']
    abundance_level = st.session_state['numt_abundance_level']
    abundance_threshold = st.session_state['numt_abundance_threshold']
    use_reference = st.session_state['numt_use_reference']
    reference_similarity = st.session_state['numt_reference_similarity']

    if CodonTable is None:
        st.error('The NUMT filter requires Biopython. Please install it in your TTT environment: pip install biopython')
        return

    sequences = [str(i).upper().replace(' ', '') for i in df_taxon_table['Seq'].values.tolist()]
    reads = df_taxon_table[df_samples].sum(axis=1)
    reasons = [[] for i in sequences]

    # 1) Stop codons
    if use_stop:
        for i, seq in enumerate(sequences):
            if count_clean_orfs(seq, codon_table) == 0:
                reasons[i].append('stop codon')

    # 2) Length (frameshift)
    if use_length:
        for i, seq in enumerate(sequences):
            if (len(seq) - expected_length) % 3 != 0:
                reasons[i].append(f'length {len(seq)} bp (frameshift)')

    # 3) Abundance: reads of the ESV compared to the most abundant ESV of the same taxon
    if use_abundance:
        max_reads_per_taxon = reads.groupby(df_taxon_table[abundance_level]).transform('max')
        relative = reads / max_reads_per_taxon * 100
        for i, (taxon, value) in enumerate(zip(df_taxon_table[abundance_level], relative)):
            if taxon != '' and value < abundance_threshold:
                reasons[i].append(f'{value:.2f}% of the most abundant {st.session_state["TTT_hash"][:-1]} of {taxon}')

    # ESVs with a (near) perfect reference match are kept
    if use_reference:
        similarity = pd.to_numeric(df_taxon_table['Similarity'], errors='coerce').fillna(0).values
        reasons = [[] if s >= reference_similarity else r for s, r in zip(similarity, reasons)]

    # Remove the putative NUMTs
    remove = [len(r) > 0 for r in reasons]
    removed_df = df_taxon_table[remove].copy()
    removed_df.insert(1, 'NUMT filter', ['; '.join(r) for r in reasons if len(r) > 0])
    removed_df.insert(2, 'Reads', reads[remove].values)
    df_filtered = df_taxon_table[[not i for i in remove]]

    if removed_df.empty:
        st.success(f'No putative NUMTs found.')
        return
    output_file = export_taxon_table(table_display_name, df_filtered, df_metadata_table, 'NUMTs_removed', st.session_state['TTT_tableformat'])
    export_table('NUMT_filter', f'{table_display_name.stem}_removed_NUMTs', removed_df[['Hash', 'NUMT filter', 'Reads'] + st.session_state['taxa_cols'] + ['Seq']], 'xlsx')
    export_script_values = {'genetic_code': genetic_codes.get(codon_table, 1), 'use_stop_codons': use_stop, 'use_length': use_length, 'expected_length': expected_length,
                            'use_abundance': use_abundance, 'abundance_level': abundance_level, 'abundance_threshold': abundance_threshold,
                            'use_reference': use_reference, 'reference_similarity': reference_similarity}
    export_processing_script(output_file, 'numt_filter', export_script_values)
    new_table_message(output_file, f'Removed {len(removed_df)} putative NUMTs ({removed_df["Reads"].sum() / reads.sum() * 100:.2f}% of the reads). '
                                   f'The list of removed {st.session_state["TTT_hash"]} (with reasons) was saved in the folder "NUMT_filter".')
    st.dataframe(removed_df[['Hash', 'NUMT filter', 'Reads'] + st.session_state['taxa_cols']], hide_index=True)

########################################################################################################################
# Sample Comparison

def venn_diagram():

    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    venn_taxon_level = st.session_state['venn_taxon_level']
    venn_metadata = st.session_state['venn_metadata']
    venn_display = st.session_state['venn_display']
    venn_weighted = st.session_state['venn_weighted']

    keep = samples_with_metadata(venn_metadata, st.session_state['df_samples']) # samples without a value are excluded
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(keep)]
    venn_categories = [i for i in sorted(df_metadata_table[venn_metadata].unique(), key=str) if str(i).strip() != '']

    if len(venn_categories) not in [2, 3]:
        st.warning(f'Venn diagrams require 2 or 3 groups, but "{venn_metadata}" has {len(venn_categories)} group(s)!')
        return

    if len(venn_categories) == 2:
        name_a = venn_categories[0]
        name_b = venn_categories[1]

        samples_a = df_metadata_table[df_metadata_table[venn_metadata] == name_a]['Samples'].values.tolist()
        if samples_a == str:
            samples_a = [samples_a]
        df_out = df_taxon_table[[venn_taxon_level]].copy()
        df_out["Sum_reads"] = df_taxon_table[samples_a].sum(axis=1)
        species_a = set([i for i in df_out[df_out['Sum_reads'] != 0][venn_taxon_level].unique() if i != ''])

        samples_b = df_metadata_table[df_metadata_table[venn_metadata] == name_b]['Samples'].values.tolist()
        if samples_b == str:
            samples_b = [samples_b]
        df_out = df_taxon_table[[venn_taxon_level]].copy()
        df_out["Sum_reads"] = df_taxon_table[samples_b].sum(axis=1)
        species_b = set([i for i in df_out[df_out['Sum_reads'] != 0][venn_taxon_level].unique() if i != ''])

        a_only = species_a - species_b
        n_a_only = len(a_only)
        shared = species_a & species_b
        n_shared = len(shared)
        b_only = species_b - species_a
        n_b_only = len(b_only)

        fig = plt.figure()

        if venn_weighted == 'Weighted':
            v = venn2(
                subsets=(n_a_only, n_b_only, n_shared),
                set_labels=(name_a, name_b),
                set_colors=(st.session_state['TTT_color1'], st.session_state['TTT_color2']),
                alpha=0.6
            )
        else:
            v = venn2_unweighted(
                subsets=(n_a_only, n_b_only, n_shared),
                set_labels=(name_a, name_b),
                set_colors=(st.session_state['TTT_color1'], st.session_state['TTT_color2']),
                alpha=0.6
            )

        total = n_a_only + n_b_only + n_shared

        # Access labels safely
        label_10 = v.get_label_by_id('10')  # A only
        label_01 = v.get_label_by_id('01')  # B only
        label_11 = v.get_label_by_id('11')  # Shared

        if venn_display == 'Values':
            # Keep absolute values (default)
            pass

        elif venn_display == 'Rel. Values':
            if total > 0:
                if label_10:
                    label_10.set_text(f"{n_a_only / total:.1%}")
                if label_01:
                    label_01.set_text(f"{n_b_only / total:.1%}")
                if label_11:
                    label_11.set_text(f"{n_shared / total:.1%}")

        elif venn_display == 'Both':
            if total > 0:
                if label_10:
                    label_10.set_text(
                        f"{n_a_only}\n({n_a_only / total:.1%})"
                    )
                if label_01:
                    label_01.set_text(
                        f"{n_b_only}\n({n_b_only / total:.1%})"
                    )
                if label_11:
                    label_11.set_text(
                        f"{n_shared}\n({n_shared / total:.1%})"
                    )


        # Font sizes
        for text in v.subset_labels:
            if text:
                text.set_fontsize(st.session_state['TTT_fontsize'])
        for text in v.set_labels:
            if text:
                text.set_fontsize(st.session_state['TTT_fontsize'])
        if venn_taxon_level == 'Hash':
            venn_taxon_level = st.session_state['TTT_hash'][:-1]
        plt.title(f"{venn_taxon_level} Overlap", fontsize=st.session_state['TTT_fontsize'], fontweight='bold')
        st.pyplot(fig)

        export_plot('Venn_diagrams', f'{name}_{venn_metadata}_{venn_taxon_level}', plt, 'matplot')
        export_analysis_script('Venn_diagrams', f'{name}_{venn_metadata}_{venn_taxon_level}', 'venn_diagram',
                               {'taxon_level': st.session_state['venn_taxon_level'], 'metadata': venn_metadata})

    elif len(venn_categories) == 3:
        name_a, name_b, name_c = venn_categories

        def get_species(name):
            samples = df_metadata_table[
                df_metadata_table[venn_metadata] == name
                ]['Samples'].values.tolist()

            df_tmp = df_taxon_table[[venn_taxon_level]].copy()
            df_tmp["Sum_reads"] = df_taxon_table[samples].sum(axis=1)

            return set(
                i for i in
                df_tmp[df_tmp["Sum_reads"] != 0][venn_taxon_level].unique()
                if i != ''
            )

        species_a = get_species(name_a)
        species_b = get_species(name_b)
        species_c = get_species(name_c)

        # Region calculations
        a_only = species_a - species_b - species_c
        b_only = species_b - species_a - species_c
        c_only = species_c - species_a - species_b

        ab = (species_a & species_b) - species_c
        ac = (species_a & species_c) - species_b
        bc = (species_b & species_c) - species_a

        abc = species_a & species_b & species_c

        fig = plt.figure()

        if venn_weighted == 'Weighted':
            v = venn3(
                subsets=(
                    len(a_only),
                    len(b_only),
                    len(ab),
                    len(c_only),
                    len(ac),
                    len(bc),
                    len(abc)
                ),
                set_labels=(name_a, name_b, name_c),
                set_colors=(
                    st.session_state['TTT_color1'],
                    st.session_state['TTT_color2'],
                    st.session_state['TTT_color3']
                ),
                alpha=0.6
            )
        else:
            v = venn3_unweighted(
                subsets=(
                    len(a_only),
                    len(b_only),
                    len(ab),
                    len(c_only),
                    len(ac),
                    len(bc),
                    len(abc)
                ),
                set_labels=(name_a, name_b, name_c),
                set_colors=(
                    st.session_state['TTT_color1'],
                    st.session_state['TTT_color2'],
                    st.session_state['TTT_color3']
                ),
                alpha=0.6
            )

        total = (
                len(a_only) + len(b_only) + len(c_only)
                + len(ab) + len(ac) + len(bc)
                + len(abc)
        )

        # Region IDs for venn3:
        region_map = {
            '100': len(a_only),
            '010': len(b_only),
            '110': len(ab),
            '001': len(c_only),
            '101': len(ac),
            '011': len(bc),
            '111': len(abc)
        }

        if venn_display != 'Values' and total > 0:
            for region_id, value in region_map.items():
                label = v.get_label_by_id(region_id)
                if label:
                    if venn_display == 'Rel. Values':
                        label.set_text(f"{value / total:.1%}")
                    elif venn_display == 'Both':
                        label.set_text(
                            f"{value}\n({value / total:.1%})"
                        )

        # Font size
        for text in v.subset_labels:
            if text:
                text.set_fontsize(st.session_state['TTT_fontsize'])

        for text in v.set_labels:
            if text:
                text.set_fontsize(st.session_state['TTT_fontsize'])

        if venn_taxon_level == 'Hash':
            venn_taxon_level = st.session_state['TTT_hash'][:-1]

        plt.title(
            f"{venn_taxon_level} Overlap",
            fontsize=st.session_state['TTT_fontsize'],
            fontweight='bold'
        )

        st.pyplot(fig)

        export_plot(
            'Venn_diagrams',
            f'{name}_{venn_metadata}_{venn_taxon_level}',
            plt,
            'matplot'
        )
        export_analysis_script('Venn_diagrams', f'{name}_{venn_metadata}_{venn_taxon_level}', 'venn_diagram',
                               {'taxon_level': st.session_state['venn_taxon_level'], 'metadata': venn_metadata})

def upset_chart():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    TTT_color1 = st.session_state['TTT_color1']
    scattersize = st.session_state['TTT_scattersize']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()

    # Options
    upset_metadata = st.session_state['upset_metadata']
    upset_taxon_level = st.session_state['upset_taxon_level']
    upset_max_bars = st.session_state['upset_max_bars']
    upset_min_size = st.session_state['upset_min_size']

    keep = samples_with_metadata(upset_metadata, st.session_state['df_samples']) # samples without a value are excluded
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(keep)]
    upset_categories = [i for i in sorted(df_metadata_table[upset_metadata].unique(), key=str) if str(i).strip() != '']
    if len(upset_categories) < 2:
        st.warning(f'UpSet charts require at least 2 groups, but "{upset_metadata}" has {len(upset_categories)} group(s)!')
        return

    # Collect the taxa of each group (same as for the Venn diagram)
    taxa_per_group = {}
    for group in upset_categories:
        samples = df_metadata_table[df_metadata_table[upset_metadata] == group]['Samples'].values.tolist()
        sum_reads = df_taxon_table[samples].sum(axis=1)
        taxa_per_group[group] = set([i for i in df_taxon_table[sum_reads != 0][upset_taxon_level].unique() if i != ''])

    # Intersections: for each taxon, find the combination of groups it occurs in
    all_taxa = sorted(set().union(*taxa_per_group.values()), key=str)
    intersections = {}
    for taxon in all_taxa:
        combination = tuple([group for group in upset_categories if taxon in taxa_per_group[group]])
        intersections.setdefault(combination, []).append(taxon)

    # Results table (largest intersection first)
    res = [[' & '.join(combination), len(combination), len(taxa), ', '.join([str(i) for i in taxa])] for combination, taxa in intersections.items()]
    res_df = pd.DataFrame(res, columns=['Intersection', 'Number of groups', 'Number of taxa', 'Taxa'])
    res_df = res_df.sort_values(['Number of taxa', 'Number of groups'], ascending=[False, True]).reset_index(drop=True)

    # Only show the largest intersections
    plot_df = res_df[res_df['Number of taxa'] >= upset_min_size].head(upset_max_bars)
    if len(plot_df) == 0:
        st.warning('No intersections left - please lower the minimum intersection size!')
        return

    ####################################################################################################
    # Plot: bars on top, dot matrix below
    from plotly.subplots import make_subplots
    # the dot matrix grows with the number of groups (~30 px per group)
    bars_height = 350
    matrix_height = 30 * len(upset_categories)
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[bars_height, matrix_height], vertical_spacing=0.02)
    x_values = list(range(len(plot_df)))

    # Top: intersection sizes
    fig.add_trace(go.Bar(x=x_values, y=plot_df['Number of taxa'], text=plot_df['Number of taxa'], textposition='outside', cliponaxis=False,
                         marker_color=TTT_color1, hovertext=plot_df['Intersection'], showlegend=False), row=1, col=1)

    # Bottom: grey dots = not included, colored dots + line = included
    y_labels = [f'{group} ({len(taxa_per_group[group])})' for group in upset_categories]
    for x, combination in zip(x_values, plot_df['Intersection'].values.tolist()):
        groups = combination.split(' & ')
        y_in = [y_labels[upset_categories.index(i)] for i in upset_categories if str(i) in groups]
        y_out = [y_labels[upset_categories.index(i)] for i in upset_categories if str(i) not in groups]
        fig.add_trace(go.Scatter(x=[x] * len(y_out), y=y_out, mode='markers', marker=dict(color='lightgrey', size=scattersize), showlegend=False, hoverinfo='skip'), row=2, col=1)
        fig.add_trace(go.Scatter(x=[x] * len(y_in), y=y_in, mode='markers+lines', marker=dict(color=TTT_color1, size=scattersize), line=dict(color=TTT_color1, width=2), showlegend=False, hoverinfo='skip'), row=2, col=1)

    # Layout
    if upset_taxon_level == 'Hash':
        upset_taxon_level = st.session_state['TTT_hash'][:-1]
    fig.update_yaxes(title=f'{upset_taxon_level} (n)', rangemode='tozero', row=1, col=1)
    fig.update_yaxes(categoryorder='array', categoryarray=y_labels[::-1], showgrid=False, dtick=1, row=2, col=1)
    fig.update_xaxes(showticklabels=False, showgrid=False, row=2, col=1)
    fig.update_xaxes(showticklabels=False, showgrid=False, row=1, col=1)
    fig.update_layout(template=template, font_size=fontsize, title=f'{upset_taxon_level} Intersections ({upset_metadata})', bargap=0.3, height=bars_height + matrix_height + 150)
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))

    # Plot
    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Export
    export_plot('Venn_diagrams', f'{name}_{upset_metadata}_{upset_taxon_level}_upset', fig, 'plotly')
    export_table('Venn_diagrams', f'{name}_{upset_metadata}_{upset_taxon_level}_upset', res_df, 'xlsx', False)
    export_script_values = {'taxon_level': st.session_state['upset_taxon_level'], 'metadata': upset_metadata, 'max_bars': upset_max_bars, 'min_size': upset_min_size}
    export_analysis_script('Venn_diagrams', f'{name}_{upset_metadata}_{upset_taxon_level}_upset', 'upset_chart', export_script_values)

########################################################################################################################
# Read Proportions

def readdist_diagram():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    TTT_colorscale = st.session_state['TTT_colorscale']
    TTT_colorsequence = st.session_state['TTT_colorsequence']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    # Options
    df_samples = st.session_state['df_samples'].copy()
    fig_color = st.session_state['readdist_color'] # color sequence or scale
    fig_mode = st.session_state['readdist_mode'] # relative or absolute reads
    fig_level = st.session_state['readdist_level'] # sample or metadata
    fig_taxon = st.session_state['readdist_taxon'] # taxonomic level
    fig_nan = st.session_state['readdist_nan'] # include or exclude
    fig_other = st.session_state['readdist_other'] # lump taxa below X% into "Other" (0 = off)

    # Handle Metadata
    if fig_level != 'Samples':
        df_taxon_table, df_samples = concatenate_by_metadata(fig_level)

    # Analysis
    if fig_nan == 'Exclude':
        df_taxon_table = df_taxon_table[df_taxon_table[fig_taxon] != '']
    taxa = df_taxon_table[fig_taxon].replace('', 'Unassigned')

    if fig_mode == 'Relative Reads' or fig_mode == 'Absolute Reads':
        # sum of reads per taxon
        df_data = df_taxon_table[df_samples].groupby(taxa).sum()
    else:
        # number of hashes per taxon
        df_data = (df_taxon_table[df_samples] != 0).groupby(taxa).sum()

    # Lump rare taxa into "Other"
    df_data = lump_other(df_data, fig_other)

    # Sort taxa (alphabetically, "Other" always on top of the bars)
    all_taxa = sorted([i for i in df_data.index if i != 'Other'])[::-1]
    if 'Other' in df_data.index:
        all_taxa = all_taxa + ['Other']
    df_data = df_data.loc[all_taxa]

    # Output Plot
    # Colors
    if fig_color == 'Color Scale':
        colors = get_colors_from_scale(TTT_colorscale, len(all_taxa))
    if fig_color == 'Color Sequence':
        colors = get_colors_from_sequence(TTT_colorsequence, len(all_taxa))
    if 'Other' in all_taxa:
        colors[-1] = 'lightgrey'

    fig = go.Figure()
    for c, taxon in enumerate(all_taxa):
        y_values = df_data.loc[taxon].values.tolist()
        fig.add_trace(go.Bar(x=df_samples, y=y_values, name=taxon, marker=dict(color=colors[c])))

    df_data_rel = df_data.div(df_data.sum(axis=0).replace(0, np.nan), axis=1).fillna(0) * 100

    # Specific Layout
    if fig_taxon == 'Hash':
        fig_taxon = st.session_state['TTT_hash'][:-1]
    fig.update_xaxes(dtick='linear')
    fig.update_yaxes(title=fig_mode)
    if fig_mode == 'Relative Reads':
        fig.update_layout(barnorm="percent")
    fig.update_layout(title='Distribution of Reads', barmode="stack", legend_traceorder="reversed")

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend)

    # Plot
    TTT_plotly_style(fig, y_axis='percent' if fig_mode == 'Relative Reads' else 'zero')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Export
    other_suffix = f'_other{fig_other}' if fig_other > 0 else ''
    export_plot("Read_proportions", f"{name}_{fig_mode}_{fig_level}_{fig_taxon}{other_suffix}", fig, "plotly")
    export_table("Read_proportions", f"{name}_{fig_mode}_{fig_level}_{fig_taxon}{other_suffix}", df_data_rel, "xlsx", True)
    export_script_values = {'taxon_level': st.session_state['readdist_taxon'], 'sample_level': fig_level, 'display_mode': fig_mode,
                            'missing_taxonomy': fig_nan, 'other_threshold': fig_other}
    export_analysis_script("Read_proportions", f"{name}_{fig_mode}_{fig_level}_{fig_taxon}{other_suffix}", 'read_distribution', export_script_values)

def read_hash_autocorrelation():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    TTT_colorscale = st.session_state['TTT_colorscale']
    TTT_colorsequence = st.session_state['TTT_colorsequence']
    TTT_color1 = st.session_state['TTT_color1']
    TTT_jitter = st.session_state['TTT_jitter']
    TTT_linewidth = st.session_state['TTT_linewidth']
    TTT_scattersize = st.session_state['TTT_scattersize'] * 0.5

    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table']
    df_samples = st.session_state['df_samples']
    TTT_hash = st.session_state['TTT_hash']

    TTT_color2 = st.session_state['TTT_color2']

    # Per Sample
    x_values = df_taxon_table[df_samples].sum().tolist() # reads
    y_values = (df_taxon_table[df_samples] != 0).sum().tolist() # hashes

    fig = go.Figure()

    # Data
    fig.add_trace(go.Scatter(x=x_values, y=y_values, text=df_samples, mode='markers', cliponaxis=False, name='Samples', marker=dict(color=TTT_color1)))

    # Regression line
    slope, intercept, r_value, p_value, std_err = stats.linregress(x_values, y_values)
    x_line = np.array(x_values)
    y_line = intercept + slope * x_line
    fig.add_trace(go.Scatter(
        x=x_line,
        y=y_line,
        mode='lines',
        name='Regression line',
        line=dict(color=TTT_color2)))

    # Spearman
    rho, p = stats.spearmanr(x_values, y_values)
    rho, p = convert_r_p(rho, p)
    title = f'Read/{TTT_hash[:-1]} auto-correlation rho={rho} (p={p})'

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize), title=st.session_state['TTT_hash'])
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize), title='Reads')
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend, title=title)

    # Plot
    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Export
    df = pd.DataFrame([df_samples, x_values, y_values]).transpose()
    df.columns = ['Sample', 'Reads', TTT_hash]
    export_plot("Read_proportions", f"{name}_reads_{TTT_hash}_corr", fig, "plotly")
    export_table("Read_proportions", f"{name}_reads_{TTT_hash}_corr", df, "xlsx", False)
    export_analysis_script("Read_proportions", f"{name}_reads_{TTT_hash}_corr", 'read_autocorrelation', {})

def read_rarefaction():
    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    TTT_colorscale = st.session_state['TTT_colorscale']
    TTT_colorsequence = st.session_state['TTT_colorsequence']
    TTT_color1 = st.session_state['TTT_color1']
    TTT_jitter = st.session_state['TTT_jitter']
    TTT_linewidth = st.session_state['TTT_linewidth']
    TTT_scattersize = st.session_state['TTT_scattersize'] * 0.5

    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table']
    df_samples = st.session_state['df_samples']
    fig_taxon = st.session_state['read_rarefaction_taxon']
    read_rarefaction_splits = st.session_state['read_rarefaction_splits']
    read_rarefaction_reps = st.session_state['read_rarefaction_reps']
    fig_color = st.session_state['read_rarefaction_color']
    fig_display = st.session_state['read_rarefaction_display']

    if fig_taxon != 'Hash':
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)
    else:
        df_taxon_table_simple = df_taxon_table

    # Drop NaN
    df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']

    rng = np.random.default_rng()
    rarefaction_res = {}
    for sample in stqdm(df_samples, desc="Calculating Rarefaction Curves"):
        # Collect relevant data: reads per taxon
        read_df = df_taxon_table_simple[[sample, fig_taxon]].copy()
        read_df = read_df[read_df[sample] != 0]
        reads_per_taxon = read_df.groupby(fig_taxon)[sample].sum().to_numpy().astype(np.int64)
        max_taxa = len(reads_per_taxon)
        total_reads = reads_per_taxon.sum()

        # Random Subsampling (draw reads without replacement and count the detected taxa)
        x_values = []
        y_values = []
        stdev_values = []
        sub_sample_size = total_reads / read_rarefaction_splits

        reads_pool = 0
        for subset in range(0, read_rarefaction_splits+1):
            n_reads = min(math.ceil(reads_pool), total_reads)
            y_res = []
            for rep in range(0, read_rarefaction_reps):
                if max_taxa == 0:
                    n_taxa = 0
                else:
                    sub_sample = rng.multivariate_hypergeometric(reads_per_taxon, n_reads)
                    n_taxa = np.count_nonzero(sub_sample)
                if fig_display == 'Relative':
                    if max_taxa == 0:
                        n_taxa = 0
                    else:
                        n_taxa = n_taxa / max_taxa * 100
                y_res.append(n_taxa)
            # collect results
            avg_taxa = np.mean(y_res)
            stdev = np.std(y_res)
            x_values.append(n_reads)
            y_values.append(avg_taxa)
            stdev_values.append(stdev)
            reads_pool += sub_sample_size

        df = pd.DataFrame([x_values, y_values, stdev_values]).transpose()
        df.columns = ['Reads', fig_taxon, 'STDEV']
        rarefaction_res[sample] = df

    # PLOT
    # Colors
    if fig_color == 'Color Scale':
        colors = get_colors_from_scale(TTT_colorscale, len(df_samples))
    if fig_color == 'Color Sequence':
        colors = get_colors_from_sequence(TTT_colorsequence, len(df_samples))
    if fig_color == 'Single Color':
        colors = [TTT_color1] * len(df_samples)

    fig = go.Figure()
    c=0
    for sample, df in rarefaction_res.items():
        x_values = df['Reads']
        y_values = df[fig_taxon]
        fig.add_trace(go.Scatter(x=x_values, y=y_values, name=sample, cliponaxis=False, mode='lines', line=dict(width=TTT_linewidth), marker=dict(color=colors[c])))
        c+=1

    if fig_display == 'Relative':
        fig.update_yaxes(title=f'{fig_taxon} (%)')
    else:
        fig.update_yaxes(rangemode='tozero', title=fig_taxon)

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend)

    # Plot
    TTT_plotly_style(fig, f'Read-based rarefaction ({fig_taxon})', y_axis='percent' if fig_display == 'Relative' else 'zero')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Export
    export_plot("Read_proportions", f"{name}_{fig_taxon}_{fig_display.lower()}_read_rarefaction_curve", fig, "plotly")
    export_script_values = {'taxon_level': fig_taxon, 'sampling_points': read_rarefaction_splits, 'repetitions': read_rarefaction_reps, 'y_axis': fig_display}
    export_analysis_script("Read_proportions", f"{name}_{fig_taxon}_{fig_display.lower()}_read_rarefaction_curve", 'read_rarefaction', export_script_values)

    # Export multiple dfs to a single file
    try:
        active_project_path = st.session_state['active_project_path']
        export_file = analysis_folder("Read_proportions") / f"{name}_{fig_taxon}_{fig_display.lower()}_read_rarefaction_curve.xlsx"
        with pd.ExcelWriter(export_file, engine="xlsxwriter") as writer:
            i = 0
            for sample, df in rarefaction_res.items():
                sample_name = f"{i}_{sample[:28]}"
                df.to_excel(writer, sheet_name=str(sample_name), index=False)
                i += 1
    except:
        st.warning('Unable to write Rarefaction results to .xslx!')

########################################################################################################################
# Alpha Diversity

def alphadiv_diagram():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    TTT_colorscale = st.session_state['TTT_colorscale']
    TTT_colorsequence = st.session_state['TTT_colorsequence']
    TTT_color1 = st.session_state['TTT_color1']
    TTT_jitter = st.session_state['TTT_jitter']
    TTT_linewidth = st.session_state['TTT_linewidth']
    TTT_scattersize = st.session_state['TTT_scattersize'] * 0.5

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    # Options
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()
    fig_color = st.session_state['alphadiv_color'] # color sequence or scale
    fig_layout = st.session_state['alphadiv_layout'] # Bar or Box/Violin
    fig_level = st.session_state['alphadiv_level'] # sample or metadata
    fig_taxon = st.session_state['alphadiv_taxon'] # taxonomic level
    fig_nan = 'Exclude'
    fig_boxpoints = st.session_state['alphadiv_boxpoints']
    fig_measure = st.session_state['alphadiv_measure'] # richness or diff
    fig_mode = st.session_state['alphadiv_mode'] # quantification
    fig_interpration_lines = st.session_state['alphadiv_interpration']

    fig = go.Figure()

    # Handle Metadata
    df_taxon_table_simple = df_taxon_table.copy()
    if fig_nan == 'Exclude':
        df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']

    # calculate y-values (vectorised: one groupby instead of looping over all taxa and samples)
    all_taxa = sorted(df_taxon_table_simple[fig_taxon].unique())
    taxa = df_taxon_table_simple[fig_taxon]
    hashes_per_taxon = (df_taxon_table_simple[df_samples] != 0).groupby(taxa).sum().reindex(all_taxa) # number of hashes per taxon and sample
    reads_per_taxon = df_taxon_table_simple[df_samples].groupby(taxa).sum().reindex(all_taxa) # reads per taxon and sample
    res = {}
    counts_dict = {}
    if fig_measure == 'Richness':
        for sample in df_samples:
            counts = hashes_per_taxon[sample].values.tolist()
            res[sample] = np.count_nonzero(counts)
            counts_dict[sample] = counts # here we must provide an alternative df
    else:
        if fig_mode == 'Rel. Reads':
            rel_reads_per_taxon = reads_per_taxon.div(reads_per_taxon.sum(axis=0), axis=1) * 100
            values_per_taxon = rel_reads_per_taxon
        else:
            # Haplotype Richness
            values_per_taxon = hashes_per_taxon
        for sample in df_samples:
            counts = values_per_taxon[sample].values.tolist()
            counts_dict[sample] = counts
            if fig_measure == 'Heip Evenness':
                res[sample] = heip_e(counts)
            elif fig_measure == 'Pielou Evenness':
                res[sample] = pielou_e(counts)
            else:
                res[sample] = shannon(counts)

    df1 = pd.DataFrame(counts_dict.values(), index=counts_dict.keys(), columns=all_taxa).transpose()
    df2 = pd.DataFrame(res.values(), index=res.keys(), columns=[fig_measure])

    if fig_layout == 'Bar':
        # Colors
        x_values = list(res.keys())
        if fig_color == 'Color Scale':
            colors = get_colors_from_scale(TTT_colorscale, len(x_values))
        if fig_color == 'Color Sequence':
            colors = get_colors_from_sequence(TTT_colorsequence, len(x_values))
        if fig_color == 'Single Color':
            colors = [TTT_color1] * len(x_values)

        # Traces
        c = 0
        for x_values, y_values in res.items():
            fig.add_trace(go.Bar(x=[x_values], y=[y_values], name=x_values, marker=dict(color=colors[c])))
            c += 1

        # Specific Layout
        if fig_taxon == 'Hash':
            fig_taxon = st.session_state['TTT_hash'][:-1]
            fig.update_yaxes(title=f"{fig_taxon} {fig_measure}")
        else:
            fig.update_yaxes(title=f"{st.session_state['tax_level_plurals'][fig_taxon]} {fig_measure}")
        if fig_measure == 'Heip Evenness' or fig_measure == 'Pielou Evenness':
            fig.update_yaxes(range=(0,1.1))
        else:
            fig.update_yaxes(rangemode='tozero')
        fig.update_xaxes(dtick='linear')

        # Add intrepration guidance
        if fig_interpration_lines == "Yes" and (fig_measure == 'Heip Evenness' or fig_measure == 'Pielou Evenness'):
            fig.add_hrect(y0=0.8, y1=1.0, fillcolor="green", opacity=0.2, layer="below", line_width=0)
            fig.add_hrect(y0=0.5, y1=0.8, fillcolor="yellow", opacity=0.2, layer="below", line_width=0)
            fig.add_hrect(y0=0.0, y1=0.5, fillcolor="orange", opacity=0.2, layer="below", line_width=0)

        # Default Layout
        fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
        fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
        fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend)

        # Plot
        TTT_plotly_style(fig, f'{fig_measure} ({fig_taxon})', y_axis='fraction' if fig_measure in ['Heip Evenness', 'Pielou Evenness'] else 'zero')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])

        # Export
        export_plot("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}", fig, "plotly")
        export_table("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}_1", df1, "xlsx", True)
        export_table("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}_2", df2, "xlsx", True)
        export_script_values = {'taxon_level': st.session_state['alphadiv_taxon'], 'measure': fig_measure, 'quantification': fig_mode,
                                'display_mode': fig_layout, 'sample_level': fig_level}
        export_analysis_script("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}", 'alpha_diversity', export_script_values)

    elif fig_layout == 'Scatter':
        # Colors
        x_values = list(res.keys())
        y_values = pd.Series(res).fillna(0).tolist()
        fig.add_trace(go.Scatter(x=x_values, y=y_values, fill='tozeroy', name='', line=dict(width=TTT_linewidth), marker=dict(color=TTT_color1)))

        # Specific Layout
        if fig_taxon == 'Hash':
            fig_taxon = st.session_state['TTT_hash'][:-1]
            fig.update_yaxes(title=f"{fig_taxon} {fig_measure}")
        else:
            fig.update_yaxes(title=f"{st.session_state['tax_level_plurals'][fig_taxon]} {fig_measure}")
        if fig_measure == 'Heip Evenness' or fig_measure == 'Pielou Evenness':
            fig.update_yaxes(range=(0,1.1))
        else:
            fig.update_yaxes(rangemode='tozero')
        fig.update_xaxes(dtick='linear')

        # Add intrepration guidance
        if fig_interpration_lines == "Yes" and (fig_measure == 'Heip Evenness' or fig_measure == 'Pielou Evenness'):
            fig.add_hrect(y0=0.8, y1=1.0, fillcolor="green", opacity=0.2, layer="below", line_width=0)
            fig.add_hrect(y0=0.5, y1=0.8, fillcolor="yellow", opacity=0.2, layer="below", line_width=0)
            fig.add_hrect(y0=0.0, y1=0.5, fillcolor="orange", opacity=0.2, layer="below", line_width=0)

        # Default Layout
        fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
        fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
        fig.update_layout(template=template, font_size=fontsize, showlegend=False)

        # Plot
        TTT_plotly_style(fig, f'{fig_measure} ({fig_taxon})', y_axis='fraction' if fig_measure in ['Heip Evenness', 'Pielou Evenness'] else 'zero')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])

        # Export
        export_plot("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}", fig, "plotly")
        export_table("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}_1", df1, "xlsx", True)
        export_table("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}_2", df2, "xlsx", True)
        export_script_values = {'taxon_level': st.session_state['alphadiv_taxon'], 'measure': fig_measure, 'quantification': fig_mode,
                                'display_mode': fig_layout, 'sample_level': fig_level}
        export_analysis_script("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}", 'alpha_diversity', export_script_values)

    elif fig_layout == 'Box' or fig_layout == 'Violin':
        if fig_level == 'Samples':
            st.error('Please select a metadata category instead of "Samples"!')
            return

        # Collect metadata (samples without a value are excluded)
        keep = samples_with_metadata(fig_level, df_samples)
        df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(keep)]
        test_groups = [i for i in list(df_metadata_table[fig_level].unique()) if str(i).strip() != '']
        # Colors
        if fig_color == 'Color Scale':
            colors = get_colors_from_scale(TTT_colorscale, len(test_groups))
        if fig_color == 'Color Sequence':
            colors = get_colors_from_sequence(TTT_colorsequence, len(test_groups))
        if fig_color == 'Single Color':
            colors = [TTT_color1] * len(test_groups)

        c = 0
        for test_group in test_groups:
            group_samples = df_metadata_table[df_metadata_table[fig_level] == test_group]['Samples'].values.tolist()
            y_values = df2[df2.index.isin(group_samples)][fig_measure].values.tolist()
            if fig_layout == 'Box':
                boxpoints = 'all' if fig_boxpoints == 'All' else False
                fig.add_trace(go.Box(y=y_values, name=test_group, jitter=TTT_jitter, boxpoints=boxpoints, line=dict(width=TTT_linewidth), marker=dict(size=TTT_scattersize, color=colors[c])))
            else:
                boxpoints = 'all' if fig_boxpoints == 'All' else False
                fig.add_trace(go.Violin(y=y_values, name=test_group, jitter=TTT_jitter, points=boxpoints, line=dict(width=TTT_linewidth), marker=dict(size=TTT_scattersize, color=colors[c])))
            c += 1

        # Specific Layout
        if fig_taxon == 'Hash':
            fig_taxon = st.session_state['TTT_hash'][:-1]
            fig.update_yaxes(title=f"{fig_taxon} {fig_measure}")
        else:
            fig.update_yaxes(title=f"{st.session_state['tax_level_plurals'][fig_taxon]} {fig_measure}")
        if fig_measure == 'Heip Evenness' or fig_measure == 'Pielou Evenness':
            fig.update_yaxes(range=(0,1.05))
        else:
            fig.update_yaxes(rangemode='tozero')
        fig.update_xaxes(dtick='linear')

        # Add intrepration guidance
        if fig_interpration_lines == "Yes" and (fig_measure == 'Heip Evenness' or fig_measure == 'Pielou Evenness'):
            fig.add_hrect(y0=0.8, y1=1.0, fillcolor="green", opacity=0.2, layer="below", line_width=0)
            fig.add_hrect(y0=0.5, y1=0.8, fillcolor="yellow", opacity=0.2, layer="below", line_width=0)
            fig.add_hrect(y0=0.0, y1=0.5, fillcolor="orange", opacity=0.2, layer="below", line_width=0)

        # Default Layout
        fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
        fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
        fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend)

        # Plot
        TTT_plotly_style(fig, f'{fig_measure} ({fig_taxon})', y_axis='fraction' if fig_measure in ['Heip Evenness', 'Pielou Evenness'] else 'zero')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])

        # Export
        export_plot("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}", fig, "plotly")
        export_table("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}_1", df1, "xlsx", True)
        export_table("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}_2", df2, "xlsx", True)
        export_script_values = {'taxon_level': st.session_state['alphadiv_taxon'], 'measure': fig_measure, 'quantification': fig_mode,
                                'display_mode': fig_layout, 'sample_level': fig_level}
        export_analysis_script("Alpha_diversity", f"{name}_{fig_taxon}_{fig_measure}_{fig_mode}", 'alpha_diversity', export_script_values)

def pycircos_plot():

    # Layout
    fontsize = st.session_state['TTT_fontsize']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_samples = st.session_state['df_samples']


    # Options
    fig_taxon0 = st.session_state['pycircos_taxon0'] # Outer Groups
    fig_taxon1 = st.session_state['pycircos_taxon1'] # Inner Groups
    fig_taxon2 = st.session_state['pycircos_taxon2'] # Diversity Measure
    fig_nan = st.session_state['pycircos_nan'] # include or exclude
    fig_colors = st.session_state['pycircos_colors']

    if fig_taxon2 != 'Hash':
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)
    else:
        df_taxon_table_simple = df_taxon_table.copy()

    # Analysis
    if fig_nan == 'Exclude':
        df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon2] != '']

    # Test groups
    test_groups = [i for i in df_taxon_table_simple[fig_taxon0].unique() if i != '']

    res = {}
    ## loop through all groups
    for group in test_groups:
        # Collect data
        group_res = []
        sub_df = df_taxon_table_simple[df_taxon_table_simple[fig_taxon0] == group]
        taxa = [i for i in sub_df[fig_taxon1].unique() if i != '']
        if taxa == []:
            continue
        total_reads = sub_df[df_samples].sum().sum()

        for taxon in taxa:
            taxon_df = sub_df[sub_df[fig_taxon1] == taxon]
            richness = len([i for i in taxon_df[fig_taxon2].unique() if i != ''])
            n_reads = taxon_df[df_samples].sum().sum()
            rel_reads = n_reads / total_reads * 100
            group_res.append([taxon, richness, rel_reads])
        res_df = pd.DataFrame(group_res, columns=['Taxon', 'Richness', 'Reads'])
        res[group] = res_df

    sectors = {key:len(values) for key,values in res.items()}
    circos = Circos(sectors, space=1)
    for sector, group in zip(circos.sectors, res.keys()):
        # color
        if fig_colors == 'custom':
            color = st.session_state[f'pycircos_colors_{group}']
            cmap = st.session_state['pycircos_cmaps_dict'][color]
        else:
            color = st.session_state['pycircos_colors']
            cmap = st.session_state['pycircos_cmaps_dict'][color]

        # arrange sector
        x = np.arange(sector.start, sector.end) + 0.5

        # Add Species heatmap
        y = res[sector.name]['Richness'].values.tolist()
        t = res[sector.name]['Taxon'].values.tolist()
        matrix = np.array([y])
        r = 51
        heatmap_track = sector.add_track((r, r+20))
        heatmap_track.axis()
        vmax = max(max(matrix))
        heatmap_track.heatmap(matrix, cmap=cmap, vmin=0, vmax=vmax)
        heatmap_track.xticks(x, labels=t, label_orientation='vertical', label_size=fontsize, text_kws={'style': 'italic'} if fig_taxon1 in ['Genus', 'Species'] else None)

        # Add labels in between  -> Species
        y = res[sector.name]['Richness'].values.tolist()
        heatmap_track = sector.add_track((r, r))
        heatmap_track.axis()
        heatmap_track.bar(x, y, color=color, vmin=0, vmax=max(y))
        heatmap_track.xticks(x, labels=[str(i) for i in y], label_orientation='vertical', label_size=fontsize-2)

        # Add Reads heatmap
        y = res[sector.name]['Reads'].values.tolist()
        matrix = np.array([y])
        r = 28
        heatmap_track = sector.add_track((r, r+20))
        heatmap_track.axis()
        heatmap_track.heatmap(matrix, cmap=cmap, vmin=0, vmax=100)

        # Add labels in between -> Reads
        y = [round(i,2) for i in res[sector.name]['Reads'].values.tolist()]
        labels = [str(i) if i >= 0.01 else "<0.01" for i in y]
        heatmap_track = sector.add_track((r, r))
        heatmap_track.axis()
        heatmap_track.bar(x, y, color=color, vmax=100)
        heatmap_track.xticks(x, labels=labels, label_orientation='vertical', label_size=fontsize-4)

        # Plot inside track
        r = 21
        track = sector.add_track((r, r+5))
        if st.session_state['pycircos_inner_labels'] == 'Show':
            track.text(sector.name, size=9)
        track.axis(fc=color, ec="black", alpha=0.5)

    w = st.session_state['TTT_height'] / 100
    h = width=st.session_state['TTT_width'] / 100
    fig = circos.plotfig(figsize=(h, w))
    fig.suptitle(f'{fig_taxon0} → {fig_taxon1} ({fig_taxon2} richness, reads %)', fontsize=fontsize, fontweight='bold')
    st.pyplot(fig)

    # Export
    export_plot("Alpha_diversity", f"{name}_circos_{fig_taxon0}_{fig_taxon1}_{fig_taxon2}", fig, "matplot")
    export_script_values = {'outer_level': fig_taxon0, 'inner_level': fig_taxon1, 'richness_level': fig_taxon2, 'missing_taxonomy': fig_nan}
    export_analysis_script("Alpha_diversity", f"{name}_circos_{fig_taxon0}_{fig_taxon1}_{fig_taxon2}", 'circos', export_script_values)

    # Export to multiple sheets
    active_project_path = st.session_state['active_project_path']
    export_file = analysis_folder("Alpha_diversity") / f"{name}_circos_{fig_taxon0}_{fig_taxon1}_{fig_taxon2}.xlsx"
    with pd.ExcelWriter(export_file, engine="xlsxwriter") as writer:
        for key, values in res.items():
            df = pd.DataFrame(values)
            df.to_excel(writer, sheet_name=key, index=False)

########################################################################################################################
# Beta Diversity

def calculate_distance_matrix(df_taxon_table_simple_s, df_samples, mode):
    # samples x samples distance matrix (pdist is much faster than looping over all sample pairs)
    data = df_taxon_table_simple_s[df_samples].T.to_numpy(dtype=float)
    if mode == 'Jaccard (qualitative)':
        matrix = squareform(pdist(data != 0, metric='jaccard'))
    else:
        matrix = squareform(pdist(data, metric='braycurtis'))

    # Samples without reads (at this taxonomic level) have no defined distance -> 0 between two empty samples
    empty_samples = [sample for sample, values in zip(df_samples, data) if values.sum() == 0]
    if empty_samples != []:
        st.warning(f'{len(empty_samples)} sample(s) have no reads at this taxonomic level: {", ".join(empty_samples[:5])}. Consider removing them (Table Processing → Sample Filter).')
    matrix = np.nan_to_num(matrix, nan=0.0)
    return pd.DataFrame(matrix, columns=df_samples, index=df_samples)

def beta_diversity_matrix():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    # Options
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()
    fig_labels = st.session_state['betadiv_labels'] # color sequence or scale
    fig_mode = st.session_state['betadiv_mode'] # jaccard or bray curtis
    fig_measure = st.session_state['betadiv_measure'] # spearman or bray curtis
    fig_level = st.session_state['betadiv_level'] # sample or metadata
    fig_taxon = st.session_state['betadiv_taxon'] # taxonomic level
    fig_nan = st.session_state['betadiv_nan'] # include or exclude

    # Handle Metadata
    if fig_level != 'Samples':
        df_taxon_table, df_samples = concatenate_by_metadata(fig_level)

    if fig_taxon == 'Hash':
        df_taxon_table_simple = df_taxon_table.copy()
    else:
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)

    # Analysis
    if fig_nan == 'Exclude':
        df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']

    df_taxon_table_simple_s = (df_taxon_table_simple[[fig_taxon] + df_samples].groupby(fig_taxon, as_index=False).sum())

    # Output Table
    df = calculate_distance_matrix(df_taxon_table_simple_s, df_samples, fig_mode)
    if fig_measure == 'Similarity':
        df = 1 - df
    df = df.round(2)

    # Output Plot
    text_auto = True if fig_labels == 'Show' else False
    fig = px.imshow(df, text_auto=text_auto, color_continuous_scale=st.session_state['TTT_colorscale'])

    # Specific Layout
    if fig_taxon == 'Hash':
        fig_taxon = st.session_state['TTT_hash'][:-1]
    fig.update_xaxes(dtick='linear')
    fig.update_yaxes(dtick='linear')

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend)

    # Plot
    TTT_plotly_style(fig, f'{fig_mode} {fig_measure} ({fig_taxon})', y_axis='keep')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Export
    export_plot("Beta_diversity", f"{name}_{fig_mode}_{fig_level}_{fig_taxon}", fig, "plotly")
    export_table("Beta_diversity", f"{name}_{fig_mode}_{fig_level}_{fig_taxon}", df, "xlsx", True)
    export_script_values = {'taxon_level': st.session_state['betadiv_taxon'], 'calculation': fig_mode, 'measure': fig_measure, 'sample_level': fig_level}
    export_analysis_script("Beta_diversity", f"{name}_{fig_mode}_{fig_level}_{fig_taxon}", 'beta_diversity_matrix', export_script_values)

def draw_outlines(fig, x_values, y_values, metadata, color):
    try:
        ## collect samples that form the outline
        x_plane, y_plane = [], []
        hull = ConvexHull(np.column_stack((x_values, y_values)))
        for i in hull.vertices:
            x_plane.append(x_values[i])
            y_plane.append(y_values[i])
        x_plane.append(x_values[hull.vertices[0]])
        y_plane.append(y_values[hull.vertices[0]])

        ## draw the outline
        fig.add_trace(go.Scatter(x=x_plane, y=y_plane, mode='lines', name=metadata, marker_color=color, fill='toself', showlegend=False))
    except:
        pass

def pcoa_calculation():

    # Tables
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    # Options
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()
    fig_mode = st.session_state['pcoa_mode'] # spearman or bray curtis
    fig_taxon = st.session_state['pcoa_taxon'] # taxonomic level
    fig_level = st.session_state['pcoa_level']

    # Handle Metadata
    if fig_level != 'Samples':
        # samples without a value for the metadata category are excluded
        keep = samples_with_metadata(fig_level, df_samples)
        df_taxon_table = df_taxon_table.drop(columns=[i for i in df_samples if i not in keep], errors='ignore')
        df_samples = keep

    if fig_taxon == 'Hash':
        df_taxon_table_simple = df_taxon_table.copy()
    else:
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)
    df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']
    df_taxon_table_simple_s = (df_taxon_table_simple[[fig_taxon] + df_samples].groupby(fig_taxon, as_index=False).sum())

    # Output Table
    distance_matrix_df = calculate_distance_matrix(df_taxon_table_simple_s, df_samples, fig_mode)

    # Calculate pcoa
    with st.spinner('Calculating the PCoA...'):
        pcoa_res = pcoa(distance_matrix_df)

    # Collect expained variance
    pcoa_explained_variance_df = pd.DataFrame(pcoa_res.proportion_explained, columns=['explained_variance']) * 100
    # keep PC axes with >1% explained variance (but always at least 3 axes for plotting)
    keep_axes = (pcoa_explained_variance_df['explained_variance'] > 1) | (np.arange(len(pcoa_explained_variance_df)) < 3)
    pcoa_explained_variance_df = pcoa_explained_variance_df[keep_axes]

    # Collect values and already filter for PC axes with >1% explained variance
    pcoa_df = pd.DataFrame(pcoa_res.samples)
    pcoa_df.index = df_samples
    pcoa_axes = list(pcoa_explained_variance_df.index)
    pcoa_df = pcoa_df[pcoa_axes]
    explained_variance_df = pd.DataFrame(pcoa_explained_variance_df)

    return pcoa_df, explained_variance_df, distance_matrix_df

def pcoa_plot():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    scattersize = st.session_state['TTT_scattersize']
    showlabels = st.session_state['pcoa_showlabels']
    linewidth = st.session_state['TTT_linewidth']

    # Extract axes to display
    name = st.session_state['table_display_name'].stem
    fig_mode = st.session_state['pcoa_mode'] # spearman or bray curtis
    fig_taxon = st.session_state['pcoa_taxon'] # taxonomic level
    pcoa_df = st.session_state['pcoa_df']
    df_samples = samples_with_metadata(st.session_state['pcoa_level'], pcoa_df.index.tolist()) # samples without metadata are excluded
    pcoa_df = pcoa_df.loc[df_samples]
    pcoa_explained_variance_dict = st.session_state['pcoa_explained_variance_dict']
    pcoa_distance_matrix_df = st.session_state['pcoa_distance_matrix_df'].loc[df_samples, df_samples]
    pcoa_x = st.session_state['pcoa_x']
    pcoa_y = st.session_state['pcoa_y']
    pcoa_z = st.session_state['pcoa_z']
    pcoa_level = st.session_state['pcoa_level']
    pcoa_groups = st.session_state['pcoa_groups']
    df_metadata_table = st.session_state['df_metadata_table']
    # metadata in the same order as the samples of the PCoA (samples without metadata were already removed)
    sample_categories = metadata_for_samples(df_metadata_table, df_samples, pcoa_level)
    sorted_categories = sorted(set(sample_categories), key=str)

    # ANOSIM
    if pcoa_level != 'Samples':
        dm = DistanceMatrix(pcoa_distance_matrix_df)
        anosim_result = anosim(dm, sample_categories, permutations=999)
    else:
        anosim_result = ''

    ## Display anosim
    try:
        r_value = round(anosim_result['test statistic'], 3)
        p_value = anosim_result['p-value']
        title = f'{pcoa_level}: ANOSIM R={r_value}, p={p_value}'
    except:
        title = f'ANOSIM not calculated'

    pcoa_df = pcoa_df.copy()
    color_mode = st.session_state['pcoa_color']
    if pcoa_level == 'Samples':
        color_mode = 'Single Color'
    pcoa_df['Group'] = sample_categories
    if color_mode == 'Color scale':
        colors = get_colors_from_scale(st.session_state['TTT_colorscale'], len(sorted_categories))
        group_colors = {j: colors[i] for i, j in enumerate(sorted_categories)}
        pcoa_df['Colors'] = [group_colors[i] for i in pcoa_df['Group'].values]
    elif color_mode == 'Color sequence':
        colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(sorted_categories))
        group_colors = {j: colors[i] for i, j in enumerate(sorted_categories)}
        pcoa_df['Colors'] = [group_colors[i] for i in pcoa_df['Group'].values]
    else:
        colors = [st.session_state['TTT_color1']] * len(df_samples)
        pcoa_df['Colors'] = colors

    if pcoa_z == 'None':
        x_title = pcoa_explained_variance_dict[pcoa_x]
        y_title = pcoa_explained_variance_dict[pcoa_y]
        pcoa_2D_df = pcoa_df[[x_title, y_title, 'Colors', 'Group']]

        fig = go.Figure()

        for metadata in pcoa_df['Group'].unique():
            sub_df = pcoa_2D_df.loc[pcoa_2D_df['Group'] == metadata]
            x_values = sub_df[x_title].values.tolist()
            y_values = sub_df[y_title].values.tolist()
            text_values = list(sub_df.index)
            colors = sub_df['Colors'].values.tolist()

            fig.add_trace(go.Scatter(x=x_values, y=y_values, text=text_values, marker_color=colors, marker=dict(size=scattersize), name=metadata, mode='markers'))

        if pcoa_level != 'Samples' and pcoa_groups == 'Outlines':
            for category in set(pcoa_df['Group'].values.tolist()):
                sub_df = pcoa_df.loc[pcoa_df['Group'] == category]
                if len(sub_df) >= 2:
                    x_values = sub_df[x_title].values.tolist()
                    y_values = sub_df[y_title].values.tolist()
                    color = sub_df['Colors'].drop_duplicates().values.tolist()[0]
                    draw_outlines(fig, x_values, y_values, category, color)

        elif pcoa_level != 'Samples' and pcoa_groups == 'Continous':
            x_values = pcoa_df[x_title].values.tolist()
            y_values = pcoa_df[y_title].values.tolist()
            fig.add_trace(go.Scatter(x=x_values, y=y_values, marker=dict(color=st.session_state['TTT_color1']), line=dict(width=linewidth), mode='lines'))

        if showlabels != 'Hide':
            x_values = pcoa_df[x_title].values.tolist()
            y_values = pcoa_df[y_title].values.tolist()
            t_values = list(pcoa_df.index)
            fig.add_trace(go.Scatter(x=x_values, y=y_values, text=t_values, textposition=showlabels, mode='text'))

        # Update layout
        fig.update_xaxes(title=pcoa_x)
        fig.update_yaxes(title=pcoa_y)
        fig.update_layout(title=title,
                          template=template,
                          font_size=fontsize,
                          showlegend=showlegend,
                          yaxis_title_font=dict(size=fontsize),
                          yaxis_tickfont=dict(size=fontsize),
                          xaxis_title_font=dict(size=fontsize),
                          xaxis_tickfont=dict(size=fontsize))

        # Plot
        TTT_plotly_style(fig, y_axis='keep')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])
        export_plot("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_PCoA", fig, "plotly")
        export_table("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_PCoA", pcoa_df, "xlsx", True)
        export_script_values = {'taxon_level': st.session_state['pcoa_taxon'], 'calculation': fig_mode, 'group_level': pcoa_level}
        export_analysis_script("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_PCoA", 'pcoa', export_script_values)

    else:
        # 3D PCoA
        x_title = pcoa_explained_variance_dict[pcoa_x]
        y_title = pcoa_explained_variance_dict[pcoa_y]
        z_title = pcoa_explained_variance_dict[pcoa_z]

        fig = go.Figure()

        for metadata in pcoa_df['Group'].unique():
            sub_df = pcoa_df.loc[pcoa_df['Group'] == metadata]
            fig.add_trace(go.Scatter3d(x=sub_df[x_title], y=sub_df[y_title], z=sub_df[z_title], text=list(sub_df.index), marker_color=sub_df['Colors'].values.tolist(), marker=dict(size=scattersize), name=metadata, mode='markers'))

        # Update layout
        fig.update_layout(title=title,
                          template=template,
                          font_size=fontsize,
                          showlegend=showlegend,
                          scene=dict(xaxis_title=pcoa_x, yaxis_title=pcoa_y, zaxis_title=pcoa_z))

        # Plot
        TTT_plotly_style(fig, y_axis='keep')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])
        export_plot("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_PCoA3D", fig, "plotly")
        export_table("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_PCoA3D", pcoa_df, "xlsx", True)
        export_script_values = {'taxon_level': st.session_state['pcoa_taxon'], 'calculation': fig_mode, 'group_level': pcoa_level}
        export_analysis_script("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_PCoA3D", 'pcoa', export_script_values)

def nmds_calculation():

    # Tables
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    # Options
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()
    fig_mode = st.session_state['nmds_mode'] # spearman or bray curtis
    fig_taxon = st.session_state['nmds_taxon'] # taxonomic level
    fig_level = st.session_state['nmds_level']
    nmds_axes = st.session_state['nmds_axes']

    # Handle Metadata
    if fig_level != 'Samples':
        # samples without a value for the metadata category are excluded
        keep = samples_with_metadata(fig_level, df_samples)
        df_taxon_table = df_taxon_table.drop(columns=[i for i in df_samples if i not in keep], errors='ignore')
        df_samples = keep

    if fig_taxon == 'Hash':
        df_taxon_table_simple = df_taxon_table.copy()
    else:
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)
    df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']
    df_taxon_table_simple_s = (df_taxon_table_simple[[fig_taxon] + df_samples].groupby(fig_taxon, as_index=False).sum())

    # Output Table
    distance_matrix_df = calculate_distance_matrix(df_taxon_table_simple_s, df_samples, fig_mode)

    # Calculate pcoa
    # non-metric MDS (newer scikit-learn versions use different parameter names)
    import inspect
    if 'metric_mds' in inspect.signature(MDS.__init__).parameters:
        nmds = MDS(n_components=nmds_axes, metric_mds=False, metric='precomputed', init='random', random_state=42, n_init=10, max_iter=3000)
    else:
        nmds = MDS(n_components=nmds_axes, metric=False, dissimilarity='precomputed', random_state=42, n_init=10, max_iter=3000)

    # Samples with identical composition (distance 0) make the NMDS fail -> tiny distance instead of 0
    distances = distance_matrix_df.values.copy()
    off_diagonal = ~np.eye(len(distances), dtype=bool)
    distances[off_diagonal & (distances == 0)] = 1e-6

    with st.spinner('Calculating the NMDS (this can take a while for many samples)...'):
        coords = nmds.fit_transform(distances)
    if nmds_axes == 2:
        nmds_df = pd.DataFrame(coords, index=df_samples, columns=["NMDS1", "NMDS2"])
    else:
        nmds_df = pd.DataFrame(coords, index=df_samples, columns=["NMDS1", "NMDS2", "NMDS3"])
    nmds_stress = nmds.stress_

    return nmds_df, nmds_stress

def nmds_plot():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    scattersize = st.session_state['TTT_scattersize']
    showlabels = st.session_state['nmds_showlabels']
    linewidth = st.session_state['TTT_linewidth']
    nmds_axes = st.session_state['nmds_axes']

    # Extract axes to display
    name = st.session_state['table_display_name'].stem
    fig_mode = st.session_state['nmds_mode'] # spearman or bray curtis
    fig_taxon = st.session_state['nmds_taxon'] # taxonomic level
    nmds_level = st.session_state['nmds_level']
    nmds_df = st.session_state['nmds_df']
    nmds_stress = st.session_state['nmds_stress']

    df_samples = samples_with_metadata(nmds_level, nmds_df.index.tolist()) # samples without metadata are excluded
    nmds_df = nmds_df.loc[df_samples]
    nmds_groups = st.session_state['nmds_groups']
    df_metadata_table = st.session_state['df_metadata_table']
    # metadata in the same order as the samples of the NMDS (samples without metadata were already removed)
    sample_categories = metadata_for_samples(df_metadata_table, df_samples, nmds_level)
    sorted_categories = sorted(set(sample_categories), key=str)

    # Create a title
    title = f'Stress: {nmds_stress:.3}'

    nmds_df = nmds_df.copy()
    color_mode = st.session_state['nmds_color']
    if nmds_level == 'Samples':
        color_mode = 'Single Color'
    nmds_df['Group'] = sample_categories
    if color_mode == 'Color scale':
        colors = get_colors_from_scale(st.session_state['TTT_colorscale'], len(sorted_categories))
        group_colors = {j: colors[i] for i, j in enumerate(sorted_categories)}
        nmds_df['Colors'] = [group_colors[i] for i in nmds_df['Group'].values]
    elif color_mode == 'Color sequence':
        colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(sorted_categories))
        group_colors = {j: colors[i] for i, j in enumerate(sorted_categories)}
        nmds_df['Colors'] = [group_colors[i] for i in nmds_df['Group'].values]
    else:
        colors = [st.session_state['TTT_color1']] * len(df_samples)
        nmds_df['Colors'] = colors

    if nmds_axes == 2:
        x_title = 'NMDS1'
        y_title = 'NMDS2'
        nmds_2D_df = nmds_df[[x_title, y_title, 'Colors', 'Group']]

        fig = go.Figure()

        for metadata in nmds_df['Group'].unique():
            sub_df = nmds_2D_df.loc[nmds_2D_df['Group'] == metadata]
            x_values = sub_df[x_title].values.tolist()
            y_values = sub_df[y_title].values.tolist()
            text_values = list(sub_df.index)
            colors = sub_df['Colors'].values.tolist()

            fig.add_trace(go.Scatter(x=x_values, y=y_values, text=text_values, marker_color=colors, marker=dict(size=scattersize), name=metadata, mode='markers'))

        if nmds_level != 'Samples' and nmds_groups == 'Outlines':
            for category in set(nmds_df['Group'].values.tolist()):
                sub_df = nmds_df.loc[nmds_df['Group'] == category]
                if len(sub_df) >= 2:
                    x_values = sub_df[x_title].values.tolist()
                    y_values = sub_df[y_title].values.tolist()
                    color = sub_df['Colors'].drop_duplicates().values.tolist()[0]
                    draw_outlines(fig, x_values, y_values, category, color)

        elif nmds_level != 'Samples' and nmds_groups == 'Continous':
            x_values = nmds_df[x_title].values.tolist()
            y_values = nmds_df[y_title].values.tolist()
            fig.add_trace(go.Scatter(x=x_values, y=y_values, marker=dict(color=st.session_state['TTT_color1']), line=dict(width=linewidth), mode='lines'))

        if showlabels != 'Hide':
            x_values = nmds_df[x_title].values.tolist()
            y_values = nmds_df[y_title].values.tolist()
            t_values = list(nmds_df.index)
            fig.add_trace(go.Scatter(x=x_values, y=y_values, text=t_values, textposition=showlabels, mode='text'))

        # Update layout
        fig.update_xaxes(title=x_title)
        fig.update_yaxes(title=y_title)
        fig.update_layout(title=title,
                          template=template,
                          font_size=fontsize,
                          showlegend=showlegend,
                          yaxis_title_font=dict(size=fontsize),
                          yaxis_tickfont=dict(size=fontsize),
                          xaxis_title_font=dict(size=fontsize),
                          xaxis_tickfont=dict(size=fontsize))

        # Plot
        TTT_plotly_style(fig, y_axis='keep')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])
        export_plot("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_NMDS", fig, "plotly")
        export_table("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_NMDS", nmds_df, "xlsx", True)
        export_script_values = {'taxon_level': fig_taxon, 'calculation': fig_mode, 'group_level': nmds_level, 'n_axes': nmds_axes}
        export_analysis_script("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_NMDS", 'nmds', export_script_values)

    else:
        x_title = 'NMDS1'
        y_title = 'NMDS2'
        z_title = 'NMDS3'
        nmds_2D_df = nmds_df[[x_title, y_title, z_title, 'Colors', 'Group']]

        fig = go.Figure()

        for metadata in nmds_df['Group'].unique():
            sub_df = nmds_2D_df.loc[nmds_2D_df['Group'] == metadata]
            x_values = sub_df[x_title].values.tolist()
            y_values = sub_df[y_title].values.tolist()
            z_values = sub_df[z_title].values.tolist()
            text_values = list(sub_df.index)
            colors = sub_df['Colors'].values.tolist()

            fig.add_trace(go.Scatter3d(x=x_values, y=y_values, z=z_values, text=text_values, marker_color=colors, marker=dict(size=scattersize), name=metadata, mode='markers'))

        # Update layout
        fig.update_layout(title=title,
                          template=template,
                          font_size=fontsize,
                          showlegend=showlegend,
                          scene=dict(xaxis_title=x_title, yaxis_title=y_title, zaxis_title=z_title))

        # Plot
        TTT_plotly_style(fig, y_axis='keep')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])
        export_plot("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_NMDS3D", fig, "plotly")
        export_table("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_NMDS3D", nmds_df, "xlsx", True)
        export_script_values = {'taxon_level': fig_taxon, 'calculation': fig_mode, 'group_level': nmds_level, 'n_axes': nmds_axes}
        export_analysis_script("Beta_diversity", f"{name}_{fig_mode}_{fig_taxon}_NMDS3D", 'nmds', export_script_values)

########################################################################################################################
# Nestedness and Turnover

def jaccard_turnover_nestedness(s1, s2):
    # s1, s2: presence/absence (1/0) of all taxa in two samples

    ## calculate jaccard distance
    jaccard_d = distance.jaccard(s1, s2)

    ## calculate number of shared and exclusive taxa
    s1 = np.array(s1) != 0
    s2 = np.array(s2) != 0
    a = np.sum(s1 & s2) # shared
    b = np.sum(s1 & ~s2) # only s1
    c = np.sum(~s1 & s2) # only s2

    # not defined if no taxa are shared and one sample is empty (or both samples are empty)
    if a + 2*min([b,c]) == 0:
        return [jaccard_d, np.nan, np.nan]

    turnover = 2*min([b,c]) / (a + 2*min([b,c]))
    nestedness = ((abs(b -c)) / (a+b+c)) * a / ( a + 2*min([b,c]))

    return [jaccard_d, turnover, nestedness]

def nestedness_turnover():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    linewidth = st.session_state['TTT_linewidth']
    scattersize = st.session_state['TTT_scattersize']
    colors = [st.session_state['TTT_color1'], st.session_state['TTT_color2'], st.session_state['TTT_color3']]

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_samples = st.session_state['df_samples'].copy()

    # Options
    fig_level = st.session_state['nt_level'] # sample or metadata
    fig_taxon = st.session_state['nt_taxon'] # taxonomic level
    fig_mode = st.session_state['nt_mode'] # starting point, adjacent, all pairwise

    # Handle Metadata
    if fig_level != 'Samples':
        df_taxon_table, df_samples = concatenate_by_metadata(fig_level)

    # Presence/absence per taxon (missing taxonomy is excluded)
    df_taxon_table = df_taxon_table[df_taxon_table[fig_taxon] != '']
    df_grouped = df_taxon_table.groupby(fig_taxon)[df_samples].sum()
    df_pa = (df_grouped > 0).astype(int)
    samples = df_samples

    if len(samples) < 3:
        st.warning('Please select at least 3 samples/groups!')
        return

    ## v1
    # comparison of the first sample to all other samples
    v1_list = []
    v1_rows = []
    for sample in samples[1:]:
        s1 = df_pa[samples[0]].values
        s2 = df_pa[sample].values
        j, t, n = jaccard_turnover_nestedness(s1, s2)
        v1_list.append([j, t, n])
        v1_rows.append(f'{samples[0]} - {sample}')

    df1 = pd.DataFrame(v1_list, index=v1_rows, columns=['Jaccard distance', 'Turnover', 'Nestedness'])

    ## v2
    # comparison of all adjacent samples
    v2_list = []
    v2_rows = []
    for prev_sample, sample in zip(samples[:-1], samples[1:]):
        s1 = df_pa[prev_sample].values
        s2 = df_pa[sample].values
        j, t, n = jaccard_turnover_nestedness(s1, s2)
        v2_list.append([j, t, n])
        v2_rows.append(f'{prev_sample} - {sample}')

    df2 = pd.DataFrame(v2_list, index=v2_rows, columns=['Jaccard distance', 'Turnover', 'Nestedness'])

    ## v3
    # pairwise comparison of all samples
    jaccard_list, turnover_list, nestedness_list = [], [], []
    for sample_1 in stqdm(samples, desc='Pairwise comparisons'):
        sample_jaccard = []
        sample_turnover = []
        sample_nestedness = []
        for sample_2 in samples:
            j, t, n = jaccard_turnover_nestedness(df_pa[sample_1].values, df_pa[sample_2].values)
            sample_jaccard.append(j)
            sample_turnover.append(t)
            sample_nestedness.append(n)
        jaccard_list.append(sample_jaccard)
        turnover_list.append(sample_turnover)
        nestedness_list.append(sample_nestedness)

    df3_jaccard = pd.DataFrame(jaccard_list, index=samples, columns=samples)
    df3_turnover = pd.DataFrame(turnover_list, index=samples, columns=samples)
    df3_nestedness = pd.DataFrame(nestedness_list, index=samples, columns=samples)

    ## mean and stdev of all pairwise comparisons (each pair only once, without comparing a sample to itself)
    upper = np.triu(np.ones((len(samples), len(samples)), dtype=bool), k=1)
    summary = []
    for measure, df in zip(['Jaccard distance', 'Turnover', 'Nestedness'], [df3_jaccard, df3_turnover, df3_nestedness]):
        values = df.values[upper]
        values = values[~np.isnan(values)]
        summary.append([measure, round(np.mean(values), 2), round(np.std(values, ddof=1), 2)])
    summary_df = pd.DataFrame(summary, columns=['Measure', 'Mean', 'SD'])

    ####################################################################################################
    # Plot
    fig = go.Figure()
    if fig_mode == 'Starting point' or fig_mode == 'Adjacent samples':
        df = df1 if fig_mode == 'Starting point' else df2
        x_values = [i.split(" - ")[1] for i in df.index.tolist()]
        for c, measure in enumerate(['Jaccard distance', 'Turnover', 'Nestedness']):
            fig.add_trace(go.Scatter(x=x_values, y=df[measure].values.tolist(), name=measure, mode='lines+markers',
                                     line=dict(width=linewidth, color=colors[c]), marker=dict(size=scattersize*0.6, color=colors[c])))
        fig.update_yaxes(title='Beta diversity')
        fig.update_xaxes(dtick='linear')
        if fig_mode == 'Starting point':
            title = f'Comparison to the first sample ({samples[0]})'
        else:
            title = 'Comparison of adjacent samples'
    else:
        # density chart of all pairwise comparisons
        for c, (measure, df) in enumerate(zip(['Jaccard distance', 'Turnover', 'Nestedness'], [df3_jaccard, df3_turnover, df3_nestedness])):
            values = df.values[upper]
            values = values[~np.isnan(values)]
            y_values, bin_edges = np.histogram(values, bins=50, range=(0, 1))
            x_values = (bin_edges[:-1] + bin_edges[1:]) / 2
            fig.add_trace(go.Scatter(x=x_values, y=y_values, mode='lines', name=measure, line=dict(width=linewidth, color=colors[c])))
        fig.update_yaxes(rangemode='tozero', title='Number of comparisons')
        fig.update_xaxes(range=(0,1), title='Beta diversity')
        title = 'All pairwise comparisons'

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend, title=title)

    # Plot
    TTT_plotly_style(fig, y_axis='fraction' if fig_mode != 'All pairwise' else 'zero')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Summary
    col1, col2, col3 = st.columns(3)
    for col, row in zip([col1, col2, col3], summary):
        col.metric(f'⌀ {row[0]} (all pairs)', f'{row[1]} (±{row[2]})')

    # Export
    if fig_taxon == 'Hash':
        fig_taxon = st.session_state['TTT_hash'][:-1]
    suffix = f"{name}_{fig_level}_{fig_taxon}_nestedness_turnover"
    export_plot("Beta_diversity", f"{suffix}_{fig_mode.replace(' ', '_').lower()}", fig, "plotly")

    # Write each dataframe to a different worksheet
    active_project_path = st.session_state['active_project_path']
    with pd.ExcelWriter(analysis_folder("Beta_diversity") / f"{suffix}.xlsx", engine='xlsxwriter') as writer:
        summary_df.to_excel(writer, sheet_name='Summary', index=False)
        df1.to_excel(writer, sheet_name='Starting point')
        df2.to_excel(writer, sheet_name='Adjacent samples')
        df3_jaccard.to_excel(writer, sheet_name='Matrix (Jaccard)')
        df3_turnover.to_excel(writer, sheet_name='Matrix (Turnover)')
        df3_nestedness.to_excel(writer, sheet_name='Matrix (Nestedness)')
    export_script_values = {'taxon_level': st.session_state['nt_taxon'], 'sample_level': fig_level, 'comparison': fig_mode}
    export_analysis_script("Beta_diversity", f"{suffix}_{fig_mode.replace(' ', '_').lower()}", 'nestedness_turnover', export_script_values)

########################################################################################################################
# RDA

def rda_analysis():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    scattersize = st.session_state['TTT_scattersize']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()

    # Options
    group = st.session_state['rda_taxon'] # taxonomic level
    measure = st.session_state['rda_measure'] # reads or richness
    variables = st.session_state['rda_variables'] # explanatory (abiotic) variables
    color_level = st.session_state['rda_color_level'] # metadata used for the sample colors
    color_mode = st.session_state['rda_color']
    topx_taxa = st.session_state['rda_topx_taxa']
    topx_env = st.session_state['rda_topx_env']
    scale = st.session_state['rda_scale']
    showlabels = st.session_state['rda_showlabels']

    if len(variables) == 0:
        st.warning('Please select at least one explanatory variable!')
        return

    ####################################################################################################
    # Explanatory variables (only samples with values for all variables can be used)
    meta_enc = df_metadata_table.set_index('Samples').loc[df_samples, variables]
    meta_enc = meta_enc.apply(pd.to_numeric, errors='coerce')
    complete_samples = meta_enc.dropna().index.tolist()
    if len(complete_samples) < len(df_samples):
        st.warning(f'{len(df_samples) - len(complete_samples)} sample(s) without values for all selected variables were excluded.')
    samples = [i for i in complete_samples if df_taxon_table[i].sum() != 0] # empty samples cannot be used
    samples = samples_with_metadata(color_level, samples) # samples without a value for the color category are excluded
    meta_enc = meta_enc.loc[samples]

    if len(samples) <= len(variables) + 1:
        st.error(f'Not enough samples ({len(samples)}) for {len(variables)} explanatory variables!')
        return

    ####################################################################################################
    # Prepare table: taxa (columns) x samples (rows)
    sub_df = df_taxon_table[df_taxon_table[group] != '']
    if measure == 'Reads':
        # Hellinger transformation of the relative reads
        taxa_df = sub_df.groupby(group)[samples].sum().T
        taxa_rel = taxa_df.div(taxa_df.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
        taxa_hel = np.sqrt(taxa_rel.astype(float))
    else:
        # number of hashes per taxon (square root transformed)
        taxa_df = (sub_df[samples] != 0).groupby(sub_df[group]).sum().T
        taxa_hel = np.sqrt(taxa_df.astype(float))
    taxa_hel.columns = [str(i) for i in taxa_hel.columns]

    # standardise the explanatory variables (mean = 0, SD = 1)
    meta_scaled = (meta_enc - meta_enc.mean()) / meta_enc.std(ddof=0)
    constant_vars = meta_scaled.columns[meta_scaled.isna().all()].tolist()
    if constant_vars != []:
        st.error(f'These variables have the same value in all samples and cannot be used: {", ".join(constant_vars)}')
        return

    # RDA
    try:
        rda_res = rda(taxa_hel, meta_scaled)
    except Exception as e:
        st.error(f'RDA could not be calculated: {e}')
        return

    if rda_res.samples.shape[1] < 2:
        st.error('The RDA has less than 2 axes. Please select more explanatory variables!')
        return

    # Scores
    RDA_samples = rda_res.samples
    env_vectors = rda_res.biplot_scores
    features = rda_res.features

    ####################################################################################################
    # Sample colors
    sample_groups = metadata_for_samples(df_metadata_table, samples, color_level) if color_level != 'Samples' else ['Samples'] * len(samples)
    sorted_groups = sorted(set(sample_groups), key=str)
    if color_mode == 'Color scale':
        colors = get_colors_from_scale(st.session_state['TTT_colorscale'], len(sorted_groups))
    elif color_mode == 'Color sequence':
        colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(sorted_groups))
    else:
        colors = [st.session_state['TTT_color1']] * len(sorted_groups)
    group_colors = {j: colors[i] for i, j in enumerate(sorted_groups)}

    fig = go.Figure()

    # --- Samples ---
    for sample_group in sorted_groups:
        group_samples = [i for i, j in zip(samples, sample_groups) if j == sample_group]
        fig.add_trace(go.Scatter(
            x=RDA_samples.loc[group_samples].iloc[:, 0],
            y=RDA_samples.loc[group_samples].iloc[:, 1],
            mode='markers+text' if showlabels != 'Hide' else 'markers',
            text=group_samples,
            textposition=showlabels if showlabels != 'Hide' else None,
            name=str(sample_group),
            cliponaxis=False,
            showlegend=color_level != 'Samples',
            marker=dict(size=scattersize, color=group_colors[sample_group])
        ))

    # --- Taxa arrows ---
    # Compute importance (vector length in ordination space) and select the top X taxa
    feat = features.iloc[:, :2].copy()
    feat['importance'] = (feat.iloc[:, 0] ** 2 + feat.iloc[:, 1] ** 2) ** 0.5
    top_taxa = feat.nlargest(topx_taxa, 'importance').index
    for taxon in top_taxa:
        x_end = feat.loc[taxon].iloc[0] * scale
        y_end = feat.loc[taxon].iloc[1] * scale
        fig.add_trace(go.Scatter(x=[x_end], y=[y_end], mode='text', text=[taxon], textposition='top center', textfont=dict(color='grey'), cliponaxis=False, showlegend=False))
        fig.add_annotation(x=x_end, y=y_end, ax=0, ay=0, xref='x', yref='y', axref='x', ayref='y',
                           showarrow=True, arrowhead=3, arrowsize=1.5, arrowwidth=1.5, arrowcolor='darkgrey', text='')

    # --- Environmental arrows ---
    env = env_vectors.iloc[:, :2].copy()
    env['importance'] = (env.iloc[:, 0] ** 2 + env.iloc[:, 1] ** 2) ** 0.5
    top_env_vars = env.nlargest(topx_env, 'importance').index
    for var in top_env_vars:
        x_end = env.loc[var].iloc[0] * scale
        y_end = env.loc[var].iloc[1] * scale
        fig.add_trace(go.Scatter(x=[x_end], y=[y_end], mode='text', text=[f'<b>{var}</b>'], textposition='top center', cliponaxis=False, showlegend=False))
        fig.add_annotation(x=x_end, y=y_end, ax=0, ay=0, xref='x', yref='y', axref='x', ayref='y',
                           showarrow=True, arrowhead=3, arrowsize=1.5, arrowwidth=2, arrowcolor='black', text='')

    # Layout
    if group == 'Hash':
        group = st.session_state['TTT_hash'][:-1]
    fig.update_layout(
        template=template,
        title=f'RDA: {group} ({measure}) - constrained variance: {rda_res.proportion_explained.iloc[:len(variables)].sum() * 100:.1f}%',
        xaxis_title=f'RDA1 ({rda_res.proportion_explained.iloc[0] * 100:.1f}%)',
        yaxis_title=f'RDA2 ({rda_res.proportion_explained.iloc[1] * 100:.1f}%)',
        showlegend=showlegend,
        font_size=fontsize
    )
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))

    # Plot
    TTT_plotly_style(fig, y_axis='keep')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    ####################################################################################################
    # Association of each taxon with each variable (dot product of the vectors on RDA1/RDA2)
    results = []
    for var in env.index:
        env_vec = env.loc[var].iloc[:2].values
        if np.linalg.norm(env_vec) == 0:
            continue
        for taxon in feat.index:
            tax_vec = feat.loc[taxon].iloc[:2].values
            if np.linalg.norm(tax_vec) == 0:
                continue
            score = np.dot(env_vec, tax_vec)
            results.append([var, taxon, score, abs(score)])
    scores_df = pd.DataFrame(results, columns=['Variable', 'Taxon', 'Score', '|Score|'])
    scores_df = scores_df.sort_values('|Score|', ascending=False)

    st.write('Strongest taxon/variable associations (RDA1/RDA2):')
    st.dataframe(scores_df.head(10), hide_index=True)

    # Export
    suffix = f'{name}_{group}_{measure.replace(" ", "_")}_RDA'
    export_plot("Beta_diversity", suffix, fig, "plotly")
    export_script_values = {'taxon_level': st.session_state['rda_taxon'], 'measure': measure, 'variables': list(variables), 'color_level': color_level,
                            'top_taxa': topx_taxa, 'arrow_scale': scale}
    export_analysis_script("Beta_diversity", suffix, 'rda', export_script_values)
    active_project_path = st.session_state['active_project_path']
    with pd.ExcelWriter(analysis_folder("Beta_diversity") / f"{suffix}.xlsx", engine='xlsxwriter') as writer:
        scores_df.to_excel(writer, sheet_name='Taxon-Variable scores', index=False)
        rda_res.proportion_explained.to_frame('Proportion explained').to_excel(writer, sheet_name='Explained variance')
        RDA_samples.to_excel(writer, sheet_name='Sample scores')
        features.to_excel(writer, sheet_name='Taxon scores')
        env_vectors.to_excel(writer, sheet_name='Variable scores')

########################################################################################################################
# Population Dynamics
########################################################################################################################
# Haplotype Diversity: diversity of the haplotype (ESV) frequencies per taxon and site - more than the number of haplotypes
# Example: Population 1 (0.80, 0.05, 0.05, 0.05, 0.05) has 5 haplotypes, but is dominated by one (effective number ~1.5);
#          Population 2 (0.30, 0.35, 0.35) has only 3 haplotypes, but they are evenly distributed (effective number ~3)

HAPDIV_METRICS = {
    'Effective number of haplotypes (q=2)': 'Effective haplotypes (q=2)',
    'Effective number of haplotypes (q=1)': 'Effective haplotypes (q=1)',
    'Haplotype diversity (1 - Σp²)': 'Haplotype diversity',
    'Evenness (effective number / richness)': 'Evenness',
    'Frequency of the dominant haplotype': 'Dominant haplotype',
    'Haplotype richness': 'Haplotypes',
}

HAPDIV_HELP = """
All measures are calculated **per taxon and site** from the **haplotype frequencies** p₁, p₂, ... (the read proportions of the
haplotypes/ESVs of a taxon at a site, together 100%).

**Example** — Population 1: 80 / 5 / 5 / 5 / 5 % · Population 2: 30 / 35 / 35 %

| Measure | Population 1 | Population 2 | Meaning |
|---|---|---|---|
| **Haplotype richness (q=0)** | 5 | 3 | Number of haplotypes. Ignores the frequencies: a haplotype with 0.1% counts as much as one with 90%. |
| **Effective number of haplotypes (q=1)** | 2.18 | 2.99 | exp(Shannon). Every haplotype is weighted by its frequency. Rare haplotypes still count a little. |
| **Effective number of haplotypes (q=2)** | 1.54 | 2.99 | Inverse Simpson, 1 / Σp². Mainly the common haplotypes count; rare ones (and sequencing errors) hardly matter. |
| **Haplotype diversity (1 − Σp²)** | 0.35 | 0.67 | Probability that two randomly drawn reads belong to different haplotypes (0 = one haplotype, close to 1 = many equally common). Same idea as Nei's haplotype diversity, but without the correction for the number of individuals. |
| **Evenness (effective number / richness)** | 0.31 | 1.00 | q=2 divided by q=0. 1 = all haplotypes equally common, close to 0 = one haplotype dominates. Not defined for a single haplotype. |
| **Frequency of the dominant haplotype** | 0.80 | 0.35 | Share of the most common haplotype. |

**Effective number of haplotypes (Hill numbers):** the number of *equally common* haplotypes that would give the same diversity.
Population 1 has 5 haplotypes, but its diversity is the same as that of only ~1.5 equally common haplotypes.
The order **q** sets how much the rare haplotypes count: q=0 counts all equally (= richness), q=1 weights by frequency, q=2 focuses on the
common ones. The values always decrease (or stay the same) from q=0 to q=2 — they are only equal if all haplotypes are equally common.
Because all Hill numbers are "numbers of haplotypes", they can be compared directly with the richness.

**Plots**
- **Heatmap:** one measure for all taxa and sites. Colors are relative to the highest value of each taxon (optional); "All taxa" = all haplotypes of all taxa together.
  Spearman rho (optional): does the measure increase or decrease along the site order (e.g. river km)? Sites where a taxon was not found count as 0 for
  richness, effective numbers and haplotype diversity (and are left out for evenness and the dominant haplotype).
- **Haplotype frequencies:** the frequencies behind the heatmap for one taxon.
- **Diversity profile:** the effective number for q = 0 to 3. Flat = even haplotypes, steep = one dominant haplotype.
- **Richness vs. effective number:** how well does the richness reflect the diversity? Points on the 1:1 line = all haplotypes equally common.
  Spearman rho is shown for all taxa and sites and for those with at least 2 haplotypes (single haplotypes are always at 1/1 and increase rho).

**Please note:** read proportions are only a proxy for the haplotype frequencies in a population — they can be affected by PCR and primer bias
and by how much DNA individuals release. Use the measures to compare sites and taxa within a dataset. Rare haplotypes can be sequencing
errors or NUMTs: use the min. haplotype frequency and min. reads filters (q=2 is the least affected).
"""

def haplotype_frequency_metrics(frequencies):
    """ Diversity of one set of haplotype frequencies (sum = 1) """
    p = np.array([i for i in frequencies if i > 0])
    richness = len(p)
    sum_p2 = (p ** 2).sum()
    shannon = -(p * np.log(p)).sum()
    return {'Haplotypes': richness,
            'Effective haplotypes (q=1)': round(np.exp(shannon), 3), # Hill number q=1 (exp. Shannon): all haplotypes weighted by their frequency
            'Effective haplotypes (q=2)': round(1 / sum_p2, 3), # Hill number q=2 (inverse Simpson): number of equally common haplotypes
            'Haplotype diversity': round(1 - sum_p2, 3), # Gini-Simpson: probability that two reads belong to different haplotypes
            'Evenness': round((1 / sum_p2) / richness, 3) if richness > 1 else np.nan, # 1 = all haplotypes equally common
            'Dominant haplotype': round(p.max(), 3)}

def haplotype_diversity():
    name = st.session_state['table_display_name'].stem
    fontsize = st.session_state['TTT_fontsize']
    df_taxon_table = st.session_state['df_taxon_table']
    df_metadata_table = st.session_state['df_metadata_table']
    taxon_level = st.session_state['hapdiv_level']
    site_level = st.session_state['hapdiv_site']
    min_reads = st.session_state['hapdiv_min_reads']
    min_frequency = st.session_state['hapdiv_min_frequency'] / 100
    metric_name = st.session_state['hapdiv_metric']
    metric = HAPDIV_METRICS[metric_name]
    show_values = st.session_state['hapdiv_values']
    row_scale = st.session_state['hapdiv_row_scale'] # colors relative to the highest value of each taxon
    use_spearman = st.session_state['hapdiv_spearman'] # Spearman correlation between the measure and the site order (e.g. river km)
    site_order = st.session_state['hapdiv_site_order']

    # Sites: single samples or metadata groups (samples without a value are excluded, reads of a site are summed)
    samples = samples_with_metadata(site_level, st.session_state['df_samples'])
    if site_level == 'Samples':
        site_of_sample = pd.Series(samples, index=samples)
        sites = samples
    else:
        site_values = df_metadata_table.set_index('Samples').loc[samples, site_level]
        # whole numbers without decimals (e.g. river km 3.0 -> 3)
        site_of_sample = site_values.map(lambda i: str(int(i)) if isinstance(i, float) and i.is_integer() else str(i))
        sites = list(dict.fromkeys(site_of_sample.values))
    if site_order == 'Alphabetical / numerical':
        sites = sorted(sites, key=lambda i: (0, float(i), '') if pd.notna(pd.to_numeric(i, errors='coerce')) else (1, 0, str(i)))
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].T.groupby(site_of_sample).sum().T # ESVs x sites
    reads.insert(0, 'Taxon', df[taxon_level].values)

    # Haplotype frequencies and diversity per taxon and site
    rows = []
    for taxon, df_taxon in reads.groupby('Taxon'):
        for site in sites:
            haplotype_reads = df_taxon[site]
            total = haplotype_reads.sum()
            if total < min_reads:
                continue # taxon not (or too rarely) found at this site
            frequencies = haplotype_reads / total
            frequencies = frequencies[frequencies >= max(min_frequency, 1e-12)]
            frequencies = frequencies / frequencies.sum() # rare haplotypes removed -> frequencies sum up to 1 again
            rows.append({'Taxon': taxon, 'Site': site, 'Reads': int(total), **haplotype_frequency_metrics(frequencies.values)})
    results_df = pd.DataFrame(rows)
    if results_df.empty:
        st.warning(f'No taxon has at least {min_reads} reads at any site.')
        return

    # Row for all taxa together (all haplotypes of all taxa, e.g. "Fish community")
    community_name = 'All taxa'
    if st.session_state['hapdiv_community']:
        for site in sites:
            haplotype_reads = reads[site]
            total = haplotype_reads.sum()
            if total >= min_reads:
                frequencies = haplotype_reads / total
                frequencies = frequencies[frequencies >= max(min_frequency, 1e-12)]
                rows.append({'Taxon': community_name, 'Site': site, 'Reads': int(total), **haplotype_frequency_metrics((frequencies / frequencies.sum()).values)})
        results_df = pd.DataFrame(rows)

    # Heatmap: taxa (rows) x sites (columns)
    # Not found at a site = 0 for counts (haplotypes, effective number, diversity); empty for evenness and dominant haplotype
    absent_value = 0 if metric in ['Haplotypes', 'Effective haplotypes (q=1)', 'Effective haplotypes (q=2)', 'Haplotype diversity'] else np.nan
    matrix = results_df.pivot(index='Taxon', columns='Site', values=metric).reindex(columns=[i for i in sites if i in results_df['Site'].values]).fillna(absent_value)
    # Taxa with the same value at all sites are not shown (as in the table)
    constant = [i for i in matrix.index if matrix.loc[i].nunique(dropna=True) <= 1 and i != community_name]
    matrix = matrix.drop(index=constant)
    spearman_df = None # Spearman results (if selected)
    if constant != []:
        st.info(f'{len(constant)} taxa have the same value at all sites - they are listed in the table, but not shown in the heatmap.')
    if matrix.empty:
        st.warning('No taxon to show.')
    else:
        # Order: all taxa on top, then the taxa with the most haplotypes (ESVs)
        n_esvs = df[taxon_level].value_counts()
        taxa_order = sorted([i for i in matrix.index if i != community_name], key=lambda i: (-n_esvs.get(i, 0), str(i)))
        matrix = matrix.loc[([community_name] if community_name in matrix.index else []) + taxa_order]

        # Spearman correlation per taxon: measure vs. site order (site values if they are numbers, e.g. river km, otherwise their position)
        site_positions = pd.to_numeric(pd.Series(matrix.columns), errors='coerce')
        if site_positions.isna().any():
            site_positions = pd.Series(range(len(matrix.columns)))
        spearman = {}
        if use_spearman:
            for taxon in matrix.index:
                values = matrix.loc[taxon].values
                found = ~pd.isna(values)
                if found.sum() >= 3 and len(set(values[found])) > 1:
                    rho, p = stats.spearmanr(site_positions.values[found], values[found])
                    spearman[taxon] = (rho, p)

        # Row labels: taxon (italic if genus/species) + rho and p; bold = significant (p < 0.05)
        names = set([i for i in df_taxon_table['Species'].unique().tolist() + df_taxon_table['Genus'].unique().tolist() if re.fullmatch(r'[A-Z][a-z-]+( .+)?', str(i))])
        row_labels = []
        for taxon in matrix.index:
            label = f'<i>{taxon}</i>' if taxon in names else str(taxon)
            if taxon in spearman:
                rho, p = spearman[taxon]
                rho_text, p_text = convert_r_p(rho, p)
                label = f'{label} (rho={rho_text} p={p_text})'
                label = f'<b>{label}</b>' if p < 0.05 else label
            row_labels.append(label)

        # Colors: relative to the highest value of each taxon (as in the values shown in each row), or absolute
        z = matrix.div(matrix.max(axis=1).replace(0, np.nan), axis=0) if row_scale else matrix
        z_max = 1 if row_scale else {'Haplotype diversity': 1, 'Evenness': 1, 'Dominant haplotype': 1}.get(metric, np.nanmax(matrix.values))
        text = matrix.map(lambda v: '' if pd.isna(v) or v == 0 else (f'{v:.0f}' if metric == 'Haplotypes' else f'{v:.2f}')).values if show_values else None
        fig = go.Figure(go.Heatmap(z=z.values, x=[str(i) for i in matrix.columns], y=row_labels, text=text, customdata=matrix.values,
                                   texttemplate='%{text}' if show_values else None, textfont=dict(size=10),
                                   colorscale=st.session_state['hapdiv_colorscale'], zmin=0, zmax=z_max, xgap=0.2, ygap=0.2, showscale=not row_scale,
                                   colorbar=dict(title=metric), hovertemplate='%{y} | %{x}<br>' + metric + ': %{customdata}<extra></extra>'))
        # line below the "all taxa" row
        if community_name in matrix.index:
            fig.add_shape(type='line', xref='paper', yref='y', x0=0, x1=1, y0=0.5, y1=0.5, line=dict(color='black', width=3), layer='above')
        fig.update_yaxes(autorange='reversed', title_text='', showgrid=False, ticks='')
        fig.update_xaxes(title_text=site_level, showgrid=False, dtick=1, tickangle=-90 if len(matrix.columns) > 8 else 0)
        fig.update_layout(template=st.session_state['TTT_template'], font_size=fontsize, height=max(450, 30 * len(matrix) + 250))
        TTT_plotly_style(fig, f'{metric_name} per {taxon_level.lower()} and {site_level.lower()}', y_axis='keep')
        fig.update_xaxes(showgrid=False)
        fig.update_yaxes(showgrid=False)
        st.plotly_chart(fig, config=st.session_state['TTT_config'])
        st.caption(('Colors are relative to the highest value of each taxon. ' if row_scale else '') +
                   ('Spearman rho: measure vs. site order (bold = p < 0.05).' if use_spearman else ''))
        export_plot('Haplotype_diversity', f'{name}_{metric.replace(" ", "_").replace("(", "").replace(")", "").replace("=", "")}_{taxon_level}_{site_level}', fig, 'plotly')
        export_script_values = {'taxon_level': taxon_level, 'site_level': site_level, 'min_reads': min_reads,
                                'min_frequency': st.session_state['hapdiv_min_frequency'], 'heatmap_measure': metric}
        export_analysis_script('Haplotype_diversity', f'{name}_{metric.replace(" ", "_").replace("(", "").replace(")", "").replace("=", "")}_{taxon_level}_{site_level}', 'haplotype_diversity', export_script_values)
        if spearman != {}:
            spearman_df = pd.DataFrame([[t, metric, round(r, 3), p] for t, (r, p) in spearman.items()], columns=['Taxon', 'Measure', 'rho', 'p'])

    # Table and export
    st.dataframe(results_df, hide_index=True)
    output_file = analysis_folder('Haplotype_diversity') / f'{name}_haplotype_diversity_{taxon_level}_{site_level}.xlsx'
    os.makedirs(output_file.parent, exist_ok=True)
    with pd.ExcelWriter(output_file, engine='xlsxwriter') as writer:
        results_df.to_excel(writer, sheet_name='Per taxon and site', index=False)
        if spearman_df is not None:
            spearman_df.to_excel(writer, sheet_name='Spearman', index=False)
        for sheet_metric in HAPDIV_METRICS.values():
            results_df.pivot(index='Taxon', columns='Site', values=sheet_metric).to_excel(writer, sheet_name=sheet_metric[:31])
    st.success(f'Saved the table as "Haplotype_diversity/{output_file.name}" (one sheet per measure).')

########################################################################################################################
# Hill numbers: effective number of haplotypes of order q (q=0: richness, q=1: exp. Shannon, q=2: inverse Simpson)

def hill_number(frequencies, q):
    p = np.array([i for i in frequencies if i > 0])
    if q == 1:
        return np.exp(-(p * np.log(p)).sum())
    return (p ** q).sum() ** (1 / (1 - q))

def haplotype_frequencies_per_site():
    # Haplotype frequencies per taxon and site (same settings as the haplotype diversity: sites, min. reads, min. frequency)
    # returns {(taxon, site): frequencies} and the list of sites
    df_taxon_table = st.session_state['df_taxon_table']
    df_metadata_table = st.session_state['df_metadata_table']
    taxon_level = st.session_state['hapdiv_level']
    site_level = st.session_state['hapdiv_site']
    min_reads = st.session_state['hapdiv_min_reads']
    min_frequency = st.session_state['hapdiv_min_frequency'] / 100

    samples = samples_with_metadata(site_level, st.session_state['df_samples'])
    if site_level == 'Samples':
        site_of_sample = pd.Series(samples, index=samples)
    else:
        site_values = df_metadata_table.set_index('Samples').loc[samples, site_level]
        site_of_sample = site_values.map(lambda i: str(int(i)) if isinstance(i, float) and i.is_integer() else str(i))
    sites = list(dict.fromkeys(site_of_sample.values))
    if st.session_state['hapdiv_site_order'] == 'Alphabetical / numerical':
        sites = sorted(sites, key=lambda i: (0, float(i), '') if pd.notna(pd.to_numeric(i, errors='coerce')) else (1, 0, str(i)))

    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].T.groupby(site_of_sample).sum().T # ESVs x sites
    taxa = df[taxon_level].values

    frequencies = {}
    for taxon in list(dict.fromkeys(taxa)) + ['All taxa']:
        taxon_reads = reads if taxon == 'All taxa' else reads[taxa == taxon]
        for site in sites:
            total = taxon_reads[site].sum()
            if total < min_reads:
                continue
            f = taxon_reads[site] / total
            f = f[f >= max(min_frequency, 1e-12)]
            frequencies[(taxon, site)] = (f / f.sum()).values
    return frequencies, sites

def hill_profile_plot():
    # Diversity profile of one taxon: effective number of haplotypes for q = 0 ... 3, one line per site
    name = st.session_state['table_display_name'].stem
    taxon = st.session_state['hill_taxon']
    site_level = st.session_state['hapdiv_site']
    frequencies, sites = haplotype_frequencies_per_site()
    sites = [s for s in sites if (taxon, s) in frequencies]
    if sites == []:
        st.warning(f'{taxon} has less than {st.session_state["hapdiv_min_reads"]} reads at all sites.')
        return

    q_values = np.round(np.arange(0, 3.01, 0.05), 2)
    profiles = pd.DataFrame({site: [hill_number(frequencies[(taxon, site)], q) for q in q_values] for site in sites}, index=q_values)
    profiles.index.name = 'q'

    fig = go.Figure()
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(sites))
    for site, color in zip(sites, colors):
        fig.add_trace(go.Scatter(x=q_values, y=profiles[site], mode='lines', name=str(site), legendgroup=str(site), line=dict(color=color, width=2),
                                 hovertemplate=f'{site}<br>q=%{{x}}: %{{y:.2f}}<extra></extra>'))
        # points at q = 0, 1, 2 and 3 (richness, exp. Shannon, inverse Simpson, ...)
        fig.add_trace(go.Scatter(x=[0, 1, 2, 3], y=profiles.loc[[0.0, 1.0, 2.0, 3.0], site], mode='markers', cliponaxis=False, legendgroup=str(site), showlegend=False,
                                 marker=dict(color=color, size=st.session_state['TTT_scattersize'], line=dict(color='black', width=0.5)), hoverinfo='skip'))
    # explanation of each order q directly in the axis labels
    fig.update_xaxes(title_text='Order q (rare haplotypes count less and less →)', tickvals=[0, 1, 2, 3], range=[-0.3, 3.3], tickangle=0,
                     ticktext=['<b>q=0</b><br>Richness<br>(all equal)',
                               '<b>q=1</b><br>exp. Shannon<br>(by frequency)',
                               '<b>q=2</b><br>Inv. Simpson<br>(common ones)',
                               '<b>q=3</b><br>Dominant<br>haplotype'])
    fig.update_yaxes(title_text='Effective number of haplotypes')
    fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], showlegend=st.session_state['TTT_showlegend'],
                      legend_title_text=site_level)
    TTT_plotly_style(fig, f'Haplotype diversity profile of {taxon}')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    st.caption('Flat line = all haplotypes equally common. Steep drop from q=0 to q=2 = one dominant haplotype and many rare ones.')

    suffix = f'{name}_hill_profile_{re.sub(r"[^A-Za-z0-9]+", "_", str(taxon))}_{site_level}'
    export_plot('Haplotype_diversity', suffix, fig, 'plotly')
    export_script_values = {'taxon_level': st.session_state['hapdiv_level'], 'taxon': taxon, 'site_level': site_level,
                            'min_reads': st.session_state['hapdiv_min_reads'], 'min_frequency': st.session_state['hapdiv_min_frequency']}
    export_analysis_script('Haplotype_diversity', suffix, 'hill_profile', export_script_values)
    profiles.round(4).to_excel(analysis_folder('Haplotype_diversity') / f'{suffix}.xlsx')

def hill_richness_comparison():
    # Haplotype richness (q=0) vs. effective number of haplotypes (q=1 or q=2) for all taxa and sites
    name = st.session_state['table_display_name'].stem
    q = st.session_state['hill_q']
    site_level = st.session_state['hapdiv_site']
    frequencies, sites = haplotype_frequencies_per_site()

    df = pd.DataFrame([{'Taxon': taxon, 'Site': site, 'Haplotypes (q=0)': len(f),
                        'Effective haplotypes (q=1)': round(hill_number(f, 1), 3), 'Effective haplotypes (q=2)': round(hill_number(f, 2), 3)}
                       for (taxon, site), f in frequencies.items() if taxon != 'All taxa'])
    if df.empty:
        st.warning('No taxon with enough reads.')
        return
    y_col = f'Effective haplotypes (q={q})'

    # Spearman: does the richness reflect the frequency-based diversity?
    # 1) all taxa x sites, 2) only taxa x sites with at least 2 haplotypes (single haplotypes are always at 1/1 and increase rho)
    spearman_rows = []
    for comparison, sub in [('All', df), ('≥ 2 haplotypes', df[df['Haplotypes (q=0)'] >= 2])]:
        if len(sub) >= 3 and sub['Haplotypes (q=0)'].nunique() > 1:
            rho, p = stats.spearmanr(sub['Haplotypes (q=0)'], sub[y_col])
            spearman_rows.append([comparison, len(sub), rho, p])
    spearman_text = '<br>'.join(f'{c} (n={n}): rho={convert_r_p(r, p)[0]}, p={convert_r_p(r, p)[1]}' for c, n, r, p in spearman_rows)

    fig = go.Figure()
    max_value = df['Haplotypes (q=0)'].max()
    fig.add_trace(go.Scatter(x=[0, max_value], y=[0, max_value], mode='lines', line=dict(color='grey', dash='dash', width=1),
                             name='1:1 (all haplotypes equally common)', hoverinfo='skip'))
    taxa = sorted(df['Taxon'].unique(), key=str)
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(taxa))
    rng = np.random.default_rng(1)
    for taxon, color in zip(taxa, colors):
        sub = df[df['Taxon'] == taxon]
        jitter = rng.uniform(-0.15, 0.15, len(sub)) # richness is a whole number - small jitter so that points do not overlap
        fig.add_trace(go.Scatter(x=sub['Haplotypes (q=0)'] + jitter, y=sub[y_col], mode='markers', name=str(taxon), text=sub['Site'],
                                 marker=dict(color=color, size=st.session_state['TTT_scattersize'], line=dict(color='black', width=0.5)),
                                 hovertemplate=f'{taxon} | %{{text}}<br>Haplotypes: %{{customdata}}<br>Effective (q={q}): %{{y:.2f}}<extra></extra>',
                                 customdata=sub['Haplotypes (q=0)']))
    fig.update_xaxes(title_text='Haplotype richness (q=0)', dtick=1)
    fig.update_yaxes(title_text=f'Effective number of haplotypes (q={q})')
    fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], showlegend=st.session_state['TTT_showlegend'])
    # Spearman results in a box in the upper left corner (does not cut off like a long title)
    fig.add_annotation(text=f'<b>Spearman</b><br>{spearman_text}', xref='paper', yref='paper', x=0.02, y=0.98, xanchor='left', yanchor='top',
                       showarrow=False, align='left', bgcolor='rgba(255,255,255,0.85)', bordercolor='black', borderwidth=0.5,
                       font=dict(size=st.session_state['TTT_fontsize'] * 0.8))
    TTT_plotly_style(fig, f'Haplotype richness vs. effective number (q={q})')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    st.caption(f'Each point = one taxon at one {site_level.lower()}. Points below the 1:1 line: the haplotypes are not equally common, '
               'so richness overestimates the diversity.')

    suffix = f'{name}_richness_vs_hill_q{q}_{site_level}'
    export_plot('Haplotype_diversity', suffix, fig, 'plotly')
    export_script_values = {'taxon_level': st.session_state['hapdiv_level'], 'site_level': site_level, 'q': q,
                            'min_reads': st.session_state['hapdiv_min_reads'], 'min_frequency': st.session_state['hapdiv_min_frequency']}
    export_analysis_script('Haplotype_diversity', suffix, 'richness_vs_hill', export_script_values)
    with pd.ExcelWriter(analysis_folder('Haplotype_diversity') / f'{suffix}.xlsx', engine='xlsxwriter') as writer:
        df.to_excel(writer, sheet_name='Per taxon and site', index=False)
        pd.DataFrame([[f'Haplotypes (q=0) vs. {y_col}', c, n, r, p] for c, n, r, p in spearman_rows],
                     columns=['Comparison', 'Taxa x sites', 'n', 'rho', 'p']).to_excel(writer, sheet_name='Spearman', index=False)

def haplotype_frequency_plot():
    # Haplotype frequencies of one taxon per site (stacked bars, 100% per site)
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table']
    df_metadata_table = st.session_state['df_metadata_table']
    taxon_level = st.session_state['hapdiv_level']
    site_level = st.session_state['hapdiv_site']
    taxon = st.session_state['hapdiv_taxon']
    min_reads = st.session_state['hapdiv_min_reads']

    samples = samples_with_metadata(site_level, st.session_state['df_samples'])
    site_of_sample = pd.Series(samples, index=samples) if site_level == 'Samples' else df_metadata_table.set_index('Samples').loc[samples, site_level].astype(str)
    df = df_taxon_table[df_taxon_table[taxon_level] == taxon]
    reads = df[samples].T.groupby(site_of_sample, sort=False).sum().T
    reads.index = df['Hash'].astype(str).values
    reads = reads.loc[reads.sum(axis=1) > 0, reads.sum() >= min_reads]
    if reads.empty:
        st.warning(f'{taxon} has less than {min_reads} reads at all sites.')
        return
    frequencies = reads / reads.sum() * 100
    frequencies = frequencies.loc[frequencies.mean(axis=1).sort_values(ascending=False).index] # most common haplotype first
    reads = reads.loc[frequencies.index]
    full_hashes = frequencies.index.tolist()
    frequencies.index = [i[:8] for i in full_hashes] # short IDs in the plot

    fig = go.Figure()
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(frequencies))
    for haplotype, color in zip(frequencies.index, colors):
        fig.add_trace(go.Bar(x=[str(i) for i in frequencies.columns], y=frequencies.loc[haplotype], name=haplotype, marker_color=color,
                             hovertemplate=f'{haplotype}<br>%{{x}}: %{{y:.1f}}%<extra></extra>'))
    fig.update_layout(barmode='stack', template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'],
                      showlegend=st.session_state['TTT_showlegend'], legend_title_text=st.session_state['TTT_hash'])
    fig.update_yaxes(title_text='Haplotype frequency (%)')
    fig.update_xaxes(title_text=site_level)
    TTT_plotly_style(fig, f'Haplotype frequencies of {taxon}', y_axis='percent')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    suffix = f'{name}_haplotype_frequencies_{re.sub(r"[^A-Za-z0-9]+", "_", str(taxon))}_{site_level}'
    export_plot('Haplotype_diversity', suffix, fig, 'plotly')

    # Excel: frequencies (%) and reads per haplotype and site
    output_file = analysis_folder('Haplotype_diversity') / f'{suffix}.xlsx'
    with pd.ExcelWriter(output_file, engine='xlsxwriter') as writer:
        for sheet, table in [('Frequencies (%)', frequencies.round(3)), ('Reads', reads)]:
            table = table.copy()
            table.index = full_hashes
            table.insert(0, taxon_level, taxon)
            table.index.name = 'Hash'
            table.to_excel(writer, sheet_name=sheet)
    st.success(f'Saved the frequencies as "Haplotype_diversity/{output_file.name}".')
    export_script_values = {'taxon_level': taxon_level, 'taxon': taxon, 'site_level': site_level, 'min_reads': min_reads}
    export_analysis_script('Haplotype_diversity', suffix, 'haplotype_frequencies', export_script_values)

def haplotype_distribution():
    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    TTT_colorscale = st.session_state['TTT_colorscale']
    TTT_colorsequence = st.session_state['TTT_colorsequence']
    TTT_color1 = st.session_state['TTT_color1']
    TTT_jitter = st.session_state['TTT_jitter']
    TTT_linewidth = st.session_state['TTT_linewidth']
    TTT_scattersize = st.session_state['TTT_scattersize'] * 0.5
    TTT_hash = st.session_state['TTT_hash']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    # Options
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()
    haplotype_taxa = st.session_state['haplotype_taxa']
    haplotype_level = st.session_state['haplotype_level']
    haplotype_mode = st.session_state['haplotype_mode']

    colors = get_colors_from_scale(TTT_colorscale, len(haplotype_taxa))

    fig = go.Figure()
    output_lst = []
    for c, haplotype_taxon in enumerate(haplotype_taxa):
        sub_df = df_taxon_table[df_taxon_table[haplotype_level] == haplotype_taxon]

        y_values = (sub_df[df_samples] != 0).sum().tolist()


        if haplotype_mode == 'Scatter':
            fig.add_trace(go.Scatter(x=df_samples, y=y_values,
                                     marker=dict(color=colors[c]),
                                     name=haplotype_taxon, cliponaxis=False))
            fig.update_yaxes(rangemode='tozero', title=TTT_hash)
            fig.update_xaxes(dtick='linear')

        elif haplotype_mode == 'Bar':
            fig.add_trace(go.Bar(x=df_samples, y=y_values,
                                 marker=dict(color=colors[c]),
                                 name=haplotype_taxon))
            fig.update_yaxes(rangemode='tozero', title=TTT_hash)
            fig.update_xaxes(dtick='linear')
            fig.update_layout(barmode='stack')
        output_lst.append([haplotype_taxon] + y_values)

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend, title=f'{haplotype_level}-level {TTT_hash}')

    # Plot
    TTT_plotly_style(fig)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    export_plot('Haplotypes', f'{name}_{haplotype_level}_{haplotype_mode}', fig, 'plotly')

    # Dataframe
    res_df = pd.DataFrame(output_lst, columns=['Taxon'] + df_samples)
    export_table("Haplotypes", f'{name}_{haplotype_level}_{haplotype_mode}', res_df, "xlsx")
    export_script_values = {'taxon_level': haplotype_level, 'selected_taxa': list(haplotype_taxa), 'display_mode': haplotype_mode}
    export_analysis_script('Haplotypes', f'{name}_{haplotype_level}_{haplotype_mode}', 'haplotype_distribution', export_script_values)

########################################################################################################################
# Phylogenetic Tree & Haplotype Network
# Taxon Table -> FASTA -> alignment -> distance matrix -> tree (Neighbor-Joining/UPGMA) or network (minimum spanning network)

def run_with_live_log(command, title, log_file=None):
    """ Runs an external program (e.g. IQ-TREE, PICRUSt2) and shows its last output lines live in the app """
    st.write(f'**{title}**')
    log_box = st.empty()
    lines = []
    process = subprocess.Popen([str(i) for i in command], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    for line in process.stdout:
        lines.append(line.rstrip())
        log_box.code('\n'.join(lines[-8:]), language=None)
    process.wait()
    if log_file is not None:
        with open(log_file, 'w') as f:
            f.write('\n'.join(lines))
    return process.returncode, lines

def find_program(names):
    # first installed program of the list (e.g. ['iqtree3', 'iqtree2', 'iqtree'])
    import shutil
    for name in names:
        if shutil.which(name) is not None:
            return name
    return None

def phylo_selection():
    # Collect the selected hashes and their sequences + tip labels
    df_taxon_table = st.session_state['df_taxon_table']
    df_samples = st.session_state['df_samples']
    phylo_level = st.session_state['phylo_level'] # taxonomic level used to select the taxa
    phylo_taxa = st.session_state['phylo_taxa'] # selected taxa
    phylo_label = st.session_state['phylo_label'] # additional tip label (or 'None')
    phylo_id_length = st.session_state['phylo_id_length'] # number of characters of the hash shown

    df = df_taxon_table[df_taxon_table[phylo_level].isin(phylo_taxa)].copy()
    df = df[df[df_samples].sum(axis=1) != 0]

    # Tip labels: hash ID (shortened) and optionally a taxonomic level
    labels = []
    for hash, row in zip(df['Hash'].values.tolist(), df.to_dict('records')):
        label = str(hash)[:phylo_id_length]
        if phylo_label != 'None' and row[phylo_label] != '':
            label = f'{label} {row[phylo_label]}'
        labels.append(label)

    # Labels must be unique (e.g. if the IDs are shortened too much)
    seen = {}
    for i, label in enumerate(labels):
        if label in seen:
            seen[label] += 1
            labels[i] = f'{label} ({seen[label]})'
        else:
            seen[label] = 1

    df['TTT_label'] = labels
    df['TTT_reads'] = df[df_samples].sum(axis=1)
    df['TTT_occurrence'] = (df[df_samples] != 0).sum(axis=1)
    return df

@st.cache_data(show_spinner=False, max_entries=5)
def calculate_sequence_differences(hashes, sequences, method):
    """
    Returns two matrices (hashes x hashes):
    n_diff = number of differences (mismatches + gaps)
    p_dist = proportion of differences (p-distance)
    and the aligned sequences (MAFFT only, else None)
    """
    n = len(sequences)
    n_diff = np.zeros((n, n))
    p_dist = np.zeros((n, n))
    aligned = None

    if method == 'MAFFT':
        # Multiple sequence alignment with MAFFT
        import tempfile
        from Bio import SeqIO
        with tempfile.TemporaryDirectory() as tmp:
            fasta_in = Path(tmp) / 'input.fasta'
            with open(fasta_in, 'w') as f:
                for i, seq in enumerate(sequences):
                    f.write(f'>{i}\n{seq}\n')
            result = subprocess.run(['mafft', '--auto', '--quiet', str(fasta_in)], capture_output=True, text=True)
            fasta_out = Path(tmp) / 'aligned.fasta'
            with open(fasta_out, 'w') as f:
                f.write(result.stdout)
            records = {int(r.id): str(r.seq).upper() for r in SeqIO.parse(fasta_out, 'fasta')}

        # MAFFT failed or returned an unexpected result -> use the pairwise alignments instead
        aligned = [records.get(i, '') for i in range(n)]
        if result.returncode != 0 or len(set([len(i) for i in aligned])) != 1 or '' in aligned:
            aligned = None
            method = 'Pairwise (Biopython)'

    if method == 'MAFFT':
        # Count the differences in the alignment (positions where both sequences have a gap are ignored)
        arr = np.array([list(i) for i in aligned])
        for i in range(n):
            both_gaps = (arr == '-') & (arr[i] == '-')
            diffs = ((arr != arr[i]) & ~both_gaps).sum(axis=1)
            length = (~both_gaps).sum(axis=1)
            n_diff[i] = diffs
            p_dist[i] = diffs / length
    else:
        # Pairwise global alignments with Biopython (no extra software needed)
        from Bio import Align
        aligner = Align.PairwiseAligner(mode='global', match_score=1, mismatch_score=-1, open_gap_score=-3, extend_gap_score=-1)
        for i in stqdm(range(n), desc='Pairwise alignments'):
            for j in range(i+1, n):
                counts = aligner.align(sequences[i], sequences[j])[0].counts()
                diffs = counts.mismatches + counts.gaps
                length = counts.identities + counts.mismatches + counts.gaps
                n_diff[i, j] = n_diff[j, i] = diffs
                p_dist[i, j] = p_dist[j, i] = diffs / length

    return n_diff, p_dist, aligned, method

def phylo_distances(df):
    # Alignment method: MAFFT if installed, otherwise Biopython pairwise alignments
    import shutil
    if st.session_state['phylo_alignment'] == 'MAFFT' and shutil.which('mafft') is None:
        st.warning('MAFFT was not found - using Biopython pairwise alignments instead. To install MAFFT: conda install -c bioconda mafft')
        method = 'Pairwise (Biopython)'
    else:
        method = st.session_state['phylo_alignment']

    hashes = tuple(df['Hash'].values.tolist())
    sequences = tuple([str(i).upper().replace(' ', '') for i in df['Seq'].values.tolist()])
    with st.spinner(f'Aligning {len(sequences)} sequences ({method})...'):
        n_diff, p_dist, aligned, used_method = calculate_sequence_differences(hashes, sequences, method)
    if used_method != method:
        st.warning('MAFFT did not return a valid alignment - Biopython pairwise alignments were used instead.')
    method = used_method

    # Export FASTA (+ alignment)
    name = st.session_state['table_display_name'].stem
    output_folder = analysis_folder('Phylogeny')
    os.makedirs(output_folder, exist_ok=True)
    with open(output_folder / f'{name}_phylogeny.fasta', 'w') as f:
        for label, seq in zip(df['TTT_label'], sequences):
            f.write(f'>{label}\n{seq}\n')
    if aligned is not None:
        with open(output_folder / f'{name}_phylogeny_aligned.fasta', 'w') as f:
            for label, seq in zip(df['TTT_label'], aligned):
                f.write(f'>{label}\n{seq}\n')

    labels = df['TTT_label'].values.tolist()
    export_table('Phylogeny', f'{name}_differences', pd.DataFrame(n_diff.astype(int), index=labels, columns=labels), 'xlsx', True)
    return n_diff, p_dist, method, aligned

def phylogenetic_tree():
    from Bio import Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    name = st.session_state['table_display_name'].stem
    fontsize = st.session_state['TTT_fontsize']
    tree_method = st.session_state['phylo_tree_method']

    df = phylo_selection()
    if len(df) < 3:
        st.warning('Please select at least 3 sequences!')
        return
    if len(df) > 300:
        st.warning(f'{len(df)} sequences selected - please select max. 300 sequences (the tree would not be readable and the alignment takes very long).')
        return

    # Maximum likelihood needs IQ-TREE and a multiple alignment (MAFFT)
    iqtree = find_program(['iqtree3', 'iqtree2', 'iqtree'])
    if tree_method == 'Maximum Likelihood (IQ-TREE)':
        if iqtree is None:
            st.warning('IQ-TREE was not found - a Neighbor-Joining tree is calculated instead. To install IQ-TREE: conda install -c bioconda iqtree')
            tree_method = 'Neighbor-Joining'
        elif find_program(['mafft']) is None:
            st.warning('IQ-TREE needs a multiple alignment, but MAFFT was not found - a Neighbor-Joining tree is calculated instead. To install MAFFT: conda install -c bioconda mafft')
            tree_method = 'Neighbor-Joining'
        else:
            st.session_state['phylo_alignment'] = 'MAFFT'

    n_diff, p_dist, method, aligned = phylo_distances(df)
    labels = df['TTT_label'].values.tolist()

    if tree_method == 'Maximum Likelihood (IQ-TREE)' and aligned is None:
        st.warning('No multiple alignment available - a Neighbor-Joining tree is calculated instead.')
        tree_method = 'Neighbor-Joining'

    if tree_method == 'Maximum Likelihood (IQ-TREE)':
        # IQ-TREE: best substitution model (ModelFinder) + 1000 ultrafast bootstraps
        output_folder = analysis_folder('Phylogeny')
        prefix = output_folder / f'{name}_iqtree'
        aln_fasta = output_folder / f'{name}_iqtree_input.fasta'
        with open(aln_fasta, 'w') as f:
            for i, seq in enumerate(aligned):
                f.write(f'>seq{i}\n{seq}\n') # simple IDs (IQ-TREE changes special characters in names)
        command = [iqtree, '-s', aln_fasta, '-m', 'MFP', '-T', 'AUTO', '--prefix', prefix, '-redo']
        if len(labels) >= 4:
            command += ['-B', '1000'] # ultrafast bootstrap needs at least 4 sequences
        returncode, log_lines = run_with_live_log(command, 'IQ-TREE progress:')
        if returncode != 0 or not Path(f'{prefix}.treefile').exists():
            st.error('IQ-TREE failed - see the log above.')
            return

        # Best model (from the IQ-TREE report)
        model = ''
        with open(f'{prefix}.iqtree') as f:
            for line in f:
                if line.startswith('Best-fit model according to'):
                    model = line.split(':')[-1].strip()

        # Read the tree and replace the IDs by the tip labels
        tree = Phylo.read(f'{prefix}.treefile', 'newick')
        for tip in tree.get_terminals():
            tip.name = labels[int(tip.name.replace('seq', ''))]
        tree.root_at_midpoint()
        tree_title = f'Maximum-likelihood tree (IQ-TREE, {model}{", 1000 ultrafast bootstraps" if len(labels) >= 4 else ""})'
        x_label = 'Substitutions per site'
    else:
        # Neighbor-Joining (Biopython needs the lower triangle of the distance matrix)
        lower_triangle = [p_dist[i, :i+1].tolist() for i in range(len(labels))]
        dm = DistanceMatrix(names=labels, matrix=lower_triangle)
        tree = DistanceTreeConstructor().nj(dm)
        tree.root_at_midpoint()
        tree_title = f'Neighbor-Joining tree (p-distance, {method})'
        x_label = 'Branch length (p-distance)'
    tree.ladderize()

    # Inner nodes have no labels
    for clade in tree.get_nonterminals():
        clade.name = None

    # Tip labels with the genus/species name in italic (only for "simple" names, special characters would break the formatting)
    tip_labels = {}
    phylo_label = st.session_state['phylo_label']
    label_names = df[phylo_label] if phylo_label in ['Genus', 'Species'] else [''] * len(df)
    for label, species in zip(df['TTT_label'], label_names):
        tip_labels[label] = label
        if species != '' and label.endswith(species) and re.fullmatch(r'[A-Za-z0-9 .\-/]+', species):
            italic = species.replace(' ', '\\ ')
            tip_labels[label] = label[:-len(species)] + '$\\it{' + italic + '}$'

    # Plot (height grows with the number of tips)
    fig_height = max(4, len(labels) * 0.25)
    fig, ax = plt.subplots(figsize=(st.session_state['TTT_width'] / 100, fig_height))
    with plt.rc_context({'font.size': max(6, fontsize - 6)}):
        Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda clade: tip_labels.get(clade.name, '') if clade.name else '',
                   branch_labels=lambda clade: f'{clade.confidence:.0f}' if clade.confidence is not None and not clade.is_terminal() else None) # bootstrap values
    ax.set_title(f'{tree_title} - {len(labels)} {st.session_state["TTT_hash"]}', fontsize=fontsize, fontweight='bold')
    ax.xaxis.grid(st.session_state['TTT_xgrid'], color='lightgrey')
    ax.set_axisbelow(True)
    ax.set_ylabel('')
    ax.set_yticks([])
    ax.set_xlabel(x_label)
    for spine in ['top', 'right', 'left']:
        ax.spines[spine].set_visible(False)
    st.pyplot(fig)

    # Export
    suffix = f'{name}_{"ML" if tree_method == "Maximum Likelihood (IQ-TREE)" else "NJ"}_tree'
    output_folder = analysis_folder('Phylogeny')
    Phylo.write(tree, output_folder / f'{suffix}.nwk', 'newick')
    export_plot('Phylogeny', suffix, fig, 'matplot')
    plt.close(fig)
    st.success(f'Tree saved as "Phylogeny/{suffix}.nwk" (Newick, e.g. for iTOL or FigTree).')
    export_script_values = {'selection_level': st.session_state['phylo_level'], 'selected_taxa': list(st.session_state['phylo_taxa']),
                            'label_level': st.session_state['phylo_label'], 'id_length': st.session_state['phylo_id_length'],
                            'alignment': method, 'tree_method': tree_method}
    export_analysis_script('Phylogeny', suffix, 'phylogenetic_tree', export_script_values)

def haplotype_node_shares(df, color_by, color_level, samples, node_size):
    # Share of each color group per haplotype (pie chart). Taxon: one group per haplotype; Metadata: reads or samples per group
    if color_by == 'None':
        return pd.DataFrame({'All': 1.0}, index=df.index)
    if color_by == 'Taxon':
        groups = df[color_level].replace('', 'Unassigned')
        return pd.get_dummies(groups).astype(float).set_index(df.index)
    sample_groups = pd.Series(metadata_for_samples(st.session_state['df_metadata_table'], samples, color_level), index=samples)
    values = df[samples] if node_size == 'Reads' else (df[samples] > 0).astype(int)
    shares = values.T.groupby(sample_groups).sum().T # haplotypes x metadata groups
    return shares.div(shares.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)

def add_pie_nodes(fig, pos, radius, shares, group_colors):
    # Nodes as pie charts with solid colors (haplotype and co-occurrence network):
    # one trace per color group, each slice is a filled polygon; shares = nodes x groups (each row sums to 1)
    for group, color in group_colors.items():
        xs, ys = [], []
        for n, (index, row) in enumerate(shares.iterrows()):
            start = shares.loc[index, :group].sum() - row[group] # slices of the previous groups come first
            if row[group] <= 0:
                continue
            angles = 2 * np.pi * np.linspace(start, start + row[group], max(3, int(60 * row[group])))
            x, y = pos[n]
            slice_x = [x] + list(x + radius[n] * np.cos(angles)) + [x] if row[group] < 1 else list(x + radius[n] * np.cos(angles))
            slice_y = [y] + list(y + radius[n] * np.sin(angles)) + [y] if row[group] < 1 else list(y + radius[n] * np.sin(angles))
            xs += slice_x + [None]
            ys += slice_y + [None]
        fig.add_trace(go.Scatter(x=xs, y=ys, mode='lines', fill='toself', fillcolor=color, line=dict(color='black', width=0.8),
                                 hoverinfo='skip', showlegend=False))
        # legend entry
        if len(group_colors) > 1:
            fig.add_trace(go.Scatter(x=[None], y=[None], mode='markers', marker=dict(size=12, color=color, line=dict(color='black', width=0.8)), name=str(group)))

def draw_haplotype_network(df, n_diff, shares, group_colors, title):
    """ Minimum spanning network of the haplotypes in df: nodes are pie charts (color groups), numbers on the lines = mutations """
    import networkx as nx
    from scipy.sparse.csgraph import minimum_spanning_tree
    fontsize = st.session_state['TTT_fontsize']
    show_labels = st.session_state['phylo_network_labels']
    labels = df['TTT_label'].values.tolist()

    # Minimum spanning network: connect all haplotypes with the smallest number of mutations
    # (identical sequences have 0 differences -> use a tiny value so they are still connected)
    mst = minimum_spanning_tree(np.where(n_diff == 0, 1e-6, n_diff)).toarray()
    G = nx.Graph()
    G.add_nodes_from(range(len(labels)))
    for i, j in zip(*np.nonzero(mst)):
        # line length grows with the number of mutations (log scale, so that 1 vs. 30 mutations still fit in one plot)
        G.add_edge(int(i), int(j), weight=int(round(n_diff[i, j])), length=1 + np.log1p(n_diff[i, j]))
    pos = nx.kamada_kawai_layout(G, weight='length') if len(labels) > 2 else {0: np.array([-0.5, 0]), 1: np.array([0.5, 0])}

    # Node radius (in plot units): size = reads or number of samples; the largest node gets smaller the more haplotypes are shown
    if st.session_state['phylo_node_size'] == 'Reads':
        size_values = df['TTT_reads'].values.astype(float)
    else:
        size_values = df['TTT_occurrence'].values.astype(float)
    coords = np.array([pos[n] for n in range(len(labels))])
    plot_size = max(np.ptp(coords[:, 0]), np.ptp(coords[:, 1]))
    max_radius = plot_size * min(0.08, max(0.02, 0.35 / np.sqrt(len(labels))))
    radius = max_radius * (0.35 + 0.65 * np.sqrt(size_values / size_values.max()))

    fig = go.Figure()

    # 1) Lines (below the nodes) + number of mutations
    for i, j, data in G.edges(data=True):
        (x0, y0), (x1, y1) = pos[i], pos[j]
        fig.add_trace(go.Scatter(x=[x0, x1], y=[y0, y1], mode='lines', line=dict(color='grey', width=1.5), hoverinfo='skip', showlegend=False))
        fig.add_trace(go.Scatter(x=[(x0 + x1) / 2], y=[(y0 + y1) / 2], mode='text', text=[str(data['weight'])],
                                 textfont=dict(size=fontsize * 0.7, color='black'), hoverinfo='skip', showlegend=False))

    # 2) Nodes as pie charts with solid colors
    add_pie_nodes(fig, pos, radius, shares, group_colors)

    # 3) Hover information and labels at the node centers
    hover = []
    for n, (index, row) in enumerate(df.iterrows()):
        groups = ', '.join(f'{g} ({shares.loc[index, g] * 100:.0f}%)' for g in group_colors if shares.loc[index, g] > 0)
        hover.append(f'{labels[n]}<br>Reads: {int(row["TTT_reads"]):,}<br>Samples: {int(row["TTT_occurrence"])}' + (f'<br>{groups}' if len(group_colors) > 1 else ''))
    fig.add_trace(go.Scatter(x=[pos[n][0] for n in range(len(labels))], y=[pos[n][1] + (radius[n] if show_labels == 'Show' else 0) for n in range(len(labels))],
                             mode='text' if show_labels == 'Show' else 'markers', text=labels if show_labels == 'Show' else None,
                             textposition='top center', marker=dict(size=18, opacity=0), hovertext=hover, hoverinfo='text', showlegend=False))

    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False, scaleanchor='x')
    fig.update_layout(template=st.session_state['TTT_template'], font_size=fontsize, showlegend=st.session_state['TTT_showlegend'], title=title)
    TTT_plotly_style(fig, y_axis='keep')
    edges_df = pd.DataFrame([[labels[i], labels[j], d['weight']] for i, j, d in G.edges(data=True)], columns=['From', 'To', 'Mutations'])
    return fig, edges_df

def haplotype_network():
    name = st.session_state['table_display_name'].stem
    color_by = st.session_state['phylo_color_by'] # 'None', 'Taxon' or 'Metadata'
    color_level = st.session_state['phylo_color'] # taxonomic level or metadata category
    split_level = st.session_state['phylo_split'] # 'None' or taxonomic level (one network per taxon)
    node_size = st.session_state['phylo_node_size']

    df = phylo_selection()

    # Coloring by metadata: only samples with a value for this metadata category
    samples = st.session_state['df_samples']
    if color_by == 'Metadata':
        samples = samples_with_metadata(color_level, samples)
        df['TTT_reads'] = df[samples].sum(axis=1)
        df['TTT_occurrence'] = (df[samples] != 0).sum(axis=1)
        df = df[df['TTT_reads'] > 0]

    if len(df) < 2:
        st.warning('Please select at least 2 sequences!')
        return
    if len(df) > 300:
        st.warning(f'{len(df)} sequences selected - please select max. 300 sequences.')
        return

    n_diff, p_dist, method, aligned = phylo_distances(df)
    df = df.reset_index(drop=True)

    # Color groups (the same colors in all networks)
    shares = haplotype_node_shares(df, color_by, color_level, samples, node_size)
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(shares.columns))
    group_colors = dict(zip(sorted(shares.columns, key=str), colors)) if color_by != 'None' else {'All': st.session_state['TTT_color1']}
    shares = shares[list(group_colors.keys())]
    color_text = f', colors = {color_level}' if color_by != 'None' else ''

    # One network for all haplotypes, or one network per taxon (taxa with at least 2 haplotypes)
    if split_level == 'None':
        networks = {'all': df.index.tolist()}
    else:
        networks = {taxon: rows.tolist() for taxon, rows in df.groupby(df[split_level].replace('', 'Unassigned')).groups.items()}
        single = [taxon for taxon, rows in networks.items() if len(rows) < 2]
        networks = {taxon: rows for taxon, rows in networks.items() if len(rows) >= 2}
        if single != []:
            st.info(f'Only one haplotype (no network): {", ".join(map(str, single))}')

    all_edges = []
    for taxon, rows in networks.items():
        title = (f'Haplotype network ({len(rows)} {st.session_state["TTT_hash"]}, numbers on the lines = mutations{color_text}, {method})' if taxon == 'all'
                 else f'{taxon}: {len(rows)} {st.session_state["TTT_hash"]} (numbers on the lines = mutations{color_text})')
        fig, edges_df = draw_haplotype_network(df.loc[rows], n_diff[np.ix_(rows, rows)], shares.loc[rows], group_colors, title)
        st.plotly_chart(fig, config=st.session_state['TTT_config'], key=f'haplotype_network_{taxon}')
        suffix = f'{name}_haplotype_network' if taxon == 'all' else f'{name}_haplotype_network_{re.sub(r"[^A-Za-z0-9]+", "_", str(taxon))}'
        export_plot('Phylogeny', suffix, fig, 'plotly')
        edges_df.insert(0, 'Network', taxon)
        all_edges.append(edges_df)

    # All lines (mutations) of all networks in one table
    if all_edges != []:
        export_table('Phylogeny', f'{name}_haplotype_network_edges', pd.concat(all_edges), 'xlsx', False)
        export_script_values = {'selection_level': st.session_state['phylo_level'], 'selected_taxa': list(st.session_state['phylo_taxa']),
                                'label_level': st.session_state['phylo_label'], 'id_length': st.session_state['phylo_id_length'], 'alignment': method}
        export_analysis_script('Phylogeny', f'{name}_haplotype_network', 'haplotype_network', export_script_values)

########################################################################################################################
# Co-occurrence Network (idea: Dimensions "Concepts network graph")
# Nodes = taxa, edges = number of samples in which two taxa occur together (edges below the threshold are removed)

def pie_svg(shares, colors):
    # Pie chart as a small SVG image (data URI) - used as node image in the interactive (pyvis) network
    import base64
    parts, start = [], 0.0
    for share, color in zip(shares, colors):
        if share <= 0:
            continue
        if share >= 0.9999:
            parts.append(f'<circle cx="0" cy="0" r="1" fill="{color}"/>')
            break
        a0, a1 = 2 * np.pi * start, 2 * np.pi * (start + share)
        large = 1 if share > 0.5 else 0
        parts.append(f'<path d="M0,0 L{np.cos(a0):.4f},{np.sin(a0):.4f} A1,1 0 {large},1 {np.cos(a1):.4f},{np.sin(a1):.4f} Z" fill="{color}"/>')
        start += share
    parts.append('<circle cx="0" cy="0" r="0.985" fill="none" stroke="black" stroke-width="0.03"/>')
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100" viewBox="-1 -1 2 2">{"".join(parts)}</svg>'
    return 'data:image/svg+xml;base64,' + base64.b64encode(svg.encode()).decode()

def cooccurrence_pyvis(G, taxa, labels, hover, size_values, shares, group_colors, title, output_file):
    # Interactive network (pyvis / vis.js): drag nodes, zoom, click a node to highlight its neighbors
    from pyvis.network import Network
    import streamlit.components.v1 as components
    height = max(700, st.session_state['TTT_height'])
    net = Network(height=f'{height}px', width='100%', neighborhood_highlight=True, cdn_resources='in_line', bgcolor='#ffffff')
    net.barnes_hut(gravity=-6000, spring_length=150, spring_strength=0.01, damping=0.3)

    # Nodes: size = rel. reads or haplotypes, color = metadata groups (pie chart); species names in italic
    species_names = set([i for i in st.session_state['df_taxon_table']['Species'].unique().tolist() + st.session_state['df_taxon_table']['Genus'].unique().tolist()
                         if re.fullmatch(r'[A-Z][a-z-]+( .+)?', str(i))])
    sizes = 10 + 30 * np.sqrt(size_values / size_values.max())
    colors = list(group_colors.values())
    for n in range(len(taxa)):
        label = f'<i>{labels[n]}</i>' if labels[n] in species_names else str(labels[n]) # vis.js: html labels
        font = {'size': st.session_state['TTT_fontsize'], 'multi': 'html', 'face': 'arial'}
        if len(group_colors) > 1:
            net.add_node(n, label=label, title=hover[n], shape='image', image=pie_svg(shares.iloc[n].values, colors), size=float(sizes[n]), font=font)
        else:
            net.add_node(n, label=label, title=hover[n], shape='dot', size=float(sizes[n]), font=font,
                         color={'background': colors[0], 'border': 'black'}, borderWidth=1)

    # Edges: width (1-6) ~ number of shared samples
    weights = [d['weight'] for i, j, d in G.edges(data=True)]
    w_min, w_max = min(weights), max(weights)
    for i, j, d in G.edges(data=True):
        width = 1 + 5 * (d['weight'] - w_min) / (w_max - w_min) if w_max > w_min else 2
        net.add_edge(i, j, width=width, title=f'{taxa[i]} - {taxa[j]}: {d["weight"]} shared samples', color='#c0c0c0')
    net.set_edge_smooth('continuous')
    net.toggle_hide_edges_on_drag(True)

    # Title + legend (pyvis has no legend) at the top of the page
    legend = ''.join(f'<span style="display:inline-block;width:12px;height:12px;border-radius:6px;border:1px solid black;background:{c};margin:0 4px 0 12px"></span>{g}'
                     for g, c in group_colors.items()) if len(group_colors) > 1 else ''
    header = f'<div style="font-family:arial;font-size:{st.session_state["TTT_fontsize"]}px"><b>{title}</b><br>{legend}</div>'
    html = net.generate_html().replace('<body>', f'<body>{header}', 1)
    with open(output_file, 'w', encoding='utf-8') as f:
        f.write(html)
    components.html(html, height=height + 80)
    st.caption('Interactive: drag the nodes, zoom with the mouse wheel, click a node to highlight its neighbors.')

def cooccurrence_network():
    import networkx as nx
    name = st.session_state['table_display_name'].stem
    fontsize = st.session_state['TTT_fontsize']
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    taxon_level = st.session_state['cooc_level']
    color_level = st.session_state['cooc_color'] # metadata category or 'None'
    size_mode = st.session_state['cooc_size'] # 'Rel. Reads' or 'Haplotypes'
    min_shared = st.session_state['cooc_threshold'] # edge threshold: min. number of shared samples
    max_taxa = st.session_state['cooc_max_taxa']
    show_labels = st.session_state['cooc_labels']
    network_style = st.session_state['cooc_style'] # 'Interactive (pyvis)' or 'Static (PDF)'

    # Samples (samples without a value for the color category are excluded)
    samples = samples_with_metadata(color_level, st.session_state['df_samples'])

    # Reads, presence and number of haplotypes per taxon
    df = df_taxon_table[df_taxon_table[taxon_level] != '']
    reads = df[samples].groupby(df[taxon_level]).sum()
    reads = reads[reads.sum(axis=1) > 0]
    haplotypes = (df[samples].sum(axis=1) > 0).groupby(df[taxon_level]).sum()
    rel_reads = reads.sum(axis=1) / reads.values.sum() * 100

    # Only the most abundant taxa (otherwise the network is not readable)
    taxa = rel_reads.sort_values(ascending=False).index[:max_taxa].tolist()
    presence = (reads.loc[taxa] > 0).astype(int) # taxa x samples

    # Edges: number of samples in which both taxa occur
    shared = presence.values @ presence.values.T
    G = nx.Graph()
    G.add_nodes_from(range(len(taxa)))
    for i in range(len(taxa)):
        for j in range(i + 1, len(taxa)):
            if shared[i, j] >= min_shared:
                G.add_edge(i, j, weight=int(shared[i, j]))

    # Taxa without any edge are removed
    isolated = [taxa[i] for i in nx.isolates(G)]
    G.remove_nodes_from(list(nx.isolates(G)))
    if isolated != []:
        st.info(f'{len(isolated)} taxa without edges (< {min_shared} shared samples) are not shown.')
    if G.number_of_edges() == 0:
        st.warning('No edges left - please lower the edge threshold.')
        return
    nodes = list(G.nodes())
    G = nx.relabel_nodes(G, {old: new for new, old in enumerate(nodes)})
    taxa = [taxa[i] for i in nodes]

    # Layout: frequently co-occurring taxa are close together
    pos = nx.spring_layout(G, weight='weight', seed=1, k=1.5 / np.sqrt(len(taxa)))

    # Node size: rel. reads or number of haplotypes
    size_values = (rel_reads.loc[taxa] if size_mode == 'Rel. Reads' else haplotypes.loc[taxa]).values.astype(float)
    coords = np.array([pos[n] for n in range(len(taxa))])
    plot_size = max(np.ptp(coords[:, 0]), np.ptp(coords[:, 1]))
    max_radius = plot_size * min(0.07, max(0.015, 0.25 / np.sqrt(len(taxa))))
    radius = max_radius * (0.25 + 0.75 * np.sqrt(size_values / size_values.max()))

    # Node colors: share of the reads per metadata group (pie chart)
    if color_level == 'None':
        shares = pd.DataFrame({'All': 1.0}, index=taxa)
        group_colors = {'All': st.session_state['TTT_color1']}
    else:
        sample_groups = pd.Series(metadata_for_samples(st.session_state['df_metadata_table'], samples, color_level), index=samples)
        shares = reads.loc[taxa].T.groupby(sample_groups).sum().T
        shares = shares.div(shares.sum(axis=1), axis=0).fillna(0)
        group_colors = dict(zip(sorted(shares.columns, key=str), get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(shares.columns))))
        shares = shares[list(group_colors.keys())]

    # Labels (hashes are shortened to 8 characters), hover information and title
    labels = [str(t)[:8] if taxon_level == 'Hash' else t for t in taxa]
    hover = [f'{t}<br>Rel. reads: {rel_reads[t]:.2f}%<br>{st.session_state["TTT_hash"]}: {int(haplotypes[t])}<br>Connected taxa: {G.degree(n)}' for n, t in enumerate(taxa)]
    if color_level != 'None':
        hover = [h + '<br>' + ', '.join(f'{g}: {shares.iloc[n][g] * 100:.0f}%' for g in group_colors if shares.iloc[n][g] > 0) for n, h in enumerate(hover)]
    level_name = st.session_state['TTT_hash'] if taxon_level == 'Hash' else st.session_state['tax_level_plurals'].get(taxon_level, taxon_level)
    title = f'Co-occurrence network ({len(taxa)} {level_name}, edges = ≥ {min_shared} shared samples, size = {size_mode})'
    suffix = f'{name}_cooccurrence_{taxon_level}_min{min_shared}'

    if network_style == 'Interactive (pyvis)':
        pyvis_hover = [h.replace('<br>', '\n') for h in hover] # pyvis tooltips are plain text
        cooccurrence_pyvis(G, taxa, labels if show_labels == 'Show' else [''] * len(taxa), pyvis_hover, size_values, shares, group_colors, title,
                           analysis_folder('Cooccurrence_network') / f'{suffix}_interactive.html')
    else:
        fig = go.Figure()

        # 1) Edges: line width ~ number of shared samples (5 width classes, one trace each)
        weights = np.array([d['weight'] for i, j, d in G.edges(data=True)])
        bins = np.linspace(weights.min(), weights.max() + 1e-9, 6)
        for b in range(5):
            xs, ys = [], []
            for i, j, d in G.edges(data=True):
                if bins[b] <= d['weight'] < bins[b + 1]:
                    xs += [pos[i][0], pos[j][0], None]
                    ys += [pos[i][1], pos[j][1], None]
            if xs != []:
                fig.add_trace(go.Scatter(x=xs, y=ys, mode='lines', line=dict(color='grey', width=0.5 + b), opacity=0.6, hoverinfo='skip', showlegend=False))

        # 2) Nodes (pie charts with solid colors)
        add_pie_nodes(fig, pos, radius, shares, group_colors)

        # 3) Labels and hover information
        fig.add_trace(go.Scatter(x=[pos[n][0] for n in range(len(taxa))], y=[pos[n][1] + (radius[n] if show_labels == 'Show' else 0) for n in range(len(taxa))],
                                 mode='text' if show_labels == 'Show' else 'markers', text=labels if show_labels == 'Show' else None, textposition='top center',
                                 textfont=dict(size=fontsize * 0.8), marker=dict(size=18, opacity=0), hovertext=hover, hoverinfo='text', showlegend=False))

        fig.update_xaxes(visible=False)
        fig.update_yaxes(visible=False, scaleanchor='x')
        fig.update_layout(template=st.session_state['TTT_template'], font_size=fontsize, showlegend=st.session_state['TTT_showlegend'],
                          title=title,
                          height=max(700, st.session_state['TTT_height']))
        TTT_plotly_style(fig, y_axis='keep')
        st.plotly_chart(fig, config=st.session_state['TTT_config'])

        export_plot('Cooccurrence_network', suffix, fig, 'plotly')

    # Export: edges and nodes
    edges_df = pd.DataFrame([[taxa[i], taxa[j], d['weight']] for i, j, d in G.edges(data=True)], columns=['Taxon 1', 'Taxon 2', 'Shared samples'])
    nodes_df = pd.DataFrame({'Taxon': taxa, 'Rel. reads (%)': rel_reads.loc[taxa].values, st.session_state['TTT_hash']: haplotypes.loc[taxa].values,
                             'Connected taxa': [G.degree(n) for n in range(len(taxa))]})
    if color_level != 'None':
        nodes_df = pd.concat([nodes_df, (shares * 100).round(2).add_suffix(' (% reads)').reset_index(drop=True)], axis=1)
    output_file = analysis_folder('Cooccurrence_network') / f'{suffix}.xlsx'
    with pd.ExcelWriter(output_file, engine='xlsxwriter') as writer:
        nodes_df.to_excel(writer, sheet_name='Nodes', index=False)
        edges_df.sort_values('Shared samples', ascending=False).to_excel(writer, sheet_name='Edges', index=False)
    st.success(f'{len(taxa)} taxa and {len(edges_df)} edges saved as "Cooccurrence_network/{output_file.name}".')
    export_script_values = {'taxon_level': taxon_level, 'max_taxa': max_taxa, 'min_shared': min_shared, 'color_level': color_level}
    export_analysis_script('Cooccurrence_network', suffix, 'cooccurrence_network', export_script_values)

########################################################################################################################
# Time Series
def time_series_richness():

    # Layout
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    scattersize = st.session_state['TTT_scattersize']
    linewidth = st.session_state['TTT_linewidth']
    scattersize = st.session_state['TTT_scattersize']
    color1 = st.session_state['TTT_color1']
    color2 = st.session_state['TTT_color2']

    # Tables
    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_samples = st.session_state['df_samples']

    # Options
    fig_level = st.session_state['ts_level']
    fig_taxon = st.session_state['ts_taxon']
    fig_confidence_interval = st.session_state['ts_ci']
    fig_bootstraps = st.session_state['ts_bootstraps']

    # Handle Metadata
    if fig_level != 'Samples':
        df_taxon_table, df_samples = concatenate_by_metadata(fig_level)

    if fig_taxon != 'Hash':
        df_taxon_table_simple = simple_taxon_table(df_taxon_table)
    else:
        df_taxon_table_simple = df_taxon_table.copy()

    # Remove all 'nan'
    df_taxon_table_simple = df_taxon_table_simple[df_taxon_table_simple[fig_taxon] != '']

    # Prepare x-values and y-values (using actual sample names as x-values)
    x_values = list(df_samples)
    y_values = (df_taxon_table_simple[df_samples] != 0).sum().tolist()

    # Plot original data points
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=x_values, y=y_values, name='Original Data', mode='markers', marker=dict(color=color1, size=scattersize)))

    # Calculate LOESS (Locally Estimated Scatterplot Smoothing) for the original data
    # Since x_values are now sample names, we need numerical indices for LOESS smoothing
    x_numeric = list(range(len(x_values)))
    loess_smoothed = sm.nonparametric.lowess(endog=y_values, exog=x_numeric, frac=0.3)
    loess_x_numeric = loess_smoothed[:, 0]
    loess_y = loess_smoothed[:, 1]

    # Map numerical x-values back to sample names
    loess_x = [x_values[int(i)] for i in loess_x_numeric]

    # Add LOESS-smoothed line to the plot
    fig.add_trace(go.Scatter(x=loess_x, y=loess_y, name='LOESS Smoothing', mode='lines', line=dict(color=color2, width=linewidth)))

    # Bootstrapping to calculate confidence intervals
    bootstrapped_fits = []
    for _ in stqdm(range(fig_bootstraps), desc='Bootstrapping'):
        # Resample the data with replacement
        resample_indices = np.random.choice(range(len(x_numeric)), size=len(x_numeric), replace=True)
        resample_x_numeric = np.array(x_numeric)[resample_indices]
        resample_y = np.array(y_values)[resample_indices]

        # Fit LOESS on resampled data
        loess_bootstrap = sm.nonparametric.lowess(endog=resample_y, exog=resample_x_numeric, frac=0.3)

        # Interpolate to original x-numeric values
        interp_bootstrap_y = np.interp(x_numeric, loess_bootstrap[:, 0], loess_bootstrap[:, 1])
        bootstrapped_fits.append(interp_bootstrap_y)

    # Convert list to numpy array for easier calculations
    bootstrapped_fits = np.array(bootstrapped_fits)

    # Calculate the confidence intervals (CI) at each x-value
    lower_bound = np.percentile(bootstrapped_fits, (100 - fig_confidence_interval) / 2, axis=0)
    upper_bound = np.percentile(bootstrapped_fits, 100 - (100 - fig_confidence_interval) / 2, axis=0)

    # Add shaded region for the confidence interval
    fig.add_trace(go.Scatter(
        x=x_values + x_values[::-1],  # x values forward and backward for the fill area
        y=np.concatenate([upper_bound, lower_bound[::-1]]),  # upper bound followed by reversed lower bound
        fill='toself',
        fillcolor='rgba(0,100,80,0.2)',  # Semi-transparent color
        line=dict(color='rgba(255,255,255,0)'),
        showlegend=False,
        name=f'{fig_confidence_interval}% Confidence Interval'
    ))

    # Calculate Spearman correlations
    rho1, p1 = stats.spearmanr([i for i,j in enumerate(x_values)], y_values)
    rho1, p1 = convert_r_p(rho1, p1)

    rho2, p2 = stats.spearmanr([i for i,j in enumerate(x_values)], loess_y)
    rho2, p2 = convert_r_p(rho2, p2)

    annotation_text = (
        f"<b>Spearman correlation</b><br>"
        f"Original data: ρ = {rho1} (p={p1})<br>"
        f"LOESS data: ρ = {rho2} (p={p2})"
    )

    fig.add_annotation(
        text=annotation_text,
        xref="paper",
        yref="paper",
        x=0,
        y=1,
        xanchor="left",
        yanchor="bottom",
        showarrow=False,
        align="left"
    )


    if fig_taxon == 'Hash':
        fig_taxon = st.session_state['TTT_hash'][:-1]

    # Default Layout
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize), title=f'{fig_taxon} Richness', rangemode='tozero')
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize), dtick='linear')
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend)
    fig.update_xaxes(type="category",range=[-0.5, len(x_values) - 0.5])

    # Create df
    df = pd.DataFrame()
    df['Samples (in order)'] = x_values
    df[f'{fig_taxon} Richness'] = y_values
    df[f'{fig_taxon} Richness (LOESS)'] = loess_y

    # Plot
    TTT_plotly_style(fig, f'{fig_taxon} richness over time')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    export_plot("Time_series", f"{name}_{fig_taxon}", fig, "plotly")
    export_script_values = {'taxon_level': st.session_state['ts_taxon'], 'sample_level': fig_level, 'confidence_interval': fig_confidence_interval, 'bootstraps': fig_bootstraps}
    export_analysis_script("Time_series", f"{name}_{fig_taxon}", 'richness_over_time', export_script_values)
    export_table("Time_series", f"{name}_{fig_taxon}", df, "xlsx")

########################################################################################################################
# Time Series Plot: one value per sample (richness, Shannon, reads of selected taxa or a metadata column),
# x-axis = time (metadata, e.g. Year), color = sample group (metadata, e.g. Site), shown as lines, scatter, box, violin or bar

def ts_sample_values(samples):
    """ One value per sample (pd.Series, index = samples) """
    df_taxon_table = st.session_state['df_taxon_table']
    measure = st.session_state['tsp_measure']
    level = st.session_state.get('tsp_taxon', 'Species')

    if measure == 'Metadata column':
        df_metadata_table = st.session_state['df_metadata_table'].set_index('Samples')
        return pd.to_numeric(df_metadata_table.loc[samples, st.session_state['tsp_metadata_value']], errors='coerce')

    # Reads per taxon (rows) and sample (columns)
    df = df_taxon_table[df_taxon_table[level] != '']
    reads = df[samples].groupby(df[level]).sum()

    if measure == 'Richness':
        return (reads > 0).sum()
    if measure == 'Shannon diversity':
        shares = reads / reads.sum().replace(0, np.nan)
        return -(shares * np.log(shares.where(shares > 0))).sum().fillna(0)

    # Selected taxa (summed)
    selected = reads.loc[[i for i in st.session_state['tsp_selected_taxa'] if i in reads.index]]
    if measure == 'Rel. reads of selected taxa (%)':
        total_reads = df_taxon_table[samples].sum().replace(0, np.nan)
        return (selected.sum() / total_reads * 100).fillna(0)
    if measure == 'Reads of selected taxa':
        return selected.sum()
    # ESVs of the selected taxa
    selected_esvs = df_taxon_table[df_taxon_table[level].isin(st.session_state['tsp_selected_taxa'])]
    return (selected_esvs[samples] > 0).sum()

def time_series_plot():
    fontsize = st.session_state['TTT_fontsize']
    scattersize = st.session_state['TTT_scattersize']
    linewidth = st.session_state['TTT_linewidth']
    name = st.session_state['table_display_name'].stem
    df_metadata_table = st.session_state['df_metadata_table']
    x_col = st.session_state['tsp_x']
    group_col = st.session_state['tsp_group']
    x_order = st.session_state['tsp_order']
    display = st.session_state['tsp_display']
    error = st.session_state['tsp_error']
    show_points = st.session_state['tsp_points']
    measure = st.session_state['tsp_measure']

    if measure in ['Rel. reads of selected taxa (%)', 'Reads of selected taxa', f'{TTT_hash} of selected taxa'] and st.session_state['tsp_selected_taxa'] == []:
        st.warning('Please select at least one taxon!')
        return

    # Samples with a time point and a group (samples without a value are excluded)
    samples = samples_with_metadata(group_col, samples_with_metadata(x_col, st.session_state['df_samples']))
    meta = df_metadata_table.set_index('Samples').loc[samples]
    df = pd.DataFrame({'Sample': samples,
                       'Time': meta[x_col].values,
                       'Group': meta[group_col].values if group_col != 'None' else 'All samples',
                       'Value': ts_sample_values(samples).values})
    df = df.dropna(subset=['Value'])
    if df.empty:
        st.warning('No values to plot!')
        return
    # Whole numbers without decimals (e.g. Year 2019.0 -> 2019, Excel reads columns with empty cells as decimals)
    df['Time'] = [int(i) if isinstance(i, float) and i.is_integer() else i for i in df['Time']]
    df['Group'] = [int(i) if isinstance(i, float) and i.is_integer() else i for i in df['Group']]

    # Order of the x-axis
    if x_order == 'Months (Jan-Dec)':
        months = parse_month_column(df['Time'])
        if months is None:
            st.error(f'The column "{x_col}" does not contain months (names, abbreviations or numbers 1-12).')
            return
        df['Time'] = months.values
        x_labels = [i for i in MONTH_ORDER if i in df['Time'].values]
    elif x_order == 'Alphabetical / numerical':
        x_labels = sorted(df['Time'].unique(), key=lambda i: (0, float(i), '') if pd.notna(pd.to_numeric(i, errors='coerce')) else (1, 0, str(i)))
    else:
        x_labels = list(dict.fromkeys(df['Time'])) # order of the Metadata Table
    df['Time'] = df['Time'].astype(str)
    x_labels = [str(i) for i in x_labels]

    # Mean, SD and SE per group and time point
    summary = df.groupby(['Group', 'Time'], sort=False)['Value'].agg(['mean', 'std', 'count', 'median']).reset_index()
    summary['std'] = summary['std'].fillna(0)
    summary['se'] = summary['std'] / np.sqrt(summary['count'])
    error_col = {'Standard deviation': 'std', 'Standard error': 'se'}.get(error)

    groups = list(dict.fromkeys(df['Group']))
    if group_col != 'None':
        groups = sorted(groups, key=lambda i: (0, float(i), '') if pd.notna(pd.to_numeric(i, errors='coerce')) else (1, 0, str(i)))
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(groups))

    fig = go.Figure()
    for group, color in zip(groups, colors):
        values = df[df['Group'] == group]
        means = summary[summary['Group'] == group].set_index('Time').reindex([i for i in x_labels if i in values['Time'].values])
        error_y = dict(type='data', array=means[error_col].values, visible=True) if error_col else None
        name_group = str(group)

        if display == 'Lines + mean':
            fig.add_trace(go.Scatter(x=means.index, y=means['mean'], error_y=error_y, mode='lines+markers', name=name_group, legendgroup=name_group,
                                     line=dict(color=color, width=linewidth), marker=dict(size=scattersize, color=color)))
        elif display == 'Scatter (all samples)':
            fig.add_trace(go.Scatter(x=values['Time'], y=values['Value'], mode='markers', name=name_group, legendgroup=name_group, text=values['Sample'],
                                     marker=dict(size=scattersize, color=color, line=dict(color='black', width=0.5))))
        elif display == 'Box':
            fig.add_trace(go.Box(x=values['Time'], y=values['Value'], name=name_group, legendgroup=name_group, marker_color=color, text=values['Sample'],
                                 boxpoints='all' if show_points else 'outliers', pointpos=0, jitter=0.3))
        elif display == 'Violin':
            fig.add_trace(go.Violin(x=values['Time'], y=values['Value'], name=name_group, legendgroup=name_group, line_color=color, text=values['Sample'],
                                    points='all' if show_points else False, pointpos=0, jitter=0.3, box_visible=True))
        else: # Bar (mean)
            fig.add_trace(go.Bar(x=means.index, y=means['mean'], error_y=error_y, name=name_group, legendgroup=name_group, marker_color=color))

        # Single samples on top of lines/bars
        if show_points and display in ['Lines + mean', 'Bar (mean)']:
            fig.add_trace(go.Scatter(x=values['Time'], y=values['Value'], mode='markers', name=name_group, legendgroup=name_group, showlegend=False,
                                     text=values['Sample'], marker=dict(size=scattersize * 0.6, color=color, opacity=0.6, line=dict(color='black', width=0.5))))

    # Trend per group: Spearman correlation between time and value (only if the time points are numbers or months)
    time_rank = {label: i for i, label in enumerate(x_labels)}
    numeric_time = x_order == 'Months (Jan-Dec)' or pd.to_numeric(pd.Series(x_labels), errors='coerce').notna().all()
    trends = []
    if numeric_time:
        for group in groups:
            values = df[df['Group'] == group]
            if values['Time'].nunique() >= 3:
                rho, p = stats.spearmanr(values['Time'].map(time_rank), values['Value'])
                if not np.isnan(rho):
                    rho, p = convert_r_p(rho, p)
                    trends.append([group, values['Time'].nunique(), len(values), rho, p])

    # Layout
    if measure == 'Metadata column':
        y_title = st.session_state['tsp_metadata_value']
    elif measure == 'Richness':
        y_title = f'{st.session_state["TTT_hash"] if st.session_state["tsp_taxon"] == "Hash" else st.session_state["tsp_taxon"]} richness'
    else:
        y_title = measure
    if measure in ['Rel. reads of selected taxa (%)', 'Reads of selected taxa', f'{TTT_hash} of selected taxa']:
        y_title = y_title.replace('selected taxa', ', '.join(st.session_state['tsp_selected_taxa'][:3]) + (' ...' if len(st.session_state['tsp_selected_taxa']) > 3 else ''))
    fig.update_xaxes(title_text=x_col, type='category', categoryorder='array', categoryarray=x_labels)
    fig.update_yaxes(title_text=y_title)
    fig.update_layout(template=st.session_state['TTT_template'], font_size=fontsize, showlegend=st.session_state['TTT_showlegend'] and group_col != 'None',
                      legend_title_text=group_col if group_col != 'None' else None,
                      boxmode='group', violinmode='group', barmode='group')
    title = st.session_state['tsp_title'] if st.session_state['tsp_title'] != '' else f'{y_title} per {x_col}' + (f' and {group_col}' if group_col != 'None' else '')
    TTT_plotly_style(fig, title, y_axis='percent' if measure == 'Rel. reads of selected taxa (%)' else 'zero')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    if trends != []:
        st.write(f'Trend over {x_col} (Spearman correlation, all samples):')
        st.dataframe(pd.DataFrame(trends, columns=['Group', 'Time points', 'Samples', 'rho', 'p']).astype(str), hide_index=True)

    # Export: plot and table (values per sample + mean/SD/SE per group and time point)
    suffix = f'{name}_{re.sub(r"[^A-Za-z0-9]+", "_", y_title)}_{x_col}' + (f'_{group_col}' if group_col != 'None' else '')
    suffix = suffix[:150]
    export_plot('Time_series', suffix, fig, 'plotly')
    export_script_values = {'time_column': x_col, 'group_column': group_col, 'measure': measure, 'taxon_level': st.session_state.get('tsp_taxon', 'Species'),
                            'selected_taxa': list(st.session_state.get('tsp_selected_taxa', [])), 'metadata_value_column': st.session_state.get('tsp_metadata_value', ''),
                            'display_mode': display}
    export_analysis_script('Time_series', suffix, 'time_series_plot', export_script_values)
    output_file = analysis_folder('Time_series') / f'{suffix}.xlsx'
    with pd.ExcelWriter(output_file, engine='xlsxwriter') as writer:
        df.rename(columns={'Time': x_col, 'Group': group_col if group_col != 'None' else 'Group', 'Value': y_title[:31]}).to_excel(writer, sheet_name='Samples', index=False)
        summary.rename(columns={'mean': 'Mean', 'std': 'SD', 'se': 'SE', 'count': 'Samples', 'median': 'Median'}).to_excel(writer, sheet_name='Summary', index=False)
        if trends != []:
            pd.DataFrame(trends, columns=['Group', 'Time points', 'Samples', 'rho', 'p']).to_excel(writer, sheet_name='Trend', index=False)

########################################################################################################################
# Animated Timeline

MONTH_ORDER = [
    "January", "February", "March", "April", "May", "June",
    "July", "August", "September", "October", "November", "December",
]
MONTH_ABBR = [m[:3] for m in MONTH_ORDER]

def parse_month_column(series):
    """Normalize a month column (names, abbreviations, numbers, or dates)
    into full month names. Returns None if the column does not contain months."""
    if pd.api.types.is_datetime64_any_dtype(series):
        return series.dt.month.map(lambda m: MONTH_ORDER[m - 1])
    numeric = pd.to_numeric(series, errors="coerce")
    if numeric.notna().all() and numeric.between(1, 12).all() and (numeric % 1 == 0).all():
        return numeric.astype(int).map(lambda m: MONTH_ORDER[m - 1])
    text = series.astype(str).str.strip()
    lower = text.str.lower()
    full_lookup = {m.lower(): m for m in MONTH_ORDER}
    abbr_lookup = {m.lower(): full for m, full in zip(MONTH_ABBR, MONTH_ORDER)}
    mapped = lower.map(full_lookup).fillna(lower.str[:3].map(abbr_lookup))
    if mapped.notna().all():
        return mapped
    return None

def timeline_values():
    """ Richness per time point (x-axis) and line (one line per group, or a single line) """

    # Tables
    df_taxon_table = st.session_state['df_taxon_table']
    df_metadata_table = st.session_state['df_metadata_table'].copy()

    # Options
    x_col = st.session_state['tl_x'] # metadata column with the time points (e.g. Month)
    line_col = st.session_state['tl_lines'] # metadata column that splits the lines (or 'None')
    fig_taxon = st.session_state['tl_taxon']
    tl_calc = st.session_state['tl_calc'] # pooled or mean per sample
    x_order = st.session_state['tl_order']
    tl_mode = st.session_state['tl_mode'] # 'Richness' or 'Selected taxa'

    # Only samples with a time point (and a line group)
    keep = samples_with_metadata(line_col, samples_with_metadata(x_col, st.session_state['df_samples']))
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(keep)]

    # Order of the x-axis
    months = parse_month_column(df_metadata_table[x_col])
    if x_order == 'Months (Jan-Dec)':
        if months is None:
            st.error(f'The column "{x_col}" does not contain months (names, abbreviations or numbers 1-12).')
            return None
        df_metadata_table['TTT_x'] = months.values
        x_labels = [i for i in MONTH_ORDER if i in df_metadata_table['TTT_x'].values]
    elif x_order == 'Alphabetical / numerical':
        df_metadata_table['TTT_x'] = df_metadata_table[x_col]
        x_labels = sorted(df_metadata_table['TTT_x'].unique(), key=lambda i: (pd.to_numeric(i, errors='coerce'), str(i)))
    else:
        df_metadata_table['TTT_x'] = df_metadata_table[x_col]
        x_labels = list(df_metadata_table['TTT_x'].unique()) # order of the Metadata Table

    # Selected taxa: one line per taxon (e.g. rel. reads of Brown trout, Burbot and Pike)
    if tl_mode == 'Selected taxa':
        return selected_taxa_values(df_taxon_table, df_metadata_table, x_labels)

    # Lines
    if line_col == 'None':
        df_metadata_table['TTT_line'] = f'{fig_taxon} richness'
    else:
        df_metadata_table['TTT_line'] = df_metadata_table[line_col]
        df_metadata_table = df_metadata_table[df_metadata_table['TTT_line'] != '']
    lines = list(df_metadata_table['TTT_line'].unique())

    # Richness: number of taxa with reads (missing taxonomy is excluded)
    df_taxa = df_taxon_table[df_taxon_table[fig_taxon] != '']
    res = pd.DataFrame(index=x_labels, columns=lines, dtype=float)
    for x in stqdm(x_labels, desc='Calculating richness per time point'):
        for line in lines:
            samples = df_metadata_table[(df_metadata_table['TTT_x'] == x) & (df_metadata_table['TTT_line'] == line)]['Samples'].values.tolist()
            if samples == []:
                continue # no samples -> no value (gap in the line)
            if tl_calc == 'Pooled samples':
                reads = df_taxa[samples].sum(axis=1)
                res.loc[x, line] = df_taxa.loc[reads != 0, fig_taxon].nunique()
            else:
                res.loc[x, line] = np.mean([df_taxa.loc[df_taxa[sample] != 0, fig_taxon].nunique() for sample in samples])

    res.index = [str(i) for i in res.index]
    res.columns = [str(i) for i in res.columns]
    return res

def selected_taxa_values(df_taxon_table, df_metadata_table, x_labels):
    """ One line per selected taxon: rel. reads, reads or number of ESVs per time point """
    taxa_level = st.session_state['tl_taxa_level']
    selected_taxa = st.session_state['tl_selected_taxa']
    measure = st.session_state['tl_taxa_measure']
    tl_calc = st.session_state['tl_calc']

    res = pd.DataFrame(index=x_labels, columns=selected_taxa, dtype=float)
    for x in stqdm(x_labels, desc='Calculating values per time point'):
        samples = df_metadata_table[df_metadata_table['TTT_x'] == x]['Samples'].values.tolist()
        if samples == []:
            continue
        # pooled: all samples of a time point together, mean: each sample separately and then the mean
        sample_groups = [samples] if tl_calc == 'Pooled samples' else [[sample] for sample in samples]
        for taxon in selected_taxa:
            values = []
            for group_samples in sample_groups:
                taxon_df = df_taxon_table[df_taxon_table[taxa_level] == taxon]
                taxon_reads = taxon_df[group_samples].sum().sum()
                if measure.startswith('Rel. Reads'):
                    total_reads = df_taxon_table[group_samples].sum().sum()
                    values.append(taxon_reads / total_reads * 100 if total_reads != 0 else 0)
                elif measure == 'Reads':
                    values.append(taxon_reads)
                else:
                    values.append((taxon_df[group_samples].sum(axis=1) != 0).sum()) # number of ESVs
            res.loc[x, taxon] = np.mean(values)

    res.index = [str(i) for i in res.index]
    res.columns = [str(i) for i in res.columns]
    return res

def timeline_plotly(res, title, y_label):
    # Normal (static) plotly figure
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    linewidth = st.session_state['TTT_linewidth']
    scattersize = st.session_state['TTT_scattersize']
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(res.columns))

    fig = go.Figure()
    for c, line in enumerate(res.columns):
        fig.add_trace(go.Scatter(x=res.index, y=res[line], name=line, mode='lines+markers', connectgaps=True,
                                 line=dict(shape='spline', smoothing=0.8, width=linewidth, color=colors[c]),
                                 marker=dict(size=scattersize, color=colors[c])))
    fig.update_yaxes(rangemode='tozero', title=y_label)
    fig.update_xaxes(type='category')
    fig.update_yaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_xaxes(title_font=dict(size=fontsize), tickfont=dict(size=fontsize))
    fig.update_layout(template=template, font_size=fontsize, showlegend=showlegend and len(res.columns) > 1, title=title)
    return fig

def animated_timeline(res, output_path, title, y_label, seconds=4.0, hold_seconds=1.5, fps=30):
    """Animate every column of `res` as its own line, drawn in parallel
    across the x-axis, on a single shared chart (matplotlib -> .mp4 or .gif)."""

    import matplotlib.animation as animation
    from scipy.interpolate import PchipInterpolator

    COLOR_GRID = "#e1e0d9"
    COLOR_BASELINE = "#c3c2b7"
    COLOR_TEXT_PRIMARY = "#0b0b0b"
    COLOR_TEXT_SECONDARY = "#52514e"
    COLOR_TEXT_MUTED = "#898781"
    COLOR_SURFACE = "#fcfcfb"
    COLOR_MARKER_RING = "#fcfcfb"
    colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], len(res.columns))

    x_labels = res.index.tolist()
    n = len(x_labels)
    x_idx = np.arange(n)
    fine_x = np.linspace(0, n - 1, 40 * n)

    # Build one smooth, monotone-safe spline per line (time points without samples are skipped)
    series = []
    for i, col in enumerate(res.columns):
        y_all = res[col].to_numpy(dtype=float)
        valid = ~np.isnan(y_all)
        if valid.sum() < 2:
            continue # a line needs at least 2 points
        spline = PchipInterpolator(x_idx[valid], y_all[valid])
        fine_valid = (fine_x >= x_idx[valid].min()) & (fine_x <= x_idx[valid].max())
        series.append({
            "col": col,
            "color": colors[i],
            "x": x_idx[valid],
            "y": y_all[valid],
            "fine_x": fine_x[fine_valid],
            "fine_y": spline(fine_x[fine_valid]),
        })

    if series == []:
        st.error('Every line needs at least 2 time points!')
        return None

    build_frames = max(int(seconds * fps), 2)
    hold_frames = max(int(hold_seconds * fps), 0)
    total_frames = build_frames + hold_frames

    fig, ax = plt.subplots(figsize=(st.session_state['TTT_width'] / 100, st.session_state['TTT_height'] / 160), dpi=150)
    fig.patch.set_facecolor(COLOR_SURFACE)
    ax.set_facecolor(COLOR_SURFACE)

    ax.set_xlim(-0.4, n - 1 + 0.4)
    all_y = np.concatenate([s["y"] for s in series])
    y_min, y_max = float(all_y.min()), float(all_y.max())
    y_pad = (y_max - y_min) * 0.15 or max(y_max * 0.15, 1)
    ax.set_ylim(min(0, y_min - y_pad * 0.2), y_max + y_pad)
    # relative values (%): always 0 to 100
    if st.session_state.get('tl_mode') == 'Selected taxa' and st.session_state.get('tl_taxa_measure', '').startswith('Rel. Reads'):
        ax.set_ylim(0, 100)

    ax.set_xticks(x_idx)
    ax.set_xticklabels([lbl[:3] if lbl in MONTH_ORDER else lbl for lbl in x_labels], color=COLOR_TEXT_MUTED, fontsize=11)
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", colors=COLOR_TEXT_MUTED, labelsize=11)

    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color(COLOR_BASELINE)

    ax.yaxis.grid(st.session_state['TTT_ygrid'], color=COLOR_GRID, linewidth=1)
    ax.xaxis.grid(st.session_state['TTT_xgrid'], color=COLOR_GRID, linewidth=1)
    ax.set_axisbelow(True)

    ax.set_title(title, color=COLOR_TEXT_PRIMARY, fontsize=15, loc="left", pad=14, fontweight='bold')
    ax.set_ylabel(y_label, color=COLOR_TEXT_SECONDARY, fontsize=12)

    for s in series:
        s["line"], = ax.plot([], [], color=s["color"], linewidth=2.5,
                              solid_capstyle="round", label=s["col"])
        s["tip"], = ax.plot([], [], marker="o", markersize=9, color=s["color"],
                             markeredgecolor=COLOR_MARKER_RING, markeredgewidth=1.5, linestyle="none")
        s["markers"], = ax.plot([], [], marker="o", markersize=8, color=s["color"],
                                 markeredgecolor=COLOR_MARKER_RING, markeredgewidth=1.5, linestyle="none")

    if len(series) >= 2:
        # >=2 lines: identity must not rely on color alone -- legend is mandatory.
        # (placed outside of the chart, so it never covers the lines)
        legend = ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=11, labelcolor=COLOR_TEXT_SECONDARY)
        # genus and species names in italic
        df_taxon_table = st.session_state['df_taxon_table']
        taxon_names = set(df_taxon_table['Genus'].unique().tolist() + df_taxon_table['Species'].unique().tolist()) - {''}
        for text in legend.get_texts():
            if text.get_text() in taxon_names:
                text.set_style('italic')

    fig.tight_layout()

    def frame_update(i):
        artists = []
        if i < build_frames:
            progress = (i + 1) / build_frames
            reveal_x = progress * (n - 1)
            for s in series:
                mask = s["fine_x"] <= reveal_x
                passed = s["x"] <= reveal_x
                s["line"].set_data(s["fine_x"][mask], s["fine_y"][mask])
                if mask.any():
                    s["tip"].set_data([s["fine_x"][mask][-1]], [s["fine_y"][mask][-1]])
                s["markers"].set_data(s["x"][passed], s["y"][passed])
                artists += [s["line"], s["tip"], s["markers"]]
        else:
            for s in series:
                s["line"].set_data(s["fine_x"], s["fine_y"])
                s["tip"].set_data([], [])
                s["markers"].set_data(s["x"], s["y"])
                artists += [s["line"], s["tip"], s["markers"]]
        return artists

    ani = animation.FuncAnimation(fig, frame_update, frames=total_frames, blit=False)

    output_path = Path(output_path)
    if output_path.suffix.lower() == ".gif":
        writer = animation.PillowWriter(fps=fps)
    else:
        writer = animation.FFMpegWriter(fps=fps, bitrate=3000)
    progress_bar = st.progress(0.0, text='Rendering the video...')
    ani.save(output_path, writer=writer, progress_callback=lambda i, n: progress_bar.progress((i + 1) / n, text=f'Rendering the video... frame {i + 1}/{n}'))
    progress_bar.empty()
    plt.close(fig)
    return output_path

def timeline_plot():
    name = st.session_state['table_display_name'].stem
    fig_taxon = st.session_state['tl_taxon']
    x_col = st.session_state['tl_x']
    line_col = st.session_state['tl_lines']
    tl_output = st.session_state['tl_output']
    tl_format = st.session_state['tl_format']

    res = timeline_values()
    if res is None:
        return
    if len(res) < 2:
        st.error(f'At least 2 time points are needed, but "{x_col}" has only {len(res)}.')
        return

    # Titles
    mean_text = ' (mean per sample)' if st.session_state['tl_calc'] == 'Mean per sample' else ''
    if st.session_state['tl_mode'] == 'Selected taxa':
        measure = st.session_state['tl_taxa_measure']
        title = st.session_state['tl_title'] if st.session_state['tl_title'] != '' else f'{measure} per {x_col}'
        y_label = measure + mean_text
        suffix = f'{name}_{st.session_state["tl_taxa_level"]}_{measure.split(" (")[0].replace(" ", "").replace(".", "")}_{x_col}_timeline'
    else:
        taxon_name = st.session_state['TTT_hash'][:-1] if fig_taxon == 'Hash' else fig_taxon
        title = st.session_state['tl_title'] if st.session_state['tl_title'] != '' else f'{taxon_name} richness per {x_col}'
        y_label = f'{taxon_name} richness' + mean_text
        suffix = f'{name}_{taxon_name}_{x_col}_{line_col}_timeline'
    suffix = suffix + ('_mean' if st.session_state['tl_calc'] == 'Mean per sample' else '')

    # Normal plotly figure
    fig = timeline_plotly(res, title, y_label)
    TTT_plotly_style(fig, y_axis='percent' if st.session_state['tl_mode'] == 'Selected taxa' and st.session_state['tl_taxa_measure'].startswith('Rel. Reads') else 'zero')
    st.plotly_chart(fig, config=st.session_state['TTT_config'])
    export_plot("Time_series", suffix, fig, "plotly")
    export_table("Time_series", suffix, res, "xlsx", True)
    selected_mode = st.session_state['tl_mode'] == 'Selected taxa'
    export_script_values = {'time_column': x_col, 'time_order': st.session_state['tl_order'], 'mode': st.session_state['tl_mode'], 'calculation': st.session_state['tl_calc'],
                            'taxon_level': st.session_state['tl_taxa_level'] if selected_mode else fig_taxon,
                            'line_column': 'None' if selected_mode else line_col,
                            'selected_taxa': list(st.session_state.get('tl_selected_taxa', [])) if selected_mode else [],
                            'measure': st.session_state.get('tl_taxa_measure', '') if selected_mode else ''}
    export_analysis_script("Time_series", suffix, 'timeline', export_script_values)

    # Animated video
    if tl_output == 'Plot + animated video':
        active_project_path = st.session_state['active_project_path']
        if tl_format == '.mp4':
            import matplotlib.animation as animation
            if not animation.writers.is_available('ffmpeg'):
                st.warning('ffmpeg was not found, so the video is saved as .gif instead. For .mp4 install ffmpeg: conda install -c conda-forge ffmpeg')
                tl_format = '.gif'
        output_path = analysis_folder("Time_series") / f'{suffix}{tl_format}'
        with st.spinner('Rendering the video...'):
            output_path = animated_timeline(res, output_path, title, y_label,
                                            seconds=st.session_state['tl_seconds'], hold_seconds=st.session_state['tl_hold'], fps=st.session_state['tl_fps'])
        if output_path is not None:
            if tl_format == '.mp4':
                st.video(str(output_path))
            else:
                st.image(str(output_path))
            st.success(f'Saved video as "Time_series/{output_path.name}".')

########################################################################################################################
# API
########################################################################################################################
# GBIF validation (mirrors APSCALE-blast "gbif": synonym check (F8), habitat download, occurrence validation (F5-F7))

COL_XR = '7ddf754f-d193-4cc9-b351-99906754a03b' # GBIF Backbone (Catalogue of Life eXtended Release)

## Flags added by the GBIF validation (same as APSCALE-blast)
FLAG_GBIF_MOST_ABUNDANT = 'F5 (GBIF: most abundant of ambiguous taxa)'
FLAG_GBIF_NO_OCCURRENCE = 'F6 (GBIF: no occurrence in region)'
FLAG_GBIF_GENUS_REPLACEMENT = 'F7 (GBIF: replaced by most abundant species of genus)'
FLAG_GBIF_SYNONYM = 'F8 (GBIF: synonym replaced by accepted name)'

def circle_wkt(lat, lon, radius_km, n_points=8):
    """WKT polygon approximating a circle of radius_km around (lat, lon), counter-clockwise for GBIF."""
    R = 6371.0088  # mean Earth radius (km)
    d = radius_km / R
    lat1, lon1 = math.radians(lat), math.radians(lon)
    coords = []
    for i in range(n_points):
        brg = -2 * math.pi * i / n_points  # decreasing bearing = counter-clockwise
        lat2 = math.asin(math.sin(lat1) * math.cos(d) + math.cos(lat1) * math.sin(d) * math.cos(brg))
        lon2 = lon1 + math.atan2(math.sin(brg) * math.sin(d) * math.cos(lat1),
                                 math.cos(d) - math.sin(lat1) * math.sin(lat2))
        coords.append(f'{math.degrees(lon2):.5f} {math.degrees(lat2):.5f}')
    coords.append(coords[0])  # close the ring
    return f'POLYGON(({", ".join(coords)}))'

def gbif_taxa_to_keys(all_species):
    # Exact match against the GBIF Backbone (same taxonomy as the occurrence index)
    # Synonyms resolve to their accepted species: all names of one species share one key
    # Names with special characters (e.g. 'Cottus asper/rhenanus', 'Salmo sp.') are skipped
    from pygbif import species as pygbif_species
    gbif_key_dict = {}       # species or genus name -> GBIF key
    accepted_name_dict = {}  # species name -> accepted species name
    for species in stqdm(all_species, desc='Fetching GBIF taxa keys'):
        species_name = species
        genus_name = species.split(' ')[0]

        # Only plain names (letters and spaces)
        if not re.fullmatch(r'[A-Za-z ]+', species_name):
            continue

        try:
            res = pygbif_species.name_backbone(scientificName=species_name, strict=True, checklistKey=COL_XR)
        except Exception:
            continue
        time.sleep(0.2)

        # Only accept exact matches (no fuzzy or higher-rank matches)
        match_type = res.get('diagnostics', {}).get('matchType', res.get('matchType', ''))
        if match_type != 'EXACT':
            continue

        # Accepted species (synonyms resolve to their accepted species) and its genus
        classification = {c.get('rank'): c for c in res.get('classification', [])}
        accepted = res.get('acceptedUsage') or res.get('usage') or {}
        if 'SPECIES' in classification:
            species_key = classification['SPECIES'].get('key')
            accepted_name = classification['SPECIES'].get('name', '')
        elif accepted.get('rank') == 'SPECIES':
            species_key = accepted.get('key')
            accepted_name = accepted.get('canonicalName', '')
        else:
            species_key = res.get('speciesKey')
            accepted_name = res.get('species', '')
        genus_key = classification.get('GENUS', {}).get('key') or res.get('genusKey')

        if species_key:
            accepted_name = accepted_name if accepted_name != '' else species_name
            accepted_name_dict[species_name] = accepted_name
            gbif_key_dict[species_name] = str(species_key)
            gbif_key_dict[accepted_name] = str(species_key)
        if genus_key:
            # Store under the original and the accepted genus name (synonyms can move genera)
            gbif_key_dict[genus_name] = str(genus_key)
            gbif_key_dict[accepted_name_dict.get(species_name, species_name).split(' ')[0]] = str(genus_key)
    return gbif_key_dict, accepted_name_dict

def gbif_taxon_counts(keys, batch_size=50, **region):
    from pygbif import occurrences as occ
    keys = [str(k) for k in keys]
    counts = {k: 0 for k in keys}
    for i in stqdm(range(0, len(keys), batch_size), desc='Counting GBIF occurrences'):
        batch = keys[i:i + batch_size]
        res = occ.search(
            taxonKey=batch,
            checklistKey=COL_XR,
            hasGeospatialIssue=False,
            facet='speciesKey',
            facetLimit=len(batch) * 5,
            limit=0,
            **region,
        )
        for c in res['facets'][0]['counts'] if res['facets'] else []:
            if c['name'] in counts:
                counts[c['name']] = c['count']
        time.sleep(1)
    return counts

def gbif_top_species_in_genus(genus_key, **region):
    from pygbif import occurrences as occ
    from pygbif import species as pygbif_species
    result = {}
    res = occ.search(
        taxonKey=str(genus_key),
        checklistKey=COL_XR,
        hasGeospatialIssue=False,
        facet='speciesKey',
        facetLimit=2,          # facets are sorted by count, so these are the top two
        limit=0,
        **region,
    )
    top = res['facets'][0]['counts'] if res['facets'] else []
    if not top or (len(top) == 2 and top[0]['count'] == top[1]['count']):
        result[genus_key] = False
    else:
        match = pygbif_species.name_backbone(scientificName='', usageKey=str(top[0]['name']), checklistKey=COL_XR)
        result[genus_key] = match.get('usage', {}).get('canonicalName', False)
    time.sleep(1)
    return result

def gbif_backbone_key(species_name):
    # Habitat (species profiles) and IUCN category only exist for the old GBIF Backbone keys (numbers, e.g. 8215487),
    # not for the COL XR keys used for the occurrences (e.g. '5TV4F') -> look up the GBIF Backbone key separately
    from pygbif import species as pygbif_species
    try:
        res = pygbif_species.name_backbone(scientificName=species_name, strict=True, checklistKey=None) # None = GBIF Backbone
    except Exception:
        return ''
    classification = {c.get('rank'): c for c in res.get('classification', [])}
    key = classification.get('SPECIES', {}).get('key') or res.get('speciesKey') or ''
    return str(key) if str(key).isdigit() else ''

def gbif_habitat_by_key(backbone_key):
    # backbone_key = GBIF Backbone key (see gbif_backbone_key)
    from pygbif import species as pygbif_species
    HABITATS = ('freshwater', 'marine', 'terrestrial')
    if backbone_key == '':
        return ''
    try:
        res = pygbif_species.name_usage(key=backbone_key, data='speciesProfiles', limit=100)
    except Exception:
        return ''
    found = set()
    for profile in res.get('results', []):
        text = (profile.get('habitat') or '').lower()
        for h in HABITATS:
            if h in text or profile.get(h):
                found.add(h)
    return ', '.join(h for h in HABITATS if h in found)

def split_ambiguous_taxa(ambiguous_taxa):
    # 'Species a (99.1), Species b (98.7)' -> ['Species a', 'Species b']
    return [x.strip() for x in re.sub(r'\s*\([^)]*\)', '', str(ambiguous_taxa)).split(',') if x.strip() != '']

def move_before_seq(df, columns):
    # trait columns belong between the taxonomy and the "Seq" column
    other = [i for i in df.columns if i not in columns]
    seq_loc = other.index('Seq')
    return df[other[:seq_loc] + columns + other[seq_loc:]]

def gbif_validation():
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    table_display_name = st.session_state['table_display_name']

    # Options
    region_mode = st.session_state['gbif_val_region'] # None (synonyms only), Continent, Countries, Lat/Lon + radius
    similarity_threshold = st.session_state['gbif_val_similarity']
    habitat_lookup = st.session_state['gbif_val_habitat']
    flag_7 = st.session_state['gbif_val_flag7']
    synonyms_only = region_mode == 'None (synonyms only)'

    # Search region
    region = {}
    if region_mode == 'Continent':
        region = {'continent': st.session_state['gbif_val_continent'].upper().replace(' ', '_')}
    elif region_mode == 'Countries':
        countries = [i.strip().upper() for i in st.session_state['gbif_val_countries'].split(',') if i.strip() != '']
        if countries == []:
            st.warning('Please enter at least one country code (e.g. DE, FR)!')
            return
        region = {'country': countries}
    elif region_mode == 'Lat/Lon + radius':
        region = {'geometry': circle_wkt(st.session_state['gbif_val_lat'], st.session_state['gbif_val_lon'], st.session_state['gbif_val_radius'], n_points=8)}

    # Columns of APSCALE tables (empty if not present)
    df = df_taxon_table
    for col in ['Flag', 'Ambiguous taxa']:
        if col not in df.columns:
            df[col] = ''
    df['Flag'] = df['Flag'].astype(str).replace('nan', '')
    similarity_values = pd.to_numeric(df['Similarity'], errors='coerce').fillna(0)

    # Collect all species (assigned + ambiguous taxa)
    all_species = [i for i in df['Species'].unique().tolist() if i != '']
    for ambiguous_taxa in df['Ambiguous taxa'].values.tolist():
        if ambiguous_taxa != '':
            all_species.extend(split_ambiguous_taxa(ambiguous_taxa))
    all_species = sorted(set(all_species))

    # Fetch GBIF keys (species and their genera) and accepted names
    gbif_key_dict, accepted_name_dict = gbif_taxa_to_keys(all_species)

    # Replace synonyms by accepted names (keep the original assignment)
    df['Species (original)'] = df['Species']
    df['Species'] = [accepted_name_dict.get(i, i) for i in df['Species']]
    synonym_mask = (df['Species'] != df['Species (original)']).tolist()
    df.loc[df['Species'] != df['Species (original)'], 'Genus'] = df.loc[df['Species'] != df['Species (original)'], 'Species'].str.split().str[0]
    all_species = sorted({accepted_name_dict.get(i, i) for i in all_species})

    # Fetch habitats (species only)
    habitat_dict = {}
    if habitat_lookup == True:
        for species in stqdm(all_species, desc='Fetching habitats'):
            if gbif_key_dict.get(species, '') != '':
                habitat_dict[species] = gbif_habitat_by_key(gbif_backbone_key(accepted_name_dict.get(species, species)))
            else:
                habitat_dict[species] = ''

    species_row = []
    flag_row = []
    occurrence_row = []

    if synonyms_only == True:
        # Synonyms only: no occurrence search
        for i, row in enumerate(df.to_dict('records')):
            species = row['Species']
            flag = row['Flag']

            # Ambiguous taxa that are all synonyms of one species: assign this species (F8)
            if flag != '' and similarity_values.iloc[i] >= similarity_threshold:
                ambiguous_species = split_ambiguous_taxa(row['Ambiguous taxa'])
                ambiguous_species = list(dict.fromkeys([accepted_name_dict.get(name, name) for name in ambiguous_species]))
                if len(ambiguous_species) == 1:
                    species = ambiguous_species[0]
                    flag = f'{flag}, {FLAG_GBIF_SYNONYM}'

            species_row.append(species)
            flag_row.append(flag)
            occurrence_row.append('')
    else:
        # Fetch occurrences for all species keys (batched)
        all_species_keys = sorted({gbif_key_dict[i] for i in all_species if gbif_key_dict.get(i, '') != ''})
        occurrence_dict = gbif_taxon_counts(all_species_keys, **region)
        genus_top_species_dict = {}

        def species_occurrences(species):
            # Number of GBIF occurrences in the region (0 if the species has no GBIF key)
            species_key = gbif_key_dict.get(species, '')
            if species_key == '':
                return 0
            return occurrence_dict.get(str(species_key), 0)

        def genus_top_species(genus):
            # Most abundant species of the genus in the region (False if none or tie); one request per genus
            if genus not in genus_top_species_dict:
                genus_key = gbif_key_dict.get(genus, '')
                if genus == '' or genus_key == '':
                    genus_top_species_dict[genus] = False
                else:
                    genus_top_species_dict[genus] = gbif_top_species_in_genus(genus_key, **region)[genus_key]
            return genus_top_species_dict[genus]

        # Process taxa
        for i, row in enumerate(stqdm(df.to_dict('records'), desc=f'Validating {st.session_state["TTT_hash"]}')):
            similarity = similarity_values.iloc[i]
            species = row['Species']
            flag = row['Flag']

            # Only validate sequences with high similarity
            if similarity < similarity_threshold:
                species_row.append(species); flag_row.append(flag); occurrence_row.append('')
                continue

            # A) Flagged assignments: choose between the ambiguous taxa
            if flag != '':
                ambiguous_species = split_ambiguous_taxa(row['Ambiguous taxa'])
                if ambiguous_species == []:
                    species_row.append(species); flag_row.append(flag); occurrence_row.append('')
                    continue

                # Merge synonyms: replace by accepted names and drop duplicates (order is kept)
                ambiguous_species = list(dict.fromkeys([accepted_name_dict.get(i, i) for i in ambiguous_species]))

                # All ambiguous taxa are synonyms of one species: F8
                if len(ambiguous_species) == 1:
                    species_row.append(ambiguous_species[0])
                    flag_row.append(f'{flag}, {FLAG_GBIF_SYNONYM}')
                    occurrence_row.append(f'{ambiguous_species[0]} (o={species_occurrences(ambiguous_species[0])})')
                    continue

                # Check how often each ambiguous taxon occurs
                ambiguous_occurrence_dict = {i: species_occurrences(i) for i in ambiguous_species}

                # Rank by occurrences (second place is -1 if there is only one taxon)
                ambiguous_occurrence_sorted = sorted(ambiguous_occurrence_dict.items(), key=lambda item: item[1], reverse=True)
                most_occurrence = ambiguous_occurrence_sorted[0]
                second_occurrence = ambiguous_occurrence_sorted[1] if len(ambiguous_occurrence_sorted) > 1 else ('', -1)

                # No occurrences at all: F6, or F7 if enabled and the genus has one most abundant species
                if most_occurrence[1] == 0:
                    top_species = genus_top_species(row['Genus']) if flag_7 == True else False
                    if top_species != False:
                        species_row.append(top_species)
                        flag_row.append(f'{flag}, {FLAG_GBIF_GENUS_REPLACEMENT}')
                    else:
                        species_row.append('')
                        flag_row.append(f'{flag}, {FLAG_GBIF_NO_OCCURRENCE}')

                # One clearly most abundant taxon: F5
                elif most_occurrence[1] > second_occurrence[1]:
                    species_row.append(most_occurrence[0])
                    flag_row.append(f'{flag}, {FLAG_GBIF_MOST_ABUNDANT}')

                # Tie: keep the original assignment
                else:
                    species_row.append(species)
                    flag_row.append(flag)

                occurrence_row.append(', '.join([f'{i} (o={ambiguous_occurrence_dict[i]})' for i in ambiguous_species]))
                continue

            # B) Unflagged species assignment
            if species != '':
                n_occurrences = species_occurrences(species)

                # Species occurs in the region: keep
                if n_occurrences != 0:
                    species_row.append(species)
                    flag_row.append(flag)

                # No occurrences: F6, or F7 if enabled and the genus has one most abundant species
                else:
                    top_species = genus_top_species(row['Genus']) if flag_7 == True else False
                    if top_species != False:
                        species_row.append(top_species)
                        flag_row.append(FLAG_GBIF_GENUS_REPLACEMENT)
                    else:
                        species_row.append('')
                        flag_row.append(FLAG_GBIF_NO_OCCURRENCE)

                occurrence_row.append(f'{species} (o={n_occurrences})')

            # C) No species assignment: nothing to validate
            else:
                species_row.append(species); flag_row.append(flag); occurrence_row.append('')

    # Synonym flag for all rows whose species was replaced by its accepted name
    for i, replaced in enumerate(synonym_mask):
        if replaced == True and FLAG_GBIF_SYNONYM not in flag_row[i]:
            flag_row[i] = f'{flag_row[i]}, {FLAG_GBIF_SYNONYM}' if flag_row[i] != '' else FLAG_GBIF_SYNONYM

    # The validated table
    df['Species'] = species_row
    df['Flag'] = flag_row
    mask = (df['Genus'] == '') & (df['Species'] != '')
    df.loc[mask, 'Genus'] = df.loc[mask, 'Species'].str.split().str[0]
    new_columns = ['Species (original)', 'Flag', 'Ambiguous taxa']
    if synonyms_only == False:
        df['GBIF occ.'] = occurrence_row
        new_columns.append('GBIF occ.')
    if habitat_lookup == True:
        df['Habitat'] = df['Species'].map(habitat_dict).fillna('')
        new_columns.append('Habitat')
    df = move_before_seq(df, [i for i in df.columns if i in new_columns])

    # Update the "Taxon" column (taxonomy string)
    if 'Taxon' in df.columns:
        df['Taxon'] = df[st.session_state['taxa_cols']].astype(str).agg(";".join, axis=1)

    # Summary
    n_flags = {flag: sum([flag in i for i in flag_row]) for flag in [FLAG_GBIF_MOST_ABUNDANT, FLAG_GBIF_NO_OCCURRENCE, FLAG_GBIF_GENUS_REPLACEMENT, FLAG_GBIF_SYNONYM]}
    summary_df = pd.DataFrame([[k, v] for k, v in n_flags.items()], columns=['Flag', st.session_state['TTT_hash']])
    st.dataframe(summary_df, hide_index=True)

    # Export
    suffix = 'gbif_synonyms' if synonyms_only else 'gbif'
    output_file = export_taxon_table(table_display_name, df, df_metadata_table, suffix, st.session_state['TTT_tableformat'])
    new_table_message(output_file, f'GBIF validation finished ({sum(synonym_mask)} synonyms replaced).')
    export_processing_script(output_file, 'gbif_validation', {'region': None if synonyms_only else region, 'similarity_threshold': similarity_threshold, 'use_flag_7': flag_7})

def gbif_traits():
    """ Adds GBIF species data as traits: accepted name, species key, habitat, IUCN Red List category, GBIF link """
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    table_display_name = st.session_state['table_display_name']
    add_habitat = st.session_state['gbif_traits_habitat']
    add_iucn = st.session_state['gbif_traits_iucn']

    # GBIF keys (exact matches, synonyms resolve to the accepted species)
    all_species = sorted([i for i in df_taxon_table['Species'].unique() if i != ''])
    gbif_key_dict, accepted_name_dict = gbif_taxa_to_keys(all_species)

    # Traits per species
    traits = {}
    for species in stqdm(all_species, desc='Downloading GBIF species data'):
        species_key = gbif_key_dict.get(species, '')
        # Habitat, IUCN category and the gbif.org link need the GBIF Backbone key (not the COL XR key)
        backbone_key = gbif_backbone_key(accepted_name_dict.get(species, species)) if species_key != '' else ''
        species_traits = {'GBIF accepted name': accepted_name_dict.get(species, ''), 'GBIF speciesKey': species_key,
                          'GBIF': f'https://www.gbif.org/species/{backbone_key}' if backbone_key != '' else ''}
        if add_habitat:
            species_traits['Habitat'] = gbif_habitat_by_key(backbone_key)
        if add_iucn:
            iucn = ''
            if backbone_key != '':
                try:
                    response = requests.get(f'https://api.gbif.org/v1/species/{backbone_key}/iucnRedListCategory', timeout=30)
                    if response.status_code == 200:
                        iucn = response.json().get('code', '')
                except Exception:
                    pass
            species_traits['IUCN Red List'] = iucn
        traits[species] = species_traits
        time.sleep(0.2)

    # Add the traits (before "Seq"); old GBIF traits are replaced
    trait_columns = list(next(iter(traits.values())).keys()) if traits else []
    df_taxon_table = df_taxon_table.drop(columns=[i for i in trait_columns if i in df_taxon_table.columns])
    for col in trait_columns:
        df_taxon_table[col] = [traits.get(species, {}).get(col, '') for species in df_taxon_table['Species']]
    df_taxon_table = move_before_seq(df_taxon_table, trait_columns)

    # Export (the active table is updated)
    export_taxon_table(table_display_name, df_taxon_table, df_metadata_table, '', st.session_state['TTT_tableformat'])
    st.session_state['df_taxon_table'] = df_taxon_table.copy()
    species_loc = df_taxon_table.columns.tolist().index('Species')
    st.session_state['df_traits_table'] = df_taxon_table.columns.tolist()[species_loc+1:df_taxon_table.columns.tolist().index('Seq')]
    n_synonyms = len([i for i in all_species if accepted_name_dict.get(i, i) != i])
    st.success(f'GBIF data was added for {len([i for i in all_species if gbif_key_dict.get(i, "") != ""])} of {len(all_species)} species ({n_synonyms} synonyms - see "GBIF accepted name").')
    export_processing_script(f'{table_display_name.stem}_GBIF_traits', 'gbif_traits', {'add_habitat': add_habitat, 'add_iucn': add_iucn})

def gbif_upload_conversion():
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    table_display_name = st.session_state['table_display_name']
    df_samples = st.session_state['df_samples']

    # User input
    gbif_target_gene = st.session_state['gbif_target_gene']
    gbif_fwd_primer_name = st.session_state['gbif_fwd_primer_name']
    gbif_fwd_primer_seq = st.session_state['gbif_fwd_primer_seq']
    gbif_rvs_primer_name = st.session_state['gbif_rvs_primer_name']
    gbif_rvs_primer_seq = st.session_state['gbif_rvs_primer_seq']

    # Metadata Input (values in the same order as the samples, empty if not selected)
    gbif_date_col = st.session_state['gbif_date']
    gbif_lat_col = st.session_state['gbif_lat']
    gbif_lon_col = st.session_state['gbif_lon']
    gbif_date_values = metadata_for_samples(df_metadata_table, df_samples, gbif_date_col) if gbif_date_col != 'None' else [''] * len(df_samples)
    gbif_lat_values = metadata_for_samples(df_metadata_table, df_samples, gbif_lat_col) if gbif_lat_col != 'None' else [''] * len(df_samples)
    gbif_lon_values = metadata_for_samples(df_metadata_table, df_samples, gbif_lon_col) if gbif_lon_col != 'None' else [''] * len(df_samples)

    # Create OTU Table (Sheet)
    OTU_table = df_taxon_table[df_samples].copy()
    OTU_table.index = df_taxon_table['Hash']
    OTU_table.index.name = ''

    # Create Taxonomy Table (Sheet)
    taxonomy_table = df_taxon_table[['Hash', 'Seq', 'Species', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus']].copy()
    taxonomy_table.columns = ['id', 'DNA_sequence', 'scientificName', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus']

    # Create Samples Table (Sheet)
    samples_table = pd.DataFrame(df_samples, columns=['id'])
    samples_table['decimalLatitude'] = gbif_lat_values
    samples_table['decimalLongitude'] = gbif_lon_values
    samples_table['eventDate'] = gbif_date_values

    # Create Study Table (Sheet)
    study_table = pd.DataFrame([['target_gene', gbif_target_gene],
                                ['pcr_primer_forward', gbif_fwd_primer_seq],
                                ['pcr_primer_name_forward', gbif_fwd_primer_name],
                                ['pcr_primer_reverse', gbif_rvs_primer_seq],
                                ['pcr_primer_name_reverse', gbif_rvs_primer_name],
                                ], columns=['term', 'value'])

    active_project_path = st.session_state['active_project_path']
    export_file = analysis_folder('GBIF') / f"GBIF_Upload_{table_display_name.name}"
    with pd.ExcelWriter(export_file, engine="xlsxwriter") as writer:
        OTU_table.to_excel(writer, sheet_name='OTU_table', index=True)
        taxonomy_table.to_excel(writer, sheet_name='Taxonomy', index=False)
        samples_table.to_excel(writer, sheet_name='Samples', index=False)
        study_table.to_excel(writer, sheet_name='Study', index=False)

    st.success('GBIF Upload Table was created!')
    export_script_values = {'date_column': gbif_date_col, 'latitude_column': gbif_lat_col, 'longitude_column': gbif_lon_col, 'target_gene': gbif_target_gene,
                            'forward_primer_name': gbif_fwd_primer_name, 'forward_primer': gbif_fwd_primer_seq,
                            'reverse_primer_name': gbif_rvs_primer_name, 'reverse_primer': gbif_rvs_primer_seq}
    export_analysis_script('GBIF', f'GBIF_Upload_{table_display_name.stem}', 'gbif_upload', export_script_values)
    open_file(export_file)

def gbif_occurrence_download():
    df_taxon_table = st.session_state['df_taxon_table'].copy()

    active_project_path = st.session_state['active_project_path']
    folder_name = 'GBIF'
    os.makedirs(active_project_path / folder_name, exist_ok=True)
    specieskey_json = active_project_path / folder_name / f"GBIF_speciesKeys.json"
    records_dict = {}
    if specieskey_json.exists():
        with open(specieskey_json, "r") as f:
            records_dict = json.load(f)

    if 'speciesKey' in df_taxon_table.columns.tolist():
        unique_keys = [i for i in df_taxon_table['speciesKey'].unique() if i != '']
        for specieskey in unique_keys:
            specieskey = int(specieskey)
            if str(specieskey) not in records_dict.keys():
                try:
                    res = occ.search(taxonKey=specieskey, limit=300)
                    records_dict[str(specieskey)] = res['results']
                except:

                    records_dict[str(specieskey)] = ''
    else:
        st.warning('Please run the GBIF basics tool first!')

    with open(specieskey_json, "w") as f:
        json.dump(records_dict, f)

def convert_gbif_to_TTT(gbif_df, gbif_table_name, sample_def):
    # Define
    RELEVANT_COLUMNS = ['kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species', 'countryCode', 'locality', 'eventDate', 'day', 'month', 'year', 'individualCount']
    int_col = ['day', 'month', 'year', 'individualCount']
    taxon_col = ['kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species']
    sum_col = 'individualCount'
    # Construct new df
    sub_df = gbif_df[RELEVANT_COLUMNS].copy()
    sub_df['individualCount'] = pd.to_numeric(sub_df['individualCount'], errors='coerce').fillna(1)
    # select cols to merge on
    if sample_def == 'countryCode':
        merge_cols = ['countryCode']
    if sample_def == 'locality':
        merge_cols = ['locality']
    if sample_def == 'locality+eventDate':
        merge_cols = ['locality', 'eventDate']
    if sample_def == 'locality+month':
        merge_cols = ['locality', 'month']
    if sample_def == 'locality+year':
        merge_cols = ['locality', 'year']
    if sample_def == 'year':
        merge_cols = ['year']
    if sample_def == 'month':
        merge_cols = ['month']

    def table_group(df, merge_cols, sample_def='s_', taxon_col=['kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species'], sum_col='individualCount'):
        # Build the sample name by joining the merge_cols values
        df = df.copy()
        df['sample'] = f'{sample_def}_' + df[merge_cols].astype(str).agg('_'.join, axis=1)
        df = df[df['sample'] != f'{sample_def}_']
        # Make sure counts are numeric, treating missing/blank as 1 individual
        df[sum_col] = pd.to_numeric(df[sum_col], errors='coerce').fillna(1)
        # Sum individuals per unique taxon per sample
        grouped = df.groupby(taxon_col + ['sample'], dropna=False)[sum_col].sum().reset_index()
        # Pivot to a taxon-by-sample table
        wide = grouped.pivot_table(index=taxon_col, columns='sample', values=sum_col, fill_value=0)
        wide = wide.reset_index()
        wide.columns.name = None
        samples = df['sample'].unique().tolist()
        return wide, samples

    grouped_df, samples = table_group(sub_df, merge_cols, sample_def, taxon_col, sum_col)
    # construct Taxon Table
    species_key_dict = {sp: str(gbif_df.loc[gbif_df['species'] == sp, 'speciesKey'].iloc[0]) for sp in grouped_df['species'].unique()}
    grouped_df['Hash'] = grouped_df['species'].map(species_key_dict)
    grouped_df['Seq'] = 'GBIF'
    grouped_df['Similarity'] = 100
    taxon_table_df = grouped_df[['Hash'] + taxon_col + ['Similarity', 'Seq'] + samples].copy()
    taxon_table_df = taxon_table_df.rename(columns={col: col.capitalize() for col in taxon_col})
    metadata_df = pd.DataFrame(sorted(samples), columns=['Samples'])
    metadata_df['Placeholder'] = sorted(samples)

    if len(samples) >= 16000:
        st.error('Too many individual samples! Please select a different sample format.')
        return

    output_xlsx = st.session_state['table_display_name'].parent / f'GBIF_{sample_def}_{gbif_table_name}.xlsx'
    with pd.ExcelWriter(output_xlsx) as writer:
        taxon_table_df.to_excel(writer, sheet_name='Taxon Table', index=False)
        metadata_df.to_excel(writer, sheet_name='Metadata Table', index=False)
    st.success(f'Converted GBIF occurrences to "{output_xlsx.name}".')
    # the GBIF file was uploaded: only its file name is known (please adjust the path in the script)
    gbif_file_name = st.session_state['GBIF_csv'].name if st.session_state.get('GBIF_csv') is not None else 'occurrence.csv'
    export_analysis_script('GBIF', output_xlsx.stem, 'gbif_conversion', {'gbif_file': gbif_file_name, 'sample_definition': sample_def, 'output_file': str(output_xlsx.resolve())})

########################################################################################################################
# Map Modules
def sample_map():

    # Style
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    showlegend = st.session_state['TTT_showlegend']
    scattersize = st.session_state['TTT_scattersize']
    linewidth = st.session_state['TTT_linewidth']
    TTT_color1 = st.session_state['TTT_color1']
    TTT_color2 = st.session_state['TTT_color2']
    map_style = st.session_state['map_style']
    sample_radius = st.session_state['sample_radius']
    map_zoom = st.session_state['map_zoom']
    map_groups = st.session_state['map_groups']
    fig_color = st.session_state['map_color']
    map_save = st.session_state['map_save']
    TTT_colorscale = st.session_state['TTT_colorscale']
    TTT_colorsequence = st.session_state['TTT_colorsequence']
    TTT_height = st.session_state['TTT_height']

    name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    table_display_name = st.session_state['table_display_name']

    # Colors (samples without a value for the color group are excluded)
    df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(samples_with_metadata(map_groups, df_samples))]
    groups = df_metadata_table[map_groups].unique()
    n_groups = len(groups)
    colors = []
    if fig_color == 'Color Scale':
        colors = get_colors_from_scale(TTT_colorscale, n_groups)
    if fig_color == 'Color Sequence':
        colors = get_colors_from_sequence(TTT_colorsequence, n_groups)
    if fig_color == 'Single Color':
        colors = [TTT_color1] * n_groups
    df_metadata_table = colors_to_metadata(df_metadata_table, map_groups, colors)

    ####################################################################################################
    # Prepare site table
    lon_col = "Longitude"
    lat_col = "Latitude"
    df_sites = df_metadata_table[["Samples", lat_col, lon_col]].copy()
    df_sites.columns = ["site", "lat", "lon"]
    # Drop samples without Lat Long
    df_sites = df_sites[(df_sites['lat'] != '') & (df_sites['lon'] != '')]
    df_sites['color'] = df_metadata_table['TTT_metadatacolor']
    df_sites['lat'] = pd.to_numeric(df_sites['lat'], errors='coerce')
    df_sites['lon'] = pd.to_numeric(df_sites['lon'], errors='coerce')
    df_sites = df_sites.dropna(subset=['lat', 'lon'])
    if len(df_sites) == 0:
        st.warning('No valid GPS coordinates found in the Metadata Table!')
        return

    ####################################################################################################
    # Create GeoDataFrame
    gdf = gpd.GeoDataFrame(df_sites, geometry=gpd.points_from_xy(df_sites.lon, df_sites.lat), crs="EPSG:4326")
    ####################################################################################################
    # Project to meters for buffering
    gdf_m = gdf.to_crs("EPSG:3035")
    # Create circular buffers
    gdf_m["buffer"] = gdf_m.buffer(sample_radius * 1000)
    ####################################################################################################
    # Convert buffers back to WGS84
    buffers_wgs = gdf_m.set_geometry("buffer").to_crs("EPSG:4326")
    ####################################################################################################
    # Merge overlapping buffers
    merged_buffers = buffers_wgs["buffer"].union_all()
    # Optional simplification for faster plotting
    merged_buffers = merged_buffers.simplify(0.001)
    ####################################################################################################
    # Handle Polygon / MultiPolygon
    if isinstance(merged_buffers, Polygon):
        polygons = [merged_buffers]
    elif isinstance(merged_buffers, MultiPolygon):
        polygons = list(merged_buffers.geoms)
    else:
        polygons = []
    ####################################################################################################
    # Create plot
    fig = go.Figure()
    # Add merged buffer polygons
    showlegend = False
    for poly in polygons:
        lon_outline, lat_outline = poly.exterior.coords.xy
        fig.add_trace(go.Scattermap(
                lat=list(lat_outline),
                lon=list(lon_outline),
                mode="lines", fill="toself", fillcolor="rgba(0,0,0,0.1)", line=dict(width=2, color=TTT_color2),
                name="Sampling buffer", showlegend=showlegend))
    ####################################################################################################
    # Add sample points
    fig.add_trace(
        go.Scattermap(
            lon=df_sites["lon"],
            lat=df_sites["lat"],
            text=df_sites["site"],
            mode="markers+text",
            marker=dict(size=scattersize*1.1, color=df_sites["color"]),
            textfont=dict(size=fontsize, color="black"),
            textposition="top center", showlegend=False,
            name="Samples"))
    ####################################################################################################
    # Map layout
    fig.update_layout(
        map=dict(
            style=map_style,
            zoom=map_zoom,
            center=dict(lat=df_sites["lat"].mean(), lon=df_sites["lon"].mean())),
            title=f"{table_display_name.stem} – Sampling Sites ({sample_radius} km)")
    ####################################################################################################
    # Show map in Streamlit
    TTT_plotly_style(fig, y_axis='keep')
    st.plotly_chart(fig, width='stretch', height=TTT_height, config=st.session_state['TTT_config'])

    if map_save == 'Yes':
        export_plot("Maps", f"{name}_map", fig, "plotly")
        export_script_values = {'radius_km': sample_radius, 'color_level': map_groups, 'map_style': map_style, 'zoom': map_zoom}
        export_analysis_script("Maps", f"{name}_map", 'sample_map', export_script_values)

def gbif_occurrence_validation():

    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    table_display_name = st.session_state['table_display_name']
    name = table_display_name.stem
    sample_radius = st.session_state['sample_radius']  # km

    # check if table exists
    active_project_path = st.session_state['active_project_path']
    folder_name = 'Maps'
    suffix = f"{name}_gbif_{sample_radius}km"
    file_xlsx = analysis_folder(folder_name) / f'{suffix}.xlsx'

    if file_xlsx.exists():
        st.info('Occurrence Analysis was already conducted: Please delete the output file to rerun the analysis!')
        return

    # Prepare sites
    lon_col, lat_col = "Longitude", "Latitude"
    df_sites = df_metadata_table[["Samples", lat_col, lon_col]].copy()
    df_sites.columns = ["site", "lat", "lon"]
    df_sites = df_sites[(df_sites['lat'] != '') & (df_sites['lon'] != '')]
    df_sites['lat'] = pd.to_numeric(df_sites['lat'], errors='coerce')
    df_sites['lon'] = pd.to_numeric(df_sites['lon'], errors='coerce')
    df_sites = df_sites.dropna(subset=['lat', 'lon'])

    # Convert to GeoDataFrame
    gdf = gpd.GeoDataFrame(df_sites, geometry=gpd.points_from_xy(df_sites.lon, df_sites.lat), crs="EPSG:4326")

    # Project to meters, create circular buffers
    gdf_m = gdf.to_crs("EPSG:3035")
    gdf_m["buffer"] = gdf_m.buffer(sample_radius * 1000)

    # Convert back to WGS84, simplify, and force counter-clockwise
    def buffer_to_wkt(buf):
        buf_simplified = buf.simplify(0.01, preserve_topology=True)
        buf_ccw = orient(buf_simplified, sign=1.0)
        return buf_ccw.wkt

    buffers_wgs = gdf_m.set_geometry("buffer").to_crs("EPSG:4326")
    df_sites["polygon"] = buffers_wgs["buffer"].apply(buffer_to_wkt)

    # Initialize occurrence counts per species
    species_keys = [i for i in df_taxon_table['Species'].unique() if i != '']
    res = []
    for species_name in stqdm(species_keys, desc='GBIF occurrence query'):
        counts = [species_name]
        for _, row in df_sites.iterrows():
            try:
                gbif_res = occ.search(scientificName=species_name, geometry=row["polygon"], limit=0)
                counts.append(gbif_res["count"])
            except Exception:
                counts.append(0)
            time.sleep(0.1)
        res.append(counts)
    res_df = pd.DataFrame(res, columns=['Species'] + df_sites['site'].tolist()) # only samples with GPS coordinates

    # calculate correlation to identify species which are unlikely to occur
    df_taxon_table_s = simple_taxon_table(df_taxon_table)[['Species'] + df_samples]
    df_taxon_table_s = df_taxon_table_s[df_taxon_table_s['Species'] != '']
    df_relative = df_taxon_table_s.copy()
    df_relative[df_samples] = df_relative[df_samples].div(df_relative[df_samples].sum(axis=0), axis=1)
    df_relative[df_samples] = df_relative[df_samples] * 100
    df_relative = df_relative.round(4)

    # Melt both tables to long format
    gbif_long = res_df.melt(id_vars='Species', var_name='Sample', value_name='GBIF (occ.)')
    reads_long = df_relative.melt(id_vars='Species', var_name='Sample', value_name='Reads (%)')
    # Merge by Species and Sample
    combined_long = pd.merge(reads_long, gbif_long, on=['Species', 'Sample'])
    # Optional: reorder columns
    combined_long = combined_long[['Sample', 'Species', 'Reads (%)', 'GBIF (occ.)']]
    combined_long = combined_long.sort_values(['Species', 'Sample'])

    # Export Table
    export_table("Maps", suffix, combined_long, "xlsx", False)
    st.success(f'GBIF occurrence validation finished and saved to "Maps/{suffix}.xlsx".')
    export_analysis_script('Maps', suffix, 'gbif_occurrence_check', {'radius_km': sample_radius})

def taxon_distribution_map():
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    table_display_name = st.session_state['table_display_name']
    name = table_display_name.stem
    distmap_level = st.session_state['distmap_level']
    distmap_taxon = st.session_state['distmap_taxon']
    TTT_colorscale = st.session_state['TTT_colorscale']
    map_style = st.session_state['distmap_style']
    map_zoom = st.session_state['distmap_zoom']
    distmap_save = st.session_state['distmap_save']
    distmap_measure = st.session_state['distmap_measure']
    TTT_scattersize = st.session_state['TTT_scattersize']
    TTT_height = st.session_state['TTT_height']

    ####################################################################################################
    # Filter to taxon to display
    if distmap_measure == 'Rel. Reads':
        df_taxon_table_s = simple_taxon_table(df_taxon_table)
        df_relative = df_taxon_table_s.copy()
        df_relative[df_samples] = df_relative[df_samples].div(df_relative[df_samples].sum(axis=0), axis=1)
        df_relative[df_samples] = df_relative[df_samples] * 100
        alpha_div_values = df_relative[df_relative[distmap_level] == distmap_taxon][df_samples].sum().values.tolist()
        title=f'{distmap_taxon} (Rel. Reads)'
        cmin, cmax = 0, 100
    else:
        df_taxon_table_s = df_taxon_table[df_taxon_table[distmap_level] == distmap_taxon]
        alpha_div_values = (df_taxon_table_s[df_samples] != 0).sum().tolist()
        title=f'{distmap_taxon} ({st.session_state["TTT_hash"]})'
        cmin, cmax = 1, max(alpha_div_values)+1

    ####################################################################################################
    # Prepare site table
    lon_col = "Longitude"
    lat_col = "Latitude"
    df_sites = df_metadata_table[["Samples", lat_col, lon_col]].copy()
    df_sites.columns = ["site", "lat", "lon"]
    # Drop samples without Lat Long
    df_sites = df_sites[(df_sites['lat'] != '') & (df_sites['lon'] != '')]
    # values in the order of the sites (samples without GPS coordinates are not shown)
    sample_values = dict(zip(df_samples, alpha_div_values))
    df_sites[distmap_taxon] = [sample_values.get(i, 0) for i in df_sites['site']]
    df_sites['lat'] = pd.to_numeric(df_sites['lat'], errors='coerce')
    df_sites['lon'] = pd.to_numeric(df_sites['lon'], errors='coerce')
    df_sites = df_sites.dropna(subset=['lat', 'lon'])
    if len(df_sites) == 0:
        st.warning('No valid GPS coordinates found in the Metadata Table!')
        return

    ####################################################################################################
    # Create figure
    fig = go.Figure()

    # add no detection samples
    fig_df = df_sites[df_sites[distmap_taxon] == 0.0]
    fig.add_trace(go.Scattermap(
        lat=fig_df['lat'],
        lon=fig_df['lon'],
        mode='markers+text',
        text=fig_df['site'],
        textposition='top center',
        showlegend=False,
        hovertext=fig_df[distmap_taxon],
        marker=dict(
            size=TTT_scattersize*2,  # marker size
            color='white',  # the column you want to color by
            opacity=0.3,
        )
    ))

    # add detection samples
    fig_df = df_sites[df_sites[distmap_taxon] > 0]
    fig.add_trace(go.Scattermap(
        lat=fig_df['lat'],
        lon=fig_df['lon'],
        mode='markers+text',
        text=fig_df['site'],
        textposition='top center',
        line=dict(width=1, color='black'),
        showlegend=False,
        hovertext=fig_df[distmap_taxon],
        marker=dict(
            size=TTT_scattersize*2,  # marker size
            color=fig_df[distmap_taxon],
            colorscale=TTT_colorscale,
            colorbar=dict(title=title),
            cmin=cmin,
            cmax=cmax,
            opacity=0.9
        )
    ))

    ####################################################################################################
    # Map layout
    fig.update_layout(
        map=dict(
            style=map_style,
            zoom=map_zoom,
            center=dict(lat=df_sites["lat"].mean(), lon=df_sites["lon"].mean())),
            title=f"{table_display_name.stem} – {distmap_taxon}")
    ####################################################################################################
    TTT_plotly_style(fig, y_axis='keep')
    st.plotly_chart(fig, width='stretch', height=TTT_height, config=st.session_state['TTT_config'])

    if distmap_save == 'Yes':
        export_plot("Maps", f"{name}_{distmap_taxon}_{distmap_measure}_distmap", fig, "plotly")
        export_script_values = {'taxon_level': distmap_level, 'taxon': distmap_taxon, 'measure': distmap_measure, 'map_style': map_style, 'zoom': map_zoom}
        export_analysis_script("Maps", f"{name}_{distmap_taxon}_{distmap_measure}_distmap", 'distribution_map', export_script_values)

########################################################################################################################
# PICRUSt2 (predicted functions of bacteria and archaea from 16S rRNA sequences)

PICRUSt2_PROGRAMS = ['picrust2_pipeline.py', 'hmmalign', 'epa-ng', 'gappa', 'Rscript'] # PICRUSt2 + the programs it needs
# conda package of each program
PICRUSt2_PACKAGES = {'picrust2_pipeline.py': 'picrust2', 'hmmalign': 'hmmer', 'epa-ng': 'epa-ng', 'gappa': 'gappa', 'Rscript': 'r-base', 'castor (R)': 'r-castor',
                     'PICRUSt2 ≥ 2.6.4': 'picrust2>=2.6.4'}
# Older PICRUSt2 versions (e.g. 2.4.1) do not work with pandas 3 (AttributeError: 'ArrowStringArray' object has no attribute 'tofile')
PICRUSt2_MIN_VERSION = (2, 6, 4)

def install_picrust2_dependencies(missing):
    # Installs the missing programs into the running (TTT) conda environment
    # --freeze-installed: the packages that are already installed (pandas, numpy, ...) are not changed
    conda = find_conda()
    if conda is None:
        st.error('conda was not found. Please run the command shown above in a terminal (with the TTT environment activated).')
        return
    packages = [PICRUSt2_PACKAGES[i] for i in missing]
    if 'PICRUSt2 ≥ 2.6.4' in missing:
        # Remove the old PICRUSt2 first (e.g. installed with pip from a downloaded folder)
        run_with_live_log([sys.executable, '-m', 'pip', 'uninstall', '-y', 'picrust2'], 'Removing the old PICRUSt2 version:')
    command = [conda, 'install', '-y', '--freeze-installed', '-p', sys.prefix, '-c', 'conda-forge', '-c', 'bioconda'] + packages
    returncode, log_lines = run_with_live_log(command, f'Installing {", ".join(packages)} (this can take a few minutes):')
    check_picrust2.clear()
    if returncode == 0:
        st.success('Installation finished! The installation check is updated below.')
    else:
        st.error('The installation failed - see the log above. You can also run the command shown above in a terminal.')

def find_conda():
    # conda of the running environment (e.g. /opt/miniconda3/bin/conda)
    if os.environ.get('CONDA_EXE'):
        return os.environ['CONDA_EXE']
    conda = find_program(['conda', 'mamba'])
    if conda is not None:
        return conda
    base_conda = Path(sys.prefix).parent.parent / 'bin' / 'conda' # .../miniconda3/envs/TTT -> .../miniconda3/bin/conda
    return str(base_conda) if base_conda.exists() else None

def picrust2_command_prefix(env_name):
    # PICRUSt2 in its own conda environment: "conda run -n picrust2 ..." (output is shown live)
    if env_name == '':
        return []
    return [find_conda(), 'run', '--no-capture-output', '-n', env_name]

@st.cache_data(ttl=300, show_spinner='Checking the PICRUSt2 installation...')
def check_picrust2(env_name):
    """ Returns {program: True/False} for PICRUSt2 and all programs it needs (one check, cached for 5 minutes) """
    if env_name != '' and find_conda() is None:
        return {'conda': False}
    checks = ' '.join([f'command -v {p} >/dev/null && echo "{p}:OK" || echo "{p}:MISSING";' for p in PICRUSt2_PROGRAMS])
    checks += ' Rscript -e "library(castor)" >/dev/null 2>&1 && echo "castor (R):OK" || echo "castor (R):MISSING";'
    checks += ' echo "VERSION: $(picrust2_pipeline.py --version 2>&1 | head -1)"'
    try:
        result = subprocess.run(picrust2_command_prefix(env_name) + ['bash', '-c', checks], capture_output=True, text=True, timeout=120)
        output = result.stdout
    except Exception:
        output = ''
    status = {}
    for program in PICRUSt2_PROGRAMS + ['castor (R)']:
        status[program] = f'{program}:OK' in output
    # PICRUSt2 version (e.g. "PICRUSt2 2.6.4")
    if status['picrust2_pipeline.py']:
        version = re.search(r'VERSION:.*?(\d+)\.(\d+)\.(\d+)', output)
        status['PICRUSt2 ≥ 2.6.4'] = version is not None and tuple(int(i) for i in version.groups()) >= PICRUSt2_MIN_VERSION
    return status

def picrust2_traits():
    table_display_name = st.session_state['table_display_name']
    name = table_display_name.stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    threads = st.session_state['picrust2_threads']

    env_name = st.session_state['picrust2_env'].strip() if st.session_state['picrust2_install'] == 'Separate conda environment' else ''
    status = check_picrust2(env_name)
    if not all(status.values()):
        st.error(f'PICRUSt2 is not ready - missing: {", ".join([k for k, v in status.items() if v == False])}')
        return

    # Output folder (PICRUSt2 needs an empty/new output folder)
    output_folder = analysis_folder('PICRUSt2') / 'picrust2_output' # the other files are saved one folder above
    if output_folder.exists():
        import shutil
        shutil.rmtree(output_folder)
    os.makedirs(output_folder.parent, exist_ok=True)

    # Input: sequences (FASTA) and read table (TSV)
    df = df_taxon_table[df_taxon_table[df_samples].sum(axis=1) != 0]
    fasta_file = output_folder.parent / f'{name}_sequences.fasta'
    with open(fasta_file, 'w') as f:
        for hash, seq in zip(df['Hash'].values.tolist(), df['Seq'].values.tolist()):
            f.write(f'>{hash}\n{seq}\n')
    table_file = output_folder.parent / f'{name}_read_table.tsv'
    read_table = df[['Hash'] + df_samples].rename(columns={'Hash': 'sequence'})
    read_table.to_csv(table_file, sep='\t', index=False)

    # Run PICRUSt2
    # PICRUSt2 is started with a higher Python recursion limit: reading large/deep reference trees (dendropy)
    # otherwise fails with "RecursionError: maximum recursion depth exceeded"
    python = sys.executable if env_name == '' else 'python'
    start_picrust2 = ("import sys, shutil, runpy; sys.setrecursionlimit(100000); "
                      "script = shutil.which('picrust2_pipeline.py'); sys.argv = [script] + sys.argv[1:]; "
                      "runpy.run_path(script, run_name='__main__')")
    command = picrust2_command_prefix(env_name) + [python, '-c', start_picrust2, '-s', fasta_file, '-i', table_file, '-o', output_folder, '-p', threads]
    returncode, log_lines = run_with_live_log(command, 'PICRUSt2 progress (this can take a while):', log_file=output_folder.parent / f'{name}_picrust2.log')
    if returncode != 0:
        st.error(f'PICRUSt2 failed - see the log above and "PICRUSt2/{name}_picrust2.log".')
        return

    # Per ESV: 16S copy number and NSTI (how close the ESV is to a reference genome) -> traits
    # PICRUSt2 2.6: "combined_marker_predicted_and_nsti.tsv.gz" (best of bacteria/archaea), older versions: "marker_predicted_and_nsti.tsv.gz"
    marker_file = output_folder / 'combined_marker_predicted_and_nsti.tsv.gz'
    if not marker_file.exists():
        marker_file = output_folder / 'marker_predicted_and_nsti.tsv.gz'
    traits = ['PICRUSt2 16S copies', 'PICRUSt2 NSTI', 'PICRUSt2 domain']
    if marker_file.exists():
        marker_df = pd.read_csv(marker_file, sep='\t', index_col=0) # index = Hash
        marker_df = marker_df.rename(columns={'16S_rRNA_count': 'PICRUSt2 16S copies', 'metadata_NSTI': 'PICRUSt2 NSTI', 'best_domain': 'PICRUSt2 domain'})
        df_taxon_table = df_taxon_table.drop(columns=traits, errors='ignore')
        for col in traits:
            if col in marker_df.columns:
                df_taxon_table[col] = df_taxon_table['Hash'].map(marker_df[col]).fillna('')
        df_taxon_table = move_before_seq(df_taxon_table, [i for i in traits if i in df_taxon_table.columns])

        # Export (the active table is updated)
        export_taxon_table(table_display_name, df_taxon_table, df_metadata_table, '', st.session_state['TTT_tableformat'])
        st.session_state['df_taxon_table'] = df_taxon_table.copy()
        species_loc = df_taxon_table.columns.tolist().index('Species')
        st.session_state['df_traits_table'] = df_taxon_table.columns.tolist()[species_loc+1:df_taxon_table.columns.tolist().index('Seq')]

    # Per sample: predicted pathways, enzymes (EC) and KEGG orthologs (KO) -> one Excel file + one Taxon Table each
    # sheet name: (PICRUSt2 file, description mode of add_descriptions.py, short name for the Taxon Table)
    result_files = {
        'Pathways (MetaCyc)': (output_folder / 'pathways_out' / 'path_abun_unstrat.tsv.gz', 'METACYC', 'MetaCyc'),
        'Enzymes (EC)': (output_folder / 'EC_metagenome_out' / 'pred_metagenome_unstrat.tsv.gz', 'EC', 'EC'),
        'KEGG orthologs (KO)': (output_folder / 'KO_metagenome_out' / 'pred_metagenome_unstrat.tsv.gz', 'KO', 'KO'),
    }
    output_xlsx = output_folder.parent / f'{name}_PICRUSt2_predictions.xlsx'
    n_functions = {}
    function_tables = []
    with pd.ExcelWriter(output_xlsx, engine='xlsxwriter') as writer:
        for sheet, (file, description_mode, short_name) in result_files.items():
            if file.exists():
                file = picrust2_add_descriptions(file, description_mode, env_name) # adds a "description" column (if possible)
                result_df = pd.read_csv(file, sep='\t')
                n_functions[sheet] = len(result_df)
                result_df.head(1048575).to_excel(writer, sheet_name=sheet, index=False)
                # Relative abundance: % of all predicted functions per sample (columns sum to 100)
                sample_cols = [i for i in result_df.columns if i in df_samples]
                relative_df = result_df.copy()
                relative_df[sample_cols] = result_df[sample_cols].div(result_df[sample_cols].sum(axis=0).replace(0, np.nan), axis=1).fillna(0) * 100
                relative_df.head(1048575).to_excel(writer, sheet_name=f'{sheet} %', index=False)
                # Taxon Table (predicted abundances, not relative)
                function_tables.append(picrust2_function_table(result_df, sheet, short_name, sample_cols, df_metadata_table))

    # Summary
    st.success('PICRUSt2 finished!')
    export_analysis_script('PICRUSt2', f'{name}_picrust2', 'picrust2', {'threads': threads, 'conda_env': env_name})
    if marker_file.exists():
        n_excluded = (df_taxon_table['PICRUSt2 NSTI'] == '').sum()
        st.info(f'The traits "PICRUSt2 16S copies" and "PICRUSt2 NSTI" were added to the active table. '
                f'{n_excluded} {st.session_state["TTT_hash"]} got no prediction (no close reference genome, NSTI > 2, or no 16S sequence).')
    st.write(f'Predicted functions per sample: ' + ', '.join([f'{v:,} {k}' for k, v in n_functions.items()]) + f' → "PICRUSt2/{output_xlsx.name}"')
    st.caption('Each function is written twice: as predicted abundance (based on the read counts, corrected for the 16S copy number) '
               'and as relative abundance (sheets ending with "%": percent of all predicted functions per sample).')
    if function_tables != []:
        st.write('**Function tables** (Taxon Table format, predicted abundances) - can be loaded and analysed in TTT like any Taxon Table:')
        for output_file in function_tables:
            st.button(f'📥 Continue with "{Path(output_file).name}"', on_click=load_new_table, args=(output_file,), key=f'load_{Path(output_file).name}')

def picrust2_add_descriptions(file, description_mode, env_name):
    # PICRUSt2 tool "add_descriptions.py": adds the names of the functions (e.g. K00001 -> alcohol dehydrogenase)
    output_file = file.parent / file.name.replace('.tsv.gz', '_descrip.tsv.gz')
    command = picrust2_command_prefix(env_name) + ['add_descriptions.py', '-i', str(file), '-m', description_mode, '-o', str(output_file)]
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=600)
    except Exception:
        return file
    return output_file if result.returncode == 0 and output_file.exists() else file

def picrust2_function_table(result_df, sheet, short_name, sample_cols, df_metadata_table):
    # One row per function: Hash + Species = function ID, Phylum = type of function, description as trait
    # Values = predicted abundances rounded to whole numbers (like read counts), NOT relative
    id_col = result_df.columns[0]
    df = pd.DataFrame({'Hash': result_df[id_col].astype(str)})
    for level in ['Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']:
        df[level] = ''
    df['Phylum'] = sheet
    df['Species'] = result_df[id_col].astype(str)
    df['Similarity'] = 100
    if 'description' in result_df.columns:
        df['Description'] = result_df['description'].fillna('').astype(str)
    df['Seq'] = ''
    for sample in sample_cols:
        df[sample] = np.rint(pd.to_numeric(result_df[sample], errors='coerce').fillna(0)).astype(int)
    metadata = df_metadata_table[df_metadata_table['Samples'].isin(sample_cols)]
    return export_taxon_table(st.session_state['table_display_name'], df, metadata, f'PICRUSt2_{short_name}', st.session_state['TTT_tableformat'])

########################################################################################################################
# ESC calculation

def convert_to_perlodes():
    # Make copies of input dataframes to prevent altering the originals
    table_display_name = st.session_state['table_display_name'].stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples'].copy()
    table_display_name = st.session_state['table_display_name']
    df_taxon_cols = st.session_state['df_taxon_cols']
    perlodes_measure = st.session_state['perlodes_measure']

    # Check if all required columns are present in the table:
    perlodes_cols = {
        "Perlodes_river_type": "",
        "Perlodes_taxa_list": "original",
        "Perlodes_usage": "keine"}

    available_metadata = df_metadata_table.columns.tolist()
    if not all(col in available_metadata for col in perlodes_cols.keys()):
        st.warning('Could not find all required PERLODES columns in the Metadata Table.')
        for col, values in perlodes_cols.items():
            df_metadata_table[col] = values
        export_taxon_table(table_display_name, df_taxon_table, df_metadata_table, '', st.session_state['TTT_tableformat'])
        st.info('You table was updated - please fill out and reload you Taxon Table.')
        open_file(table_display_name)
        return

    # Lowest assigned taxon of each hash (e.g. the genus if the species is missing)
    lowest_taxon = df_taxon_table[df_taxon_cols].replace('', np.nan).ffill(axis=1).iloc[:, -1]
    df_taxon_table = df_taxon_table[lowest_taxon.notna()]
    lowest_taxon = lowest_taxon[lowest_taxon.notna()]

    # Sum up per taxon (vectorised, keeps the order of first appearance)
    reads_per_taxon = df_taxon_table[df_samples].groupby(lowest_taxon, sort=False).sum()
    if perlodes_measure == "Presence/Absence":
        perlodes_values = (reads_per_taxon != 0).astype(int)
    elif perlodes_measure == 'Rel. Reads':
        perlodes_values = reads_per_taxon.div(df_taxon_table[df_samples].sum(axis=0), axis=1) * 100
    else:
        # number of hashes per taxon
        perlodes_values = (df_taxon_table[df_samples] != 0).groupby(lowest_taxon, sort=False).sum()

    # create initial df
    species = perlodes_values.index.tolist()
    index = [i for i in range(1,1+len(species))]
    perlodes_df = pd.DataFrame(species, columns=['species'])
    perlodes_df.insert(0, '', index)
    perlodes_df = pd.concat([perlodes_df, perlodes_values.reset_index(drop=True)], axis=1)

    # convert the df to match the (complicated) perlodes input format
    columns = ['ID_ART', 'TAXON_NAME'] + df_samples
    # (metadata values in the same order as the samples)
    # Gewässertyp
    gewässertyp = ['Gewässertyp', ''] + metadata_for_samples(df_metadata_table, df_samples, 'Perlodes_river_type')
    # Taxaliste
    Taxaliste = ['Taxaliste', ''] + metadata_for_samples(df_metadata_table, df_samples, 'Perlodes_taxa_list')
    # Nutzung
    Nutzung = ['Nutzung', ''] + metadata_for_samples(df_metadata_table, df_samples, 'Perlodes_usage')

    taxa = [[1] + i[1:] for i in perlodes_df.values.tolist()]
    df_list = [gewässertyp] + [Taxaliste] + [Nutzung] + taxa
    perlodes_input_df = pd.DataFrame(df_list, columns=columns)

    if perlodes_measure == 'Presence/Absence':
        suffix = f'{table_display_name.stem}_PA'
    elif perlodes_measure == 'Rel. Reads':
        suffix = f'{table_display_name.stem}_RelReads'
    else:
        suffix = f'{table_display_name.stem}_Haplotyes'
    export_table("Perlodes", suffix, perlodes_input_df, "xlsx", False)
    st.success(f'Wrote Perlodes input file.')
    export_analysis_script('Perlodes', suffix, 'perlodes', {'measure': perlodes_measure})

## Perlodes results -> Metadata Table
# Metrics of the Perlodes export (sheet "Metrics", column "Metric-Bezeichnung") that are added to the Metadata Table by default
PERLODES_METRICS = ['Anzahl Taxa', 'Anzahl Gattungen', 'Anzahl Familien', 'Simpson-Index', 'Shannon-Wiener-Index', 'Margalef-Index', 'Evenness',
    'Deutscher Saprobienindex (neu)', '- Anzahl Indikatortaxa', 'Saprobienindex (Zelinka & Marvan)',
    '- [%] xenosaprob', '- [%] oligosaprob', '- [%] beta-mesosaprob', '- [%] alpha-mesosaprob', '- [%] polysaprob', '- [%] nicht eingestuft',
    '- [%] xenosaprob (eingestufte Taxa = 100%)', '- [%] oligosaprob (eingestufte Taxa = 100%)', '- [%] beta-mesosaprob (eingestufte Taxa = 100%)',
    '- [%] alpha-mesosaprob (eingestufte Taxa = 100%)', '- [%] polysaprob (eingestufte Taxa = 100%)',
    '- [%] xenosaprob (eingestufte Taxa = 100% / AK)', '- [%] oligosaprob (eingestufte Taxa = 100% / AK)', '- [%] beta-mesosaprob (eingestufte Taxa = 100% / AK)',
    '- [%] alpha-mesosaprob (eingestufte Taxa = 100% / AK)', '- [%] polysaprob (eingestufte Taxa = 100% / AK)',
    'Potamon-Typie-Index (PTI)',
    '- [%] Zonation Krenal', '- [%] Zonation Hypokrenal', '- [%] Zonation Epirhithral', '- [%] Zonation Metarhithral', '- [%] Zonation Hyporhithral',
    '- [%] Zonation Epipotamal', '- [%] Zonation Metapotamal', '- [%] Zonation Hypopotamal', '- [%] Zonation Littoral', '- [%] Zonation Profundal',
    '- [%] Zonation Nicht eingestuft',
    '- [%] Zonation Krenal (eingestufte Taxa = 100%)', '- [%] Zonation Hypokrenal (eingestufte Taxa = 100%)', '- [%] Zonation Epirhithral (eingestufte Taxa = 100%)',
    '- [%] Zonation Metarhithral (eingestufte Taxa = 100%)', '- [%] Zonation Hyporhithral (eingestufte Taxa = 100%)', '- [%] Zonation Epipotamal (eingestufte Taxa = 100%)',
    '- [%] Zonation Metapotamal (eingestufte Taxa = 100%)', '- [%] Zonation Hypopotamal (eingestufte Taxa = 100%)', '- [%] Zonation Littoral (eingestufte Taxa = 100%)',
    '- [%] Zonation Profundal (eingestufte Taxa = 100%)',
    'Rhithron-Typie-Index (RTI)',
    '- [%] Habitat Argylal', '- [%] Habitat Pelal', '- [%] Habitat Psammal', '- [%] Habitat Akal', '- [%] Habitat Lithal', '- [%] Habitat Phytal',
    '- [%] Habitat POM', '- [%] Habitat Andere', '- [%] Habitat Nicht eingestuft',
    '- [%] Habitat Argylal (eingestufte Taxa = 100%)', '- [%] Habitat Pelal (eingestufte Taxa = 100%)', '- [%] Habitat Psammal (eingestufte Taxa = 100%)',
    '- [%] Habitat Akal (eingestufte Taxa = 100%)', '- [%] Habitat Lithal (eingestufte Taxa = 100%)', '- [%] Habitat Phytal (eingestufte Taxa = 100%)',
    '- [%] Habitat POM (eingestufte Taxa = 100%)', '- [%] Habitat Andere (eingestufte Taxa = 100%)',
    '- [%] Strömung Typ LB', '- [%] Strömung Typ LP', '- [%] Strömung Typ LR', '- [%] Strömung Typ RL', '- [%] Strömung Typ RP', '- [%] Strömung Typ RB',
    '- [%] Strömung Typ IN', '- [%] Strömung Nicht eingestuft',
    '- [%] Strömung Typ LB (eingestufte Taxa = 100%)', '- [%] Strömung Typ LP (eingestufte Taxa = 100%)', '- [%] Strömung Typ LR (eingestufte Taxa = 100%)',
    '- [%] Strömung Typ RL (eingestufte Taxa = 100%)', '- [%] Strömung Typ RP (eingestufte Taxa = 100%)', '- [%] Strömung Typ RB (eingestufte Taxa = 100%)',
    '- [%] Strömung Typ IN (eingestufte Taxa = 100%)',
    'Rheoindex nach Banning (Abundanzen)', 'Rheoindex nach Banning (HK)',
    '- [%] Ernährung Zerkleinerer', '- [%] Ernährung Sedimentfresser', '- [%] Ernährung Weidegänger', '- [%] Ernährung aktive Filtrierer',
    '- [%] Ernährung passive Filtrierer', '- [%] Ernährung Holzfresser', '- [%] Ernährung Räuber', '- [%] Ernährung Zellstecher', '- [%] Ernährung Parasiten',
    '- [%] Ernährung Andere', '- [%] Ernährung Nicht eingestuft',
    '- [%] Ernährung Zerkleinerer (eingestufte Taxa = 100%)', '- [%] Ernährung Sedimentfresser (eingestufte Taxa = 100%)', '- [%] Ernährung Weidegänger (eingestufte Taxa = 100%)',
    '- [%] Ernährung aktive Filtrierer (eingestufte Taxa = 100%)', '- [%] Ernährung passive Filtrierer (eingestufte Taxa = 100%)', '- [%] Ernährung Holzfresser (eingestufte Taxa = 100%)',
    '- [%] Ernährung Räuber (eingestufte Taxa = 100%)', '- [%] Ernährung Zellstecher (eingestufte Taxa = 100%)', '- [%] Ernährung Parasiten (eingestufte Taxa = 100%)',
    '- [%] Ernährung Andere (eingestufte Taxa = 100%)',
    'Verhältnis aktive/passive Filtrierer', 'Rithron-Ernährungstypen-Index (RETI)',
    '- [%] Fortbewegung schwebend/treibend', '- [%] Fortbewegung schwimmend/tauchend', '- [%] Fortbewegung kriechend/laufend', '- [%] Fortbewegung grabend/bohrend',
    '- [%] Fortbewegung (semi)sessil', '- [%] Fortbewegung Andere (z.B. kletternd)', '- [%] Fortbewegung Nicht eingestuft',
    '- [%] Fortbewegung schwebend/treibend (eingestufte Taxa = 100%)', '- [%] Fortbewegung schwimmend/tauchend (eingestufte Taxa = 100%)',
    '- [%] Fortbewegung kriechend/laufend (eingestufte Taxa = 100%)', '- [%] Fortbewegung grabend/bohrend (eingestufte Taxa = 100%)',
    '- [%] Fortbewegung (semi)sessil (eingestufte Taxa = 100%)', '- [%] Fortbewegung Andere (z.B. kletternd) (eingestufte Taxa = 100%)',
    '- [%] Salinität Süßwasser (< 0,5 ‰)', '- [%] Salinität oligohalin (0,5 - 5‰)', '- [%] Salinität mesohalin (5 - 18 ‰)', '- [%] Salinität polyhalin (18 - 30 ‰)',
    '- [%] Salinität euhalin (> 30 ‰)', '- [%] Salinität Nicht eingestuft',
    '- [%] Salinität Süßwasser (< 0,5 ‰) (eingestufte Taxa = 100%)', '- [%] Salinität oligohalin (0,5 - 5‰) (eingestufte Taxa = 100%)',
    '- [%] Salinität mesohalin (5 - 18 ‰) (eingestufte Taxa = 100%)', '- [%] Salinität polyhalin (18 - 30 ‰) (eingestufte Taxa = 100%)',
    '- [%] Salinität euhalin (> 30 ‰) (eingestufte Taxa = 100%)',
    'Lake-Outlet-Index (LTI)', '- Neozoenanteil', '- wärmeliebende Neozoen', '- Anzahl tFG-Taxa', '- SPEAR-Index', '- SPEAR-Index normiert', '- SPEAR-Klasse',
    '- #Porifera', '- #Coelenterata', '- #Bryozoa', '- #Turbellaria', '- #Gastropoda', '- #Bivalvia', '- #Oligochaeta', '- #Hirudinea', '- #Polychaeta',
    '- #Crustacea', '- #Ephemeroptera', '- #Odonata', '- #Plecoptera', '- #Heteroptera', '- #Coleoptera', '- #Planipennia', '- #Megaloptera',
    '- #Trichoptera', '- #Lepidoptera', '- #Diptera', '- #EPT', '- #EPTCBO',
    '- [%] Porifera', '- [%] Coelenterata', '- [%] Bryozoa', '- [%] Turbellaria', '- [%] Gastropoda', '- [%] Bivalvia', '- [%] Oligochaeta', '- [%] Hirudinea',
    '- [%] Polychaeta', '- [%] Crustacea', '- [%] Ephemeroptera', '- [%] Odonata', '- [%] Plecoptera', '- [%] Heteroptera', '- [%] Coleoptera',
    '- [%] Planipennia', '- [%] Megaloptera', '- [%] Trichoptera', '- [%] Lepidoptera', '- [%] Diptera', '- [%] EPT', '- [%] EPT (HK)'] + \
    [f'- KLIWA-Index (Typ {t}){k}' for k in ['_kont', ''] for t in ['1.1 / 2.1 / 3.1', '1.2 / 2.2 / 3.2', '4', '5', '5.1', '6 / 6_K', '7', '9', '9.1 / 9.1_K', '9.2',
                                                                      '10', '11', '12', '14', '15', '15_groß', '16', '17', '18', '19', '20']]

def perlodes_metric_name(metric):
    # Readable column names for the Metadata Table, e.g.
    # '- [%] Habitat Pelal' -> 'Perlodes Habitat Pelal [%]' | '- #EPT' -> 'Perlodes EPT [n]' | '- KLIWA-Index (Typ 4)_kont' -> 'Perlodes KLIWA-Index (Typ 4) kontinuierlich'
    name = str(metric).strip()
    unit = ''
    if name.startswith('- '):
        name = name[2:].strip()
    if name.startswith('[%] '):
        name, unit = name[4:].strip(), ' [%]'
    elif name.startswith('#'):
        name, unit = name[1:].strip(), ' [n]'
    if name.endswith('_kont'):
        name = name[:-5] + ' kontinuierlich'
    return f'Perlodes {name}{unit}'

def perlodes_to_number(value):
    # Perlodes values can be numbers, text ('2,35') or classes (e.g. SPEAR-Klasse) -> number if possible, otherwise the text
    try:
        return float(str(value).replace(',', '.'))
    except ValueError:
        return value

def import_perlodes_results(perlodes_file, metrics):
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']
    table_display_name = st.session_state['table_display_name']

    # Perlodes export: one row per metric, one column per sample
    df = pd.read_excel(perlodes_file, sheet_name='Metrics').fillna('')
    df = df[df['Metric-Bezeichnung'].isin(metrics)].drop_duplicates(subset='Metric-Bezeichnung')
    df_metrics = df.set_index('Metric-Bezeichnung').transpose() # one row per sample, one column per metric
    df_metrics.columns.name = None

    # Only the samples of the Taxon Table (other columns of the export are ignored)
    found_samples = [i for i in df_metrics.index if i in df_samples]
    missing_samples = [i for i in df_samples if i not in df_metrics.index]
    if found_samples == []:
        st.error('None of the samples of your Taxon Table were found in the Perlodes export. Please check the sample names.')
        return
    df_metrics = df_metrics.loc[found_samples]

    # Add the metrics to the Metadata Table (old Perlodes columns with the same name are replaced)
    new_columns = []
    for metric in df_metrics.columns:
        column = perlodes_metric_name(metric)
        values = df_metrics[metric].map(perlodes_to_number)
        df_metadata_table[column] = df_metadata_table['Samples'].map(values).fillna('')
        new_columns.append(column)

    # Export (the active table is updated)
    export_taxon_table(table_display_name, df_taxon_table, df_metadata_table, '', st.session_state['TTT_tableformat'])
    st.session_state['df_metadata_table'] = df_metadata_table.copy()
    st.session_state['df_metadata_table_editor'] = df_metadata_table.copy()
    st.success(f'Added {len(new_columns)} Perlodes metrics for {len(found_samples)} samples to the Metadata Table.')
    if missing_samples != []:
        st.warning(f'{len(missing_samples)} samples were not found in the Perlodes export: {", ".join(missing_samples)}')
    st.dataframe(df_metadata_table[['Samples'] + new_columns], hide_index=True)

def calculate_diathor_index():
    # Tables & Samples
    table_display_name = st.session_state['table_display_name']
    name = table_display_name.stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    df_samples = st.session_state['df_samples']

    # Variables
    diathor_measure = st.session_state['diathor_measure']

    # collect species
    # Remove empty species once
    df = df_taxon_table[df_taxon_table['Species'] != ''].copy()

    # Precompute total reads per sample (only once!)
    total_reads = df[df_samples].sum()

    # Aggregate reads per species
    grouped = df.groupby('Species')[df_samples].sum()

    if diathor_measure == 'Presence/Absence':
        result = (grouped > 0).astype(int)

    elif diathor_measure == 'Rel. Reads':
        result = grouped.div(total_reads, axis=1) * 100

    else:  # hash count
        result = (
            df.groupby('Species')[df_samples]
            .apply(lambda x: (x != 0).sum())
        )

    # Sort species
    result = result.sort_index()

    # Add index column like before
    result.insert(0, 'species', result.index)

    # Reset index for clean df
    diathor_df = result.reset_index(drop=True)

    # drop empty samples
    sample_sums = diathor_df[df_samples].sum()
    samples_to_keep = sample_sums[sample_sums != 0].index.tolist()
    diathor_df = diathor_df[['species'] + samples_to_keep]

    # write the filtered list to a dataframe
    table_name = f"{diathor_measure.replace('/', '_').replace(' ', '')}"
    diathor_csv = export_table("Diathor", table_name, diathor_df, "csv")
    st.success(f'Wrote Diathor input file.')

    ## Calculate Diathor
    output_folder = diathor_csv.parent.joinpath(diathor_csv.stem)
    os.makedirs(output_folder, exist_ok=True)
    output_xlsx = output_folder.joinpath(str(diathor_csv.name).replace('.csv', '.xlsx'))
    log_txt = Path(str(output_xlsx).replace('.xlsx', '.log'))
    path_to_ttt = Path(__file__).resolve().parent
    script_path = path_to_ttt / 'Rscripts' / 'diathor.R'
    if find_program(['Rscript']) is None:
        st.error('R (Rscript) was not found. Please install R to calculate the Diathor indices.')
        return
    returncode, log_lines = run_with_live_log(['Rscript', script_path, '-i', diathor_csv, '-o', output_xlsx], 'Diathor progress:', log_file=log_txt)
    if returncode != 0:
        st.error(f'Diathor failed - see the log above and "{log_txt.name}".')
        return
    st.success(f'Finished Diathor calculations.')
    export_analysis_script('Diathor', table_name, 'diathor', {'measure': diathor_measure, 'r_script': str(script_path)})

def calculate_efi_index():

    # Tables & Samples
    table_display_name = st.session_state['table_display_name']
    name = table_display_name.stem
    df_taxon_table = st.session_state['df_taxon_table'].copy()
    df_metadata_table = st.session_state['df_metadata_table'].copy()

    # Variables
    efi_placeholder = st.session_state['efi_placeholder']
    efi_measure = st.session_state['efi_measure']
    taxon_table_taxonomy = list(st.session_state['tax_level_plurals'].keys())

    # Check if all required columns are present in the table:
    efi_columns = {
        "EFI_Day": 1,
        "EFI_Month": 1,
        "EFI_Year": 2026,
        "EFI_Longitude": 39.664704931322646,
        "EFI_Latitude": -5.939361568912182,
        "EFI_Actual.river.slope": 1.1,
        "EFI_Temp.jul": 20,
        "EFI_Temp.jan": 10,
        "EFI_Floodplain.site": "No",
        "EFI_Water.source.type": "Pluvial",
        "EFI_Geomorph.river.type": "Meand regular",
        "EFI_Distance.from.source": 58,
        "EFI_Area.ctch": 450,
        "EFI_Natural.sediment": "Gravel/Pebble/Cobble",
        "EFI_Ecoreg": "Central highlands",
        "EFI_Eft.type": "T.15",
        "EFI_Fished.area": 500,
        "EFI_Method": "Wading"
    }
    available_metadata = df_metadata_table.columns.tolist()
    if not all(col in available_metadata for col in efi_columns.keys()):
        st.warning('Could not find all required EFI columns in the Metadata Table.')
        for col, values in efi_columns.items():
            if efi_placeholder == 'Yes':
                df_metadata_table[col] = values
            else:
                df_metadata_table[col] = ''
        export_taxon_table(table_display_name, df_taxon_table, df_metadata_table, '', st.session_state['TTT_tableformat'])
        st.info('You table was updated - please fill out and reload you Taxon Table.')
        open_file(table_display_name)
        return

    df_samples = st.session_state['df_samples'].copy()
    df_metadata_table_efi = df_metadata_table[['Samples'] + list(efi_columns.keys())]

    # Filter samples
    samples = [sample for sample in df_samples if '' not in df_metadata_table_efi[df_metadata_table_efi['Samples'] == sample].values.tolist()[0]]

    if len(samples) == 0:
        st.warning('Please fill out the required metadata for at least one sample!')
        return

    # efi_measure = 'Diversity'
    # collect species
    i = 1
    efi_df_values = []
    for sample in stqdm(samples, desc='Preparing EFI input'): # only samples with complete EFI metadata
        if efi_measure == 'Presence/Absence' or efi_measure == 'Rel. Reads':
            taxon_dict = {}
            total_reads = df_taxon_table[sample].sum()
            for OTU in df_taxon_table[taxon_table_taxonomy + [sample]].values.tolist():
                taxon = [item for item in OTU[0:7] if item != ''][-1]
                if taxon not in taxon_dict.keys():
                    n_reads = OTU[-1]
                    taxon_dict[taxon] = n_reads
                else:
                    n_reads = OTU[-1]
                    taxon_dict[taxon] = taxon_dict[taxon] + n_reads
        else:
            taxa = [i for i in df_taxon_table[df_taxon_table[sample] != 0]['Species'].values.tolist() if i != '']
            taxon_dict = {i: taxa.count(i) for i in set(taxa)}

        efi_sample_metadata = df_metadata_table_efi[df_metadata_table_efi['Samples'] == sample].values.tolist()
        for taxon, reads in taxon_dict.items():
            if reads != 0:
                if efi_measure == 'Presence/Absence':
                    total_number_run1 = 1
                    number_length_below_150 = 1
                    number_length_above_150 = 0
                elif efi_measure == 'Rel. Reads':
                    total_number_run1 = round(reads / total_reads * 100, 3)
                    number_length_below_150 = total_number_run1
                    number_length_above_150 = 0
                else:
                    total_number_run1 = reads
                    number_length_below_150 = reads
                    number_length_above_150 = 0
                species_values = efi_sample_metadata[0] + [0, taxon, total_number_run1, number_length_below_150, number_length_above_150, 'abc', i, taxon]
                efi_df_values.append(species_values)
                i +=1

    # construct EFI dataframe
    efi_df = pd.DataFrame(efi_df_values, columns=['Sample.code'] + [i.replace('EFI_', '') for i in list(efi_columns.keys())] + ['Medit', 'Species', 'Total.number.run1', 'Number.length.below.150', 'Number.length.over.150', 'Sampling.location', 'code', 'species'])

    # add dummy values
    # other EFI will crash in some cases...
    path_to_ttt = Path(__file__).resolve().parent
    efi_table = path_to_ttt / 'WFD_conversion' / 'efi_table.xlsx'
    efi_dummy_df = pd.read_excel(efi_table, sheet_name='Sheet3').fillna('')
    efi_dummy_df = efi_dummy_df[efi_df.columns.tolist()]
    efi_df = pd.concat([efi_df, efi_dummy_df], ignore_index=True)
    efi_df['code'] = [i for i in range(1, len(efi_df)+1)]

    # write the filtered list to a dataframe
    table_name = f"{efi_measure.replace('/', '_').replace(' ', '')}"
    efi_xlsx = export_table("EFI", table_name, efi_df, "xlsx")
    st.success(f'Wrote EFI input file.')

    ####################################################################################################################
    ## Calculate EFI
    st.info('EFI output progress is printed to the terminal.')
    active_project_path = st.session_state['active_project_path']
    efi_results_xlsx = analysis_folder("EFI") / f"{name}_{table_name}_results.xlsx"
    efi_log = analysis_folder("EFI") / f"{name}_{table_name}.log"
    script_path = path_to_ttt / 'Rscripts' / 'EFI.R'
    efi_directory = path_to_ttt / 'Rscripts'
    if find_program(['Rscript']) is None:
        st.error('R (Rscript) was not found. Please install R to calculate the EFI.')
        return
    returncode, log_lines = run_with_live_log(['Rscript', script_path, '-d', efi_directory, '-i', efi_xlsx, '-o', efi_results_xlsx], 'EFI progress:', log_file=efi_log)
    if returncode != 0:
        st.error(f'EFI calculation failed - see the log above and "{efi_log.name}".')
        return
    st.success(f'Finished EFI calculations!')
    export_analysis_script('EFI', f'{name}_{table_name}', 'efi', {'measure': efi_measure, 'r_folder': str(efi_directory), 'efi_dummy_file': str(efi_table)})

########################################################################################################################
# side bar

def TTT_variables():

    directories_to_create = ["Venn_diagrams","TaXon_tables", "Rarefaction_curves",
                             "Site_occupancy_plots", "Read_proportions_plots",
                             "Krona_charts", "Alpha_diversity", "Beta_diversity",
                             "PCoA_plots", "Replicate_analysis", "GBIF", "Occurrence_analysis",
                             "Per_taxon_statistics", "NMDS_plots", "Table_comparison", "Perlodes",
                             "EFI", "Diathor", "Phylib", "Time_series", "Basic_stats", "Fasta", "Import",
                             "Rarefaction_curves"]

    available_templates_list = ['TaxonTableTools', 'seaborn', 'ggplot2', 'simple_white', 'plotly', 'plotly_dark', 'presentation', 'plotly_white']

    available_clustering_units = ['OTUs', 'zOTUs', 'ESVs', 'ASVs']

    plotly_colors = ["aliceblue", "antiquewhite", "aqua", "aquamarine", "azure",
    "beige", "bisque", "black", "blanchedalmond", "blue",
    "blueviolet", "brown", "burlywood", "cadetblue",
    "chartreuse", "chocolate", "coral", "cornflowerblue",
    "cornsilk", "crimson", "cyan", "darkblue", "darkcyan",
    "darkgoldenrod", "darkgray", "darkgrey", "darkgreen",
    "darkkhaki", "darkmagenta", "darkolivegreen", "darkorange",
    "darkorchid", "darkred", "darksalmon", "darkseagreen",
    "darkslateblue", "darkslategray", "darkslategrey",
    "darkturquoise", "darkviolet", "deeppink", "deepskyblue",
    "dimgray", "dimgrey", "dodgerblue", "firebrick",
    "floralwhite", "forestgreen", "fuchsia", "gainsboro",
    "ghostwhite", "gold", "goldenrod", "gray", "grey", "green",
    "greenyellow", "honeydew", "hotpink", "indianred", "indigo",
    "ivory", "khaki", "lavender", "lavenderblush", "lawngreen",
    "lemonchiffon", "lightblue", "lightcoral", "lightcyan",
    "lightgoldenrodyellow", "lightgray", "lightgrey",
    "lightgreen", "lightpink", "lightsalmon", "lightseagreen",
    "lightskyblue", "lightslategray", "lightslategrey",
    "lightsteelblue", "lightyellow", "lime", "limegreen",
    "linen", "magenta", "maroon", "mediumaquamarine",
    "mediumblue", "mediumorchid", "mediumpurple",
    "mediumseagreen", "mediumslateblue", "mediumspringgreen",
    "mediumturquoise", "mediumvioletred", "midnightblue",
    "mintcream", "mistyrose", "moccasin", "navajowhite", "navy",
    "oldlace", "olive", "olivedrab", "orange", "orangered",
    "orchid", "palegoldenrod", "palegreen", "paleturquoise",
    "palevioletred", "papayawhip", "peachpuff", "peru", "pink",
    "plum", "powderblue", "purple", "red", "rosybrown",
    "royalblue", "saddlebrown", "salmon", "sandybrown",
    "seagreen", "seashell", "sienna", "silver", "skyblue",
    "slateblue", "slategray", "slategrey", "snow", "springgreen",
    "steelblue", "tan", "teal", "thistle", "tomato", "turquoise",
    "violet", "wheat", "white", "whitesmoke", "yellow",
    "yellowgreen"]

    available_colorsequences = {"Plotly":px.colors.qualitative.Plotly, "G10":px.colors.qualitative.G10,
    "T10":px.colors.qualitative.T10, "Alphabet":px.colors.qualitative.Alphabet, "Dark24":px.colors.qualitative.Dark24, "Dark24_r":px.colors.qualitative.Dark24_r,
    "Light24":px.colors.qualitative.Light24, "Set1":px.colors.qualitative.Set1, "Pastel1":px.colors.qualitative.Pastel,
    "Dark2":px.colors.qualitative.Dark2, "Set2":px.colors.qualitative.Set2, "Pastel2":px.colors.qualitative.Pastel2,
    "Set3":px.colors.qualitative.Set3, "Antique":px.colors.qualitative.Antique,"Bold":px.colors.qualitative.Bold,
    "Pastel":px.colors.qualitative.Pastel, "Prism":px.colors.qualitative.Prism, "Safe":px.colors.qualitative.Safe,
    "Vivid":px.colors.qualitative.Vivid}

    st.session_state['available_colorsequences'] = available_colorsequences

    available_colorscales = px.colors.named_colorscales()

    available_taxonomic_levels_list= ['Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Hash']
    st.session_state['available_taxonomic_levels_list'] = available_taxonomic_levels_list

    return [directories_to_create, available_templates_list, available_clustering_units, plotly_colors, available_colorsequences, available_colorscales, available_taxonomic_levels_list]

directories_to_create, available_templates_list, available_clustering_units, plotly_colors, available_colorsequences, available_colorscales, available_taxonomic_levels_list = TTT_variables()

########################################################################################################################
# Collect path to default files
path_to_ttt = Path(__file__).resolve().parent
user_preferences_xlsx = path_to_ttt.joinpath('user_preferences.xlsx')

########################################################################################################################
# Settings
# The settings are loaded only ONCE per session (from user_preferences.xlsx) and then kept in the session state.
# They can be changed on the "Settings" page.

default_settings = {
    'TTT_input_path_to_projects': '',
    'TTT_tableformat': '.xlsx',
    'TTT_height': 800,
    'TTT_width': 800,
    'TTT_showlegend': True,
    'TTT_template': 'TaxonTableTools',
    'TTT_fontsize': 15,
    'TTT_hash': 'ESVs',
    'TTT_scattersize': 10,
    'TTT_linewidth': 2,
    'TTT_jitter': 0.3,
    'TTT_color1': 'navy',
    'TTT_color2': 'teal',
    'TTT_color3': 'orange',
    'TTT_colorsequence': 'Light24',
    'TTT_colorscale': 'viridis',
    'TTT_xgrid': True,
    'TTT_ygrid': True,
    'TTT_export_scripts': False
}

if 'TTT_settings_loaded' not in st.session_state:
    user_settings = {}
    if user_preferences_xlsx.exists():
        try:
            user_data_df = pd.read_excel(user_preferences_xlsx).fillna('')
            user_settings = dict(zip(user_data_df['Variable'], user_data_df['Value']))
        except Exception:
            st.warning('Could not read the user preferences - using default settings.')

    for key, default_value in default_settings.items():
        value = user_settings.get(key, default_value)
        # use the same type as the default value (e.g. Excel can store 1 as True)
        try:
            if isinstance(default_value, bool):
                value = str(value).lower() in ['true', '1']
            elif isinstance(default_value, int):
                value = int(value)
            elif isinstance(default_value, float):
                value = float(value)
            else:
                value = str(value)
        except Exception:
            value = default_value
        st.session_state[key] = value

    # check that the saved values are still valid options
    if st.session_state['TTT_template'] not in available_templates_list: st.session_state['TTT_template'] = default_settings['TTT_template']
    if st.session_state['TTT_hash'] not in available_clustering_units: st.session_state['TTT_hash'] = default_settings['TTT_hash']
    if st.session_state['TTT_color1'] not in plotly_colors: st.session_state['TTT_color1'] = default_settings['TTT_color1']
    if st.session_state['TTT_color2'] not in plotly_colors: st.session_state['TTT_color2'] = default_settings['TTT_color2']
    if st.session_state['TTT_color3'] not in plotly_colors: st.session_state['TTT_color3'] = default_settings['TTT_color3']
    if st.session_state['TTT_colorsequence'] not in available_colorsequences: st.session_state['TTT_colorsequence'] = default_settings['TTT_colorsequence']
    if st.session_state['TTT_colorscale'] not in available_colorscales: st.session_state['TTT_colorscale'] = default_settings['TTT_colorscale']
    if st.session_state['TTT_tableformat'] not in ['.xlsx', '.h5']: st.session_state['TTT_tableformat'] = '.xlsx'

    st.session_state['TTT_settings_loaded'] = True

TTT_hash = st.session_state['TTT_hash']

TTT_config = {
    "displaylogo": False,  # remove plotly logo
    "toImageButtonOptions": {
        "format": "svg",  # png, svg, jpeg, webp
        "filename": "TTT_plot",
        "height": st.session_state['TTT_height'],
        "width": st.session_state['TTT_width']
    },
    "modeBarButtonsToRemove": [
        "lasso2d",
        "select2d"
    ]}
st.session_state['TTT_config'] = TTT_config

########################################################################################################################
# Load Taxon Table

@st.cache_data(show_spinner='Loading Taxon Table...', max_entries=5)
def read_taxon_table(table_path, modification_time):
    # cached: loading the same (unchanged) table again is instant
    # modification_time makes sure that a changed file is loaded again
    if str(table_path).endswith('.xlsx'):
        sheets = pd.read_excel(table_path, sheet_name=['Taxon Table', 'Metadata Table']) # read both sheets at once
        df_taxon_table = sheets['Taxon Table'].fillna('')
        df_metadata_table = sheets['Metadata Table'].fillna('')
    else:
        df_taxon_table = pd.read_hdf(table_path, key='Taxon Table').fillna('')
        df_metadata_table = pd.read_hdf(table_path, key='Metadata Table').fillna('')
    return df_taxon_table, df_metadata_table

def load_taxon_table(active_taxontable_file):
    active_taxontable_file = Path(active_taxontable_file)
    st.session_state['TTT_load_messages'] = []

    # remove the previous table and all results that belong to it
    for key in ['df_taxon_table', 'table_display_name', 'df_metadata_table', 'df_samples', 'df_traits_table', 'df_hashes',
                'df_taxon_table_editor', 'df_metadata_table_editor', 'pcoa_df', 'pcoa_distance_matrix_df',
                'pcoa_explained_variance_df', 'pcoa_explained_variance_dict', 'nmds_df', 'nmds_stress']:
        st.session_state.pop(key, None)

    try:
        df_taxon_table, df_metadata_table = read_taxon_table(str(active_taxontable_file), active_taxontable_file.stat().st_mtime)
    except Exception as e:
        st.session_state['TTT_load_messages'].append(('error', f'Could not read the table: {e}'))
        return

    # Check the required columns
    missing_cols = [i for i in ['Hash', 'Species', 'Similarity', 'Seq'] if i not in df_taxon_table.columns]
    if missing_cols != [] or 'Samples' not in df_metadata_table.columns:
        st.session_state['TTT_load_messages'].append(('error', f'⚠️ Missing columns: {", ".join(missing_cols + ([] if "Samples" in df_metadata_table.columns else ["Samples (Metadata Table)"]))}'))
        return

    # Taxon Table cols
    hash_loc = df_taxon_table.columns.tolist().index('Hash')
    species_loc = df_taxon_table.columns.tolist().index('Species')
    taxa_cols = df_taxon_table.columns.tolist()[hash_loc+1:species_loc+1]
    taxon_string = (df_taxon_table[taxa_cols].astype(str).agg(";".join, axis=1))
    similarity_loc = df_taxon_table.columns.get_loc("Similarity") + 1
    if 'Taxon' not in df_taxon_table.columns.tolist():
        df_taxon_table.insert(similarity_loc, "Taxon", taxon_string)

    # Samples -> df_samples
    seq_loc = df_taxon_table.columns.tolist().index('Seq')
    taxontable_samples = df_taxon_table.columns.tolist()[seq_loc+1:]
    metadata_samples = df_metadata_table['Samples'].values.tolist()

    check_samples = [isinstance(i, (int, float)) for i in metadata_samples + taxontable_samples]
    if True in check_samples:
        st.session_state['TTT_load_messages'].append(('error', '⚠️ Your sample names cannot be float or int values! Please change your sample names to strings (non-numeric) ⚠️'))
        return

    # The Metadata Table defines the sample order - but only samples that are present in the Taxon Table can be used
    missing_in_table = [i for i in metadata_samples if i not in taxontable_samples]
    missing_in_metadata = [i for i in taxontable_samples if i not in metadata_samples]
    if missing_in_table != []:
        st.session_state['TTT_load_messages'].append(('warning', f'{len(missing_in_table)} sample(s) of the Metadata Table are missing in the Taxon Table and are ignored: {", ".join(missing_in_table[:5])}'))
        df_metadata_table = df_metadata_table[df_metadata_table['Samples'].isin(taxontable_samples)].reset_index(drop=True)
    if missing_in_metadata != []:
        st.session_state['TTT_load_messages'].append(('warning', f'{len(missing_in_metadata)} sample(s) of the Taxon Table are missing in the Metadata Table and are ignored: {", ".join(missing_in_metadata[:5])}'))
    df_samples = df_metadata_table['Samples'].values.tolist()

    # Reads must be numbers
    numeric_reads = df_taxon_table[df_samples].apply(pd.to_numeric, errors='coerce')
    if not numeric_reads.notna().all().all():
        st.session_state['TTT_load_messages'].append(('error', '⚠️ Your read table seems to include non-numeric values! Please check your Taxon Table! ⚠️'))
        return

    # Update session state
    st.session_state['table_display_name'] = active_taxontable_file
    st.session_state['taxa_cols'] = taxa_cols
    st.session_state['df_taxon_table'] = df_taxon_table
    st.session_state['df_metadata_table'] = df_metadata_table
    st.session_state['df_samples'] = df_samples
    # Traits -> df_traits_table
    st.session_state['df_traits_table'] = df_taxon_table.columns.tolist()[species_loc+1:seq_loc]
    # Hashes -> df_hashes
    st.session_state['df_hashes'] = df_taxon_table['Hash']
    # Taxon columns
    st.session_state['df_taxon_cols'] = ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']

def table_loaded():
    # Pages that need a Taxon Table show this hint
    if 'df_taxon_table' in st.session_state and 'table_display_name' in st.session_state:
        return True
    st.warning('Please load a Taxon Table first: select a table in the sidebar and click "📥 Load Table".')
    return False

########################################################################################################################
# Sidebar: Project & Table selection

with st.sidebar:
    st.markdown(f"### TaxonTableTools v{TTT_version}" if TTT_version else "### TaxonTableTools2")
    check_package_update(["taxontabletools2"])

    #####################################
    # Working directory
    TTT_input_path_to_projects = Path(st.session_state['TTT_input_path_to_projects'])
    path_to_projects = TTT_input_path_to_projects / 'TTT_projects'
    valid_path = st.session_state['TTT_input_path_to_projects'] != '' and TTT_input_path_to_projects.exists()

    with st.expander('📂 Working directory', expanded=not path_to_projects.exists()):
        new_path = st.text_input('Path to your TTT projects folder:', value=st.session_state['TTT_input_path_to_projects'], key='w_TTT_input_path_to_projects')
        if new_path != st.session_state['TTT_input_path_to_projects']:
            st.session_state['TTT_input_path_to_projects'] = new_path
            st.rerun()
        st.caption('Save this path on the ⚙️ Settings page to use it next time.')

    if not valid_path:
        st.error(f'Please enter the PATH to a valid folder!')

    elif not path_to_projects.exists():
        st.warning(f'Could not find a "TTT_projects" folder here: "{path_to_projects}"')
        if st.button('Create "TTT_projects" folder', width='stretch'):
            os.makedirs(path_to_projects / 'Default_project' / 'Import', exist_ok=True)
            os.makedirs(path_to_projects / 'Default_project' / 'TaXon_tables', exist_ok=True)
            st.success(f'Created "TTT_projects" folder at: "{path_to_projects}"')
            st.rerun()

    else:
        #####################################
        st.write(""" #### 🗂️ Project """)

        # Collect all projects
        projects_dict = {Path(i).name: Path(i) for i in sorted(glob.glob(str(path_to_projects / '*'))) if Path(i).is_dir()}

        # Select project folder (a newly created project is selected automatically)
        if 'TTT_new_project' in st.session_state:
            st.session_state['active_project'] = st.session_state.pop('TTT_new_project')
        st.selectbox(label='Active project:', options=list(projects_dict.keys()), key='active_project')

        if st.session_state['active_project'] is not None:
            active_project_path = path_to_projects / st.session_state['active_project']
            st.session_state['active_project_path'] = active_project_path

        # Create a new project
        with st.expander('➕ Create new project'):
            new_project_name = st.text_input(label='Name of the new project:', key='new_project_name')
            if st.button('⚙️ Create project', width='stretch'):
                if new_project_name != '':
                    os.makedirs(path_to_projects / new_project_name / 'Import', exist_ok=True)
                    os.makedirs(path_to_projects / new_project_name / 'TaXon_tables', exist_ok=True)
                    st.session_state['TTT_new_project'] = new_project_name
                    st.rerun()
                else:
                    st.error('Please enter a valid project name!')

        if 'active_project_path' in st.session_state:
            active_project_path = st.session_state['active_project_path']

            col1, col2 = st.columns(2)
            with col1:
                if st.button('📂 Open folder', width='stretch', help='Open the project folder'):
                    open_folder(active_project_path)
            with col2:
                # all folders and files are collected again on every rerun -> this button makes new/copied files visible
                if st.button('🔄 Refresh', width='stretch', help='Refresh files and folders (e.g. after copying new files into the project)'):
                    st.rerun()

            #####################################
            st.write(""" #### 📄 Taxon Table """)

            # Collect available Files (.xlsx and .h5, skip temp files starting with ~ or ending with .tmp)
            taxon_tables_path = active_project_path / 'TaXon_tables'
            available_taxontables_dict = {f.name: f for f in taxon_tables_path.glob("*") if f.suffix in (".xlsx", ".h5") and not f.name.startswith("~") and not f.name.endswith(".tmp")}

            if available_taxontables_dict == {}:
                st.info('No Taxon Tables found. Please create a Taxon Table first ("🧬 Create Taxon Table").')

            else:
                st.selectbox(label='Select a Taxon Table:', options=sorted(available_taxontables_dict.keys()), key='selected_table_xlsx')
                active_taxontable_file = available_taxontables_dict[st.session_state['selected_table_xlsx']]
                st.session_state['taxon_table_xlsx'] = active_taxontable_file

                if st.button('📥 Load Table', type='primary', width='stretch'):
                    load_taxon_table(active_taxontable_file)

                # Messages from loading
                for message_type, message in st.session_state.get('TTT_load_messages', []):
                    if message_type == 'error':
                        st.error(message)
                    else:
                        st.warning(message)

            if 'df_taxon_table' in st.session_state and 'table_display_name' in st.session_state:
                st.success(f'**Active table:** {st.session_state["table_display_name"].name}')
                st.caption(f'{len(st.session_state["df_samples"])} samples · {len(st.session_state["df_taxon_table"]):,} {TTT_hash}')
                if st.button('📄 Open active table', width='stretch'):
                    open_file(st.session_state["table_display_name"])
            else:
                st.warning(f'No active table.')

########################################################################################################################
# Metadata Comparison: compare up to three Metadata Table columns (2 columns: box/violin/scatter/bar, 3 columns: 3D scatter)

def metadata_values(df, column):
    # numbers if the whole column is numeric, otherwise text (categories)
    numeric = pd.to_numeric(df[column], errors='coerce')
    if numeric.notna().all():
        return numeric
    return df[column].astype(str)

def metadata_comparison():
    fontsize = st.session_state['TTT_fontsize']
    template = st.session_state['TTT_template']
    colorsequence = st.session_state['TTT_colorsequence']
    scattersize = st.session_state['TTT_scattersize']
    name = st.session_state['table_display_name'].stem
    df_metadata_table = st.session_state['df_metadata_table'].copy()
    x_col = st.session_state['metacomp_x']
    y_col = st.session_state['metacomp_y']
    z_col = st.session_state['metacomp_z']
    display_mode = st.session_state['metacomp_mode']

    # Samples with values in all selected columns
    columns = [i for i in [x_col, y_col, z_col] if i != 'None']
    df = df_metadata_table[list(dict.fromkeys(['Samples'] + columns))].copy()
    keep = df['Samples'].values.tolist()
    for column in columns: # samples without a value are excluded
        keep = samples_with_metadata(column, keep)
    df = df[df['Samples'].isin(keep)]
    if len(df) < 3:
        st.warning('Less than 3 samples have values in all selected columns!')
        return

    # Spearman correlation for each pair of numeric columns
    correlations = []
    for a, b in [(x_col, y_col), (x_col, z_col), (y_col, z_col)]:
        if 'None' in [a, b]:
            continue
        values_a, values_b = metadata_values(df, a), metadata_values(df, b)
        if pd.api.types.is_numeric_dtype(values_a) and pd.api.types.is_numeric_dtype(values_b):
            rho, p = stats.spearmanr(values_a, values_b)
            if not np.isnan(rho):
                rho, p = convert_r_p(rho, p)
                correlations.append([a, b, rho, p])

    fig = go.Figure()
    color = get_colors_from_sequence(colorsequence, 1)[0]
    hover = df['Samples'].values.tolist()
    if z_col != 'None':
        # 3D scatter
        fig.add_trace(go.Scatter3d(x=metadata_values(df, x_col), y=metadata_values(df, y_col), z=metadata_values(df, z_col), mode='markers',
                                   text=hover, marker=dict(size=scattersize * 0.5, color=color, line=dict(color='black', width=1))))
        fig.update_layout(scene=dict(xaxis_title=x_col, yaxis_title=y_col, zaxis_title=z_col), height=max(700, st.session_state['TTT_height']),
                          margin=dict(l=0, r=0, b=0))
        y_axis = 'keep'
    else:
        x_values = metadata_values(df, x_col)
        y_values = metadata_values(df, y_col)
        if display_mode in ['Box', 'Violin', 'Bar']:
            # groups, sorted (numbers numerically, e.g. years)
            group_order = [str(i) for i in sorted(x_values.unique())]
            x_values = x_values.astype(str)
            fig.update_xaxes(categoryorder='array', categoryarray=group_order)
        if display_mode == 'Box':
            fig.add_trace(go.Box(x=x_values, y=y_values, boxpoints='all', text=hover, marker_color=color))
        elif display_mode == 'Violin':
            fig.add_trace(go.Violin(x=x_values, y=y_values, points='all', box_visible=True, text=hover, marker_color=color))
        elif display_mode == 'Bar':
            # mean (± standard deviation) per group
            groups = pd.DataFrame({'x': x_values.values, 'y': pd.to_numeric(y_values, errors='coerce').values}).groupby('x', sort=False)['y']
            fig.add_trace(go.Bar(x=groups.mean().index, y=groups.mean().values, error_y=dict(type='data', array=groups.std().fillna(0).values), marker_color=color))
        else:
            fig.add_trace(go.Scatter(x=x_values, y=y_values, mode='markers', text=hover,
                                     marker=dict(size=scattersize, color=color, line=dict(color='black', width=1))))
        fig.update_xaxes(title_text=x_col, dtick='linear' if display_mode != 'Scatter' else None)
        fig.update_yaxes(title_text=y_col)
        y_axis = 'zero'

    title = f'{y_col} vs. {x_col}' if z_col == 'None' else f'{x_col} vs. {y_col} vs. {z_col}'
    fig.update_layout(template=template, font_size=fontsize, showlegend=False, title=title)
    TTT_plotly_style(fig, y_axis=y_axis)
    st.plotly_chart(fig, config=st.session_state['TTT_config'])

    # Correlations
    if correlations != []:
        st.write('Spearman correlation:')
        st.dataframe(pd.DataFrame(correlations, columns=['Column 1', 'Column 2', 'rho', 'p']).astype(str), hide_index=True)

    # Export
    suffix = f'{name}_metadata_' + '_'.join([re.sub(r'[^A-Za-z0-9]+', '-', i) for i in columns])[:120]
    export_plot('Metadata_comparison', suffix, fig, 'plotly')
    export_script_values = {'x_column': x_col, 'y_column': y_col, 'z_column': z_col, 'display_mode': display_mode}
    export_analysis_script('Metadata_comparison', suffix, 'metadata_comparison', export_script_values)

########################################################################################################################
# Table Comparison: compare the active table with 1-2 other Taxon Tables (basic information + Venn diagram)

def table_summary(df_taxon_table, taxa_levels):
    # basic information of one Taxon Table (only ESVs with reads)
    seq_loc = df_taxon_table.columns.tolist().index('Seq')
    samples = df_taxon_table.columns.tolist()[seq_loc+1:]
    reads = df_taxon_table[samples].apply(pd.to_numeric, errors='coerce').fillna(0).sum(axis=1)
    df = df_taxon_table[reads > 0]
    summary = {'Samples': len(samples), st.session_state['TTT_hash']: len(df), 'Reads': int(reads.sum())}
    for level in taxa_levels:
        if level in df.columns:
            summary[level] = len([i for i in df[level].unique() if i != ''])
    return summary, df, samples

def table_comparison():
    taxon_level = st.session_state['tablecomp_level']
    venn_weighted = st.session_state['tablecomp_weighted']
    tables_folder = st.session_state['active_project_path'] / 'TaXon_tables'
    other_tables = st.session_state['tablecomp_tables']
    taxa_levels = [i for i in st.session_state['taxa_cols'] if i != 'Hash']

    if len(other_tables) not in [1, 2]:
        st.warning('Please select 1 or 2 tables to compare with the active table.')
        return

    # Collect the information of all tables
    names = [st.session_state['table_display_name'].stem] + [Path(i).stem for i in other_tables]
    tables = {names[0]: st.session_state['df_taxon_table']}
    for file in other_tables:
        path = tables_folder / file
        tables[Path(file).stem], metadata = read_taxon_table(str(path), path.stat().st_mtime)

    summaries, taxa, samples = {}, {}, {}
    for name, df_taxon_table in tables.items():
        summaries[name], df, samples[name] = table_summary(df_taxon_table, taxa_levels)
        taxa[name] = set([i for i in df[taxon_level].unique() if i != '']) if taxon_level in df.columns else set()
    summary_df = pd.DataFrame(summaries)
    summary_df.loc['Samples shared with the active table'] = [len(set(samples[n]) & set(samples[names[0]])) for n in names]
    level_name = st.session_state['TTT_hash'][:-1] if taxon_level == 'Hash' else taxon_level
    plural = st.session_state['TTT_hash'] if taxon_level == 'Hash' else st.session_state['tax_level_plurals'].get(taxon_level, taxon_level)
    summary_df.loc[f'{plural} shared with the active table'] = [len(taxa[n] & taxa[names[0]]) for n in names]

    st.write('Table 1: Basic information')
    st.dataframe(summary_df.astype(str), width='stretch')

    # Venn diagram (labels: A, B, C - the full names are shown below)
    labels = ['A', 'B', 'C'][:len(names)]
    fig = plt.figure()
    colors = (st.session_state['TTT_color1'], st.session_state['TTT_color2'], st.session_state['TTT_color3'])
    sets = [taxa[n] for n in names]
    if len(names) == 2:
        venn_function = venn2 if venn_weighted == 'Weighted' else venn2_unweighted
        v = venn_function(subsets=sets, set_labels=labels, set_colors=colors[:2], alpha=0.6)
    else:
        venn_function = venn3 if venn_weighted == 'Weighted' else venn3_unweighted
        v = venn_function(subsets=sets, set_labels=labels, set_colors=colors, alpha=0.6)
    for text in list(v.subset_labels) + list(v.set_labels):
        if text:
            text.set_fontsize(st.session_state['TTT_fontsize'])
    plt.title(f'{level_name} Overlap', fontsize=st.session_state['TTT_fontsize'], fontweight='bold')
    st.pyplot(fig)
    st.write('  \n'.join([f'**{l}:** {n}' for l, n in zip(labels, names)]))

    # Export: plot, basic information and the list of taxa (which table contains which taxon)
    suffix = f'{names[0]}_vs_' + '_vs_'.join(names[1:])
    export_plot('Table_comparison', f'{suffix}_{level_name}'[:150], fig, 'matplot')
    plt.close(fig)
    all_taxa = sorted(set().union(*sets), key=str)
    taxa_df = pd.DataFrame({level_name: all_taxa})
    for n in names:
        taxa_df[n] = ['Yes' if i in taxa[n] else 'No' for i in all_taxa]
    output_file = analysis_folder('Table_comparison') / f'{suffix}_{level_name}'[:150]
    with pd.ExcelWriter(output_file.with_suffix('.xlsx'), engine='xlsxwriter') as writer:
        summary_df.to_excel(writer, sheet_name='Basic information')
        taxa_df.to_excel(writer, sheet_name=f'{level_name}'[:31], index=False)
    st.success(f'Saved the comparison as "Table_comparison/{output_file.name}.xlsx".')
    export_script_values = {'other_table_files': [str((tables_folder / i).resolve()) for i in other_tables], 'taxon_level': taxon_level}
    export_analysis_script('Table_comparison', f'{suffix}_{level_name}'[:150], 'table_comparison', export_script_values)

########################################################################################################################
# general useful variables (for all pages)
if 'df_taxon_table' in st.session_state and 'table_display_name' in st.session_state:
    available_metadata = st.session_state['df_metadata_table'].columns.tolist()[1:]
    st.session_state['taxa_cols2'] = st.session_state['taxa_cols'] + ['Hash']
else:
    available_metadata = []

########################################################################################################################
# PAGES
########################################################################################################################

########################################################################################################################
# Home
def page_home():
    st.title('🐙 TaxonTableTools2')
    st.markdown('Explore, process and visualise your DNA metabarcoding data. Use the **pages in the sidebar** to navigate between the tools.')

    if 'df_taxon_table' in st.session_state and 'table_display_name' in st.session_state:
        df_taxon_table = st.session_state['df_taxon_table']
        df_samples = st.session_state['df_samples']
        st.write(f"### Active table: {st.session_state['table_display_name'].name}")
        col1, col2, col3, col4 = st.columns(4)
        col1.metric('Samples', f'{len(df_samples):,}')
        col2.metric(TTT_hash, f'{len(df_taxon_table):,}')
        col3.metric('Species', f"{df_taxon_table.loc[df_taxon_table['Species'] != '', 'Species'].nunique():,}")
        col4.metric('Reads', f'{int(df_taxon_table[df_samples].sum().sum()):,}')
    else:
        st.info('👈 Start by selecting your working directory and project in the sidebar, then load a Taxon Table.')

    st.divider()
    st.markdown("## 📖 TTTutorial")
    TTTutorial()

########################################################################################################################
# Create Taxon Table
def page_create_taxon_table():
    st.title('🧬 Create Taxon Table')
    st.markdown(
        "Generate a **Taxon Table** by combining the read and taxonomy tables from the `Import` folder of your project. "
        "The new table is saved in the `TaXon_tables` folder and can then be loaded in the sidebar."
    )

    if 'active_project_path' not in st.session_state or not st.session_state['active_project_path'].exists():
        st.warning('Please select a working directory and a project in the sidebar first.')
        return

    # Collect import files
    import_folder = st.session_state['active_project_path'] / 'Import'
    os.makedirs(import_folder, exist_ok=True)
    import_folder_files = sorted([p for p in import_folder.glob('*') if p.suffix in ('.xlsx', '.snappy') and not p.name.startswith(('~$', '.'))])
    import_folder_files = {i.name:i for i in import_folder_files}
    st.session_state['import_folder_files'] = import_folder_files

    if import_folder_files == {}:
        st.info(f'No files found. Please copy your Read Table and Taxonomy Table (.xlsx or .parquet.snappy) into: "{import_folder}"')
        if st.button('📂 Open Import folder'):
            open_folder(import_folder)
        return

    a1, a2 = st.columns(2)
    with a1:
        st.write('#### 1) Read Table')
        selected_read_table = st.selectbox(label='Select Read Table:', options=import_folder_files.keys(), key='selected_read_table')
        st.selectbox(label='Choose Import Format:', options=['APSCALE'], key='read_table_import_format')
    with a2:
        st.write('#### 2) Taxonomy Table')
        selected_taxonomy_table = st.selectbox(label='Select Taxonomy Table:', options=import_folder_files.keys(), key='selected_taxonomy_table')
        st.selectbox(label='Choose Import Format:', options=['APSCALE', 'BOLDigger'], key='taxonomy_table_import_format')

    st.write('#### 3) Output')
    a1, a2 = st.columns(2)
    with a1:
        taxon_table_creation_name = st.text_input(label='Enter Name of Taxon Table:', value=st.session_state['active_project_path'].stem, key='taxon_table_creation_name')
    with a2:
        st.selectbox(label='Select Export Format:', options=['.xlsx', '.h5'], key='taxon_table_export_format', help=format_help_text)

    if selected_read_table and selected_taxonomy_table:
        if st.button('🧬 Create Taxon Table', type='primary', width='stretch'):
            if taxon_table_creation_name != '':
                create_taxon_table()
            else:
                st.warning('Please enter a name first!')

########################################################################################################################
# Settings
def page_settings():
    st.title('⚙️ Settings')
    st.markdown('These settings are used for all plots and exported tables. Click **"💾 Save Settings"** to keep them for the next session.')

    # Settings on the left, example plot on the right (updates directly when a setting is changed)
    left, right = st.columns([3, 2], gap='large')

    with left:
        st.write(""" ### Taxon Tables """)
        col1, col2 = st.columns(2)
        with col1:
            st.session_state['TTT_tableformat'] = st.selectbox(label="Export format of new Taxon Tables:", options=[".xlsx", ".h5"], index=[".xlsx", ".h5"].index(st.session_state['TTT_tableformat']), key="w_TTT_tableformat", help=format_help_text)
        with col2:
            st.session_state['TTT_hash'] = st.selectbox('Clustering unit (hash description):', available_clustering_units, index=available_clustering_units.index(st.session_state['TTT_hash']), key='w_TTT_hash')

        st.write(""" ### Plot Layout """)
        col1, col2, col3 = st.columns(3)
        with col1:
            st.session_state['TTT_height'] = st.number_input('Height', 400, 4000, int(st.session_state['TTT_height']), key='w_TTT_height')
            st.session_state['TTT_width'] = st.number_input('Width', 400, 4000, int(st.session_state['TTT_width']), key='w_TTT_width')
            st.session_state['TTT_template'] = st.selectbox('Layout', available_templates_list, index=available_templates_list.index(st.session_state['TTT_template']), key='w_TTT_template')
        with col2:
            st.session_state['TTT_fontsize'] = st.slider('Font size', 6, 30, int(st.session_state['TTT_fontsize']), key='w_TTT_fontsize')
            st.session_state['TTT_showlegend'] = st.selectbox('Show legend', [True, False], index=[True, False].index(st.session_state['TTT_showlegend']), key='w_TTT_showlegend')
            st.session_state['TTT_jitter'] = st.number_input('Jitter', 0.0, 1.0, float(st.session_state['TTT_jitter']), key='w_TTT_jitter')
        with col3:
            st.session_state['TTT_scattersize'] = st.number_input('Scatter size', 0, 40, int(st.session_state['TTT_scattersize']), key='w_TTT_scattersize')
            st.session_state['TTT_linewidth'] = st.number_input('Line width', 0, 40, int(st.session_state['TTT_linewidth']), key='w_TTT_linewidth')

        st.write(""" ### Grid """)
        col1, col2, col3 = st.columns(3)
        with col1:
            st.session_state['TTT_xgrid'] = st.checkbox('Show x-axis grid', value=st.session_state['TTT_xgrid'], key='w_TTT_xgrid')
        with col2:
            st.session_state['TTT_ygrid'] = st.checkbox('Show y-axis grid', value=st.session_state['TTT_ygrid'], key='w_TTT_ygrid')

        st.write(""" ### Python Scripts """)
        st.session_state['TTT_export_scripts'] = st.checkbox('Export Python scripts', value=st.session_state['TTT_export_scripts'], key='w_TTT_export_scripts',
                                                             help='Saves a commented, stand-alone Python script next to the results of an analysis. '
                                                                  'It repeats the analysis with the same settings and shows what TTT does in the background. '
                                                                  'Available for all analyses and tools. Scripts of tools that create a new Taxon Table are saved in the folder "Table_processing".')

        st.write(""" ### Colors """)
        col1, col2, col3 = st.columns(3)
        with col1:
            st.session_state['TTT_color1'] = st.selectbox('Color #1', plotly_colors, index=plotly_colors.index(st.session_state['TTT_color1']), key='w_TTT_color1')
            st.session_state['TTT_colorsequence'] = st.selectbox('Color sequence', list(available_colorsequences.keys()), index=list(available_colorsequences.keys()).index(st.session_state['TTT_colorsequence']), key='w_TTT_colorsequence')
        with col2:
            st.session_state['TTT_color2'] = st.selectbox('Color #2', plotly_colors, index=plotly_colors.index(st.session_state['TTT_color2']), key='w_TTT_color2')
            st.session_state['TTT_colorscale'] = st.selectbox('Color scale', available_colorscales, index=available_colorscales.index(st.session_state['TTT_colorscale']), key='w_TTT_colorscale')
        with col3:
            st.session_state['TTT_color3'] = st.selectbox('Color #3', plotly_colors, index=plotly_colors.index(st.session_state['TTT_color3']), key='w_TTT_color3')

        # Small preview of the selected colors
        preview_colors = [st.session_state['TTT_color1'], st.session_state['TTT_color2'], st.session_state['TTT_color3']]
        preview_colors += get_colors_from_sequence(st.session_state['TTT_colorsequence'], 8)
        preview_colors += get_colors_from_scale(st.session_state['TTT_colorscale'], 8)
        preview_html = ''.join([f'<span style="display:inline-block;width:28px;height:28px;margin-right:4px;border-radius:4px;background:{c}"></span>' for c in preview_colors])
        st.markdown(f'Preview (colors #1-3 | color sequence | color scale):<br>{preview_html}', unsafe_allow_html=True)

    with right:
        # Example plot with the selected settings
        st.write(""" ### Example Plot """)
        example_taxa = ['<i>Salmo trutta</i>', '<i>Cottus gobio</i>', '<i>Barbatula barbatula</i>', '<i>Esox lucius</i>']
        example_colors = get_colors_from_sequence(st.session_state['TTT_colorsequence'], 2)
        fig = go.Figure()
        fig.add_trace(go.Bar(x=example_taxa, y=[42, 27, 18, 9], name='Site A', marker_color=example_colors[0]))
        fig.add_trace(go.Bar(x=example_taxa, y=[35, 31, 12, 15], name='Site B', marker_color=example_colors[1]))
        fig.add_trace(go.Scatter(x=example_taxa, y=[38.5, 29, 15, 12], name='Mean', mode='lines+markers',
                                 line=dict(color=st.session_state['TTT_color1'], width=st.session_state['TTT_linewidth']),
                                 marker=dict(size=st.session_state['TTT_scattersize'], color=st.session_state['TTT_color2'])))
        fig.update_yaxes(title='Reads (%)', title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))
        fig.update_xaxes(title_font=dict(size=st.session_state['TTT_fontsize']), tickfont=dict(size=st.session_state['TTT_fontsize']))
        fig.update_layout(template=st.session_state['TTT_template'], font_size=st.session_state['TTT_fontsize'], showlegend=st.session_state['TTT_showlegend'],
                          title='Example plot', height=450)
        TTT_plotly_style(fig)
        st.plotly_chart(fig, config=st.session_state['TTT_config'])
        st.caption('Height and width are only used for the exported plots (pdf/html).')

    st.divider()
    settings_keys = list(default_settings.keys())
    settings_df = pd.DataFrame({
        "Variable": settings_keys,
        "Value": [str(st.session_state[key]) for key in settings_keys]
    })

    if st.button("💾 Save Settings", type='primary', width='stretch'):
        settings_df.to_excel(user_preferences_xlsx, index=False)
        st.success('Settings were saved!')

########################################################################################################################
# Taxon Table Editor
def page_table_editor():
    st.title('📄 Taxon Table Editor')
    st.markdown("Manually adjust your Taxon Table and Metadata Table (e.g. add metadata such as GPS coordinates or sampling dates).")
    if not table_loaded():
        return

    if 'df_taxon_table_editor' not in st.session_state: st.session_state['df_taxon_table_editor'] = st.session_state['df_taxon_table'].copy()
    if 'df_metadata_table_editor' not in st.session_state: st.session_state['df_metadata_table_editor'] = st.session_state['df_metadata_table'].copy()

    col1, col2, col3 = st.columns(3)
    with col1:
        editor_table = st.selectbox("Select Table For Editing:", ["Metadata Table", "Taxon Table"], key="editor_table")
    with col2:
        editor_add_columns = st.text_input("Add New Trait or Metadata Column:", value="New Metadata")
    with col3:
        st.write("")
        st.write("")
        if st.button(f'➕ Add Column: "{editor_add_columns}"', width='stretch'):
            if editor_table == "Taxon Table":
                if editor_add_columns not in st.session_state['df_taxon_table_editor'].columns:
                    cols = st.session_state['df_taxon_table_editor'].columns
                    seq_loc = cols.get_loc("Seq")
                    st.session_state['df_taxon_table_editor'].insert(loc=seq_loc, column=editor_add_columns, value="")
            else:
                if editor_add_columns not in st.session_state['df_metadata_table_editor'].columns:
                    st.session_state['df_metadata_table_editor'].insert(loc=1, column=editor_add_columns, value="")

    # ---------------------------
    # Show editor WITHOUT updating session_state yet
    # ---------------------------
    if editor_table == "Taxon Table":
        edited_df = st.data_editor(st.session_state['df_taxon_table_editor'], height=600, key="taxon_editor")
    else:
        edited_df = st.data_editor(st.session_state['df_metadata_table_editor'], height=600, key="meta_editor", hide_index=True)

    # ---------------------------
    # Apply edits only when user clicks 'Submit'
    # ---------------------------
    st.caption('Changes are only saved when you click "💾 Apply Changes To File". The active table file will be overwritten.')
    if st.button("💾 Apply Changes To File", type='primary', width='stretch'):
        edited_df = edited_df.fillna('')
        if editor_table == "Taxon Table":
            st.session_state['df_taxon_table'] = edited_df.copy()
            st.session_state['df_taxon_table_editor'] = edited_df.copy()
            export_taxon_table(st.session_state['table_display_name'], edited_df, st.session_state['df_metadata_table'], '', st.session_state['TTT_tableformat'])
            species_loc = edited_df.columns.tolist().index('Species')
            st.session_state['df_traits_table'] = edited_df.columns.tolist()[species_loc+1:edited_df.columns.tolist().index('Seq')]
            st.success("Taxon Table updated!")
        else:
            st.session_state['df_metadata_table'] = edited_df.copy()
            st.session_state['df_metadata_table_editor'] = edited_df.copy()
            st.session_state['df_samples'] = edited_df['Samples'].values.tolist()
            export_taxon_table(st.session_state['table_display_name'], st.session_state['df_taxon_table'], edited_df, '', st.session_state['TTT_tableformat'])
            st.success("Metadata Table updated!")

########################################################################################################################
# Basic Stats
def page_basic_stats():
    st.title('🖥️ Basic Stats')
    st.markdown(
        "An overview of key statistics of your dataset: sequencing depth, "
        f"{TTT_hash} richness, taxonomic resolution, and the most frequently detected species.")
    if not table_loaded():
        return

    col1, col2 = st.columns(2)
    with col1:
        basic_stats_reads()
    with col2:
        basic_stats_OTUs()
    col1, col2 = st.columns(2)
    with col1:
        tax_res_plot()
    with col2:
        top_n_taxa_plot()
    try:
        st.write('Table 1: Dataset statistics')
        collect_sample_stats()
    except Exception:
        st.warning('Unable to calculate dataset statistics!')

########################################################################################################################
# Table Processing
def page_table_processing():
    st.title('🛠️ Table Processing')
    st.markdown(
        "Process your Taxon Table before downstream analyses. "
        "**Each step creates a new Taxon Table** (with a suffix) in the `TaXon_tables` folder – the active table stays unchanged.")
    if not table_loaded():
        return

    tab1, tab2, tab3, tab4, tab5, tab6, tab7, tab8 = st.tabs(['Replicate Merging', 'Negative Controls', 'Read Filter', 'Normalisation',
                                                              'Taxonomic Filter', 'Sample Filter', 'Low Coverage Samples', 'Trait Filter'])

    with tab1:
        st.write('### Replicate Merging')
        st.caption('Merge PCR/extraction replicates (e.g. "Sample1_A" and "Sample1_B" → "Sample1"). The suffix is the text after the last "_".')
        col1, col2, col3, = st.columns(3)
        df_samples = st.session_state['df_samples']
        hash_label = st.session_state['TTT_hash']
        with col1:
            suffix_detection = st.selectbox(label='Replicate Suffixes', options=['Auto-detect', 'Custom'], key='suffix_detection')
            if suffix_detection == 'Auto-detect':
                suffixes = sorted({i.split('_')[-1] for i in df_samples})
            else:
                suffixes_input = st.text_input(label='Enter suffixes (comma separated):', value='A,B', key='suffixes_input')
                suffixes = [i.strip() for i in suffixes_input.split(',') if i.strip() != '']
            # --- Derive sample structure ---
            unique_samples = sorted({'_'.join(i.split('_')[:-1]) for i in df_samples})
            st.session_state['suffixes'] = suffixes
            st.session_state['unique_samples'] = unique_samples
            expected_samples = [f"{s}_{suf}" for suf in suffixes for s in unique_samples]
            missing_samples = [sample for sample in expected_samples if sample not in df_samples]
            n_suffixes = len(suffixes)
            cutoff_options = list(range(1, n_suffixes + 1))[::-1]
        with col2:
            cutoff_value = st.selectbox(label=f"{hash_label} must be present in at least:",options=cutoff_options, format_func=lambda x: f"{x} replicate(s)", key='cutoff_value')
            if cutoff_value == 1:
                st.info(f"All {hash_label} will be kept after replicate merging.")
            else:
                st.warning(f"Only {hash_label} present in {cutoff_value}/{n_suffixes} replicates will be kept after replicate merging.")
        with col3:
            missing_replicates_handling = st.selectbox(label=f"Handle samples which miss replicates:",options=['Keep', 'Remove'], key='missing_replicates_handling')
        # --- Overview ---
        st.markdown(
            f"- **Detected suffixes:** {', '.join(suffixes)}\n"
            f"- **Unique samples:** {len(unique_samples)}\n"
            f"- **Expected replicates:** {len(expected_samples)}\n"
            f"- **Present replicates:** {len(df_samples)}\n"
            f"- **Missing replicates:** {len(missing_samples)}")
        # --- Action Button ---
        if st.button("🔄 Merge Replicates", type='primary', width='stretch'):
            replicate_merging()

    with tab2:
        st.write('### Negative Control Subtraction')
        st.caption('Remove contamination: the reads found in the negative controls are subtracted from all field samples. The negative controls are removed afterwards.')
        col1, col2 = st.columns([4, 6])
        with col1:
            NC_identifier = st.text_input(label='Negative Control identifier string:', value='NC_', key='NC_identifier')
        with col2:
            NC_handling = st.selectbox(label='Negative Control handling behaviour:', options=['Subtract Sum', 'Subtract Max', 'Subtract Mean', f'Remove {st.session_state["TTT_hash"]}'], key='NC_handling')
        NC_default = [i for i in st.session_state['df_samples'] if NC_identifier in i]
        df_NC_samples = st.multiselect(label='Select Negative Controls:', options=st.session_state['df_samples'], default=NC_default)
        st.session_state['df_NC_samples'] = df_NC_samples
        st.info(f'Found {len(df_NC_samples)} Negative Controls in {len(st.session_state["df_samples"])} samples!')
        # --- Action Button ---
        if st.button("🔄 Subtract Negative Controls", type='primary', width='stretch'):
            NC_subtraction()

    with tab3:
        st.write('### Read-based Filter')
        st.caption('Remove low-abundance detections, either per sample (set reads below the threshold to zero) or for the whole dataset (remove complete rows).')
        col1, col2, col3 = st.columns(3)
        with col1:
            read_filter = st.selectbox(label=f'Filter {st.session_state["TTT_hash"]} based on:', options=['Absolute Reads', 'Relative Reads'], key='read_filter')
        with col2:
            read_filter_mode = st.selectbox(label='Read Filter Mode:', options=['Per Sample (column)', f'Per {st.session_state["TTT_hash"][:-1]} (row)'], key='read_filter_mode')
        with col3:
            if read_filter == 'Absolute Reads':
                read_filter_value = st.number_input(label='Absolute Read Threshold:', value=10, key='read_filter_value')
            if read_filter == 'Relative Reads':
                read_filter_value = st.number_input(label='Relative Read Threshold (%):', value=1.00, key='read_filter_value', max_value=100.00)
        # --- Action Button ---
        if st.button("🔄 Apply read-based filter", type='primary', width='stretch'):
            read_based_filter()

    with tab4:
        st.write('### Read-based Normalisation')
        st.caption('Randomly sub-sample all samples to the same number of reads (rarefying), to make samples comparable.')
        reads_per_sample = st.session_state['df_taxon_table'][st.session_state['df_samples']].sum()
        col1, col2, col3 = st.columns(3)
        with col1:
            normalisation_mode = st.selectbox(label='Choose Normalisation Mode:', options=['Custom Read Threshold', 'Auto-detect Minimum Threshold'], key='normalisation_mode')
        with col2:
            if normalisation_mode == 'Auto-detect Minimum Threshold':
                st.session_state['sub_sample_size'] = int(reads_per_sample.min())
            elif normalisation_mode == 'Custom Read Threshold':
                st.session_state['sub_sample_size'] = st.number_input(label='Sub-sample Read Threshold:', value=250000, min_value=1)
        with col3:
            mean_reads = round(reads_per_sample.mean(), 2)
            samples_within = (reads_per_sample >= st.session_state['sub_sample_size']).sum()
            st.info(f'Mean: {mean_reads:,} reads per sample.')
        st.info(f"Normalisation value: {st.session_state['sub_sample_size']:,} reads. {samples_within}/{len(st.session_state['df_samples'])} samples have enough reads (samples with fewer reads are kept unchanged).")
        # --- Action Button ---
        if st.button("🔄 Apply read-based normalisation", type='primary', width='stretch'):
            read_based_normalisation()

    with tab5:
        st.write('### Taxonomic Filter')
        st.caption('Keep or remove selected taxa (e.g. keep only Chordata). Optionally, remove hits below a similarity or above an e-value threshold.')
        col1, col2 = st.columns([2,6])
        with col1:
            taxon_select = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols'], key='taxon_select')
            taxon_filter_action = st.selectbox(label='Select an Action:', options=['Keep', 'Remove'], key='taxon_filter_action')
            # Similarity and e-value thresholds (empty = no threshold)
            st.number_input(label='Minimum Similarity (%):', min_value=0.0, max_value=100.0, value=None, step=1.0, placeholder='no threshold', key='taxon_filter_similarity')
            evalue_cols = [i for i in ['E-value', 'Evalue', 'evalue'] if i in st.session_state['df_taxon_table'].columns]
            st.session_state['taxon_filter_evalue_col'] = evalue_cols[0] if evalue_cols != [] else None
            st.number_input(label='Maximum E-value:', min_value=0.0, value=None, format='%.1e', placeholder='no threshold' if evalue_cols != [] else 'no e-value column', disabled=evalue_cols == [], key='taxon_filter_evalue',
                            help='e.g. 1e-20. Hits with a higher e-value are removed.')
            taxon_filter_suffix = st.text_input(label='Enter Table Suffix:', value=f'{taxon_select.lower()}')
            st.session_state['taxon_filter_suffix'] = taxon_filter_suffix
        with col2:
            available_taxa = sorted([i for i in st.session_state['df_taxon_table'][taxon_select].unique() if i != ''], key=str)
            # one selection per taxonomic level (otherwise the selection of the previous level is kept and the list is empty)
            selected_taxa = st.multiselect(label='Select Taxa:', options=available_taxa, default=available_taxa, key=f'selected_taxa_{taxon_select}')
            st.session_state['selected_taxa'] = selected_taxa
        st.info(f"Selected {len(selected_taxa)} of {len(available_taxa)} taxa. These will be **{'kept' if taxon_filter_action == 'Keep' else 'removed'}**.")
        if st.session_state['taxon_filter_similarity'] is not None:
            st.info(f"All {st.session_state['TTT_hash']} with a similarity below {st.session_state['taxon_filter_similarity']}% will be removed.")
        if st.session_state['taxon_filter_evalue'] is not None and st.session_state['taxon_filter_evalue_col'] is not None:
            st.info(f"All {st.session_state['TTT_hash']} with an e-value above {st.session_state['taxon_filter_evalue']:.1e} will be removed.")
        # --- Action Button ---
        if st.button("🔄 Apply taxonomy filter", type='primary', width='stretch'):
            taxonomic_filter()

    with tab6:
        st.write('### Sample Filter')
        st.caption('Keep or remove selected samples (e.g. remove all positive controls).')
        col1, col2 = st.columns([2,6])
        with col1:
            sample_selector_str = st.text_input(label='Enter STRING to Filter Samples:', value='', key='sample_selector_str')
            sample_filter_action = st.selectbox(label='Select an Action:', options=['Keep', 'Remove'], key='sample_filter_action')
            sample_filter_suffix = st.text_input(label='Enter Table Suffix:', value='sample_filter', key='sample_filter_suffix')
        with col2:
            available_samples = sorted(st.session_state['df_samples'])
            selected_samples = [i for i in available_samples if sample_selector_str in i]
            samples_to_filter = st.multiselect(label='Select Samples:', options=available_samples, default=selected_samples)
            st.session_state['samples_to_filter'] = samples_to_filter
        st.info(f"Selected {len(samples_to_filter)} of {len(available_samples)} samples. These will be **{'kept' if sample_filter_action == 'Keep' else 'removed'}**.")
        # --- Action Button ---
        if st.button("🔄 Apply sample filter", type='primary', width='stretch'):
            sample_filter()

    with tab7:
        st.write('### Remove Low Coverage Samples')
        st.caption('Remove samples with too few reads (e.g. failed samples).')
        col1, col2 = st.columns([2,6])
        with col1:
            lc_threshold = st.number_input(label='Minimum Sequencing Depth per Sample:', value=0, min_value=0, key='lc_threshold')
        with col2:
            st.write('')
            n_low = (st.session_state['df_taxon_table'][st.session_state['df_samples']].sum() <= lc_threshold).sum()
            st.info(f'Samples with <= {lc_threshold} reads will be discarded from the Taxon Table ({n_low} samples).')
        if st.button('🔄 Remove Low-coverage Samples', type='primary', width='stretch'):
            empty_sample_remove()

    with tab8:
        st.write('### Trait Filter')
        st.caption('Keep or remove rows based on a trait column (all columns between "Species" and "Seq", e.g. "Similarity").')
        available_traits = sorted(st.session_state['df_traits_table'])
        if available_traits == []:
            st.info('Your Taxon Table has no trait columns.')
        else:
            col1, col2 = st.columns([2,6])
            with col1:
                selected_trait = st.selectbox(label='Select Trait:', options=available_traits)
                st.session_state['selected_trait'] = selected_trait
                trait_filter_action = st.selectbox(label='Select an Action:', options=['Keep', 'Remove'], key='trait_filter_action')
                trait_filter_suffix = st.text_input(label='Enter Table Suffix:', value=selected_trait)
                st.session_state['trait_filter_suffix'] = trait_filter_suffix
            with col2:
                available_trait_values = sorted([str(i) for i in set(st.session_state['df_taxon_table'][selected_trait])])
                series = pd.Series(available_trait_values, dtype=str)
                numeric = pd.to_numeric(series, errors="coerce")
                if numeric.notna().all():
                    # All values are numeric
                    numeric_values = numeric.tolist()
                    selected_trait_values = st.number_input(label='Select Threshold:', value=max(numeric_values), max_value=max(numeric_values), min_value=min(numeric_values))
                    st.session_state['selected_trait_values'] = selected_trait_values
                    st.session_state['trait_type'] = 'numeric'
                    if trait_filter_action == 'Keep':
                        st.info(f"All {st.session_state['TTT_hash']} with '{selected_trait} >= {selected_trait_values}' will be kept!")
                    else:
                        st.info(f"All {st.session_state['TTT_hash']} with '{selected_trait} < {selected_trait_values}' will be kept!")
                else:
                    # Not all numeric → convert everything to string
                    available_trait_values = series.astype(str).tolist()
                    selected_trait_values = st.multiselect(label='Select Trait Values:', options=available_trait_values, default=available_trait_values)
                    st.session_state['selected_trait_values'] = selected_trait_values
                    st.session_state['trait_type'] = 'string'
                    st.info(f"Selected {len(selected_trait_values)} of {len(available_trait_values)} trait values.")
            # --- Action Button ---
            if st.button("🔄 Apply trait filter", type='primary', width='stretch'):
                trait_filter()

########################################################################################################################
# Table Conversion
def page_table_conversion():
    st.title('🔁 Table Conversion')
    st.markdown("Convert and enhance your Taxon Table: simplify, combine tables, sort or rename samples, export to FASTA, and check open reading frames. Traits are added on the page \"🏷️ Traits\".")
    if not table_loaded():
        return

    tab1, tab2, tab4, tab5, tab6, tab7, tab8 = st.tabs(['Simplify', 'Combine Tables', 'Sort Samples', 'Rename Samples', 'Export FASTA', 'ORF Check', 'NUMT Filter'])

    with tab1:
        st.write('### Simplify Taxon Table')
        st.info(
            f"{st.session_state['TTT_hash']} with identical taxonomic assignments "
            f"will be merged into a single entry. The representative "
            f"{st.session_state['TTT_hash']} will be selected based on the highest "
            f"read abundance."
        )
        if st.button("🔄 Simplify Taxon Table", type='primary', width='stretch'):
            simplify_table()

    with tab2:
        st.write('### Combine Taxon Tables')
        st.caption(f'Add a second Taxon Table (e.g. from another sequencing run). Shared {TTT_hash} are merged, sample names must be different.')
        col1, col2 = st.columns([4, 6])
        with col1:
            df2_taxon_table_file = st.file_uploader(label='Drag and drop the second Taxon Table (.xlsx) here:', key='df2_taxon_table_file')
        with col2:
            table_merge_suffix = st.text_input(label='Please Enter a Table Suffix:', value='combined', key='table_merge_suffix')
            if df2_taxon_table_file == None:
                st.write('')
                st.info('Please provide a Taxon Table to continue!')
        if st.button("🔄 Merge Selected Taxon Tables", type='primary', width='stretch'):
            merge_taxon_tables()

    with tab4:
        st.write('### Sort Samples')
        st.info('Sort your Metadata Table as desired (e.g. in the "📄 Taxon Table Editor" or in Excel). The samples of the Taxon Table will then be sorted accordingly!')
        if st.button("🔄 Sort Samples", type='primary', width='stretch'):
            sort_samples()

    with tab5:
        st.write('### Rename Samples')
        col1, col2 = st.columns([4, 6])
        with col1:
            sample_rename_metadata = st.selectbox(label='Select Metadata Category', options=available_metadata, key='sample_rename_metadata')
        with col2:
            st.write('')
            st.info(f'Samples will be renamed according to metadata category "{sample_rename_metadata}". Old samples names are stored in the Metadata Table.')
        if st.button("🔄 Rename Samples", type='primary', width='stretch'):
            sample_rename()

    with tab6:
        st.write('### Export Table To Fasta')
        st.info(f"{st.session_state['TTT_hash']} will be exported to .FASTA format (folder: FASTA).")
        if st.button("🔄 Export Table To Fasta", type='primary', width='stretch'):
            export_fasta()

    with tab7:
        st.write('### ORF Check')
        st.caption('Checks each sequence for open reading frames (ORFs): a reading frame (0, 1, 2) without any stop codon. '
                   'Useful for protein-coding markers (e.g. COI) to detect pseudogenes (NUMTs) or sequencing errors.')
        col1, col2 = st.columns([4, 6])
        with col1:
            orf_codon_table = st.selectbox(label='Select Genetic Code:', options=list(genetic_codes.keys()), index=list(genetic_codes.keys()).index('Invertebrate Mitochondrial'), key='orf_codon_table')
        with col2:
            st.write('')
            st.info('Two columns are added to the active table: "ORFs" (number of reading frames without stop codon, 0-3) and "ORF found" (Yes/No).')
        if st.button("🔄 Check Open Reading Frames", type='primary', width='stretch'):
            orf_check()

    with tab8:
        st.write('### NUMT Filter')
        st.caption('Removes putative NUMTs (nuclear copies of mitochondrial genes) and sequencing artefacts from protein-coding markers (e.g. COI). '
                   'Criteria as in [metaMATE](https://github.com/tjcreedy/metamate) (Andújar et al. 2021). A new table is created.')
        col1, col2, col3 = st.columns(3)
        with col1:
            st.checkbox('Stop codons', value=True, key='numt_use_stop', help='Remove sequences without any reading frame free of stop codons.')
            st.selectbox('Genetic Code:', options=list(genetic_codes.keys()), index=list(genetic_codes.keys()).index('Invertebrate Mitochondrial'), key='numt_codon_table')
        with col2:
            st.checkbox('Length (frameshift)', value=True, key='numt_use_length',
                        help='Remove sequences whose length differs from the expected length by a number that is not a multiple of 3 (insertion/deletion -> frameshift).')
            lengths = st.session_state['df_taxon_table']['Seq'].astype(str).str.len()
            st.number_input('Expected length (bp):', min_value=1, value=int(lengths.mode().iloc[0]) if len(lengths) > 0 else 313, key='numt_expected_length',
                            help='Default: the most common sequence length of your table.')
        with col3:
            st.checkbox('Abundance', value=False, key='numt_use_abundance',
                        help='Remove sequences with less reads than X% of the most abundant sequence of the same taxon (NUMTs are usually much rarer than the real mtDNA). Careful: rare real haplotypes are removed, too.')
            st.selectbox('Taxon level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols']) - 1, key='numt_abundance_level')
            st.number_input('Min. abundance (% of the most abundant):', min_value=0.0, max_value=100.0, value=5.0, key='numt_abundance_threshold')
        st.checkbox('Never remove sequences with a (near) perfect reference match', value=False, key='numt_use_reference',
                    help='Sequences with a similarity >= this value (column "Similarity") are kept in any case.')
        st.number_input('Similarity (%):', min_value=80.0, max_value=100.0, value=100.0, key='numt_reference_similarity')
        if st.button("🔄 Remove Putative NUMTs", type='primary', width='stretch'):
            numt_filter()

########################################################################################################################
# Traits
def page_traits():
    st.title('🏷️ Traits')
    st.markdown("Add traits (additional information per taxon or ESV) to your Taxon Table, e.g. from your own trait tables, from GBIF, or predicted bacterial functions (PICRUSt2). "
                "Traits are added as columns between the taxonomy and the sequences and can be used e.g. in the \"Trait Filter\".")
    if not table_loaded():
        return

    tab1, tab2, tab3 = st.tabs(['Traits From File', 'GBIF Traits', 'PICRUSt2 (Bacteria)'])

    with tab1:
        st.write('### Add Traits From File')
        st.caption('Upload an Excel table: the first column must be a taxonomic level (e.g. "Species"), all other columns are added as traits.')
        col1, col2 = st.columns([4, 6])
        with col1:
            trait_import_table = st.file_uploader(label='Drag and drop your trait table here:', key='trait_import_table')
        with col2:
            if trait_import_table == None:
                st.write('')
                st.info('Please provide an Excel table (.xlsx) to continue!')
            elif not str(trait_import_table.name).endswith('.xlsx'):
                st.write('')
                st.error('Please upload an Excel file (.xlsx)')
            else:
                trait_import_df = pd.read_excel(trait_import_table)
                st.session_state['trait_import_df'] = trait_import_df
                st.write('')
                st.info(f'Found Dataframe with {len(trait_import_df)} taxa and {len(trait_import_df.columns)-1} traits!')
                st.session_state['trait_import_taxon'] = trait_import_df.columns.tolist()[0]
                st.info(f'Selected taxon: {st.session_state["trait_import_taxon"]}')
        if st.button("🔄 Add Traits From File", type='primary', width='stretch'):
            if trait_import_table != None:
                add_traits_from_file()


    with tab2:
        st.write('### GBIF Traits')
        st.caption('Downloads GBIF data for every species and adds it to the active table: accepted name (synonyms are resolved), GBIF species key and link, '
                   'and optionally the habitat (freshwater, marine, terrestrial) and IUCN Red List category. Requires internet.')
        col1, col2 = st.columns(2)
        with col1:
            st.checkbox(label='Habitat', value=True, key='gbif_traits_habitat')
        with col2:
            st.checkbox(label='IUCN Red List category', value=True, key='gbif_traits_iucn')
        if st.button("🔄 Add GBIF Traits", type='primary', width='stretch'):
            gbif_traits()

    with tab3:
        st.write('### PICRUSt2: Predicted Functions of Bacteria')
        st.caption('PICRUSt2 predicts the functions (genes, enzymes, pathways) of bacteria and archaea from their 16S rRNA sequences. '
                   'Per ESV, the 16S copy number and the NSTI (distance to the closest reference genome) are added as traits; '
                   'the predicted pathways, enzymes (EC) and KEGG orthologs (KO) per sample are saved as an Excel file in the folder "PICRUSt2". '
                   'Only for 16S rRNA data!')
        col1, col2, col3 = st.columns(3)
        with col1:
            picrust2_install = st.selectbox(label='PICRUSt2 Installation:', options=['Separate conda environment', 'TTT environment'], key='picrust2_install',
                                            help='PICRUSt2 and the programs it needs (HMMER, EPA-ng, gappa, R + castor) installed in a separate conda environment (recommended), or in the TTT environment.')
            if picrust2_install == 'Separate conda environment':
                st.text_input(label='Name of the conda environment:', value='picrust2', key='picrust2_env')
            else:
                st.session_state['picrust2_env'] = ''
        with col2:
            st.number_input(label='Threads (CPU cores):', min_value=1, max_value=128, value=max(1, (os.cpu_count() or 2) - 1), key='picrust2_threads')
        env_name = st.session_state['picrust2_env'].strip() if picrust2_install == 'Separate conda environment' else ''
        status = check_picrust2(env_name)
        installed = all(status.values())
        with col3:
            st.write('**Installation check:**')
            st.caption(' | '.join([f'{k} {"✅" if v else "❌"}' for k, v in status.items()]))
            if st.button('🔄 Check again', key='picrust2_check'):
                check_picrust2.clear()
                st.rerun()
        if not installed and env_name == '' and int(pd.__version__.split('.')[0]) >= 3:
            # PICRUSt2 (conda) needs pandas < 3, TTT uses pandas 3 -> cannot be installed in the TTT environment
            st.warning(f'PICRUSt2 needs pandas < 3, but the TTT environment uses pandas {pd.__version__}. '
                       'Please install PICRUSt2 in a separate conda environment (select "Separate conda environment" above).')
        elif not installed and env_name == '':
            # TTT environment: install the missing programs (only these, the other packages stay unchanged)
            missing = [k for k, v in status.items() if v == False]
            packages = ' '.join([f'"{PICRUSt2_PACKAGES[i]}"' if '>' in PICRUSt2_PACKAGES[i] else PICRUSt2_PACKAGES[i] for i in missing]) # quotes: ">" in the terminal
            st.info(f'PICRUSt2 needs these programs in the TTT environment: {", ".join(missing)}. '
                    'Click the button below to install them, or run this command in a terminal (with the TTT environment activated):')
            if 'PICRUSt2 ≥ 2.6.4' in missing:
                st.warning('Your PICRUSt2 version is too old (it does not work with pandas 3). The old version is removed (pip uninstall picrust2) and PICRUSt2 2.6.4 or newer is installed.')
                st.code(f'pip uninstall -y picrust2\nconda install --freeze-installed -c conda-forge -c bioconda {packages}', language='bash')
            else:
                st.code(f'conda install --freeze-installed -c conda-forge -c bioconda {packages}', language='bash')
            st.caption('If "r-castor" cannot be found for your computer, install it from CRAN instead: Rscript -e \'install.packages("castor", repos="https://cloud.r-project.org")\'')
            if st.button(f'📦 Install missing programs into the TTT environment ({packages})', key='picrust2_install_button'):
                install_picrust2_dependencies(missing)
                if st.button('🔄 Update installation check', key='picrust2_check_after_install'):
                    st.rerun()
        elif not installed:
            st.info('PICRUSt2 (or a program it needs) was not found in this conda environment. Create it in a terminal (takes a few minutes), then click "Check again":')
            if sys.platform == 'darwin' and platform.machine() == 'arm64':
                # Apple silicon (M1-M4): not all PICRUSt2 programs (e.g. r-castor) exist for arm64 -> use the Intel versions (run via Rosetta)
                st.code(f'CONDA_SUBDIR=osx-64 conda create -y -n {env_name} -c conda-forge -c bioconda "picrust2>=2.6.4"\n'
                        f'conda activate {env_name}\nconda config --env --set subdir osx-64', language='bash')
                st.caption('Apple silicon Mac: some programs PICRUSt2 needs (e.g. r-castor) only exist for Intel Macs, so the Intel versions are installed (they run via Rosetta). '
                           'If Rosetta is missing: softwareupdate --install-rosetta')
            else:
                st.code(f'conda create -y -n {env_name} -c conda-forge -c bioconda "picrust2>=2.6.4"', language='bash')
        if st.button("🔄 Run PICRUSt2", type='primary', width='stretch', disabled=not installed):
            picrust2_traits()

########################################################################################################################
# Read Proportions
def page_read_proportions():
    st.title('📈 Read Proportions')
    st.markdown(
        "Explore the distribution of reads across your samples: read distribution diagrams, "
        f"read-based rarefaction to assess sequencing depth, and the read/{TTT_hash[:-1]} auto-correlation per sample.")
    if not table_loaded():
        return

    tab1, tab2, tab3 = st.tabs(['Read Distribution', 'Rarefaction', 'Auto-correlation'])

    with tab1:
        st.write(f'### Read/{TTT_hash[:-1]} Distribution Plot')
        col1, col2, col3 = st.columns(3)
        with col1:
            readdist_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols'], index=min(2, len(st.session_state['taxa_cols'])-1), key='readdist_taxon')
            readdist_level = st.selectbox(label='Select Sample Level:', options=['Samples'] + available_metadata, key='readdist_level')
        with col2:
            readdist_mode = st.selectbox(label='Select Display Mode:', options=['Relative Reads', 'Absolute Reads', st.session_state["TTT_hash"]], key='readdist_mode')
            readdist_nan = st.selectbox(label='Handle Missing Taxonomy:', options=['Exclude', 'Include'], key='readdist_nan', help='"Include" shows hashes without assignment at this level as "Unassigned".')
        with col3:
            readdist_color = st.selectbox(label='Select Color Mode:', options=['Color Sequence', 'Color Scale'], key='readdist_color')
            readdist_other = st.number_input(label='Lump taxa below X% into "Other":', min_value=0.0, max_value=100.0, value=0.0, step=0.5, key='readdist_other',
                                             help='Within each sample, all taxa with a share below this value are combined into "Other". 0 = off.')
        if readdist_other > 0:
            st.info(f'Taxa with less than {readdist_other}% of the reads of a sample will be shown as "Other".')
        if st.button(f"🔄 Generate Read Distribution Diagram", type='primary', width='stretch'):
            readdist_diagram()

    with tab2:
        st.write(f'### Read-based Rarefaction')
        col1, col2, col3 = st.columns(3)
        with col1:
            read_rarefaction_reps = st.number_input(label='Number of Repetitions:', min_value=10, max_value=5000, value=10, key='read_rarefaction_reps')
            read_rarefaction_splits = st.number_input(label='Number of Sampling Points (X-Axis):', min_value=10, max_value=100, value=10, key='read_rarefaction_splits')
        with col2:
            read_rarefaction_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='read_rarefaction_taxon')
            read_rarefaction_display = st.selectbox(label='Select Y-Axis Scaling:', options=['Absolute', 'Relative'], key='read_rarefaction_display')
        with col3:
            read_rarefaction_color = st.selectbox(label='Select Color Mode:', options=['Color Scale', 'Color Sequence', 'Single Color'], index=2, key='read_rarefaction_color')
        if st.button(f"🔄 Calculate Rarefaction Curves", type='primary', width='stretch'):
            read_rarefaction()

    with tab3:
        st.write(f'### Read/{TTT_hash[:-1]} Auto-correlation')
        st.info(f'Correlate the number of Reads and {TTT_hash} per sample.')
        if st.button(f"🔄 Calculate Read/{TTT_hash[:-1]} Auto-correlation", type='primary', width='stretch'):
            read_hash_autocorrelation()

########################################################################################################################
# Alpha Diversity
def page_alpha_diversity():
    st.title('🌱 Alpha Diversity')
    st.markdown("Explore the alpha diversity of your samples (richness, evenness, Shannon diversity) and visualise taxonomic hierarchies with circle diagrams.")
    if not table_loaded():
        return

    tab1, tab2 = st.tabs(['Alpha Diversity Diagram', 'Circle Diagram'])

    with tab1:
        st.write('### Alpha Diversity Diagram')
        col1, col2, col3 = st.columns(3)
        with col1:
            alphadiv_taxon = st.selectbox(label='Alpha Diversity Measure:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='alphadiv_taxon')
            alphadiv_measure = st.selectbox(label='Alpha Diversity Calculation:', options=['Richness', 'Heip Evenness', 'Pielou Evenness', 'Shannon Diversity'], key='alphadiv_measure', help=help_alphadiv)
            if alphadiv_measure != 'Richness' and alphadiv_taxon == 'Hash':
                alphadiv_mode = st.selectbox(label='Select Quantification:', options=['Rel. Reads'], key='alphadiv_mode')
            elif alphadiv_measure != 'Richness' and alphadiv_taxon != 'Hash':
                alphadiv_mode = st.selectbox(label='Select Quantification:', options=[f'{TTT_hash[:-1]} Richness', 'Rel. Reads'], key='alphadiv_mode')
            else:
                alphadiv_mode = st.selectbox(label='Select Quantification:', options=['None'], key='alphadiv_mode')
        with col2:
            alphadiv_layout = st.selectbox(label='Select Display Mode:', options=['Bar', 'Scatter', 'Box', 'Violin'], key='alphadiv_layout')
            if alphadiv_layout == 'Bar' or alphadiv_layout == 'Scatter':
                alphadiv_level = st.selectbox(label='Select Sample Level:', options=['Samples'], key='alphadiv_level')
            else:
                alphadiv_level = st.selectbox(label='Select Sample Level:', options=available_metadata, key='alphadiv_level')
            if alphadiv_measure != 'Richness' and alphadiv_measure != 'Shannon Diversity':
                alphadiv_interpration = st.selectbox(label='Add Interpretation Lines:', options=['Yes', 'No'], key='alphadiv_interpration')
            else:
                st.session_state['alphadiv_interpration'] = 'No'
        with col3:
            alphadiv_color = st.selectbox(label='Select Color Mode:', options=['Color Scale', 'Color Sequence', 'Single Color'], key='alphadiv_color')
            if alphadiv_layout == 'Box' or alphadiv_layout == 'Violin':
                alphadiv_boxpoints = st.selectbox(label='Boxpoints Display:', options=['All', 'False'], key='alphadiv_boxpoints')
            else:
                st.session_state['alphadiv_boxpoints'] = 'NAN'
        if st.button(f"🔄 Generate {alphadiv_taxon} {alphadiv_measure} Diagram", type='primary', width='stretch'):
            alphadiv_diagram()

    with tab2:
        st.write('### Circle Diagram')
        st.caption('Outer groups (e.g. Phylum) → inner groups (e.g. Class), coloured by richness and relative reads.')
        col1, col2, col3 = st.columns(3)
        with col1:
            pycircos_taxon0 = st.selectbox(label='Select Outer Groups:', options=st.session_state['taxa_cols2'][:-3], index=0, key='pycircos_taxon0')
            available_taxon1 = st.session_state['taxa_cols2'][st.session_state['taxa_cols2'].index(pycircos_taxon0)+1:]
            pycircos_taxon1 = st.selectbox(label='Select Inner Groups:', options=available_taxon1, index=0, key='pycircos_taxon1')
            available_taxon2 = st.session_state['taxa_cols2'][st.session_state['taxa_cols2'].index(pycircos_taxon1)+1:]
            pycircos_taxon2 = st.selectbox(label='Alpha Diversity Measure:', options=available_taxon2, index=available_taxon2.index('Species') if 'Species' in available_taxon2 else 0, key='pycircos_taxon2')
        with col2:
            pycircos_groups = [i for i in st.session_state['df_taxon_table'][pycircos_taxon0].unique().tolist() if i != '']
            st.session_state['pycircos_groups'] = pycircos_groups
            n_groups = len(pycircos_groups)
            pycircos_cmaps_dict = {'Green': 'Greens', 'Orange': 'Oranges', 'Yellow': 'Wistia', 'Red': 'Reds',
                                   'Blue': 'Blues', 'Lightgrey': 'Greys'}
            st.session_state['pycircos_cmaps_dict'] = pycircos_cmaps_dict
            if n_groups <= 6:
                st.session_state['pycircos_colors'] = 'custom'
                cols = st.columns(2)
                for i, group in enumerate(pycircos_groups):
                    with cols[i % 2]:
                        st.selectbox(
                            label=group,
                            options=list(pycircos_cmaps_dict.keys()),
                            index=i,
                            key=f'pycircos_colors_{group}')
            else:
                st.session_state['pycircos_colors'] = st.selectbox(label='Select Color Mode:', options=list(pycircos_cmaps_dict.keys()), key='w_pycircos_colors')
        with col3:
            pycircos_nan = st.selectbox(label='Handle Missing Taxonomy:', options=['Exclude', 'Include'], key='pycircos_nan')
            pycircos_inner_labels = st.selectbox(label='Inner Labels:', options=['Show', 'Hide'], key='pycircos_inner_labels')
        if st.button(f"🔄 Generate Circle Diagram", type='primary', width='stretch'):
            pycircos_plot()

########################################################################################################################
# Beta Diversity
def page_beta_diversity():
    st.title('🌎 Beta Diversity')
    st.markdown("Compare the community composition between samples: (dis)similarity matrices, PCoA, NMDS, nestedness & turnover, and RDA (effect of abiotic factors).")
    if not table_loaded():
        return

    tab1, tab2, tab3, tab4, tab5, tab6 = st.tabs(['Beta Diversity Matrix', 'PCoA', 'NMDS', 'Nestedness & Turnover', 'RDA', 'Co-occurrence Network'])

    with tab6:
        st.write('### Co-occurrence Network')
        st.caption('Nodes = taxa, edges = taxa that occur in the same samples (line width = number of shared samples). '
                   'Edges below the threshold are removed, taxa without edges are hidden. Frequently co-occurring taxa are placed close together.')
        col1, col2, col3 = st.columns(3)
        with col1:
            st.selectbox('Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2']) - 2, key='cooc_level')
            st.number_input('Max. number of taxa (most abundant):', min_value=2, max_value=500, value=50, key='cooc_max_taxa')
        with col2:
            st.selectbox('Node Color (Metadata):', options=['None'] + available_metadata, key='cooc_color',
                         help='Each node is a pie chart: share of the reads of the taxon per metadata group.')
            st.selectbox('Node Size:', options=['Rel. Reads', 'Haplotypes'], key='cooc_size',
                         help=f'Rel. Reads: share of all reads. Haplotypes: number of {TTT_hash} per taxon.')
        with col3:
            st.number_input('Edge threshold (min. shared samples):', min_value=1, value=2, key='cooc_threshold')
            st.selectbox('Node Labels:', options=['Show', 'Hide'], key='cooc_labels')
            st.selectbox('Network Style:', options=['Interactive (pyvis)', 'Static (PDF)'], key='cooc_style',
                         help='Interactive: drag and zoom, saved as html. Static: Plotly figure, saved as pdf and html (e.g. for publications).')
        if st.button('🔄 Calculate Co-occurrence Network', type='primary', width='stretch'):
            cooccurrence_network()

    with tab1:
        st.write('### Beta Diversity Matrix')
        col1, col2, col3 = st.columns(3)
        with col1:
            betadiv_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='betadiv_taxon')
            betadiv_level = st.selectbox(label='Select Sample Level:', options=['Samples'] + available_metadata, key='betadiv_level')
        with col2:
            betadiv_calculation = st.selectbox(label='Select Diversity Calculation:', options=['Jaccard (qualitative)', 'Bray-Curtis (quantitative)'], key='betadiv_mode')
            betadiv_measure = st.selectbox(label='Select Diversity Measure:', options=['Similarity', 'Dissimilarity'], key='betadiv_measure')
        with col3:
            betadiv_color = st.selectbox(label='Matrix Values:', options=['Show', 'Hide'], key='betadiv_labels')
            richness_nan = st.selectbox(label='Handle Missing Taxonomy:', options=['Exclude', 'Include'], key='betadiv_nan')
        if st.button(f"🔄 Generate {betadiv_calculation} {betadiv_measure} Diagram", type='primary', width='stretch'):
            beta_diversity_matrix()

    with tab2:
        st.write('### Principal Coordinate Analysis (PCoA)')
        st.caption('Step 1: calculate the PCoA. Step 2: choose the axes and plot.')
        col1, col2, col3 = st.columns(3)
        with col1:
            pcoa_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='pcoa_taxon')
            pcoa_mode = st.selectbox(label='Select Diversity Calculation:', options=['Jaccard (qualitative)', 'Bray-Curtis (quantitative)'], key='pcoa_mode')
        with col2:
            pcoa_level = st.selectbox(label='Select Group Level:', options=['Samples'] + available_metadata, key='pcoa_level')
            pcoa_showlabels = st.selectbox(label='Scatter Labels:', options=showlabels_options, key='pcoa_showlabels')
        with col3:
            pcoa_color = st.selectbox(label='Select Color Mode:', options=['Color scale', 'Color sequence', 'Single Color'], key='pcoa_color')
            pcoa_groups = st.selectbox(label='Select Grouping Display:', options=['None', 'Outlines', 'Continous'], key='pcoa_groups')
        # --- Action Button 1 ---
        if st.button(f"1️⃣ Calculate {pcoa_mode} Dissimilarity PCoA", type='primary', width='stretch'):
            pcoa_df, explained_variance_df, pcoa_distance_matrix_df = pcoa_calculation()
            st.session_state['pcoa_df'] = pcoa_df
            st.session_state['pcoa_distance_matrix_df'] = pcoa_distance_matrix_df
            st.session_state['pcoa_explained_variance_df'] = explained_variance_df
            st.session_state['pcoa_explained_variance_dict'] = {f'{i} ({round(j[0],2)}%)':i for i,j in zip(explained_variance_df.index.tolist(), explained_variance_df.values.tolist())}
        # --- Action Button 2 ---
        if 'pcoa_explained_variance_dict' in st.session_state and 'pcoa_df' in st.session_state:
            col1, col2, col3 = st.columns(3)
            with col1:
                st.selectbox(label='Select X-Axis:', options=st.session_state['pcoa_explained_variance_dict'].keys(), index=0, key='pcoa_x')
            with col2:
                st.selectbox(label='Select Y-Axis:', options=st.session_state['pcoa_explained_variance_dict'].keys(), index=1, key='pcoa_y')
            with col3:
                st.selectbox(label='Select Z-Axis:', options=['None'] + list(st.session_state['pcoa_explained_variance_dict'].keys()), index=0, key='pcoa_z')
            if st.button(f"2️⃣ Plot PCoA", type='primary', width='stretch'):
                pcoa_plot()
        else:
            st.info('Please calculate the PCoA first!')

    with tab3:
        st.write('### Non-metric Multidimensional Scaling (NMDS)')
        st.caption('Step 1: calculate the NMDS. Step 2: plot.')
        col1, col2, col3 = st.columns(3)
        with col1:
            nmds_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='nmds_taxon')
            nmds_mode = st.selectbox(label='Select Diversity Calculation:', options=['Jaccard (qualitative)', 'Bray-Curtis (quantitative)'], key='nmds_mode')
        with col2:
            nmds_level = st.selectbox(label='Select Group Level:', options=['Samples'] + available_metadata, key='nmds_level')
            nmds_showlabels = st.selectbox(label='Scatter Labels:', options=showlabels_options, key='nmds_showlabels')
        with col3:
            nmds_color = st.selectbox(label='Select Color Mode:', options=['Color scale', 'Color sequence', 'Single Color'], key='nmds_color')
            nmds_groups = st.selectbox(label='Select Grouping Display:', options=['None', 'Outlines', 'Continous'], key='nmds_groups')
            nmds_axes = st.selectbox(label='Select NMDS Dimensions:', options=[2,3], index=0, key='nmds_axes')
        # --- Action Button 1 ---
        if st.button(f"1️⃣ Calculate {nmds_mode} Dissimilarity NMDS", type='primary', width='stretch'):
            nmds_df, nmds_stress = nmds_calculation()
            st.session_state['nmds_df'] = nmds_df
            st.session_state['nmds_stress'] = nmds_stress
        # --- Action Button 2 ---
        if 'nmds_stress' in st.session_state:
            st.info(f'NMDS stress: {st.session_state["nmds_stress"]:.2}')
            if st.button(f"2️⃣ Plot NMDS", type='primary', width='stretch'):
                if st.session_state['nmds_df'].shape[1] != nmds_axes:
                    st.warning('The number of NMDS dimensions was changed: please calculate the NMDS again!')
                else:
                    nmds_plot()
        else:
            st.info('Please calculate the NMDS first!')

    with tab4:
        st.write('### Nestedness and Turnover')
        st.caption('Splits the Jaccard distance (presence/absence) between samples into turnover (replacement of taxa) and nestedness (loss/gain of taxa). '
                   'The sample order of the Metadata Table is used.')
        col1, col2, col3 = st.columns(3)
        with col1:
            nt_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='nt_taxon')
        with col2:
            nt_level = st.selectbox(label='Select Sample Level:', options=['Samples'] + available_metadata, key='nt_level')
        with col3:
            nt_mode = st.selectbox(label='Select Comparison:', options=['Starting point', 'Adjacent samples', 'All pairwise'], key='nt_mode',
                                   help='Starting point: first sample vs. all other samples. Adjacent samples: each sample vs. the next one. All pairwise: distribution of all pairwise comparisons.')
        if st.button("🔄 Calculate Nestedness and Turnover", type='primary', width='stretch'):
            nestedness_turnover()

    with tab5:
        st.write('### Redundancy Analysis (RDA)')
        st.caption('Shows how much of the community composition is explained by abiotic factors (numeric metadata columns, e.g. temperature or pH). '
                   'Black arrows = variables, grey arrows = taxa.')
        df_metadata_table = st.session_state['df_metadata_table']
        numeric_metadata = []
        for col in available_metadata:
            values = df_metadata_table[col].replace('', np.nan).dropna()
            if len(values) > 0 and pd.to_numeric(values, errors='coerce').notna().all():
                numeric_metadata.append(col)
        if numeric_metadata == []:
            st.info('No numeric metadata found. Please add numeric columns (e.g. temperature) to your Metadata Table first.')
        else:
            rda_variables = st.multiselect(label='Select Explanatory Variables (numeric metadata):', options=numeric_metadata, default=numeric_metadata[:3], key='rda_variables')
            col1, col2, col3 = st.columns(3)
            with col1:
                rda_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='rda_taxon')
                rda_measure = st.selectbox(label='Select Measure:', options=['Reads', f'{TTT_hash[:-1]} Richness'], key='rda_measure',
                                           help=f'Reads: Hellinger-transformed relative reads. {TTT_hash[:-1]} Richness: number of {TTT_hash} per taxon (square root transformed).')
                rda_color_level = st.selectbox(label='Color Samples By:', options=['Samples'] + available_metadata, key='rda_color_level')
            with col2:
                rda_topx_taxa = st.number_input(label='Number of Taxa Arrows:', min_value=0, max_value=100, value=5, key='rda_topx_taxa')
                rda_topx_env = st.number_input(label='Number of Variable Arrows:', min_value=0, max_value=100, value=5, key='rda_topx_env')
                rda_scale = st.number_input(label='Arrow Length (Scaling):', min_value=0.01, max_value=10.0, value=0.3, step=0.05, key='rda_scale')
            with col3:
                rda_color = st.selectbox(label='Select Color Mode:', options=['Color sequence', 'Color scale', 'Single Color'], key='rda_color')
                rda_showlabels = st.selectbox(label='Scatter Labels:', options=showlabels_options, key='rda_showlabels')
            if st.button("🔄 Calculate RDA", type='primary', width='stretch'):
                rda_analysis()

########################################################################################################################
# Sample Comparison
def page_sample_comparison():
    st.title('🧪 Sample Comparison')
    st.markdown("Compare your samples based on metadata categories: Venn diagrams (2–3 groups) and UpSet charts (any number of groups) show shared and unique taxa. "
                "Or compare the active table with other Taxon Tables.")
    if not table_loaded():
        return

    tab1, tab2, tab3 = st.tabs(['Venn Diagram', 'UpSet Chart', 'Table Comparison'])

    with tab3:
        st.write('### Table Comparison')
        st.caption('Compare the active table with 1 or 2 other Taxon Tables of this project (e.g. different markers, runs or filter steps): '
                   'basic information (samples, ESVs, reads, number of taxa) and a Venn diagram of the shared taxa.')
        tables_folder = st.session_state['active_project_path'] / 'TaXon_tables'
        table_files = sorted([i.name for i in tables_folder.glob('*') if i.suffix in ['.xlsx', '.h5'] and not i.name.startswith('~$')
                              and i.name != st.session_state['table_display_name'].name])
        col1, col2, col3 = st.columns(3)
        with col1:
            st.multiselect('Tables to compare with the active table (1-2):', options=table_files, max_selections=2, key='tablecomp_tables')
        with col2:
            st.selectbox('Select taxonomic level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='tablecomp_level')
        with col3:
            st.selectbox('Weighted Circle Sizes:', options=['Weighted', 'Non-weighted'], key='tablecomp_weighted')
        if st.button('🔄 Compare Tables', type='primary', width='stretch'):
            table_comparison()

    if available_metadata == []:
        for tab in [tab1, tab2]:
            with tab:
                st.info('Please add a metadata column to your Metadata Table first.')
        return

    with tab1:
        st.write('### Venn Diagram')
        col1, col2, col3 = st.columns(3)
        with col1:
            venn_metadata = st.selectbox(label='Select Metadata Category:', options=available_metadata, key='venn_metadata')
            venn_categories = [str(i) for i in st.session_state['df_metadata_table'][venn_metadata].unique() if i != '']
            st.info(f"Groups: {', '.join(list(venn_categories)[:10])}")
        with col2:
            venn_taxon_level = st.selectbox(label='Select taxonomic level:', options=st.session_state['taxa_cols2'], key='venn_taxon_level')
        with col3:
            venn_weighted = st.selectbox(label='Weighted Circle Sizes:', options=['Weighted', 'Non-weighted'], key='venn_weighted')
            venn_display = st.selectbox(label='Display Values:', options=['Values', 'Rel. Values', 'Both'], key='venn_display')
        if len(venn_categories) >= 4 or len(venn_categories) <= 1:
            st.error('Please choose a Metadata category with 2-3 groups!')
        elif st.button(f"🔄 Generate Venn{len(venn_categories)} Diagram", type='primary', width='stretch'):
            venn_diagram()

    with tab2:
        st.write('### UpSet Chart')
        st.caption('Like a Venn diagram, but for any number of groups: each bar shows the number of taxa found in exactly the groups marked with dots below.')
        col1, col2, col3 = st.columns(3)
        with col1:
            upset_metadata = st.selectbox(label='Select Metadata Category:', options=available_metadata, key='upset_metadata')
            upset_categories = [str(i) for i in st.session_state['df_metadata_table'][upset_metadata].unique() if i != '']
            st.info(f"{len(upset_categories)} groups: {', '.join(list(upset_categories)[:10])}{' ...' if len(upset_categories) > 10 else ''}")
        with col2:
            upset_taxon_level = st.selectbox(label='Select taxonomic level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='upset_taxon_level')
        with col3:
            upset_max_bars = st.number_input(label='Maximum Number of Intersections:', min_value=1, max_value=200, value=20, key='upset_max_bars')
            upset_min_size = st.number_input(label='Minimum Intersection Size:', min_value=1, value=1, key='upset_min_size')
        if len(upset_categories) <= 1:
            st.error('Please choose a Metadata category with at least 2 groups!')
        elif st.button("🔄 Generate UpSet Chart", type='primary', width='stretch'):
            upset_chart()

########################################################################################################################
# Population Dynamics
def page_population_dynamics():
    st.title('🔍 Population Dynamics')
    st.markdown(
        "Analyze intraspecific variation: haplotype distribution plots show how the "
        f"{TTT_hash} of a taxon are distributed across samples. Phylogenetic trees and haplotype networks show how the sequences are related.")
    if not table_loaded():
        return

    tab1, tab2, tab3, tab4 = st.tabs(['Haplotype Distribution', 'Haplotype Diversity', 'Phylogenetic Tree', 'Haplotype Network'])

    with tab2:
        st.write('### Haplotype Diversity')
        st.markdown(f'How diverse are the haplotypes ({TTT_hash}) of each taxon at each site? Not only **how many** haplotypes are found, '
                    'but also **how common** they are (based on the read proportions).')

        with st.expander('ℹ️ What do the measures mean?'):
            st.markdown(HAPDIV_HELP)

        # Settings used by all plots of this tab
        with st.container(border=True):
            st.write('**Settings (used by all plots below)**')
            col1, col2, col3 = st.columns(3)
            with col1:
                st.selectbox(label='Taxonomic Level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols']) - 1, key='hapdiv_level')
            with col2:
                st.selectbox(label='Sites:', options=['Samples'] + available_metadata, key='hapdiv_site',
                             help='Single samples or a metadata category (e.g. Site, River km) - the reads of all samples of a site are summed. '
                                  'Samples without a value are excluded.')
                st.selectbox(label='Site Order:', options=['Metadata Table order', 'Alphabetical / numerical'], key='hapdiv_site_order',
                             help='Order of the sites in the plots, e.g. "Alphabetical / numerical" for river km.')
            with col3:
                st.number_input(label='Min. reads per taxon and site:', min_value=1, value=100, key='hapdiv_min_reads',
                                help='Taxa with fewer reads at a site are not used there (frequencies based on few reads are unreliable).')
                st.number_input(label='Min. haplotype frequency (%):', min_value=0.0, max_value=50.0, value=1.0, key='hapdiv_min_frequency',
                                help='Rarer haplotypes are ignored at a site (e.g. sequencing errors). The other frequencies are re-scaled to 100%.')

        hapdiv_level = st.session_state['hapdiv_level']
        esvs = st.session_state['df_taxon_table'][st.session_state['df_taxon_table'][hapdiv_level] != ''][hapdiv_level].value_counts()
        polymorphic_taxa = [i for i in esvs.index if esvs[i] > 1] # taxa with more than one haplotype

        sub1, sub2, sub3, sub4 = st.tabs(['🟦 Heatmap', '📊 Haplotype Frequencies', '📈 Diversity Profile', '⚖️ Richness vs. Effective Number'])

        with sub1:
            st.caption('One measure for all taxa (rows) and sites (columns), plus a table and Excel file with all measures.')
            col1, col2, col3 = st.columns(3)
            with col1:
                st.selectbox(label='Measure:', options=list(HAPDIV_METRICS.keys()), key='hapdiv_metric')
                st.selectbox(label='Color Scale:', options=['Blues', 'Viridis', 'Cividis', 'YlGnBu', 'Plasma', 'Greys'], key='hapdiv_colorscale')
            with col2:
                st.checkbox('Show values', value=True, key='hapdiv_values')
                st.checkbox('Colors relative to each taxon (row)', value=True, key='hapdiv_row_scale',
                            help='The highest value of each taxon is dark - shows where a taxon is most diverse. Off: one color scale for all taxa.')
            with col3:
                st.checkbox('Row for all taxa together', value=True, key='hapdiv_community',
                            help='All haplotypes of all taxa together (e.g. the fish community), shown as the first row.')
                st.checkbox('Spearman rho per taxon', value=False, key='hapdiv_spearman',
                            help='Correlation between the measure and the site order (e.g. river km) - shown next to the taxon names (bold = p < 0.05).')
            if st.button('🔄 Calculate Haplotype Diversity', type='primary', width='stretch'):
                haplotype_diversity()

        with sub2:
            st.caption('Frequencies of the haplotypes of one taxon at each site (stacked bars, 100% per site) - shows what is behind a value of the heatmap.')
            st.selectbox(label='Taxon (with more than one haplotype):', options=polymorphic_taxa, key='hapdiv_taxon')
            if st.button('📊 Plot Haplotype Frequencies', type='primary', width='stretch') and st.session_state.get('hapdiv_taxon') is not None:
                haplotype_frequency_plot()

        with sub3:
            st.caption('Effective number of haplotypes from q=0 (richness) to q=3, one line per site. '
                       'Flat line = equally common haplotypes, steep drop = one dominant haplotype and many rare ones.')
            st.selectbox(label='Taxon:', options=['All taxa'] + polymorphic_taxa, key='hill_taxon')
            if st.button('📈 Plot Diversity Profile', type='primary', width='stretch'):
                hill_profile_plot()

        with sub4:
            st.caption('Haplotype richness (q=0) vs. effective number of haplotypes for all taxa and sites, with the 1:1 line and Spearman rho '
                       '(all taxa and sites / only those with at least 2 haplotypes). Points below the line: richness overestimates the diversity.')
            st.selectbox(label='Compare Richness With:', options=[2, 1], format_func=lambda q: f'Effective number of haplotypes (q={q})', key='hill_q')
            if st.button('⚖️ Plot Richness vs. Effective Number', type='primary', width='stretch'):
                hill_richness_comparison()

    with tab1:
        st.write('### Haplotype Distribution Plot')
        col1, col2, col3 = st.columns(3)
        with col1:
            haplotype_level = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols'])-1, key='haplotype_level')
        with col2:
            available_taxa = sorted([i for i in st.session_state['df_taxon_table'][haplotype_level].unique() if i != ''], key=str)
            haplotype_taxa = st.multiselect(label='Select Taxa:', options=available_taxa, default=available_taxa[:10], key='haplotype_taxa')
        with col3:
            haplotype_mode = st.selectbox(label='Select Display Mode:', options=['Bar', 'Scatter'], key='haplotype_mode')

        if st.button(f"🔄 Generate Haplotype Distribution Plot", type='primary', width='stretch'):
            if haplotype_taxa == []:
                st.warning('Please select at least one taxon!')
            else:
                haplotype_distribution()

    def phylo_selection_widgets(prefix):
        # Selection of the sequences (shared by the tree and the network)
        # e.g. level "Genus" + taxon "Salmo" = all ESVs of all Salmo species
        col1, col2, col3 = st.columns(3)
        with col1:
            level = st.selectbox(label='Select Taxa From Level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols'])-1, key=f'{prefix}_level',
                                 help='Select a higher taxon to include all of its taxa, e.g. "Genus" → "Salmo" = all ESVs of all Salmo species.')
        with col2:
            available_taxa = sorted([i for i in st.session_state['df_taxon_table'][level].unique() if i != ''], key=str)
            taxa = st.multiselect(label='Select Taxa:', options=available_taxa, default=available_taxa[:1], key=f'{prefix}_taxa_{level}')
        with col3:
            label = st.selectbox(label='Tip Labels (in addition to the ID):', options=['None'] + st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols']), key=f'{prefix}_label')
            id_length = st.number_input(label='Characters of the ID shown:', min_value=4, max_value=64, value=8, key=f'{prefix}_id_length',
                                        help='The hashes are 64 characters long - a shorter ID keeps the labels readable.')

        # Number of haplotypes (ESVs) per taxon (at the level of the tip labels, e.g. per species)
        df_taxon_table = st.session_state['df_taxon_table']
        df_selected = df_taxon_table[df_taxon_table[level].isin(taxa)]
        df_selected = df_selected[df_selected[st.session_state['df_samples']].sum(axis=1) != 0]
        count_level = label if label != 'None' else level
        counts_df = df_selected[count_level].replace('', 'Unassigned').value_counts().rename_axis(count_level).reset_index(name=f'{TTT_hash} (haplotypes)')
        with col2:
            st.caption(f'{len(df_selected)} {TTT_hash} selected (max. 300).')
            if len(counts_df) > 0:
                st.dataframe(counts_df, hide_index=True, height=min(35 * (len(counts_df) + 1) + 3, 250))

        st.session_state['phylo_level'] = level
        st.session_state['phylo_taxa'] = taxa
        st.session_state['phylo_label'] = label
        st.session_state['phylo_id_length'] = id_length

    with tab3:
        st.write('### Phylogenetic Tree')
        st.caption('Taxon Table → FASTA → alignment → tree. Maximum Likelihood: MAFFT alignment → IQ-TREE (best model + bootstraps). '
                   'Neighbor-Joining: distance tree, works without extra software. Installation: conda install -c bioconda mafft iqtree')
        phylo_selection_widgets('tree')
        col1, col2 = st.columns(2)
        with col1:
            st.selectbox(label='Tree Method:', options=['Maximum Likelihood (IQ-TREE)', 'Neighbor-Joining'], key='phylo_tree_method',
                         help='Maximum Likelihood: IQ-TREE selects the best substitution model and calculates 1000 ultrafast bootstraps (needs IQ-TREE and MAFFT). '
                              'Neighbor-Joining: fast distance tree (p-distance), no extra software needed.')
        with col2:
            if st.session_state['phylo_tree_method'] == 'Neighbor-Joining':
                st.selectbox(label='Alignment:', options=['MAFFT', 'Pairwise (Biopython)'], key='phylo_alignment_tree')
            else:
                st.session_state['phylo_alignment_tree'] = 'MAFFT'
                installed = [f'{name} ✅' if find_program(programs) else f'{name} ❌' for name, programs in [('MAFFT', ['mafft']), ('IQ-TREE', ['iqtree3', 'iqtree2', 'iqtree'])]]
                st.write('')
                st.caption(f'Installed: {" | ".join(installed)}')
        if st.button("🔄 Calculate Phylogenetic Tree", type='primary', width='stretch'):
            st.session_state['phylo_alignment'] = st.session_state['phylo_alignment_tree']
            phylogenetic_tree()

    with tab4:
        st.write('### Haplotype Network')
        st.caption('Minimum spanning network: all haplotypes (sequences) are connected with the smallest number of mutations. '
                   'Node size = reads or number of samples, numbers on the lines = mutations.')
        phylo_selection_widgets('network')
        col1, col2, col3 = st.columns(3)
        with col1:
            st.selectbox(label='Node Size:', options=['Reads', 'Number of samples'], key='phylo_node_size')
            st.selectbox(label='Node Labels:', options=['Hide', 'Show'], key='phylo_network_labels')
        with col2:
            phylo_color_by = st.selectbox(label='Color Haplotypes By:', options=['Taxon', 'Metadata', 'None'], key='phylo_color_by',
                                          help='Metadata: each haplotype is shown as a pie chart (share of reads or samples per group).')
            if phylo_color_by == 'Taxon':
                st.selectbox(label='Taxonomic Level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols']) - 1, key='phylo_color')
            elif phylo_color_by == 'Metadata':
                if available_metadata == []:
                    st.info('Your Metadata Table has no metadata columns.')
                st.selectbox(label='Metadata Category:', options=available_metadata, key='phylo_color')
            else:
                st.session_state['phylo_color'] = 'None'
        with col3:
            st.selectbox(label='Separate Networks Per:', options=['None'] + st.session_state['taxa_cols'], key='phylo_split',
                         help='One network per taxon (e.g. per species) - taxa with only one haplotype are skipped.')
            st.selectbox(label='Alignment:', options=['MAFFT', 'Pairwise (Biopython)'], key='phylo_alignment_network')
        if st.button("🔄 Calculate Haplotype Network", type='primary', width='stretch'):
            st.session_state['phylo_alignment'] = st.session_state['phylo_alignment_network']
            haplotype_network()

########################################################################################################################
# Time Series
def page_time_series():
    st.title('📆 Time Series')
    st.markdown(
        "Visualize how taxon richness changes over time or across sample groups: LOESS smoothing with bootstrapped confidence interval, or an animated timeline (video).")
    if not table_loaded():
        return

    tab1, tab2, tab3 = st.tabs(['Richness Over Time', 'Animated Timeline', 'Time Series Plot'])

    with tab3:
        st.write('### Time Series Plot')
        st.caption('One value per sample (e.g. richness or rel. reads of selected taxa) plotted over time (e.g. Year), colored by a sample group (e.g. Site). '
                   'Samples without a time point or group are excluded.')
        if available_metadata == []:
            st.info('Please add a time column (e.g. "Year") to your Metadata Table first.')
        else:
            col1, col2, col3 = st.columns(3)
            with col1:
                tsp_x = st.selectbox(label='Time (X-Axis):', options=available_metadata, key='tsp_x')
                st.selectbox(label='X-Axis Order:', options=['Alphabetical / numerical', 'Months (Jan-Dec)', 'Metadata Table order'], key='tsp_order',
                             help='"Months" understands month names, abbreviations (Jan, Feb, ...) and numbers 1-12.')
                st.selectbox(label='Sample Group (Color + Legend):', options=['None'] + [i for i in available_metadata if i != tsp_x], key='tsp_group')
            with col2:
                tsp_measure = st.selectbox(label='Y-Axis (Value per Sample):', key='tsp_measure',
                                           options=['Richness', 'Shannon diversity', 'Rel. reads of selected taxa (%)', 'Reads of selected taxa', f'{TTT_hash} of selected taxa', 'Metadata column'])
                if tsp_measure == 'Metadata column':
                    st.selectbox(label='Metadata Column (Numbers):', options=[i for i in available_metadata if i != tsp_x], key='tsp_metadata_value')
                else:
                    tsp_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2']) - 2, key='tsp_taxon')
                    if 'selected taxa' in tsp_measure:
                        available_taxa = sorted([i for i in st.session_state['df_taxon_table'][tsp_taxon].unique() if i != ''], key=str)
                        st.session_state['tsp_selected_taxa'] = st.multiselect(label='Select Taxa (summed):', options=available_taxa, key=f'tsp_taxa_{tsp_taxon}')
                st.text_input(label='Title (optional):', value='', key='tsp_title')
            with col3:
                st.selectbox(label='Display Mode:', options=['Lines + mean', 'Scatter (all samples)', 'Box', 'Violin', 'Bar (mean)'], key='tsp_display')
                st.selectbox(label='Error Bars (Lines/Bar):', options=['Standard deviation', 'Standard error', 'None'], key='tsp_error')
                st.checkbox('Show single samples', value=True, key='tsp_points')
            if st.button('🔄 Plot Time Series', type='primary', width='stretch'):
                time_series_plot()

    with tab1:
        st.write('### Richness Over Time')
        col1, col2, col3 = st.columns(3)
        with col1:
            ts_level = st.selectbox(label='Select Group Level:', options=['Samples'] + available_metadata, key='ts_level')
            ts_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='ts_taxon')
        with col2:
            ts_ci = st.number_input('Select Confidence Interval (%):', 1, 99, 95, key='ts_ci')
        with col3:
            ts_bootstraps = st.number_input('Select Bootstrap Repetitions:', 10, 5000, 100, key='ts_bootstraps')

        df_samples = st.session_state['df_samples']
        st.info(f'Samples will be sorted on the X-axis according to the metadata table "Samples" column order: {", ".join(df_samples[:3])} ... ')
        if st.button(f"🔄 Calculate Richness Over Time", type='primary', width='stretch'):
            time_series_richness()

    with tab2:
        st.write('### Animated Timeline')
        st.caption('Richness per time point (e.g. per month), optionally one line per group (e.g. per site), or one line per selected taxon (e.g. rel. reads of Brown trout, Burbot and Pike). '
                   'Shown as a normal plot and, optionally, as an animated video where the lines draw themselves across the x-axis.')
        if available_metadata == []:
            st.info('Please add a time column (e.g. "Month") to your Metadata Table first.')
        else:
            col1, col2, col3 = st.columns(3)
            with col1:
                tl_x = st.selectbox(label='Time Points (X-Axis):', options=available_metadata + ['Samples'], key='tl_x',
                                    help='"Samples": every sample is one point on the x-axis.')
                order_options = ['Months (Jan-Dec)', 'Metadata Table order', 'Alphabetical / numerical'] if tl_x != 'Samples' else ['Metadata Table order', 'Alphabetical / numerical']
                tl_order = st.selectbox(label='X-Axis Order:', options=order_options, key=f'tl_order_{tl_x == "Samples"}',
                                        help='"Months" understands month names, abbreviations (Jan, Feb, ...) and numbers 1-12.')
                st.session_state['tl_order'] = tl_order
                tl_mode = st.selectbox(label='Show:', options=['Selected taxa', 'Richness'], key='tl_mode',
                                       help='Richness: number of taxa. Selected taxa: one line per taxon (e.g. rel. reads of Brown trout, Burbot and Pike).')
            with col2:
                if tl_mode == 'Richness':
                    tl_taxon = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols2'], index=len(st.session_state['taxa_cols2'])-2, key='tl_taxon')
                    tl_lines = st.selectbox(label='One Line per Group of:', options=['None'] + [i for i in available_metadata if i != tl_x], key='tl_lines')
                else:
                    st.session_state['tl_taxon'] = 'Species'
                    st.session_state['tl_lines'] = 'None'
                    tl_taxa_level = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols'])-1, key='tl_taxa_level')
                    available_taxa = sorted([i for i in st.session_state['df_taxon_table'][tl_taxa_level].unique() if i != ''], key=str)
                    st.session_state['tl_selected_taxa'] = st.multiselect(label='Select Taxa (one line each):', options=available_taxa, default=available_taxa[:3], key=f'tl_taxa_{tl_taxa_level}')
                    st.selectbox(label='Measure:', options=['Rel. Reads (%)', 'Reads', f'{TTT_hash} (number)'], key='tl_taxa_measure')
                tl_calc = st.selectbox(label='Calculation per Time Point:', options=['Pooled samples', 'Mean per sample'], key='tl_calc',
                                       help='Pooled samples: all samples of a time point together. Mean per sample: each sample separately, then the mean.')
                tl_title = st.text_input(label='Title (optional):', value='', key='tl_title')
            with col3:
                tl_output = st.selectbox(label='Output:', options=['Plot', 'Plot + animated video'], key='tl_output')
                if tl_output == 'Plot + animated video':
                    tl_format = st.selectbox(label='Video Format:', options=['.mp4', '.gif'], key='tl_format', help='.mp4 requires ffmpeg, .gif works without.')
                    c1, c2, c3 = st.columns(3)
                    with c1:
                        st.number_input(label='Duration (s):', min_value=1.0, max_value=60.0, value=4.0, step=0.5, key='tl_seconds')
                    with c2:
                        st.number_input(label='Hold (s):', min_value=0.0, max_value=30.0, value=1.5, step=0.5, key='tl_hold')
                    with c3:
                        st.number_input(label='FPS:', min_value=5, max_value=60, value=30, key='tl_fps')
                else:
                    st.session_state['tl_format'] = '.mp4'
            if st.button("🔄 Create Timeline", type='primary', width='stretch'):
                if st.session_state['tl_mode'] == 'Selected taxa' and st.session_state['tl_selected_taxa'] == []:
                    st.warning('Please select at least one taxon!')
                else:
                    timeline_plot()

########################################################################################################################
# Biogeography
def page_biogeography():
    st.title('📍 Biogeography')
    st.markdown(
        "Visualize sampling sites and taxon distributions on interactive maps. "
        "The GBIF Occurrence Validation compares detected species with known GBIF records within a radius around each sampling site.")
    if not table_loaded():
        return

    cols = st.session_state['df_metadata_table'].columns.tolist()
    lat_lon_check = "Latitude" in cols and "Longitude" in cols
    if lat_lon_check == True:
        lat_data = list(st.session_state['df_metadata_table']['Latitude'].unique()) != ['']
        lon_data = list(st.session_state['df_metadata_table']['Longitude'].unique()) != ['']
    else:
        lat_data = False
        lon_data = False

    if not (lat_lon_check == True and lat_data == True and lon_data == True):
        st.info('Please add the columns "Latitude" and "Longitude" to your Metadata Table and enter the GPS coordinates (e.g. in the "📄 Taxon Table Editor")!')
        return

    tab1, tab2 = st.tabs(['Sampling Sites & GBIF Validation', 'Taxon Distribution Maps'])
    available_map_styles = ["outdoors", "open-street-map", "carto-positron", "carto-darkmatter"]

    with tab1:
        st.write('### Sampling Sites & GBIF Occurrence Validation')
        col1, col2 ,col3 = st.columns(3)
        with col1:
            map_style = st.selectbox(label='Select Map Style:', options=available_map_styles, index=2, key='map_style')
            map_save = st.selectbox(label='Save Map as PDF and HTML:', options=['Yes', 'No'], index=1, key='map_save')
        with col2:
            map_color = st.selectbox(label='Select Color Mode:', options=['Color Scale', 'Color Sequence', 'Single Color'], index=2, key='map_color')
            map_groups = st.selectbox(label='Select Color Group:', options=['Samples'] + available_metadata, key='map_groups')
        with col3:
            sample_radius = st.number_input(label='Select Sample Radius (km):', value=20, min_value=0, max_value=1000, key='sample_radius')
            map_zoom = st.number_input(label='Select Map Zoom:', value=6, min_value=1, max_value=15, key='map_zoom')
        sample_map()
        st.caption('The GBIF validation queries GBIF for every species and site and can take a while.')
        if st.button(f"🔄 Run GBIF Occurrence Validation", type='primary', width='stretch'):
            gbif_occurrence_validation()

    with tab2:
        st.write('### Taxon Distribution Maps')
        col1, col2 ,col3 = st.columns(3)
        with col1:
            distmap_style = st.selectbox(label='Select Map Style:', options=available_map_styles, index=2, key='distmap_style')
            distmap_save = st.selectbox(label='Save Map as PDF and HTML:', options=['Yes', 'No'], index=1, key='distmap_save')
        with col2:
            distmap_level = st.selectbox(label='Select Taxonomic Level:', options=st.session_state['taxa_cols'], index=len(st.session_state['taxa_cols'])-1, key='distmap_level')
            available_taxa = sorted([i for i in st.session_state['df_taxon_table'][distmap_level].unique() if i != ''], key=str)
            distmap_taxon = st.selectbox(label='Select Taxon:', options=available_taxa, key='distmap_taxon')
        with col3:
            distmap_measure = st.selectbox(label='Select Measure:', options=['Rel. Reads', st.session_state['TTT_hash']], key='distmap_measure')
            distmap_zoom = st.number_input(label='Select Map Zoom:', value=6, min_value=1, max_value=15, key='distmap_zoom')
        if distmap_taxon is not None:
            taxon_distribution_map()

########################################################################################################################
# GBIF Modules
def page_gbif():
    st.title('🌿 GBIF')
    st.markdown(
        "Integrate your metabarcoding dataset with GBIF: convert GBIF occurrence downloads to Taxon Tables, "
        "enrich your Taxon Table with GBIF species data, and prepare data for submission to GBIF.")
    if not table_loaded():
        return

    tab1, tab2, tab3 = st.tabs(['Convert GBIF Occurrences', 'GBIF Validation', 'GBIF Upload (MDT)'])

    with tab1:
        st.write('### GBIF Occurrence Data Conversion')
        st.info("Download GBIF occurrence data and convert them to a TTT Taxon Table.")
        col1, col2, col3 = st.columns(3)
        with col1:
            st.write('1) Retrieve the dataset of interest from GBIF and download your records as .csv file.')
            if st.button("Download GBIF occurrence data (Example)", width='stretch'):
                webbrowser.open('https://www.gbif.org/occurrence/search?occurrenceStatus=PRESENT&geometry=POLYGON%28%2813.5633+48.97004%2C13.5591+48.9676%2C13.55214+48.96466%2C13.54764+48.96293%2C13.5446+48.95825%2C13.55295+48.94745%2C13.56053+48.9419%2C13.56782+48.94147%2C13.57033+48.94265%2C13.57212+48.94557%2C13.57271+48.9496%2C13.57824+48.95062%2C13.58114+48.94717%2C13.58416+48.94547%2C13.592+48.94515%2C13.59496+48.94739%2C13.58824+48.95398%2C13.58868+48.95715%2C13.59161+48.96027%2C13.59027+48.9628%2C13.58718+48.96537%2C13.58492+48.96796%2C13.58037+48.97015%2C13.57716+48.97003%2C13.57505+48.96635%2C13.57143+48.96547%2C13.56767+48.9672%2C13.56543+48.96902%2C13.5633+48.97004%29%29&taxonKey=V2')
            st.write('Download -> Simple occurrence data -> Catalogue of Life (Taxonomic reference) -> Create download')
        with col2:
            st.write('2) Select your local GBIF occurrence data (.csv file).')
            gbif_csv = st.file_uploader('GBIF occurrence data (.csv)', key='GBIF_csv', label_visibility='collapsed')
        with col3:
            st.write('3) Convert the GBIF occurrence data to the taxon table format.')
            GBIF_sample_options = ['year', 'month', 'countryCode', 'locality', 'locality+eventDate', 'locality+month', 'locality+year']
            sample_def = st.selectbox('Select Sample Format:', GBIF_sample_options, key='GBIF_sample_options_selection')
            gbif_table_name = st.text_input('Table Name:', 'GBIF occurrences', key='gbif_table_name')
        if st.button("🔄 Convert GBIF Data to TTT", type='primary', width='stretch'):
            if gbif_csv:
                GBIF_csv_df = pd.read_csv(gbif_csv, sep='\t', low_memory=False).fillna('')
                convert_gbif_to_TTT(GBIF_csv_df, gbif_table_name, sample_def)
            else:
                st.warning('Please provide a GBIF .csv file!')

    with tab2:
        st.write('### GBIF Validation (as in APSCALE-blast)')
        st.caption('Step 1: synonyms are replaced by their accepted name (F8). Step 2 (optional): habitats are downloaded (freshwater, marine, terrestrial). '
                   'Step 3 (optional): species assignments are checked against GBIF occurrences in a region: '
                   'F5 = most abundant of ambiguous taxa, F6 = no occurrence in the region (species removed), F7 = replaced by the most abundant species of the genus. '
                   'A new Taxon Table is created (suffix "_gbif"). Requires internet.')
        col1, col2, col3 = st.columns(3)
        with col1:
            gbif_val_region = st.selectbox(label='Occurrence Validation Region:', options=['None (synonyms only)', 'Continent', 'Countries', 'Lat/Lon + radius'], key='gbif_val_region')
            if gbif_val_region == 'Continent':
                st.selectbox(label='Continent:', options=['Europe', 'Africa', 'Asia', 'North America', 'South America', 'Oceania', 'Antarctica'], key='gbif_val_continent')
            elif gbif_val_region == 'Countries':
                st.text_input(label='Country codes (comma separated):', value='DE', key='gbif_val_countries', help='ISO 3166 alpha-2 codes, e.g. "DE, FR, LU".')
            elif gbif_val_region == 'Lat/Lon + radius':
                # default: centre of the sampling sites (if GPS coordinates are in the Metadata Table)
                df_metadata_table = st.session_state['df_metadata_table']
                lat_default, lon_default = 50.0, 8.0
                if 'Latitude' in df_metadata_table.columns and 'Longitude' in df_metadata_table.columns:
                    lats = pd.to_numeric(df_metadata_table['Latitude'], errors='coerce').dropna()
                    lons = pd.to_numeric(df_metadata_table['Longitude'], errors='coerce').dropna()
                    if len(lats) > 0 and len(lons) > 0:
                        lat_default, lon_default = round(float(lats.mean()), 4), round(float(lons.mean()), 4)
                c1, c2, c3 = st.columns(3)
                with c1:
                    st.number_input(label='Latitude:', value=lat_default, format='%.4f', key='gbif_val_lat')
                with c2:
                    st.number_input(label='Longitude:', value=lon_default, format='%.4f', key='gbif_val_lon')
                with c3:
                    st.number_input(label='Radius (km):', min_value=1, max_value=5000, value=50, key='gbif_val_radius')
                st.caption('Default: centre of your sampling sites (Metadata Table).')
        with col2:
            st.number_input(label='Similarity Threshold (%):', min_value=0.0, max_value=100.0, value=97.0, step=0.5, key='gbif_val_similarity',
                            help='Only assignments with at least this similarity are validated.')
            st.checkbox(label='F7: replace species without occurrences by the most abundant species of the genus', value=False, key='gbif_val_flag7',
                        disabled=gbif_val_region == 'None (synonyms only)')
        with col3:
            st.checkbox(label='Download habitats (freshwater, marine, terrestrial)', value=True, key='gbif_val_habitat')
        if st.button("🔄 Run GBIF Validation", type='primary', width='stretch'):
            gbif_validation()

    with tab3:
        st.write('### GBIF Metabarcoding Data Toolkit')
        col1, col2, col3 = st.columns(3)
        with col1:
            gbif_target_gene = st.text_input('Target Gene:', value='', key='gbif_target_gene')
            gbif_date = st.selectbox(label='Select Collection Date Column from Metadata:', options=['None'] + available_metadata, key='gbif_date')
        with col2:
            gbif_fwd_primer_name = st.text_input('Forward Primer Name:', value='', key='gbif_fwd_primer_name')
            gbif_fwd_primer_seq = st.text_input('Forward Primer Seq:', value='', key='gbif_fwd_primer_seq')
            gbif_lat = st.selectbox(label='Select Latitude Column from Metadata:', options=['None'] + available_metadata, key='gbif_lat')
        with col3:
            gbif_rvs_primer = st.text_input('Reverse Primer Name:', value='', key='gbif_rvs_primer_name')
            gbif_rvs_primer_seq = st.text_input('Reverse Primer Seq:', value='', key='gbif_rvs_primer_seq')
            gbif_lon = st.selectbox(label='Select Longitude Column from Metadata:', options=['None'] + available_metadata, key='gbif_lon')

        with st.expander('📋 Dataset Requirements (please read first)', expanded=True):
            st.markdown("""
            Please ensure that the following conditions apply to your dataset before proceeding:
            - ✅ **DNA metabarcoding data**: The dataset originates from a DNA metabarcoding study.
            - ✅ **Data sharing permission**: You have permission to share and process the dataset.
            - ✅ **OTU/ASV table available**: The dataset contains an OTU/ASV table with associated taxonomy and sample metadata.
            - ✅ **Sequences available**: OTU/ASV sequences are available and can be included.
            - ✅ **Read counts included**: The OTU table contains the number of **sequence reads per OTU/ASV and sample**.
            - ✅ **Essential metadata available**: Metadata such as **sampling location, date, or environmental context** is provided.
            #### 🧹 Data Cleaning Requirements
            To ensure reliable downstream analyses, confirm the following:
            - ⚠️ **Controls are identified**: Non-sample entries (e.g., **negative controls, PCR blanks, positive controls**) are clearly identified and can be excluded, for example by removing them from the **Samples table**.
            - ⚠️ **Contaminants are removed**: Contaminant or unreliable detections (**OTUs/species/taxa**) are identified and can be excluded, for example by removing them from the **Taxonomy table**.
            """)
        gbif_dataset_requirements = st.checkbox(label='**I have read the dataset requirements**.', value=False, key='gbif_dataset_requirements')

        col1, col2 = st.columns(2)
        with col1:
            if st.button("🔄 Convert Taxon Table to GBIF Upload", type='primary', width='stretch', disabled=not gbif_dataset_requirements):
                gbif_upload_conversion()
        with col2:
            if st.button(label='🔗 GBIF Metabarcoding Data Toolkit (Test Environment)', width='stretch'):
                webbrowser.open('https://mdt.gbif-test.org/dataset/new')

########################################################################################################################
# Ecological Status Classes
def page_ecological_status():
    st.title('🟢 Ecological Status Classes')
    st.markdown(
        "Calculate ecological status indices for freshwater ecosystems: the **European Fish Index (EFI)**, the **Diathor** diatom indices, "
        "and convert your Taxon Table to the **Perlodes** input format.")
    if not table_loaded():
        return

    tab1, tab2, tab3 = st.tabs(['European Fish Index (EFI)', 'Diathor', 'Perlodes'])

    with tab1:
        st.write('### European Fish Index Calculation')
        st.caption('Requires R. If the EFI metadata columns are missing, they are added to your Metadata Table first – fill them out and reload the table.')
        col1, col2, col3 = st.columns(3)
        with col1:
            efi_measure = st.selectbox(label='Select Diversity Measure:', options=['Presence/Absence', 'Rel. Reads', f'{TTT_hash[:-1]} Diversity'], key='efi_measure')
        with col2:
            efi_placeholder = st.selectbox(label='Add Placeholder Data:', options=['Yes', 'No'], key='efi_placeholder')
        with col3:
            st.write('')
            efi_info = st.toggle(label='Learn More About the EFI', key="efi_info")
        if efi_info == True:
            efi_table = path_to_ttt / 'WFD_conversion' / 'efi_table.xlsx'
            st.write('Table 1: Accepted variables for EFI calculation.')
            st.dataframe(pd.read_excel(efi_table, sheet_name='Sheet1').fillna(''), hide_index=True)
            st.write('Table 2: Available ecoregions for EFI calculation.')
            st.dataframe(pd.read_excel(efi_table, sheet_name='Sheet2').fillna(''), hide_index=True)
            efi_map = path_to_ttt / 'WFD_conversion' / 'efi_ecoregions.png'
            if efi_map.exists():
                st.image(str(efi_map), caption='EFI ecoregions')
        if st.button(f"🔄 Calculate EFI", type='primary', width='stretch'):
            calculate_efi_index()

    with tab2:
        st.write('### Diathor Index Calculation')
        st.caption('Requires R and the diathor package. Progress is printed to the terminal.')
        diathor_measure = st.selectbox(label='Select Diversity Measure:', options=['Presence/Absence', 'Rel. Reads', f'{TTT_hash[:-1]} Diversity'], key='diathor_measure')
        if st.button(f"🔄 Calculate Diathor Index", type='primary', width='stretch'):
            calculate_diathor_index()

    with tab3:
        st.write('### Perlodes Conversion')
        st.caption('If the Perlodes metadata columns are missing, they are added to your Metadata Table first – fill them out and reload the table.')
        col1, col2 = st.columns([3,6])
        with col1:
            perlodes_measure = st.selectbox(label='Select Diversity Measure:', options=['Presence/Absence', 'Rel. Reads', f'{TTT_hash[:-1]} Diversity'], key='perlodes_measure')
        with col2:
            st.write('')
            st.write('')
            if st.button("🔗 Perlodes Online Calculation", width='stretch'):
                webbrowser.open('https://gewaesser-bewertung-berechnung.de/index.php/methoden_berechnung.html')
        if st.button(f"🔄 Convert To Perlodes", type='primary', width='stretch'):
            convert_to_perlodes()

        st.write('### Import Perlodes Results')
        st.caption('Drop the Perlodes export file (Excel, sheet "Metrics") here. The selected metrics are added as columns to your Metadata Table '
                   '(matched by sample name; e.g. "- [%] Habitat Pelal" becomes "Perlodes Habitat Pelal [%]").')
        perlodes_file = st.file_uploader('Perlodes export file:', type=['xlsx'], key='perlodes_file')
        if perlodes_file is not None:
            try:
                available_metrics = pd.read_excel(perlodes_file, sheet_name='Metrics')['Metric-Bezeichnung'].dropna().astype(str).unique().tolist()
            except Exception:
                available_metrics = []
                st.error('This is not a Perlodes export file (sheet "Metrics" with the column "Metric-Bezeichnung" is missing).')
            if available_metrics != []:
                perlodes_metrics = st.multiselect('Metrics to add:', options=available_metrics,
                                                  default=[i for i in available_metrics if i in PERLODES_METRICS], key='perlodes_metrics')
                if st.button('📥 Add Perlodes Metrics To Metadata Table', type='primary', width='stretch'):
                    perlodes_file.seek(0)
                    import_perlodes_results(perlodes_file, perlodes_metrics)

########################################################################################################################
# Metadata Comparison
def page_metadata_comparison():
    st.title('📊 Metadata Comparison')
    st.markdown("Plot and compare the columns of your Metadata Table (e.g. Perlodes metrics against the sampling year). "
                "Two columns: box, violin, scatter or bar plot (with Spearman correlation). Three columns: 3D scatter plot.")
    if not table_loaded():
        return
    metadata_columns = st.session_state['df_metadata_table'].columns.tolist()
    if len(metadata_columns) < 2:
        st.warning('Your Metadata Table has no columns to compare yet.')
        return

    col1, col2, col3, col4 = st.columns(4)
    with col1:
        st.selectbox('X-axis:', options=metadata_columns, index=1, key='metacomp_x')
    with col2:
        st.selectbox('Y-axis:', options=metadata_columns, index=min(2, len(metadata_columns)-1), key='metacomp_y')
    with col3:
        z_col = st.selectbox('Z-axis (3D scatter):', options=['None'] + metadata_columns, key='metacomp_z')
    with col4:
        st.selectbox('Display Mode:', options=['Box', 'Violin', 'Scatter', 'Bar'], key='metacomp_mode', disabled=z_col != 'None',
                     help='Box/Violin/Bar: the X-axis values are used as groups (Bar = mean ± SD). With a Z-axis a 3D scatter plot is shown.')
    if st.button('📊 Plot Metadata', type='primary', width='stretch'):
        metadata_comparison()

########################################################################################################################
# Navigation

pages = {
    'Start': [
        st.Page(page_home, title='Home', icon='🏠', url_path='home', default=True),
        st.Page(page_create_taxon_table, title='Create Taxon Table', icon='🧬', url_path='create_taxon_table'),
        st.Page(page_settings, title='Settings', icon='⚙️', url_path='settings'),
    ],
    'Taxon Table': [
        st.Page(page_table_editor, title='Taxon Table Editor', icon='📄', url_path='table_editor'),
        st.Page(page_basic_stats, title='Basic Stats', icon='🖥️', url_path='basic_stats'),
        st.Page(page_table_processing, title='Table Processing', icon='🛠️', url_path='table_processing'),
        st.Page(page_table_conversion, title='Table Conversion', icon='🔁', url_path='table_conversion'),
        st.Page(page_traits, title='Traits', icon='🏷️', url_path='traits'),
    ],
    'Analyses': [
        st.Page(page_read_proportions, title='Read Proportions', icon='📈', url_path='read_proportions'),
        st.Page(page_alpha_diversity, title='Alpha Diversity', icon='🌱', url_path='alpha_diversity'),
        st.Page(page_beta_diversity, title='Beta Diversity', icon='🌎', url_path='beta_diversity'),
        st.Page(page_sample_comparison, title='Sample Comparison', icon='🧪', url_path='sample_comparison'),
        st.Page(page_population_dynamics, title='Population Dynamics', icon='🔍', url_path='population_dynamics'),
        st.Page(page_time_series, title='Time Series', icon='📆', url_path='time_series'),
        st.Page(page_metadata_comparison, title='Metadata Comparison', icon='📊', url_path='metadata_comparison'),
    ],
    'External Data & Indices': [
        st.Page(page_biogeography, title='Biogeography', icon='📍', url_path='biogeography'),
        st.Page(page_gbif, title='GBIF', icon='🌿', url_path='gbif'),
        st.Page(page_ecological_status, title='Ecological Status Classes', icon='🟢', url_path='ecological_status'),
    ],
}

pg = st.navigation(pages, position='sidebar', expanded=True)
pg.run()
