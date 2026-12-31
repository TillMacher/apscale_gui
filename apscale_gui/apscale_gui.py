import os
import shutil
import time
import signal
import codecs
import streamlit as st
from streamlit_file_browser import st_file_browser
import importlib
from update_checker import update_check
from update_checker import UpdateChecker
from pathlib import Path
import glob
import pandas as pd
import subprocess
import multiprocessing
import platform
from ete3 import NCBITaxa
import webbrowser
import importlib.util
import glob, datetime, os
import pandas as pd
import numpy as np
from playwright.sync_api import sync_playwright
import zipfile
import importlib.metadata
import subprocess
import asyncio
import sys
import datetime, sys, getpass, requests_html, duckdb
from tqdm import tqdm
from stqdm import stqdm

# demultiplexer3
from demultiplexer3.create_primerset import create_primerset
from demultiplexer3.create_tagging_scheme import find_file_pairs
from demultiplexer3.pipeline import main as demultiplexing

# Apscale
import apscale.a_create_project as a_create_project
import apscale.b_pe_merging as b_pe_merging
import apscale.c_primer_trimming as c_primer_trimming
import apscale.d_quality_filtering as d_quality_filtering
import apscale.e_dereplication as e_dereplication
import apscale.f_denoising as f_denoising
import apscale.g_swarm_clustering as g_swarm_clustering
import apscale.h_replicate_merging as h_replicate_merging
import apscale.i_nc_removal as i_nc_removal
import apscale.j_generate_read_table as j_generate_read_table


# BOLDigger3
from boldigger3 import id_engine
from boldigger3 import add_metadata
from boldigger3 import select_top_hit
from boldigger3 import download_database
import requests
import re
# Desktop shortcut to start APSCALE-GUI with a double-click (file apscale_shortcut.py in the same folder)
try:
    import apscale_shortcut
except ImportError:
    from apscale_gui import apscale_shortcut


# help texts
n_cores_help = """
    All settings required by Apscale are configured within the project’s settings file. Each processing step has its
    own sheet in the document. The first tab you’ll see when opening the settings file is "0_general_settings". In this
    tab, you can define how many CPU cores Apscale should use for processing. By default, it uses the total number of
    available cores minus two.
  """

compression_level_help = """
    You can also set the gzip compression level here. Apscale compresses all output files to conserve disk space. The
    default compression level is 6, which is suitable for most use cases. If you need to save more space, you can
    increase it to 9—this will produce smaller files but may slow down processing.
  """

b_pe_merging_help = """ 
The first step performed by Apscale is merging paired-end reads using vsearch. The default settings are fairly relaxed
to merge the largest possible portion of reads, as quality filtering is handled in later steps.
                    """

c_primer_trimming_help = """ 
The next step performed by Apscale is primer trimming, which removes the primers used for target amplification since
they do not contain biologically relevant information.
                    """

d_quality_filtering_help = """ 
After primer trimming, Apscale performs quality filtering. This step filters out reads with an expected error higher
than the threshold defined in the settings, as well as sequences whose lengths fall outside the specified target range.
Typically, we use a tolerance of ±10 bases around the target length to allow for some biological variation while
removing artifacts such as primer dimers.
                    """

e_dereplication_help = """ 
Before running the modular workflow, the reads from all samples must be dereplicated. This step does not alter the data
itself but optimizes how it is stored. The output is a FASTA file containing all unique sequences with size annotations (e.g., >seq_1;size=100).
                    """

f_denoising_help = """ 
The denoising module performs sequence denoising using vsearch, processing each sample file individually. Pooling is
intentionally avoided to ensure that the resulting sequences remain independent of the overall dataset size. This
design choice guarantees that previously processed data remains unaffected when new samples are added and the project
is reanalyzed. During denoising, Apscale automatically assigns unique identifiers to each sequence using the SHA3-256
hashing algorithm.
                    """

f_denoising_threshold_help = """ 
Several threshold types are available to control which reads are considered for denoising.  By default, an absolute
threshold is applied (minsize = 4), meaning that only sequences with an abundance of four or more are retained —
effectively removing a substantial amount of low-abundance noise.  Alternatively, a relative threshold can be used to
retain only those sequences that represent a defined percentage of the sample’s total read count (e.g., 0.01%). Since
both absolute and relative thresholds are inherently arbitrary, we introduced a third option in version 4.0.0: power
law–based filtering. Read abundance distributions typically follow a power law, where a few sequences are highly
abundant (true biological signals) and many are rare (a mixture of real low-abundance taxa, sequencing noise, and
PCR artifacts). This filtering method fits a power law model to each sample’s read distribution and sets the threshold
at the point where the observed distribution deviates from the expected power law curve. The underlying assumption is
that this inflection marks a shift in the signal-to-noise ratio, with noise becoming dominant. This approach results
in a data-driven, rather than arbitrary, threshold for denoising.
                    """

g_swarm_clustering_help = """ 
Alternatively, files can be clustered individually using the Swarm algorithm with d=1 and the fastidious option enabled
by default (see https://github.com/torognes/swarm for details). We consider Swarm clustering as an alternative to denoising; when retaining
only the chosen centroid sequences, the results are generally quite similar. Additionally, the output from the
denoising module can be further clustered with Swarm if desired.
                    """

j_generate_read_table_help = """ 
This module generates the read table and performs threshold-based sequence grouping, similar to classical OTU
clustering. Apscale always outputs both sequences (ESVs) and sequence groups (OTUs). The read table is saved in
Parquet format and, if the dataset contains fewer than 1,000,000 distinct sequences, also in Excel format. Additionally,
this module creates a “read data store,” a DuckDB (https://duckdb.org/) database that contains comprehensive
information about sequences, groups, samples, and read counts. The read data store efficiently handles even very
large datasets—potentially billions of sequences—at high speed, without requiring the entire dataset to be loaded into
memory. This makes it especially useful for scaling up analyses.
                    """

def check_package_update_disp(packages):
    for pkg in packages:
        installed_version = importlib.metadata.version(pkg)
        checker = UpdateChecker()
        result = checker.check(package_name=pkg, package_version=installed_version)
        if result:
            print(f'\n{result}\n$ pip install --upgrade {pkg}\n')
            st.sidebar.info(f'{result}\n\n$ pip install --upgrade {pkg}')

def get_package_versions_disp(pkg):
    try:
        version = importlib.metadata.version(pkg)
        return version
    except importlib.metadata.PackageNotFoundError:
        return

def check_dependencies(tools=["cutadapt", "vsearch", "swarm", "blastn"]):
    missing = []
    for tool in tools:
        if shutil.which(tool) is None:
            missing.append(tool)
    if missing:
        missing_tools = ', '.join(missing)
        if len(missing) == 1:
            st.error(f'WARNING: The following tool is missing: **{missing_tools}**')
        else:
            st.error(f'WARNING: The following tools are missing: **{missing_tools}**')
        st.warning('⚠️ Please install all required tools, either manually or by running the [installer](https://github.com/TillMacher/metabarcoding101/raw/main/env_installers.zip) again.')

def check_package_update(package_name):
    # Get the currently installed version
    try:
        installed_version = importlib.metadata.version(package_name)
    except importlib.metadata.PackageNotFoundError:
        print(f"{package_name} is not installed.")
        return

    # Check for updates
    res = update_check(package_name, installed_version)
    return res

# Windows: start command-line programs (e.g. "vsearch --version") without a terminal window popping up
# (happens when the GUI was started without a terminal, e.g. with the desktop shortcut)
NO_WINDOW = subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0

def get_package_versions():
    packages = ["apscale", "apscale_gui", "apscale_blast", "boldigger3", "cutadapt"]

    for pkg in packages:
        try:
            version = importlib.metadata.version(pkg)
            st.write(f"{pkg}: {version}")
        except importlib.metadata.PackageNotFoundError:
            st.write(f"{pkg}: not installed")

    for tool in ['vsearch', 'swarm']:
        try:
            result = subprocess.run([tool, "--version"], capture_output=True, text=True, check=True, creationflags=NO_WINDOW)
            version = result.stderr.strip().split('\n')[0]
            st.write(f"{tool}: {version}")
        except:
            st.write(f"{tool}: not installed")

    try:
        result = subprocess.run(["blastn", "-version"], capture_output=True, text=True, check=True, creationflags=NO_WINDOW)
        version = result.stdout.strip().split('\n')[0]
        st.write(version)
    except:
        st.write(f"blastn: not installed")

def select_folder(start_folder):
    # Open the folder selection window of the computer. Returns the path of the folder ('' if nothing was selected).
    # The window runs as an own small process, because it cannot be opened from inside Streamlit.
    start_folder = str(start_folder) if os.path.isdir(start_folder) else str(Path.home())
    if platform.system() == "Darwin":  # macOS
        cmd = ['osascript', '-e', 'on run argv', '-e', 'tell me to activate',
               '-e', 'POSIX path of (choose folder with prompt "Select your projects folder" default location (POSIX file (item 1 of argv)))',
               '-e', 'end run', start_folder]
    else:  # Windows and Linux
        code = ('import sys, tkinter; from tkinter import filedialog; window = tkinter.Tk(); window.withdraw(); window.attributes("-topmost", True); '
                'print(filedialog.askdirectory(parent=window, title="Select your projects folder", initialdir=sys.argv[1]) or "")')
        cmd = [sys.executable, '-X', 'utf8', '-c', code, start_folder]
    no_window = subprocess.CREATE_NO_WINDOW if platform.system() == "Windows" else 0  # do not show an empty terminal window
    result = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', creationflags=no_window)

    # -128: "Cancel" was clicked (macOS)
    if result.returncode != 0 and '-128' not in result.stderr:
        print(result.stderr)
        st.error('The folder selection could not be opened. Please enter the path in the text field instead.')
    return result.stdout.strip()

def list_folders(folder):
    # All folders in a folder (empty list if the folder cannot be read)
    try:
        return [folder / name for name in sorted(os.listdir(folder)) if not name.startswith('.') and os.path.isdir(folder / name)]
    except OSError:
        return []

def is_apscale_project(folder):
    # APSCALE projects contain "01_raw_data", APSCALE-Nanopore projects contain "1_raw_data"
    return os.path.isdir(folder / '01_raw_data') or os.path.isdir(folder / '1_raw_data')

def find_projects_folder(folder):
    # Users select all kinds of folders: find the projects folder that belongs to the selected folder.
    # Returns a list of possible projects folders and the project that was selected (or None)
    shared_folders = ['APSCALE_databases', 'APSCALE_tagging_schemes', 'APSCALE_primersets']

    # 1) A project, one of the shared folders, "TTT_projects" or a folder inside of them was selected: go up
    for f in [folder, *folder.parents]:
        if is_apscale_project(f):
            return [f.parent], f
        if f.name in shared_folders + ['TTT_projects']:
            folder = f.parent
            break

    # 2) The projects folder itself was selected
    def is_projects_folder(f):
        return f.name == 'APSCALE_projects' or any(os.path.isdir(f / name) for name in shared_folders)
    if is_projects_folder(folder):
        return [folder], None

    # 3) The folder above was selected (e.g. the Desktop): look one level deeper
    subfolders = list_folders(folder)
    candidates = [f for f in subfolders if is_projects_folder(f)]
    if any(is_apscale_project(f) for f in subfolders):
        candidates.append(folder)
    return candidates, None

def use_projects_folder(folder):
    # Use this projects folder, create the shared folders (if they are missing) and remember it for the next start
    folder = Path(folder)
    try:
        for name in ['APSCALE_databases', 'APSCALE_tagging_schemes', 'APSCALE_primersets']:
            os.makedirs(folder / name, exist_ok=True)
        user_data_txt.parent.mkdir(parents=True, exist_ok=True)
        with open(user_data_txt, 'w', encoding='utf-8') as f:
            f.write(str(folder))
    except OSError as error:
        st.error(f'This folder cannot be used, because APSCALE-GUI is not allowed to write files here: "{folder}" ({error})')
        return
    st.session_state['projects_folder'] = str(folder)
    st.session_state['path_to_projects'] = str(folder)
    st.session_state['possible_folders'] = []

def set_projects_folder(folder):
    # A folder was selected or typed in: find out which projects folder is meant
    folder = folder.strip().strip('"\'')
    if folder == '':
        return
    folder = Path(folder).expanduser()
    if folder.is_file():
        folder = folder.parent
    st.session_state['path_to_projects'] = str(folder)
    st.session_state['projects_folder'] = ''
    st.session_state['possible_folders'] = []
    st.session_state['folder_message'] = ''
    if not os.path.isdir(folder):
        return

    possible_folders, project = find_projects_folder(folder)
    if len(possible_folders) == 1:
        use_projects_folder(possible_folders[0])
        if possible_folders[0] != folder:
            st.session_state['folder_message'] = f'You selected "{folder.name}". Your projects folder is "{possible_folders[0].name}", so this one is used.'
    else:
        st.session_state['possible_folders'] = [str(f) for f in possible_folders]

    # A project was selected: make it the active project
    if project is not None:
        if os.path.isdir(project / '1_raw_data'):
            st.session_state['folder_message'] = f'"{project.name}" is an APSCALE-Nanopore project. Please open it with APSCALE-Nanopore.'
        elif '_apscale' not in project.name:
            st.session_state['folder_message'] = f'The project "{project.name}" is not shown, because its name must end with "_apscale". Please rename the folder.'
        else:
            st.session_state['active_project'] = project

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

def collect_primerset_information(primerset_path):
    try:
        general_information = pd.read_excel(
            primerset_path, sheet_name="general_information"
        )
    except (FileNotFoundError, ValueError):
        st.error("❌ Please select a valid primerset file.")
        return None, None, None

    forward_primer = general_information["Forward primer (5' - 3')"].replace(np.nan, "").values[0]
    reverse_primer = general_information["Reverse primer (5' - 3')"].replace(np.nan, "").values[0]

    if not forward_primer or not reverse_primer:
        st.error("❌ The primerset is missing primer information.")
        return None, None, None

    forward_tags = pd.read_excel(
        primerset_path, sheet_name="forward_tags", index_col=0
    ).rename(columns={"name": "name_forward_tag", "sequence": "sequence_forward_tag"})
    reverse_tags = pd.read_excel(
        primerset_path, sheet_name="reverse_tags", index_col=0
    ).rename(columns={"name": "name_reverse_tag", "sequence": "sequence_reverse_tag"})

    tag_information = pd.concat([forward_tags, reverse_tags], axis=1)
    return forward_primer, reverse_primer, tag_information

def create_tagging_scheme(tagging_scheme_name, data_dir, primerset_path, path_to_projects):
    # find fastq.gz file pairs
    all_files = sorted(glob.glob(str(Path(data_dir).joinpath("*.fastq.gz"))))
    file_pairs, singles = find_file_pairs(all_files)

    if singles:
        st.warning("⚠️ Some files could not be paired:")
        for file in singles:
            st.text(file)
        return None

    if not file_pairs:
        st.error("❌ No file pairs were found in the selected folder.")
        return None

    # read primers + tags
    forward_primer, reverse_primer, tag_information = collect_primerset_information(primerset_path)
    if forward_primer is None:
        return None

    st.subheader("Primer Information")
    st.write(f"**Forward primer:** {forward_primer}")
    st.write(f"**Reverse primer:** {reverse_primer}")

    # let user select combinations
    st.subheader("Select Primer Tag Combinations")
    st.dataframe(tag_information)

    # Create all possible fwd-rev index combinations
    possible_combinations = [
        f"{i}- {j}" for i in tag_information.index for j in tag_information.index
    ]

    selected = st.multiselect(
        "Choose primer tag combinations (format: fwdIndex-revIndex):",
        options=possible_combinations,
    )

    if not selected:
        st.info("ℹ️ Please select at least one combination to continue.")
        return None

    # convert selection into tuples
    combinations_to_use = []
    for comb in selected:
        fwd_idx, rev_idx = comb.split("-")
        fwd_idx, rev_idx = int(fwd_idx.strip()), int(rev_idx.strip())
        fwd_tag_name = tag_information.loc[fwd_idx, "name_forward_tag"]
        rev_tag_name = tag_information.loc[rev_idx, "name_reverse_tag"]
        combinations_to_use.append((fwd_tag_name, rev_tag_name))

    # build tagging scheme dataframe
    file_pair_names = [(pair[0].name, pair[1].name) for pair in file_pairs]
    file_data = [(file_pair + file_pair_name) for file_pair, file_pair_name in zip(file_pairs, file_pair_names)]

    tagging_scheme = pd.DataFrame(
        file_data,
        columns=["forward file path", "reverse file path", "forward file name", "reverse file name"],
    )

    primer_columns = ["{}-{}".format(tag_fwd, tag_rev) for tag_fwd, tag_rev in combinations_to_use]
    primer_columns = pd.DataFrame([], columns=primer_columns)
    tagging_scheme = pd.concat([tagging_scheme, primer_columns], axis=1)

    # save
    savepath = Path(path_to_projects / 'APSCALE_tagging_schemes' / f"{tagging_scheme_name}_tagging_scheme.xlsx")

    if st.button('Save tagging scheme'):
        tagging_scheme.to_excel(savepath, index=False)
        st.success(f"✅ Tagging scheme saved at {savepath}")
        open_file(savepath)
        return savepath

def move_raw_files(project_folder):
    # move raw files from "data" to "processed" folder
    # this indicates that samples were processed
    raw_data_folder_data = project_folder / '01_raw_data' / 'data'
    raw_data_folder_processed = project_folder / '01_raw_data' / 'processed'
    os.makedirs(raw_data_folder_processed, exist_ok=True)

    # Iterate over FASTQ files
    for file in raw_data_folder_data.glob("*.fastq.gz"):
        new_file = raw_data_folder_processed / file.name
        shutil.move(str(file), str(new_file))
        print(f'Moved {file.name}.')

def check_fq_files(project_folder):
    path_to_data = project_folder / '01_raw_data' / 'data'
    fq_files_raw_data = sorted(path_to_data.glob("*.fq.gz"))
    path_to_data = project_folder / '02_demultiplexing' / 'data'
    fq_files_demultiplexed_data = sorted(path_to_data.glob("*.fq.gz"))
    all_fq_files = fq_files_raw_data + fq_files_demultiplexed_data

    if len(all_fq_files) != 0:
        st.warning(
            f'Found {len(all_fq_files)} file(s) ending in ".fq.gz" '
            f'({len(fq_files_raw_data)} in 01_raw_data, '
            f'{len(fq_files_demultiplexed_data)} in 02_demultiplexing). '
            'The pipeline only recognises ".fastq.gz", so these files must be renamed before you continue.'
        )

        with st.expander('Show affected files'):
            for file in all_fq_files:
                st.write(f'{file.parent.parent.name}/{file.name}')

        if st.button('Rename all to ".fastq.gz"', width='stretch'):
            for file in all_fq_files:
                new_file = file.with_name(file.name.replace(".fq.gz", ".fastq.gz"))
                shutil.move(str(file), str(new_file))
            st.success(f'Renamed {len(all_fq_files)} file(s). You can now continue.')
            st.rerun()

def find_raw_data_samples(input_folder, grouping):
    # Collect all .fq.gz / .fastq.gz files (also in sub-folders)
    fastq_files = sorted([f for f in Path(input_folder).rglob('*') if f.is_file() and f.name.endswith(('.fq.gz', '.fastq.gz')) and not f.name.startswith('.')])

    samples = {}   # sample name -> forward files, reverse files, folders
    singles = []   # files without a matching partner
    for folder in sorted(set([f.parent for f in fastq_files])):
        # Find the file pairs within each folder (e.g. Sample_1a_1.fq.gz + Sample_1a_2.fq.gz)
        folder_files = [f for f in fastq_files if f.parent == folder]
        pairs, folder_singles = find_file_pairs(folder_files)
        singles += folder_singles

        for pair in pairs:
            fwd_file, rvs_file = sorted(pair)  # _1 / _R1 comes first
            if grouping == 'One sample per folder':
                # All pairs in this folder belong to one sample, named after the folder
                sample_name = folder.name
            else:
                # Each pair is a sample: the common part of both file names, without the trailing "_", "_R", ...
                common_prefix = os.path.commonprefix([fwd_file.name, rvs_file.name])
                sample_name = re.sub(r'[_\-.]?R?$', '', common_prefix)

            if sample_name not in samples:
                samples[sample_name] = {'R1': [], 'R2': [], 'folders': set()}
            samples[sample_name]['R1'].append(fwd_file)
            samples[sample_name]['R2'].append(rvs_file)
            samples[sample_name]['folders'].add(folder)

    return samples, singles, len(fastq_files)

def merge_fastq_gz(files, output_file):
    # .gz files can simply be written one after another into one file
    with open(output_file, 'wb') as w:
        for f in files:
            with open(f, 'rb') as r:
                shutil.copyfileobj(r, w)

def read_settings_file(settings_xlsx, settings_dfs):
    for sheet_name, df in settings_dfs.items():
        for col in df.columns:
            if len(df[col]) == 1 and pd.notna(df[col].iloc[0]):
                val = df[col].iloc[0]
                # Convert boolean-like strings to actual bool
                if isinstance(val, str) and val.lower() in [True, False]:
                    val = val.lower() == 'true'
                else:
                    # Everything else -> string
                    val = str(val)
                st.session_state[col] = val
            else:
                # Multiple values: replace NaN with '' and convert all to strings
                st.session_state[col] = df[col].fillna('').astype(str).tolist()

def update_settings_file(settings_xlsx, settings_dfs):
    # Create a dict to hold updated DataFrames
    updated_dfs = {}

    for sheet_name, df in settings_dfs.items():
        # Make a copy
        sub_df = df.copy()

        # Update each column if it exists in session_state
        for col in sub_df.columns:
            if col in st.session_state:
                if st.session_state['run_apscale_mode'] == 'Run apscale (basic mode)' and col in ['perform nc removal', 'perform replicate merging']:
                    sub_df[col] = False
                else:
                    sub_df[col] = st.session_state[col]

        # Store updated DataFrame
        updated_dfs[sheet_name] = sub_df

    # Write all sheets back to Excel
    with pd.ExcelWriter(settings_xlsx, engine='openpyxl') as writer:
        for sheet_name, df in updated_dfs.items():
            df.to_excel(writer, sheet_name=sheet_name, index=False)

    st.success(f"Settings updated and saved to {settings_xlsx}")

apscale_module_files = {'PE-merging': 'b_pe_merging', 'Primer-trimming': 'c_primer_trimming', 'Quality-filtering': 'd_quality_filtering',
                        'Dereplication': 'e_dereplication', 'Denoising': 'f_denoising', 'SWARM clustering': 'g_swarm_clustering',
                        'Replicate merging': 'h_replicate_merging', 'NC removal': 'i_nc_removal', 'Generate read table': 'j_generate_read_table'}

def run_apscale(task, project_folder, modules_to_run):
    # Modules to run
    if modules_to_run != []:
        modules = modules_to_run
    elif task == "Run apscale (basic mode)":
        modules = ['PE-merging', 'Primer-trimming', 'Quality-filtering', 'Dereplication', 'Denoising', 'SWARM clustering', 'Generate read table']
    elif task == "Run apscale (complete mode)":
        modules = list(apscale_module_files.keys())
    else:
        modules = [task]

    # The modules are run one after another in a separate Python process (in the background)
    code = 'from pathlib import Path\n'
    for module in modules:
        file = apscale_module_files[module]
        code += f'import apscale.{file}\napscale.{file}.main(Path({str(project_folder)!r}))\n'
    code += "print('Finished apscale analysis!')\n"
    run_with_output('APSCALE', [sys.executable, '-c', code])

def run_apscale_blast(project_folder, available_fasta_files, available_databases):
    # APSCALE-blast is run with its command line interface, so the GUI uses exactly the same options
    # (thresholds, filter modes, re-BLAST, report) as "apscale_blast -h"
    database = available_databases[st.session_state['database']]
    query_fasta = available_fasta_files[st.session_state['query_fasta']]
    output_folder = project_folder / '11_read_table' / 'data' / f'blastn_{query_fasta.name.replace(".fasta", "")}'

    if ' ' in str(database):
        st.error(
            "Invalid database path: it contains spaces.\n"
            "blastn cannot handle paths with whitespace.\n"
            "Please choose a path without spaces and try again.")
        return

    cmd = [sys.executable, '-m', 'apscale_blast',
           '-db', str(database),
           '-q', str(query_fasta),
           '-o', str(output_folder),
           '-n_cores', str(st.session_state['n_cores']),
           '-task', st.session_state['task'],
           '-subset_size', str(st.session_state['subset_size']),
           '-max_target_seqs', str(st.session_state['max_target_seqs']),
           '-filter', st.session_state['filter_mode'],
           '-rating_range', str(st.session_state['rating_range']),
           '-sim_range', str(st.session_state['sim_range']),
           '-min_coverage', str(st.session_state['min_coverage'])]

    # Masking is enabled by default, "-masking" disables it
    if st.session_state['masking'] == False:
        cmd += ['-masking']

    # Thresholds: own values, or the thresholds of db_thresholds.xlsx (all taxa or taxon-specific)
    if st.session_state['blast_thresholds_choice'] == 'Custom thresholds':
        cmd += ['-thresholds', st.session_state['custom_thresholds']]
    else:
        cmd += ['-threshold_level', st.session_state['threshold_level']]

    # Re-BLAST of low-similarity sequences against a second database
    if st.session_state['use_reblast'] == True and st.session_state.get('reblast_database') in available_databases:
        cmd += ['-db2', str(available_databases[st.session_state['reblast_database']]),
                '-reblast_sim', str(st.session_state['reblast_sim'])]

    print(' '.join(cmd))
    run_with_output('APSCALE-blast', cmd)

def run_update_taxids():
    st.info("Updating NCBI taxonomy database...")
    ncbi = NCBITaxa()
    ncbi.update_taxonomy_database()
    st.success("Taxonomy database updated successfully.")
    if Path('./taxdump.tar.gz').exists():
        os.remove('./taxdump.tar.gz')
        st.info('Removed taxdmup.tar.gz')

def unzip_and_remove(zip_path, extract_to=None):
    zip_path = Path(zip_path)
    if extract_to is None:
        extract_to = zip_path.with_suffix("")  # folder named after zip
    extract_to = Path(extract_to)
    extract_to.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zip_path, 'r') as zip_ref:
        zip_ref.extractall(extract_to)

    # remove the zip after extraction
    zip_path.unlink()

    print(f"Extracted to {extract_to} and removed {zip_path.name}")
    return extract_to

def flatten_zip_files(output_dir):
    output_dir = Path(output_dir)
    # Find all .zip files inside subfolders
    zip_files = list(output_dir.rglob("*.zip"))

    for zip_file in zip_files:
        target = output_dir / zip_file.name
        # Move to output_dir, overwrite if exists
        shutil.move(str(zip_file), str(target))
        print(f"Moved {zip_file} -> {target}")

    # Optional: clean up empty subfolders
    for folder in sorted(output_dir.rglob("*"), reverse=True):
        if folder.is_dir() and not any(folder.iterdir()):
            folder.rmdir()
            print(f"Removed empty folder {folder}")

if sys.platform.startswith("win"):
    asyncio.set_event_loop_policy(asyncio.WindowsProactorEventLoopPolicy())

def download_seafile_zip(public_url, output_dir="downloads"):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    st.info("Downloading all latest database ZIP files. This may take a few minutes…")

    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        page = browser.new_page()
        page.goto(public_url)

        # Trigger the download inside the expect_download block
        with page.expect_download() as download_info:
            page.click("button:has-text('ZIP')")
        download = download_info.value

        # Save the downloaded file
        download_zip = output_dir / download.suggested_filename
        download.save_as(str(download_zip))
        st.success(f"Saved {download.suggested_filename}")
        browser.close()

    st.info('Extracting databases.')
    if download_zip.exists():
        unzip_and_remove(download_zip)
        flatten_zip_files(output_dir)

        all_zip_files = list(output_dir.glob("*.zip"))
        for zip_file in all_zip_files:
            unzip_and_remove(zip_file)

    st.success(f"Finished the extraction of {len(list(output_dir.glob('*')))} databases!")

class DownloadProgressBar(tqdm):
    def update_to(self, b=1, bsize=1, tsize=None):
        if tsize is not None:
            self.total = tsize
        self.update(b * bsize - self.n)

def run_boldigger3_db_download(output_dir, user_name, password):

    """Download the latest BOLD public database and save it as a DuckDB file.

    Logs into BOLD Systems, checks whether the local database is already up to
    date, and if not, downloads the latest Parquet release and converts it to
    DuckDB format.

    Args:
        output_file: Full path (including filename) for the output .ddb file.
        user_name: BOLD Systems username.
        password: BOLD Systems password.
    """

    # --- Login ---
    data = {
        "name": user_name,
        "password": password,
        "destination": "MAS_Management_UserConsole",
        "loginType": "",
    }

    session = requests_html.HTMLSession()
    session.post("https://bench.boldsystems.org/index.php/Login", data=data)

    r = session.get("https://bench.boldsystems.org/index.php/datapackages/Latest")
    log_out_text = r.html.find(".site-navigation > li:nth-child(4) > a:nth-child(1)")[0].text

    if log_out_text != "Log out":
        print(f"{datetime.datetime.now():%H:%M:%S}: Login failed, please check credentials.")
        return

    st.write(f"{datetime.datetime.now():%H:%M:%S}: Login successful, checking database status.")

    # --- Check DB status ---
    r = session.get("https://bench.boldsystems.org/index.php/datapackages/Latest")
    button = r.html.find(
        "div.row:nth-child(5) > div:nth-child(1) > table:nth-child(3) > tbody:nth-child(1) > tr:nth-child(4) > td:nth-child(2) > button:nth-child(1)"
    )
    package_id = button[0].attrs["data-package-id"]
    data_url = button[0].attrs["data-url"]

    parquet_path = output_dir / f"{package_id}.parquet"
    database_path = output_dir / f"{package_id}.duckdb"

    if database_path.is_file():
        st.info(f"{datetime.datetime.now():%H:%M:%S}: Database is up to date.")
        return

    st.write(f"{datetime.datetime.now():%H:%M:%S}: Database does not exist or is outdated.")

    # --- Download and convert ---
    uid = session.get(f"https://bench.boldsystems.org{data_url}")
    uid = uid.text.replace('"', "")
    download_url = f"https://bench.boldsystems.org{data_url}&uid={uid}"

    st.write(f"{datetime.datetime.now():%H:%M:%S}: Downloading latest database from {download_url}.")
    print(f"{datetime.datetime.now():%H:%M:%S}: Downloading latest database from {download_url}.")
    st.write(f"{datetime.datetime.now():%H:%M:%S}: Storing latest database as '{parquet_path}'.")
    print(f"{datetime.datetime.now():%H:%M:%S}: Storing latest database as '{parquet_path}'.")

    progress_bar = st.progress(0.0, text="Downloading public database...")
    status = st.empty()
    with requests.get(download_url, stream=True) as response:
        response.raise_for_status()
        total_size = int(response.headers.get("content-length", 0))
        downloaded = 0
        with open(parquet_path, "wb") as f:
            for chunk in response.iter_content(chunk_size=8192):
                if chunk:
                    f.write(chunk)
                    downloaded += len(chunk)
                    if total_size > 0:
                        progress = min(downloaded / total_size, 1.0)
                        progress_bar.progress(progress)
                        status.text(f"{downloaded / 1024 ** 2:.1f} MB / {total_size / 1024 ** 2:.1f} MB")
    progress_bar.progress(1.0)
    status.text("Download complete.")

    if database_path.is_file():
        database_path.unlink()
        st.write(f"{datetime.datetime.now():%H:%M:%S}: Outdated database successfully removed.")

    if not parquet_path.is_file():
        st.write(f"{datetime.datetime.now():%H:%M:%S}: Could not find '{parquet_path}'.")
        return

    st.write(f"{datetime.datetime.now():%H:%M:%S}: Building new database.")

    with duckdb.connect(database_path) as con:
        con.execute(f"""
            CREATE TABLE bold_public
            AS SELECT
                processid, sex, life_stage, inst,
                "country/ocean", identified_by,
                identification_method, coord, nuc, marker_code
            FROM read_parquet('{parquet_path}')
        """)

    st.success(f"{datetime.datetime.now():%H:%M:%S}: New database saved at {database_path}.")

    if parquet_path.is_file():
        parquet_path.unlink()

def run_boldigger3_identification(available_fasta_files, bold_modes, bold_databases, db_path):

    # only use the threshold provided by the user replace the rest with defaults
    default_thresholds = [97, 95, 90, 85, 75]
    categories = ['bold_species', 'bold_genus', 'bold_family', 'bold_order', 'bold_class']
    user_thresholds = [int(st.session_state[i]) for i in categories]
    thresholds = []
    for i in range(5):
        try:
            thresholds.append(user_thresholds[i])
        except (IndexError, TypeError):
            thresholds.append(default_thresholds[i])

    # add an virtual treshold of 50 to the thresholds list, so hits with only phylum information can be handled
    thresholds.append(50)

    # Collect input values
    query_fasta = Path(str(available_fasta_files[st.session_state['bold_query_fasta']]))
    mode = bold_modes[st.session_state['bold_mode']]
    db = bold_databases[st.session_state['bold_database']]

    # BOLDigger3 runs in a separate Python process (in the background):
    # id engine -> additional data via the metadata -> top hit
    code = ("import sys, asyncio\n"
            "if sys.platform.startswith('win'):\n"
            "    asyncio.set_event_loop_policy(asyncio.WindowsProactorEventLoopPolicy())\n"
            "from pathlib import Path\n"
            "from boldigger3 import id_engine, add_metadata, select_top_hit\n"
            f"query_fasta = Path({str(query_fasta)!r})\n"
            f"id_engine.main(query_fasta, {db!r}, {mode!r})\n"
            f"add_metadata.main(query_fasta, Path({str(db_path)!r}))\n"
            f"select_top_hit.main(query_fasta, {thresholds!r})\n"
            "print('Finished BOLDigger3!')\n")
    run_with_output('BOLDigger3', [sys.executable, '-c', code])

def merge_tables(read_table_path, taxonomy_table_path):
    read_table_path = Path(read_table_path)
    taxonomy_table_path = Path(taxonomy_table_path)
    read_table_df = pd.read_excel(read_table_path).fillna('')
    taxonomy_table_df = pd.read_excel(taxonomy_table_path).fillna('')

    read_hashes = sorted(read_table_df['hash'])
    taxonomy_hashes = sorted(taxonomy_table_df['unique ID'])
    if read_hashes != taxonomy_hashes:
        st.warning('Error: The hashes of the tables do not match!')
        return

    # Merge side by side by matching the hash columns
    merged_df = taxonomy_table_df.merge(
        read_table_df,
        left_on='unique ID',
        right_on='hash',
        how='inner',
        suffixes=('_tax', '_reads')
    )

    # Drop duplicate identifier column (optional)
    merged_df = merged_df.drop(columns=['hash'])
    table_name = read_table_path.stem + '_TTT.xlsx'
    output_folder = read_table_path.parent / 'TTT'
    os.makedirs(output_folder, exist_ok=True)
    output_file = output_folder / table_name

    # Create metadata sheet
    seq_index = read_table_df.columns.tolist().index('sequence')
    samples = read_table_df.columns.tolist()[seq_index+1:]
    metadata_sheet = pd.DataFrame(samples, columns=['Sample'])

    # Rename columns to fit TTT v2
    merged_df = merged_df.rename(columns={'sequence': 'Seq'})
    merged_df = merged_df.rename(columns={'unique ID': 'ID'})

    # Write both sheets into one Excel file
    with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
        merged_df.to_excel(writer, index=False, sheet_name='Taxon Table')
        metadata_sheet.to_excel(writer, index=False, sheet_name='Metadata Table')

    st.success('✅ Tables successfully merged!')

########################################################################################################################
# Page Setup
st.set_page_config(
    page_title="APSCALE-GUI",
    page_icon=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons', 'apscale_gui_icon.png'), # icon of the browser tab
    layout="wide",
    initial_sidebar_state="expanded"
)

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

########################################################################################################################
# Live output: the analyses run as separate programs, their output is shown in the terminal (as before) and in APSCALE-GUI

def add_output(output, text):
    # Collect the output line by line; progress bars (tqdm) overwrite their line with "\r"
    for part in re.split(r'(\r\n|\r|\n)', text):
        if part in ('\n', '\r\n'):
            output['lines'].append('')
            output['carriage_return'] = False
        elif part == '\r':
            output['carriage_return'] = True
        elif part != '':
            if output['carriage_return']:
                output['lines'][-1] = ''
                output['carriage_return'] = False
            output['lines'][-1] += part
    del output['lines'][:-300]  # keep the last 300 lines

def output_progress(line):
    # Progress (0-1) from the last output line: tqdm progress bars ("45%|") or "12/40"
    match = re.search(r'(\d{1,3})%\|', line)
    if match:
        return min(int(match.group(1)), 100) / 100
    match = re.search(r'\b(\d+)\s*/\s*(\d+)\b', line)
    if match and 0 < int(match.group(2)) and int(match.group(1)) <= int(match.group(2)):
        return int(match.group(1)) / int(match.group(2))
    return None

def show_output(output, progress_bar, output_box, finished=False):
    # Progress bar (if the program shows one) and the last 30 lines of the output
    lines = [line for line in output['lines'] if line.strip() != '']
    last_line = lines[-1].strip() if lines else ''
    progress = output_progress(last_line)
    if not finished and progress is not None:
        progress_bar.progress(progress, text=last_line[:150])
    else:
        progress_bar.empty()
    output_box.code('\n'.join(output['lines'][-30:]), language=None)

def stop_program(process):
    # Stop a program incl. all programs it started (e.g. blastn)
    try:
        if os.name == 'nt':
            subprocess.run(['taskkill', '/T', '/F', '/PID', str(process.pid)], capture_output=True, creationflags=NO_WINDOW)
        else:
            os.killpg(process.pid, signal.SIGTERM)
    except Exception:
        process.kill()

def run_with_output(name, cmd):
    # Run a program (e.g. APSCALE-blast) and show its output live in the terminal and in APSCALE-GUI.
    # Returns True if it finished without errors.
    print(f'\n{datetime.datetime.now():%H:%M:%S}: Starting {name}.')
    st.info(f'Running {name}... The output is shown here and in the terminal.')
    progress_bar = st.empty()
    output_box = st.empty()

    env = dict(os.environ, PYTHONUNBUFFERED='1', PYTHONIOENCODING='utf-8')  # live output, also on Windows
    if os.name == 'nt':
        process = subprocess.Popen([str(i) for i in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                                   creationflags=subprocess.CREATE_NO_WINDOW)
    else:
        # own process group, so that stop_program also stops all programs it started
        process = subprocess.Popen([str(i) for i in cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                                   start_new_session=True)

    output = {'lines': [''], 'carriage_return': False}
    decoder = codecs.getincrementaldecoder('utf-8')(errors='replace')
    last_update = 0
    try:
        while True:
            data = os.read(process.stdout.fileno(), 4096)
            if not data:
                break
            text = decoder.decode(data)
            try:
                sys.stdout.write(text)  # terminal (as before)
                sys.stdout.flush()
            except Exception:
                pass  # e.g. characters the terminal cannot show
            add_output(output, text)
            if time.time() - last_update > 0.25:  # update the GUI at most 4 times per second
                show_output(output, progress_bar, output_box)
                last_update = time.time()
        process.wait()
    finally:
        # e.g. "Stop" clicked in the top right corner or APSCALE-GUI closed: stop the program as well
        if process.poll() is None:
            stop_program(process)

    show_output(output, progress_bar, output_box, finished=True)
    if process.returncode == 0:
        st.success(f'Finished {name}!')
        return True
    st.error(f'{name} stopped with an error (see the output above).')
    return False

def refresh_button():
    # Streamlit only looks for new files when the page reloads: this button reloads the page
    if st.button("🔄 Refresh files and folders", key='refresh_button'):
        st.session_state.pop("_last_settings_xlsx", None)
        st.rerun()

def check_path_length(path, limit=255):
    # Windows (without "long paths" enabled) cannot handle paths longer than 260 characters (folders: 248).
    # It then only reports that the file does not exist.
    if os.name != 'nt':
        return
    path = str(Path(path).resolve())
    if len(path) < limit:
        return
    st.error(f'The file path is too long for Windows ({len(path)} characters, the limit is 260):\n\n{path}\n\n'
             'Windows cannot save this file (it only reports that the "file does not exist"). Please:\n'
             '* use a shorter name for the project or the files, or\n'
             '* move the APSCALE_projects folder closer to the drive (e.g. C:\\APSCALE_projects), or\n'
             '* enable long paths in Windows (Registry: LongPathsEnabled = 1) and restart the computer.')
    st.stop()

def project_selected():
    # Pages that need a project show this hint
    if project_folder is not None:
        return True
    st.warning('Please select an APSCALE project in the sidebar first.')
    return False

########################################################################################################################
# Sidebar: Projects folder & Project selection

# These variables are used by all pages
path_to_projects = Path('.')
database_folder = Path('.')
tagging_scheme_folder = Path('.')
primerset_folder = Path('.')
project_folder = None
project_name = ''

with st.sidebar:
    apscale_gui_version = get_package_versions_disp("apscale_gui")
    st.markdown(f"### APSCALE-GUI v{apscale_gui_version}" if apscale_gui_version else "### APSCALE-GUI")
    for message in get_update_messages(["apscale_gui", "apscale", "apscale_blast", "boldigger3"]):
        st.info(message)

    #####################################
    # Projects folder (read user_data.txt)
    script_path = Path(__file__).resolve()
    user_data_txt = script_path.parent / '_user_data' / 'user_data.txt'

    default_value = ""
    if user_data_txt.exists():
        with open(user_data_txt, 'r', encoding='utf-8') as f:
            default_value = f.read().strip()  # strip removes newlines/spaces

    # First start: use the folder of the last time
    if 'projects_folder' not in st.session_state:
        st.session_state['projects_folder'] = ''
        st.session_state['path_to_projects'] = ''
        st.session_state['possible_folders'] = []
        st.session_state['folder_message'] = ''
        set_projects_folder(default_value)

    with st.expander('📂 Projects folder', expanded=st.session_state['projects_folder'] == ''):
        st.button('📂 Select projects folder', width='stretch', on_click=lambda: set_projects_folder(select_folder(st.session_state['path_to_projects'])),
                  help='The folder that contains all your projects, e.g. "APSCALE_projects". It is remembered for the next start.')
        st.text_input('Selected folder (or enter a path):', key='path_to_projects',
                      on_change=lambda: set_projects_folder(st.session_state['path_to_projects']))

    path_to_projects = Path(st.session_state['projects_folder'])
    database_folder = path_to_projects / 'APSCALE_databases'
    tagging_scheme_folder = path_to_projects / 'APSCALE_tagging_schemes'
    primerset_folder = path_to_projects / 'APSCALE_primersets'

    if st.session_state['folder_message'] != '':
        st.info(st.session_state['folder_message'])

    # No projects folder yet: tell the user what to do
    if st.session_state['projects_folder'] == '':
        selected_folder = Path(st.session_state['path_to_projects'])
        if st.session_state['path_to_projects'] == '':
            st.info('👆 Please select the folder for your projects. New here? Select any folder, e.g. your Desktop.')
        elif not os.path.isdir(selected_folder):
            st.error(f'This folder was not found: "{selected_folder}". Was it moved or renamed, or is a drive not connected?')
        elif st.session_state['possible_folders'] != []:
            st.info('There are several projects folders here. Which one do you want to use?')
            for folder in st.session_state['possible_folders']:
                st.button(f'📁 {Path(folder).name}', key=f'use_{folder}', width='stretch', on_click=use_projects_folder, args=[folder])
        else:
            st.info(f'There are no APSCALE projects in "{selected_folder.name or selected_folder}" yet. Do you want to start here?')
            st.button('➕ Create "APSCALE_projects" here', width='stretch', on_click=use_projects_folder, args=[selected_folder / 'APSCALE_projects'])
            st.caption('You already have projects? Then select the folder that contains them.')

    elif not path_to_projects.is_dir():
        st.error(f'The projects folder does not exist anymore: "{path_to_projects}"')

    else:
        if ' ' in str(path_to_projects) or not str(path_to_projects).isascii():
            st.warning('The path of this folder contains spaces or special characters (e.g. ä, é). Some programs, e.g. BLAST, cannot read it. '
                       'If you get errors, move the folder, e.g. to "C:\\APSCALE_projects" (Windows).')

        #####################################
        st.write(""" #### 🗂️ Project """)

        # Collect only folders that contain "_apscale" in their name (but no APSCALE-Nanopore projects)
        apscale_folders = [f for f in path_to_projects.iterdir() if f.is_dir() and "_apscale" in f.name and "_apscale_nanopore" not in f.name]

        if apscale_folders:
            project_folder = st.selectbox(
                "Active project:",
                sorted(apscale_folders, key=lambda p: p.name.lower()),  # sort by name only
                format_func=lambda p: p.name,
                key='active_project'
            )
            project_name = project_folder.name.replace('_apscale', '')
        else:
            st.warning("No APSCALE project folders found here.")

        # Create a new project
        with st.expander('➕ Create new project'):
            st.text_input(label='Name of the new project:', key='new_project_name')
            if st.button('⚙️ Create project', width='stretch'):
                if st.session_state['new_project_name'] != '':
                    a_create_project.create_project(path_to_projects / st.session_state['new_project_name'])
                    st.success('Created new project folder!')
                    st.rerun()
                else:
                    st.error('Please enter a valid project name!')

        if project_folder is not None:
            if st.button('📂 Open project folder', width='stretch'):
                open_folder(project_folder)

    # Quit: stops APSCALE-GUI completely (in its own window, the window is then closed as well)
    st.divider()
    if st.button('⏻ Quit APSCALE-GUI', width='stretch', help='Stops APSCALE-GUI. Running analyses are stopped as well.'):
        st.info('APSCALE-GUI was stopped. You can close this window.')
        time.sleep(1) # time to show the message
        os.kill(os.getpid(), signal.SIGTERM)


########################################################################################################################
# PAGES
########################################################################################################################

########################################################################################################################
# Home
def page_home():
    st.title('🧬 APSCALE-GUI')
    refresh_button()
    st.markdown('Process your DNA metabarcoding raw data from demultiplexing to taxonomic assignment. Use the **pages in the sidebar** to navigate between the steps.')

    check_dependencies()

    if project_folder is not None:
        n_raw = len(glob.glob(str(project_folder / '01_raw_data' / 'data' / '*.fastq.gz')))
        n_demultiplexed = len(glob.glob(str(project_folder / '02_demultiplexing' / 'data' / '*.fastq.gz')))
        n_fasta = len(glob.glob(str(project_folder / '11_read_table' / 'data' / '*.fasta')))
        n_databases = len(glob.glob(str(database_folder / '*')))

        st.write(f"### Active project: {project_folder.name}")
        col1, col2, col3, col4 = st.columns(4)
        col1.metric('Raw files', f'{n_raw:,}')
        col2.metric('Demultiplexed files', f'{n_demultiplexed:,}')
        col3.metric('Read table FASTA files', f'{n_fasta:,}')
        col4.metric('Databases', f'{n_databases:,}')
    else:
        st.info('👈 Start by selecting your projects folder in the sidebar, then select or create a project.')

    st.markdown("""
    #### Workflow
    1. **🔀 Demultiplexing** – demultiplex your raw data (skip this if your data is already demultiplexed).
    2. **🧬 APSCALE** – adjust the settings and run the raw data processing.
    3. **🎯 APSCALE-BLAST** or **🔎 BOLDigger3** – assign taxonomy to your sequences.
    4. **📊 Data Analysis** – continue with the APSCALE analysis module or TaxonTableTools2.
    """)

    st.write(""" #### 🖥️ Desktop Shortcut """)
    st.caption('Creates a shortcut "APSCALE-GUI" on the Desktop (Windows: also in the Start menu, macOS: also in the Applications folder). '
               'Then APSCALE-GUI can be started with a double-click, without a terminal.')
    if st.button('🖥️ Create Desktop Shortcut'):
        try:
            created = apscale_shortcut.create_shortcut()
            st.success('Created: ' + ', '.join(created))
        except Exception as error:
            st.error(f'The shortcut could not be created: {error}')

    ############################################################################################################
    st.divider()
    st.markdown("## 📚 Links and Tutorials")
    col1, col2 = st.columns(2)
    with col1:
        # GitHub Projects
        with st.expander("🔗 GitHub Repositories", expanded=False):
            st.markdown("""
            - [APSCALE](https://github.com/DominikBuchner/apscale)  
            - [APSCALE-blast](https://github.com/TillMacher/apscale_blast)  
            - [APSCALE-GUI](https://github.com/TillMacher/apscale_gui)  
            - [TaxonTableTools2](https://github.com/TillMacher/TaxonTableTools2)  
            - [VSEARCH](https://github.com/torognes/vsearch)
            - [CUTADAPT](https://github.com/marcelm/cutadapt)
            - [SWARM](https://github.com/torognes/swarm)
            - [Demultiplexer3](https://github.com/DominikBuchner/demultiplexer3)  
            """)
        # Tutorials
        with st.expander("🎥 Video Tutorials", expanded=False):
            st.markdown("""
            - [Raw data processing tutorial](https://www.youtube.com/watch?v=SV7EJ1w-0u4&t=27s)  
            - [Installation tutorial](https://www.youtube.com/watch?v=SV7EJ1w-0u4&t=27s)  
            """)
        # Manual
        with st.expander("📖 Documentation", expanded=False):
            st.markdown("""
            - [APSCALE Manual (PDF)](https://github.com/DominikBuchner/apscale/blob/main/manual/apscale_manual.pdf)  
            """)
    with col2:
        # Citations
        with st.expander("📑 Citations", expanded=False):
            st.markdown("""
            
            APSCALE
            - Buchner, D., Macher, T.-H., & Leese, F. (2022). APSCALE: Advanced pipeline for simple yet comprehensive analyses of DNA metabarcoding data. Bioinformatics, btac588. https://doi.org/10.1093/bioinformatics/btac588
            
            CUTADAPT
            - Martin, M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet. Journal, 17(1), Article 1.
            
            VSEARCH
            - Rognes, T., Flouri, T., Nichols, B., Quince, C., & Mahé, F. (2016). VSEARCH: a versatile open source tool for metagenomics. PeerJ, 4, e2584.

            SWARM
            - Mahé, F., Czech, L., Stamatakis, A., Quince, C., de Vargas, C., Dunthorn, M., & Rognes, T. (2021). Swarm v3: Towards tera-scale amplicon clustering. Bioinformatics, 38(1), 267–269. https://doi.org/10.1093/bioinformatics/btab493

            """)
        with st.expander("📦 Package versions", expanded=False):
            get_package_versions()

########################################################################################################################
# Raw Data Preparation
def page_raw_data_preparation():
    st.title('🧩 Raw Data Preparation')
    refresh_button()
    st.markdown(
        "Sequencing data is sometimes split into several files per sample (e.g. `Sample_1a_1.fq.gz`, `Sample_1a_2.fq.gz`, "
        "`Sample_1b_1.fq.gz`, `Sample_1b_2.fq.gz`), often in sub-folders. This tool finds all file pairs, **merges them into one "
        "forward and one reverse file per sample** (`Sample_R1.fastq.gz`, `Sample_R2.fastq.gz`) and writes them into your project. "
        "Your original files are not changed.")
    if not project_selected():
        return

    st.write('#### 1) Input')
    with st.container(border=True):
        input_folder = Path(st.text_input('Path to the folder with your sequencing data (sub-folders are included):', key='prep_input_folder'))
        grouping = st.radio('How are the samples organised?', key='prep_grouping',
                            options=['One sample per folder', 'Each file pair is one sample'],
                            help='"One sample per folder": all files in a folder are merged into one sample, named after the folder '
                                 '(typical for data from sequencing providers).\n\n'
                                 '"Each file pair is one sample": the files are only collected from all sub-folders and renamed '
                                 '(pairs with the same name in different folders are merged).')
        if st.button('🔍 Search files', width='stretch'):
            if input_folder == Path('.') or not input_folder.is_dir():
                st.error('Please enter the path to an existing folder.')
            else:
                st.session_state['prep_results'] = find_raw_data_samples(input_folder, grouping)

    if 'prep_results' not in st.session_state:
        return
    samples, singles, n_files = st.session_state['prep_results']

    st.write('#### 2) Preview')
    st.write(f'Found **{n_files}** files and **{len(samples)}** samples.')
    if singles:
        st.warning(f'{len(singles)} file(s) have no matching partner and are skipped:')
        with st.expander('Show files without partner'):
            for file in singles:
                st.write(str(file))
    if samples == {}:
        st.error('No file pairs found!')
        return

    preview = pd.DataFrame([[name, len(info['R1']), len(info['R2']), len(info['folders']), f'{name}_R1.fastq.gz / {name}_R2.fastq.gz']
                            for name, info in samples.items()],
                           columns=['Sample', 'Forward files', 'Reverse files', 'Folders', 'Output files'])
    st.dataframe(preview, hide_index=True, width='stretch')

    if grouping == 'One sample per folder' and len(samples) == 1 and len(samples[list(samples.keys())[0]]['R1']) > 1:
        st.warning('All files are in one folder and would be merged into ONE sample. '
                   'If the folder contains several samples, please choose "Each file pair is one sample".')
    if grouping == 'One sample per folder' and max([len(info['folders']) for info in samples.values()]) > 1:
        st.warning('Some folders have the same name and are merged into one sample (see column "Folders"). Please check!')

    st.write('#### 3) Merge and copy')
    with st.container(border=True):
        target = st.selectbox('Copy the merged files to:', key='prep_target',
                              options=['02_demultiplexing/data (data is already demultiplexed)', '01_raw_data/data (data still needs to be demultiplexed)'])
        output_folder = project_folder / target.split(' ')[0]
        st.write(f'Output folder: **{output_folder}**')

        existing = [name for name in samples if (output_folder / f'{name}_R1.fastq.gz').exists() or (output_folder / f'{name}_R2.fastq.gz').exists()]
        if existing:
            st.warning(f'{len(existing)} sample(s) already exist in the output folder and will be skipped: {", ".join(existing[:10])}{" ..." if len(existing) > 10 else ""}')

        if st.button('🧩 Merge and copy files', type='primary', width='stretch'):
            os.makedirs(output_folder, exist_ok=True)
            progress = st.progress(0.0, text='Merging files...')
            n_done = 0
            for i, (name, info) in enumerate(samples.items()):
                if name not in existing:
                    merge_fastq_gz(info['R1'], output_folder / f'{name}_R1.fastq.gz')
                    merge_fastq_gz(info['R2'], output_folder / f'{name}_R2.fastq.gz')
                    print(f'{datetime.datetime.now():%H:%M:%S}: {name} ({len(info["R1"])} file pair(s))')
                    n_done += 1
                progress.progress((i + 1) / len(samples), text=f'Merging files... ({name})')
            st.success(f'Finished! {n_done} sample(s) were written to "{output_folder}".')

########################################################################################################################
# Demultiplexing
def page_demultiplexing():
    st.title('🔀 Demultiplexing')
    refresh_button()
    st.markdown(
        "Demultiplex your raw data with **Demultiplexer3**. Raw files are expected in `01_raw_data/data`, "
        "the demultiplexed files are written to `02_demultiplexing/data`. "
        "If your data is already demultiplexed, copy it directly to `02_demultiplexing/data` and continue with **🧬 APSCALE**.")
    if not project_selected():
        return

    # Pre-validate raw data
    check_fq_files(project_folder)

    raw_data = glob.glob(str(project_folder / '01_raw_data' / 'data' / '*.fastq.gz'))
    n_raw_data = len(raw_data)
    if n_raw_data == 0:
        st.info(f'No raw data files to demultiplex in "{project_folder / "01_raw_data" / "data"}".')
        return

    st.success(f"Found {n_raw_data} files for demultiplexing!")

    # Primer sets are stored in the "APSCALE_primersets" folder
    os.makedirs(primerset_folder, exist_ok=True)
    primersets = [f for f in primerset_folder.iterdir() if f.is_file() and "_primerset" in f.name and not f.name.startswith(("~", "."))]

    # Demultiplexer2 stored the primer sets inside the package: offer to copy them to the new folder
    demultiplexer2_spec = importlib.util.find_spec("demultiplexer2")
    if demultiplexer2_spec is not None:
        old_primersets_path = Path(demultiplexer2_spec.origin).parent / "data" / "primersets"
        if old_primersets_path.exists():
            old_primersets = [f for f in old_primersets_path.iterdir() if f.is_file() and "_primerset" in f.name and not (primerset_folder / f.name).exists()]
            if old_primersets:
                st.info(f'Found {len(old_primersets)} primer set(s) from Demultiplexer2 that are not yet in your "APSCALE_primersets" folder.')
                if st.button('📥 Copy primer sets from Demultiplexer2', width='stretch'):
                    for file in old_primersets:
                        shutil.copy(file, primerset_folder / file.name)
                    st.rerun()
    active_tagging_scheme = None

    st.write('#### 1) Primer set')
    with st.container(border=True):
        # Select existing primer set (forget the old selection if it is not in the list anymore, e.g. after creating the first primer set)
        if st.session_state.get("active_primerset") not in primersets:
            st.session_state.pop("active_primerset", None)
        active_primerset = st.selectbox(
            "Select from existing primer sets:",
            sorted(primersets, key=lambda p: p.name.lower()),
            format_func=lambda p: p.name,
            key="active_primerset"
        )
        col1, col2 = st.columns(2)
        with col1:
            if st.button("📄 Open selected primer set", width='stretch'):
                open_file(st.session_state["active_primerset"])
        with col2:
            if st.button('📂 Open primer set folder', width='stretch'):
                open_folder(primerset_folder)

        # Input fields to create new primer set
        with st.expander("➕ Create new primer set"):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input("Primer set name", key="primerset_name")
            with col2:
                st.text_input("Number of primers", key="n_primers")
            if st.button("⚙️ Create primer set", width='stretch'):
                # demultiplexer3 saves the primer set in the current working directory,
                # so we give the full path to save it in the "APSCALE_primersets" folder instead
                new_primerset = primerset_folder / f"{st.session_state['primerset_name']}_primerset.xlsx"
                if new_primerset.exists():
                    st.error('A primer set with this name already exists. Please choose another name.')
                else:
                    create_primerset(str(primerset_folder / st.session_state['primerset_name']), int(st.session_state['n_primers']))
                    open_file(new_primerset)
                    st.rerun()

    if active_primerset:
        st.write('#### 2) Tagging scheme')
        with st.container(border=True):
            # Select existing tagging scheme
            tagging_schemes = [
                f for f in tagging_scheme_folder.iterdir()
                if f.is_file() and "_tagging_scheme" in f.name and not f.name.startswith(".")
            ]
            if st.session_state.get("active_tagging_scheme") not in tagging_schemes:
                st.session_state.pop("active_tagging_scheme", None)
            active_tagging_scheme = st.selectbox(
                "Select from existing tagging schemes:",
                sorted(tagging_schemes, key=lambda p: p.name.lower()),
                format_func=lambda p: p.name,
                key="active_tagging_scheme"
            )

            if st.button("📄 Open selected tagging scheme", width='stretch'):
                open_file(st.session_state["active_tagging_scheme"])
            create_new_tagging_scheme = st.toggle('➕ Create new tagging scheme')
            if create_new_tagging_scheme == True:
                st.text_input(label='Enter name of new tagging scheme name:', key='tagging_scheme_name')
                if st.session_state['tagging_scheme_name'] != '':
                    create_tagging_scheme(
                        st.session_state['tagging_scheme_name'],
                        project_folder / '01_raw_data' / 'data',
                        st.session_state['active_primerset'],
                        path_to_projects
                    )

    if active_primerset and active_tagging_scheme:
        st.write('#### 3) Run Demultiplexer3')
        with st.container(border=True):
            output_dir = project_folder / '02_demultiplexing' / 'data'
            st.write(f"Primer set: **{st.session_state['active_primerset'].name}**")
            st.write(f"Tagging scheme: **{st.session_state['active_tagging_scheme'].name}**")
            st.write(f"Output directory: **{output_dir}**")

            move_files = st.checkbox("Move raw files to 'processed' after demultiplexing?", value=True)
            trim_tags = st.checkbox("Remove tag sequences from the reads?", value=True, help="By default, the tags are removed from the reads.")
            if st.button('🔀 Begin demultiplexing', type='primary', width='stretch'):
                cmd = [sys.executable, '-m', 'demultiplexer3', 'demultiplex',
                       '--primerset_path', st.session_state['active_primerset'],
                       '--tagging_scheme_path', st.session_state['active_tagging_scheme'],
                       '--output_dir', output_dir]
                if trim_tags:
                    cmd += ['--trim']
                if run_with_output('Demultiplexing', cmd) and move_files:
                    move_raw_files(project_folder)
                    st.success('Moved the raw files to "01_raw_data/processed".')

########################################################################################################################
# APSCALE
def page_apscale():
    st.title('🧬 APSCALE')
    refresh_button()
    st.markdown(
        "Adjust the settings of your project and run the raw data processing. "
        "The settings are stored in the project's settings file and are **saved when you start the analysis**.")
    if not project_selected():
        return

    check_dependencies()
    check_fq_files(project_folder)

    demultiplexing_data = glob.glob(str(project_folder / '02_demultiplexing' / 'data' / '*.fastq.gz'))
    n_demultiplexing_data = len(demultiplexing_data)
    if n_demultiplexing_data == 0:
        st.error(f'No input data files were found! Please copy your .fastq.gz files to "{project_folder}/02_demultiplexing/data"')
        return

    st.success(f'Found {n_demultiplexing_data} files to proceed raw data analysis!')

    settings_xlsx = project_folder / f'Settings_{project_name}.xlsx'
    if not settings_xlsx.exists():
        st.warning(f'⚠️ Could not find the settings file: "{settings_xlsx}"')
        return

    # Read Settings file
    settings_dfs = pd.read_excel(settings_xlsx, sheet_name=None)
    # Replace NaN with empty string in all sheets
    for sheet_name, df in settings_dfs.items():
        settings_dfs[sheet_name] = df.fillna('')
    # Streamlit forgets the widget values when you switch pages: then simply read the settings file again
    if st.session_state.get("_last_settings_xlsx") != settings_xlsx or 'maxEE' not in st.session_state:
        st.session_state["_last_settings_xlsx"] = settings_xlsx
        read_settings_file(settings_xlsx, settings_dfs)

    ############################################################################################################
    st.write('#### 1) Settings')
    col_left, col_right = st.columns(2)
    with col_left:
        # General settings
        with st.expander("⚙️ General settings", expanded=False):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='cores to use', key='cores to use', help=n_cores_help)
            with col2:
                st.text_input(label='compression level', key='compression level', help=compression_level_help)
        # PE Merging
        with st.expander("🔗 PE Merging", expanded=False):
            col1, col2, col3 = st.columns(3)
            with col1:
                st.text_input(label='Maximum difference (%)', key='maxdiffpct', help=b_pe_merging_help)
            with col2:
                st.text_input(label='Maximum differences', key='maxdiffs')
            with col3:
                st.text_input(label='Minimum overlap length', key='minovlen')
        # Primer trimming
        with st.expander("🧬 Primer trimming", expanded=True):
            col1, col2, col3 = st.columns(3)
            with col1:
                st.text_input(label="P5 Primer (5' - 3')", key="P5 Primer (5' - 3')", help=c_primer_trimming_help)
            with col2:
                st.text_input(label="P7 Primer (5' - 3')", key="P7 Primer (5' - 3')")
            with col3:
                st.selectbox(label='Anchoring', options=[True, False], key='anchoring')
        # Quality filtering
        with st.expander("📉 Quality filtering", expanded=True):
            col1, col2, col3 = st.columns(3)
            with col1:
                st.text_input(label="Maximum Expected Error", key='maxEE', help=d_quality_filtering_help)
            with col2:
                st.text_input(label="Minimum length", key='min length')
            with col3:
                st.text_input(label="Maximum length", key='max length')
        # Dereplication
        with st.expander("🔁 Dereplication", expanded=False):
            st.text_input(label='Minimum sequence abundance', key='minimum sequence abundance', help=e_dereplication_help)

    with col_right:
        # Denoising
        with st.expander("✨ Denoising", expanded=False):
            col1, col2, col3 = st.columns(3)
            with col1:
                st.selectbox(label='Perform denoising', options=[True, False], key='perform denoising', help=f_denoising_help)
            with col2:
                st.text_input(label='alpha', key='alpha')
            with col3:
                st.selectbox(label='Threshold type', options=['absolute', 'relative', 'power law'], key='threshold type', help=f_denoising_threshold_help)
                if st.session_state['threshold type'] == 'power law':
                    st.info('Power-law provides a data-driven threshold.')
                else:
                    st.text_input(label='Size threshold [absolute nr / %]', key='size threshold [absolute nr / %]')
        # SWARM Clustering
        with st.expander("🐝 SWARM Clustering", expanded=False):
            st.selectbox(label='Perform SWARM clustering', options=[True, False], key='perform swarm clustering', help=g_swarm_clustering_help)
        # Replicate Merging
        with st.expander("🧪 Replicate Merging", expanded=False):
            col1, col2, col3 = st.columns(3)
            with col1:
                st.selectbox(label='Perform replicate merging', options=[True, False], key='perform replicate merging')
            with col2:
                st.text_input(label='Replicate delimiter', key='replicate delimiter')
            with col3:
                st.text_input(label='Minimum replicate presence', key='minimum replicate presence')
        # NC removal
        with st.expander("🚫 NC removal", expanded=False):
            col1, col2 = st.columns(2)
            with col1:
                st.selectbox(label='Negative control removal', options=[True, False], key='perform nc removal')
            with col2:
                st.text_input(label='Negative control prefix', key='negative control prefix')
        # Generate Read Table
        with st.expander("📊 Generate Read Table", expanded=False):
            col1, col2 = st.columns(2)
            with col1:
                st.selectbox(label='Generate read table', options=[True, False], key='generate read table', help=j_generate_read_table_help)
            with col2:
                st.text_input(label='Sequence group threshold', key='sequence group threshold')

    if st.button('📄 Open settings file', width='stretch'):
        open_file(settings_xlsx)

    ############################################################################################################
    st.write('#### 2) Run APSCALE')
    with st.container(border=True):
        options = ['Run apscale (basic mode)', 'Run apscale (complete mode)', 'PE-merging', 'Primer-trimming', 'Quality-filtering', 'Dereplication', 'Denoising', 'SWARM clustering', 'Replicate merging', 'NC removal', 'Generate read table']
        col1, col2 = st.columns(2)
        with col1:
            run_mode = st.selectbox(label='Select module to run', options=options, index=0, key='run_apscale_mode')
        with col2:
            selected_module = False
            modules_to_run = []
            if run_mode not in ['Run apscale (basic mode)', 'Run apscale (complete mode)']:
                selected_module = st.selectbox(label='Select module(s) to run', options=['Run all following modules', 'Run selected module only'], key='run_apscale_mode_continous')
                if selected_module == 'Run all following modules':
                    selected_module_basic = st.selectbox(label='Run in basic mode', options=['Yes', 'No'], key='selected_module_basic')
        if selected_module == 'Run all following modules':
            module_loc = options.index(run_mode)
            modules_to_run = options[module_loc:]
            if selected_module_basic == 'Yes':
                modules_to_run = [i for i in modules_to_run if i not in ['Replicate merging', 'NC removal']]
            modules_disp = ' -> '.join(modules_to_run)
            st.info(f'All following modules will be run:\n\n{modules_disp}')

        if st.session_state["P5 Primer (5' - 3')"] == '' or st.session_state["P7 Primer (5' - 3')"] == '' or st.session_state['min length'] == '' or st.session_state['max length'] =='':
            st.error('Please fill out all required fields!')
        elif float(st.session_state["sequence group threshold"]) >= 1:
            st.error('Please choose a sequence group threshold between 0 and 0.99.\n\nESVs are generated seperately!')
        else:
            if st.session_state['run_apscale_mode'] == 'Run apscale (basic mode)':
                st.info('The "Basic mode" mode skips "Replicate merging" and "NC removal".')
            if st.session_state['run_apscale_mode'] == 'Run apscale (complete mode)':
                st.info('The "Complete mode" runs all modules (except specifically disabled above).')
            if st.button('▶️ Start raw data analysis', type='primary', width='stretch'):
                update_settings_file(settings_xlsx, settings_dfs)
                run_apscale(st.session_state['run_apscale_mode'], project_folder, modules_to_run)

########################################################################################################################
# Database Finder
# Only databases that can be built with the APSCALE-blast Database Creator (apscale_blast dbcreator) are recommended.
# "keywords" are used to find a matching database in the APSCALE_databases folder (folder name contains all keywords).

vertebrate_databases = {
    '12S rRNA': [
        {'database': 'MIDORI2 – srRNA (12S)', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._srRNA_BLAST.fasta', 'keywords': ['midori2', 'srrna'], 'recommended': True,
         'note': 'Curated mitochondrial reference database, best coverage for vertebrate 12S.'},
        {'database': 'BOLD – 12S', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a 12S database)', 'keywords': ['bold', '12s'], 'recommended': False,
         'note': 'Alternative with fewer 12S sequences.'},
    ],
    '16S rRNA': [
        {'database': 'MIDORI2 – lrRNA (16S)', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._lrRNA_BLAST.fasta', 'keywords': ['midori2', 'lrrna'], 'recommended': True,
         'note': 'Curated mitochondrial reference database for 16S.'},
        {'database': 'BOLD – 16S', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a 16S database)', 'keywords': ['bold', '16s'], 'recommended': False,
         'note': 'Alternative with fewer 16S sequences.'},
    ],
    'COI': [
        {'database': 'BOLD – COI', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a COI database)', 'keywords': ['bold', 'coi'], 'recommended': True,
         'note': 'The main DNA barcode reference library for COI.'},
        {'database': 'MIDORI2 – CO1', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._CO1_BLAST.fasta', 'keywords': ['midori2', 'co1'], 'recommended': False,
         'note': 'Alternative based on GenBank sequences.'},
    ],
    'Cytb': [
        {'database': 'MIDORI2 – Cytb', 'source': 'MIDORI2', 'file': 'MIDORI2_UNIQ_NUC_..._Cytb_BLAST.fasta', 'keywords': ['midori2', 'cytb'], 'recommended': True,
         'note': 'Curated mitochondrial reference database for Cytb.'},
        {'database': 'BOLD – CYTB', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a CYTB database)', 'keywords': ['bold', 'cytb'], 'recommended': False,
         'note': 'Alternative with fewer Cytb sequences.'},
    ],
}

invertebrate_databases = {
    'COI': vertebrate_databases['COI'],
    '16S rRNA': vertebrate_databases['16S rRNA'],
    '12S rRNA': [vertebrate_databases['12S rRNA'][0]],
    '18S rRNA': [
        {'database': 'SILVA – SSU', 'source': 'SILVA', 'file': 'SILVA_..._SSURef_tax_silva_trunc.fasta.gz', 'keywords': ['silva'], 'recommended': True,
         'note': 'Comprehensive SSU rRNA database (18S of all eukaryotes).'},
        {'database': 'BOLD – 18S', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates an 18S database)', 'keywords': ['bold', '18s'], 'recommended': False,
         'note': 'Alternative with fewer 18S sequences.'},
    ],
}

silva_18s = {'database': 'SILVA – SSU', 'source': 'SILVA', 'file': 'SILVA_..._SSURef_tax_silva_trunc.fasta.gz', 'keywords': ['silva'], 'recommended': True,
             'note': 'Comprehensive SSU rRNA database (18S of all eukaryotes).'}
pr2_18s = {'database': 'PR2', 'source': 'PR2', 'file': 'pr2_version_..._SSU_UTAX.fasta.gz', 'keywords': ['pr2'], 'recommended': True,
           'note': 'Curated 18S database for protists (incl. diatoms and other algae).'}

database_finder = {
    'Fish': vertebrate_databases,
    'Amphibians': vertebrate_databases,
    'Reptiles': vertebrate_databases,
    'Birds': vertebrate_databases,
    'Mammals': vertebrate_databases,
    'Invertebrates (e.g. insects, macroinvertebrates)': invertebrate_databases,
    'Plants': {
        'rbcL': [
            {'database': 'BOLD – rbcL', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a rbcL database)', 'keywords': ['bold', 'rbcl'], 'recommended': True,
             'note': 'Plant DNA barcode reference library for rbcL.'},
        ],
        'matK': [
            {'database': 'BOLD – matK', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates a matK database)', 'keywords': ['bold', 'matk'], 'recommended': True,
             'note': 'Plant DNA barcode reference library for matK.'},
        ],
        'trnL': [
            {'database': 'trnL', 'source': 'trnL', 'file': 'trnL.fasta.gz', 'keywords': ['trnl'], 'recommended': True,
             'note': 'Chloroplast trnL reference database (CRUX / Anacapa).'},
        ],
        'ITS2': [
            {'database': 'ITS2 (vascular plants)', 'source': 'ITS2', 'file': 'ITS2.fasta.gz', 'keywords': ['its2'], 'recommended': True,
             'note': 'Global ITS2 reference database for vascular plants.'},
            {'database': 'BOLD – ITS', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates an ITS database)', 'keywords': ['bold', 'its'], 'recommended': False,
             'note': 'Alternative (ITS, ITS1 and ITS2 sequences of all groups).'},
        ],
    },
    'Fungi': {
        'ITS (ITS1/ITS2)': [
            {'database': 'UNITE', 'source': 'UNITE', 'file': 'UNITE_sh_general_release_..._all_eukaryotes_....fasta.gz', 'keywords': ['unite'], 'recommended': True,
             'note': 'The reference database for fungal ITS.'},
            {'database': 'BOLD – ITS', 'source': 'BOLDsystems v5', 'file': 'BOLD_Public....parquet (creates an ITS database)', 'keywords': ['bold', 'its'], 'recommended': False,
             'note': 'Alternative with fewer fungal ITS sequences.'},
        ],
        '18S rRNA': [silva_18s, dict(pr2_18s, recommended=False)],
    },
    'Diatoms': {
        'rbcL': [
            {'database': 'Diat.barcode', 'source': 'DiatBarcode', 'file': '..._Diat.barcode_release-version_....xlsx', 'keywords': ['diat'], 'recommended': True,
             'note': 'Curated rbcL reference database for diatoms (freshwater biomonitoring).'},
        ],
        '18S rRNA': [pr2_18s, dict(silva_18s, recommended=False)],
    },
    'Protists': {
        '18S rRNA': [pr2_18s, dict(silva_18s, recommended=False)],
    },
    'Bacteria & Archaea': {
        '16S rRNA': [
            {'database': 'SILVA – SSU', 'source': 'SILVA', 'file': 'SILVA_..._SSURef_tax_silva_trunc.fasta.gz', 'keywords': ['silva'], 'recommended': True,
             'note': 'Comprehensive SSU rRNA database (16S of bacteria and archaea).'},
        ],
    },
    'All eukaryotes (universal 18S)': {
        '18S rRNA': [silva_18s, dict(pr2_18s, recommended=False)],
    },
}

def find_local_databases(keywords):
    # Folders in APSCALE_databases whose name contains all keywords
    if not database_folder.exists():
        return []
    return [f.name for f in database_folder.iterdir() if f.is_dir() and all(k in f.name.lower() for k in keywords)]

def page_database_finder():
    st.title('🧭 Database Finder')
    refresh_button()
    st.markdown(
        "Find a suitable reference database for your **taxonomic group** and **marker**. "
        "Only databases that can be built with the **APSCALE-blast Database Creator** are recommended.")

    other = 'Other'
    col1, col2 = st.columns(2)
    with col1:
        group = st.selectbox('Taxonomic group:', list(database_finder.keys()) + [other], key='finder_group')
    with col2:
        markers = list(database_finder[group].keys()) if group != other else []
        marker = st.selectbox('Marker:', markers + [other], key='finder_marker')

    if group == other or marker == other:
        st.warning(
            'No database from the Database Creator fits this combination. '
            'Please build a **custom database** in the Database Creator ("🧬 Custom APSCALE database") '
            'from your own sequences (.fasta or .xlsx with taxonomy).')
    else:
        st.write(f'#### Databases for {group} – {marker}')
        for entry in database_finder[group][marker]:
            with st.container(border=True):
                label = '✅ Recommended' if entry['recommended'] else '➖ Alternative'
                st.markdown(f"**{entry['database']}** · {label}")
                st.write(entry['note'])
                st.caption(f"Database Creator: \"{entry['source']}\" · input file: {entry['file']}")
                local_databases = find_local_databases(entry['keywords'])
                if local_databases:
                    st.success('Already in your APSCALE_databases folder: ' + ', '.join(local_databases))
                else:
                    st.info('Not found in your APSCALE_databases folder. Download it from the Database Hub (if available) or build it with the Database Creator.')

    st.divider()
    col1, col2 = st.columns(2)
    with col1:
        if st.button('🗃️ Open Database Creator', type='primary', width='stretch'):
            cmd = [sys.executable, '-m', 'apscale_blast', 'dbcreator']
            if sys.platform != "win32":
                subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT, preexec_fn=os.setpgrp)
            else:
                subprocess.Popen(cmd, creationflags=subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP)
            st.success("Database Creator started — it will open in a new browser tab.")
    with col2:
        if st.button('🌐 Open Database Hub', key='finder_hub', width='stretch'):
            webbrowser.open('https://seafile.rlp.net/d/c172d076de1e4c45b594/')

########################################################################################################################
# APSCALE-BLAST
def page_apscale_blast():
    st.title('🎯 APSCALE-BLAST')
    refresh_button()
    st.markdown(
        "Assign taxonomy to the sequences of your read table using **blastn** against a local APSCALE database. "
        "The results (taxonomy table, report and methods text) are written to `11_read_table/data/blastn_...`.")
    if not project_selected():
        return

    # Databases
    available_databases = {Path(i).name: Path(i) for i in glob.glob(str(database_folder / '*')) if Path(i).is_dir()}
    available_fasta_files = {Path(i).name:Path(i) for i in glob.glob(str(project_folder / '11_read_table' / 'data' / '*.fasta'))}

    with st.expander(f'🗄️ APSCALE databases ({len(available_databases)} available)', expanded=available_databases == {}):
        col1, col2, col3 = st.columns(3)
        with col1:
            if st.button('🌐 Open Database Hub', width='stretch'):
                webbrowser.open('https://seafile.rlp.net/d/c172d076de1e4c45b594/')
        with col2:
            if st.button('📥 Download All Latest Databases', width='stretch'):
                public_url = 'https://seafile.rlp.net/d/c172d076de1e4c45b594/?p=%2FLatest&mode=list'
                download_seafile_zip(public_url, database_folder)
        with col3:
            if st.button('📂 Open APSCALE database folder', width='stretch'):
                open_folder(database_folder)

    if available_fasta_files == {}:
        st.info('No read table FASTA files found. Please run APSCALE first ("🧬 APSCALE").')
        return
    if available_databases == {}:
        st.info('No APSCALE databases found. Please download a database first (see above).')
        return

    st.write('#### 1) Settings')
    col_left, col_right = st.columns(2)
    with col_left:
        # Database & query
        with st.expander("🗄️ Database & Query", expanded=True):
            st.selectbox(label='Database', key='database', options=sorted(available_databases.keys()))
            st.selectbox(label='Query FASTA', key='query_fasta', options=sorted(available_fasta_files.keys()))

        # Thresholds of the selected database
        selected_database = available_databases[st.session_state['database']]
        thresholds_xlsx = selected_database / 'db_thresholds.xlsx'
        with st.expander("⚖️ Thresholds", expanded=True):
            # Options: thresholds of db_thresholds.xlsx (all taxa + each available taxonomic level), or own values
            threshold_options = {}
            if thresholds_xlsx.exists():
                thresholds_df = pd.read_excel(thresholds_xlsx, sheet_name=0).fillna('')
                all_row = thresholds_df[thresholds_df['Taxon'] == 'All'].iloc[0]
                all_values = ', '.join([str(round(float(all_row[level]), 1)) for level in ['species', 'genus', 'family', 'order', 'class']])  # column names as in db_thresholds.xlsx
                threshold_options[f'Database thresholds – all taxa ({all_values}) – recommended'] = 'all'
                for level in ['phylum', 'class', 'order', 'family', 'genus']:
                    if level in thresholds_df['Level'].values:
                        threshold_options[f'Database thresholds – {level}-specific'] = level
            else:
                threshold_options['Default thresholds (98, 95, 90, 87, 85)'] = 'all'
            threshold_options['Custom thresholds'] = 'custom'

            # Default: the thresholds of the database (first option) - also every time another database is selected
            if st.session_state.get('blast_thresholds_database') != selected_database or st.session_state.get('blast_thresholds_choice') not in threshold_options:
                st.session_state['blast_thresholds_choice'] = list(threshold_options.keys())[0]
                st.session_state['blast_thresholds_database'] = selected_database
            st.selectbox('Similarity thresholds (species, genus, family, order, class):', list(threshold_options.keys()), key='blast_thresholds_choice',
                         help='The database thresholds are calculated for each database with the Database Optimiser (db_thresholds.xlsx). '
                              'With taxon-specific thresholds, each sequence gets the thresholds of its taxon (e.g. its class); '
                              'taxa based on less than 50 sequences use the thresholds of all taxa.')
            st.session_state['threshold_level'] = threshold_options[st.session_state['blast_thresholds_choice']]

            if st.session_state['blast_thresholds_choice'] == 'Custom thresholds':
                st.text_input('Thresholds (comma-separated):', value='98,95,90,87,85', key='custom_thresholds')
            elif st.session_state['threshold_level'] != 'all':
                # Show the taxon-specific thresholds of the selected level
                level = st.session_state['threshold_level']
                st.dataframe(thresholds_df[thresholds_df['Level'] == level], hide_index=True, height=200)

            if not thresholds_xlsx.exists():
                st.warning(f'No database-specific thresholds (db_thresholds.xlsx) found for "{selected_database.name}". '
                           'We recommend to calculate them once with the Database Optimiser (may take a while).')
                if st.button('📐 Calculate thresholds (Database Optimiser)', width='stretch'):
                    run_with_output('Database Optimiser', [sys.executable, '-m', 'apscale_blast', 'dboptimiser', '-db', str(selected_database),
                                                           '-n_cores', str(multiprocessing.cpu_count() - 2)])

    with col_right:
        # Filter settings
        with st.expander("🔍 Filter", expanded=True):
            filter_mode_dict = {'1: similarity → e-value → rating (optional)': "1",
                                '2: e-value → similarity → rating (optional)': "2",
                                '3: similarity → rating (optional)': "3",
                                '4: query identity (similarity × coverage) → bit score → rating (optional)': "4"}
            filter_mode_key = st.selectbox(label='Filter mode', key='filter_mode_key', options=list(filter_mode_dict.keys()), index=1)
            st.session_state["filter_mode"] = filter_mode_dict[filter_mode_key]
            col1, col2 = st.columns(2)
            with col1:
                st.selectbox(label='Masking', key='masking', options=[True, False], index=0)
                st.selectbox(label='Rating range', key='rating_range', options=[i for i in range(0, 11)], index=5)
            with col2:
                st.number_input(label='Minimum query coverage (%)', key='min_coverage', min_value=0, max_value=100, value=80,
                                help='Shorter local alignments are ignored, even if their similarity is higher.')
                st.selectbox(label='Similarity range', key='sim_range', options=[i for i in range(0, 11)], index=0)
        # General settings
        with st.expander("⚙️ General settings", expanded=False):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='n_cores', key='n_cores', value=multiprocessing.cpu_count()-2)
                st.text_input(label='subset_size', key='subset_size', value=100)
            with col2:
                st.selectbox(label='Task', key='task', options=['blastn', 'megablast', 'dc-megablast'], index=1)
                st.text_input(label='max_target_seqs', key='max_target_seqs', value=20)
        # Re-BLAST
        with st.expander("🔁 Re-BLAST (optional)", expanded=False):
            st.toggle('Re-BLAST low-similarity sequences against a second database', key='use_reblast',
                      help='Sequences below the similarity, without a species-level assignment, or ambiguous within a genus (F2/F3) '
                           'are BLASTed again against the second database.')
            other_databases = [i for i in sorted(available_databases.keys()) if i != st.session_state['database']]
            if st.session_state['use_reblast'] == True:
                if other_databases == []:
                    st.warning('Please download a second database first.')
                else:
                    st.selectbox('Second database', key='reblast_database', options=other_databases)
                    st.number_input('Re-BLAST sequences below this similarity (%)', key='reblast_sim', min_value=0.0, max_value=100.0, value=99.0)

    # Run blast
    st.write('#### 2) Run APSCALE-BLAST')
    if st.session_state['blast_thresholds_choice'] == 'Custom thresholds' and len(st.session_state['custom_thresholds'].split(',')) != 5:
        st.error('Please enter 5 comma-separated thresholds (species, genus, family, order, class).')
    elif st.button(f'🎯 Start taxonomic assignment', type='primary', width='stretch'):
        run_apscale_blast(project_folder, available_fasta_files, available_databases)

    ############################################################################################################
    st.write('#### 3) GBIF validation (optional)')
    st.markdown('Validate the species assignments with GBIF occurrences in your study area (flags F5–F7), or only replace synonyms by their accepted names.')
    taxonomy_tables = {}
    for blast_folder in sorted(glob.glob(str(project_folder / '11_read_table' / 'data' / 'blastn_*'))):
        for file in sorted(Path(blast_folder).glob('*.xlsx')):
            if ('_taxonomy' in file.name or file.name.endswith('_reblast.xlsx')) and '_gbif' not in file.name and not file.name.startswith('~$'):
                taxonomy_tables[f'{Path(blast_folder).name}/{file.name}'] = file

    if taxonomy_tables == {}:
        st.info('No APSCALE-blast taxonomy tables found yet. Please run APSCALE-BLAST first.')
        return

    with st.container(border=True):
        col1, col2 = st.columns(2)
        with col1:
            st.selectbox('Taxonomy table', key='gbif_table', options=list(taxonomy_tables.keys()))
            gbif_mode = st.selectbox('Mode', key='gbif_mode', options=['Occurrence validation', 'Synonyms only'])
        with col2:
            if gbif_mode == 'Occurrence validation':
                area = st.selectbox('Search area', key='gbif_area', options=['Countries', 'Continent', 'Latitude, longitude, radius'])
                if area == 'Countries':
                    st.text_input('Countries (comma-separated ISO codes)', key='gbif_countries', value='DE,LU,FR')
                elif area == 'Continent':
                    st.selectbox('Continent', key='gbif_continent', options=['europe', 'africa', 'asia', 'north_america', 'south_america', 'oceania', 'antarctica'])
                else:
                    st.text_input('Latitude, longitude, radius (km)', key='gbif_latlonrad', value='50.1,6.2,100')
        if gbif_mode == 'Occurrence validation':
            col1, col2, col3, col4 = st.columns(4)
            with col1:
                st.number_input('Minimum similarity (%)', key='gbif_similarity', min_value=0.0, max_value=100.0, value=98.0)
            with col2:
                st.checkbox('Habitat', key='gbif_habitat', help='Fetch the habitat of each species from GBIF.')
            with col3:
                st.checkbox('Flag 7', key='gbif_f7', help='Species occurrences of the same genus.')
            with col4:
                st.checkbox('Suggestions only', key='gbif_suggest', help='Do not replace species: GBIF-based changes are only reported in the '
                                                                          '"GBIF suggestion" column (recommended for poorly documented regions).')

        if st.button('🌿 Start GBIF validation', width='stretch'):
            cmd = [sys.executable, '-m', 'apscale_blast', 'gbif', '-q', str(taxonomy_tables[st.session_state['gbif_table']])]
            if gbif_mode == 'Synonyms only':
                cmd += ['-synonyms']
            else:
                if area == 'Countries':
                    cmd += ['-countries', st.session_state['gbif_countries'].replace(' ', '')]
                elif area == 'Continent':
                    cmd += ['-continent', st.session_state['gbif_continent']]
                else:
                    cmd += ['-latlonrad', st.session_state['gbif_latlonrad'].replace(' ', '')]
                cmd += ['-similarity', str(st.session_state['gbif_similarity'])]
                if st.session_state['gbif_habitat']:
                    cmd += ['-habitat']
                if st.session_state['gbif_f7']:
                    cmd += ['-f7']
                if st.session_state['gbif_suggest']:
                    cmd += ['-suggest']
            print(' '.join(cmd))
            run_with_output('GBIF validation', cmd)  # the results ("..._gbif.xlsx") are saved next to the taxonomy table

########################################################################################################################
# BOLDigger3
def page_boldigger3():
    st.title('🔎 BOLDigger3')
    refresh_button()
    st.markdown(
        "Assign taxonomy to the sequences of your read table against the **BOLD Systems** database. "
        "A local BOLD database file is required, which can be downloaded with your BOLD account.")
    if not project_selected():
        return

    available_fasta_files = {Path(i).name:Path(i) for i in glob.glob(str(project_folder / '11_read_table' / 'data' / '*.fasta'))}
    available_databases = {Path(i).name:Path(i) for i in glob.glob(str(database_folder / '*.duckdb'))}

    if available_fasta_files == {}:
        st.info('No read table FASTA files found. Please run APSCALE first ("🧬 APSCALE").')
        return

    st.write('#### 1) Settings')
    col_left, col_right = st.columns(2)
    with col_left:
        # General settings
        with st.expander("🗄️ Database & Operating Mode", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                st.selectbox(label='Local BOLD database file', key='boldigger_db_file', options=list(available_databases.keys()))
                st.selectbox(label='Query FASTA', key='bold_query_fasta', options=list(available_fasta_files.keys()))
            with col2:
                bold_modes = {
                                'Rapid Species Search': 1,
                                'Genus and Species Search': 2,
                                'Exhaustive Search': 3
                            }
                st.selectbox(label='Operating mode', key='bold_mode', options=list(bold_modes.keys()))
                bold_databases = {
                                'ANIMAL LIBRARY (PUBLIC)': 1,
                                'ANIMAL SPECIES-LEVEL LIBRARY (PUBLIC + PRIVATE)': 2,
                                'ANIMAL LIBRARY (PUBLIC+PRIVATE)': 3,
                                'VALIDATED CANADIAN ARTHROPOD LIBRARY': 4,
                                'PLANT LIBRARY (PUBLIC)': 5,
                                'FUNGI LIBRARY (PUBLIC)': 6,
                                'ANIMAL SECONDARY MARKERS (PUBLIC)': 7,
                                'VALIDATED ANIMAL RED LIST LIBRARY': 8
                            }
                st.selectbox(label='BOLD database', key='bold_database', options=list(bold_databases.keys()))
    with col_right:
        # Thresholds
        with st.expander("⚖️ Thresholds", expanded=False):
            col1, col2 = st.columns(2)
            with col1:
                st.text_input(label='Species (%)', key='bold_species', value=97)
                st.text_input(label='Family (%)', key='bold_family', value=90)
                st.text_input(label='Class (%)', key='bold_class', value=75)
            with col2:
                st.text_input(label='Genus (%)', key='bold_genus', value=95)
                st.text_input(label='Order (%)', key='bold_order', value=85)

    st.write('#### 2) Local BOLD database')
    with st.container(border=True):
        if not st.session_state['boldigger_db_file']:
            st.info('No local BOLD database file found: Please download the latest database file with your BOLD account.')
        col1, col2 = st.columns(2)
        with col1:
            st.text_input("Enter BOLD user name", key="bold_user")
        with col2:
            st.text_input("Enter BOLD password", type="password", key="bold_password")
        if st.button(f'📥 Download latest BOLD database', width='stretch'):
            if st.session_state['bold_user'] and st.session_state['bold_password']:
                run_boldigger3_db_download(database_folder, st.session_state['bold_user'], st.session_state['bold_password'])
            else:
                st.error('Please provide a BOLD user name and password.')

    st.write('#### 3) Run BOLDigger3')
    if st.session_state['boldigger_db_file']:
        if st.button(f'🔎 Start taxonomic assignment against BOLD', type='primary', width='stretch'):
            db_path = available_databases[st.session_state['boldigger_db_file']]
            run_boldigger3_identification(available_fasta_files, bold_modes, bold_databases, db_path)
    else:
        st.info('Please download the latest BOLD database first.')

########################################################################################################################
# Data Analysis
def page_data_analysis():
    st.title('📊 Data Analysis')
    refresh_button()
    st.markdown("Continue with the analysis of your processed data.")
    if not project_selected():
        return

    col1, col2 = st.columns(2)
    with col1:
        with st.container(border=True):
            st.write('#### ✨ APSCALE Analysis Module')
            st.write("Open the Apscale analysis module in a new window.")
            if st.button("Open APSCALE analysis window", type='primary', width='stretch'):
                cmd = ["apscale", "--analyze", project_folder]
                if sys.platform != "win32":
                    subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT, preexec_fn=os.setpgrp)
                else:
                    subprocess.Popen(cmd, creationflags=subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP)
                st.success("APSCALE analysis module started — it will open in a new browser tab.")
    with col2:
        with st.container(border=True):
            st.write('#### 🐙 TaxonTableTools2')
            st.write(
                "TaxonTableTools2 (TTT) is an easy-to-use graphical software designed for the analysis "
                "and visualization of DNA metabarcoding data. It enables biologists and researchers "
                "without bioinformatics experience to explore taxonomic datasets quickly, reproducibly, "
                "and interactively through a modern graphical user interface."
                )
            if st.button('Learn More', width='stretch'):
                webbrowser.open("https://github.com/TillMacher/TaxonTableTools2")

########################################################################################################################
# Navigation

pages = {
    'Start': [
        st.Page(page_home, title='Home', icon='🏠', url_path='home', default=True),
    ],
    'Raw Data Processing': [
        st.Page(page_raw_data_preparation, title='Raw Data Preparation', icon='🧩', url_path='raw_data_preparation'),
        st.Page(page_demultiplexing, title='Demultiplexing', icon='🔀', url_path='demultiplexing'),
        st.Page(page_apscale, title='APSCALE', icon='🧬', url_path='apscale'),
    ],
    'Taxonomic Assignment': [
        st.Page(page_database_finder, title='Database Finder', icon='🧭', url_path='database_finder'),
        st.Page(page_apscale_blast, title='APSCALE-BLAST', icon='🎯', url_path='apscale_blast'),
        st.Page(page_boldigger3, title='BOLDigger3', icon='🔎', url_path='boldigger3'),
    ],
    'Downstream': [
        st.Page(page_data_analysis, title='Data Analysis', icon='📊', url_path='data_analysis'),
    ],
}

pg = st.navigation(pages, position='sidebar', expanded=True)
try:
    pg.run()
except FileNotFoundError as error:
    # Windows: a path longer than 260 characters is reported as "file does not exist"
    if os.name == 'nt' and len(str(error.filename or '')) >= 255:
        check_path_length(error.filename)
    raise
