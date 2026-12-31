# APSCALE-GUI

[![Downloads](https://static.pepy.tech/badge/apscale-gui)](https://pepy.tech/project/apscale-gui)

Graphical user interface for the DNA metabarcoding pipeline [APSCALE](https://github.com/DominikBuchner/apscale) – no programming required. APSCALE-GUI runs in its own window (Streamlit) and guides you from the raw sequencing data to the taxonomic assignment: demultiplexing, raw data processing, and taxonomic assignment with [APSCALE-blast](https://github.com/TillMacher/apscale_blast) or [BOLDigger3](https://github.com/DominikBuchner/BOLDigger3).

* **Input:** paired-end sequencing data (`.fastq.gz`), demultiplexed or not
* **Output:** read tables (`.xlsx`/`.parquet`), sequences (`.fasta`) and taxonomy tables (`.xlsx`) in your project folder, ready for [TaxonTableTools2](https://github.com/TillMacher/TaxonTableTools2). APSCALE always creates both ESVs (denoised sequences) and OTUs (sequence groups, clustered with the sequence group threshold, default 97%)

## Installation

1. **Install Miniforge** (once): [Windows](https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Windows-x86_64.exe) · [macOS (Apple silicon)](https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.pkg) · [macOS (Intel)](https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-x86_64.pkg)
2. **Download the installer: [env_installers.zip](https://github.com/TillMacher/metabarcoding101/raw/main/env_installers.zip)** and unzip it.
3. **Double-click the installer:** `W11/Install_metabarcoding101.bat` (Windows) or `Mac/Install_metabarcoding101.command` (macOS).

It installs APSCALE-GUI, all other APSCALE tools, TaxonTableTools2 and VSEARCH, SWARM and BLAST+ into one conda environment called `metabarcoding101`. To update, run the installer again. Linux or problems? See the [installation guide](https://metabarcoding101.readthedocs.io/en/latest/00_getting-started/index.html).

Alternatively, install via pip (Python ≥ 3.12):

```
pip install apscale_gui
```

With pip, [VSEARCH](https://github.com/torognes/vsearch), [SWARM](https://github.com/torognes/swarm) and [BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) must be installed separately and be available in your PATH. APSCALE-GUI checks whether they are installed and tells you what is missing.

To update a pip installation, always update all packages together (mixing old and new versions leads to import errors):

```
pip install --upgrade apscale_gui apscale apscale_blast boldigger3 demultiplexer3
```

**Note:** projects created with APSCALE v3 or older are not compatible with APSCALE v4. Please create a new project.

## Usage

```
conda activate metabarcoding101
apscale_gui
```

APSCALE-GUI opens in its own window. To stop APSCALE-GUI, close the window (or click "⏻ Quit APSCALE-GUI" at the bottom of the sidebar).

**Start APSCALE-GUI with a double-click (no terminal):** run once

```
conda activate metabarcoding101
apscale_gui --shortcut
```

This creates a shortcut "APSCALE-GUI" with the APSCALE-GUI icon on the Desktop (Windows: also in the Start menu; macOS: also in the Applications folder; Linux: also in the app menu). The same is possible in APSCALE-GUI on the 🏠 Home page → "Create Desktop Shortcut". If APSCALE-GUI does not start from the shortcut, the messages are in `~/.apscale_gui/apscale_gui_log.txt`.

* `apscale_gui dark`: dark mode
* `apscale_gui --browser`: open APSCALE-GUI in the web browser instead (e.g. on a server). Closing the browser tab does not stop APSCALE-GUI: press CTRL + C in the terminal or click "⏻ Quit APSCALE-GUI".
* Linux: the own window needs Qt (`pip install "pywebview[qt]"`); without it, APSCALE-GUI opens in the web browser.

Click **"📂 Select projects folder"** in the sidebar and select your projects folder (e.g. an empty folder named `APSCALE_projects`; it is remembered for the next start). The shared folders for databases, tagging schemes and primer sets are created automatically. Then create or select a project. Click **"🔄 Refresh files and folders"** at the top of each page when you have added new files.

### Pages

**Start**
* **Home:** overview of the active project (raw files, demultiplexed files, FASTA files, databases), installed tools and package versions, links, tutorials and citations

**Raw Data Processing**
* **Raw Data Preparation:** for sequencing data that is split into several files per sample (e.g. `Sample_1a_1.fq.gz`, `Sample_1b_1.fq.gz`, ..., also in sub-folders). All file pairs are found and merged into one forward and one reverse file per sample (one sample per folder, or each file pair is one sample), shown in a preview, and written to `02_demultiplexing/data` (or `01_raw_data/data`) of the selected project. The original files are not changed
* **Demultiplexing:** demultiplex raw data with [Demultiplexer3](https://github.com/DominikBuchner/demultiplexer3): select or create a primer set, create a tagging scheme (opens as Excel sheet), and start the demultiplexing. Primer sets are stored in `APSCALE_projects/APSCALE_primersets` (primer sets from Demultiplexer2 can be copied there with one click). Processed raw files are moved to `01_raw_data/processed`
* **APSCALE:** adjust the settings (PE merging, primer trimming, quality filtering, dereplication, denoising, SWARM clustering, replicate merging, negative control removal, read table) and run APSCALE in basic mode (without replicate merging and negative control removal), complete mode, or module by module. The settings are saved to the project's settings file when the analysis starts

**Taxonomic Assignment**
* **Database Finder:** select a taxonomic group (e.g. fish) and a marker (e.g. 12S) to get a recommended reference database that can be built with the APSCALE-blast Database Creator (`apscale_blast dbcreator`). The finder also checks whether the database is already in your `APSCALE_databases` folder. For other groups or markers, build a custom database in the Database Creator
* **APSCALE-BLAST:** BLAST your OTUs/ESVs against a local database with all APSCALE-blast options: similarity thresholds (database-specific thresholds from `db_thresholds.xlsx` for all taxa or per taxon, e.g. per class, or your own values; missing thresholds can be calculated with the Database Optimiser), filter modes 1–4, minimum query coverage, and an optional re-BLAST of low-similarity sequences against a second database. Each run also writes a report and a methods text. Afterwards, the species assignments can be validated with GBIF occurrences (countries, continent or coordinates with radius) or synonyms can be replaced by their accepted names. Pre-compiled databases can be downloaded directly (single databases via the Database Hub, or all latest databases at once)
* **BOLDigger3:** taxonomic assignment against the [BOLD Systems](https://boldsystems.org/) database. The local BOLD database file is downloaded with your BOLD account

**Downstream**
* **Data Analysis:** open the APSCALE analysis module, or continue with [TaxonTableTools2](https://github.com/TillMacher/TaxonTableTools2)

### Project folder

```
APSCALE_projects/
├── APSCALE_databases/
├── APSCALE_tagging_schemes/
├── APSCALE_primersets/
└── My_project_apscale/
    ├── 01_raw_data/data             <- non-demultiplexed raw data
    ├── 02_demultiplexing/data       <- demultiplexed raw data
    ├── 03_PE_merging/data
    ├── 04_primer_trimming/data
    ├── 05_quality_filtering/data
    ├── 06_dereplication/data
    ├── 07_denoising/data
    ├── 08_swarm_clustering/data
    ├── 09_replicate_merging/data
    ├── 10_nc_removal/data
    ├── 11_read_table/data           <- read tables, FASTA files and taxonomy tables
    ├── 12_analyze/data
    └── Settings_My_project.xlsx
```

* Paired-end files are matched by their names: both files of a pair must have the same name and differ only in the read number (e.g. `Sample1_R1.fastq.gz` and `Sample1_R2.fastq.gz`, or `Sample1_1.fastq.gz` and `Sample1_2.fastq.gz`). Files ending with `.fq.gz` are detected and can be renamed with one click.
* Most settings can be left at default. The primer sequences and the minimum and maximum length must be provided for each project. For details on all settings, see the [APSCALE manual](https://github.com/DominikBuchner/apscale/blob/main/manual/apscale_manual.pdf).
* For large datasets and large databases (e.g. COI), the BLAST task "megablast" decreases the runtime considerably.

## Tutorial data
* You can find a tutorial data set [here](https://seafile.rlp.net/d/c13db87583c14ee9a6a4/?p=%2F&mode=list).
* The data set contains tele02 12S fish reads from [Macher et al. 2021](https://mbmg.pensoft.net/article/66557/).

## Troubleshooting

| Problem | Solution |
|---|---|
| `ModuleNotFoundError: No module named 'apscale....'` or `ImportError: cannot import name '...' from 'boldigger3'` | The installed packages do not fit together. Update all packages at once (see [Installation](#installation)) or run the installer again. |
| `ModuleNotFoundError: No module named '...'` (e.g. `stqdm`) | Install the missing module in the activated environment: `pip install <module name>` |
| `pip install apscale-gui` does not work | Use the package name with underscore: `pip install apscale_gui` |
| Errors with conda base libraries (e.g. `Intel MKL FATAL ERROR`) | Do not install into the base environment. Use the `metabarcoding101` environment of the [installer](https://github.com/TillMacher/metabarcoding101/raw/main/env_installers.zip). |
| Settings or result tables cannot be written | Close the Excel file (e.g. the settings file) before you start a run. |
| vsearch, swarm or blastn is missing | Run the [installer](https://github.com/TillMacher/metabarcoding101/raw/main/env_installers.zip) again, or install the tools manually and add them to your PATH. |

## Databases

Pre-compiled databases for APSCALE-blast are [available here](https://seafile.rlp.net/d/c172d076de1e4c45b594/) and are updated regularly. They are stored in `APSCALE_projects/APSCALE_databases`. Each database folder contains a `citation.txt`.

## Citation

If you use APSCALE, please cite:

* **APSCALE:** Buchner, Macher & Leese (2022) Bioinformatics 38: 4817–4819. https://doi.org/10.1093/bioinformatics/btac588

Please also cite the programs and data you used:

* **cutadapt:** Martin (2011) EMBnet.journal 17: 10–12. https://doi.org/10.14806/ej.17.1.200
* **VSEARCH:** Rognes et al. (2016) PeerJ 4: e2584. https://doi.org/10.7717/peerj.2584
* **SWARM:** Mahé et al. (2022) Bioinformatics 38: 267–269. https://doi.org/10.1093/bioinformatics/btab493
* **BLAST+:** Camacho et al. (2009) BMC Bioinformatics 10: 421. https://doi.org/10.1186/1471-2105-10-421
* **BOLDigger:** Buchner & Leese (2020) Metabarcoding and Metagenomics 4: e53535. https://doi.org/10.3897/mbmg.4.53535
* **Databases:** see the `citation.txt` in the database folder and the [APSCALE-blast citations](https://github.com/TillMacher/apscale_blast#citation)

## Reporting issues

Please open an [issue](https://github.com/TillMacher/apscale_gui/issues) or contact me via email (macher@uni-trier.de).

## A note on AI-usage
APSCALE-GUI is human-written software. However, as a time-constrained scientist rather than a dedicated software developer, I still want to provide a smooth and bug-free tool.
APSCALE-GUI is therefore developed and maintained with the help of Claude (Anthropic). This allows me to implement features and fix issues much faster, and in some cases makes them possible at all.
However, AI can and will make mistakes. All changes are therefore reviewed and tested by me before release. AI assistance should be used responsibly:
it can help us better understand (biological) patterns, but it should not replace our own thinking and ideas.