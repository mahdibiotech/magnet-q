[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# MAGNET-Q

**Independent prototype for interactive manual curation of metagenome-assembled genomes (MAGs).**

[![Python](https://img.shields.io/badge/Python-3.x-3776AB?logo=python&logoColor=white)](https://www.python.org/) [![Dash](https://img.shields.io/badge/Dash-interactive_app-008DE4)](https://dash.plotly.com/) [![Plotly](https://img.shields.io/badge/Plotly-visualization-3F4F75?logo=plotly&logoColor=white)](https://plotly.com/) [![SQLite](https://img.shields.io/badge/SQLite-history-003B57?logo=sqlite&logoColor=white)](https://sqlite.org/) [![HMMER](https://img.shields.io/badge/HMMER-marker_search-444444)](http://hmmer.org/)

**Project focus:** marker-based MAG quality estimation, interactive contig review, undoable curation history and exports. Validation remains limited to the documented sample and bins.

MAGNET-Q is a Python/Dash prototype for exploring manual MAG curation. It estimates bin completeness and contamination from marker genes, provides an estimated view of the effect of removing contigs before validation, keeps an undoable SQLite history, and supports exports.

> This project is an independent exploration. It is not a replacement for, copy of, or implementation of MAGNET (LABGeM/Genoscope); the author does not claim knowledge of MAGNET's code.

## Architecture

```mermaid
flowchart TD
  A[Assembly FASTA + MAG bins] --> B[Input preparation]
  C[Marker HMMs + cutoffs] --> D[Marker detection<br/>Prodigal · HMMER]
  B --> D
  D --> E[Completeness / contamination estimates]
  E --> F[Dash curation interface]
  F --> G[Contig keep / remove decisions]
  G --> H[(SQLite undo history)]
  G --> I[Before / after reports and exports]
  I --> J[External validation<br/>CheckM / CheckM2]
```

## Data

The demonstration uses real public MetaBAT2 bins from sample ERR2231567 (coffee fermentation), available on Zenodo under record 7845138. Refer to the Zenodo record for authors and licence.

The assembly is reconstructed by concatenating contigs from the bins; unclassified contigs are therefore absent. No coverage file is available, so only the Composition view (tetranucleotide frequencies and PCA) is used.

## Reproduce

Install the marker tools and Python dependencies:

    conda install -c conda-forge -c bioconda prodigal hmmer
    pip install dash plotly pandas numpy
    cd magnet_q
    bash get_markers.sh
    bash get_coffee_demo.sh

Prepare the data and launch the interface:

    python prepare_data.py --assembly coffee/assembly.fa --bins coffee/bins --hmm real/bacteria_markers.hmm --cutoffs real/bacteria_odb10/scores_cutoff --cutoff-factor 0.3 --threads 4
    python app.py

Open http://127.0.0.1:8050 and inspect/curate bin 5. Generate a before/after report with python report.py 5. The repository also documents a separate CheckM2 environment and validation commands.

## Results and validation limits

The documented comparison covers **7 bins from one sample**. Against CheckM on the original bins, mean absolute errors (percentage points) for completeness/contamination were:

| BUSCO score-cutoff factor | Completeness | Contamination |
|---:|---:|---:|
| 0 (no filtering) | 4.1 | 4.7 |
| 0.3 (selected setting) | 3.7 | 3.4 |
| 0.5 | 3.1 | 3.9 |
| 0.7 | 3.7 | 4.6 |
| 1 (BUSCO cutoffs) | 4.5 | 5.1 |

The 0.3 factor was selected by comparison with CheckM on these same seven bins. This is an optimistic, non-independent calibration and has not been validated on another dataset.

For curated bin 5 (4,142 contigs / 12.85 Mb before; 3,195 contigs / 9.83 Mb after; 947 contigs removed, or 23%), CheckM2 contamination changed from 243.5% to 56.9%, while the tool's estimate changed from 53.2% to 29.8%. CheckM2 completeness remained at 100%. The other six bins were unchanged in CheckM2.

## Limitations

- Only one bin was curated by one curator (the author); there is no control condition without the quality panel.
- Bin 5 remains highly contaminated after curation (56.9% by CheckM2).
- The tool underestimates bin 5 contamination; it indicates a direction of change, not its magnitude.
- CheckM and CheckM2 diverge strongly for this bin before curation.
- A duplicated marker indicates a conflict between contigs but does not identify which contig is incorrect.
- Without coverage data, the GC-versus-coverage view cannot be used.

The results should be treated as a prototype demonstration, not as evidence of general MAG-curation performance.

## Evidence and code

The preuves/ directory contains CheckM/CheckM2 reports and comparison tables. Main files include core.py (logic), app.py (interface), prepare_data.py (input preparation), validate_checkm2.py (comparison), report.py (before/after summary), and benchmark.py (simulated demonstration data; its results are not the real-data results above).

## Author

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)