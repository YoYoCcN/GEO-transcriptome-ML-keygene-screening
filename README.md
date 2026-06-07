# GEO Machine Learning Key Gene Identification

This repository contains an R script for GEO transcriptome-based candidate gene screening and multi-machine-learning key gene identification.

## Project description

The workflow integrates public GEO transcriptome datasets, network-toxicology candidate genes, differential expression analysis, batch correction, multi-model machine learning, external validation, and visualization.

The current annotated script is designed for:

- Discovery/training datasets: `GSE6054` and `GSE192709`
- External validation dataset: `GSE11393`
- Candidate genes: network-toxicology intersection genes supplied by the user

## Repository structure

```text
MechLearn_GEO_ML_GitHub/
├── R/
│   └── Mech.Learn_Chinese_annotated.R
├── docs/
│   └── usage_CN.md
├── data/
│   └── README.md
├── results/
│   └── .gitkeep
├── install_dependencies.R
├── README.md
├── README_CN.md
├── LICENSE
└── .gitignore
```

## Input file

Before running the script, place one of the following candidate gene files in the project root directory:

```text
Networkgenes.txt
```

or

```text
NetworkToxicology_intersection_genes.txt
```

The file should contain one gene symbol per line, without a header.

Example:

```text
CXCR2
AKR1C1
PGR
GPRC5A
```

## How to run

Open the R script in RStudio:

```text
R/Mech.Learn_Chinese_annotated.R
```

Then run the script using `Source`.

The script will automatically create an output folder:

```text
GEO_FH_baseline_GSE6054_GSE192709_external_GSE11393_ML_results
```

## Notes

This workflow is intended for exploratory candidate gene prioritization. Machine-learning results from small public GEO datasets should be interpreted cautiously and should ideally be supported by external validation and experimental verification.

## License

This repository is provided for noncommercial academic and research use only. Commercial use requires prior written permission from the author.
