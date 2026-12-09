# Bio-OCS CoGAPS PBMC Case Study Draft

This is a first-draft Bio-OCS/OTTR Quarto project for a case study on latent immune-response programs in PBMC single-cell RNA-seq using CoGAPS.

The project was created from the Bio-OCS latent-variable template and filled with draft content based on the local CoGAPS sweep, chosen model, and reviewer-triggered pattern-gene directionality analysis.

## Draft Status

This is not yet a publication-ready case study. It is a full first draft intended for review, revision, and rendering tests.

Known items to finalize:

- repository landing page and public documentation polish for `https://github.com/opencasestudies/ocs-bio-latent-variable`
- author list and citation text
- package/environment instructions beyond the current OpenMP runtime image `othomas2/pycogaps-runtime-guide:0.3.0`
- final policy for distributing optional full model objects separately from lightweight GitHub artifacts
- final decision about mentioning dengue in the motivation
- optional enrichment analysis for the selected K6 IFN-associated pattern and secondary stimulation-associated pattern
- final GitHub Actions policy for lightweight-versus-full rendering

## Main Learner Path

The default learner workflow is:

1. load `data/processed/input/preprocessed_cells_hvg3000.h5ad`
1. inspect metadata, condition balance, cell types, and sparsity in R, with Python shown in a parallel tab
1. load or construct the CoGAPS input
1. load selected R `K = 6` sparse-on CoGAPS artifacts
1. extract gene weights and cell activities
1. interpret the selected K6 IFN-associated pattern as the main IFN-associated program
1. inspect pattern-gene directionality
1. summarize the IFN-associated pattern across cell types

The full SLURM sweep is documented only as optional instructor/advanced material.

## Dual-language result layout

The repository now distinguishes R-primary and Python-parallel saved results:

- `data/processed/selected_model_k6/r/` for the selected R K6 sparse-on artifacts used by the main learner path
- `data/processed/selected_model_k6/python/` for selected K6 Python/PyCoGAPS-compatible artifacts used in the second tab
- older `data/results_python/`, `data/results_r/`, and `data/results/` folders for K7 reference or compatibility artifacts

The R and Python outputs should be treated as parallel implementations rather than guaranteed numerically identical objects. Pattern labels are run-specific; the selected R K6 IFN-associated pattern is `Pattern4`, while the selected Python K6 output labels the corresponding signal `Pattern5`.

## Lightweight Render Path

The repository supports a lightweight render mode for GitHub or classroom contexts where full CoGAPS model files are not available:

- optional R full model: `data/processed/selected_model_k6/r/cogaps_K6_seed2_iter2000.rds`
- optional Python full model: `data/processed/selected_model_k6/python/cogaps_K6_seed2_iter2000.h5ad`
- optional Python dense input: `data/processed/input/cogaps_input_genesxcells_hvg3000_float64.h5ad`

When those larger files are absent, the case study falls back to smaller exported pattern artifacts so the main interpretation sections can still render. The R-primary cooking-show artifacts are:

- `data/processed/selected_model_k6/r/cogaps_K6_seed2_iter2000.metrics.json`
- `data/processed/selected_model_k6/r/pattern_gene_weights.tsv.gz`
- `data/processed/selected_model_k6/r/pattern_cell_activities.tsv.gz`
- `data/processed/selected_model_k6/r/pattern_cell_activities_with_metadata.csv.gz`
- `data/processed/selected_model_k6/r/pattern_top_genes.csv`
- `data/processed/selected_model_k6/r/pattern_correlations.csv`
- `data/processed/selected_model_k6/r/pattern_activity_by_celltype_condition.csv`
- `data/processed/selected_model_k6/r/pattern_activity_by_replicate_condition.csv`
- `data/processed/selected_model_k6/r/pattern_summary.csv`
- `data/processed/selected_model_k6/r/pattern_gene_directionality_global.csv`
- `data/processed/selected_model_k6/r/pattern_gene_directionality_by_celltype.csv`
- `data/processed/selected_model_k6/r/pattern_direction_summary.csv`
- additional R directionality support files such as `pattern_top_genes_directionality.csv`,
  donor-pair directionality tables, pseudobulk count tables, and a small heatmap PNG

The parallel Python implementation keeps the same full-or-lightweight pattern using `data/processed/selected_model_k6/python/`.
Its full `.h5ad` result and dense genes x cells input are optional local artifacts, not GitHub-required files. When they are absent, the Python tabs load the smaller exported pattern matrices and summaries from `data/processed/selected_model_k6/python/`, just as the R tabs load the smaller R exports from `data/processed/selected_model_k6/r/`.

## Important Data Files

| Path | Purpose |
| --- | --- |
| `data/artifact_manifest.json` | GitHub-safe and optional-local artifact inventory |
| `data/processed/input/preprocessed_cells_hvg3000.h5ad` | Processed cells x genes AnnData |
| `data/processed/input/cogaps_input_genesxcells_hvg3000_float64.h5ad` | Optional Python genes x cells CoGAPS input |
| `data/processed/selected_model_k6/r/cogaps_K6_seed2_iter2000.metrics.json` | Selected R K6 sparse-on model metadata |
| `data/processed/k_selection/phase1b_lowerk_long_summary.csv` | Sweep summary used for rank justification |
| `data/processed/selected_model_k6/r/pattern_gene_weights.tsv.gz` | Selected R K6 lightweight gene-weight (`A`) matrix |
| `data/processed/selected_model_k6/r/pattern_cell_activities.tsv.gz` | Selected R K6 lightweight cell-activity (`P`) matrix |
| `data/processed/selected_model_k6/r/pattern_top_genes.csv` | Selected R K6 top genes per pattern |
| `data/processed/selected_model_k6/r/pattern_correlations.csv` | Selected R K6 pattern correlations with stimulation |
| `data/processed/selected_model_k6/r/pattern_activity_by_celltype_condition.csv` | Selected R K6 pattern activity summaries by cell type and condition |
| `data/processed/selected_model_k6/r/pattern_summary.csv` | Selected R K6 compact per-pattern summary for lightweight rendering |
| `data/processed/selected_model_k6/r/pattern_gene_directionality_global.csv` | Selected R K6 pattern-gene directionality across donors |
| `data/processed/selected_model_k6/python/pattern_gene_weights.tsv.gz` | Python K6 lightweight gene-weight matrix |
| `data/processed/selected_model_k6/python/pattern_cell_activities.tsv.gz` | Python K6 lightweight cell-activity matrix |
| `data/processed/selected_model_k6/python/pattern_top_genes.csv` | Python K6 top genes per pattern |
| `data/processed/selected_model_k6/python/pattern_correlations.csv` | Python K6 pattern correlations with stimulation |
| `data/processed/selected_model_k6/python/pattern_activity_by_celltype_condition.csv` | Python K6 pattern activity summaries by cell type and condition |
| `data/processed/selected_model_k6/python/pattern_direction_summary.csv` | Python K6 pattern-gene directionality summary |

## Rendering

From this folder, try:

```bash
quarto render
```

This draft uses R-first / Python-second tabbed chunks. The intended local validation environment is the OpenMP-enabled Docker image `othomas2/pycogaps-runtime-guide:0.3.0`, which preinstalls:

- R/Bioconductor `CoGAPS`, `zellkonverter`, `SingleCellExperiment`, and the supporting R packages used by the primary R chunks
- Python `PyCoGAPS`, `anndata`, `pandas`, `numpy`, `scipy`, `matplotlib`, and Jupyter for the Python chunks

## Scientific Caveats

- The dataset tests IFN-beta stimulation in PBMCs, not direct dengue infection.
- The selected R K6 IFN-associated pattern is strongly supported by canonical interferon-stimulated genes and directionality.
- Python and R CoGAPS outputs should be treated as parallel implementations, not as guaranteed numerically identical runs.
- Secondary patterns should remain cautiously interpreted.
- Directionality results are targeted to top pattern genes, not genome-wide differential expression.
- Cell-type differences are descriptive unless additional donor-aware modeling is added.
    
# Case study specific README template

Use this template to create a README specific to your case study (removing all of the content above). Confirm that you have done each task listed with a checkbox, and then delete all checkbox task lines. Update the L1 heading to reflect the case study's title rather than referring to the template.

### Useful Links

- [ ] replace "your-url-here" with the correct URLs for your case study.

-   HTML: <https://www.opencasestudies.org/your-url-here/>
-   GitHub:
    <https://github.com/opencasestudies/your-url-here>

### Disclaimer

The purpose of the [Open Case
Studies](https://opencasestudies.github.io) project is **to demonstrate
the use of various data science methods, tools, and software in the
context of messy, real-world data**. A given case study does not cover all 
aspects of the research process, is not claiming to be the most appropriate 
way to analyze a given data set, and should not be used in the context of 
making policy or clinical decisions without external consultation from scientific 
experts or medical care professionals. In addition, due to size constraints, 
datasets used within a case study may be a subset of the original/full dataset.

### License

This work is licensed under the Creative Commons Attribution-NonCommercial 4.0 [(CC BY-NC 4.0)](https://creativecommons.org/licenses/by-nc/4.0/deed.en) United States License unless otherwise noted.

### Citation

To cite this case study:

- [ ] Add your citation here.

### Funding

This work is funded through the National Institutes of Health, specifically the National Institute of General Medical Sciences: Grant Number 1R25GM160622.

### Acknowledgments

- [ ] Fill in reviewers for your case study (and links for their websites).
- [ ] Remove acknowledgment of iconpacks or avataars if not used, include any other websites that you used for images.

We would like to acknowledge [expert 1](website for expert 1), [expert 2](link for expert 2), [expert 3](link for expert 3), ..., and ethicist [Jodyn Platt](https://medschool.umich.edu/profile/3774/jodyn-platt) for their expert review of this case study.
We would also like to acknowledge Allison Peters for her contributions as project manager for the Bio Open Case Studies.
We would also like to acknowledge the National Institute of General Medical Sciences for funding this work (1R25GM160622).

Icons are from [iconpacks](https://www.iconpacks.net).

Avatars are from [getavataaars](https://getavataaars.com).

### Title

- [ ] Fill in your title. 

### Prerequisites

- [ ] Fill in your prerequisities.

### Target Audience

- [ ] Fill in your target audience.

### Motivation

- [ ] Fill in short overview of motivation 

### Main Questions

- [ ] Fill in your main questions below. 

The main questions in this case study are the following:

1. ...
1. ...
1. ... 

### Learning Objectives

- [ ] Fill in your learning objectives below.
- [ ] Delete a section if you do not have any learning objectives for that section.

The learning objectives of this case study are the following:

<u>**Data Science Learning Objectives**</u>

1. ...
1. ...
1. ...

<u>**Biological/Topical Objectives:**</u>

1. ...
1. ...

<u>**Statistical Objectives:**</u>

1. ...
1. ...

### Context 

- [ ] Add an overview of your context here. 

### What are the Data?

- [ ] Add link to data source. 
- [ ] Include your variables in the table below.

In this case study, we will investigate data about samples from [this data source](data_source_URL) of ...  
The variables that we will use to answer our questions include:

Variable | Details
-------- | -------
**Variable 1** | Description
**Variable 2** | Description 
**Variable 3** | Description

### Limitations

- [ ] Give brief overview of limitations here.

### Ethical Considerations

- [ ] Give brief overview of ethical considerations here.

### Packages used in this case study

- [ ] Include your packages in the table below.

Package    | Use
---------- |-------------
[package1](package_link1) | Description 
[package2](package_link2) | Description 
[package3](package_link3) | Description 


### Data Import

- [ ] Provide brief overview of learner tasks in data import here.

### Data Exploration

- [ ] Provide brief overview of learner tasks in data exploration here.

### Data Wrangling

- [ ] Provide brief overview of learner tasks in data wrangling here.

### Data Visualization

- [ ] Provide brief overview of learner tasks in data visualization here.

### Data Analysis

- [ ] Provide brief overview of learner tasks in data analysis here.

### Summary 

- [ ] Provide brief summary of case study here. 
- [ ] Mention the summary plot here. 
- [ ] Mention decision point map here.

### Continued Learning

- [ ] Note what types of continued learning activities are included here. 

### Other notes and resources

- [ ] Add helpful links here. 

