# ALK–SLC4A7 phosphoproteomics analysis

Python scripts for the downstream phosphoproteomics analysis of ALK signaling in NB1 neuroblastoma cells. Analysis code contributed by Joel Johansson in python and Arne Claeys in R.

## Publication and source data

Lai W.-Y., Chuang T.-P., Guan J., Johansson J., et al. (2026). *Anaplastic lymphoma kinase harnesses the SLC4A7 bicarbonate transporter and de novo nucleotide synthesis in neuroblastoma.* PNAS 123, e2603409123. https://doi.org/10.1073/pnas.2603409123

The source data for these analyses are the complete phosphoproteomics dataset of ALK stimulation with the ALKAL2 ligand in the NB1 neuroblastoma cell line, provided as **Dataset S1** of the publication (described as “Supplementary dataset 1” in the SI Appendix). The dataset can also be explored through the [CLEAN bioinformatics interface](https://ccgg.ugent.be/shiny/clean/). The source data are available with the [article](https://doi.org/10.1073/pnas.2603409123) and are not redistributed here.

## Input data and preparation

For downstream analysis, the average log2 fold changes, q-values and phosphosite annotations at each time point were manually transferred from the phosphoproteomics Excel spreadsheet (the dataset provided as Dataset S1) into a tab-delimited text file (`plist.txt`). The q-values were transformed to −log10(q) during input preparation, before Python analysis.

Individual phosphorylation scores were calculated by multiplying the log2 fold change by the corresponding −log10(q) value. The scripts use the transformed values directly; no further logarithmic transformation is required. See [data/README.md](data/README.md) for the input column structure and formats.

## Installation

Python 3.10+:

```sh
python -m pip install -r requirements.txt
```

R (Fig. 4L):

```sh
Rscript requirements.R
```

## Analysis scripts

| **Script** | **Analysis / Figure** |
| --- | --- |
| `fig1B_alk_phosphorylation_dynamics.py` | Temporal dynamics of ALK phosphosite scores with SD-based shading |
| `fig1B_adaptor_protein_phosphorylation_dynamics.py` | Temporal dynamics of adaptor protein phosphosite scores with SD-based shading |
| `fig1C_differential_phosphorylation_volcano.py` | Residue-specific visualization of differential phosphorylation |
| `phosphosite_abundance_significance_dotplot.py` | Phosphosite log2 fold changes and statistical significance (Figs. 1D, 1F, 2A, S1C, S2B) |
| `fig4L_th_mycn_timecourse.R` | Temporal gene expression analysis of the ALK/SLC4A7 pyrimidine axis in TH-MYCN ganglia |
| `figS3ABC_kinase_phosphorylation_network.py` | Correlation-based network analysis and community detection of kinase phosphorylation profiles |
| `figS3DE_plasma_membrane_phosphorylation_network.py` | Correlation-based network analysis and community detection of plasma membrane protein phosphorylation profiles |
| `figS1B_phosphorylation_residue_distribution.py` | Quantitative distribution of serine, threonine and tyrosine phosphorylation sites |
| `figS1A_chromosomal_phosphorylation_mapping.py` | Preparation of chromosomal phosphorylation tracks for Circos visualization in Galaxy |
| `exploratory_functional_enrichment.py` | Exploratory functional enrichment analysis using g:Profiler |
| `prepare_phosphosite_score_matrix.py` | Optional preprocessing utility for phosphosite correlation analysis |

## Running the analysis

```sh
python scripts/alk_phospho_scores.py data/plist.txt --out outputs/alk
python scripts/adaptor_phospho_scores.py data/plist.txt --out outputs/adaptors
python scripts/volcano.py data/plist.txt --out outputs/volcano
python scripts/dotplot.py data/plist.txt --sites data/fig1d_sites.txt --out outputs/fig1d.svg
Rscript scripts/prepare_th_mycn.R
Rscript scripts/th_mycn_timecourse.R --out outputs/Fig4L_timecourse.pdf
python scripts/kinase_network.py data/kinase_heatmap.tsv --out outputs/kinases
python scripts/membrane_network.py data/membrane_heatmap.tsv --out outputs/membrane
python scripts/phosphorylation_distribution.py --out outputs/distribution
python scripts/prepare_circos_tracks.py data/chromosome_tracks.txt --out outputs/circos
```

Individual phosphorylation scores are log2 fold change multiplied by the corresponding −log10(q) at each time point. The ALK curves sum the individual site scores separately for pY, pT and pS; shading is the summed score ± one population SD of the individual site scores (`np.nanstd`, ddof=0). The adaptor script sums scores and sums the within-protein SDs separately by residue type, applying the same protein-wise calculation to the adaptor gene selection. This width is not a pooled SD or an uncertainty estimate for the sum. The exact final adaptor shading calculation has not been independently verified. Both scripts assign the plotted reference score at x=1 to 1 (not a division by control), and export `total_sd.svg`, PDF, PNG and `total_sd.tsv`. The default uses the article time points 15 min, 1 h, 3 h, 6 h and 24 h; `--timepoints notebook` explicitly uses the legacy column-to-axis mapping (see data/README.md).

Networks use Pearson correlation thresholds of 0.70 (kinase) and 0.80 (membrane), unweighted Louvain community detection and force-directed layouts. All-zero sites are excluded by default. Missing network scores are replaced by zero. Cluster numbers may vary between runs; identify the relevant community by site membership rather than its numeric label. The kinase script exports pY and mTOR-labelled views for each applicable cluster. Use `--mtor-genes` to supply a different pathway selection; the default `data/kinase_mtor_labels.txt` contains the kinase-specific selection used for the cluster view.

The ordered figure labels in `data/panel_labels/` are reference labels, not unique dataset IDs. Match them to the full site identifiers in Dataset S1 and provide those IDs to the dot-plot script. Fig. 1F contains ten displayed rows per residue type; the selection is specified by those rows rather than a newly assumed ranking criterion.

Figure 4L uses E-MTAB-3247 and GPL10787. The preparation script downloads the data and creates the RDS inputs.

## Chromosomal visualization (Fig. S1A)

The chromosomal distribution of phosphorylation was visualized using Circos within the Galaxy platform (Galactic Circos). The Python script `prepare_circos_tracks.py` formats three input tracks as chromosome, start, end and value. The tracks were imported into Galaxy and the final circular visualization was completed there. For the general workflow, see the [Galaxy Training Network Circos tutorial](https://training.galaxyproject.org/training-material/topics/visualisation/tutorials/circos/tutorial.html) and [input instructions](data/README.md#chromosomal-tracks). The original Galaxy job settings and reference assembly are not included in this repository.

Software references:

- Rasche H, Hiltemann S. Galactic Circos: User-friendly Circos plots within the Galaxy platform. *GigaScience* 9, giaa065 (2020). https://doi.org/10.1093/gigascience/giaa065
- Krzywinski M et al. Circos: An information aesthetic for comparative genomics. *Genome Research* 19, 1639–1645 (2009). https://doi.org/10.1101/gr.092759.109

## Validation

Run `python tests/smoke_test.py` for synthetic-input checks. See [VALIDATION.md](VALIDATION.md). Exact panel reproduction requires the publication dataset, full site selections and original network annotations. This repository covers the NB1 phosphoproteomics analyses contributed by Joel Johansson.

## Gene expression analysis (Figure 4L)

**Author:** Arne Claeys

**Script:** `fig4L_th_mycn_timecourse.R`

**Data source:** [E-MTAB-3247](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-3247)

This R script reproduces the time-course gene expression analysis of the ALK/SLC4A7 pyrimidine axis in TH-MYCN transgenic and wild-type mouse sympathetic ganglia at 1, 2 and 6 weeks of age.

The analysis focuses on six a priori selected genes: Alk, Slc4a7, Cad, Dhodh, Umps and Rrm2.

### Analysis workflow

- Selection of the highest-mean expression probe per gene.
- Differential expression analysis using limma.
- Moderated F-tests across genotype contrasts at three time points.
- Benjamini–Hochberg correction across the six selected genes.
- Visualization of mean log2 expression ± SEM.

### R dependencies

- tidyverse
- limma
- patchwork
- ggpubr
- statmod

### Input data

The script requires the following preprocessed input files derived from E-MTAB-3247:

- `data/th_mycn.rds`
- `data/th_mycn_pheno.rds`

### Output

- Figure 4L (`results/figs/Fig4L_timecourse_aug2026_v2.pdf`)
- Differential expression statistics, including log2 fold changes, moderated F-statistics and adjusted p-values.
