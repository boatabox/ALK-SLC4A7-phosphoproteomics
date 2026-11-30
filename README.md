# ALK–SLC4A7 phosphoproteomics analysis

Python scripts for the downstream phosphoproteomics analysis of ALK signaling in NB1 neuroblastoma cells. Analysis code contributed by Joel Johansson.

## Publication and source data

Lai W.-Y., Chuang T.-P., Guan J., Johansson J., et al. (2026). *Anaplastic lymphoma kinase harnesses the SLC4A7 bicarbonate transporter and de novo nucleotide synthesis in neuroblastoma.* PNAS 123, e2603409123. https://doi.org/10.1073/pnas.2603409123

The source data for these analyses are the complete phosphoproteomics dataset of ALK stimulation with the ALKAL2 ligand in the NB1 neuroblastoma cell line, provided as **Dataset S1** of the publication (described as “Supplementary dataset 1” in the SI Appendix). The dataset can also be explored through the [CLEAN bioinformatics interface](https://ccgg.ugent.be/shiny/clean/). The source data are available with the [article](https://doi.org/10.1073/pnas.2603409123) and are not redistributed here.

## Input data and preparation

For downstream analysis, the average log2 fold changes, q-values and phosphosite annotations at each time point were manually transferred from the phosphoproteomics Excel spreadsheet (the dataset provided as Dataset S1) into a tab-delimited text file (`plist.txt`). The q-values were transformed to −log10(q) during input preparation, before Python analysis.

Individual phosphorylation scores were calculated by multiplying the average log2 fold change by the corresponding −log10(q) value. The scripts use the transformed values directly; no further logarithmic transformation is required. See [data/README.md](data/README.md) for the input column structure and formats.

## Installation

Python 3.10+:

```sh
python -m pip install -r requirements.txt
```

## Analysis scripts

| Script | Analysis / figure |
|---|---|
| `alk_phospho_scores.py` | ALK mean phosphosite profiles ± SD (Fig. 1B) |
| `adaptor_phospho_scores.py` | Adaptor mean phosphosite profiles ± SD (Fig. 1B) |
| `volcano.py` | Residue-specific volcano plots (Fig. 1C) |
| `dotplot.py` | Phosphosite log2 fold change and significance (Figs. 1D/F, 2A, S1C, S2B) |
| `kinase_network.py` | Kinase correlation network and pY/mTOR cluster views (Fig. S3A–C) |
| `membrane_network.py` | Plasma membrane correlation network and pY cluster views (Fig. S3D–E) |
| `phosphorylation_distribution.py` | Residue counts and pie charts (Fig. S1B) |
| `prepare_circos_tracks.py` | Chromosomal track preparation for Circos in Galaxy (Fig. S1A) |
| `mtor_gene_filter.py` | mTOR pathway gene selection |
| `exploratory_go_enrichment.py` | Gene-list enrichment using g:Profiler |
| `prepare_network_matrix.py` | Optional utility for forming network score matrices |

## Running the analysis

```sh
python scripts/alk_phospho_scores.py data/plist.txt --out outputs/alk
python scripts/adaptor_phospho_scores.py data/plist.txt --out outputs/adaptors
python scripts/volcano.py data/plist.txt --out outputs/volcano
python scripts/dotplot.py data/plist.txt --sites data/fig1d_sites.txt --out outputs/fig1d.svg
python scripts/kinase_network.py data/kinase_heatmap.tsv --out outputs/kinases
python scripts/membrane_network.py data/membrane_heatmap.tsv --out outputs/membrane
python scripts/phosphorylation_distribution.py --out outputs/distribution
python scripts/prepare_circos_tracks.py data/chromosome_tracks.txt --out outputs/circos
```

Individual phosphorylation scores are the average log2 fold change multiplied by the corresponding −log10(q) value at 15 min, 1 h, 3 h, 6 h and 24 h. ALK and adaptor profiles average individual site scores separately by residue type (pY, pT and pS) at each time point. Adaptor profiles pool sites across the selected adaptor genes. The combined profile (`mean_sd.svg`, `mean_sd.tsv`) shows the mean ± one population SD across individual sites, not biological replicates (NumPy `nanmean` and `nanstd`, `ddof=0`). Missing scores are ignored. The zero-fold-change control reference is displayed at x=1 to accommodate a logarithmic time axis. Separate mean ± SD profiles and numerical bounds are also exported.

Networks use Pearson correlation thresholds of 0.70 (kinase) and 0.80 (membrane), unweighted Louvain community detection and force-directed layouts. All-zero sites are excluded by default. Missing network scores are replaced by zero. Cluster numbers may vary between runs; identify the relevant community by site membership rather than its numeric label. The kinase script exports pY and mTOR-labelled views for each applicable cluster. Use `--mtor-genes` to supply the pathway selection if different from the included gene list.

The ordered figure labels in `data/panel_labels/` are reference labels, not unique dataset IDs. Match them to the full site identifiers in Dataset S1 and provide those IDs to the dot-plot script. Fig. 1F contains ten displayed rows per residue type; the selection is specified by those rows rather than a newly assumed ranking criterion.

## Chromosomal visualization (Fig. S1A)

The chromosomal distribution of phosphorylation was visualized using Circos within the Galaxy platform (Galactic Circos). The Python script `prepare_circos_tracks.py` formats three input tracks as chromosome, start, end and value. The tracks were imported into Galaxy and the final circular visualization was completed there. For the general workflow, see the [Galaxy Training Network Circos tutorial](https://training.galaxyproject.org/training-material/topics/visualisation/tutorials/circos/tutorial.html) and [input instructions](data/README.md#chromosomal-tracks). The original Galaxy job settings and reference assembly are not included in this repository.

Software references:

- Rasche H, Hiltemann S. Galactic Circos: User-friendly Circos plots within the Galaxy platform. *GigaScience* 9, giaa065 (2020). https://doi.org/10.1093/gigascience/giaa065
- Krzywinski M et al. Circos: An information aesthetic for comparative genomics. *Genome Research* 19, 1639–1645 (2009). https://doi.org/10.1101/gr.092759.109

## Validation

Run `python tests/smoke_test.py` for synthetic-input checks. See [VALIDATION.md](VALIDATION.md). Exact panel reproduction requires the publication dataset, full site selections and original network annotations. This repository covers the NB1 phosphoproteomics analyses contributed by Joel Johansson.
