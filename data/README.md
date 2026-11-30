# Input formats

The source data are the complete phosphoproteomics dataset of ALK stimulation with ALKAL2 in NB1 neuroblastoma cells, provided as Dataset S1 of the [publication](https://doi.org/10.1073/pnas.2603409123) and described as “Supplementary dataset 1” in the SI Appendix. `plist.txt` was prepared by manually copying average log2 fold changes, q-values and site annotations from the phosphoproteomics Excel spreadsheet into tab-delimited text format and transforming the q-values to −log10(q) before Python analysis. Map the source columns to the tab-delimited formats below. Retain the full site identity, including distinct isoforms or modification entries.

## Wide phosphosite table

One row per unique site; headers (separated by tabs):

```
site_id	gene name	pt	ps	fc 15min	q 15min	fc 1h	q 1h	fc 3h	q 3h	fc 6h	q 6h	fc 24h	q 24h
```

`pt` is S, T or Y; `ps` is the residue position/label. `fc` is average log2 fold change against the appropriate control; `q` stores −log10(q), calculated during preparation of `plist.txt`. The scripts multiply the `fc` and `q` columns directly to calculate individual phosphorylation scores. If starting with raw q-values in Excel, apply `=-LOG10(cell)` once before exporting; for example, a raw q-value of 0.01 becomes 2. Check zero or missing values against the source convention; do not introduce an undocumented replacement. Do not transform a column that already contains −log10(q). The profile scripts use `np.nansum` and `np.nanstd` (population SD). For adaptor profiles, within-protein SDs are added across proteins. An all-missing score slice yields a sum of zero and an undefined SD. The reference score at x=1 is assigned to 1; optional `fc 1min` and `q 1min` columns are used to calculate the reference SD, otherwise the SD is zero. An exact adaptor gene list may be provided with `--genes`; gene aliases must be matched to the source annotation explicitly.

The original `plist.txt` headers included `gene name`, `phospho site`, `fc 15min`, `q 15min`, `fc 30min`, `q 30min`, `fc 1h`, `q 1h`, `fc 6h`, `q 6h`, `fc 24h`, `q 24h`, `ps`, `pt`. The ALK notebook plotted these five measured columns at 15, 60, 180, 360 and 1440 minutes, respectively. For article-labelled input use the default mode; for that exact original positional mapping use `--timepoints notebook` in the profile scripts. Verify the correspondence against Dataset S1 before renaming any source columns. `site_id` is needed for dot plots and matrix preparation, not the protein profiles.

## Dot plots

`--sites` accepts one unique full `site_id` per line, optionally followed by a tab and display label. Preserve panel order. Reference labels from the article are in `panel_labels/` (Fig. 1D, 1F, 2A, S1C, S2B). They are not substitutes for full site IDs: for example, Fig. 1F displays EIF4EBP1_S65 twice. Resolve each row to its original unique dataset identity. Use `--allow-missing` only to omit missing dots, not to impute values. Default color range is ±3 log2 FC.

## Network matrices

First column: unique gene-prefixed site ID (e.g. `ALK_Y1604`, or full identity with a unique suffix). Remaining columns: the five numerical phosphosite scores. Select kinase or plasma-membrane proteins using the corresponding annotation list from the source analysis. The optional helper can prepare matrices from the wide table and a gene list (one symbol per line):

```sh
python scripts/prepare_network_matrix.py data/plist.txt --genes data/kinase_genes.txt --out data/kinase_heatmap.tsv
```

For node highlighting, IDs must contain `_Y` for pY and start with the gene symbol followed by `_` for the mTOR view. Preserve consistent IDs across tables; map to full source identifiers if needed. The included `mtor_genes.txt` supplies the broad pathway list used by the filter; `kinase_mtor_labels.txt` supplies the kinase-specific cluster labels. A different selection may be passed with `--mtor-genes`.

## Chromosomal tracks

`prepare_circos_tracks.py` expects six whitespace-separated columns, without header: three track values, chromosome, start, end. It writes one four-column track per value in the form chromosome/start/end/value. The final figure was rendered using the Circos tool in Galaxy. To prepare a comparable visualization:

1. Run `python scripts/prepare_circos_tracks.py data/chromosome_tracks.txt --out outputs/circos` from the repository root.
2. Import `output_1.txt`, `output_2.txt` and `output_3.txt` into a Galaxy history. Circos accepts whitespace-delimited tracks; if needed, convert them to tab-separated files for Galaxy data handling, e.g. `awk 'BEGIN {OFS="\t"} {$1=$1; print}' outputs/circos/output_1.txt > outputs/circos/output_1.tsv` (repeat for the other tracks).
3. Open Circos in Galaxy and select a karyotype matching the source genomic annotation and coordinate assembly. Ensure that chromosome identifiers agree with the karyotype.
4. Add the three datasets as 2D data tracks, configure their plot types, radial positions, scales and colors to match Fig. S1A, and render the figure. Galaxy supports PNG/SVG output and export of Circos configuration files.

These are general usage instructions based on the [Galaxy Training Network tutorial](https://training.galaxyproject.org/training-material/topics/visualisation/tutorials/circos/tutorial.html), not an export of the original job parameters. The original Galaxy instance, tool version, reference assembly and precise track settings have not been established.

## Residue counts

`phosphorylation_distribution.py` uses the counts printed in Fig. S1B. Alternatively pass a TSV with `residue`, `increased`, `decreased` columns; use pSer, pThr and pTyr. No differential-phosphorylation cutoff is inferred from the counts.
