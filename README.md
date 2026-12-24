# Ballast water multi-locus metabarcoding

This repository contains the code used for the paper **"Multi-locus metabarcoding and
intensive sampling reveal extraordinary diversity carried in the ballast water of a
single vessel."**

It holds the complete R analysis that takes the QIIME2 output through to every figure
and table in the manuscript and its Supplemental Information.

## Citation

> Brown, S., Carney, K.J., Pagenkopp Lohan, K.M., Holzer, K.K., Ruiz, G.M., and
> Darling, J.A. Multi-locus metabarcoding and intensive sampling reveal extraordinary
> diversity carried in the ballast water of a single vessel. *Management of Biological
> Invasions* (in review).

A preprint is available on bioRxiv, posted 11 May 2026:
[doi.org/10.64898/2026.05.07.723533](https://doi.org/10.64898/2026.05.07.723533)
Note that the author list on the preprint differs from the author list above.

## Study in brief

Ballast water from a single crude oil tanker was sampled intensively: 10 plankton net
tows from each of two ballast tanks (20 samples), taken at the Valdez Marine Terminal,
Alaska, after a seven-day voyage from Long Beach, California, in July 2014.

Three amplicons were sequenced for each sample:

| Marker   | Target                   | Primers                |
| -------- | ------------------------ | ---------------------- |
| `all18S` | 18S rRNA, eukaryotes     | All18SF/1560F + All18SR/2035R |
| `SSU`    | 18S rRNA, eukaryotes     | SSU_F04 + SSU_R22      |
| `COI`    | cytochrome c oxidase I, metazoa | mlCOIintF + jgHCO2198 |

The primary analysis is based on **species-level taxonomic assignments**. A
taxonomy-independent analysis using **97% OTUs** is also included, and is reported in
the Supplemental Information rather than alongside the species-level results, because a
fixed similarity threshold corresponds to different evolutionary depths across the COI
and 18S regions.

## Repository contents

| Path | Contents |
| ---- | -------- |
| `QIIME2-multi-locus-analysis-R.Rmd` | The analysis. Everything in the paper is produced here. |
| `QIIME2-multi-locus-analysis-R.md` | Knit output, including all console results and inline tables. |
| `QIIME2-multi-locus-analysis-R_files/` | Figures embedded in the knit output. |
| `Input files/` | QIIME2 artifacts, metadata, and the non-native species list (see below). |
| `R output/` | Every figure, table, and summary CSV written by the analysis. |
| `Cached objects/` | Cached 97% OTU clusterings (see *Caching*). |
| `BW-Oversampling-Analysis.Rproj` | RStudio project file. |
| `BW-oversampling-QIIME2-code.ipynb` | QIIME2 processing of the raw reads, upstream of the R analysis. |
| `BW-oversampling-custom-database-creation.ipynb` | Construction of the custom COI reference database. |

### Input files

Per marker (`all18S`, `SSU`, `mlCOIintF`):

- `BW-*-dada2-table.qza` — DADA2 feature table
- `BW-*-dna-sequences.fasta` — representative ASV sequences
- `BW-*-merged-rooted-tree.qza` — rooted phylogeny
- `BW-*-taxonomy-rescript-naive-bayes-classified.qza` — taxonomy, with the `.qzv`
  visualisation alongside it
- `BW-oversampled-QIIME2-metadata-*.tsv` — sample metadata

Plus `nemesis_species_list.csv`, the list of species with a history of introduction to
North America, compiled from the
[NEMESIS](https://invasions.si.edu/nemesis/) database (accessed October 2024) and used
to screen for putative non-native taxa.

Raw sequence data are deposited in the NCBI Sequence Read Archive under accession
[PRJNA1271602](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1271602).

## Running the analysis

Open the `.Rproj` file and knit `QIIME2-multi-locus-analysis-R.Rmd`. It expects to run
from the repository root, since all paths are relative to it.

Upstream processing was done in **QIIME2 version 2023.7**, except for the `all18S` marker,
which was processed in **QIIME2 2023.5** after removing primers and adapter read-through
with cutadapt. The parameters used at each step are recorded inside the QIIME2 artifacts
themselves. The `all18S` taxonomy `.qzv` has not yet been regenerated and reflects the
earlier processing.

### Package versions

The analysis was run under **R 4.5.2** with **Bioconductor 3.22**.

Package versions are pinned with [renv](https://rstudio.github.io/renv/). To rebuild
the exact library used here:

```r
install.packages("renv")   # if needed
renv::restore()
```

`renv.lock` records every package with its exact version and its source. This matters
for this project because only about half of the dependencies come from CRAN: seven are
from Bioconductor (`phyloseq`, `DESeq2`, `ComplexHeatmap`, `DECIPHER`, `dada2`,
`microbiome`, `Biostrings`) and five from GitHub (`qiime2R`, `speedyseq`, `microViz`,
`ranacapa`, `phyloseq.extended`). Two of the GitHub packages carry development version
numbers that do not identify a release, so the lockfile pins them by commit.

Version differences are not cosmetic here: the OTU richness estimates shifted between
the preprint and this version of the analysis because of a change in `DECIPHER`.

`renv.lock` does not install R itself, so use R 4.5.2 to match exactly.

Every knit ends with a `sessionInfo()` block, recorded in
`QIIME2-multi-locus-analysis-R.md`, documenting the environment that produced that run.

Notes:

- Samples are rarefied to **14,156 reads**, the lowest number observed in a retained
  sample.
- Singletons (ASVs with a total count of one or less per dataset) are removed before
  analysis; what was dropped is reported in `R output/singleton_removal_summary.csv`.
- Bootstrap confidence intervals are seeded, so iNEXT results are reproducible.
- Close `R output/*.xlsx` in Excel before knitting. An open workbook makes
  `write_xlsx()` fail with "cannot open the connection".

### Caching

Clustering ASVs into 97% OTUs runs a DECIPHER alignment, distance matrix, and tree for
each marker, which is by far the slowest step. `cluster_to_otus()` writes each result to
`Cached objects/*.rds` and reuses it on later knits.

The cache is keyed by filename only, not by the contents of its input. **If you change
anything upstream of the clustering, delete `Cached objects/` to force a re-cluster.**

## Outputs

`R output/` is written on every knit. Figures as they appear in the manuscript:

| Figure | File |
| ------ | ---- |
| 1A, 1B | `Combined_rarecurve_species.svg` |
| 1C, 1D | `Combined_rarecurve_Species_grouped.png` |
| 2A | `phylum_NMDS_all_markers.svg` |
| 2C | `species_NMDS_all_markers.svg` |
| 3 | `Combined_phylum_tank_bar_final.svg` |
| 4 | `all_marker_phylum_avg_boxplot_top10.svg` |
| 5 | `NIS_combined_rarecurve.png` |
| S1a, S1b | `Combined_rare_tank.svg`, `Combined_NMDS_tank_plots.svg` |
| S2 A/B/C | `reads_boxplot_tank_marker_no_rarefy.svg`, `observed_boxplot_tank_marker_rarefy.svg`, `shannon_boxplot_tank_marker_rarefy.svg` |
| S3 A/B/C | `reads_boxplot_marker_no_rarefy.svg`, `observed_boxplot_marker_rarefy.svg`, `shannon_boxplot_marker_rarefy.svg` |
| S4 | `all_marker_phylum_avg_boxplot.svg` |
| S5 A/B | `FigS5_OTU_rarecurve.svg` |
| S5 C/D | `FigS5_OTU_rarecurve_combined.svg` |

Figure 2B and 2D (the intersection plots) are drawn inline and appear in the knit
output. Files ending `_edited` were adjusted by hand for publication and are not
regenerated by the analysis.

Tables are collected into two workbooks, one sheet per table:

- `Manuscript_tables.xlsx`
- `Supplementary_tables.xlsx`

The same values are also written as individual CSVs, including
`confidence_sensitivity.csv` (species-level richness recomputed at classifier confidence
thresholds of 0.7, 0.8, 0.9 and 0.95), `asv_species_assignment_rate.csv`,
`table2_species_level.csv`, `table3_species_level.csv`, `table4_species_per_phylum.csv`,
and the `otu_*` and `table_S6*` files underlying the OTU analysis.

## Contact

Sarah Brown — sarahbrown2648@gmail.com
