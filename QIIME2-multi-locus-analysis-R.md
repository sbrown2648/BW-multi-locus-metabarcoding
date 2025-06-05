multi-locus-analysis-R
================
Sarah Brown
2025-06-05

- [1 Load packages](#1-load-packages)
- [2 Import data](#2-import-data)
- [3 Prepare the data](#3-prepare-the-data)
  - [3.1 Label and order variables](#31-label-and-order-variables)
  - [3.2 Examine sample data](#32-examine-sample-data)
  - [3.3 Remove Insecta from all18S
    data](#33-remove-insecta-from-all18s-data)
  - [3.4 Clean COI taxonomy](#34-clean-coi-taxonomy)
  - [3.5 Examine the number of reads and
    ASV’s](#35-examine-the-number-of-reads-and-asvs)
  - [3.6 Create a table displaying the number of reads per
    sample](#36-create-a-table-displaying-the-number-of-reads-per-sample)
  - [3.7 Filter samples](#37-filter-samples)
  - [3.8 Plot rarefaction curves per
    sample](#38-plot-rarefaction-curves-per-sample)
  - [3.9 General taxonomy fix](#39-general-taxonomy-fix)
  - [3.10 Convert ASVs to OTUs using
    speedyseq](#310-convert-asvs-to-otus-using-speedyseq)
  - [3.11 Agglomerate by species](#311-agglomerate-by-species)
- [4 Alpha diversity - no
  rarefaction](#4-alpha-diversity---no-rarefaction)
  - [4.1 Calculate Shannon diversity and the number of species observed
    per
    sample](#41-calculate-shannon-diversity-and-the-number-of-species-observed-per-sample)
  - [4.2 Create alpha diversity
    boxplots](#42-create-alpha-diversity-boxplots)
    - [4.2.1 Shannon diversity: tank and marker
      type](#421-shannon-diversity-tank-and-marker-type)
    - [4.2.2 Shannon diversity: marker
      type](#422-shannon-diversity-marker-type)
    - [4.2.3 Richness: tank and marker
      type](#423-richness-tank-and-marker-type)
    - [4.2.4 Richness: marker type](#424-richness-marker-type)
  - [4.3 Calculate the number of reads per
    sample](#43-calculate-the-number-of-reads-per-sample)
  - [4.4 Create read boxplots](#44-create-read-boxplots)
    - [4.4.1 Reads: tank and marker
      type](#441-reads-tank-and-marker-type)
    - [4.4.2 Reads: marker type](#442-reads-marker-type)
- [5 Rarefy ASVs](#5-rarefy-asvs)
- [6 Rarefy OTUs](#6-rarefy-otus)
  - [6.1 Alpha diversity - with
    rarefaction](#61-alpha-diversity---with-rarefaction)
    - [6.1.1 Calculate Shannon diversity and the number of species
      observed per
      sample](#611-calculate-shannon-diversity-and-the-number-of-species-observed-per-sample)
    - [6.1.2 Create alpha diversity
      boxplots](#612-create-alpha-diversity-boxplots)
  - [6.2 Alpha diversity statistics](#62-alpha-diversity-statistics)
    - [6.2.1 Pairwise Shannon
      diversity](#621-pairwise-shannon-diversity)
    - [6.2.2 Pairwise richness](#622-pairwise-richness)
    - [6.2.3 Shannon - Tank](#623-shannon---tank)
    - [6.2.4 Richness - Tank](#624-richness---tank)
  - [6.3 Rarefaction and extrapolation
    curves](#63-rarefaction-and-extrapolation-curves)
    - [6.3.1 Combined R+E curves](#631-combined-re-curves)
    - [6.3.2 Individual ballast water tanks per
      marker](#632-individual-ballast-water-tanks-per-marker)
  - [6.4 NMDS plots](#64-nmds-plots)
    - [6.4.1 Individual markers](#641-individual-markers)
- [7 Community composition (ASVs from here
  down)](#7-community-composition-asvs-from-here-down)
  - [7.1 Phylum level plots](#71-phylum-level-plots)
    - [7.1.1 Edit Phylum names](#711-edit-phylum-names)
    - [7.1.2 Create a manual color scale
      function](#712-create-a-manual-color-scale-function)
    - [7.1.3 Group by tank and sample
      number](#713-group-by-tank-and-sample-number)
    - [7.1.4 Group by tank and sample number with taxa = \<1% grouped
      together](#714-group-by-tank-and-sample-number-with-taxa--1-grouped-together)
    - [7.1.5 Average community composition for each
      marker](#715-average-community-composition-for-each-marker)
- [8 Multi-set Intersection
  Analysis](#8-multi-set-intersection-analysis)
  - [8.1 Species level](#81-species-level)
    - [8.1.1 Edit Species names](#811-edit-species-names)
    - [8.1.2 Make dataframes, edit to remove
      non-species](#812-make-dataframes-edit-to-remove-non-species)
    - [8.1.3 Using SuperExactTest](#813-using-superexacttest)
  - [8.2 Phylum level](#82-phylum-level)
    - [8.2.1 Using SuperExactTest](#821-using-superexacttest)
- [9 Rarefaction curves - species
  level](#9-rarefaction-curves---species-level)
  - [9.1 Grouped markers](#91-grouped-markers)
    - [9.1.1 Print sample coverage
      values](#911-print-sample-coverage-values)
    - [9.1.2 Point estimation function](#912-point-estimation-function)
  - [9.2 Individual markers](#92-individual-markers)
    - [9.2.1 Point estimation function](#921-point-estimation-function)
- [10 NMDS plots](#10-nmds-plots)
  - [10.1 Combined markers](#101-combined-markers)
    - [10.1.1 Phylum level](#1011-phylum-level)
    - [10.1.2 Species level](#1012-species-level)
- [11 NIS](#11-nis)
  - [11.1 Import the list of NIS](#111-import-the-list-of-nis)
  - [11.2 Filter for NIS](#112-filter-for-nis)
  - [11.3 Find number of reads per
    NIS](#113-find-number-of-reads-per-nis)
  - [11.4 Rarefaction and extrapolation
    curves](#114-rarefaction-and-extrapolation-curves)
    - [11.4.1 Point estimation
      function](#1141-point-estimation-function)
- [12 Make species-level table for each
  dataset](#12-make-species-level-table-for-each-dataset)
  - [12.1 ASV tables with edited
    taxonomy](#121-asv-tables-with-edited-taxonomy)
- [13 Filter ASVs to determine how many were given species-level
  assignments](#13-filter-asvs-to-determine-how-many-were-given-species-level-assignments)
- [14 Filter ASVs for NIS to get individual ASVs for each
  NIS](#14-filter-asvs-for-nis-to-get-individual-asvs-for-each-nis)

# 1 Load packages

``` r
library(qiime2R)
library(ggplot2)
library(vegan)
```

    ## Loading required package: permute

    ## Loading required package: lattice

    ## This is vegan 2.6-6.1

``` r
library(plyr)
library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following objects are masked from 'package:plyr':
    ## 
    ##     arrange, count, desc, failwith, id, mutate, rename, summarise,
    ##     summarize

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(scales)
library(grid)
library(reshape2)
library(phyloseq)
library(phyloseq.extended)
```

    ## 
    ## Attaching package: 'phyloseq.extended'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     UniFrac

``` r
library(tidyr)
```

    ## 
    ## Attaching package: 'tidyr'

    ## The following object is masked from 'package:reshape2':
    ## 
    ##     smiths

``` r
library(viridis)
```

    ## Loading required package: viridisLite

    ## 
    ## Attaching package: 'viridis'

    ## The following object is masked from 'package:scales':
    ## 
    ##     viridis_pal

``` r
library(DESeq2)
```

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## Loading required package: BiocGenerics

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:dplyr':
    ## 
    ##     combine, intersect, setdiff, union

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, intersect, is.unsorted, lapply, Map, mapply,
    ##     match, mget, order, paste, pmax, pmax.int, pmin, pmin.int,
    ##     Position, rank, rbind, Reduce, rownames, sapply, setdiff, table,
    ##     tapply, union, unique, unsplit, which.max, which.min

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:tidyr':
    ## 
    ##     expand

    ## The following objects are masked from 'package:dplyr':
    ## 
    ##     first, rename

    ## The following object is masked from 'package:plyr':
    ## 
    ##     rename

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## The following objects are masked from 'package:dplyr':
    ## 
    ##     collapse, desc, slice

    ## The following object is masked from 'package:plyr':
    ## 
    ##     desc

    ## The following object is masked from 'package:grDevices':
    ## 
    ##     windows

    ## Loading required package: GenomicRanges

    ## Loading required package: GenomeInfoDb

    ## Loading required package: SummarizedExperiment

    ## Loading required package: MatrixGenerics

    ## Loading required package: matrixStats

    ## 
    ## Attaching package: 'matrixStats'

    ## The following object is masked from 'package:dplyr':
    ## 
    ##     count

    ## The following object is masked from 'package:plyr':
    ## 
    ##     count

    ## 
    ## Attaching package: 'MatrixGenerics'

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
    ##     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
    ##     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
    ##     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
    ##     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
    ##     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
    ##     colWeightedMeans, colWeightedMedians, colWeightedSds,
    ##     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
    ##     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
    ##     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
    ##     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
    ##     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
    ##     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
    ##     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
    ##     rowWeightedSds, rowWeightedVars

    ## Loading required package: Biobase

    ## Welcome to Bioconductor
    ## 
    ##     Vignettes contain introductory material; view with
    ##     'browseVignettes()'. To cite Bioconductor, see
    ##     'citation("Biobase")', and for packages 'citation("pkgname")'.

    ## 
    ## Attaching package: 'Biobase'

    ## The following object is masked from 'package:MatrixGenerics':
    ## 
    ##     rowMedians

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     anyMissing, rowMedians

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     sampleNames

``` r
library(patchwork)
library(RColorBrewer)
library(ComplexHeatmap)
```

    ## ========================================
    ## ComplexHeatmap version 2.20.0
    ## Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
    ## Github page: https://github.com/jokergoo/ComplexHeatmap
    ## Documentation: http://jokergoo.github.io/ComplexHeatmap-reference
    ## 
    ## If you use it in published research, please cite either one:
    ## - Gu, Z. Complex Heatmap Visualization. iMeta 2022.
    ## - Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
    ##     genomic data. Bioinformatics 2016.
    ## 
    ## 
    ## The new InteractiveComplexHeatmap package can directly export static 
    ## complex heatmaps into an interactive Shiny app with zero effort. Have a try!
    ## 
    ## This message can be suppressed by:
    ##   suppressPackageStartupMessages(library(ComplexHeatmap))
    ## ========================================

``` r
library(plotly)
```

    ## 
    ## Attaching package: 'plotly'

    ## The following object is masked from 'package:ComplexHeatmap':
    ## 
    ##     add_heatmap

    ## The following object is masked from 'package:IRanges':
    ## 
    ##     slice

    ## The following object is masked from 'package:S4Vectors':
    ## 
    ##     rename

    ## The following objects are masked from 'package:plyr':
    ## 
    ##     arrange, mutate, rename, summarise

    ## The following object is masked from 'package:ggplot2':
    ## 
    ##     last_plot

    ## The following object is masked from 'package:stats':
    ## 
    ##     filter

    ## The following object is masked from 'package:graphics':
    ## 
    ##     layout

``` r
library(seecolor)
library(tibble)
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ forcats   1.0.0     ✔ readr     2.1.5
    ## ✔ lubridate 1.9.4     ✔ stringr   1.5.1
    ## ✔ purrr     1.0.2

    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ lubridate::%within%()    masks IRanges::%within%()
    ## ✖ plotly::arrange()        masks dplyr::arrange(), plyr::arrange()
    ## ✖ readr::col_factor()      masks scales::col_factor()
    ## ✖ IRanges::collapse()      masks dplyr::collapse()
    ## ✖ Biobase::combine()       masks BiocGenerics::combine(), dplyr::combine()
    ## ✖ purrr::compact()         masks plyr::compact()
    ## ✖ matrixStats::count()     masks dplyr::count(), plyr::count()
    ## ✖ IRanges::desc()          masks dplyr::desc(), plyr::desc()
    ## ✖ purrr::discard()         masks scales::discard()
    ## ✖ S4Vectors::expand()      masks tidyr::expand()
    ## ✖ dplyr::failwith()        masks plyr::failwith()
    ## ✖ plotly::filter()         masks dplyr::filter(), stats::filter()
    ## ✖ S4Vectors::first()       masks dplyr::first()
    ## ✖ dplyr::id()              masks plyr::id()
    ## ✖ dplyr::lag()             masks stats::lag()
    ## ✖ plotly::mutate()         masks dplyr::mutate(), plyr::mutate()
    ## ✖ BiocGenerics::Position() masks ggplot2::Position(), base::Position()
    ## ✖ purrr::reduce()          masks GenomicRanges::reduce(), IRanges::reduce()
    ## ✖ plotly::rename()         masks S4Vectors::rename(), dplyr::rename(), plyr::rename()
    ## ✖ lubridate::second()      masks S4Vectors::second()
    ## ✖ lubridate::second<-()    masks S4Vectors::second<-()
    ## ✖ plotly::slice()          masks IRanges::slice(), dplyr::slice()
    ## ✖ plotly::summarise()      masks dplyr::summarise(), plyr::summarise()
    ## ✖ dplyr::summarize()       masks plyr::summarize()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(ggh4x)
library(kableExtra)
```

    ## 
    ## Attaching package: 'kableExtra'
    ## 
    ## The following object is masked from 'package:dplyr':
    ## 
    ##     group_rows

``` r
library(patchwork)
library(microViz)
```

    ## microViz version 0.12.3 - Copyright (C) 2021-2024 David Barnett
    ## Attaching package: 'microViz'
    ## The following object is masked from 'package:plotly':
    ## 
    ## add_paths
    ## ! Website: https://david-barnett.github.io/microViz
    ## ✔ Useful?  For citation details, run: `citation("microViz")`
    ## ✖ Silence? `suppressPackageStartupMessages(library(microViz))`

``` r
library(SuperExactTest)
```

    ## 
    ## Attaching package: 'SuperExactTest'
    ## 
    ## The following objects are masked from 'package:lubridate':
    ## 
    ##     intersect, union
    ## 
    ## The following objects are masked from 'package:GenomicRanges':
    ## 
    ##     intersect, union
    ## 
    ## The following object is masked from 'package:GenomeInfoDb':
    ## 
    ##     intersect
    ## 
    ## The following objects are masked from 'package:IRanges':
    ## 
    ##     intersect, union
    ## 
    ## The following objects are masked from 'package:S4Vectors':
    ## 
    ##     intersect, union
    ## 
    ## The following objects are masked from 'package:BiocGenerics':
    ## 
    ##     intersect, union
    ## 
    ## The following objects are masked from 'package:dplyr':
    ## 
    ##     intersect, union
    ## 
    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, union

``` r
library(speedyseq)
```

    ## 
    ## Attaching package: 'speedyseq'
    ## 
    ## The following objects are masked from 'package:phyloseq':
    ## 
    ##     filter_taxa, plot_bar, plot_heatmap, plot_tree, psmelt, tax_glom,
    ##     tip_glom, transform_sample_counts

``` r
library(DECIPHER)
```

    ## Loading required package: Biostrings
    ## Loading required package: XVector
    ## 
    ## Attaching package: 'XVector'
    ## 
    ## The following object is masked from 'package:purrr':
    ## 
    ##     compact
    ## 
    ## The following object is masked from 'package:plyr':
    ## 
    ##     compact
    ## 
    ## 
    ## Attaching package: 'Biostrings'
    ## 
    ## The following object is masked from 'package:grid':
    ## 
    ##     pattern
    ## 
    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

``` r
library(dada2)
```

    ## Loading required package: Rcpp

``` r
library(microbiome)
```

    ## 
    ## microbiome R package (microbiome.github.com)
    ##     
    ## 
    ## 
    ##  Copyright (C) 2011-2023 Leo Lahti, 
    ##     Sudarshan Shetty et al. <microbiome.github.io>
    ## 
    ## 
    ## Attaching package: 'microbiome'
    ## 
    ## The following object is masked from 'package:Biostrings':
    ## 
    ##     coverage
    ## 
    ## The following object is masked from 'package:SummarizedExperiment':
    ## 
    ##     coverage
    ## 
    ## The following object is masked from 'package:GenomicRanges':
    ## 
    ##     coverage
    ## 
    ## The following objects are masked from 'package:IRanges':
    ## 
    ##     coverage, transform
    ## 
    ## The following object is masked from 'package:S4Vectors':
    ## 
    ##     transform
    ## 
    ## The following objects are masked from 'package:phyloseq.extended':
    ## 
    ##     plot_composition, top_taxa
    ## 
    ## The following object is masked from 'package:scales':
    ## 
    ##     alpha
    ## 
    ## The following object is masked from 'package:vegan':
    ## 
    ##     diversity
    ## 
    ## The following object is masked from 'package:ggplot2':
    ## 
    ##     alpha
    ## 
    ## The following object is masked from 'package:base':
    ## 
    ##     transform

``` r
library(Biostrings)

set.seed(163984)
```

# 2 Import data

all18S

``` r
all18S_physeq <- qza_to_phyloseq(
  features="Input files/BW-all18S-dada2-table.qza",
  tree="Input files/BW-all18S-merged-rooted-tree.qza",
  taxonomy="Input files/BW-all18S-taxonomy-rescript-naive-bayes-classified.qza",
  metadata = "Input files/BW-oversampled-QIIME2-metadata-all18S.tsv"
)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Add rep seqs to the refseq phyloseq slot; will need this to cluster ASVs into OTUs later
all18S_reference_seqs <- readDNAStringSet(file = "Input files/BW-all18S-dna-sequences.fasta",
  format = "fasta", nrec = -1L, skip = 0L, seek.first.rec = FALSE, use.names = TRUE)

#Add to the refseq file slot
all18S_physeq <- merge_phyloseq(all18S_physeq, all18S_reference_seqs)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Check the refseqs slot to make sure the sequence data loaded correctly
refseq(all18S_physeq)
```

    ## DNAStringSet object of length 1384:
    ##        width seq                                            names               
    ##    [1]   222 GATTTGTCTGGTTAATTCCGTT...GTAGCGGATGGAAGTTTGAGG 843c18b7b27552d9f...
    ##    [2]   214 GATTTGTCTGGTTAATTCCGTT...GTAGCGGATGGAAGTTTGAAG 7e314052650ef5478...
    ##    [3]   214 GATTTGTCTGGTTAATTCCGTT...GTAGCGGATGGAAGTTTGAGG b1500db5fb480b4df...
    ##    [4]   214 GATTTGTCTGGTTAATTCCGTT...GTAGCGGATGGAAGTTTGAGG d5d5526b6bd2f30c9...
    ##    [5]   212 GATTTGTCTGGTTAATTCCGAT...GTCTAGCAGCATGAGATTGAG 513d599a2f40cc0b7...
    ##    ...   ... ...
    ## [1380]   298 CCACCGAGATCTACACCGTGAG...TGCTAATCTCGTATGCCGTCT e1ae5e94ba9145ace...
    ## [1381]   298 CCACCGAGATCTACACTCATCG...TGCTAATCTCGTATGCCGTCT ca0e1b1de6e1af1b5...
    ## [1382]   298 CCACCGAGATCTACACACTATC...TGCTAATCTCGTATGCCGTCT 72d310b67a27c4fe9...
    ## [1383]   298 CCACCGAGATCTACACTCATCG...TGCTAATCTCGTATGCCGTCT 2be329966dcd42f1b...
    ## [1384]   298 CCACCGAGATCTACACATCGTA...TGCTAATCTCGTATGCCGTCT fbd8d3d8c51ef2527...

SSU 18S

``` r
SSU_physeq <- qza_to_phyloseq(
  features="Input files/BW-SSU-dada2-table.qza",
  tree="Input files/BW-SSU-merged-rooted-tree.qza",
  taxonomy="Input files/BW-SSU-taxonomy-rescript-naive-bayes-classified.qza",
  metadata = "Input files/BW-oversampled-QIIME2-metadata-SSU.tsv"
)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Add rep seqs to the refseq phyloseq slot; will need this to cluster ASVs into OTUs later
SSU_reference_seqs <- readDNAStringSet(file = "Input files/BW-SSU-dna-sequences.fasta",
  format = "fasta", nrec = -1L, skip = 0L, seek.first.rec = FALSE, use.names = TRUE)

#Add to the refseq file slot
SSU_physeq <- merge_phyloseq(SSU_physeq, SSU_reference_seqs)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Check the refseqs slot to make sure the sequence data loaded correctly
refseq(SSU_physeq)
```

    ## DNAStringSet object of length 296:
    ##       width seq                                             names               
    ##   [1]   362 ATGCATGTCTAAGTACAAGCCT...AGCATGAGAAACGGCTACCACA 8433cdade9572b1f4...
    ##   [2]   391 ATGCATGTCTAAGTTCACACTG...AGCATGAGAAACGGCTACCACA f1ac0c6ce04327d5b...
    ##   [3]   390 ATGCATGTGTAAGTATAAATAT...AGCATGAGAAACGGCTACCACA 085dc3c4a227bd9bc...
    ##   [4]   311 ATGCAAGTTTGGATAACTGTGG...AGCATGAGAAACGGCTACCACA 58d6e0387f7a80314...
    ##   [5]   397 ATGCATGTGTAAGTATAAATAT...AGCATGAGAAACGGCTACCACA 594413b20811ba219...
    ##   ...   ... ...
    ## [292]   364 ATGCATGTCTAAGTACAAGCCT...AGCCTTAAAAACGGCTACCACA a82beb7d14fc79487...
    ## [293]   364 ATGCATGTCTAAGTACAAGCCT...AGCCTTAAAAACGGCTACCACA 7aa3faf98bd08da19...
    ## [294]   362 ATGCATGTCCAAGTACAAGCCT...AGCCTTAAAAACGGCTACCACA cdb79c4ad7d71774e...
    ## [295]   362 ATGCATGTCCAAGTACAAGCCT...AGCCTTAAAAACGGCTACCACA 14e844a2a1fbad485...
    ## [296]   306 ATGCATGTCCAAGTACAAGCCT...AGCCTTAAAAACGGCTACCACA 9e0f24f51b3cf245c...

COI Leray

``` r
Leray_physeq <- qza_to_phyloseq(
  features="Input files/BW-CO1-mlCOIintF-dada2-table.qza",
  tree="Input files/BW-CO1-Leray-merged-rooted-tree.qza",
  taxonomy="Input files/BW-CO1-Leray-taxonomy-rescript-naive-bayes-classified.qza",
  metadata = "Input files/BW-oversampled-QIIME2-metadata-mlCOIintF.tsv"
)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Add rep seqs to the refseq phyloseq slot; will need this to cluster ASVs into OTUs later
Leray_reference_seqs <- readDNAStringSet(file = "Input files/BW-Leray-dna-sequences.fasta",
  format = "fasta", nrec = -1L, skip = 0L, seek.first.rec = FALSE, use.names = TRUE)

#Add to the refseq file slot
Leray_physeq <- merge_phyloseq(Leray_physeq, Leray_reference_seqs)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Check the refseqs slot to make sure the sequence data loaded correctly
refseq(Leray_physeq)
```

    ## DNAStringSet object of length 1400:
    ##        width seq                                            names               
    ##    [1]   304 TCCCACAACAATTGTTAAGGCA...GAACTATTTGAACAGGAACGT 9b85804d4e5defac4...
    ##    [2]   357 AAAAAATAAAACCCAAAAAATG...ATGTATATAATTTACTGGGTT f3d2b4f711278fe2a...
    ##    [3]   234 TCCTTTCTAGACTTGCATAGGA...ACCTTCTTGTTGGTGGTTCTT 579a7a28903a187b3...
    ##    [4]   252 AAAAAAGCCGATTTTGACCGGA...GCAAACATAATGACCACAATT e01f3272cd797fff0...
    ##    [5]   234 CCCCCAAAAAAAGGGAAAAATA...ATTTTTTGGCCACCCCGAAGT a2c6f3be5f8d4c23d...
    ##    ...   ... ...
    ## [1396]   309 ACTTTCTACAGTGGGCCACCCA...GATTCTTTATCAACATCTATT cfd414d002e8cb05a...
    ## [1397]   309 ACTTTCAACAGTGGGACACCCA...GATTCTTTATCAACATCTATT 70993ac138dad001e...
    ## [1398]   309 ACTTTCAACAGTAGGACACCCA...GATTCTTTATCAACATCTATT 12eb3aaec4f6d80c0...
    ## [1399]   309 ACTTTCAACAGTGGGCCACCCA...GATTCTTTATCAACATCTATT 6f02200b48edfc339...
    ## [1400]   309 ACTTTCAACAGTAGGTCACCCA...GATTCTTTATCAACATCTATT 24b008f3a5f38ef5c...

# 3 Prepare the data

## 3.1 Label and order variables

Now we can relabel the variables; if you type in the name of the
phyloseq object for each loci, you will see that sample_data is the
matrix that holds the information that we want to change, so we need to
include sample_data in our code here.

all18S

``` r
#Check the rank names to make sure they are accurate
rank_names(all18S_physeq)
```

    ## [1] "Kingdom" "Phylum"  "Class"   "Order"   "Family"  "Genus"   "Species"

``` r
#Check the sample data
sample_data(all18S_physeq)
```

    ## Sample Data:        [ 20 samples by 3 sample variables ]:
    ##              ID        Tank  Sample_number
    ##              <fct>     <fct> <fct>        
    ##  1 VMT-57-01 VMT-57-01 57    1            
    ##  2 VMT-57-02 VMT-57-02 57    2            
    ##  3 VMT-57-03 VMT-57-03 57    3            
    ##  4 VMT-57-04 VMT-57-04 57    4            
    ##  5 VMT-57-05 VMT-57-05 57    5            
    ##  6 VMT-57-06 VMT-57-06 57    6            
    ##  7 VMT-57-07 VMT-57-07 57    7            
    ##  8 VMT-57-08 VMT-57-08 57    8            
    ##  9 VMT-57-09 VMT-57-09 57    9            
    ## 10 VMT-57-10 VMT-57-10 57    10           
    ## 11 VMT-58-01 VMT-58-01 58    1            
    ## 12 VMT-58-02 VMT-58-02 58    2            
    ## 13 VMT-58-03 VMT-58-03 58    3            
    ## 14 VMT-58-04 VMT-58-04 58    4            
    ## 15 VMT-58-05 VMT-58-05 58    5            
    ## 16 VMT-58-06 VMT-58-06 58    6            
    ## 17 VMT-58-07 VMT-58-07 58    7            
    ## 18 VMT-58-08 VMT-58-08 58    8            
    ## 19 VMT-58-09 VMT-58-09 58    9            
    ## 20 VMT-58-10 VMT-58-10 58    10

``` r
#Order factors
sample_data(all18S_physeq)$Sample_number <- factor(sample_data(all18S_physeq)$Sample_number, 
               levels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"),
               labels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
sample_data(all18S_physeq)$Tank <- factor(sample_data(all18S_physeq)$Tank, 
               levels = c("57", "58"),
               labels = c("Tank 57", "Tank 58"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

SSU 18S

``` r
#Check the rank names to make sure they are accurate
rank_names(SSU_physeq)
```

    ## [1] "Kingdom" "Phylum"  "Class"   "Order"   "Family"  "Genus"   "Species"

``` r
#Check the sample data
sample_data(SSU_physeq)
```

    ## Sample Data:        [ 20 samples by 3 sample variables ]:
    ##              ID        Tank  Sample_number
    ##              <fct>     <fct> <fct>        
    ##  1 VMT-57-01 VMT-57-01 57    1            
    ##  2 VMT-57-02 VMT-57-02 57    2            
    ##  3 VMT-57-03 VMT-57-03 57    3            
    ##  4 VMT-57-04 VMT-57-04 57    4            
    ##  5 VMT-57-05 VMT-57-05 57    5            
    ##  6 VMT-57-06 VMT-57-06 57    6            
    ##  7 VMT-57-07 VMT-57-07 57    7            
    ##  8 VMT-57-08 VMT-57-08 57    8            
    ##  9 VMT-57-09 VMT-57-09 57    9            
    ## 10 VMT-57-10 VMT-57-10 57    10           
    ## 11 VMT-58-01 VMT-58-01 58    1            
    ## 12 VMT-58-02 VMT-58-02 58    2            
    ## 13 VMT-58-03 VMT-58-03 58    3            
    ## 14 VMT-58-04 VMT-58-04 58    4            
    ## 15 VMT-58-05 VMT-58-05 58    5            
    ## 16 VMT-58-06 VMT-58-06 58    6            
    ## 17 VMT-58-07 VMT-58-07 58    7            
    ## 18 VMT-58-08 VMT-58-08 58    8            
    ## 19 VMT-58-09 VMT-58-09 58    9            
    ## 20 VMT-58-10 VMT-58-10 58    10

``` r
#Order factors
sample_data(SSU_physeq)$Sample_number <- factor(sample_data(SSU_physeq)$Sample_number, 
               levels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"),
               labels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
sample_data(SSU_physeq)$Tank <- factor(sample_data(SSU_physeq)$Tank, 
               levels = c("57", "58"),
               labels = c("Tank 57", "Tank 58"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

COI Leray

``` r
#Check the rank names to make sure they are accurate
rank_names(Leray_physeq)
```

    ## [1] "Kingdom" "Phylum"  "Class"   "Order"   "Family"  "Genus"   "Species"

``` r
#Check the sample data
sample_data(Leray_physeq)
```

    ## Sample Data:        [ 18 samples by 3 sample variables ]:
    ##                ID          Tank  Sample_number
    ##                <fct>       <fct> <fct>        
    ##  1 VMT57-01-80 VMT57-01-80 57    1            
    ##  2 VMT57-02-80 VMT57-02-80 57    2            
    ##  3 VMT57-03-80 VMT57-03-80 57    3            
    ##  4 VMT57-04-80 VMT57-04-80 57    4            
    ##  5 VMT57-05-80 VMT57-05-80 57    5            
    ##  6 VMT57-06-80 VMT57-06-80 57    6            
    ##  7 VMT57-08-80 VMT57-08-80 57    8            
    ##  8 VMT57-09-80 VMT57-09-80 57    9            
    ##  9 VMT57-10-80 VMT57-10-80 57    10           
    ## 10 VMT58-01-80 VMT58-01-80 58    1            
    ## 11 VMT58-02-80 VMT58-02-80 58    2            
    ## 12 VMT58-03-80 VMT58-03-80 58    3            
    ## 13 VMT58-04-80 VMT58-04-80 58    4            
    ## 14 VMT58-05-80 VMT58-05-80 58    5            
    ## 15 VMT58-06-80 VMT58-06-80 58    6            
    ## 16 VMT58-07-80 VMT58-07-80 58    7            
    ## 17 VMT58-09-80 VMT58-09-80 58    9            
    ## 18 VMT58-10-80 VMT58-10-80 58    10

``` r
#Order factors
sample_data(Leray_physeq)$Sample_number <- factor(sample_data(Leray_physeq)$Sample_number, 
               levels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"),
               labels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
sample_data(Leray_physeq)$Tank <- factor(sample_data(Leray_physeq)$Tank, 
               levels = c("57", "58"),
               labels = c("Tank 57", "Tank 58"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

## 3.2 Examine sample data

Check the tax_table for any unwanted ASVs (those representing Archaea or
Bacteria):

``` r
#View the table and then search Bacteria and Archaea
View(tax_table(all18S_physeq))
View(tax_table(SSU_physeq))
View(tax_table(Leray_physeq))
```

## 3.3 Remove Insecta from all18S data

Already removed Insecta from COI data; removing them from all18S as
well, since we’re not interested in Insecta. No Insecta in SSU, only
need to clean all18S.

``` r
all18S_physeq <- subset_taxa(all18S_physeq, Class != "Insecta")
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

## 3.4 Clean COI taxonomy

COI taxonomy includes numbers; removing these.

``` r
#Remove numbers from F230 taxonomy
tax_table(Leray_physeq)[, colnames(tax_table(Leray_physeq))] <- gsub(tax_table(Leray_physeq)[, colnames(tax_table(Leray_physeq))],     pattern = "_[0-9]+", replacement = "")
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the relabeled F230 tax_table
knitr::kable(head(tax_table(Leray_physeq))) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:left;">
Kingdom
</th>
<th style="text-align:left;">
Phylum
</th>
<th style="text-align:left;">
Class
</th>
<th style="text-align:left;">
Order
</th>
<th style="text-align:left;">
Family
</th>
<th style="text-align:left;">
Genus
</th>
<th style="text-align:left;">
Species
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
9b85804d4e5defac49902b89dee63109
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
f3d2b4f711278fe2a1c5e266c65a1f76
</td>
<td style="text-align:left;">
Unassigned
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
579a7a28903a187b3adbca24ae495e58
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
e01f3272cd797fff000a63d9d34096db
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
a2c6f3be5f8d4c23ddccc92e127e8c42
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
dac20203a9b64b64c35c3ac243bb99f8
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
<td style="text-align:left;">
NA
</td>
</tr>
</tbody>
</table>

</div>

``` r
View(tax_table(Leray_physeq))

#Cleaning a second time because there were still numbers (after a -) that weren't removed the first time; changing the code slightly to accommadate for this
tax_table(Leray_physeq)[, colnames(tax_table(Leray_physeq))] <- gsub(tax_table(Leray_physeq)[, colnames(tax_table(Leray_physeq))],     pattern = "_[-0-9]+", replacement = "")
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

## 3.5 Examine the number of reads and ASV’s

Show the total number of reads and ASV’s per sample in a bar plot.

all18S

``` r
readsumsdf = data.frame(nreads = sort(taxa_sums(all18S_physeq), TRUE), 
                        sorted = 1:ntaxa(all18S_physeq), type = "ASVs")
readsumsdf = rbind(readsumsdf, data.frame(nreads = sort(sample_sums(all18S_physeq),
                        TRUE), sorted = 1:nsamples(all18S_physeq), type = "Samples"))
title = "Total number of reads"
p = ggplot(readsumsdf, aes(x = sorted, y = nreads)) + geom_bar(stat = "identity")
p + ggtitle(title) + scale_y_log10() + facet_wrap(~type, 1, scales = "free")
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_bar()`).

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20read%20barplot-1.png)<!-- -->

``` r
readsumsdf_ASVs <- readsumsdf %>% 
    filter(type == "ASVs")  

#How many ASVs appear 0 times?
length(which(readsumsdf_ASVs$nreads <= 0))
```

    ## [1] 0

``` r
#How many singletons are present?
length(which(readsumsdf_ASVs$nreads <= 1))
```

    ## [1] 0

``` r
#How many doubletons are present?
length(which(readsumsdf_ASVs$nreads == 2))
```

    ## [1] 7

SSU

``` r
readsumsdf = data.frame(nreads = sort(taxa_sums(SSU_physeq), TRUE), 
                        sorted = 1:ntaxa(SSU_physeq), type = "ASVs")
readsumsdf = rbind(readsumsdf, data.frame(nreads = sort(sample_sums(SSU_physeq), 
                        TRUE), sorted = 1:nsamples(SSU_physeq), type = "Samples"))
title = "Total number of reads"
p = ggplot(readsumsdf, aes(x = sorted, y = nreads)) + geom_bar(stat = "identity")
p + ggtitle(title) + scale_y_log10() + facet_wrap(~type, 1, scales = "free")
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20read%20barplot-1.png)<!-- -->

``` r
readsumsdf_ASVs <- readsumsdf %>% 
    filter(type == "ASVs")  

#How many ASVs appear 0 times?
length(which(readsumsdf_ASVs$nreads <= 0))
```

    ## [1] 0

``` r
#How many singletons are present?
length(which(readsumsdf_ASVs$nreads <= 1))
```

    ## [1] 2

``` r
#How many doubletons are present?
length(which(readsumsdf_ASVs$nreads == 2))
```

    ## [1] 17

Leray

``` r
readsumsdf = data.frame(nreads = sort(taxa_sums(Leray_physeq), TRUE), 
                        sorted = 1:ntaxa(Leray_physeq), type = "ASVs")
readsumsdf = rbind(readsumsdf, data.frame(nreads = sort(sample_sums(Leray_physeq), 
                        TRUE), sorted = 1:nsamples(Leray_physeq), type = "Samples"))
title = "Total number of reads"
p = ggplot(readsumsdf, aes(x = sorted, y = nreads)) + geom_bar(stat = "identity")
p + ggtitle(title) + scale_y_log10() + facet_wrap(~type, 1, scales = "free")
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20read%20barplot-1.png)<!-- -->

``` r
readsumsdf_ASVs <- readsumsdf %>% 
    filter(type == "ASVs")  

#How many ASVs appear 0 times?
length(which(readsumsdf_ASVs$nreads <= 0))
```

    ## [1] 0

``` r
#How many singletons are present?
length(which(readsumsdf_ASVs$nreads <= 1))
```

    ## [1] 1

``` r
#How many doubletons are present?
length(which(readsumsdf_ASVs$nreads == 2))
```

    ## [1] 52

## 3.6 Create a table displaying the number of reads per sample

all18S

``` r
#Sum reads and sort by samples with least to greatest number of reads
all18S_samples_reads <- sort(sample_sums(all18S_physeq))

#Create table 
knitr::kable(all18S_samples_reads) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:right;">
x
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
VMT-58-09
</td>
<td style="text-align:right;">
0
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-02
</td>
<td style="text-align:right;">
30976
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-08
</td>
<td style="text-align:right;">
33065
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-10
</td>
<td style="text-align:right;">
34767
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-09
</td>
<td style="text-align:right;">
36885
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-04
</td>
<td style="text-align:right;">
38870
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-07
</td>
<td style="text-align:right;">
39592
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-03
</td>
<td style="text-align:right;">
41258
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-05
</td>
<td style="text-align:right;">
43026
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-01
</td>
<td style="text-align:right;">
44345
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-05
</td>
<td style="text-align:right;">
44393
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-10
</td>
<td style="text-align:right;">
44450
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-04
</td>
<td style="text-align:right;">
44950
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-08
</td>
<td style="text-align:right;">
46758
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-06
</td>
<td style="text-align:right;">
47502
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-07
</td>
<td style="text-align:right;">
48174
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-02
</td>
<td style="text-align:right;">
51582
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-01
</td>
<td style="text-align:right;">
51934
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-06
</td>
<td style="text-align:right;">
53974
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-03
</td>
<td style="text-align:right;">
56313
</td>
</tr>
</tbody>
</table>

</div>

SSU

``` r
#Sum reads and sort by samples with least to greatest number of reads
SSU_samples_reads <- sort(sample_sums(SSU_physeq))

#Create table 
knitr::kable(SSU_samples_reads) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:right;">
x
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
VMT-58-03
</td>
<td style="text-align:right;">
16107
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-09
</td>
<td style="text-align:right;">
17033
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-08
</td>
<td style="text-align:right;">
19034
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-10
</td>
<td style="text-align:right;">
19076
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-01
</td>
<td style="text-align:right;">
21900
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-07
</td>
<td style="text-align:right;">
22612
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-06
</td>
<td style="text-align:right;">
22862
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-07
</td>
<td style="text-align:right;">
23121
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-10
</td>
<td style="text-align:right;">
23640
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-06
</td>
<td style="text-align:right;">
23900
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-04
</td>
<td style="text-align:right;">
24126
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-05
</td>
<td style="text-align:right;">
24509
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-09
</td>
<td style="text-align:right;">
24901
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-02
</td>
<td style="text-align:right;">
26259
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-58-08
</td>
<td style="text-align:right;">
28099
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-04
</td>
<td style="text-align:right;">
28302
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-05
</td>
<td style="text-align:right;">
28611
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-03
</td>
<td style="text-align:right;">
32471
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-02
</td>
<td style="text-align:right;">
39511
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT-57-01
</td>
<td style="text-align:right;">
43974
</td>
</tr>
</tbody>
</table>

</div>

Leray

``` r
#Sum reads and sort by samples with least to greatest number of reads
Leray_samples_reads <- sort(sample_sums(Leray_physeq))

#Create table 
knitr::kable(Leray_samples_reads) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:right;">
x
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
VMT58-02-80
</td>
<td style="text-align:right;">
2871
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-01-80
</td>
<td style="text-align:right;">
9698
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-01-80
</td>
<td style="text-align:right;">
9978
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-04-80
</td>
<td style="text-align:right;">
14156
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-03-80
</td>
<td style="text-align:right;">
14515
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-09-80
</td>
<td style="text-align:right;">
16765
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-05-80
</td>
<td style="text-align:right;">
17080
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-09-80
</td>
<td style="text-align:right;">
17826
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-06-80
</td>
<td style="text-align:right;">
19566
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-07-80
</td>
<td style="text-align:right;">
20903
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-02-80
</td>
<td style="text-align:right;">
22142
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-10-80
</td>
<td style="text-align:right;">
22186
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT58-03-80
</td>
<td style="text-align:right;">
22225
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-05-80
</td>
<td style="text-align:right;">
22473
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-06-80
</td>
<td style="text-align:right;">
22585
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-10-80
</td>
<td style="text-align:right;">
23944
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-08-80
</td>
<td style="text-align:right;">
26713
</td>
</tr>
<tr>
<td style="text-align:left;">
VMT57-04-80
</td>
<td style="text-align:right;">
29591
</td>
</tr>
</tbody>
</table>

</div>

## 3.7 Filter samples

``` r
#Remove samples with low numbers of reads, including controls; using 10,000 reads as my cutoff

all18S_physeq_filt <- subset_samples(all18S_physeq, ID != "VMT-58-09") 
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_physeq_filt <- subset_samples(Leray_physeq, ID != "VMT58-02-80") 
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_physeq_filt <- subset_samples(Leray_physeq_filt, ID != "VMT58-01-80") 
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_physeq_filt <- subset_samples(Leray_physeq_filt, ID != "VMT57-01-80") 
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

## 3.8 Plot rarefaction curves per sample

all18S

``` r
#Graph all18S, color coded by Tank
all18S_rare <- ggrare(all18S_physeq_filt, step = 100, color = "Tank", label = "ID", se = FALSE) 
```

    ## rarefying sample VMT-57-01

    ## rarefying sample VMT-57-02

    ## rarefying sample VMT-57-03

    ## rarefying sample VMT-57-04

    ## rarefying sample VMT-57-05

    ## rarefying sample VMT-57-06

    ## rarefying sample VMT-57-07

    ## rarefying sample VMT-57-08

    ## rarefying sample VMT-57-09

    ## rarefying sample VMT-57-10

    ## rarefying sample VMT-58-01

    ## rarefying sample VMT-58-02

    ## rarefying sample VMT-58-03

    ## rarefying sample VMT-58-04

    ## rarefying sample VMT-58-05

    ## rarefying sample VMT-58-06

    ## rarefying sample VMT-58-07

    ## rarefying sample VMT-58-08

    ## rarefying sample VMT-58-10

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20rarecurve-1.png)<!-- -->

``` r
all18S_rare2 <- all18S_rare + 
  scale_color_brewer(palette = "Dark2") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  labs(x ="Number of Reads")


print(all18S_rare2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20rarecurve-2.png)<!-- -->

``` r
#Save as an png file
ggsave(filename="R output/all18S_per_sample_rarecurve.png", plot=all18S_rare2, width=9, height=6, device=png)
```

SSU

``` r
#Graph all18S, color coded by Tank
SSU_rare <- ggrare(SSU_physeq, step = 100, color = "Tank", label = "ID", se = FALSE) 
```

    ## rarefying sample VMT-57-01

    ## rarefying sample VMT-57-02

    ## rarefying sample VMT-57-03

    ## rarefying sample VMT-57-04

    ## rarefying sample VMT-57-05
    ## rarefying sample VMT-57-06

    ## rarefying sample VMT-57-07

    ## rarefying sample VMT-57-08

    ## rarefying sample VMT-57-09

    ## rarefying sample VMT-57-10

    ## rarefying sample VMT-58-01

    ## rarefying sample VMT-58-02

    ## rarefying sample VMT-58-03

    ## rarefying sample VMT-58-04

    ## rarefying sample VMT-58-05

    ## rarefying sample VMT-58-06

    ## rarefying sample VMT-58-07

    ## rarefying sample VMT-58-08

    ## rarefying sample VMT-58-09

    ## rarefying sample VMT-58-10

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20rarecurve-1.png)<!-- -->

``` r
SSU_rare2 <- SSU_rare + 
  scale_color_brewer(palette = "Dark2") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  labs(x ="Number of Reads")


print(SSU_rare2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20rarecurve-2.png)<!-- -->

``` r
#Save as an png file
ggsave(filename="R output/SSU_per_sample_rarecurve.png", plot=SSU_rare2, width=9, height=6, device=png)
```

Leray

``` r
#Graph all18S, color coded by Tank
Leray_rare <- ggrare(Leray_physeq_filt, step = 100, color = "Tank", label = "ID", se = FALSE) 
```

    ## rarefying sample VMT57-02-80

    ## rarefying sample VMT57-03-80

    ## rarefying sample VMT57-04-80

    ## rarefying sample VMT57-05-80

    ## rarefying sample VMT57-06-80

    ## rarefying sample VMT57-08-80

    ## rarefying sample VMT57-09-80

    ## rarefying sample VMT57-10-80

    ## rarefying sample VMT58-03-80

    ## rarefying sample VMT58-04-80

    ## rarefying sample VMT58-05-80

    ## rarefying sample VMT58-06-80
    ## rarefying sample VMT58-07-80

    ## rarefying sample VMT58-09-80

    ## rarefying sample VMT58-10-80

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20rarecurve-1.png)<!-- -->

``` r
Leray_rare2 <- Leray_rare + 
  scale_color_brewer(palette = "Dark2") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  labs(x ="Number of Reads")


print(Leray_rare2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20rarecurve-2.png)<!-- -->

``` r
#Save as an png file
ggsave(filename="R output/Leray_per_sample_rarecurve.png", plot=Leray_rare2, width=9, height=6, device=png)
```

## 3.9 General taxonomy fix

Some of the taxonomic levels in the phyloseq object have NA’s or short
values such as “g\_” which are uninformative when graphing taxonomy at
those levels. The tax_fix function from the microViz package fills in
these unknown values with useful information from higher taxonomic
levels.

This should be run prior to running any code for generating community
composition barcharts, heatmaps, or any other analysis involving the
visualization of community composition.

all18S

``` r
#Fix the labels
all18S_physeq_fix <- tax_fix(all18S_physeq_filt)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the relabeled tax_table
knitr::kable(head(tax_table(all18S_physeq_fix))) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:left;">
Kingdom
</th>
<th style="text-align:left;">
Phylum
</th>
<th style="text-align:left;">
Class
</th>
<th style="text-align:left;">
Order
</th>
<th style="text-align:left;">
Family
</th>
<th style="text-align:left;">
Genus
</th>
<th style="text-align:left;">
Species
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
843c18b7b27552d9f2cf64ef005db328
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Cercozoa
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Paradiniidae
</td>
<td style="text-align:left;">
Paradinium
</td>
<td style="text-align:left;">
uncultured_marine
</td>
</tr>
<tr>
<td style="text-align:left;">
7e314052650ef5478a38522c6de6498b
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Cercozoa
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Paradiniidae
</td>
<td style="text-align:left;">
Paradinium
</td>
<td style="text-align:left;">
uncultured_marine
</td>
</tr>
<tr>
<td style="text-align:left;">
b1500db5fb480b4df64eb0db747b69e2
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Cercozoa
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Paradiniidae
</td>
<td style="text-align:left;">
Paradinium
</td>
<td style="text-align:left;">
Paradinium_poucheti
</td>
</tr>
<tr>
<td style="text-align:left;">
d5d5526b6bd2f30c9ac59b01e63f8324
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Cercozoa
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Paradiniidae
</td>
<td style="text-align:left;">
Paradinium
</td>
<td style="text-align:left;">
Paradinium_poucheti
</td>
</tr>
<tr>
<td style="text-align:left;">
513d599a2f40cc0b79703bffd3386dac
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Cercozoa
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Paradiniidae
</td>
<td style="text-align:left;">
Paradinium
</td>
<td style="text-align:left;">
Paradinium_poucheti
</td>
</tr>
<tr>
<td style="text-align:left;">
4868b26011ec2b9bf16749b986fadd95
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Cercozoa
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Ascetosporea
</td>
<td style="text-align:left;">
Paradiniidae
</td>
<td style="text-align:left;">
Paradinium
</td>
<td style="text-align:left;">
Paradinium_poucheti
</td>
</tr>
</tbody>
</table>

</div>

``` r
#View the tax_table
View(tax_table(all18S_physeq_fix))
```

SSU

``` r
#Fix the labels
SSU_physeq_fix <- tax_fix(SSU_physeq)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the relabeled tax_table
knitr::kable(head(tax_table(SSU_physeq_fix))) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:left;">
Kingdom
</th>
<th style="text-align:left;">
Phylum
</th>
<th style="text-align:left;">
Class
</th>
<th style="text-align:left;">
Order
</th>
<th style="text-align:left;">
Family
</th>
<th style="text-align:left;">
Genus
</th>
<th style="text-align:left;">
Species
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
8433cdade9572b1f46c354e92583456d
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Arthropoda
</td>
<td style="text-align:left;">
Maxillopoda
</td>
<td style="text-align:left;">
Calanoida
</td>
<td style="text-align:left;">
Calanoida
</td>
<td style="text-align:left;">
Calanoida
</td>
<td style="text-align:left;">
Calanoida Genus
</td>
</tr>
<tr>
<td style="text-align:left;">
f1ac0c6ce04327d5b85240bfdf8274ac
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Chaetognatha
</td>
<td style="text-align:left;">
Sagittoidea
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Sagitta_sp.
</td>
</tr>
<tr>
<td style="text-align:left;">
085dc3c4a227bd9bc912bf0191edbe6a
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Chaetognatha
</td>
<td style="text-align:left;">
Sagittoidea
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Sagitta_sp.
</td>
</tr>
<tr>
<td style="text-align:left;">
58d6e0387f7a803141776b0d3e97c3bc
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Chaetognatha
</td>
<td style="text-align:left;">
Sagittoidea
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Sagitta_sp.
</td>
</tr>
<tr>
<td style="text-align:left;">
594413b20811ba219ebe866ccbe6c71b
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Chaetognatha
</td>
<td style="text-align:left;">
Sagittoidea
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Sagitta_sp.
</td>
</tr>
<tr>
<td style="text-align:left;">
c3862f67c04c92c8a6e6039be9e435ee
</td>
<td style="text-align:left;">
d\_\_Eukaryota
</td>
<td style="text-align:left;">
Chaetognatha
</td>
<td style="text-align:left;">
Sagittoidea
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Aphragmophora
</td>
<td style="text-align:left;">
Sagitta_sp.
</td>
</tr>
</tbody>
</table>

</div>

``` r
#View the tax_table
View(tax_table(SSU_physeq_fix))
```

Leray

``` r
#Fix the labels
Leray_physeq_fix <- tax_fix(Leray_physeq_filt)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the relabeled tax_table
knitr::kable(head(tax_table(Leray_physeq_fix))) %>% 
  kableExtra::kable_styling("striped") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:left;">
Kingdom
</th>
<th style="text-align:left;">
Phylum
</th>
<th style="text-align:left;">
Class
</th>
<th style="text-align:left;">
Order
</th>
<th style="text-align:left;">
Family
</th>
<th style="text-align:left;">
Genus
</th>
<th style="text-align:left;">
Species
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
9b85804d4e5defac49902b89dee63109
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
</tr>
<tr>
<td style="text-align:left;">
f3d2b4f711278fe2a1c5e266c65a1f76
</td>
<td style="text-align:left;">
Unassigned
</td>
<td style="text-align:left;">
Unassigned Kingdom
</td>
<td style="text-align:left;">
Unassigned Kingdom
</td>
<td style="text-align:left;">
Unassigned Kingdom
</td>
<td style="text-align:left;">
Unassigned Kingdom
</td>
<td style="text-align:left;">
Unassigned Kingdom
</td>
<td style="text-align:left;">
Unassigned Kingdom
</td>
</tr>
<tr>
<td style="text-align:left;">
579a7a28903a187b3adbca24ae495e58
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
</tr>
<tr>
<td style="text-align:left;">
e01f3272cd797fff000a63d9d34096db
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
</tr>
<tr>
<td style="text-align:left;">
a2c6f3be5f8d4c23ddccc92e127e8c42
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
</tr>
<tr>
<td style="text-align:left;">
dac20203a9b64b64c35c3ac243bb99f8
</td>
<td style="text-align:left;">
Metazoa
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
<td style="text-align:left;">
Metazoa Kingdom
</td>
</tr>
</tbody>
</table>

</div>

``` r
#View the tax_table
View(tax_table(Leray_physeq_fix))
```

## 3.10 Convert ASVs to OTUs using speedyseq

OTUs will be used for the iNEXT rarefaction curves - see the section
“Rarefaction and extrapolation curves”

all18S

``` r
dna <- refseq(all18S_physeq_filt)
nproc <- 1 # Increase to use multiple processors
aln <- DECIPHER::AlignSeqs(dna, processors = nproc)
```

    ## Determining distance matrix based on shared 8-mers:
    ## ================================================================================
    ## 
    ## Time difference of 12.54 secs
    ## 
    ## Clustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 0.97 secs
    ## 
    ## Aligning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 138.2 secs
    ## 
    ## Iteration 1 of 2:
    ## 
    ## Determining distance matrix based on alignment:
    ## ================================================================================
    ## 
    ## Time difference of 9.85 secs
    ## 
    ## Reclustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 3.87 secs
    ## 
    ## Realigning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 82.94 secs
    ## 
    ## Iteration 2 of 2:
    ## 
    ## Determining distance matrix based on alignment:
    ## ================================================================================
    ## 
    ## Time difference of 8.58 secs
    ## 
    ## Reclustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 2.73 secs
    ## 
    ## Realigning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 20.08 secs
    ## 
    ## Refining the alignment:
    ## ================================================================================
    ## 
    ## Time difference of 2.45 secs

``` r
d <- DECIPHER::DistanceMatrix(aln, processors = nproc)
```

    ## ================================================================================
    ## 
    ## Time difference of 7.35 secs

``` r
clusters <- DECIPHER::TreeLine(
  myDistMatrix = d, 
  method = "complete",
  type = "clusters",
  cutoff = 0.03, # corresponds to 97% OTUs
  processors = nproc
)
```

    ## ================================================================================
    ## 
    ## Time difference of 0.16 secs

``` r
#Merge taxa to get the merged phyloseq object
ps_all18S_OTU <- merge_taxa_vec(
  all18S_physeq_filt, 
  group = clusters$cluster,
  tax_adjust = 2
)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

SSU

``` r
dna <- refseq(SSU_physeq)
nproc <- 1 # Increase to use multiple processors
aln <- DECIPHER::AlignSeqs(dna, processors = nproc)
```

    ## Determining distance matrix based on shared 8-mers:
    ## ================================================================================
    ## 
    ## Time difference of 4.32 secs
    ## 
    ## Clustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 0.25 secs
    ## 
    ## Aligning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 42.71 secs
    ## 
    ## Iteration 1 of 2:
    ## 
    ## Determining distance matrix based on alignment:
    ## ================================================================================
    ## 
    ## Time difference of 1.19 secs
    ## 
    ## Reclustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 0.6 secs
    ## 
    ## Realigning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 22.77 secs
    ## 
    ## Iteration 2 of 2:
    ## 
    ## Determining distance matrix based on alignment:
    ## ================================================================================
    ## 
    ## Time difference of 0.32 secs
    ## 
    ## Reclustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 0.26 secs
    ## 
    ## Realigning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 10.21 secs
    ## 
    ## Refining the alignment:
    ## ================================================================================
    ## 
    ## Time difference of 3.96 secs

``` r
d <- DECIPHER::DistanceMatrix(aln, processors = nproc)
```

    ## ================================================================================
    ## 
    ## Time difference of 0.36 secs

``` r
clusters <- DECIPHER::TreeLine(
  myDistMatrix = d, 
  method = "complete",
  type = "clusters",
  cutoff = 0.03, # corresponds to 97% OTUs
  processors = nproc
)
```

    ## ================================================================================
    ## 
    ## Time difference of 0.02 secs

``` r
#Merge taxa to get the merged phyloseq object
ps_SSU_OTU <- merge_taxa_vec(
  SSU_physeq, 
  group = clusters$cluster,
  tax_adjust = 2
)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

Leray

``` r
dna <- refseq(Leray_physeq_filt)
nproc <- 1 # Increase to use multiple processors
aln <- DECIPHER::AlignSeqs(dna, processors = nproc)
```

    ## Determining distance matrix based on shared 8-mers:
    ## ================================================================================
    ## 
    ## Time difference of 62.71 secs
    ## 
    ## Clustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 1.49 secs
    ## 
    ## Aligning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 48.27 secs
    ## 
    ## Iteration 1 of 2:
    ## 
    ## Determining distance matrix based on alignment:
    ## ================================================================================
    ## 
    ## Time difference of 8.92 secs
    ## 
    ## Reclustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 1.54 secs
    ## 
    ## Realigning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 26.73 secs
    ## 
    ## Iteration 2 of 2:
    ## 
    ## Determining distance matrix based on alignment:
    ## ================================================================================
    ## 
    ## Time difference of 10.92 secs
    ## 
    ## Reclustering into groups by similarity:
    ## ================================================================================
    ## 
    ## Time difference of 1.63 secs
    ## 
    ## Realigning Sequences:
    ## ================================================================================
    ## 
    ## Time difference of 14.87 secs
    ## 
    ## Refining the alignment:
    ## ================================================================================
    ## 
    ## Time difference of 10.44 secs

``` r
d <- DECIPHER::DistanceMatrix(aln, processors = nproc)
```

    ## ================================================================================
    ## 
    ## Time difference of 10.23 secs

``` r
clusters <- DECIPHER::TreeLine(
  myDistMatrix = d, 
  method = "complete",
  type = "clusters",
  cutoff = 0.03, # corresponds to 97% OTUs
  processors = nproc
)
```

    ## ================================================================================
    ## 
    ## Time difference of 0.58 secs

``` r
#Merge taxa to get the merged phyloseq object
ps_Leray_OTU <- merge_taxa_vec(
  Leray_physeq_filt, 
  group = clusters$cluster,
  tax_adjust = 2
)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

## 3.11 Agglomerate by species

This concatenates the data at the species level, rather than having
multiple ASVs listed for each species.

all18S

``` r
#Examining BCC in each individual sample 
all18S_physeq_sp <- all18S_physeq_fix %>%
  tax_glom(taxrank = "Species")                  #Agglomerate at species level
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the tax_table
View(tax_table(all18S_physeq_sp))
```

SSU

``` r
#Examining BCC in each individual sample 
SSU_physeq_sp <- SSU_physeq_fix %>%
  tax_glom(taxrank = "Species")                   #Agglomerate at species level
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the tax_table
View(tax_table(SSU_physeq_sp))
```

Leray

``` r
#Examining BCC in each individual sample 
Leray_physeq_sp <- Leray_physeq_fix %>%
  tax_glom(taxrank = "Species")                   #Agglomerate at species level
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the tax_table
View(tax_table(Leray_physeq_sp))
```

# 4 Alpha diversity - no rarefaction

We’ll use the Shannon diversity index (based on richness AND evenness;
examines how many different taxa are present and how evenly they’re
distributed within a sample) to analyze alpha diversity between variable
types. This means it considers both the number of species and the
inequality between species abundances.

## 4.1 Calculate Shannon diversity and the number of species observed per sample

Using the estimate_richness function in the phyloseq package to
calculate Shannon diversity. The estimate_richness function can also
take measures “Chao1” “ACE” “Simpson” and “Fisher”.

Note that running this code results in an error message stating that the
provided data does not have any singletons. See here for more
information:

<https://github.com/benjjneb/dada2/issues/214>

<https://forum.qiime2.org/t/singletons-and-diversity-richness-indices/2971/9>

all18S

``` r
#Change the - in the sample names to _ to prevent the estimate_richness function from changing the - to a . during the calculation of Observed richness
sample_names(all18S_physeq_sp) <- paste(gsub("-", "_", sample_names(all18S_physeq_sp)), sep = "_")

#Calculating richness - Shannon diversity and number of observations (Observed) in a new dataframe
all18S_richness <- data.frame(estimate_richness(all18S_physeq_sp, measures = c("Shannon", "Observed")))

all18S_richness <- setNames(cbind(rownames(all18S_richness), all18S_richness, row.names = NULL), 
                     c("ID", "Observed", "Shannon"))

#Add the sample metadata to the dataframe
s <- data.frame(sample_data(all18S_physeq_sp))
s <- setNames(cbind(rownames(s), s, row.names = NULL), 
              c("ID", "sample_id", "Tank", "Sample_number"))

all18S_alphadiv <- merge(s, all18S_richness, by = "ID")
```

SSU

``` r
#Change the - in the sample names to _ to prevent the estimate_richness function from changing the - to a . during the calculation of Observed richness
sample_names(SSU_physeq_sp) <- paste(gsub("-", "_", sample_names(SSU_physeq_sp)), sep = "_")

#Calculating richness - Shannon diversity and number of observations (Observed) in a new dataframe
SSU_richness <- data.frame(estimate_richness(SSU_physeq_sp, measures = c("Shannon", "Observed")))

SSU_richness <- setNames(cbind(rownames(SSU_richness), SSU_richness, row.names = NULL), 
                     c("ID", "Observed", "Shannon"))

#Add the sample metadata to the dataframe
s <- data.frame(sample_data(SSU_physeq_sp))
s <- setNames(cbind(rownames(s), s, row.names = NULL), 
              c("ID", "sample_id", "Tank", "Sample_number"))

SSU_alphadiv <- merge(s, SSU_richness, by = "ID")
```

Leray

``` r
#Change the - in the sample names to _ to prevent the estimate_richness function from changing the - to a . during the calculation of Observed richness
sample_names(Leray_physeq_sp) <- paste(gsub("-", "_", sample_names(Leray_physeq_sp)), sep = "_")

#Calculating richness - Shannon diversity and number of observations (Observed) in a new dataframe
Leray_richness <- data.frame(estimate_richness(Leray_physeq_sp, measures = c("Shannon", "Observed")))

Leray_richness <- setNames(cbind(rownames(Leray_richness), Leray_richness, row.names = NULL), 
                     c("ID", "Observed", "Shannon"))

#Add the sample metadata to the dataframe
s <- data.frame(sample_data(Leray_physeq_sp))
s <- setNames(cbind(rownames(s), s, row.names = NULL), 
              c("ID", "sample_id", "Tank", "Sample_number"))

Leray_alphadiv <- merge(s, Leray_richness, by = "ID")
```

Combine dataframes:

``` r
#Add a column identifiying the marker type to each dataframe
all18S_alphadiv$marker <- "all18S"
SSU_alphadiv$marker <- "SSU"
Leray_alphadiv$marker <- "Leray"

#Combine dataframes
marker_18S_alpha <- merge(all18S_alphadiv, SSU_alphadiv,   
                    by = c("ID", "sample_id", "Tank", "Sample_number", "Observed",
                           "Shannon", "marker"), all=TRUE)

all_marker_alpha <- merge(marker_18S_alpha, Leray_alphadiv,   
                         by = c("ID", "sample_id", "Tank", "Sample_number",
                                "Observed","Shannon", "marker"), all=TRUE)

#Order factors
all_marker_alpha$marker <- factor(all_marker_alpha$marker, 
                      levels = c("all18S", "SSU", "Leray"),
                      labels = c("all18S", "SSU", "Leray")) 
```

## 4.2 Create alpha diversity boxplots

### 4.2.1 Shannon diversity: tank and marker type

``` r
#Plot
shannon_box <- ggplot(data=all_marker_alpha, aes(x=marker, y=Shannon), alpha=0.1) +   geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  facet_wrap(~Tank, scale="free") +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())
```

    ## Warning: The `size` argument of `element_rect()` is deprecated as of ggplot2 3.4.0.
    ## ℹ Please use the `linewidth` argument instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
print(shannon_box)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Shannon%20boxplot%20tank%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/shannon_boxplot_tank_marker_no_rarefy.svg", 
       plot=shannon_box, width=6, height=4, device=svg)
```

### 4.2.2 Shannon diversity: marker type

``` r
#Plot
shannon_box_marker <- ggplot(data=all_marker_alpha, aes(x=marker, y=Shannon), 
                             alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  scale_y_continuous(limits = c(0, 3)) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(shannon_box_marker)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/shannon%20boxplot%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/shannon_boxplot_marker_no_rarefy.svg", 
       plot=shannon_box_marker, width=6, height=4, device=svg)
```

### 4.2.3 Richness: tank and marker type

``` r
#Plot
observed_box <- ggplot(data=all_marker_alpha, aes(x=marker, y=Observed), 
                      alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  facet_wrap(~Tank, scale="free") +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(observed_box)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/richness%20boxplot%20tank%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/observed_boxplot_tank_marker_no_rarefy.svg", 
       plot=observed_box, width=6, height=4, device=svg)
```

### 4.2.4 Richness: marker type

``` r
#Plot
observed_box_marker <- ggplot(data=all_marker_alpha, aes(x=marker, y=Observed), 
                             alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  scale_y_continuous(limits = c(0, 100)) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(observed_box_marker)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/richness%20boxplot%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/observed_boxplot_marker_no_rarefy.svg", 
       plot=observed_box_marker, width=6, height=4, device=svg)
```

## 4.3 Calculate the number of reads per sample

``` r
#Sum reads and sort by samples with least to greatest number of reads
all18S_samples_reads <- sort(sample_sums(all18S_physeq_sp))
SSU_samples_reads <- sort(sample_sums(SSU_physeq_sp))
Leray_samples_reads <- sort(sample_sums(Leray_physeq_sp))

#Create dataframes
all18S_reads_df <- data.frame(sample_sums(all18S_physeq_sp))
SSU_reads_df <- data.frame(sample_sums(SSU_physeq_sp))
Leray_reads_df <- data.frame(sample_sums(Leray_physeq_sp))

#Rename columns in read dataframes
all18S_reads_df <- all18S_reads_df %>% 
  rename_at('sample_sums.all18S_physeq_sp.', ~'reads')

SSU_reads_df <- SSU_reads_df %>% 
  rename_at('sample_sums.SSU_physeq_sp.', ~'reads')

Leray_reads_df <- Leray_reads_df %>% 
  rename_at('sample_sums.Leray_physeq_sp.', ~'reads')

#Make column out of the row names
all18S_reads_df <- tibble::rownames_to_column(all18S_reads_df, "ID")

SSU_reads_df <- tibble::rownames_to_column(SSU_reads_df, "ID")

Leray_reads_df <- tibble::rownames_to_column(Leray_reads_df, "ID")

#Combine with the alphadiv dataframes
all18S_alpha_reads <- merge(all18S_alphadiv, all18S_reads_df, by = "ID")

SSU_alpha_reads <- merge(SSU_alphadiv, SSU_reads_df, by = "ID")

Leray_alpha_reads <- merge(Leray_alphadiv, Leray_reads_df, by = "ID")


#Combine dataframes
marker_18S_w_reads <- merge(all18S_alpha_reads, SSU_alpha_reads,   
                    by = c("ID", "sample_id", "Tank", "Sample_number", "Observed",
                           "Shannon", "reads", "marker"), all=TRUE)

all_marker_w_reads <- merge(marker_18S_w_reads, Leray_alpha_reads,   
                    by = c("ID", "sample_id", "Tank", "Sample_number",
                           "Observed", "Shannon", "reads", "marker"), all=TRUE)

#Order factors
all_marker_w_reads$marker <- factor(all_marker_w_reads$marker, 
                      levels = c("all18S", "SSU", "Leray"),
                      labels = c("all18S", "SSU", "Leray")) 
```

## 4.4 Create read boxplots

### 4.4.1 Reads: tank and marker type

``` r
#Plot
reads_tank_box <- ggplot(data=all_marker_w_reads, 
                    aes(x=marker, y=reads), alpha=0.1) + 
  labs(y = "Reads") +
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=Tank)) +
  facet_wrap(~Tank, scale="free") +
  #scale_y_continuous(limits = c(0, 100)) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))

print(reads_tank_box)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/reads%20boxplot%20tank%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/reads_boxplot_tank_marker_no_rarefy.svg", 
       plot=reads_tank_box, width=6, height=4, device=svg)
```

### 4.4.2 Reads: marker type

``` r
#Plot
reads_marker_box <- ggplot(data=all_marker_w_reads, 
                    aes(x=marker, y=reads), alpha=0.1) + 
  labs(y = "Reads") +
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  #scale_y_continuous(limits = c(0, 100)) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))

print(reads_marker_box)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/reads%20boxplot%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/reads_boxplot_marker_no_rarefy.svg", 
       plot=reads_marker_box, width=6, height=4, device=svg)
```

# 5 Rarefy ASVs

``` r
#Previous analyses were done with rarefaction after agglomerating by species
#all18S_rare <- rarefy_even_depth(all18S_physeq_sp, rngseed = 1643, sample.size = 14156)
#SSU_rare <- rarefy_even_depth(SSU_physeq_sp, rngseed = 1643, sample.size = 14156)
#Leray_rare <- rarefy_even_depth(Leray_physeq_sp, rngseed = 1643, sample.size = 14156)

#Rarefy first
all18S_rare_ASV <- rarefy_even_depth(all18S_physeq_fix, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## 16OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_rare_ASV <- rarefy_even_depth(SSU_physeq_fix, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## 15OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_rare_ASV <- rarefy_even_depth(Leray_physeq_fix, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## 116OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Then agglomerate
all18S_rare <- all18S_rare_ASV %>%
  tax_glom(taxrank = "Species")
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_rare <- SSU_rare_ASV %>%
  tax_glom(taxrank = "Species")
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_rare <- Leray_rare_ASV %>%
  tax_glom(taxrank = "Species")
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

# 6 Rarefy OTUs

Analyses under this section are done using OTUs.

``` r
all18S_rare_OTU <- rarefy_even_depth(ps_all18S_OTU, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## 7OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_rare_OTU <- rarefy_even_depth(ps_SSU_OTU, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## 13OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_rare_OTU <- rarefy_even_depth(ps_Leray_OTU, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## 54OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View the tax_tables
View(tax_table(all18S_rare_OTU))
View(tax_table(SSU_rare_OTU))
View(tax_table(Leray_rare_OTU))
```

## 6.1 Alpha diversity - with rarefaction

### 6.1.1 Calculate Shannon diversity and the number of species observed per sample

First, creating copies of the rarefied physeq objects so that changes
applied here don’t affect later code.

``` r
all18S_rare_alpha <- all18S_rare_OTU
SSU_rare_alpha <- SSU_rare_OTU
Leray_rare_alpha <- Leray_rare_OTU
```

all18S

``` r
#Change the - in the sample names to _ to prevent the estimate_richness function from changing the - to a . during the calculation of Observed richness
sample_names(all18S_rare_alpha) <- paste(gsub("-", "_", sample_names(all18S_rare_alpha)), sep = "_")

#Calculating richness - Shannon diversity and number of observations (Observed) in a new dataframe
all18S_richness_rare <- data.frame(estimate_richness(all18S_rare_alpha, measures = c("Shannon", "Observed")))

all18S_richness_rare <- setNames(cbind(rownames(all18S_richness_rare), all18S_richness_rare, row.names = NULL), 
                     c("ID", "Observed", "Shannon"))

#Add the sample metadata to the dataframe
s <- data.frame(sample_data(all18S_rare_alpha))
s <- setNames(cbind(rownames(s), s, row.names = NULL), 
              c("ID", "sample_id", "Tank", "Sample_number"))

all18S_alphadiv_rare <- merge(s, all18S_richness_rare, by = "ID")
```

SSU

``` r
#Change the - in the sample names to _ to prevent the estimate_richness function from changing the - to a . during the calculation of Observed richness
sample_names(SSU_rare_alpha) <- paste(gsub("-", "_", sample_names(SSU_rare_alpha)), sep = "_")

#Calculating richness - Shannon diversity and number of observations (Observed) in a new dataframe
SSU_richness_rare <- data.frame(estimate_richness(SSU_rare_alpha, measures = c("Shannon", "Observed")))

SSU_richness_rare <- setNames(cbind(rownames(SSU_richness_rare), SSU_richness_rare, row.names = NULL), 
                     c("ID", "Observed", "Shannon"))

#Add the sample metadata to the dataframe
s <- data.frame(sample_data(SSU_rare_alpha))
s <- setNames(cbind(rownames(s), s, row.names = NULL), 
              c("ID", "sample_id", "Tank", "Sample_number"))

SSU_alphadiv_rare <- merge(s, SSU_richness_rare, by = "ID")
```

Leray

``` r
#Change the - in the sample names to _ to prevent the estimate_richness function from changing the - to a . during the calculation of Observed richness
sample_names(Leray_rare_alpha) <- paste(gsub("-", "_", sample_names(Leray_rare_alpha)), sep = "_")

#Calculating richness - Shannon diversity and number of observations (Observed) in a new dataframe
Leray_richness_rare <- data.frame(estimate_richness(Leray_rare_alpha, measures = c("Shannon", "Observed")))

Leray_richness_rare <- setNames(cbind(rownames(Leray_richness_rare), Leray_richness_rare, row.names = NULL), 
                     c("ID", "Observed", "Shannon"))

#Add the sample metadata to the dataframe
s <- data.frame(sample_data(Leray_rare_alpha))
s <- setNames(cbind(rownames(s), s, row.names = NULL), 
              c("ID", "sample_id", "Tank", "Sample_number"))

Leray_alphadiv_rare <- merge(s, Leray_richness_rare, by = "ID")
```

Combine dataframes:

``` r
#Add a column identifiying the marker type to each dataframe
all18S_alphadiv_rare$marker <- "all18S"
SSU_alphadiv_rare$marker <- "SSU"
Leray_alphadiv_rare$marker <- "Leray"

#Combine dataframes
marker_18S_alpha_rare <- merge(all18S_alphadiv_rare, SSU_alphadiv_rare,   
                    by = c("ID", "sample_id", "Tank", "Sample_number", "Observed",
                           "Shannon", "marker"), all=TRUE)

all_marker_alpha_rare <- merge(marker_18S_alpha_rare, Leray_alphadiv_rare,   
                         by = c("ID", "sample_id", "Tank", "Sample_number",
                                "Observed","Shannon", "marker"), all=TRUE)

#Order factors
all_marker_alpha_rare$marker <- factor(all_marker_alpha_rare$marker, 
                      levels = c("all18S", "SSU", "Leray"),
                      labels = c("all18S", "SSU", "Leray"))
```

### 6.1.2 Create alpha diversity boxplots

#### 6.1.2.1 Shannon diversity: tank and marker type

``` r
#Plot
shannon_box_rare <- ggplot(data=all_marker_alpha_rare, 
                           aes(x=marker, y=Shannon), alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  facet_wrap(~Tank, scale="free") +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(shannon_box_rare)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Shannon%20rare%20boxplot%20tank%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/shannon_boxplot_tank_marker_rarefy.svg", 
       plot=shannon_box_rare, width=6, height=4, device=svg)
```

#### 6.1.2.2 Shannon diversity: marker type

``` r
#Plot
shannon_box_marker_rare <- ggplot(data=all_marker_alpha_rare, 
                                  aes(x=marker, y=Shannon), 
                             alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  scale_y_continuous(limits = c(0, 4)) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(shannon_box_marker_rare)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/shannon%20boxplot%20marker%20rare-1.png)<!-- -->

``` r
ggsave(filename="R output/shannon_boxplot_marker_rarefy.svg", 
       plot=shannon_box_marker_rare, width=6, height=4, device=svg)
```

``` r
boxplot_shannon_marker_stats <- as.data.frame(layer_data(shannon_box_marker_rare))
boxplot_shannon_marker_stats
```

    ##      fill      ymin    lower   middle    upper     ymax     outliers notchupper
    ## 1 #E69F00 1.1125394 1.711236 2.310067 2.483648 2.836833 0.278613....   2.590048
    ## 2 #009E73 0.1716763 1.237023 1.769209 2.077144 2.534373                2.066022
    ## 3 #56B4E9 2.3251184 2.569694 2.701744 2.845566 3.249560                2.814287
    ##   notchlower x flipped_aes PANEL group ymin_final ymax_final  xmin  xmax xid
    ## 1   2.030085 1       FALSE     1     1  0.2786133   2.836833 0.625 1.375   1
    ## 2   1.472395 2       FALSE     1     2  0.1716763   2.534373 1.625 2.375   2
    ## 3   2.589201 3       FALSE     1     3  2.3251184   3.249560 2.625 3.375   3
    ##   newx new_width weight colour alpha shape linetype linewidth
    ## 1    1      0.75      1 grey20    NA    19    solid       0.5
    ## 2    2      0.75      1 grey20    NA    19    solid       0.5
    ## 3    3      0.75      1 grey20    NA    19    solid       0.5

#### 6.1.2.3 Richness: tank and marker type

``` r
#Plot
observed_box_rare <- ggplot(data=all_marker_alpha_rare, aes(x=marker, y=Observed), 
                      alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  facet_wrap(~Tank, scale="free") +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(observed_box_rare)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/richness%20boxplot%20tank%20marker%20rare-1.png)<!-- -->

``` r
ggsave(filename="R output/observed_boxplot_tank_marker_rarefy.svg", 
       plot=observed_box_rare, width=6, height=4, device=svg)
```

#### 6.1.2.4 Richness: marker type

``` r
#Plot
observed_box_marker_rare <- ggplot(data=all_marker_alpha_rare, 
                                   aes(x=marker, y=Observed), 
                             alpha=0.1) +   
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=marker)) +
  scale_y_continuous(limits = c(0, 200)) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        axis.title.x = element_blank())

print(observed_box_marker_rare)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/richness%20boxplot%20marker%20rare-1.png)<!-- -->

``` r
ggsave(filename="R output/observed_boxplot_marker_rarefy.svg", 
       plot=observed_box_marker_rare, width=6, height=4, device=svg)
```

``` r
boxplot_richness_marker_stats <- as.data.frame(layer_data(observed_box_marker_rare))
boxplot_richness_marker_stats
```

    ##      fill ymin lower middle  upper ymax outliers notchupper notchlower x
    ## 1 #E69F00   17    46     61  67.00   75            68.61201   53.38799 1
    ## 2 #009E73   31    42     53  58.75   71            58.91775   47.08225 2
    ## 3 #56B4E9   80    89     98 118.00  148           109.83067   86.16933 3
    ##   flipped_aes PANEL group ymin_final ymax_final  xmin  xmax xid newx new_width
    ## 1       FALSE     1     1         17         75 0.625 1.375   1    1      0.75
    ## 2       FALSE     1     2         31         71 1.625 2.375   2    2      0.75
    ## 3       FALSE     1     3         80        148 2.625 3.375   3    3      0.75
    ##   weight colour alpha shape linetype linewidth
    ## 1      1 grey20    NA    19    solid       0.5
    ## 2      1 grey20    NA    19    solid       0.5
    ## 3      1 grey20    NA    19    solid       0.5

## 6.2 Alpha diversity statistics

Use section 7.2
<https://microbiome.github.io/course_2021_radboud/alpha-diversity.html>

Some information from the tutorial linked above: “To further investigate
if patient status could explain the variation of Shannon index, let’s do
a Wilcoxon test. This is a non-parametric test that doesn’t make
specific assumptions about the distribution, unlike popular parametric
tests, such as the t test, which assumes normally distributed
observations. Wilcoxon test can be used to estimate whether the
differences between two groups is statistically significant.”

### 6.2.1 Pairwise Shannon diversity

``` r
#Wilcoxon pairwise test - marker
marker.shan.wil <- pairwise.wilcox.test(all_marker_alpha_rare$Shannon, all_marker_alpha_rare$marker, p.adjust.method="fdr", paired=FALSE) 
marker.shan.wil
```

    ## 
    ##  Pairwise comparisons using Wilcoxon rank sum exact test 
    ## 
    ## data:  all_marker_alpha_rare$Shannon and all_marker_alpha_rare$marker 
    ## 
    ##       all18S  SSU    
    ## SSU   0.03279 -      
    ## Leray 0.00014 3.5e-08
    ## 
    ## P value adjustment method: fdr

``` r
#Convert output to dataframe
marker.shan.wil <- as.data.frame(marker.shan.wil$p.value)

#Create table of p-values
knitr::kable(marker.shan.wil) %>% 
  kableExtra::kable_styling("striped", 
                            latex_options="scale_down") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:right;">
all18S
</th>
<th style="text-align:right;">
SSU
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
SSU
</td>
<td style="text-align:right;">
0.0327887
</td>
<td style="text-align:right;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
Leray
</td>
<td style="text-align:right;">
0.0001371
</td>
<td style="text-align:right;">
0
</td>
</tr>
</tbody>
</table>

</div>

### 6.2.2 Pairwise richness

``` r
#Wilcoxon pairwise test - marker
marker.rich.wil <- pairwise.wilcox.test(all_marker_alpha_rare$Observed, all_marker_alpha_rare$marker, p.adjust.method="fdr", paired=FALSE) 
```

    ## Warning in wilcox.test.default(xi, xj, paired = paired, ...): cannot compute
    ## exact p-value with ties
    ## Warning in wilcox.test.default(xi, xj, paired = paired, ...): cannot compute
    ## exact p-value with ties
    ## Warning in wilcox.test.default(xi, xj, paired = paired, ...): cannot compute
    ## exact p-value with ties

``` r
marker.rich.wil
```

    ## 
    ##  Pairwise comparisons using Wilcoxon rank sum test with continuity correction 
    ## 
    ## data:  all_marker_alpha_rare$Observed and all_marker_alpha_rare$marker 
    ## 
    ##       all18S  SSU    
    ## SSU   0.23    -      
    ## Leray 1.2e-06 1.2e-06
    ## 
    ## P value adjustment method: fdr

``` r
#Convert output to dataframe
marker.rich.wil <- as.data.frame(marker.rich.wil$p.value)

#Create table of p-values
knitr::kable(marker.rich.wil) %>% 
  kableExtra::kable_styling("striped", 
                            latex_options="scale_down") %>% 
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">
<thead>
<tr>
<th style="text-align:left;">
</th>
<th style="text-align:right;">
all18S
</th>
<th style="text-align:right;">
SSU
</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align:left;">
SSU
</td>
<td style="text-align:right;">
0.2320184
</td>
<td style="text-align:right;">
NA
</td>
</tr>
<tr>
<td style="text-align:left;">
Leray
</td>
<td style="text-align:right;">
0.0000012
</td>
<td style="text-align:right;">
1.2e-06
</td>
</tr>
</tbody>
</table>

</div>

### 6.2.3 Shannon - Tank

``` r
#Filter into seperate dataframes for each marker
marker_all18S_alpha <- all_marker_alpha_rare %>% 
  filter(marker %in% c("all18S"))

marker_SSU_alpha <- all_marker_alpha_rare %>% 
  filter(marker %in% c("SSU"))

marker_Leray_alpha <- all_marker_alpha_rare %>% 
  filter(marker %in% c("Leray"))


#Test for differences between tanks - all18S
wilcoxon_shannon_tank_all18S <- wilcox.test(Shannon ~ Tank, data = marker_all18S_alpha)
wilcoxon_shannon_tank_all18S
```

    ## 
    ##  Wilcoxon rank sum exact test
    ## 
    ## data:  Shannon by Tank
    ## W = 61, p-value = 0.211
    ## alternative hypothesis: true location shift is not equal to 0

``` r
#Test for differences between tanks - SSU
wilcoxon_shannon_tank_SSU <- wilcox.test(Shannon ~ Tank, data = marker_SSU_alpha)
wilcoxon_shannon_tank_SSU
```

    ## 
    ##  Wilcoxon rank sum exact test
    ## 
    ## data:  Shannon by Tank
    ## W = 70, p-value = 0.1431
    ## alternative hypothesis: true location shift is not equal to 0

``` r
#Test for differences between tanks - Leray
wilcoxon_shannon_tank_Leray <- wilcox.test(Shannon ~ Tank, data = marker_Leray_alpha)
wilcoxon_shannon_tank_Leray
```

    ## 
    ##  Wilcoxon rank sum exact test
    ## 
    ## data:  Shannon by Tank
    ## W = 42, p-value = 0.1206
    ## alternative hypothesis: true location shift is not equal to 0

### 6.2.4 Richness - Tank

``` r
#Using the same dataframes here as were created above to examine Shannon diversity

#Test for differences between tanks - all18S
wilcoxon_observed_tank_all18S <- wilcox.test(Observed ~ Tank, data = marker_all18S_alpha)
```

    ## Warning in wilcox.test.default(x = DATA[[1L]], y = DATA[[2L]], ...): cannot
    ## compute exact p-value with ties

``` r
wilcoxon_observed_tank_all18S
```

    ## 
    ##  Wilcoxon rank sum test with continuity correction
    ## 
    ## data:  Observed by Tank
    ## W = 50, p-value = 0.7129
    ## alternative hypothesis: true location shift is not equal to 0

``` r
#Test for differences between tanks - SSU
wilcoxon_observed_tank_SSU <- wilcox.test(Observed ~ Tank, data = marker_SSU_alpha)
```

    ## Warning in wilcox.test.default(x = DATA[[1L]], y = DATA[[2L]], ...): cannot
    ## compute exact p-value with ties

``` r
wilcoxon_observed_tank_SSU
```

    ## 
    ##  Wilcoxon rank sum test with continuity correction
    ## 
    ## data:  Observed by Tank
    ## W = 63.5, p-value = 0.3252
    ## alternative hypothesis: true location shift is not equal to 0

``` r
#Test for differences between tanks - Leray
wilcoxon_observed_tank_Leray <- wilcox.test(Observed ~ Tank, data = marker_Leray_alpha)
```

    ## Warning in wilcox.test.default(x = DATA[[1L]], y = DATA[[2L]], ...): cannot
    ## compute exact p-value with ties

``` r
wilcoxon_observed_tank_Leray
```

    ## 
    ##  Wilcoxon rank sum test with continuity correction
    ## 
    ## data:  Observed by Tank
    ## W = 47.5, p-value = 0.02706
    ## alternative hypothesis: true location shift is not equal to 0

## 6.3 Rarefaction and extrapolation curves

### 6.3.1 Combined R+E curves

Using the rarefied data sets here to ensure that the number of reads
doesn’t influence the R&E curves.

``` r
library(iNEXT)

#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and remove unessessary columns
all18S_rare_sample_occurrance_OTU <- all18S_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

SSU_rare_sample_occurrance_OTU <- SSU_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

Leray_rare_sample_occurrance_OTU <- Leray_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average


#Remove any species with a Mean value of 0 
all18S_rare_sample_occurrance_clean_OTU <- filter(all18S_rare_sample_occurrance_OTU, 
                                              Mean > 0)

SSU_rare_sample_occurrance_clean_OTU <- filter(SSU_rare_sample_occurrance_OTU, 
                                              Mean > 0)

Leray_rare_sample_occurrance_clean_OTU <- filter(Leray_rare_sample_occurrance_OTU, 
                                              Mean > 0)


#Calculate the frequency of species occurance across samples
all18S_rare_occ_OTU <- all18S_rare_sample_occurrance_clean_OTU %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(all18S=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")

SSU_rare_occ_OTU <- SSU_rare_sample_occurrance_clean_OTU %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(SSU=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")

Leray_rare_occ_OTU <- Leray_rare_sample_occurrance_clean_OTU %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Leray=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")



#The first entry of each column should be the total number of sampling units
#Step 1: Calculate the abundance of each species, averaging between duplicate samples
iNEXT_s1 <- all18S_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

iNEXT_s2 <- SSU_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

iNEXT_s4 <- Leray_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

#Step 2; find number of samples and change the output dataframe's column to the same name as the columns in the above dataframes
all18S_sites <- as.data.frame(n_distinct(iNEXT_s1$ID, na.rm=TRUE))
colnames(all18S_sites)[1] <- "all18S" 

SSU_sites <- as.data.frame(n_distinct(iNEXT_s2$ID, na.rm=TRUE))
colnames(SSU_sites)[1] <- "SSU" 

Leray_sites <- as.data.frame(n_distinct(iNEXT_s4$ID, na.rm=TRUE))
colnames(Leray_sites)[1] <- "Leray"

#Step 3: Add to the dataframes; number of sites MUST be the first row
all18S_iNEXT_final <- rbind(all18S_sites, all18S_rare_occ_OTU[])
SSU_iNEXT_final <- rbind(SSU_sites, SSU_rare_occ_OTU[])
Leray_iNEXT_final <- rbind(Leray_sites, Leray_rare_occ_OTU[])



#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_all18S <- list(all18S_iNEXT_final$all18S)
list_iNEXT_SSU <- list(SSU_iNEXT_final$SSU)
list_iNEXT_Leray <- list(Leray_iNEXT_final$Leray)

#Step 2: Make list for iNEXT
iNEXT_all_primers <- list(list_iNEXT_all18S[[1]], list_iNEXT_SSU[[1]], list_iNEXT_Leray[[1]]) %>%
  setNames(c("all18S", "SSU", "Leray"))



#Create iNEXT object
primers.out.inc <- iNEXT(iNEXT_all_primers, q=0, datatype="incidence_freq", endpoint = 50)

#Choose color palette (these are colorblind-friendly)
molecular_cols <- c("all18S" = "#E69F00", "SSU" = "#009E73", "Leray"= "#56B4E9")

#Sample‐size‐based R/E curves
all_rarecurve <- ggiNEXT(primers.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7)) +
  labs(y = "OTU richness")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(all_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/curves-1.png)<!-- -->

Now create a second plot showing the sample coverage (type=2):

``` r
#Sample‐size‐based R/E curves
sample_cov_rarecurve <- ggiNEXT(primers.out.inc, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(sample_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/sample%20coverage%20curve-1.png)<!-- -->

Combine these plots:

``` r
#Remove legend from the first plot
all_rarecurve2 <- ggiNEXT(primers.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.position="none") +
  labs(y = "OTU richness")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(all_rarecurve2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/curve%20combine%20OTU-1.png)<!-- -->

``` r
#Combine with the sample coverage plot using patchwork
rarecurve_combo <- all_rarecurve2 + sample_cov_rarecurve

#Save as an png file
ggsave(filename="R output/Fig1_combined_rarecurve_OTU.png", 
       plot=rarecurve_combo, width=10, height=4, device=png)
```

#### 6.3.1.1 Print sample coverage values

``` r
sample_cov_rarecurve_values <- as.data.frame(sample_cov_rarecurve$data)
sample_cov_rarecurve_values
```

    ##      datatype plottype Assemblage        Method Order.q  x         y     y.lwr
    ## 1   incidence        2     all18S   Rarefaction       0  1 0.1044571 0.0925519
    ## 2   incidence        2     all18S   Rarefaction       0  2 0.1881694 0.1708371
    ## 3   incidence        2     all18S   Rarefaction       0  3 0.2614674 0.2408989
    ## 4   incidence        2     all18S   Rarefaction       0  4 0.3274109 0.3049424
    ## 5   incidence        2     all18S   Rarefaction       0  5 0.3872702 0.3636601
    ## 6   incidence        2     all18S   Rarefaction       0  6 0.4418630 0.4175411
    ## 7   incidence        2     all18S   Rarefaction       0  7 0.4918329 0.4670643
    ## 8   incidence        2     all18S   Rarefaction       0  8 0.5377181 0.5126889
    ## 9   incidence        2     all18S   Rarefaction       0  9 0.5799832 0.5548397
    ## 10  incidence        2     all18S   Rarefaction       0 10 0.6190404 0.5939039
    ## 11  incidence        2     all18S   Rarefaction       0 11 0.6552626 0.6302315
    ## 12  incidence        2     all18S   Rarefaction       0 12 0.6889917 0.6641398
    ## 13  incidence        2     all18S   Rarefaction       0 13 0.7205450 0.6959164
    ## 14  incidence        2     all18S   Rarefaction       0 14 0.7502190 0.7258250
    ## 15  incidence        2     all18S   Rarefaction       0 15 0.7782934 0.7541085
    ## 16  incidence        2     all18S   Rarefaction       0 16 0.8050337 0.7809939
    ## 17  incidence        2     all18S   Rarefaction       0 17 0.8306929 0.8066955
    ## 18  incidence        2     all18S   Rarefaction       0 18 0.8555133 0.8314177
    ## 19  incidence        2     all18S   Rarefaction       0 19 0.8766951 0.8525289
    ## 20  incidence        2     all18S Extrapolation       0 20 0.8947716 0.8705994
    ## 21  incidence        2     all18S Extrapolation       0 21 0.9101981 0.8861031
    ## 22  incidence        2     all18S Extrapolation       0 23 0.9345980 0.9109239
    ## 23  incidence        2     all18S Extrapolation       0 24 0.9441860 0.9208486
    ## 24  incidence        2     all18S Extrapolation       0 26 0.9593511 0.9369011
    ## 25  incidence        2     all18S Extrapolation       0 27 0.9653103 0.9433920
    ## 26  incidence        2     all18S Extrapolation       0 29 0.9747358 0.9540109
    ## 27  incidence        2     all18S Extrapolation       0 31 0.9816003 0.9621861
    ## 28  incidence        2     all18S Extrapolation       0 32 0.9842977 0.9655647
    ## 29  incidence        2     all18S Extrapolation       0 34 0.9885641 0.9712154
    ## 30  incidence        2     all18S Extrapolation       0 35 0.9902406 0.9735852
    ## 31  incidence        2     all18S Extrapolation       0 37 0.9928923 0.9776062
    ## 32  incidence        2     all18S Extrapolation       0 38 0.9939343 0.9793179
    ## 33  incidence        2     all18S Extrapolation       0 40 0.9955824 0.9822641
    ## 34  incidence        2     all18S Extrapolation       0 42 0.9967827 0.9846960
    ## 35  incidence        2     all18S Extrapolation       0 43 0.9972544 0.9857556
    ## 36  incidence        2     all18S Extrapolation       0 45 0.9980004 0.9876183
    ## 37  incidence        2     all18S Extrapolation       0 46 0.9982935 0.9884394
    ## 38  incidence        2     all18S Extrapolation       0 48 0.9987572 0.9898977
    ## 39  incidence        2     all18S Extrapolation       0 50 0.9990949 0.9911491
    ## 40  incidence        2        SSU   Rarefaction       0  1 0.5675191 0.5453227
    ## 41  incidence        2        SSU   Rarefaction       0  2 0.6895745 0.6689698
    ## 42  incidence        2        SSU   Rarefaction       0  3 0.7484714 0.7282870
    ## 43  incidence        2        SSU   Rarefaction       0  4 0.7840371 0.7641910
    ## 44  incidence        2        SSU   Rarefaction       0  5 0.8080267 0.7886573
    ## 45  incidence        2        SSU   Rarefaction       0  6 0.8252372 0.8064141
    ## 46  incidence        2        SSU   Rarefaction       0  7 0.8381557 0.8198709
    ## 47  incidence        2        SSU   Rarefaction       0  8 0.8482386 0.8304443
    ## 48  incidence        2        SSU   Rarefaction       0  9 0.8563867 0.8390235
    ## 49  incidence        2        SSU   Rarefaction       0 10 0.8631717 0.8461830
    ## 50  incidence        2        SSU   Rarefaction       0 11 0.8689636 0.8523012
    ## 51  incidence        2        SSU   Rarefaction       0 12 0.8740074 0.8576329
    ## 52  incidence        2        SSU   Rarefaction       0 13 0.8784699 0.8623537
    ## 53  incidence        2        SSU   Rarefaction       0 14 0.8824682 0.8665878
    ## 54  incidence        2        SSU   Rarefaction       0 15 0.8860868 0.8704239
    ## 55  incidence        2        SSU   Rarefaction       0 16 0.8893870 0.8739248
    ## 56  incidence        2        SSU   Rarefaction       0 17 0.8924136 0.8771330
    ## 57  incidence        2        SSU   Rarefaction       0 18 0.8951981 0.8800743
    ## 58  incidence        2        SSU   Rarefaction       0 19 0.8977605 0.8827592
    ## 59  incidence        2        SSU   Rarefaction       0 20 0.9002602 0.8853448
    ## 60  incidence        2        SSU Extrapolation       0 21 0.9026988 0.8878401
    ## 61  incidence        2        SSU Extrapolation       0 22 0.9050778 0.8902536
    ## 62  incidence        2        SSU Extrapolation       0 24 0.9096628 0.8948634
    ## 63  incidence        2        SSU Extrapolation       0 25 0.9118715 0.8970718
    ## 64  incidence        2        SSU Extrapolation       0 27 0.9161283 0.9013201
    ## 65  incidence        2        SSU Extrapolation       0 28 0.9181789 0.9033678
    ## 66  incidence        2        SSU Extrapolation       0 30 0.9221310 0.9073264
    ## 67  incidence        2        SSU Extrapolation       0 31 0.9240349 0.9092422
    ## 68  incidence        2        SSU Extrapolation       0 33 0.9277042 0.9129569
    ## 69  incidence        2        SSU Extrapolation       0 34 0.9294718 0.9147590
    ## 70  incidence        2        SSU Extrapolation       0 36 0.9328785 0.9182595
    ## 71  incidence        2        SSU Extrapolation       0 37 0.9345196 0.9199600
    ## 72  incidence        2        SSU Extrapolation       0 39 0.9376824 0.9232660
    ## 73  incidence        2        SSU Extrapolation       0 40 0.9392061 0.9248731
    ## 74  incidence        2        SSU Extrapolation       0 42 0.9421425 0.9279985
    ## 75  incidence        2        SSU Extrapolation       0 43 0.9435571 0.9295180
    ## 76  incidence        2        SSU Extrapolation       0 45 0.9462834 0.9324732
    ## 77  incidence        2        SSU Extrapolation       0 46 0.9475968 0.9339098
    ## 78  incidence        2        SSU Extrapolation       0 48 0.9501280 0.9367033
    ## 79  incidence        2        SSU Extrapolation       0 50 0.9525369 0.9393930
    ## 80  incidence        2      Leray   Rarefaction       0  1 0.5387781 0.5220717
    ## 81  incidence        2      Leray   Rarefaction       0  2 0.6487738 0.6323088
    ## 82  incidence        2      Leray   Rarefaction       0  3 0.7074616 0.6916713
    ## 83  incidence        2      Leray   Rarefaction       0  4 0.7449107 0.7296739
    ## 84  incidence        2      Leray   Rarefaction       0  5 0.7713407 0.7565137
    ## 85  incidence        2      Leray   Rarefaction       0  6 0.7913518 0.7768287
    ## 86  incidence        2      Leray   Rarefaction       0  7 0.8072580 0.7929665
    ## 87  incidence        2      Leray   Rarefaction       0  8 0.8203322 0.8062256
    ## 88  incidence        2      Leray   Rarefaction       0  9 0.8313358 0.8173841
    ## 89  incidence        2      Leray   Rarefaction       0 10 0.8407578 0.8269361
    ## 90  incidence        2      Leray   Rarefaction       0 11 0.8489328 0.8352084
    ## 91  incidence        2      Leray   Rarefaction       0 12 0.8561016 0.8424253
    ## 92  incidence        2      Leray   Rarefaction       0 13 0.8624474 0.8487470
    ## 93  incidence        2      Leray   Rarefaction       0 14 0.8681178 0.8542958
    ## 94  incidence        2      Leray   Rarefaction       0 15 0.8735544 0.8595437
    ## 95  incidence        2      Leray Extrapolation       0 16 0.8787669 0.8645325
    ## 96  incidence        2      Leray Extrapolation       0 17 0.8837646 0.8692955
    ## 97  incidence        2      Leray Extrapolation       0 19 0.8931503 0.8782432
    ## 98  incidence        2      Leray Extrapolation       0 21 0.9017781 0.8865340
    ## 99  incidence        2      Leray Extrapolation       0 23 0.9097093 0.8942602
    ## 100 incidence        2      Leray Extrapolation       0 24 0.9134314 0.8979313
    ## 101 incidence        2      Leray Extrapolation       0 26 0.9204216 0.9049183
    ## 102 incidence        2      Leray Extrapolation       0 28 0.9268473 0.9114616
    ## 103 incidence        2      Leray Extrapolation       0 30 0.9327542 0.9175909
    ## 104 incidence        2      Leray Extrapolation       0 32 0.9381842 0.9233312
    ## 105 incidence        2      Leray Extrapolation       0 33 0.9407324 0.9260627
    ## 106 incidence        2      Leray Extrapolation       0 35 0.9455181 0.9312610
    ## 107 incidence        2      Leray Extrapolation       0 37 0.9499174 0.9361230
    ## 108 incidence        2      Leray Extrapolation       0 39 0.9539614 0.9406674
    ## 109 incidence        2      Leray Extrapolation       0 41 0.9576789 0.9449120
    ## 110 incidence        2      Leray Extrapolation       0 42 0.9594235 0.9469272
    ## 111 incidence        2      Leray Extrapolation       0 44 0.9627000 0.9507538
    ## 112 incidence        2      Leray Extrapolation       0 46 0.9657119 0.9543219
    ## 113 incidence        2      Leray Extrapolation       0 48 0.9684806 0.9576468
    ## 114 incidence        2      Leray Extrapolation       0 50 0.9710257 0.9607433
    ##         y.upr  shape    col           lty
    ## 1   0.1163623 all18S all18S   Rarefaction
    ## 2   0.2055018 all18S all18S   Rarefaction
    ## 3   0.2820360 all18S all18S   Rarefaction
    ## 4   0.3498794 all18S all18S   Rarefaction
    ## 5   0.4108803 all18S all18S   Rarefaction
    ## 6   0.4661848 all18S all18S   Rarefaction
    ## 7   0.5166015 all18S all18S   Rarefaction
    ## 8   0.5627473 all18S all18S   Rarefaction
    ## 9   0.6051267 all18S all18S   Rarefaction
    ## 10  0.6441770 all18S all18S   Rarefaction
    ## 11  0.6802936 all18S all18S   Rarefaction
    ## 12  0.7138437 all18S all18S   Rarefaction
    ## 13  0.7451735 all18S all18S   Rarefaction
    ## 14  0.7746131 all18S all18S   Rarefaction
    ## 15  0.8024784 all18S all18S   Rarefaction
    ## 16  0.8290735 all18S all18S   Rarefaction
    ## 17  0.8546902 all18S all18S   Rarefaction
    ## 18  0.8796089 all18S all18S   Rarefaction
    ## 19  0.9008613 all18S all18S   Rarefaction
    ## 20  0.9189437 all18S all18S Extrapolation
    ## 21  0.9342931 all18S all18S Extrapolation
    ## 22  0.9582722 all18S all18S Extrapolation
    ## 23  0.9675233 all18S all18S Extrapolation
    ## 24  0.9818011 all18S all18S Extrapolation
    ## 25  0.9872285 all18S all18S Extrapolation
    ## 26  0.9954606 all18S all18S Extrapolation
    ## 27  1.0000000 all18S all18S Extrapolation
    ## 28  1.0000000 all18S all18S Extrapolation
    ## 29  1.0000000 all18S all18S Extrapolation
    ## 30  1.0000000 all18S all18S Extrapolation
    ## 31  1.0000000 all18S all18S Extrapolation
    ## 32  1.0000000 all18S all18S Extrapolation
    ## 33  1.0000000 all18S all18S Extrapolation
    ## 34  1.0000000 all18S all18S Extrapolation
    ## 35  1.0000000 all18S all18S Extrapolation
    ## 36  1.0000000 all18S all18S Extrapolation
    ## 37  1.0000000 all18S all18S Extrapolation
    ## 38  1.0000000 all18S all18S Extrapolation
    ## 39  1.0000000 all18S all18S Extrapolation
    ## 40  0.5897155    SSU    SSU   Rarefaction
    ## 41  0.7101791    SSU    SSU   Rarefaction
    ## 42  0.7686558    SSU    SSU   Rarefaction
    ## 43  0.8038833    SSU    SSU   Rarefaction
    ## 44  0.8273960    SSU    SSU   Rarefaction
    ## 45  0.8440602    SSU    SSU   Rarefaction
    ## 46  0.8564404    SSU    SSU   Rarefaction
    ## 47  0.8660329    SSU    SSU   Rarefaction
    ## 48  0.8737499    SSU    SSU   Rarefaction
    ## 49  0.8801604    SSU    SSU   Rarefaction
    ## 50  0.8856260    SSU    SSU   Rarefaction
    ## 51  0.8903819    SSU    SSU   Rarefaction
    ## 52  0.8945861    SSU    SSU   Rarefaction
    ## 53  0.8983486    SSU    SSU   Rarefaction
    ## 54  0.9017496    SSU    SSU   Rarefaction
    ## 55  0.9048492    SSU    SSU   Rarefaction
    ## 56  0.9076942    SSU    SSU   Rarefaction
    ## 57  0.9103219    SSU    SSU   Rarefaction
    ## 58  0.9127617    SSU    SSU   Rarefaction
    ## 59  0.9151756    SSU    SSU   Rarefaction
    ## 60  0.9175575    SSU    SSU Extrapolation
    ## 61  0.9199021    SSU    SSU Extrapolation
    ## 62  0.9244621    SSU    SSU Extrapolation
    ## 63  0.9266712    SSU    SSU Extrapolation
    ## 64  0.9309365    SSU    SSU Extrapolation
    ## 65  0.9329900    SSU    SSU Extrapolation
    ## 66  0.9369357    SSU    SSU Extrapolation
    ## 67  0.9388277    SSU    SSU Extrapolation
    ## 68  0.9424515    SSU    SSU Extrapolation
    ## 69  0.9441846    SSU    SSU Extrapolation
    ## 70  0.9474974    SSU    SSU Extrapolation
    ## 71  0.9490791    SSU    SSU Extrapolation
    ## 72  0.9520988    SSU    SSU Extrapolation
    ## 73  0.9535391    SSU    SSU Extrapolation
    ## 74  0.9562866    SSU    SSU Extrapolation
    ## 75  0.9575963    SSU    SSU Extrapolation
    ## 76  0.9600937    SSU    SSU Extrapolation
    ## 77  0.9612838    SSU    SSU Extrapolation
    ## 78  0.9635527    SSU    SSU Extrapolation
    ## 79  0.9656808    SSU    SSU Extrapolation
    ## 80  0.5554845  Leray  Leray   Rarefaction
    ## 81  0.6652388  Leray  Leray   Rarefaction
    ## 82  0.7232518  Leray  Leray   Rarefaction
    ## 83  0.7601474  Leray  Leray   Rarefaction
    ## 84  0.7861677  Leray  Leray   Rarefaction
    ## 85  0.8058750  Leray  Leray   Rarefaction
    ## 86  0.8215496  Leray  Leray   Rarefaction
    ## 87  0.8344389  Leray  Leray   Rarefaction
    ## 88  0.8452874  Leray  Leray   Rarefaction
    ## 89  0.8545796  Leray  Leray   Rarefaction
    ## 90  0.8626571  Leray  Leray   Rarefaction
    ## 91  0.8697780  Leray  Leray   Rarefaction
    ## 92  0.8761478  Leray  Leray   Rarefaction
    ## 93  0.8819398  Leray  Leray   Rarefaction
    ## 94  0.8875652  Leray  Leray   Rarefaction
    ## 95  0.8930014  Leray  Leray Extrapolation
    ## 96  0.8982336  Leray  Leray Extrapolation
    ## 97  0.9080574  Leray  Leray Extrapolation
    ## 98  0.9170222  Leray  Leray Extrapolation
    ## 99  0.9251584  Leray  Leray Extrapolation
    ## 100 0.9289315  Leray  Leray Extrapolation
    ## 101 0.9359249  Leray  Leray Extrapolation
    ## 102 0.9422331  Leray  Leray Extrapolation
    ## 103 0.9479176  Leray  Leray Extrapolation
    ## 104 0.9530371  Leray  Leray Extrapolation
    ## 105 0.9554022  Leray  Leray Extrapolation
    ## 106 0.9597753  Leray  Leray Extrapolation
    ## 107 0.9637118  Leray  Leray Extrapolation
    ## 108 0.9672555  Leray  Leray Extrapolation
    ## 109 0.9704459  Leray  Leray Extrapolation
    ## 110 0.9719199  Leray  Leray Extrapolation
    ## 111 0.9746462  Leray  Leray Extrapolation
    ## 112 0.9771018  Leray  Leray Extrapolation
    ## 113 0.9793143  Leray  Leray Extrapolation
    ## 114 0.9813080  Leray  Leray Extrapolation

#### 6.3.1.2 Point estimation function

``` r
#estimate number of samples needed to achieve  50% coverage
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "coverage", level = 0.50, conf = 0.95)
```

    ##   Assemblage        t      Method Order.q        SC       qD    qD.LCL
    ## 1     all18S 7.171918 Rarefaction       0 0.4999984 297.7008 286.86585
    ## 2     all18S 7.171918 Rarefaction       1 0.4999984 271.6802 261.85275
    ## 3     all18S 7.171918 Rarefaction       2 0.4999984 241.2815 232.49744
    ## 4        SSU 1.000000 Rarefaction       0 0.5675191  51.3500  49.79165
    ## 5        SSU 1.000000 Rarefaction       1 0.5675191  51.3500  49.79165
    ## 6        SSU 1.000000 Rarefaction       2 0.5675191  51.3500  49.79165
    ## 7      Leray 1.000000 Rarefaction       0 0.5387781 104.1333 101.12232
    ## 8      Leray 1.000000 Rarefaction       1 0.5387781 104.1333 101.12232
    ## 9      Leray 1.000000 Rarefaction       2 0.5387781 104.1333 101.12232
    ##      qD.UCL
    ## 1 308.53567
    ## 2 281.50771
    ## 3 250.06564
    ## 4  52.90835
    ## 5  52.90835
    ## 6  52.90835
    ## 7 107.14434
    ## 8 107.14434
    ## 9 107.14434

``` r
#estimate number of samples needed to achieve 90% coverage
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "coverage", level = 0.90, conf = 0.95)
```

    ##   Assemblage        t        Method Order.q        SC        qD    qD.LCL
    ## 1     all18S 20.32148 Extrapolation       0 0.9000000 505.80188 481.79841
    ## 2     all18S 20.32148 Extrapolation       1 0.9000000 441.81729 424.11796
    ## 3     all18S 20.32148 Extrapolation       2 0.9000000 372.78629 354.81588
    ## 4        SSU 18.21112   Rarefaction       0 0.8977605 206.50457 169.69134
    ## 5        SSU 18.21112   Rarefaction       1 0.8977605 118.21875 108.26485
    ## 6        SSU 18.21112   Rarefaction       2 0.8977605  86.84573  82.24811
    ## 7      Leray 20.57381 Extrapolation       0 0.9000000 489.80344 427.30750
    ## 8      Leray 20.57381 Extrapolation       1 0.9000000 269.66390 251.81780
    ## 9      Leray 20.57381 Extrapolation       2 0.9000000 185.55607 177.10409
    ##      qD.UCL
    ## 1 529.80535
    ## 2 459.51662
    ## 3 390.75671
    ## 4 243.31780
    ## 5 128.17265
    ## 6  91.44334
    ## 7 552.29938
    ## 8 287.50999
    ## 9 194.00806

``` r
#estimate number of samples needed to achieve 95% coverage
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "coverage", level = 0.95, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage        t        Method Order.q   SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 24.69390 Extrapolation       0 0.95 524.68605 491.15895 558.21314
    ## 2     all18S 24.69390 Extrapolation       1 0.95 468.05270 447.64876 488.45664
    ## 3     all18S 24.69390 Extrapolation       2 0.95 393.45716 376.36129 410.55303
    ## 4        SSU 47.89646 Extrapolation       0 0.95 320.46425 264.37427 376.55423
    ## 5        SSU 47.89646 Extrapolation       1 0.95 134.83406 126.36340 143.30472
    ## 6        SSU 47.89646 Extrapolation       2 0.95  89.06448  85.07374  93.05522
    ## 7      Leray 37.03921 Extrapolation       0 0.95 616.10710 555.77986 676.43434
    ## 8      Leray 37.03921 Extrapolation       1 0.95 296.18057 281.80298 310.55816
    ## 9      Leray 37.03921 Extrapolation       2 0.95 188.91073 181.32677 196.49469

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "coverage", level = 0.99, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage         t        Method Order.q   SC        qD    qD.LCL    qD.UCL
    ## 1     all18S  34.84635 Extrapolation       0 0.99 539.79338 501.84667 577.74009
    ## 2     all18S  34.84635 Extrapolation       1 0.99 509.47095 487.18545 531.75644
    ## 3     all18S  34.84635 Extrapolation       2 0.99 425.39758 406.31118 444.48397
    ## 4        SSU 112.91443 Extrapolation       0 0.99 404.47285 312.64225 496.30345
    ## 5        SSU 112.91443 Extrapolation       1 0.99 143.14676 132.07685 154.21667
    ## 6        SSU 112.91443 Extrapolation       2 0.99  89.87497  84.73082  95.01913
    ## 7      Leray  75.27070 Extrapolation       0 0.99 717.15002 648.72981 785.57023
    ## 8      Leray  75.27070 Extrapolation       1 0.99 314.22822 298.31114 330.14529
    ## 9      Leray  75.27070 Extrapolation       2 0.99 191.10343 182.79215 199.41470

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "coverage", level = 1.0, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage   t        Method Order.q SC        qD    qD.LCL    qD.UCL
    ## 1     all18S Inf Extrapolation       0  1 543.57021 500.28756 586.85287
    ## 2     all18S Inf Extrapolation       1  1 565.45089 543.14062 587.76117
    ## 3     all18S Inf Extrapolation       2  1 530.05886 503.80840 556.30931
    ## 4        SSU Inf Extrapolation       0  1 425.47500 339.03822 511.91178
    ## 5        SSU Inf Extrapolation       1  1 144.13461 134.49976 153.76947
    ## 6        SSU Inf Extrapolation       2  1  90.48154  86.15585  94.80723
    ## 7      Leray Inf Extrapolation       0  1 742.41075 644.07963 840.74187
    ## 8      Leray Inf Extrapolation       1  1 317.48888 300.95536 334.02241
    ## 9      Leray Inf Extrapolation       2  1 193.27684 185.85192 200.70176

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 1, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 1 Rarefaction       0 0.1044571  55.36842  52.21264  58.52420
    ## 2     all18S 1 Rarefaction       1 0.1044571  55.36842  52.21264  58.52420
    ## 3     all18S 1 Rarefaction       2 0.1044571  55.36842  52.21264  58.52420
    ## 4        SSU 1 Rarefaction       0 0.5675191  51.35000  49.49131  53.20869
    ## 5        SSU 1 Rarefaction       1 0.5675191  51.35000  49.49131  53.20869
    ## 6        SSU 1 Rarefaction       2 0.5675191  51.35000  49.49131  53.20869
    ## 7      Leray 1 Rarefaction       0 0.5387781 104.13333 101.56058 106.70609
    ## 8      Leray 1 Rarefaction       1 0.5387781 104.13333 101.56058 106.70609
    ## 9      Leray 1 Rarefaction       2 0.5387781 104.13333 101.56058 106.70609

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 2, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 2 Rarefaction       0 0.1881694 104.95322  99.14658 110.75985
    ## 2     all18S 2 Rarefaction       1 0.1881694 103.00242  97.39926 108.60557
    ## 3     all18S 2 Rarefaction       2 0.1881694 100.26360  94.91001 105.61718
    ## 4        SSU 2 Rarefaction       0 0.6895745  73.55789  70.27295  76.84284
    ## 5        SSU 2 Rarefaction       1 0.6895745  69.29951  66.20787  72.39115
    ## 6        SSU 2 Rarefaction       2 0.6895745  65.51754  62.60653  68.42855
    ## 7      Leray 2 Rarefaction       0 0.6487738 152.16190 146.76528 157.55853
    ## 8      Leray 2 Rarefaction       1 0.6487738 143.36112 138.27899 148.44325
    ## 9      Leray 2 Rarefaction       2 0.6487738 135.34548 130.58147 140.10949

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 3, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 3 Rarefaction       0 0.2614674 149.90299 142.18294 157.62305
    ## 2     all18S 3 Rarefaction       1 0.2614674 144.57253 137.33018 151.81487
    ## 3     all18S 3 Rarefaction       2 0.2614674 137.40037 130.61422 144.18652
    ## 4        SSU 3 Rarefaction       0 0.7484714  89.49825  85.83230  93.16419
    ## 5        SSU 3 Rarefaction       1 0.7484714  79.73277  76.50196  82.96358
    ## 6        SSU 3 Rarefaction       2 0.7484714  72.15328  69.32955  74.97701
    ## 7      Leray 3 Rarefaction       0 0.7074616 188.73626 181.66032 195.81221
    ## 8      Leray 3 Rarefaction       1 0.7074616 167.45797 161.16862 173.74731
    ## 9      Leray 3 Rarefaction       2 0.7074616 150.36897 144.88056 155.85738

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 4, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 4 Rarefaction       0 0.3274109 190.79438 181.41827 200.17048
    ## 2     all18S 4 Rarefaction       1 0.3274109 181.13451 172.60478 189.66424
    ## 3     all18S 4 Rarefaction       2 0.3274109 168.62990 160.78137 176.47843
    ## 4        SSU 4 Rarefaction       0 0.7840371 102.41424  97.32346 107.50502
    ## 5        SSU 4 Rarefaction       1 0.7840371  86.86359  82.53623  91.19096
    ## 6        SSU 4 Rarefaction       2 0.7840371  76.00209  72.27926  79.72492
    ## 7      Leray 4 Rarefaction       0 0.7449107 219.19927 211.66030 226.73824
    ## 8      Leray 4 Rarefaction       1 0.7449107 184.47896 177.97302 190.98490
    ## 9      Leray 4 Rarefaction       2 0.7449107 159.20493 153.54062 164.86924

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 5, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 5 Rarefaction       0 0.3872702 228.03457 219.33042 236.73873
    ## 2     all18S 5 Rarefaction       1 0.3872702 213.46348 205.67579 221.25116
    ## 3     all18S 5 Rarefaction       2 0.3872702 195.25783 188.05103 202.46463
    ## 4        SSU 5 Rarefaction       0 0.8080267 113.50393 108.76599 118.24188
    ## 5        SSU 5 Rarefaction       1 0.8080267  92.17194  88.43998  95.90391
    ## 6        SSU 5 Rarefaction       2 0.8080267  78.51499  75.39338  81.63659
    ## 7      Leray 5 Rarefaction       0 0.7713407 245.76257 236.75188 254.77326
    ## 8      Leray 5 Rarefaction       1 0.7713407 197.43595 190.18260 204.68929
    ## 9      Leray 5 Rarefaction       2 0.7713407 165.02317 159.22818 170.81816

``` r
#Running these with the actual number of samples
#estimate coverage associated with sample size -all18S had 19 samples
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 19, conf = 0.95)
```

    ##   Assemblage  t        Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 19      Observed       0 0.8766951 497.00000 480.05793 513.94207
    ## 2     all18S 19      Observed       1 0.8766951 432.57589 416.52351 448.62828
    ## 3     all18S 19      Observed       2 0.8766951 365.24884 347.66493 382.83276
    ## 4        SSU 19   Rarefaction       0 0.8977605 210.75000 197.12411 224.37589
    ## 5        SSU 19   Rarefaction       1 0.8977605 118.93992 112.68784 125.19201
    ## 6        SSU 19   Rarefaction       2 0.8977605  86.99243  83.03841  90.94645
    ## 7      Leray 19 Extrapolation       0 0.8931503 472.50060 446.75004 498.25115
    ## 8      Leray 19 Extrapolation       1 0.8931503 265.82173 252.95741 278.68605
    ## 9      Leray 19 Extrapolation       2 0.8931503 184.94412 177.35387 192.53436

``` r
#estimate coverage associated with sample size - SSU had 20 samples
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 20, conf = 0.95)
```

    ##   Assemblage  t        Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 20 Extrapolation       0 0.8947716 503.82720 488.37525 519.27915
    ## 2     all18S 20 Extrapolation       1 0.8947716 439.63005 425.65363 453.60647
    ## 3     all18S 20 Extrapolation       2 0.8947716 371.01682 354.00887 388.02477
    ## 4        SSU 20      Observed       0 0.9002602 216.00000 199.44565 232.55435
    ## 5        SSU 20      Observed       1 0.9002602 119.79401 112.04412 127.54389
    ## 6        SSU 20      Observed       2 0.9002602  87.16048  82.30649  92.01448
    ## 7      Leray 20 Extrapolation       0 0.8975550 483.62721 458.09100 509.16342
    ## 8      Leray 20 Extrapolation       1 0.8975550 268.29731 257.30649 279.28813
    ## 9      Leray 20 Extrapolation       2 0.8975550 185.34365 178.92327 191.76404

``` r
#estimate coverage associated with sample size - Leray had 15 samples
estimateD(iNEXT_all_primers, datatype = "incidence_freq", base = "size", level = 15, conf = 0.95)
```

    ##   Assemblage  t      Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 15 Rarefaction       0 0.7782934 456.55521 442.19733 470.91309
    ## 2     all18S 15 Rarefaction       1 0.7782934 397.80495 385.13943 410.47046
    ## 3     all18S 15 Rarefaction       2 0.7782934 337.28331 324.49471 350.07192
    ## 4        SSU 15 Rarefaction       0 0.8860868 188.31443 177.50445 199.12442
    ## 5        SSU 15 Rarefaction       1 0.8860868 114.83746 108.84030 120.83462
    ## 6        SSU 15 Rarefaction       2 0.8860868  86.10699  82.17854  90.03543
    ## 7      Leray 15    Observed       0 0.8735544 423.00000 398.72521 447.27479
    ## 8      Leray 15    Observed       1 0.8735544 254.60925 242.11138 267.10713
    ## 9      Leray 15    Observed       2 0.8735544 182.84203 175.01628 190.66777

### 6.3.2 Individual ballast water tanks per marker

#### 6.3.2.1 all18S

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and tank and remove unessessary columns
all18S_tanks_sample_occurrance <- all18S_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(Tank, ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

#Remove any species with a Mean value of 0 
all18S_tanks_sample_occurrance_clean <- filter(all18S_tanks_sample_occurrance, 
                                              Mean > 0)

#Create two separate dataframes - one of only tank 57 and one of only tank 58
all18S_57_sample_occ_clean <- all18S_tanks_sample_occurrance_clean %>%
  filter(Tank == "Tank 57")

all18S_58_sample_occ_clean <- all18S_tanks_sample_occurrance_clean %>%
  filter(Tank == "Tank 58")

#The third dataframe, which will be species occurrance across all samples, will just be the all18S_tanks_sample_occurrance_clean dataframe


#Calculate the frequency of species occurance across samples for all three dataframes
all18S_57_species_occ <- all18S_57_sample_occ_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Tank_57=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


all18S_58_species_occ <- all18S_58_sample_occ_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Tank_58=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


all18S_tanks_species_occ <- all18S_tanks_sample_occurrance_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Vessel=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


#The first entry of each column should be the total number of sampling units
#Step 1: Calculate the abundance of each species, averaging between duplicate samples
#Step 2; find number of sites per year and change the output dataframe's column to the same name as the columns in the species_occ dataframes
all18S_57_sites <- as.data.frame(n_distinct(all18S_57_sample_occ_clean$ID, na.rm=TRUE))
colnames(all18S_57_sites)[1] <- "Tank_57"

all18S_58_sites <- as.data.frame(n_distinct(all18S_58_sample_occ_clean$ID, na.rm=TRUE))
colnames(all18S_58_sites)[1] <- "Tank_58"

all18S_vessel_sites <- as.data.frame(n_distinct(all18S_tanks_sample_occurrance_clean$ID, na.rm=TRUE))
colnames(all18S_vessel_sites)[1] <- "Vessel"

#Step 3: Add to the dataframes; number of sites MUST be the first row
all18S_57_final <- rbind(all18S_57_sites, all18S_57_species_occ[])

all18S_58_final <- rbind(all18S_58_sites, all18S_58_species_occ[])

all18S_vessel_final <- rbind(all18S_vessel_sites, all18S_tanks_species_occ[])


#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_all18S_57 <- list(all18S_57_final$Tank_57)
list_iNEXT_all18S_58 <- list(all18S_58_final$Tank_58)
list_iNEXT_all18S_vessel <- list(all18S_vessel_final$Vessel)

#Step 2: Make list for iNEXT
iNEXT_all18S_tanks <- list(list_iNEXT_all18S_57[[1]], list_iNEXT_all18S_58[[1]], list_iNEXT_all18S_vessel[[1]]) %>%
  setNames(c("Tank_57", "Tank_58", "Vessel"))


#Create iNEXT object
all18S.tanks.out.inc <- iNEXT(iNEXT_all18S_tanks, q=0, datatype="incidence_freq")

#Choose color palette (these are colorblind-friendly)
molecular_cols <- c("Tank_57" = "#CC79A7", "Tank_58" = "#009E73", "Vessel" = "#56B4E9")

#Sample‐size‐based R/E curves
all18S_tank_rarecurve <- ggiNEXT(all18S.tanks.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7),
        axis.title.x=element_blank()) +
  ggtitle("all18S")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(all18S_tank_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20tank%20curve-1.png)<!-- -->

Sample coverage curves:

``` r
#Sample‐size‐based R/E curves
all18S_sample_cov_rarecurve <- ggiNEXT(all18S.tanks.out.inc, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7),
        axis.title.x=element_blank())
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(all18S_sample_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20sample%20coverage%20curve%20per%20tank-1.png)<!-- -->

#### 6.3.2.2 SSU

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and tank and remove unessessary columns
SSU_tanks_sample_occurrance <- SSU_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(Tank, ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

#Remove any species with a Mean value of 0 
SSU_tanks_sample_occurrance_clean <- filter(SSU_tanks_sample_occurrance, 
                                              Mean > 0)

#Create two separate dataframes - one of only tank 57 and one of only tank 58
SSU_57_sample_occ_clean <- SSU_tanks_sample_occurrance_clean %>%
  filter(Tank == "Tank 57")

SSU_58_sample_occ_clean <- SSU_tanks_sample_occurrance_clean %>%
  filter(Tank == "Tank 58")

#The third dataframe, which will be species occurrance across all samples, will just be the SSU_tanks_sample_occurrance_clean dataframe


#Calculate the frequency of species occurance across samples for all three dataframes
SSU_57_species_occ <- SSU_57_sample_occ_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Tank_57=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


SSU_58_species_occ <- SSU_58_sample_occ_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Tank_58=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


SSU_tanks_species_occ <- SSU_tanks_sample_occurrance_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Vessel=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


#The first entry of each column should be the total number of sampling units
#Step 1: Calculate the abundance of each species, averaging between duplicate samples
#Step 2; find number of sites per year and change the output dataframe's column to the same name as the columns in the species_occ dataframes
SSU_57_sites <- as.data.frame(n_distinct(SSU_57_sample_occ_clean$ID, na.rm=TRUE))
colnames(SSU_57_sites)[1] <- "Tank_57"

SSU_58_sites <- as.data.frame(n_distinct(SSU_58_sample_occ_clean$ID, na.rm=TRUE))
colnames(SSU_58_sites)[1] <- "Tank_58"

SSU_vessel_sites <- as.data.frame(n_distinct(SSU_tanks_sample_occurrance_clean$ID, na.rm=TRUE))
colnames(SSU_vessel_sites)[1] <- "Vessel"

#Step 3: Add to the dataframes; number of sites MUST be the first row
SSU_57_final <- rbind(SSU_57_sites, SSU_57_species_occ[])

SSU_58_final <- rbind(SSU_58_sites, SSU_58_species_occ[])

SSU_vessel_final <- rbind(SSU_vessel_sites, SSU_tanks_species_occ[])


#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_SSU_57 <- list(SSU_57_final$Tank_57)
list_iNEXT_SSU_58 <- list(SSU_58_final$Tank_58)
list_iNEXT_SSU_vessel <- list(SSU_vessel_final$Vessel)

#Step 2: Make list for iNEXT
iNEXT_SSU_tanks <- list(list_iNEXT_SSU_57[[1]], list_iNEXT_SSU_58[[1]], list_iNEXT_SSU_vessel[[1]]) %>%
  setNames(c("Tank_57", "Tank_58", "Vessel"))


#Create iNEXT object
SSU.tanks.out.inc <- iNEXT(iNEXT_SSU_tanks, q=0, datatype="incidence_freq")

#Choose color palette (these are colorblind-friendly)
molecular_cols <- c("Tank_57" = "#CC79A7", "Tank_58" = "#009E73", "Vessel" = "#56B4E9")

#Sample‐size‐based R/E curves
SSU_tank_rarecurve <- ggiNEXT(SSU.tanks.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7),
        axis.title.y=element_blank(),
        axis.title.x=element_blank()) +
  ggtitle("SSU")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(SSU_tank_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20tank%20curve-1.png)<!-- -->

Sample coverage curves:

``` r
#Sample‐size‐based R/E curves
SSU_sample_cov_rarecurve <- ggiNEXT(SSU.tanks.out.inc, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7), 
        axis.title.y=element_blank(),
        axis.title.x=element_blank())
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(SSU_sample_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20sample%20coverage%20curve%20tank%20SSU-1.png)<!-- -->

#### 6.3.2.3 Leray

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and tank and remove unessessary columns
Leray_tanks_sample_occurrance <- Leray_rare_OTU %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus, Species)) %>%
  group_by(Tank, ID,
           OTU) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

#Remove any species with a Mean value of 0 
Leray_tanks_sample_occurrance_clean <- filter(Leray_tanks_sample_occurrance, 
                                              Mean > 0)

#Create two separate dataframes - one of only tank 57 and one of only tank 58
Leray_57_sample_occ_clean <- Leray_tanks_sample_occurrance_clean %>%
  filter(Tank == "Tank 57")

Leray_58_sample_occ_clean <- Leray_tanks_sample_occurrance_clean %>%
  filter(Tank == "Tank 58")

#The third dataframe, which will be species occurrance across all samples, will just be the Leray_tanks_sample_occurrance_clean dataframe


#Calculate the frequency of species occurance across samples for all three dataframes
Leray_57_species_occ <- Leray_57_sample_occ_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Tank_57=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


Leray_58_species_occ <- Leray_58_sample_occ_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Tank_58=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


Leray_tanks_species_occ <- Leray_tanks_sample_occurrance_clean %>%
  group_by(OTU) %>%
  #Count samples by species
  dplyr::summarize(Vessel=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("OTU")


#The first entry of each column should be the total number of sampling units
#Step 1: Calculate the abundance of each species, averaging between duplicate samples
#Step 2; find number of sites per year and change the output dataframe's column to the same name as the columns in the species_occ dataframes
Leray_57_sites <- as.data.frame(n_distinct(Leray_57_sample_occ_clean$ID, na.rm=TRUE))
colnames(Leray_57_sites)[1] <- "Tank_57"

Leray_58_sites <- as.data.frame(n_distinct(Leray_58_sample_occ_clean$ID, na.rm=TRUE))
colnames(Leray_58_sites)[1] <- "Tank_58"

Leray_vessel_sites <- as.data.frame(n_distinct(Leray_tanks_sample_occurrance_clean$ID, na.rm=TRUE))
colnames(Leray_vessel_sites)[1] <- "Vessel"

#Step 3: Add to the dataframes; number of sites MUST be the first row
Leray_57_final <- rbind(Leray_57_sites, Leray_57_species_occ[])

Leray_58_final <- rbind(Leray_58_sites, Leray_58_species_occ[])

Leray_vessel_final <- rbind(Leray_vessel_sites, Leray_tanks_species_occ[])


#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_Leray_57 <- list(Leray_57_final$Tank_57)
list_iNEXT_Leray_58 <- list(Leray_58_final$Tank_58)
list_iNEXT_Leray_vessel <- list(Leray_vessel_final$Vessel)

#Step 2: Make list for iNEXT
iNEXT_Leray_tanks <- list(list_iNEXT_Leray_57[[1]], list_iNEXT_Leray_58[[1]], list_iNEXT_Leray_vessel[[1]]) %>%
  setNames(c("Tank_57", "Tank_58", "Vessel"))


#Create iNEXT object
Leray.tanks.out.inc <- iNEXT(iNEXT_Leray_tanks, q=0, datatype="incidence_freq")

#Choose color palette (these are colorblind-friendly)
molecular_cols <- c("Tank_57" = "#CC79A7", "Tank_58" = "#009E73", "Vessel" = "#56B4E9")

#Sample‐size‐based R/E curves
Leray_tank_rarecurve <- ggiNEXT(Leray.tanks.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7),
        axis.title.y=element_blank(),
        axis.title.x=element_blank()) +
  ggtitle("Leray")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(Leray_tank_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20tank%20curve-1.png)<!-- -->

Sample coverage curves:

``` r
#Sample‐size‐based R/E curves
Leray_sample_cov_rarecurve <- ggiNEXT(Leray.tanks.out.inc, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7),
        axis.title.y=element_blank(),
        axis.title.x=element_blank())
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(Leray_sample_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20sample%20coverage%20curve%20tank%20Leray-1.png)<!-- -->

#### 6.3.2.4 Combine

``` r
combined_RE_plot <- all18S_tank_rarecurve + SSU_tank_rarecurve + Leray_tank_rarecurve +
  all18S_sample_cov_rarecurve + SSU_sample_cov_rarecurve + Leray_sample_cov_rarecurve +  plot_layout(ncol = 3) +   plot_layout(guides = 'collect')

ggsave(filename="R output/Combined_rare_tank.svg", 
       plot=combined_RE_plot, width=8, height=4, device=svg)
```

## 6.4 NMDS plots

Tranform dataframes to relative abundance

``` r
all18S_rare_OTU_RA = transform_sample_counts(all18S_rare_OTU, function(x){x / sum(x)})
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_rare_OTU_RA = transform_sample_counts(SSU_rare_OTU, function(x){x / sum(x)})
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_rare_OTU_RA = transform_sample_counts(Leray_rare_OTU, function(x){x / sum(x)})
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

### 6.4.1 Individual markers

#### 6.4.1.1 all18S

``` r
all18S.nmds.ord <- ordinate(
  physeq = all18S_rare_OTU_RA, 
  method = "NMDS", 
  distance = "bray"
)
```

    ## Run 0 stress 0.1614208 
    ## Run 1 stress 0.1536431 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1420593  max resid 0.335213 
    ## Run 2 stress 0.1527475 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1399254  max resid 0.383842 
    ## Run 3 stress 0.1503595 
    ## ... New best solution
    ## ... Procrustes: rmse 0.08746244  max resid 0.2473776 
    ## Run 4 stress 0.1587813 
    ## Run 5 stress 0.1466183 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1717134  max resid 0.4600776 
    ## Run 6 stress 0.1466191 
    ## ... Procrustes: rmse 0.001216463  max resid 0.003901533 
    ## ... Similar to previous best
    ## Run 7 stress 0.1503595 
    ## Run 8 stress 0.15036 
    ## Run 9 stress 0.1369243 
    ## ... New best solution
    ## ... Procrustes: rmse 0.08861317  max resid 0.2280774 
    ## Run 10 stress 0.1537106 
    ## Run 11 stress 0.1527469 
    ## Run 12 stress 0.1643911 
    ## Run 13 stress 0.1554689 
    ## Run 14 stress 0.1503598 
    ## Run 15 stress 0.1369243 
    ## ... New best solution
    ## ... Procrustes: rmse 0.000174917  max resid 0.000618291 
    ## ... Similar to previous best
    ## Run 16 stress 0.1503596 
    ## Run 17 stress 0.1612894 
    ## Run 18 stress 0.1679064 
    ## Run 19 stress 0.1466182 
    ## Run 20 stress 0.1369244 
    ## ... Procrustes: rmse 0.0003657081  max resid 0.001292226 
    ## ... Similar to previous best
    ## *** Best solution repeated 2 times

``` r
#Plot, color coding by Tank
all18S.nmds.tank <- plot_ordination(
  physeq = all18S_rare_OTU_RA,
  ordination = all18S.nmds.ord) + 
  scale_colour_manual(values = c("Tank 57" = "#7570B3", "Tank 58" = "#D95F02"), "Tank") +
  geom_point(mapping = aes(colour = factor(Tank), size = 5)) +
  guides(size=FALSE) +
  guides(shape = guide_legend(override.aes = list(size = 3))) +
  theme(plot.title = element_text(size = 18, hjust = 0.5),
        text = element_text(size = 18), 
        axis.title = element_text(size = 15),
        panel.spacing = unit(1, "lines"), 
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.justification = c("right", "top")) +
  stat_ellipse(aes(group=Tank)) +
  ggtitle("all18S")
```

    ## Warning: The `<scale>` argument of `guides()` cannot be `FALSE`. Use "none" instead as
    ## of ggplot2 3.3.4.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
print(all18S.nmds.tank)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all%2018S%20NMDS%20bray-1.png)<!-- -->

##### 6.4.1.1.1 Run PERMANOVA

``` r
#Run PERMANOVA with Bray-Curtis dissimilarity

#all18S
all18S_bray <- phyloseq::distance(all18S_rare_OTU_RA, method = "bray")
all18S_bray_df <- data.frame(sample_data(all18S_rare_OTU_RA))
all18S_output <- adonis2(all18S_bray ~ Tank, data = all18S_bray_df)
all18S_output
```

    ## Permutation test for adonis under reduced model
    ## Terms added sequentially (first to last)
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = all18S_bray ~ Tank, data = all18S_bray_df)
    ##          Df SumOfSqs      R2      F Pr(>F)
    ## Tank      1   0.1340 0.01648 0.2849  0.982
    ## Residual 17   7.9941 0.98352              
    ## Total    18   8.1281 1.00000

#### 6.4.1.2 SSU

``` r
SSU.nmds.ord <- ordinate(
  physeq = SSU_rare_OTU_RA, 
  method = "NMDS", 
  distance = "bray"
)
```

    ## Run 0 stress 0.03290571 
    ## Run 1 stress 0.03898894 
    ## Run 2 stress 0.03290575 
    ## ... Procrustes: rmse 2.567279e-05  max resid 8.292937e-05 
    ## ... Similar to previous best
    ## Run 3 stress 0.0388437 
    ## Run 4 stress 0.03884372 
    ## Run 5 stress 0.03908398 
    ## Run 6 stress 0.03290566 
    ## ... New best solution
    ## ... Procrustes: rmse 8.679298e-05  max resid 0.0002853462 
    ## ... Similar to previous best
    ## Run 7 stress 0.03987146 
    ## Run 8 stress 0.03826953 
    ## Run 9 stress 0.03987142 
    ## Run 10 stress 0.03998364 
    ## Run 11 stress 0.03884388 
    ## Run 12 stress 0.03998391 
    ## Run 13 stress 0.0328011 
    ## ... New best solution
    ## ... Procrustes: rmse 0.008513896  max resid 0.02664359 
    ## Run 14 stress 0.03898865 
    ## Run 15 stress 0.03898882 
    ## Run 16 stress 0.03280105 
    ## ... New best solution
    ## ... Procrustes: rmse 2.237418e-05  max resid 7.65163e-05 
    ## ... Similar to previous best
    ## Run 17 stress 0.03998353 
    ## Run 18 stress 0.03908377 
    ## Run 19 stress 0.0398713 
    ## Run 20 stress 0.03290571 
    ## ... Procrustes: rmse 0.008488452  max resid 0.02662354 
    ## *** Best solution repeated 1 times

``` r
#Plot, color coding by Tank
SSU.nmds.tank <- plot_ordination(
  physeq = SSU_rare_OTU_RA,
  ordination = SSU.nmds.ord) + 
  scale_colour_manual(values = c("Tank 57" = "#7570B3", "Tank 58" = "#D95F02"), "Tank") +
  geom_point(mapping = aes(colour = factor(Tank), size = 5)) +
  guides(size=FALSE) +
  guides(shape = guide_legend(override.aes = list(size = 3))) +
  theme(plot.title = element_text(size = 18, hjust = 0.5),
        text = element_text(size = 18), 
        axis.title = element_text(size = 15),
        panel.spacing = unit(1, "lines"), 
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.justification = c("right", "top")) +
  stat_ellipse(aes(group=Tank)) +
  ggtitle("SSU")

print(SSU.nmds.tank)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20NMDS%20bray-1.png)<!-- -->

##### 6.4.1.2.1 Run PERMANOVA

``` r
#Run PERMANOVA with Bray-Curtis dissimilarity

#SSU
SSU_bray <- phyloseq::distance(SSU_rare_OTU_RA, method = "bray")
SSU_bray_df <- data.frame(sample_data(SSU_rare_OTU_RA))
SSU_output <- adonis2(SSU_bray ~ Tank, data = SSU_bray_df)
SSU_output
```

    ## Permutation test for adonis under reduced model
    ## Terms added sequentially (first to last)
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = SSU_bray ~ Tank, data = SSU_bray_df)
    ##          Df SumOfSqs      R2      F Pr(>F)
    ## Tank      1  0.14316 0.09197 1.8231  0.159
    ## Residual 18  1.41347 0.90803              
    ## Total    19  1.55663 1.00000

#### 6.4.1.3 Leray

``` r
Leray.nmds.ord <- ordinate(
  physeq = Leray_rare_OTU_RA, 
  method = "NMDS", 
  distance = "bray"
)
```

    ## Run 0 stress 0.0897598 
    ## Run 1 stress 0.08530704 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1745417  max resid 0.4313107 
    ## Run 2 stress 0.08346145 
    ## ... New best solution
    ## ... Procrustes: rmse 0.02241858  max resid 0.07496914 
    ## Run 3 stress 0.0900956 
    ## Run 4 stress 0.08346158 
    ## ... Procrustes: rmse 0.0001712037  max resid 0.0004662826 
    ## ... Similar to previous best
    ## Run 5 stress 0.09006446 
    ## Run 6 stress 0.08530703 
    ## Run 7 stress 0.08993375 
    ## Run 8 stress 0.08975977 
    ## Run 9 stress 0.08346155 
    ## ... Procrustes: rmse 0.0001460079  max resid 0.00039488 
    ## ... Similar to previous best
    ## Run 10 stress 0.09717239 
    ## Run 11 stress 0.3620357 
    ## Run 12 stress 0.09006414 
    ## Run 13 stress 0.08975973 
    ## Run 14 stress 0.0899463 
    ## Run 15 stress 0.08346147 
    ## ... Procrustes: rmse 6.244865e-05  max resid 0.0001696021 
    ## ... Similar to previous best
    ## Run 16 stress 0.09006414 
    ## Run 17 stress 0.08959155 
    ## Run 18 stress 0.08346144 
    ## ... New best solution
    ## ... Procrustes: rmse 9.187123e-06  max resid 2.280573e-05 
    ## ... Similar to previous best
    ## Run 19 stress 0.08346144 
    ## ... New best solution
    ## ... Procrustes: rmse 2.454179e-05  max resid 6.661114e-05 
    ## ... Similar to previous best
    ## Run 20 stress 0.09774133 
    ## *** Best solution repeated 1 times

``` r
#Plot, color coding by Tank
Leray.nmds.tank <- plot_ordination(
  physeq = Leray_rare_OTU_RA,
  ordination = Leray.nmds.ord) + 
  scale_colour_manual(values = c("Tank 57" = "#7570B3", "Tank 58" = "#D95F02"), "Tank") +
  geom_point(mapping = aes(colour = factor(Tank), size = 5)) +
  guides(size=FALSE) +
  guides(shape = guide_legend(override.aes = list(size = 3))) +
  theme(plot.title = element_text(size = 18, hjust = 0.5),
        text = element_text(size = 18), 
        axis.title = element_text(size = 15),
        panel.spacing = unit(1, "lines"), 
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(), 
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        legend.justification = c("right", "top")) +
  stat_ellipse(aes(group=Tank)) +
  ggtitle("Leray")

print(Leray.nmds.tank)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20NMDS%20bray-1.png)<!-- -->

##### 6.4.1.3.1 Run PERMANOVA

``` r
#Run PERMANOVA with Bray-Curtis dissimilarity

#F230
Leray_bray <- phyloseq::distance(Leray_rare_OTU_RA, method = "bray")
Leray_bray_df <- data.frame(sample_data(Leray_rare_OTU_RA))
Leray_output <- adonis2(Leray_bray ~ Tank, data = Leray_bray_df)
Leray_output
```

    ## Permutation test for adonis under reduced model
    ## Terms added sequentially (first to last)
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = Leray_bray ~ Tank, data = Leray_bray_df)
    ##          Df SumOfSqs      R2      F Pr(>F)  
    ## Tank      1  0.13526 0.16182 2.5099  0.022 *
    ## Residual 13  0.70059 0.83818                
    ## Total    14  0.83585 1.00000                
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

#### 6.4.1.4 Combine plots

``` r
combined_NMDS_tank_plot <- all18S.nmds.tank + SSU.nmds.tank + Leray.nmds.tank +  plot_layout(ncol = 4) + plot_layout(guides = 'collect')

ggsave(filename="R output/Combined_NMDS_tank_plots.svg", 
       plot=combined_NMDS_tank_plot, width=16, height=4, device=svg)
```

# 7 Community composition (ASVs from here down)

## 7.1 Phylum level plots

### 7.1.1 Edit Phylum names

Fixing taxonomy; correct taxonomy is based on World Register of Marine
Species. Need to use two categories to correctly identify the names that
need to be replaced. Using as.character(Phylum) leaves correct Phylum
names in place while only replacing the specified Phylum name.

``` r
#Leray replacements
#Replace Eukaryota_kingdom_phylum with Myzozoa when Class = Dinophyceae 
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Eukaryota_kingdom_phylum' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Replace Eukaryota_kingdom_phylum with Ochrophyta when Class = Raphidophyceae 
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Eukaryota_kingdom_phylum' &
                Class == 'Raphidophyceae', 
                          "Ochrophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Metazoa Kingdom' &
                Class == 'Metazoa Kingdom', 
                          "Un. Animalia Phylum", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Replace phylum level name with Heterokontophyta when class = Coscinodiscophytina, Coscinodiscophyceae, or Mediophyceae
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Coscinodiscophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#If genus = Chaetoceros and Phylum = Diatomea, make Phylum Heterokontophyta
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#If class = Mediophyceae (no genus or species level assignment given) then Phylum should be Ochrophyta
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#If phylum level = Diatomea with no lower level taxonomic assignment, 


#SSU replacements
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'd__Eukaryota Kingdom' &
                Class == 'd__Eukaryota Kingdom', 
                          "Un. Eukaryota Phylum", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Animalia' &
                Species == 'Anthopleura_elegantissima', 
                          "Cnidaria", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Nematozoa Phylum', 
                          "Nematoda", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Lophophorata' &
                Class == 'Phoroniformea', 
                          "Phoronida", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Protalveolata' &
                Class == 'Syndiniales', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#all18S replacements
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Chromadorea', 
                          "Nematoda", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Tunicata' &
                Class == 'Ascidiacea', 
                          "Chordata", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Species == 'Ditylum_brightwellii', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Double check the taxonomy tables
View(tax_table(all18S_rare))
View(tax_table(SSU_rare))
View(tax_table(Leray_rare))
```

### 7.1.2 Create a manual color scale function

``` r
#This assigns a color to each taxa and is used in place of scale_fill_manual; 
#make sure all taxa from all data sets are included here so that this function can 
#be used to create all graphs 

scale_fill_phylum <- function(...){
  ggplot2:::manual_scale(
    'fill', 
    values = setNames(c("black", "#472D7AFF", "#440154FF", "#3B518BFF", 
                        
                        "#3288BD", "#56B4E9", "#2A778EFF", 
                        
                        "#1F958BFF", "#21A585FF", "#25AC82FF", "#ABDDA4", 
                        
                        "#66C2A5", "#009E73", "#29AF7FFF", "#32B67AFF", 
                        
                        "#3CBC74FF", "#57C766FF", "#5EC962FF", 
                        
                        "#A2DA37FF", "#E6F598", "#ECE51BFF", 
                        
                        "#F6E726FF", "#FEE08B", "#FDAE61", 
                        
                        "#FCA537FF", "#E69F00", "#F68D45FF", "#F46D43", 
                        
                        "#DD5E66FF", "#D53E4F", "#9E0142", "#C13B82FF", 
                        
                        "#D7566CFF",  "#FF6699", "#CC79A7",
                        
                        "#A21C9AFF", "#A62098FF", "darkorchid3", "#5E4FA2",
                               
                       
                         "#CCCCCC", "#999999",
                        
                         "snow4", "#888888",
                        
                        "grey27"), 
                      
                      c("Amoebozoa", "Annelida", "Arthropoda", "Ascomycota",
                        
                        "Bacillariophyta", "Basidiomycota", "Bicosoecida",
                        
                        "Bryozoa", "Cercozoa", "Chaetognatha",
                        
                        "Chordata", "Cnidaria", "Diatomea", "Dinoflagellata",
                        
                        "Echinodermata", "Entoprocta",  
                        
                        "Haptophyta", "Hemichordata", "Holozoa",
                        
                        "Labyrinthulomycetes", "Lophophorata", "Mollusca",
                        
                         "Myzozoa", "Nematoda", "Nematozoa",
                        
                        "Nemertea", "Ochrophyta", "Phoronida",
                        
                        "Platyhelminthes", "Protalveolata", "Prymnesiophyceae",
                        
                        "Retaria", "Rhodophyta", "Tunicata", 
                        
                        
                        "Un. Animalia Phylum", "Un. Eukaryota Phylum", "Unassigned Kingdom")),
    ...
  )
}
```

#### 7.1.2.1 Color scale function for bar plots containing only taxa with overall abundance \>1%

``` r
#This assigns a color to each taxa and is used in place of scale_fill_manual; 
#make sure all taxa from all data sets are included here so that this function can 
#be used to create all graphs 

scale_fill_phylum <- function(...){
  ggplot2:::manual_scale(
    'fill', 
    values = setNames(c("black", "#472D7AFF", "#440154FF", "#3B518BFF", 
                        
                        "#3288BD", "#56B4E9", "#2A778EFF", 
                        
                        "#1F958BFF", "#21A585FF", "#25AC82FF", "#ABDDA4", 
                        
                        "#66C2A5", "#009E73", "#29AF7FFF", "#32B67AFF", 
                        
                        "#3CBC74FF", "#57C766FF", "#5EC962FF", 
                        
                        "#A2DA37FF", "#E6F598", "#ECE51BFF", 
                        
                        "#F6E726FF", "#FEE08B", "#FDAE61", 
                        
                        "#FCA537FF", "#E69F00", "#F68D45FF", "#F46D43", 
                        
                        "#DD5E66FF", "#D53E4F", "#9E0142", "#C13B82FF", 
                        
                        "#D7566CFF",  "#FF6699", "#CC79A7",
                        
                        "#A21C9AFF", "#A62098FF", "darkorchid3", "#5E4FA2",
                               
                       
                         "#CCCCCC", "#999999",
                        
                         "snow4", "#888888",
                        
                        "grey27"), 
                      
                      c("Annelida", "Arthropoda", "Chaetognatha",
                        
                        "Chordata", "Cnidaria", "Diatomea", 
                        
                        "Echinodermata", "Mollusca", "Platyhelminthes",  
                        
                        "Un. Animalia Phylum", "Un. Eukaryota Phylum")),
    ...
  )
}
```

### 7.1.3 Group by tank and sample number

#### 7.1.3.1 All 18S

``` r
#Examining by tank and sample number
all18SSeqR_phylum_tank <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, 
           Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.01) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override
    ## using the `.groups` argument.

``` r
#Creating plot  
all18SSeqR_tank_phylum_bar <- ggplot(all18SSeqR_phylum_tank, aes(x = Sample_number, y = Mean, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum() +
  
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Sample ID") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) +
  facet_wrap(~ Tank, scale="free")
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: The `size` argument of `element_line()` is deprecated as of ggplot2 3.4.0.
    ## ℹ Please use the `linewidth` argument instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
print(all18SSeqR_tank_phylum_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/all18SSeqR_phylum_tank_bar.svg", 
       plot=all18SSeqR_tank_phylum_bar, width=5, height=5, device=svg)
```

#### 7.1.3.2 SSU

``` r
#Examining BCC by sample type & voyage
SSU_SeqR_phylum_tank <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, 
           Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.01) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override
    ## using the `.groups` argument.

``` r
#Creating plot  
SSU_SeqR_tank_phylum_bar <- ggplot(SSU_SeqR_phylum_tank, aes(x = Sample_number, y = Mean, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum() +
  
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Sample ID") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) +
  facet_wrap(~ Tank, scale="free")

print(SSU_SeqR_tank_phylum_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/SSUSeqR_phylum_tank_bar.svg", 
       plot=SSU_SeqR_tank_phylum_bar, width=6, height=5, device=svg)
```

#### 7.1.3.3 Leray

``` r
#Examining BCC by sample type & voyage
Leray_SeqR_phylum_tank <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, 
           Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.01) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override
    ## using the `.groups` argument.

``` r
#Creating plot  
Leray_SeqR_tank_phylum_bar <- ggplot(Leray_SeqR_phylum_tank, aes(x = Sample_number, y = Mean, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum() +
  
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Sample ID") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) +
  facet_wrap(~ Tank, scale="free")

print(Leray_SeqR_tank_phylum_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/LeraySeqR_phylum_tank_bar.svg", 
       plot=Leray_SeqR_tank_phylum_bar, width=6, height=5, device=svg)
```

#### 7.1.3.4 Combine plots

Combining using patchwork.

``` r
combined_community_plot <- (all18SSeqR_tank_phylum_bar + SSU_SeqR_tank_phylum_bar + Leray_SeqR_tank_phylum_bar) + plot_layout(guides = "collect") & theme(legend.position = 'bottom')

ggsave(filename="R output/Combined_phylum_tank_bar_morethan1.svg", 
       plot=combined_community_plot, width=12, height=8, device=svg)
```

### 7.1.4 Group by tank and sample number with taxa = \<1% grouped together

#### 7.1.4.1 Create new color scale function

``` r
#This assigns a color to each taxa and is used in place of scale_fill_manual; 
#make sure all taxa from all data sets are included here so that this function can 
#be used to create all graphs 

scale_fill_phylum_one <- function(...){
  ggplot2:::manual_scale(
    'fill', 
    values = setNames(c("#f0f0f0", "#527fe8", "#fd8e7c",
                        
                        "#fc5a45", "#fec5ba", "#f7e3C0", 
                        
                        "#efc985", "#c7af52", "#7053ff", 
                        
                        "#9e88ff", "#7fe0ea", "#C3D7A4",
                        
                        "black"), 
                      
                      c("<1%", "Annelida", "Arthropoda", 
                        
                        "Chaetognatha", "Chordata", "Cnidaria", 
                        
                        "Heterokontophyta", "Echinodermata", "Mollusca", 
                        
                        "Platyhelminthes", "Phoronida", "Un. Animalia Phylum", 
                        
                        "Un. Eukaryota Phylum")),
    ...
  )
}
```

#### 7.1.4.2 All 18S

``` r
#Trying to group taxa that are <1% together
all18SSeqR_phylum_tank_1percentgrouped <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number) %>%
  mutate(totalSum = sum(Abundance)) %>%
  ungroup() %>%   
  group_by(Tank, Sample_number, Phylum, totalSum) %>%
  dplyr::summarize(Abundance = 
                     sum(Abundance, na.rm=TRUE), 
                   Phylum = 
                     ifelse(Abundance < 0.01, "<1%", Phylum)) %>% 
  group_by(Tank, Sample_number, Phylum, totalSum) %>%
  summarise(
    Abundance = sum(Abundance),
    RelAb = Abundance/totalSum) %>%
  unique()
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Phylum'. You can
    ## override using the `.groups` argument.

    ## Warning: Returning more (or less) than 1 row per `summarise()` group was deprecated in
    ## dplyr 1.1.0.
    ## ℹ Please use `reframe()` instead.
    ## ℹ When switching from `summarise()` to `reframe()`, remember that `reframe()`
    ##   always returns an ungrouped data frame and adjust accordingly.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Phylum',
    ## 'totalSum'. You can override using the `.groups` argument.

``` r
#Creating plot  
all18SSeqR_tank_phylum_bar_1percentgrouped <- ggplot(all18SSeqR_phylum_tank_1percentgrouped, aes(x = Sample_number, y = RelAb, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum_one() +
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Sample ID") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) +
  facet_wrap(~ Tank, scale="free") + ggtitle("all18S")

print(all18SSeqR_tank_phylum_bar_1percentgrouped)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20phylum%20bar%20chart%201%20percent%20grouped-1.png)<!-- -->

``` r
ggsave(filename="R output/all18SSeqR_phylum_tank_bar_1percentgrouped.svg", 
       plot=all18SSeqR_tank_phylum_bar_1percentgrouped, width=5, height=5, device=svg)
```

#### 7.1.4.3 SSU

``` r
#Trying to group taxa that are <1% together
SSU_SeqR_phylum_tank_1percentgrouped <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number) %>%
  mutate(totalSum = sum(Abundance)) %>%
  ungroup() %>%   
  group_by(Tank, Sample_number, Phylum, totalSum) %>%
  dplyr::summarize(Abundance = 
                     sum(Abundance, na.rm=TRUE), 
                   Phylum = 
                     ifelse(Abundance < 0.01, "<1%", Phylum)) %>% 
  group_by(Tank, Sample_number, Phylum, totalSum) %>%
  summarise(
    Abundance = sum(Abundance),
    RelAb = Abundance/totalSum) %>%
  unique()
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Phylum'. You can
    ## override using the `.groups` argument.

    ## Warning: Returning more (or less) than 1 row per `summarise()` group was deprecated in
    ## dplyr 1.1.0.
    ## ℹ Please use `reframe()` instead.
    ## ℹ When switching from `summarise()` to `reframe()`, remember that `reframe()`
    ##   always returns an ungrouped data frame and adjust accordingly.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Phylum',
    ## 'totalSum'. You can override using the `.groups` argument.

``` r
#Creating plot  
SSU_SeqR_tank_phylum_bar_1percentgrouped <- ggplot(SSU_SeqR_phylum_tank_1percentgrouped, aes(x = Sample_number, y = RelAb, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum_one() +
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Sample ID") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) +
  facet_wrap(~ Tank, scale="free") + ggtitle("SSU")

print(SSU_SeqR_tank_phylum_bar_1percentgrouped)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20phylum%20bar%20chart%201%20percent%20grouped-1.png)<!-- -->

``` r
ggsave(filename="R output/SSU_SeqR_phylum_tank_bar_1percentgrouped.svg", 
       plot=SSU_SeqR_tank_phylum_bar_1percentgrouped, width=5, height=5, device=svg)
```

#### 7.1.4.4 Leray

``` r
#Trying to group taxa that are <1% together
Leray_SeqR_phylum_tank_1percentgrouped <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number) %>%
  mutate(totalSum = sum(Abundance)) %>%
  ungroup() %>%   
  group_by(Tank, Sample_number, Phylum, totalSum) %>%
  dplyr::summarize(Abundance = 
                     sum(Abundance, na.rm=TRUE), 
                   Phylum = 
                     ifelse(Abundance < 0.01, "<1%", Phylum)) %>% 
  group_by(Tank, Sample_number, Phylum, totalSum) %>%
  summarise(
    Abundance = sum(Abundance),
    RelAb = Abundance/totalSum) %>%
  unique()
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Phylum'. You can
    ## override using the `.groups` argument.

    ## Warning: Returning more (or less) than 1 row per `summarise()` group was deprecated in
    ## dplyr 1.1.0.
    ## ℹ Please use `reframe()` instead.
    ## ℹ When switching from `summarise()` to `reframe()`, remember that `reframe()`
    ##   always returns an ungrouped data frame and adjust accordingly.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Phylum',
    ## 'totalSum'. You can override using the `.groups` argument.

``` r
#Creating plot  
Leray_SeqR_tank_phylum_bar_1percentgrouped <- ggplot(Leray_SeqR_phylum_tank_1percentgrouped, aes(x = Sample_number, y = RelAb, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum_one() +
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Sample ID") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) +
  facet_wrap(~ Tank, scale="free") + ggtitle("Leray")

print(Leray_SeqR_tank_phylum_bar_1percentgrouped)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20phylum%20bar%20chart%201%20percent%20grouped-1.png)<!-- -->

``` r
ggsave(filename="R output/Leray_SeqR_phylum_tank_bar_1percentgrouped.svg", 
       plot=Leray_SeqR_tank_phylum_bar_1percentgrouped, width=5, height=5, device=svg)
```

#### 7.1.4.5 Combine plots

``` r
combined_community_plot_2 <- (
    all18SSeqR_tank_phylum_bar_1percentgrouped +
    SSU_SeqR_tank_phylum_bar_1percentgrouped +
    Leray_SeqR_tank_phylum_bar_1percentgrouped) + 
  plot_layout(guides = "collect") & theme(legend.position = 'right')

ggsave(filename="R output/Combined_phylum_tank_bar_final.svg", 
       plot=combined_community_plot_2, width=12, height=7, device=svg)
```

### 7.1.5 Average community composition for each marker

#### 7.1.5.1 Plot as a bar chart

##### 7.1.5.1.1 Create and combine dataframes

``` r
#Calculate average community composition for each marker
all18S_SeqR_phylum_avg <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_SeqR_phylum_avg <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_SeqR_phylum_avg <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Add a column identifiying the marker type to each dataframe
all18S_SeqR_phylum_avg$marker <- "all18S"
SSU_SeqR_phylum_avg$marker <- "SSU"
Leray_SeqR_phylum_avg$marker <- "Leray"

#Combine dataframes
marker_18S_combined <- merge(all18S_SeqR_phylum_avg, SSU_SeqR_phylum_avg,   
                                  by = c("Phylum", "Mean", "marker"), all=TRUE)

marker_all_combined <- merge(marker_18S_combined, Leray_SeqR_phylum_avg,   
                                  by = c("Phylum", "Mean", "marker"), all=TRUE)
```

##### 7.1.5.1.2 Plot combined markers

``` r
#Order variables
marker_all_combined$marker <- factor(marker_all_combined$marker, 
               levels = c("all18S", "SSU", "Leray"),
               labels = c("all18S", "SSU", "Leray"))

#Creating plot  
all_marker_phylum_avg_bar <- ggplot(marker_all_combined, 
                                    aes(x=marker, y = Mean, fill = Phylum)) + 
  geom_bar(stat="identity", colour = "black", size=0.3, position = "fill") +
  scale_fill_phylum() +
  
  guides(fill = guide_legend(reverse = FALSE, keywidth = 1, keyheight = 1)) +
  ylab("Relative Abundance") + xlab("Marker") +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust=1, size=8, 
                                    colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", size=0.1), 
        axis.ticks.y = element_line(colour="#000000", size=0.1),
                        legend.text = element_text(size = 7)) 

print(all_marker_phylum_avg_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all%20marker%20average%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_bar.svg", 
       plot=all_marker_phylum_avg_bar, width=6, height=5, device=svg)
```

#### 7.1.5.2 Plot as a boxplot (rel. abund.)

Seeing if this will be easier to decipher than having so many colors on
one chart. Calculating relative abundance and plotting.

##### 7.1.5.2.1 Create and combine dataframes

``` r
#Calculate average community composition for each marker
all18S_SeqR_sample_phylum_avg <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override
    ## using the `.groups` argument.

``` r
SSU_SeqR_sample_phylum_avg <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override using the `.groups` argument.

``` r
Leray_SeqR_sample_phylum_avg <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override using the `.groups` argument.

``` r
#Add a column identifiying the marker type to each dataframe
all18S_SeqR_sample_phylum_avg$marker <- "all18S"
SSU_SeqR_sample_phylum_avg$marker <- "SSU"
Leray_SeqR_sample_phylum_avg$marker <- "Leray"

#Combine dataframes
marker_18S_combined_sample <- merge(all18S_SeqR_sample_phylum_avg,
                                    SSU_SeqR_sample_phylum_avg,   
                                  by = c("Tank", "Sample_number",
                                         "Phylum", "Mean", "marker"), all=TRUE)

marker_all_combined_sample <- merge(marker_18S_combined_sample, 
                             Leray_SeqR_sample_phylum_avg,   
                                  by = c("Tank", "Sample_number",
                                         "Phylum", "Mean", "marker"), all=TRUE)
```

##### 7.1.5.2.2 Plot combined markers

``` r
#Plot
combined_boxplot <- ggplot(data=marker_all_combined_sample, aes(x=marker, y=Mean), alpha=0.1) + 
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=Phylum)) +
  facet_wrap(~Phylum, scale="free") +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(),
        axis.title.x = element_blank())

print(combined_boxplot)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phyla%20boxplot-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_boxplot.svg", 
       plot=combined_boxplot, width=16, height=12, device=svg)
```

##### 7.1.5.2.3 Print all boxplot values

Print the 5 main boxplot values, where whisker endpoints are ymin and
ymax, box endpoints are lower and upper, and the median is middle.

``` r
boxplot_all_phyla_stats <- as.data.frame(layer_data(combined_boxplot))
boxplot_all_phyla_stats
```

    ##       fill         ymin        lower       middle        upper         ymax
    ## 1  #009E73 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 2  #E69F00 7.064142e-05 4.556372e-03 9.677875e-03 1.674202e-02 3.249506e-02
    ## 3  #56B4E9 2.966940e-03 6.887539e-03 8.971461e-03 1.102006e-02 1.610624e-02
    ## 4  #009E73 2.825657e-04 6.499011e-03 1.582368e-02 2.221673e-02 4.210229e-02
    ## 5  #E69F00 5.084770e-01 6.859635e-01 7.947160e-01 8.851017e-01 9.785250e-01
    ## 6  #56B4E9 1.918621e-01 2.655764e-01 3.078553e-01 4.284756e-01 6.684798e-01
    ## 7  #009E73 3.146369e-01 5.841516e-01 7.367901e-01 8.537723e-01 9.947019e-01
    ## 8  #56B4E9 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 9  #009E73 7.064142e-05 8.830178e-05 1.059621e-04 1.236225e-04 1.412828e-04
    ## 10 #56B4E9 3.532071e-04 3.532071e-04 3.532071e-04 3.532071e-04 3.532071e-04
    ## 11 #E69F00 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 12 #E69F00 7.064142e-05 1.236225e-04 1.766036e-04 2.295846e-04 2.825657e-04
    ## 13 #56B4E9 7.064142e-05 8.123764e-04 1.412828e-03 1.660073e-03 2.472450e-03
    ## 14 #009E73 1.412828e-04 1.412828e-04 1.766036e-04 2.295846e-04 2.825657e-04
    ## 15 #E69F00 7.064142e-05 7.064142e-05 1.059621e-04 1.942639e-04 2.825657e-04
    ## 16 #009E73 7.064142e-05 6.357728e-04 1.200904e-03 2.048601e-03 2.896298e-03
    ## 17 #E69F00 3.108223e-03 4.711783e-02 1.155694e-01 1.583074e-01 2.446313e-01
    ## 18 #56B4E9 2.393331e-01 4.728031e-01 5.955778e-01 6.418127e-01 7.203306e-01
    ## 19 #009E73 3.673354e-03 8.544080e-02 1.749082e-01 2.506888e-01 3.048177e-01
    ## 20 #E69F00 2.119243e-04 6.710935e-04 1.130263e-03 8.159084e-03 1.518791e-02
    ## 21 #56B4E9 7.064142e-05 2.140435e-02 4.273806e-02 6.407177e-02 8.540548e-02
    ## 22 #009E73 8.406329e-03 8.406329e-03 8.406329e-03 8.406329e-03 8.406329e-03
    ## 23 #E69F00 2.472450e-03 4.114863e-03 6.145804e-03 8.900819e-03 1.250353e-02
    ## 24 #56B4E9 2.119243e-03 3.496750e-03 4.591693e-03 7.452670e-03 1.087878e-02
    ## 25 #009E73 3.532071e-04 6.181125e-04 1.766036e-03 3.002261e-03 4.167844e-03
    ## 26 #009E73 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 27 #E69F00 4.238485e-04 7.770557e-04 9.889799e-04 1.483470e-03 2.260526e-03
    ## 28 #56B4E9 1.483470e-03 4.238485e-03 7.134784e-03 1.268014e-02 2.324103e-02
    ## 29 #009E73 7.064142e-05 6.357728e-04 1.306866e-03 2.207545e-03 3.390788e-03
    ## 30 #E69F00 7.064142e-05 1.412828e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 31 #56B4E9 1.412828e-04 1.589432e-04 2.119243e-04 3.178864e-04 3.532071e-04
    ## 32 #E69F00 1.412828e-04 3.532071e-04 5.651314e-04 6.534332e-04 9.889799e-04
    ## 33 #56B4E9 2.825657e-04 9.183385e-04 1.130263e-03 1.554111e-03 2.119243e-03
    ## 34 #009E73 7.064142e-05 1.412828e-04 2.119243e-04 2.825657e-04 3.532071e-04
    ## 35 #56B4E9 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 36 #009E73 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 37 #E69F00 9.889799e-04 2.119243e-03 5.510031e-03 1.504662e-02 2.790336e-02
    ## 38 #56B4E9 7.064142e-05 1.412828e-04 2.119243e-04 5.651314e-04 1.130263e-03
    ## 39 #009E73 2.825657e-04 2.060964e-02 4.619949e-02 1.428016e-01 2.912546e-01
    ## 40 #009E73 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 41 #E69F00 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 42 #E69F00 3.814637e-03 7.629274e-03 1.200904e-02 2.076858e-02 3.426109e-02
    ## 43 #56B4E9 5.368748e-03 1.285674e-02 1.462277e-02 1.992088e-02 3.044645e-02
    ## 44 #009E73 2.119243e-04 6.534332e-03 1.070218e-02 1.373976e-02 2.288782e-02
    ## 45 #E69F00 7.064142e-05 3.532071e-04 4.944900e-04 7.240746e-04 1.059621e-03
    ## 46 #56B4E9 7.064142e-05 2.825657e-04 3.532071e-04 8.476971e-04 1.059621e-03
    ## 47 #009E73 7.064142e-05 1.412828e-04 2.825657e-04 3.532071e-04 4.238485e-04
    ## 48 #E69F00 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 49 #56B4E9 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 50 #009E73 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 51 #E69F00 1.412828e-04 3.178864e-04 4.944900e-04 8.476971e-04 1.412828e-03
    ## 52 #56B4E9 7.064142e-05 2.825657e-04 5.651314e-04 1.200904e-03 2.189884e-03
    ## 53 #009E73 6.357728e-04 1.024301e-03 1.554111e-03 3.143543e-03 3.743995e-03
    ## 54 #56B4E9 2.825657e-04 2.825657e-04 2.825657e-04 2.825657e-04 2.825657e-04
    ## 55 #009E73 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 56 #56B4E9 1.412828e-04 5.651314e-04 1.130263e-03 2.048601e-03 3.108223e-03
    ## 57 #009E73 7.064142e-05 6.004521e-04 1.977960e-03 3.037581e-03 4.379768e-03
    ## 58 #E69F00 1.829613e-02 3.712207e-02 5.552416e-02 9.836818e-02 1.460865e-01
    ## 59 #56B4E9 7.134784e-03 2.423001e-02 2.684374e-02 3.910003e-02 4.853066e-02
    ## 60 #009E73 5.651314e-04 5.651314e-04 5.651314e-04 5.651314e-04 5.651314e-04
    ## 61 #009E73 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 62 #56B4E9 1.412828e-04 2.649053e-04 3.885278e-04 5.121503e-04 6.357728e-04
    ## 63 #56B4E9 2.119243e-03 3.108223e-03 4.803617e-03 5.757276e-03 9.183385e-03
    ## 64 #009E73 2.825657e-04 7.064142e-04 2.260526e-03 4.026561e-03 6.569652e-03
    ## 65 #56B4E9 1.412828e-04 8.830178e-04 1.448149e-03 2.225205e-03 3.602713e-03
    ##        outliers   notchupper    notchlower x flipped_aes            y PANEL
    ## 1               1.412828e-04  1.412828e-04 1       FALSE 1.412828e-04     1
    ## 2               1.409489e-02  5.260861e-03 1       FALSE           NA     2
    ## 3  0.025501.... 1.065734e-02  7.285580e-03 2       FALSE           NA     2
    ## 4               2.137673e-02  1.027063e-02 3       FALSE           NA     2
    ## 5               8.668990e-01  7.225330e-01 1       FALSE           NA     3
    ## 6               3.743107e-01  2.413999e-01 2       FALSE           NA     3
    ## 7               8.320467e-01  6.415334e-01 3       FALSE           NA     3
    ## 8               1.412828e-04  1.412828e-04 1       FALSE           NA     4
    ## 9               1.454234e-04  6.650082e-05 2       FALSE           NA     4
    ## 10              3.532071e-04  3.532071e-04 1       FALSE 3.532071e-04     5
    ## 11              7.064142e-05  7.064142e-05 1       FALSE 7.064142e-05     6
    ## 12              2.949875e-04  5.821962e-05 1       FALSE           NA     7
    ## 13 0.002966.... 1.816661e-03  1.008996e-03 2       FALSE           NA     7
    ## 14              2.463620e-04  1.068452e-04 3       FALSE           NA     7
    ## 15              1.857026e-04  2.622164e-05 1       FALSE           NA     8
    ## 16              2.489705e-03 -8.789690e-05 2       FALSE           NA     8
    ## 17              1.558730e-01  7.526571e-02 1       FALSE           NA     9
    ## 18              6.645260e-01  5.266297e-01 2       FALSE           NA     9
    ## 19              2.332901e-01  1.165263e-01 3       FALSE           NA     9
    ## 20              7.960909e-03 -5.700383e-03 1       FALSE           NA    10
    ## 21              9.040733e-02 -4.931205e-03 2       FALSE           NA    10
    ## 22              8.406329e-03  8.406329e-03 3       FALSE           NA    10
    ## 23              8.036257e-03  4.255351e-03 1       FALSE           NA    11
    ## 24 0.016883.... 6.205527e-03  2.977858e-03 2       FALSE           NA    11
    ## 25 0.007629.... 2.707774e-03  8.242971e-04 3       FALSE           NA    11
    ## 26              1.412828e-04  1.412828e-04 1       FALSE 1.412828e-04    12
    ## 27 0.003885.... 1.298540e-03  6.794199e-04 1       FALSE           NA    13
    ## 28 0.039064.... 1.057859e-02  3.690977e-03 2       FALSE           NA    13
    ## 29 0.004944.... 1.892209e-03  7.215235e-04 3       FALSE           NA    13
    ## 30              2.763643e-04  1.474842e-04 1       FALSE           NA    14
    ## 31 0.000847.... 3.144478e-04  1.094008e-04 2       FALSE           NA    14
    ## 32              7.328420e-04  3.974208e-04 1       FALSE           NA    15
    ## 33              1.389629e-03  8.708966e-04 2       FALSE           NA    15
    ## 34              3.408044e-04  8.304416e-05 3       FALSE           NA    15
    ## 35              2.119243e-04  2.119243e-04 1       FALSE 2.119243e-04    16
    ## 36              2.119243e-04  2.119243e-04 2       FALSE 2.119243e-04    16
    ## 37              1.046388e-02  5.561775e-04 1       FALSE           NA    17
    ## 38              4.650398e-04 -4.119124e-05 2       FALSE           NA    17
    ## 39              8.936977e-02  3.029210e-03 3       FALSE           NA    17
    ## 40              7.064142e-05  7.064142e-05 1       FALSE 7.064142e-05    18
    ## 41              7.064142e-05  7.064142e-05 1       FALSE 7.064142e-05    19
    ## 42              1.704411e-02  6.973978e-03 1       FALSE           NA    20
    ## 43              1.750462e-02  1.174093e-02 2       FALSE           NA    20
    ## 44 0.026702.... 1.324784e-02  8.156508e-03 3       FALSE           NA    20
    ## 45              6.636451e-04  3.253348e-04 1       FALSE           NA    21
    ## 46 0.002896.... 6.008551e-04  1.055591e-04 2       FALSE           NA    21
    ## 47 0.001342.... 3.941791e-04  1.709522e-04 3       FALSE           NA    21
    ## 48              7.064142e-05  7.064142e-05 1       FALSE 7.064142e-05    22
    ## 49              1.412828e-04  1.412828e-04 2       FALSE 1.412828e-04    22
    ## 50              1.412828e-04  1.412828e-04 3       FALSE 1.412828e-04    22
    ## 51              8.108844e-04  1.780956e-04 1       FALSE           NA    23
    ## 52              1.048790e-03  8.147311e-05 2       FALSE           NA    23
    ## 53              2.819689e-03  2.885338e-04 3       FALSE           NA    23
    ## 54              2.825657e-04  2.825657e-04 1       FALSE 2.825657e-04    24
    ## 55              7.064142e-05  7.064142e-05 2       FALSE 7.064142e-05    24
    ## 56 0.004521.... 1.756692e-03  5.038339e-04 1       FALSE           NA    25
    ## 57 0.011443.... 3.138979e-03  8.169410e-04 2       FALSE           NA    25
    ## 58              7.772446e-02  3.332386e-02 1       FALSE           NA    26
    ## 59              3.291003e-02  2.077745e-02 2       FALSE           NA    26
    ## 60              5.651314e-04  5.651314e-04 3       FALSE           NA    26
    ## 61              2.119243e-04  2.119243e-04 1       FALSE 2.119243e-04    27
    ## 62              6.647570e-04  1.122986e-04 1       FALSE           NA    28
    ## 63 0.022958.... 5.884309e-03  3.722924e-03 1       FALSE           NA    29
    ## 64 0.012362.... 3.532827e-03  9.882244e-04 1       FALSE           NA    30
    ## 65              2.508477e-03  3.878214e-04 1       FALSE           NA    31
    ##    group   ymin_final   ymax_final  xmin  xmax xid newx new_width weight colour
    ## 1      3 1.412828e-04 1.412828e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 2      1 7.064142e-05 3.249506e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 3      2 2.966940e-03 6.152868e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 4      3 2.825657e-04 4.210229e-02 2.625 3.375   3    3      0.75      1 grey20
    ## 5      1 5.084770e-01 9.785250e-01 0.625 1.375   1    1      0.75      1 grey20
    ## 6      2 1.918621e-01 6.684798e-01 1.625 2.375   2    2      0.75      1 grey20
    ## 7      3 3.146369e-01 9.947019e-01 2.625 3.375   3    3      0.75      1 grey20
    ## 8      2 1.412828e-04 1.412828e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 9      3 7.064142e-05 1.412828e-04 1.625 2.375   2    2      0.75      1 grey20
    ## 10     2 3.532071e-04 3.532071e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 11     1 7.064142e-05 7.064142e-05 0.625 1.375   1    1      0.75      1 grey20
    ## 12     1 7.064142e-05 2.825657e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 13     2 7.064142e-05 2.966940e-03 1.625 2.375   2    2      0.75      1 grey20
    ## 14     3 1.412828e-04 2.825657e-04 2.625 3.375   3    3      0.75      1 grey20
    ## 15     1 7.064142e-05 2.825657e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 16     3 7.064142e-05 2.896298e-03 1.625 2.375   2    2      0.75      1 grey20
    ## 17     1 3.108223e-03 2.446313e-01 0.625 1.375   1    1      0.75      1 grey20
    ## 18     2 2.393331e-01 7.203306e-01 1.625 2.375   2    2      0.75      1 grey20
    ## 19     3 3.673354e-03 3.048177e-01 2.625 3.375   3    3      0.75      1 grey20
    ## 20     1 2.119243e-04 1.518791e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 21     2 7.064142e-05 8.540548e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 22     3 8.406329e-03 8.406329e-03 2.625 3.375   3    3      0.75      1 grey20
    ## 23     1 2.472450e-03 1.250353e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 24     2 2.119243e-03 1.688330e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 25     3 3.532071e-04 1.419893e-02 2.625 3.375   3    3      0.75      1 grey20
    ## 26     3 1.412828e-04 1.412828e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 27     1 4.238485e-04 3.885278e-03 0.625 1.375   1    1      0.75      1 grey20
    ## 28     2 1.483470e-03 3.906471e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 29     3 7.064142e-05 4.944900e-03 2.625 3.375   3    3      0.75      1 grey20
    ## 30     1 7.064142e-05 2.119243e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 31     2 1.412828e-04 8.476971e-04 1.625 2.375   2    2      0.75      1 grey20
    ## 32     1 1.412828e-04 9.889799e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 33     2 2.825657e-04 2.119243e-03 1.625 2.375   2    2      0.75      1 grey20
    ## 34     3 7.064142e-05 3.532071e-04 2.625 3.375   3    3      0.75      1 grey20
    ## 35     2 2.119243e-04 2.119243e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 36     3 2.119243e-04 2.119243e-04 1.625 2.375   2    2      0.75      1 grey20
    ## 37     1 9.889799e-04 2.790336e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 38     2 7.064142e-05 1.130263e-03 1.625 2.375   2    2      0.75      1 grey20
    ## 39     3 2.825657e-04 2.912546e-01 2.625 3.375   3    3      0.75      1 grey20
    ## 40     3 7.064142e-05 7.064142e-05 0.625 1.375   1    1      0.75      1 grey20
    ## 41     1 7.064142e-05 7.064142e-05 0.625 1.375   1    1      0.75      1 grey20
    ## 42     1 3.814637e-03 3.426109e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 43     2 5.368748e-03 3.044645e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 44     3 2.119243e-04 2.670246e-02 2.625 3.375   3    3      0.75      1 grey20
    ## 45     1 7.064142e-05 1.059621e-03 0.625 1.375   1    1      0.75      1 grey20
    ## 46     2 7.064142e-05 2.896298e-03 1.625 2.375   2    2      0.75      1 grey20
    ## 47     3 7.064142e-05 1.342187e-03 2.625 3.375   3    3      0.75      1 grey20
    ## 48     1 7.064142e-05 7.064142e-05 0.625 1.375   1    1      0.75      1 grey20
    ## 49     2 1.412828e-04 1.412828e-04 1.625 2.375   2    2      0.75      1 grey20
    ## 50     3 1.412828e-04 1.412828e-04 2.625 3.375   3    3      0.75      1 grey20
    ## 51     1 1.412828e-04 1.412828e-03 0.625 1.375   1    1      0.75      1 grey20
    ## 52     2 7.064142e-05 2.189884e-03 1.625 2.375   2    2      0.75      1 grey20
    ## 53     3 6.357728e-04 3.743995e-03 2.625 3.375   3    3      0.75      1 grey20
    ## 54     2 2.825657e-04 2.825657e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 55     3 7.064142e-05 7.064142e-05 1.625 2.375   2    2      0.75      1 grey20
    ## 56     2 1.412828e-04 4.662334e-03 0.625 1.375   1    1      0.75      1 grey20
    ## 57     3 7.064142e-05 1.144391e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 58     1 1.829613e-02 1.460865e-01 0.625 1.375   1    1      0.75      1 grey20
    ## 59     2 7.134784e-03 4.853066e-02 1.625 2.375   2    2      0.75      1 grey20
    ## 60     3 5.651314e-04 5.651314e-04 2.625 3.375   3    3      0.75      1 grey20
    ## 61     3 2.119243e-04 2.119243e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 62     2 1.412828e-04 6.357728e-04 0.625 1.375   1    1      0.75      1 grey20
    ## 63     2 2.119243e-03 2.295846e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 64     3 2.825657e-04 1.236225e-02 0.625 1.375   1    1      0.75      1 grey20
    ## 65     2 1.412828e-04 3.602713e-03 0.625 1.375   1    1      0.75      1 grey20
    ##    alpha shape linetype linewidth
    ## 1     NA    19    solid       0.5
    ## 2     NA    19    solid       0.5
    ## 3     NA    19    solid       0.5
    ## 4     NA    19    solid       0.5
    ## 5     NA    19    solid       0.5
    ## 6     NA    19    solid       0.5
    ## 7     NA    19    solid       0.5
    ## 8     NA    19    solid       0.5
    ## 9     NA    19    solid       0.5
    ## 10    NA    19    solid       0.5
    ## 11    NA    19    solid       0.5
    ## 12    NA    19    solid       0.5
    ## 13    NA    19    solid       0.5
    ## 14    NA    19    solid       0.5
    ## 15    NA    19    solid       0.5
    ## 16    NA    19    solid       0.5
    ## 17    NA    19    solid       0.5
    ## 18    NA    19    solid       0.5
    ## 19    NA    19    solid       0.5
    ## 20    NA    19    solid       0.5
    ## 21    NA    19    solid       0.5
    ## 22    NA    19    solid       0.5
    ## 23    NA    19    solid       0.5
    ## 24    NA    19    solid       0.5
    ## 25    NA    19    solid       0.5
    ## 26    NA    19    solid       0.5
    ## 27    NA    19    solid       0.5
    ## 28    NA    19    solid       0.5
    ## 29    NA    19    solid       0.5
    ## 30    NA    19    solid       0.5
    ## 31    NA    19    solid       0.5
    ## 32    NA    19    solid       0.5
    ## 33    NA    19    solid       0.5
    ## 34    NA    19    solid       0.5
    ## 35    NA    19    solid       0.5
    ## 36    NA    19    solid       0.5
    ## 37    NA    19    solid       0.5
    ## 38    NA    19    solid       0.5
    ## 39    NA    19    solid       0.5
    ## 40    NA    19    solid       0.5
    ## 41    NA    19    solid       0.5
    ## 42    NA    19    solid       0.5
    ## 43    NA    19    solid       0.5
    ## 44    NA    19    solid       0.5
    ## 45    NA    19    solid       0.5
    ## 46    NA    19    solid       0.5
    ## 47    NA    19    solid       0.5
    ## 48    NA    19    solid       0.5
    ## 49    NA    19    solid       0.5
    ## 50    NA    19    solid       0.5
    ## 51    NA    19    solid       0.5
    ## 52    NA    19    solid       0.5
    ## 53    NA    19    solid       0.5
    ## 54    NA    19    solid       0.5
    ## 55    NA    19    solid       0.5
    ## 56    NA    19    solid       0.5
    ## 57    NA    19    solid       0.5
    ## 58    NA    19    solid       0.5
    ## 59    NA    19    solid       0.5
    ## 60    NA    19    solid       0.5
    ## 61    NA    19    solid       0.5
    ## 62    NA    19    solid       0.5
    ## 63    NA    19    solid       0.5
    ## 64    NA    19    solid       0.5
    ## 65    NA    19    solid       0.5

##### 7.1.5.2.4 Only plot top 10

Not including unassigned

``` r
#Calculate phyla that account for >0.2% of the total - looking at percentage across all samples and markers
marker_all_combined_sample_top_phyla <- marker_all_combined_sample %>%              group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Mean, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.002) %>%                             #Filter 
  arrange(Phylum)

#Filter the dataframe from above (marker_all_combined_sample) to contain only phyla listed in the _top_phyla dataframe above; excluding unassigned
marker_top_phyla <- marker_all_combined_sample %>% 
  filter(Phylum %in% c("Annelida", "Arthropoda", "Chaetognatha", "Chordata", "Cnidaria", "Echinodermata", "Heterokontophyta", "Mollusca", "Phoronida", "Platyhelminthes"))

#Order markers
marker_top_phyla$marker <- factor(marker_top_phyla$marker, 
               levels = c("all18S", "SSU", "Leray"),
               labels = c("all18S", "SSU", "Leray"))

#Plot
combined_boxplot_top_phyla <- ggplot(data=marker_top_phyla, 
                           aes(x=marker, y=Mean), alpha=0.1) + 
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=Phylum)) +
  facet_wrap(~Phylum, scale="free", nrow = 2) +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(),
        axis.title.x = element_blank())

print(combined_boxplot_top_phyla)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phyla%20boxplot%20top%20taxa-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_boxplot_top10.svg", 
       plot=combined_boxplot_top_phyla, width=12, height=8, device=svg)
```

##### 7.1.5.2.5 Print boxplot values

Print the 5 main boxplot values, where whisker endpoints are ymin and
ymax, box endpoints are lower and upper, and the median is middle.

``` r
boxplot_top_phyla_stats <- as.data.frame(layer_data(combined_boxplot_top_phyla))
boxplot_top_phyla_stats
```

    ##       fill         ymin        lower       middle        upper         ymax
    ## 1  #E69F00 7.064142e-05 0.0045563719 0.0096778751 0.0167420175 0.0324950551
    ## 2  #009E73 2.825657e-04 0.0064990110 0.0158236790 0.0222167279 0.0421022888
    ## 3  #56B4E9 2.966940e-03 0.0068875389 0.0089714609 0.0110200622 0.0161062447
    ## 4  #E69F00 5.084770e-01 0.6859635490 0.7947160215 0.8851017237 0.9785250071
    ## 5  #009E73 3.146369e-01 0.5841515965 0.7367900537 0.8537722520 0.9947018932
    ## 6  #56B4E9 1.918621e-01 0.2655764340 0.3078553264 0.4284755581 0.6684797966
    ## 7  #E69F00 3.108223e-03 0.0471178299 0.1155693699 0.1583074315 0.2446312518
    ## 8  #009E73 3.673354e-03 0.0854408025 0.1749081661 0.2506887539 0.3048177451
    ## 9  #56B4E9 2.393331e-01 0.4728030517 0.5955778468 0.6418126589 0.7203306019
    ## 10 #E69F00 2.119243e-04 0.0006710935 0.0011302628 0.0081590845 0.0151879062
    ## 11 #009E73 8.406329e-03 0.0084063295 0.0084063295 0.0084063295 0.0084063295
    ## 12 #56B4E9 7.064142e-05 0.0214043515 0.0427380616 0.0640717717 0.0854054818
    ## 13 #E69F00 2.472450e-03 0.0041148630 0.0061458039 0.0089008194 0.0125035321
    ## 14 #009E73 3.532071e-04 0.0006181125 0.0017660356 0.0030022605 0.0041678440
    ## 15 #56B4E9 2.119243e-03 0.0034967505 0.0045916926 0.0074526702 0.0108787793
    ## 16 #E69F00 4.238485e-04 0.0007770557 0.0009889799 0.0014834699 0.0022605256
    ## 17 #009E73 7.064142e-05 0.0006357728 0.0013068663 0.0022075445 0.0033907884
    ## 18 #56B4E9 1.483470e-03 0.0042384854 0.0071347838 0.0126801356 0.0232410285
    ## 19 #E69F00 9.889799e-04 0.0021192427 0.0055100311 0.0150466233 0.0279033625
    ## 20 #009E73 2.825657e-04 0.0206096355 0.0461994914 0.1428016389 0.2912545917
    ## 21 #56B4E9 7.064142e-05 0.0001412828 0.0002119243 0.0005651314 0.0011302628
    ## 22 #E69F00 3.814637e-03 0.0076292738 0.0120090421 0.0207685787 0.0342610907
    ## 23 #009E73 2.119243e-04 0.0065343317 0.0107021758 0.0137397570 0.0228878214
    ## 24 #56B4E9 5.368748e-03 0.0128567392 0.0146227748 0.0199208816 0.0304464538
    ## 25 #009E73 7.064142e-05 0.0006004521 0.0019779599 0.0030375812 0.0043797683
    ## 26 #56B4E9 1.412828e-04 0.0005651314 0.0011302628 0.0020486013 0.0031082227
    ## 27 #E69F00 1.829613e-02 0.0371220684 0.0555241594 0.0983681831 0.1460864651
    ## 28 #009E73 5.651314e-04 0.0005651314 0.0005651314 0.0005651314 0.0005651314
    ## 29 #56B4E9 7.134784e-03 0.0242300085 0.0268437412 0.0391000283 0.0485306584
    ##        outliers   notchupper    notchlower x flipped_aes PANEL group
    ## 1               0.0140948897  5.260861e-03 1       FALSE     1     1
    ## 2               0.0213767286  1.027063e-02 2       FALSE     1     2
    ## 3  0.025501.... 0.0106573413  7.285580e-03 3       FALSE     1     3
    ## 4               0.8668990016  7.225330e-01 1       FALSE     2     1
    ## 5               0.8320466917  6.415334e-01 2       FALSE     2     2
    ## 6               0.3743107157  2.413999e-01 3       FALSE     2     3
    ## 7               0.1558730275  7.526571e-02 1       FALSE     3     1
    ## 8               0.2332900592  1.165263e-01 2       FALSE     3     2
    ## 9               0.6645260337  5.266297e-01 3       FALSE     3     3
    ## 10              0.0079609087 -5.700383e-03 1       FALSE     4     1
    ## 11              0.0084063295  8.406329e-03 2       FALSE     4     2
    ## 12              0.0904073286 -4.931205e-03 3       FALSE     4     3
    ## 13              0.0080362567  4.255351e-03 1       FALSE     5     1
    ## 14 0.007629.... 0.0027077741  8.242971e-04 2       FALSE     5     2
    ## 15 0.016883.... 0.0062055268  2.977858e-03 3       FALSE     5     3
    ## 16 0.003885.... 0.0012985400  6.794199e-04 1       FALSE     6     1
    ## 17 0.004944.... 0.0018922092  7.215235e-04 2       FALSE     6     2
    ## 18 0.039064.... 0.0105785909  3.690977e-03 3       FALSE     6     3
    ## 19              0.0104638846  5.561775e-04 1       FALSE     7     1
    ## 20              0.0893697723  3.029210e-03 2       FALSE     7     2
    ## 21              0.0004650398 -4.119124e-05 3       FALSE     7     3
    ## 22              0.0170441063  6.973978e-03 1       FALSE     8     1
    ## 23 0.026702.... 0.0132478434  8.156508e-03 2       FALSE     8     2
    ## 24              0.0175046217  1.174093e-02 3       FALSE     8     3
    ## 25 0.011443.... 0.0031389788  8.169410e-04 1       FALSE     9     2
    ## 26 0.004521.... 0.0017566917  5.038339e-04 2       FALSE     9     3
    ## 27              0.0777244587  3.332386e-02 1       FALSE    10     1
    ## 28              0.0005651314  5.651314e-04 2       FALSE    10     2
    ## 29              0.0329100289  2.077745e-02 3       FALSE    10     3
    ##      ymin_final   ymax_final  xmin  xmax xid newx new_width weight colour alpha
    ## 1  7.064142e-05 0.0324950551 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 2  2.825657e-04 0.0421022888 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 3  2.966940e-03 0.0615286804 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 4  5.084770e-01 0.9785250071 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 5  3.146369e-01 0.9947018932 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 6  1.918621e-01 0.6684797966 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 7  3.108223e-03 0.2446312518 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 8  3.673354e-03 0.3048177451 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 9  2.393331e-01 0.7203306019 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 10 2.119243e-04 0.0151879062 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 11 8.406329e-03 0.0084063295 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 12 7.064142e-05 0.0854054818 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 13 2.472450e-03 0.0125035321 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 14 3.532071e-04 0.0141989263 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 15 2.119243e-03 0.0168833004 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 16 4.238485e-04 0.0038852783 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 17 7.064142e-05 0.0049448997 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 18 1.483470e-03 0.0390647075 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 19 9.889799e-04 0.0279033625 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 20 2.825657e-04 0.2912545917 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 21 7.064142e-05 0.0011302628 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 22 3.814637e-03 0.0342610907 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 23 2.119243e-04 0.0267024583 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 24 5.368748e-03 0.0304464538 2.625 3.375   3    3      0.75      1 grey20    NA
    ## 25 7.064142e-05 0.0114439107 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 26 1.412828e-04 0.0046623340 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 27 1.829613e-02 0.1460864651 0.625 1.375   1    1      0.75      1 grey20    NA
    ## 28 5.651314e-04 0.0005651314 1.625 2.375   2    2      0.75      1 grey20    NA
    ## 29 7.134784e-03 0.0485306584 2.625 3.375   3    3      0.75      1 grey20    NA
    ##    shape linetype linewidth
    ## 1     19    solid       0.5
    ## 2     19    solid       0.5
    ## 3     19    solid       0.5
    ## 4     19    solid       0.5
    ## 5     19    solid       0.5
    ## 6     19    solid       0.5
    ## 7     19    solid       0.5
    ## 8     19    solid       0.5
    ## 9     19    solid       0.5
    ## 10    19    solid       0.5
    ## 11    19    solid       0.5
    ## 12    19    solid       0.5
    ## 13    19    solid       0.5
    ## 14    19    solid       0.5
    ## 15    19    solid       0.5
    ## 16    19    solid       0.5
    ## 17    19    solid       0.5
    ## 18    19    solid       0.5
    ## 19    19    solid       0.5
    ## 20    19    solid       0.5
    ## 21    19    solid       0.5
    ## 22    19    solid       0.5
    ## 23    19    solid       0.5
    ## 24    19    solid       0.5
    ## 25    19    solid       0.5
    ## 26    19    solid       0.5
    ## 27    19    solid       0.5
    ## 28    19    solid       0.5
    ## 29    19    solid       0.5

##### 7.1.5.2.6 Print list of Phyla per marker

``` r
#Create a list of all the phyla per marker
marker_all_combined_sample_list_all <- marker_all_combined_sample %>%              group_by(Phylum, marker) %>%
  dplyr::summarize(Mean = 
                     mean(Mean, na.rm=TRUE)) %>% #Calculate average
  arrange(marker)
```

    ## `summarise()` has grouped output by 'Phylum'. You can override using the
    ## `.groups` argument.

``` r
#Filter into seperate dataframes for each marker
marker_all18S_phyla <- marker_all_combined_sample_list_all %>% 
  filter(marker %in% c("all18S"))

marker_SSU_phyla <- marker_all_combined_sample_list_all %>% 
  filter(marker %in% c("SSU"))

marker_Leray_phyla <- marker_all_combined_sample_list_all %>% 
  filter(marker %in% c("Leray"))
```

#### 7.1.5.3 Calculate average relative abundance of each phylum per marker

``` r
#Calculate average community composition for each marker
all18S_SeqR_total_phylum_avg <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_SeqR_total_phylum_avg <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_SeqR_total_phylum_avg <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

#### 7.1.5.4 Plot as a boxplot (number of reads)

##### 7.1.5.4.1 Create and combine dataframes

``` r
#Calculate average community composition for each marker
all18S_SeqR_sample_phylum_num <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override
    ## using the `.groups` argument.

``` r
SSU_SeqR_sample_phylum_num <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override using the `.groups` argument.

``` r
Leray_SeqR_sample_phylum_num <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override using the `.groups` argument.

``` r
#Add a column identifiying the marker type to each dataframe
all18S_SeqR_sample_phylum_num$marker <- "all18S"
SSU_SeqR_sample_phylum_num$marker <- "SSU"
Leray_SeqR_sample_phylum_num$marker <- "Leray"

#Combine dataframes
marker_18S_combined_num <- merge(all18S_SeqR_sample_phylum_num,
                                    SSU_SeqR_sample_phylum_num,   
                                  by = c("Tank", "Sample_number",
                                         "Phylum", "Mean", "marker"), all=TRUE)

marker_all_combined_num <- merge(marker_18S_combined_num, 
                             Leray_SeqR_sample_phylum_num,   
                                  by = c("Tank", "Sample_number",
                                         "Phylum", "Mean", "marker"), all=TRUE)
```

##### 7.1.5.4.2 Plot combined markers

``` r
#Plot
combined_boxplot_num <- ggplot(data=marker_all_combined_num, aes(x=marker, y=Mean), alpha=0.1) + 
  geom_boxplot(aes(fill=marker)) +
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73", 
                                 "Leray" = "#56B4E9"), "Marker") +
  geom_point(position=position_dodge(width=0.75),aes(group=Phylum)) +
  facet_wrap(~Phylum, scale="free") +
  theme(legend.position="right",
        panel.border = element_rect(colour = "black", fill = NA, size = 0.5), 
        panel.background = element_blank(),
        axis.title.x = element_blank())

print(combined_boxplot_num)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phyla%20boxplot%20num-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_boxplot_num.svg", 
       plot=combined_boxplot_num, width=16, height=12, device=svg)
```

# 8 Multi-set Intersection Analysis

## 8.1 Species level

### 8.1.1 Edit Species names

Edit the species names in the phyloseq object; we’ll be using the
correct species names here to search for NIS later.

``` r
#Use tax_mutate to edit the species level names
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Double check the taxonomy tables
View(tax_table(all18S_rare))
View(tax_table(SSU_rare))
View(tax_table(Leray_rare))
```

### 8.1.2 Make dataframes, edit to remove non-species

``` r
#Need a list of all species in each primer set

#Calculate average community composition for each marker
all18S_species <- all18S_rare %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum, Class, Order, Family, Genus, 
           Species) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Kingdom', 'Phylum', 'Class', 'Order',
    ## 'Family', 'Genus'. You can override using the `.groups` argument.

``` r
SSU_species <- SSU_rare %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum, Class, Order, Family, Genus, 
           Species) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus'. You can override using the `.groups` argument.

``` r
Leray_species <- Leray_rare %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum, Class, Order, Family, Genus, 
           Species) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus'. You can override using the `.groups` argument.

``` r
#Filter to contain only species
taxa_all18S <- data.frame(all18S_species) %>%
  select(Species)

taxa_SSU <- data.frame(SSU_species) %>%
  select(Species)

taxa_Leray <- data.frame(Leray_species) %>%
  select(Species)



#Remove 'Unassigned Kingdom' and similar, since these can't be accurately compared across datasets
taxa_all18S <- taxa_all18S %>%
  filter(!Species %in% 
           c("uncultured eukaryote", "uncultured marine")) 

taxa_SSU <- taxa_SSU %>%
  filter(!Species %in% 
           c("d  Eukaryota Kingdom", "uncultured eukaryote", "uncultured marine",
             "uncultured metazoan"))

taxa_Leray <- taxa_Leray %>%
  filter(!Species %in% 
           c("Unassigned Kingdom"))



#Remove non species level assignments from the dataset
#Remove non-species from all18S
taxa_all18S_sp_only <- taxa_all18S %>%
  filter(!Species %in% 
           c("Actiniaria Genus", "Anthoathecata Genus", "Aphragmophora Genus",
             "Bivalvia Class", "Caenogastropoda Genus", "Calanoida Genus",
             "Capitella sp.", "Capitellida Genus", "Chaetoceros Genus", 
             "Clausia sp.", "Cyclopoida Genus", "Cylindrostoma cf.", 
             "Dinophyceae Class", "Doris sp.", "Echinoidea Genus", 
             "Enterogona Genus", "Eucarida Genus", "Eunicida Genus", 
             "Gymnolaemata Class", "Heterobranchia Genus", "Holothuroidea Genus",
             "Hydrozoa Class", "Labyrinthulomycetes Order", "Leptothecata Genus",
             "Loxosomatidae Genus", "Macrostomida Genus", "Maxillopoda Class", 
             "Monostilifera Genus", "Nemertean sp.", "Ochetostoma sp.",
             "Ophiuroidea Genus", "Ostreoida Genus", "Palaeonemertea Genus", 
             "Paleanotus sp.", "Peracarida Genus", "Phascolosomatiformes Genus", 
             "Phyllochaetopterus sp.", "Phyllodocida Genus", 
             "Poecilostomatoida Genus", "Polychaeta Class", "Polycladida Genus",
             "Sabellida Genus", "Sabelliphilidae sp.", "Sagitta sp.", 
             "Sessilia Genus", "Siphonophorae Genus", "Siphonostomatoida Genus",
             "Spionida Genus", "Teleostei Genus", "Thalassionema Genus", 
             "Veneroida Genus")) 

#Remove non-species from SSU
taxa_SSU_sp_only <- taxa_SSU %>%
  filter(!Species %in% 
           c("Acanthometra sp.", "Actiniaria Genus", "Alcyonacea Genus", 
             "Anthoathecata Genus", "Aspergillus Genus", 
             "Bacillariophyceae Family", "Caenogastropoda Genus", 
             "Calanoida Genus", "Catiniidae sp.", "Chaetoceros Genus",
             "Chaetoceros sp.", "Coscinodiscus sp.", "Cyclopoida Genus",
             "Diatomea Phylum", "Echiuroinea Genus", "Eucarida Genus", 
             "Facetotecta sp.", "Gymnodoris sp.", "Harpacticoida Genus",
             "Heterobranchia Genus", "Holothuroidea Genus", 
             "Lecanoromycetes Class", "Lissomyema sp.", "Maxillopoda Class", 
             "Mediophyceae Family", "Mediophyceae Genus", "Monostilifera Genus",
             "Nematozoa Phylum", "Nemertean sp.", "Neoloricata Genus", 
             "Ophiuroidea Genus", "Orbiniidae Genus", "Palaeonemertea Genus",
             "Paleanotus sp.", "Phoroniformea Genus", "Phyllodocida Genus",
             "Poecilostomatoida Genus", "Ptychoderidae Genus", 
             "Sabellida Genus", "Sagitta sp.", "Siphonophorae Genus", 
             "Spionida Genus", "Syndiniales Family", "Syndinium Genus", 
             "Teleostei Genus", "Thalassionema sp.", "Veneroida Genus", 
             "uncultured Skeletonema", "Haplosporidian parasite"))

#Remove non-species from Leray
taxa_Leray_sp_only <- taxa_Leray %>%
  filter(!Species %in% 
           c("Acartia Genus", "Annelida Phylum", "Aphragmophora Order", 
             "Arachnida Class", "Arthropoda Phylum", "Bivalvia Class", 
             "Bougainvillia Genus", "Calanoida Order", "Capitella Genus", 
             "Clausia Genus", "Corambe Genus", "Corycaeidae Family", 
             "Ctenostomatida Order", "Cyclopoida Order", "Decapoda Order",
             "Dinophyceae Class", "Echinodermata Phylum", 
             "Ectinosomatidae Family", "Edwardsia Genus", "Edwardsiidae Family",
             "Enteropneusta Class", "Eumida Genus", "Gastropoda Class", 
             "Hematodinium Genus", "Hemioniscus Genus", "Heptacarpus Genus",
             "Hexanauplia Class", "Hydrozoa Class", "Isopoda Order", 
             "Leotiomycetes Class", "Leptogorgia Genus", "Leptothecata Order",
             "Leuconidae Family", "Lichenoporidae Family", "Loxosomella Genus",
             "Malacostraca Class", "Membranipora Genus", "Metazoa Kingdom",
             "Microsetella Genus", "Mollusca Phylum", "Monostilifera Order",
             "Nemertea Phylum", "Nicolea Genus", "Nitzschia Genus", 
             "Ophiuroidea Class", "Ostrea Genus", "Ostreidae Family",
             "Paracalanus Genus", "Pentamera Genus", "Phoronida Phylum", 
             "Phoronis Genus", "Phoronopsis Genus", "Phyllodocidae Family",
             "Pinnotheridae Family", "Poecilostomatoida Order", 
             "Polychaeta Class", "Polycladida Order", "Polynoidae Family",
             "Pontellidae Family", "Pseudoceros Genus", "Pseudocerotidae Family",
             "Rhabditida Order", "Sabellariidae Family", "Solidobalanus Genus", 
             "Spiochaetopterus Genus", "Tubulanus Genus", "Carcinonemertes Genus"))
```

### 8.1.3 Using SuperExactTest

``` r
#Make each dataframe into a list
list_taxa_sp_all18S <- list(taxa_all18S_sp_only$Species)
list_taxa_sp_SSU <- list(taxa_SSU_sp_only$Species)
list_taxa_sp_Leray <- list(taxa_Leray_sp_only$Species)

#Change to characters
taxa_sp_all18S_chr <- as.character(list_taxa_sp_all18S[[1]])
taxa_sp_SSU_chr <- as.character(list_taxa_sp_SSU[[1]])
taxa_sp_Leray_chr <- as.character(list_taxa_sp_Leray[[1]])

#Create list
all_loci_species <- list(taxa_sp_all18S_chr, taxa_sp_SSU_chr, taxa_sp_Leray_chr) %>%
  setNames(c("all18S", "SSU", "Leray"))

#Run SuperExactTest
res=supertest(all_loci_species)

#Plot all interactions as a bar chart
plot(res, Layout="landscape", sort.by="size", color.on='black', color.off='white', margin=c(0.5,5,1,2))
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/species%20superexact%20test-1.png)<!-- -->

## 8.2 Phylum level

Don’t need to edit the Phylum-level names, as they were already edited
in the Community composition; make sure that that section is run before
this one.

### 8.2.1 Using SuperExactTest

``` r
#Calculate average community composition for each marker
all18S_phylum_super <- all18S_rare %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Kingdom'. You can override using the
    ## `.groups` argument.

``` r
SSU_phylum_super <- SSU_rare %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Kingdom'. You can override using the `.groups` argument.

``` r
Leray_phylum_super <- Leray_rare %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Kingdom'. You can override using the `.groups` argument.

``` r
#Filter to contain only phylum-level names
taxa_all18S_phylum <- data.frame(all18S_phylum_super) %>%
  select(Phylum)

taxa_SSU_phylum <- data.frame(SSU_phylum_super) %>%
  select(Phylum)

taxa_Leray_phylum <- data.frame(Leray_phylum_super) %>%
  select(Phylum)


#Remove 'Unassigned Kingdom' and similar, since these can't be accurately compared across datasets
taxa_Leray_phylum <- taxa_Leray_phylum %>%
  filter(!Phylum %in% 
           c("Un. Animalia Phylum"))

taxa_Leray_phylum <- taxa_Leray_phylum %>%
  filter(!Phylum %in% 
           c("Unassigned Kingdom"))

taxa_SSU_phylum <- taxa_SSU_phylum %>%
  filter(!Phylum %in% 
           c("Un. Eukaryota Phylum"))


#Make each dataframe into a list
list_phylum_all18S <- list(taxa_all18S_phylum$Phylum)
list_phylum_SSU <- list(taxa_SSU_phylum$Phylum)
list_phylum_Leray <- list(taxa_Leray_phylum$Phylum)

#Change to characters
phylum_all18S_chr <- as.character(list_phylum_all18S[[1]])
phylum_SSU_chr <- as.character(list_phylum_SSU[[1]])
phylum_Leray_chr <- as.character(list_phylum_Leray[[1]])

#Create list
all_loci_phylum <- list(phylum_all18S_chr, phylum_SSU_chr, phylum_Leray_chr) %>%
  setNames(c("all18S", "SSU", "Leray"))


#Run SuperExactTest
res=supertest(all_loci_phylum)

#Plot all interactions as a bar chart
plot(res, Layout="landscape", sort.by="size", color.on='black', color.off='white', margin=c(0.5,5,1,2))
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/intersection%20analysis%20phylum-1.png)<!-- -->

# 9 Rarefaction curves - species level

## 9.1 Grouped markers

``` r
library(iNEXT)

#Make new phyloseq so that changing the ID names in the Leray dataset doesn't mess everything up
Leray_rare2<- Leray_rare

#Need to use the IDs, so they need to be the same for all marker sets; update the Leray dataset ID names to match the all18S and SSU dataset ID names
#Order factors
sample_data(Leray_rare2)$ID <- factor(sample_data(Leray_rare2)$ID, 
               levels = c("VMT57-02-80", "VMT57-03-80", "VMT57-04-80", 
                          "VMT57-05-80", "VMT57-06-80", "VMT57-08-80", 
                          "VMT57-09-80", "VMT57-10-80", "VMT58-03-80", 
                          "VMT58-04-80", "VMT58-05-80", "VMT58-06-80", 
                          "VMT58-07-80", "VMT58-09-80", "VMT58-10-80"),
               labels = c("VMT-57-02", "VMT-57-03", "VMT-57-04", 
                          "VMT-57-05", "VMT-57-06", "VMT-57-08", 
                          "VMT-57-09", "VMT-57-10", "VMT-58-03", 
                          "VMT-58-04", "VMT-58-05", "VMT-58-06", 
                          "VMT-58-07", "VMT-58-09", "VMT-58-10"))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and remove unessessary columns
all18S_rare_occurrance <- all18S_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID, Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

SSU_rare_occurrance <- SSU_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID, Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

Leray_rare_occurrance <- Leray_rare2 %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID, Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average


#Remove samples not included in all marker datasets 
all18S_rare_occurrance <- all18S_rare_occurrance %>%
  filter(!ID %in% 
           c("VMT-57-01", "VNT-57-07", "VMT-58-01", "VMT-58-02", "VMT-58-08"))

SSU_rare_occurrance <- SSU_rare_occurrance %>%
  filter(!ID %in% 
           c("VMT-57-01", "VNT-57-07", "VMT-58-01", "VMT-58-02", "VMT-58-08", 
             "VMT-58-09"))

Leray_rare_occurrance <- Leray_rare_occurrance %>%
  filter(!ID %in% 
           c("VMT-58-09"))


#Remove any species with a Mean value of 0 
all18S_rare_occurrance_clean <- filter(all18S_rare_occurrance, 
                                              Mean > 0)

SSU_rare_occurrance_clean <- filter(SSU_rare_occurrance, 
                                              Mean > 0)

Leray_rare_occurrance_clean <- filter(Leray_rare_occurrance, 
                                              Mean > 0)

#Combine dataframes 
marker_combined_rare <- merge(all18S_rare_occurrance_clean, 
                              SSU_rare_occurrance_clean,
                                  by = c("ID", "Species", "Mean"), all=TRUE)

marker_combined_rare_final <- merge(marker_combined_rare, 
                              Leray_rare_occurrance_clean,
                                  by = c("ID", "Species", "Mean"), all=TRUE)

#Remove non-species level taxonomic assignments
marker_combined_rare_final_clean <- marker_combined_rare_final %>%
  filter(!Species %in% 
           c("Acanthometra sp.", "Acartia Genus", "Actiniaria Genus", 
             "Alcyonacea Genus", "Annelida Phylum", "Anthoathecata Genus",
             "Aphragmophora Genus", "Aphragmophora Order", "Arachnida Class",
             "Arthropoda Phylum", "Aspergillus Genus", "Bacillariophyceae Family",
             "Bivalvia Class", "Bougainvillia Genus", "Caenogastropoda Genus",
             "Calanoida Genus", "Calanoida Order", "Capitella Genus", 
             "Capitella sp.", "Capitellida Genus", "Catiniidae sp.", 
             "Chaetoceros Genus", "Chaetoceros sp.", "Clausia Genus", 
             "Clausia sp.", "Corambe Genus", "Corycaeidae Family", 
             "Coscinodiscus sp.", "Ctenostomatida Order", 
             "Cyclopoida Genus", "Cyclopoida Order", "Cylindrostoma cf.",
             "Decapoda Order", "Diatomea Phylum", "Dinophyceae Class",
             "Doris sp.", "Echinodermata Phylum", "Echinoidea Genus",
             "Echiuroinea Genus", "Ectinosomatidae Family", 
             "Edwardsia Genus", "Edwardsiidae Family", 
             "Enterogona Genus", "Enteropneusta Class", 
             "Eucarida Genus", "Eumida Genus", "Eunicida Genus", 
             "Facetotecta sp.", "Gastropoda Class", "Gymnodoris sp.", 
             "Gymnolaemata Class", "Harpacticoida Genus", "Hematodinium Genus",
             "Hemioniscus Genus", "Heptacarpus Genus", "Heterobranchia Genus",
             "Hexanauplia Class", "Holothuroidea Genus", "Hydrozoa Class", 
             "Isopoda Order", "Labyrinthulomycetes Order", 
             "Lecanoromycetes Class", "Leotiomycetes Class", "Leptogorgia Genus",
             "Leptothecata Genus", "Leptothecata Order", "Leuconidae Family",
             "Lichenoporidae Family", "Lissomyema sp.", 
             "Loxosomatidae Genus", "Loxosomella Genus", "Macrostomida Genus",
             "Malacostraca Class", "Maxillopoda Class", 
             "Mediophyceae Family", "Mediophyceae Genus", "Membranipora Genus",
             "Metazoa Kingdom", "Microsetella Genus", "Mollusca Phylum",
             "Monostilifera Genus", "Monostilifera Order", "Nematozoa Phylum",
             "Nemertea Phylum", "Nemertean sp.", "Neoloricata Genus", 
             "Nicolea Genus", "Nitzschia Genus", "Ochetostoma sp.", 
             "Ophiuroidea Class", "Ophiuroidea Genus", "Orbiniidae Genus", 
             "Ostrea Genus", "Ostreidae Family", "Ostreoida Genus", 
             "Palaeonemertea Genus", "Paleanotus sp.", "Paracalanus Genus",
             "Pentamera Genus", "Peracarida Genus", 
             "Phascolosomatiformes Genus", "Phoronida Phylum", 
             "Phoroniformea Genus", "Phoronis Genus", "Phoronopsis Genus",
             "Phyllochaetopterus sp.", "Phyllodocida Genus", 
             "Phyllodocidae Family", "Pinnotheridae Family", 
             "Poecilostomatoida Genus", "Poecilostomatoida Order", 
             "Polychaeta Class", "Polycladida Genus", "Polycladida Order", 
             "Polynoidae Family", "Pontellidae Family", "Pseudoceros Genus",
             "Pseudocerotidae Family", "Ptychoderidae Genus", "Rhabditida Order",
             "Sabellariidae Family", "Sabellida Genus", "Sabelliphilidae sp.",
             "Sagitta sp.", "Sessilia Genus", "Siphonophorae Genus", 
             "Siphonostomatoida Genus", "Solidobalanus Genus", 
             "Spiochaetopterus Genus", "Spionida Genus", "Syndiniales Family",
             "Syndinium Genus", "Teleostei Genus", "Thalassionema Genus",
             "Thalassionema sp.", "Tubulanus Genus", "Unassigned Kingdom",
             "Veneroida Genus", "d  Eukaryota Kingdom", "uncultured eukaryote",
             "uncultured marine", "uncultured metazoan", "uncultured Skeletonema",
             "Carcinonemertes Genus", "Haplosporidian parasite"))


#Calculate the frequency of species occurance across samples
marker_combined_rare_final_clean_species <- marker_combined_rare_final_clean %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(Samples=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")


#The first entry of each column should be the total number of sampling units
Samples <- c(15)
marker_number <- data.frame(Samples)

#Add to the dataframe; number of amplicons MUST be the first row
all_markers_rare_species_occ2 <- rbind(marker_number, 
                                       marker_combined_rare_final_clean_species[])


#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_primers_combined <- list(all_markers_rare_species_occ2$Samples)%>%
  setNames(c("Combined markers"))


#Create iNEXT object
markers.out.inc <- iNEXT(list_iNEXT_primers_combined, q=0, 
                         datatype="incidence_freq", endpoint = 50)

#Choose color palette (these are colorblind-friendly)
marker_cols <- c("Combined markers" = "#999999")

#Sample‐size‐based R/E curves
marker_rarecurve <- ggiNEXT(markers.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = marker_cols) +
  scale_fill_manual(values = marker_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.

    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(marker_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/marker%20combined%20curve-1.png)<!-- -->

Now create a second plot showing the sample coverage (type=2):

``` r
#Sample‐size‐based R/E curves
marker_cov_rarecurve <- ggiNEXT(markers.out.inc, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = marker_cols) +
  scale_fill_manual(values = marker_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(marker_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/marker%20combined%20sample%20cov%20species-1.png)<!-- -->

Combine these plots:

``` r
#Remove legend from the first plot
all_rarecurve2 <- ggiNEXT(markers.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = marker_cols) +
  scale_fill_manual(values = marker_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.position="none") +
  labs(y = "Species richness")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(all_rarecurve2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/curve%20combine%20grouped-1.png)<!-- -->

``` r
#Combine with the sample coverage plot using patchwork
rarecurve_combo <- all_rarecurve2 + marker_cov_rarecurve

#Save as an png file
ggsave(filename="R output/Combined_rarecurve_Species_grouped.png", 
       plot=rarecurve_combo, width=10, height=4, device=png)
```

### 9.1.1 Print sample coverage values

``` r
species_cov_rarecurve_values <- as.data.frame(marker_cov_rarecurve$data)
species_cov_rarecurve_values
```

    ##     datatype plottype       Assemblage        Method Order.q  x         y
    ## 1  incidence        2 Combined markers   Rarefaction       0  1 0.5453693
    ## 2  incidence        2 Combined markers   Rarefaction       0  2 0.6865248
    ## 3  incidence        2 Combined markers   Rarefaction       0  3 0.7548816
    ## 4  incidence        2 Combined markers   Rarefaction       0  4 0.7971661
    ## 5  incidence        2 Combined markers   Rarefaction       0  5 0.8255118
    ## 6  incidence        2 Combined markers   Rarefaction       0  6 0.8456211
    ## 7  incidence        2 Combined markers   Rarefaction       0  7 0.8606263
    ## 8  incidence        2 Combined markers   Rarefaction       0  8 0.8723237
    ## 9  incidence        2 Combined markers   Rarefaction       0  9 0.8817691
    ## 10 incidence        2 Combined markers   Rarefaction       0 10 0.8895960
    ## 11 incidence        2 Combined markers   Rarefaction       0 11 0.8961957
    ## 12 incidence        2 Combined markers   Rarefaction       0 12 0.9018200
    ## 13 incidence        2 Combined markers   Rarefaction       0 13 0.9066367
    ## 14 incidence        2 Combined markers   Rarefaction       0 14 0.9107612
    ## 15 incidence        2 Combined markers   Rarefaction       0 15 0.9147034
    ## 16 incidence        2 Combined markers Extrapolation       0 16 0.9184716
    ## 17 incidence        2 Combined markers Extrapolation       0 17 0.9220732
    ## 18 incidence        2 Combined markers Extrapolation       0 19 0.9288062
    ## 19 incidence        2 Combined markers Extrapolation       0 21 0.9349575
    ## 20 incidence        2 Combined markers Extrapolation       0 23 0.9405773
    ## 21 incidence        2 Combined markers Extrapolation       0 24 0.9432024
    ## 22 incidence        2 Combined markers Extrapolation       0 26 0.9481098
    ## 23 incidence        2 Combined markers Extrapolation       0 28 0.9525932
    ## 24 incidence        2 Combined markers Extrapolation       0 30 0.9566893
    ## 25 incidence        2 Combined markers Extrapolation       0 32 0.9604314
    ## 26 incidence        2 Combined markers Extrapolation       0 33 0.9621794
    ## 27 incidence        2 Combined markers Extrapolation       0 35 0.9654472
    ## 28 incidence        2 Combined markers Extrapolation       0 37 0.9684326
    ## 29 incidence        2 Combined markers Extrapolation       0 39 0.9711601
    ## 30 incidence        2 Combined markers Extrapolation       0 41 0.9736519
    ## 31 incidence        2 Combined markers Extrapolation       0 42 0.9748159
    ## 32 incidence        2 Combined markers Extrapolation       0 44 0.9769918
    ## 33 incidence        2 Combined markers Extrapolation       0 46 0.9789798
    ## 34 incidence        2 Combined markers Extrapolation       0 48 0.9807960
    ## 35 incidence        2 Combined markers Extrapolation       0 50 0.9824552
    ##        y.lwr     y.upr            shape              col           lty
    ## 1  0.5217058 0.5690328 Combined markers Combined markers   Rarefaction
    ## 2  0.6680321 0.7050174 Combined markers Combined markers   Rarefaction
    ## 3  0.7380430 0.7717202 Combined markers Combined markers   Rarefaction
    ## 4  0.7807190 0.8136131 Combined markers Combined markers   Rarefaction
    ## 5  0.8091382 0.8418853 Combined markers Combined markers   Rarefaction
    ## 6  0.8292937 0.8619485 Combined markers Combined markers   Rarefaction
    ## 7  0.8443330 0.8769195 Combined markers Combined markers   Rarefaction
    ## 8  0.8560035 0.8886438 Combined markers Combined markers   Rarefaction
    ## 9  0.8653223 0.8982160 Combined markers Combined markers   Rarefaction
    ## 10 0.8729066 0.9062854 Combined markers Combined markers   Rarefaction
    ## 11 0.8791468 0.9132445 Combined markers Combined markers   Rarefaction
    ## 12 0.8842998 0.9193402 Combined markers Combined markers   Rarefaction
    ## 13 0.8885376 0.9247357 Combined markers Combined markers   Rarefaction
    ## 14 0.8919760 0.9295463 Combined markers Combined markers   Rarefaction
    ## 15 0.8952810 0.9341258 Combined markers Combined markers   Rarefaction
    ## 16 0.8984842 0.9384589 Combined markers Combined markers Extrapolation
    ## 17 0.9016048 0.9425416 Combined markers Combined markers Extrapolation
    ## 18 0.9076389 0.9499736 Combined markers Combined markers Extrapolation
    ## 19 0.9134254 0.9564896 Combined markers Combined markers Extrapolation
    ## 20 0.9189727 0.9621819 Combined markers Combined markers Extrapolation
    ## 21 0.9216557 0.9647491 Combined markers Combined markers Extrapolation
    ## 22 0.9268365 0.9693831 Combined markers Combined markers Extrapolation
    ## 23 0.9317663 0.9734201 Combined markers Combined markers Extrapolation
    ## 24 0.9364417 0.9769368 Combined markers Combined markers Extrapolation
    ## 25 0.9408623 0.9800005 Combined markers Combined markers Extrapolation
    ## 26 0.9429776 0.9813812 Combined markers Combined markers Extrapolation
    ## 27 0.9470209 0.9838735 Combined markers Combined markers Extrapolation
    ## 28 0.9508192 0.9860460 Combined markers Combined markers Extrapolation
    ## 29 0.9543799 0.9879403 Combined markers Combined markers Extrapolation
    ## 30 0.9577116 0.9895921 Combined markers Combined markers Extrapolation
    ## 31 0.9592946 0.9903371 Combined markers Combined markers Extrapolation
    ## 32 0.9623011 0.9916825 Combined markers Combined markers Extrapolation
    ## 33 0.9651036 0.9928559 Combined markers Combined markers Extrapolation
    ## 34 0.9677128 0.9938791 Combined markers Combined markers Extrapolation
    ## 35 0.9701393 0.9947712 Combined markers Combined markers Extrapolation

### 9.1.2 Point estimation function

``` r
#estimate number of samples needed to achieve  50% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.50, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC   qD   qD.LCL   qD.UCL
    ## 1 Combined markers 1 Rarefaction       0 0.5453693 50.8 48.75985 52.84015
    ## 2 Combined markers 1 Rarefaction       1 0.5453693 50.8 48.75985 52.84015
    ## 3 Combined markers 1 Rarefaction       2 0.5453693 50.8 48.75985 52.84015

``` r
#estimate number of samples needed to achieve 90% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.90, conf = 0.95)
```

    ##         Assemblage        t      Method Order.q        SC       qD    qD.LCL
    ## 1 Combined markers 11.65543 Rarefaction       0 0.8999999 157.9192 139.70055
    ## 2 Combined markers 11.65543 Rarefaction       1 0.8999999 109.6199 101.81202
    ## 3 Combined markers 11.65543 Rarefaction       2 0.8999999  86.9212  82.10811
    ##      qD.UCL
    ## 1 176.13793
    ## 2 117.42769
    ## 3  91.73429

``` r
#estimate number of samples needed to achieve 95% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.95, conf = 0.95)
```

    ##         Assemblage        t        Method Order.q   SC        qD    qD.LCL
    ## 1 Combined markers 26.82127 Extrapolation       0 0.95 214.58848 179.22927
    ## 2 Combined markers 26.82127 Extrapolation       1 0.95 122.77774 114.47925
    ## 3 Combined markers 26.82127 Extrapolation       2 0.95  90.34007  85.35183
    ##      qD.UCL
    ## 1 249.94770
    ## 2 131.07623
    ## 3  95.32831

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.99, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##         Assemblage        t        Method Order.q   SC        qD    qD.LCL
    ## 1 Combined markers 62.44231 Extrapolation       0 0.99 260.58558 210.68679
    ## 2 Combined markers 62.44231 Extrapolation       1 0.99 131.63375 122.26953
    ## 3 Combined markers 62.44231 Extrapolation       2 0.99  91.92072  86.60582
    ##      qD.UCL
    ## 1 310.48436
    ## 2 140.99797
    ## 3  97.23562

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 1.0, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##         Assemblage   t        Method Order.q SC        qD    qD.LCL    qD.UCL
    ## 1 Combined markers Inf Extrapolation       0  1 272.08485 231.56539 312.60431
    ## 2 Combined markers Inf Extrapolation       1  1 133.21158 126.15596 140.26720
    ## 3 Combined markers Inf Extrapolation       2  1  93.14789  88.82524  97.47053

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 1, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC   qD   qD.LCL   qD.UCL
    ## 1 Combined markers 1 Rarefaction       0 0.5453693 50.8 48.49953 53.10047
    ## 2 Combined markers 1 Rarefaction       1 0.5453693 50.8 48.49953 53.10047
    ## 3 Combined markers 1 Rarefaction       2 0.5453693 50.8 48.49953 53.10047

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 2, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1 Combined markers 2 Rarefaction       0 0.6865248 73.89524 70.20261 77.58787
    ## 2 Combined markers 2 Rarefaction       1 0.6865248 69.61794 66.13994 73.09594
    ## 3 Combined markers 2 Rarefaction       2 0.6865248 65.74480 62.49532 68.99428

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 3, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1 Combined markers 3 Rarefaction       0 0.7548816 89.81978 85.22723 94.41233
    ## 2 Combined markers 3 Rarefaction       1 0.7548816 80.37887 76.27613 84.48161
    ## 3 Combined markers 3 Rarefaction       2 0.7548816 72.89290 69.22099 76.56481

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 4, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC        qD   qD.LCL    qD.UCL
    ## 1 Combined markers 4 Rarefaction       0 0.7971661 102.27179 97.32168 107.22190
    ## 2 Combined markers 4 Rarefaction       1 0.7971661  87.59073 83.32530  91.85617
    ## 3 Combined markers 4 Rarefaction       2 0.7971661  77.08334 73.28659  80.88008

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 5, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC        qD    qD.LCL
    ## 1 Combined markers 5 Rarefaction       0 0.8255118 112.57576 107.42249
    ## 2 Combined markers 5 Rarefaction       1 0.8255118  92.84595  88.58544
    ## 3 Combined markers 5 Rarefaction       2 0.8255118  79.83712  76.13747
    ##      qD.UCL
    ## 1 117.72902
    ## 2  97.10646
    ## 3  83.53678

## 9.2 Individual markers

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and remove unessessary columns
all18S_rare_sample_occurrance_species <- all18S_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

SSU_rare_sample_occurrance_species <- SSU_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

Leray_rare_sample_occurrance_species <- Leray_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average


#Remove any species with a Mean value of 0 
all18S_rare_sample_occurrance_clean_species <- 
  filter(all18S_rare_sample_occurrance_species, 
                                              Mean > 0)

SSU_rare_sample_occurrance_clean_species <- 
  filter(SSU_rare_sample_occurrance_species, 
                                              Mean > 0)

Leray_rare_sample_occurrance_clean_species <- 
  filter(Leray_rare_sample_occurrance_species, 
                                              Mean > 0)


#Remove 'Unassigned Kingdom' and similar, since these can't be accurately compared across datasets
species_all18S_filt <- all18S_rare_sample_occurrance_clean_species %>%
  filter(!Species %in% 
           c("uncultured eukaryote", "uncultured marine")) 

species_SSU_filt <- SSU_rare_sample_occurrance_clean_species %>%
  filter(!Species %in% 
           c("d  Eukaryota Kingdom", "uncultured eukaryote", "uncultured marine",
             "uncultured metazoan"))

species_Leray_filt <- Leray_rare_sample_occurrance_clean_species %>%
  filter(!Species %in% 
           c("Unassigned Kingdom"))



#Remove non species level assignments from the dataset
#Remove non-species from all18S
species_all18S_filt <- species_all18S_filt %>%
  filter(!Species %in% 
           c("Actiniaria Genus", "Anthoathecata Genus", "Aphragmophora Genus",
             "Bivalvia Class", "Caenogastropoda Genus", "Calanoida Genus",
             "Capitella sp.", "Capitellida Genus", "Chaetoceros Genus", 
             "Clausia sp.", "Cyclopoida Genus", "Cylindrostoma cf.", 
             "Dinophyceae Class", "Doris sp.", "Echinoidea Genus", 
             "Enterogona Genus", "Eucarida Genus", "Eunicida Genus", 
             "Gymnolaemata Class", "Heterobranchia Genus", "Holothuroidea Genus",
             "Hydrozoa Class", "Labyrinthulomycetes Order", "Leptothecata Genus",
             "Loxosomatidae Genus", "Macrostomida Genus", "Maxillopoda Class", 
             "Monostilifera Genus", "Nemertean sp.", "Ochetostoma sp.",
             "Ophiuroidea Genus", "Ostreoida Genus", "Palaeonemertea Genus", 
             "Paleanotus sp.", "Peracarida Genus", "Phascolosomatiformes Genus", 
             "Phyllochaetopterus sp.", "Phyllodocida Genus", 
             "Poecilostomatoida Genus", "Polychaeta Class", "Polycladida Genus",
             "Sabellida Genus", "Sabelliphilidae sp.", "Sagitta sp.", 
             "Sessilia Genus", "Siphonophorae Genus", "Siphonostomatoida Genus",
             "Spionida Genus", "Teleostei Genus", "Thalassionema Genus", 
             "Veneroida Genus")) 

#Remove non-species from SSU
species_SSU_filt <- species_SSU_filt %>%
  filter(!Species %in% 
           c("Acanthometra sp.", "Actiniaria Genus", "Alcyonacea Genus", 
             "Anthoathecata Genus", "Aspergillus Genus", 
             "Bacillariophyceae Family", "Caenogastropoda Genus", 
             "Calanoida Genus", "Catiniidae sp.", "Chaetoceros Genus",
             "Chaetoceros sp.", "Coscinodiscus sp.", "Cyclopoida Genus",
             "Diatomea Phylum", "Echiuroinea Genus", "Eucarida Genus", 
             "Facetotecta sp.", "Gymnodoris sp.", "Harpacticoida Genus",
             "Heterobranchia Genus", "Holothuroidea Genus", 
             "Lecanoromycetes Class", "Lissomyema sp.", "Maxillopoda Class", 
             "Mediophyceae Family", "Mediophyceae Genus", "Monostilifera Genus",
             "Nematozoa Phylum", "Nemertean sp.", "Neoloricata Genus", 
             "Ophiuroidea Genus", "Orbiniidae Genus", "Palaeonemertea Genus",
             "Paleanotus sp.", "Phoroniformea Genus", "Phyllodocida Genus",
             "Poecilostomatoida Genus", "Ptychoderidae Genus", 
             "Sabellida Genus", "Sagitta sp.", "Siphonophorae Genus", 
             "Spionida Genus", "Syndiniales Family", "Syndinium Genus", 
             "Teleostei Genus", "Thalassionema sp.", "Veneroida Genus",
             "uncultured Skeletonema", "Haplosporidian parasite"))

#Remove non-species from Leray
species_Leray_filt <- species_Leray_filt %>%
  filter(!Species %in% 
           c("Acartia Genus", "Annelida Phylum", "Aphragmophora Order", 
             "Arachnida Class", "Arthropoda Phylum", "Bivalvia Class", 
             "Bougainvillia Genus", "Calanoida Order", "Capitella Genus", 
             "Clausia Genus", "Corambe Genus", "Corycaeidae Family", 
             "Ctenostomatida Order", "Cyclopoida Order", "Decapoda Order",
             "Dinophyceae Class", "Echinodermata Phylum", 
             "Ectinosomatidae Family", "Edwardsia Genus", "Edwardsiidae Family",
             "Enteropneusta Class", "Eumida Genus", "Gastropoda Class", 
             "Hematodinium Genus", "Hemioniscus Genus", "Heptacarpus Genus",
             "Hexanauplia Class", "Hydrozoa Class", "Isopoda Order", 
             "Leotiomycetes Class", "Leptogorgia Genus", "Leptothecata Order",
             "Leuconidae Family", "Lichenoporidae Family", "Loxosomella Genus",
             "Malacostraca Class", "Membranipora Genus", "Metazoa Kingdom",
             "Microsetella Genus", "Mollusca Phylum", "Monostilifera Order",
             "Nemertea Phylum", "Nicolea Genus", "Nitzschia Genus", 
             "Ophiuroidea Class", "Ostrea Genus", "Ostreidae Family",
             "Paracalanus Genus", "Pentamera Genus", "Phoronida Phylum", 
             "Phoronis Genus", "Phoronopsis Genus", "Phyllodocidae Family",
             "Pinnotheridae Family", "Poecilostomatoida Order", 
             "Polychaeta Class", "Polycladida Order", "Polynoidae Family",
             "Pontellidae Family", "Pseudoceros Genus", "Pseudocerotidae Family",
             "Rhabditida Order", "Sabellariidae Family", "Solidobalanus Genus", 
             "Spiochaetopterus Genus", "Tubulanus Genus", "Carcinonemertes Genus"))

#Calculate the frequency of species occurance across samples
all18S_rare_occ_species <- species_all18S_filt %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(all18S=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")

SSU_rare_occ_species <- species_SSU_filt %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(SSU=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")

Leray_rare_occ_species <- species_Leray_filt %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(Leray=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")



#The first entry of each column should be the total number of sampling units
#Step 1: Calculate the abundance of each species, averaging between duplicate samples
iNEXT_s1 <- all18S_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

iNEXT_s2 <- SSU_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

iNEXT_s4 <- Leray_rare %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

#Step 2; find number of samples and change the output dataframe's column to the same name as the columns in the above dataframes
all18S_sites <- as.data.frame(n_distinct(iNEXT_s1$ID, na.rm=TRUE))
colnames(all18S_sites)[1] <- "all18S" 

SSU_sites <- as.data.frame(n_distinct(iNEXT_s2$ID, na.rm=TRUE))
colnames(SSU_sites)[1] <- "SSU" 

Leray_sites <- as.data.frame(n_distinct(iNEXT_s4$ID, na.rm=TRUE))
colnames(Leray_sites)[1] <- "Leray"

#Step 3: Add to the dataframes; number of sites MUST be the first row
all18S_iNEXT_species <- rbind(all18S_sites, all18S_rare_occ_species[])
SSU_iNEXT_species <- rbind(SSU_sites, SSU_rare_occ_species[])
Leray_iNEXT_species <- rbind(Leray_sites, Leray_rare_occ_species[])



#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_all18S_species <- list(all18S_iNEXT_species$all18S)
list_iNEXT_SSU_species <- list(SSU_iNEXT_species$SSU)
list_iNEXT_Leray_species <- list(Leray_iNEXT_species$Leray)

#Step 2: Make list for iNEXT
iNEXT_all_species <- list(list_iNEXT_all18S_species[[1]],
                          list_iNEXT_SSU_species[[1]],
                          list_iNEXT_Leray_species[[1]]) %>%
  setNames(c("all18S", "SSU", "Leray"))



#Create iNEXT object
primers.out.inc.species <- iNEXT(iNEXT_all_species, q=0, datatype="incidence_freq", endpoint = 50)

#Choose color palette (these are colorblind-friendly)
molecular_cols <- c("all18S" = "#E69F00", "SSU" = "#009E73", "Leray"= "#56B4E9")

#Sample‐size‐based R/E curves
species_rarecurve <- ggiNEXT(primers.out.inc.species, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7)) +
  labs(y = "Species richness")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(species_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/marker%20curve%20species%20level-1.png)<!-- -->

Now create a second plot showing the sample coverage (type=2):

``` r
#Sample‐size‐based R/E curves
sample_cov_rarecurve_species <- ggiNEXT(primers.out.inc.species, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(sample_cov_rarecurve_species)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/sample%20coverage%20curve%20individual-1.png)<!-- -->

Combine these plots:

``` r
#Remove legend from the first plot
all_rarecurve_species2 <- ggiNEXT(primers.out.inc.species, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.position="none") +
  labs(y = "Species richness")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(all_rarecurve_species2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/curve%20combine%20individual-1.png)<!-- -->

``` r
#Combine with the sample coverage plot using patchwork
rarecurve_species_combined <- all_rarecurve_species2 + sample_cov_rarecurve

#Save as an png file
ggsave(filename="R output/Combined_rarecurve_species.png", 
       plot=rarecurve_species_combined, width=10, height=4, device=png)
```

### 9.2.1 Point estimation function

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(iNEXT_all_species, datatype = "incidence_freq", base = "coverage", level = 1.0, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage   t        Method Order.q SC        qD    qD.LCL    qD.UCL
    ## 1     all18S Inf Extrapolation       0  1  83.75000  35.37640 132.12360
    ## 2     all18S Inf Extrapolation       1  1  28.83353  24.95152  32.71555
    ## 3     all18S Inf Extrapolation       2  1  18.60649  16.82762  20.38536
    ## 4        SSU Inf Extrapolation       0  1  80.05278  55.68299 104.42257
    ## 5        SSU Inf Extrapolation       1  1  42.47890  38.31345  46.64435
    ## 6        SSU Inf Extrapolation       2  1  31.51507  29.05700  33.97315
    ## 7      Leray Inf Extrapolation       0  1 209.15000 150.37851 267.92149
    ## 8      Leray Inf Extrapolation       1  1  85.72053  74.99140  96.44966
    ## 9      Leray Inf Extrapolation       2  1  53.52462  48.76486  58.28438

# 10 NMDS plots

Pay attention to the printout of the stress here - less than 0.05 means
that the two dimensional plot is an excellent representation of the data
(i.e., the NMDS ordination is a ‘good fit’ for the data), \<0.1 and 0.2
are also okay, but \> or = to 0.3 means that the NMDS ordination does
not fit the data well.

## 10.1 Combined markers

### 10.1.1 Phylum level

The Phylum names are edited in the community composition; that section
should be run before this one.

#### 10.1.1.1 Calculate average of each phylum

``` r
#Calculate average community composition for each marker
all18S_phylum_avg <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                     #Agglomerate at class level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override
    ## using the `.groups` argument.

``` r
SSU_phylum_avg <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                     #Agglomerate at class level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override using the `.groups` argument.

``` r
Leray_phylum_avg <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                     #Agglomerate at class level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Tank', 'Sample_number'. You can override using the `.groups` argument.

``` r
#Remove unidentified taxa 
SSU_phylum_avg <- SSU_phylum_avg %>%
  filter(!Phylum %in% 
           c("Un. Eukaryota Phylum")) 
 
Leray_phylum_avg <- Leray_phylum_avg %>%
  filter(!Phylum %in% 
           c("Un. Animalia Phylum", "Unassigned Kingdom")) 

#Add a column identifiying the marker type to each dataframe
all18S_phylum_avg$marker <- "all18S"
SSU_phylum_avg$marker <- "SSU"
Leray_phylum_avg$marker <- "Leray"

#Combine dataframes
marker_18S_combined_phylum <- merge(all18S_phylum_avg,
                                    SSU_phylum_avg,   
                                  by = c("Tank", "Sample_number", "Phylum", "Mean", "marker"), all=TRUE)

marker_all_combined_phylum <- merge(marker_18S_combined_phylum, 
                              Leray_phylum_avg,   
                                  by = c("Tank", "Sample_number", "Phylum", "Mean", "marker"), all=TRUE)


#Use dplyr's pivot_wider command to get the dataframe in the correct format, and change NA's to 0's; metaMDS won't run with NA's in the dataframe
marker_all_combined_phylum_wide <- marker_all_combined_phylum %>%
  pivot_wider(names_from = Phylum, values_from = Mean) %>%
  mutate_all(~replace(., is.na(.), 0))
```

    ## Warning: There were 2 warnings in `mutate()`.
    ## The first warning was:
    ## ℹ In argument: `Tank = (structure(function (..., .x = ..1, .y = ..2, . = ..1)
    ##   ...`.
    ## Caused by warning in `[<-.factor`:
    ## ! invalid factor level, NA generated
    ## ℹ Run `dplyr::last_dplyr_warnings()` to see the 1 remaining warning.

#### 10.1.1.2 Plot using the vegan metaMDS command

Based on the following tutorials:
<a href="https://jkzorz.github.io/2019/06/06/NMDS.html"
class="uri">https://jkzorz.github.io/2019/06/06/NMDS.htmlhttps://jkzorz.github.io/2019/06/06/NMDS.html</a>

<https://rpubs.com/CPEL/NMDS>

``` r
#make community matrix - extract columns with abundance information
com = marker_all_combined_phylum_wide[,4:ncol(marker_all_combined_phylum_wide)]

#turn abundance data frame into a matrix
m_com = as.matrix(com)

#run the metaMDS command from the vegan package to generate an NMDS plot
nmds = metaMDS(m_com, distance = "bray")
```

    ## Square root transformation
    ## Wisconsin double standardization
    ## Run 0 stress 0.1628234 
    ## Run 1 stress 0.159468 
    ## ... New best solution
    ## ... Procrustes: rmse 0.05919858  max resid 0.4043064 
    ## Run 2 stress 0.1633329 
    ## Run 3 stress 0.1628234 
    ## Run 4 stress 0.1665453 
    ## Run 5 stress 0.1628235 
    ## Run 6 stress 0.1594659 
    ## ... New best solution
    ## ... Procrustes: rmse 0.001468997  max resid 0.007703862 
    ## ... Similar to previous best
    ## Run 7 stress 0.1597039 
    ## ... Procrustes: rmse 0.009416439  max resid 0.0549192 
    ## Run 8 stress 0.1890109 
    ## Run 9 stress 0.1628234 
    ## Run 10 stress 0.1717458 
    ## Run 11 stress 0.1628235 
    ## Run 12 stress 0.1665453 
    ## Run 13 stress 0.1726249 
    ## Run 14 stress 0.1717458 
    ## Run 15 stress 0.1597042 
    ## ... Procrustes: rmse 0.00926965  max resid 0.0549663 
    ## Run 16 stress 0.1594661 
    ## ... Procrustes: rmse 0.0001719985  max resid 0.0008308536 
    ## ... Similar to previous best
    ## Run 17 stress 0.1665453 
    ## Run 18 stress 0.1628234 
    ## Run 19 stress 0.1665672 
    ## Run 20 stress 0.1890109 
    ## *** Best solution repeated 2 times

``` r
nmds
```

    ## 
    ## Call:
    ## metaMDS(comm = m_com, distance = "bray") 
    ## 
    ## global Multidimensional Scaling using monoMDS
    ## 
    ## Data:     wisconsin(sqrt(m_com)) 
    ## Distance: bray 
    ## 
    ## Dimensions: 2 
    ## Stress:     0.1594659 
    ## Stress type 1, weak ties
    ## Best solution was repeated 2 times in 20 tries
    ## The best solution was from try 6 (random start)
    ## Scaling: centring, PC rotation, halfchange scaling 
    ## Species: expanded scores based on 'wisconsin(sqrt(m_com))'

``` r
#Plot in base R
plot(nmds)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phylum%20level%20metaMDS-1.png)<!-- -->

``` r
#Extract the coordinates for NMDS2 and NMDS2 axes (x and y coordinates) and put them in a dataframe
#data.scores = as.data.frame(scores(nmds))

#If the above code give an error, try this:
#extract NMDS scores (x and y coordinates) for sites from newer versions of vegan package
data.scores = as.data.frame(scores(nmds)$sites)

#add marker column to data frame 
data.scores$marker = marker_all_combined_phylum_wide$marker
data.scores$Tank = marker_all_combined_phylum_wide$Tank
data.scores$Sample_number = marker_all_combined_phylum_wide$Sample_number

 
head(data.scores)
```

    ##        NMDS1       NMDS2 marker    Tank Sample_number
    ## 1 -1.0154977  0.54868182 all18S Tank 57             1
    ## 2 -1.1023570  0.01886645    SSU Tank 57             1
    ## 3 -0.7219770 -0.12426183    SSU Tank 57             2
    ## 4 -0.8036439  0.27858220 all18S Tank 57             2
    ## 5  0.5977216  0.17322785  Leray Tank 57             2
    ## 6  0.2747055  0.10256877  Leray Tank 57             3

``` r
#Now plot the NMDS in ggplot2
xx = ggplot(data.scores, aes(x = NMDS1, y = NMDS2)) + 
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  scale_shape_manual(values = c("all18S" = 21, "SSU" = 21, 
                                "F230" = 21, "Leray" = 21), name = "Marker") +
  geom_point(mapping = aes(fill = factor(marker), shape = marker, size = 5)) +
  guides(size=FALSE) +
  guides(shape = guide_legend(override.aes = list(size = 3))) +
  theme(axis.text.y = element_text(colour = "black", size = 12, face = "bold"),
        axis.text.x = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(size = 12, face ="bold", colour ="black"), 
        axis.title.y = element_text(face = "bold", size = 14), 
        axis.title.x = element_text(face = "bold", size = 14, colour = "black"), 
        legend.title = element_text(size = 14, colour = "black", face = "bold"), 
        panel.background = element_blank(), 
        panel.border = element_rect(colour = "black", fill = NA, size = 1.2),
        legend.key=element_blank(),
        legend.position = c(.10, .15)) + 
  labs(x = "NMDS1", colour = "marker", y = "NMDS2") +
  stat_ellipse(aes(group=marker))
```

    ## Warning: A numeric `legend.position` argument in `theme()` was deprecated in ggplot2
    ## 3.5.0.
    ## ℹ Please use the `legend.position.inside` argument of `theme()` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
ggsave(filename="R output/phylum_NMDS_all_markers.svg", 
       plot=xx, width=7, height=6, device=svg)
```

#### 10.1.1.3 Run PERMANOVA

``` r
#Run PERMANOVa using adonis2
adonis_result_phylum_all <- adonis2(m_com ~ marker, 
                                    data = marker_all_combined_phylum_wide, 
                                    method = "bray")
adonis_result_phylum_all
```

    ## Permutation test for adonis under reduced model
    ## Terms added sequentially (first to last)
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = m_com ~ marker, data = marker_all_combined_phylum_wide, method = "bray")
    ##          Df SumOfSqs      R2      F Pr(>F)    
    ## marker    2   2.3144 0.62783 43.017  0.001 ***
    ## Residual 51   1.3720 0.37217                  
    ## Total    53   3.6864 1.00000                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

### 10.1.2 Species level

Don’t need to edit species-level names here, that’s already been done in
the multi-set intersection analysis section, so we’ll jump straight to
the calculations and do some minimal editing afterwards.

#### 10.1.2.1 Calculate average of each species, edit to remove non-species

``` r
#Calculate average community composition for each marker
all18S_species_NMDS <- all18S_rare %>%
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Kingdom, Phylum, Class, Order, Family, Genus, 
           Species) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Kingdom',
    ## 'Phylum', 'Class', 'Order', 'Family', 'Genus'. You can override using the
    ## `.groups` argument.

``` r
SSU_species_NMDS <- SSU_rare %>%
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Kingdom, Phylum, Class, Order, Family, Genus, 
           Species) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Kingdom',
    ## 'Phylum', 'Class', 'Order', 'Family', 'Genus'. You can override using the
    ## `.groups` argument.

``` r
Leray_species_NMDS <- Leray_rare %>%
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Kingdom, Phylum, Class, Order, Family, Genus, 
           Species) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## `summarise()` has grouped output by 'Tank', 'Sample_number', 'Kingdom',
    ## 'Phylum', 'Class', 'Order', 'Family', 'Genus'. You can override using the
    ## `.groups` argument.

``` r
#Add a column identifiying the marker type to each dataframe
all18S_species_NMDS$marker <- "all18S"
SSU_species_NMDS$marker <- "SSU"
Leray_species_NMDS$marker <- "Leray"

#Remove non species level assignments from the dataset
#Remove non-species from all18S
all18S_species_NMDS <- all18S_species_NMDS %>%
  filter(!Species %in% 
           c("Actiniaria Genus", "Anthoathecata Genus", "Aphragmophora Genus",
             "Bivalvia Class", "Caenogastropoda Genus", "Calanoida Genus",
             "Capitella sp.", "Capitellida Genus", "Chaetoceros Genus", 
             "Clausia sp.", "Cyclopoida Genus", "Cylindrostoma cf.", 
             "Dinophyceae Class", "Doris sp.", "Echinoidea Genus", 
             "Enterogona Genus", "Eucarida Genus", "Eunicida Genus", 
             "Gymnolaemata Class", "Heterobranchia Genus", "Holothuroidea Genus",
             "Hydrozoa Class", "Labyrinthulomycetes Order", "Leptothecata Genus",
             "Loxosomatidae Genus", "Macrostomida Genus", "Maxillopoda Class", 
             "Monostilifera Genus", "Nemertean sp.", "Ochetostoma sp.",
             "Ophiuroidea Genus", "Ostreoida Genus", "Palaeonemertea Genus", 
             "Paleanotus sp.", "Peracarida Genus", "Phascolosomatiformes Genus", 
             "Phyllochaetopterus sp.", "Phyllodocida Genus", 
             "Poecilostomatoida Genus", "Polychaeta Class", "Polycladida Genus",
             "Sabellida Genus", "Sabelliphilidae sp.", "Sagitta sp.", 
             "Sessilia Genus", "Siphonophorae Genus", "Siphonostomatoida Genus",
             "Spionida Genus", "Teleostei Genus", "Thalassionema Genus", 
             "Veneroida Genus", "uncultured eukaryote", "uncultured marine")) 

#Remove non-species from SSU
SSU_species_NMDS <- SSU_species_NMDS %>%
  filter(!Species %in% 
           c("Acanthometra sp.", "Actiniaria Genus", "Alcyonacea Genus", 
             "Anthoathecata Genus", "Aspergillus Genus", 
             "Bacillariophyceae Family", "Caenogastropoda Genus", 
             "Calanoida Genus", "Catiniidae sp.", "Chaetoceros Genus",
             "Chaetoceros sp.", "Coscinodiscus sp.", "Cyclopoida Genus",
             "Diatomea Phylum", "Echiuroinea Genus", "Eucarida Genus", 
             "Facetotecta sp.", "Gymnodoris sp.", "Harpacticoida Genus",
             "Heterobranchia Genus", "Holothuroidea Genus", 
             "Lecanoromycetes Class", "Lissomyema sp.", "Maxillopoda Class", 
             "Mediophyceae Family", "Mediophyceae Genus", "Monostilifera Genus",
             "Nematozoa Phylum", "Nemertean sp.", "Neoloricata Genus", 
             "Ophiuroidea Genus", "Orbiniidae Genus", "Palaeonemertea Genus",
             "Paleanotus sp.", "Phoroniformea Genus", "Phyllodocida Genus",
             "Poecilostomatoida Genus", "Ptychoderidae Genus", 
             "Sabellida Genus", "Sagitta sp.", "Siphonophorae Genus", 
             "Spionida Genus", "Syndiniales Family", "Syndinium Genus", 
             "Teleostei Genus", "Thalassionema sp.", "Veneroida Genus", 
             "d  Eukaryota Kingdom", "uncultured eukaryote", "uncultured marine",
             "uncultured metazoan", "uncultured Skeletonema", 
             "Haplosporidian parasite"))

#Remove non-species from Leray
Leray_species_NMDS <- Leray_species_NMDS %>%
  filter(!Species %in% 
           c("Acartia Genus", "Annelida Phylum", "Aphragmophora Order", 
             "Arachnida Class", "Arthropoda Phylum", "Bivalvia Class", 
             "Bougainvillia Genus", "Calanoida Order", "Capitella Genus", 
             "Clausia Genus", "Corambe Genus", "Corycaeidae Family", 
             "Ctenostomatida Order", "Cyclopoida Order", "Decapoda Order",
             "Dinophyceae Class", "Echinodermata Phylum", 
             "Ectinosomatidae Family", "Edwardsia Genus", "Edwardsiidae Family",
             "Enteropneusta Class", "Eumida Genus", "Gastropoda Class", 
             "Hematodinium Genus", "Hemioniscus Genus", "Heptacarpus Genus",
             "Hexanauplia Class", "Hydrozoa Class", "Isopoda Order", 
             "Leotiomycetes Class", "Leptogorgia Genus", "Leptothecata Order",
             "Leuconidae Family", "Lichenoporidae Family", "Loxosomella Genus",
             "Malacostraca Class", "Membranipora Genus", "Metazoa Kingdom",
             "Microsetella Genus", "Mollusca Phylum", "Monostilifera Order",
             "Nemertea Phylum", "Nicolea Genus", "Nitzschia Genus", 
             "Ophiuroidea Class", "Ostrea Genus", "Ostreidae Family",
             "Paracalanus Genus", "Pentamera Genus", "Phoronida Phylum", 
             "Phoronis Genus", "Phoronopsis Genus", "Phyllodocidae Family",
             "Pinnotheridae Family", "Poecilostomatoida Order", 
             "Polychaeta Class", "Polycladida Order", "Polynoidae Family",
             "Pontellidae Family", "Pseudoceros Genus", "Pseudocerotidae Family",
             "Rhabditida Order", "Sabellariidae Family", "Solidobalanus Genus", 
             "Spiochaetopterus Genus", "Tubulanus Genus", "Unassigned Kingdom",
             "Carcinonemertes Genus"))



#Combine dataframes
marker_18S_combined_species <- merge(all18S_species_NMDS,
                                    SSU_species_NMDS,   
                                  by = c("Tank", "Sample_number", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "Mean", "marker"), all=TRUE)

marker_all_combined_species <- merge(marker_18S_combined_species, 
                               Leray_species_NMDS,   
                                  by = c("Tank", "Sample_number", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "Mean", "marker"), all=TRUE)

#Remove Kingdom, Phylum, Class, Order, Family, Genus
marker_all_combined_species2 <- marker_all_combined_species %>%
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus))

#Use dplyr's pivot_wider command to get the dataframe in the correct format, and change NA's to 0's; metaMDS won't run with NA's in the dataframe
marker_all_combined_species_wide <- marker_all_combined_species2 %>%
  pivot_wider(names_from = Species, values_from = Mean, values_fn = max) %>%
  mutate_all(~replace(., is.na(.), 0))
```

    ## Warning: There were 2 warnings in `mutate()`.
    ## The first warning was:
    ## ℹ In argument: `Tank = (structure(function (..., .x = ..1, .y = ..2, . = ..1)
    ##   ...`.
    ## Caused by warning in `[<-.factor`:
    ## ! invalid factor level, NA generated
    ## ℹ Run `dplyr::last_dplyr_warnings()` to see the 1 remaining warning.

#### 10.1.2.2 Plot using the vegan metaMDS command

Based on the following tutorials:
<a href="https://jkzorz.github.io/2019/06/06/NMDS.html"
class="uri">https://jkzorz.github.io/2019/06/06/NMDS.htmlhttps://jkzorz.github.io/2019/06/06/NMDS.html</a>

<https://rpubs.com/CPEL/NMDS>

``` r
#make community matrix - extract columns with abundance information
com = marker_all_combined_species_wide[,4:ncol(marker_all_combined_species_wide)]

#turn abundance data frame into a matrix
m_com = as.matrix(com)

#run the metaMDS command from the vegan package to generate an NMDS plot
nmds = metaMDS(m_com, distance = "bray")
```

    ## Square root transformation
    ## Wisconsin double standardization
    ## Run 0 stress 0.1045672 
    ## Run 1 stress 0.1047186 
    ## ... Procrustes: rmse 0.01148982  max resid 0.05164722 
    ## Run 2 stress 0.1047749 
    ## ... Procrustes: rmse 0.006784624  max resid 0.04300988 
    ## Run 3 stress 0.1047074 
    ## ... Procrustes: rmse 0.01076579  max resid 0.05110568 
    ## Run 4 stress 0.1047073 
    ## ... Procrustes: rmse 0.01076292  max resid 0.05108037 
    ## Run 5 stress 0.1045951 
    ## ... Procrustes: rmse 0.0115802  max resid 0.04770336 
    ## Run 6 stress 0.110443 
    ## Run 7 stress 0.1045653 
    ## ... New best solution
    ## ... Procrustes: rmse 0.0006030534  max resid 0.003361006 
    ## ... Similar to previous best
    ## Run 8 stress 0.1046304 
    ## ... Procrustes: rmse 0.0112493  max resid 0.04980246 
    ## Run 9 stress 0.1115044 
    ## Run 10 stress 0.1115044 
    ## Run 11 stress 0.1045859 
    ## ... Procrustes: rmse 0.003061491  max resid 0.01796847 
    ## Run 12 stress 0.1103762 
    ## Run 13 stress 0.1045439 
    ## ... New best solution
    ## ... Procrustes: rmse 0.008764554  max resid 0.04736599 
    ## Run 14 stress 0.1115358 
    ## Run 15 stress 0.1043748 
    ## ... New best solution
    ## ... Procrustes: rmse 0.01681323  max resid 0.0744912 
    ## Run 16 stress 0.1044582 
    ## ... Procrustes: rmse 0.003460932  max resid 0.018072 
    ## Run 17 stress 0.1043748 
    ## ... New best solution
    ## ... Procrustes: rmse 1.546166e-05  max resid 9.388868e-05 
    ## ... Similar to previous best
    ## Run 18 stress 0.1044864 
    ## ... Procrustes: rmse 0.01749339  max resid 0.07402399 
    ## Run 19 stress 0.1049124 
    ## Run 20 stress 0.1102175 
    ## *** Best solution repeated 1 times

``` r
nmds
```

    ## 
    ## Call:
    ## metaMDS(comm = m_com, distance = "bray") 
    ## 
    ## global Multidimensional Scaling using monoMDS
    ## 
    ## Data:     wisconsin(sqrt(m_com)) 
    ## Distance: bray 
    ## 
    ## Dimensions: 2 
    ## Stress:     0.1043748 
    ## Stress type 1, weak ties
    ## Best solution was repeated 1 time in 20 tries
    ## The best solution was from try 17 (random start)
    ## Scaling: centring, PC rotation, halfchange scaling 
    ## Species: expanded scores based on 'wisconsin(sqrt(m_com))'

``` r
#Plot in base R
plot(nmds)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/species%20level%20metaMDS-1.png)<!-- -->

``` r
#Extract the coordinates for NMDS2 and NMDS2 axes (x and y coordinates) and put them in a dataframe
#data.scores = as.data.frame(scores(nmds))

#If the above code give an error, try this:
#extract NMDS scores (x and y coordinates) for sites from newer versions of vegan package
data.scores = as.data.frame(scores(nmds)$sites)

#add marker column to data frame 
data.scores$marker = marker_all_combined_species_wide$marker
data.scores$Tank = marker_all_combined_species_wide$Tank
data.scores$Sample_number = marker_all_combined_species_wide$Sample_number

 
head(data.scores)
```

    ##         NMDS1      NMDS2 marker    Tank Sample_number
    ## 1 -0.17127204  0.7116215    SSU Tank 57             1
    ## 2 -0.03777869 -1.1994989 all18S Tank 57             1
    ## 3 -0.10171275 -1.1763064 all18S Tank 57             2
    ## 4 -0.87106357  0.9435210    SSU Tank 57             2
    ## 5  1.25505847  0.3962811  Leray Tank 57             2
    ## 6 -0.69373588  0.5847100    SSU Tank 57             3

``` r
#Now plot the NMDS in ggplot2
xx = ggplot(data.scores, aes(x = NMDS1, y = NMDS2)) + 
  scale_fill_manual(values = c("all18S" = "#E69F00", 
                                 "SSU" = "#009E73",  
                                 "Leray" = "#56B4E9"), "Marker") +
  scale_shape_manual(values = c("all18S" = 21, "SSU" = 21, 
                                "F230" = 21, "Leray" = 21), name = "Marker") +
  geom_point(mapping = aes(fill = factor(marker), shape = marker, size = 5)) +
  guides(size=FALSE) +
  guides(shape = guide_legend(override.aes = list(size = 3))) +
  theme(axis.text.y = element_text(colour = "black", size = 12, face = "bold"),
        axis.text.x = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(size = 12, face ="bold", colour ="black"), 
        axis.title.y = element_text(face = "bold", size = 14), 
        axis.title.x = element_text(face = "bold", size = 14, colour = "black"), 
        legend.title = element_text(size = 14, colour = "black", face = "bold"), 
        panel.background = element_blank(), 
        panel.border = element_rect(colour = "black", fill = NA, size = 1.2),
        legend.key=element_blank(),
        legend.position = c(.10, .15)) + 
  labs(x = "NMDS1", colour = "marker", y = "NMDS2") +
  stat_ellipse(aes(group=marker))

ggsave(filename="R output/species_NMDS_all_markers.svg", 
       plot=xx, width=7, height=6, device=svg)
```

#### 10.1.2.3 Run PERMANOVA

``` r
#Run PERMANOVa using adonis2
adonis_result_species_all <- adonis2(m_com ~ marker, 
                                    data = marker_all_combined_species_wide, 
                                    method = "bray")
adonis_result_species_all
```

    ## Permutation test for adonis under reduced model
    ## Terms added sequentially (first to last)
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = m_com ~ marker, data = marker_all_combined_species_wide, method = "bray")
    ##          Df SumOfSqs      R2      F Pr(>F)    
    ## marker    2   10.779 0.58735 36.295  0.001 ***
    ## Residual 51    7.573 0.41265                  
    ## Total    53   18.352 1.00000                  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# 11 NIS

## 11.1 Import the list of NIS

``` r
#Import list of NIS
NIS_data <- read.csv("Input files/nemesis_species_list.csv") 

#Create list
NIS_list <- list(NIS_data$Name)

#Change list to characters
NIS_chr <- as.character(NIS_list[[1]])
```

## 11.2 Filter for NIS

``` r
#Filter phyloseq objects based on NIS list
all18S_rare_NIS <- subset_taxa(all18S_rare, Species %in% NIS_chr)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_rare_NIS <- subset_taxa(SSU_rare, Species %in% NIS_chr)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_rare_NIS <- subset_taxa(Leray_rare, Species %in% NIS_chr)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View tax_table of phyloseq objects
View(tax_table(all18S_rare_NIS))
View(tax_table(SSU_rare_NIS))
View(tax_table(Leray_rare_NIS))
```

## 11.3 Find number of reads per NIS

``` r
View(otu_table(all18S_rare_NIS))
View(otu_table(SSU_rare_NIS))
View(otu_table(Leray_rare_NIS))
```

<u>**Perform manual search as well, since names of NIS in the imported
list may not match well with the names of NIS in the phyloseq object,
and only exact matches get pulled from the phyloseq object.**</u>

## 11.4 Rarefaction and extrapolation curves

``` r
library(iNEXT)

#calculate average abundance of each species in each sample and remove unessessary columns
all18S_NIS_sample_occurrance <- all18S_rare_NIS %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

SSU_NIS_sample_occurrance <- SSU_rare_NIS %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average

Leray_NIS_sample_occurrance <- Leray_rare_NIS %>%
  psmelt() %>% #Melt to long format
  select(!c(Kingdom, Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep") #Calculate average


#Remove any species with a Mean value of 0 
all18S_NIS_sample_occurrance_clean <- filter(all18S_NIS_sample_occurrance, 
                                              Mean > 0)

SSU_NIS_sample_occurrance_clean <- filter(SSU_NIS_sample_occurrance, 
                                              Mean > 0)

Leray_NIS_sample_occurrance_clean <- filter(Leray_NIS_sample_occurrance, 
                                              Mean > 0)


#Calculate the frequency of species occurance across samples
all18S_NIS_species_occ <- all18S_NIS_sample_occurrance_clean %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(all18S=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")

SSU_NIS_species_occ <- SSU_NIS_sample_occurrance_clean %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(SSU=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")

Leray_NIS_species_occ <- Leray_NIS_sample_occurrance_clean %>%
  group_by(Species) %>%
  #Count samples by species
  dplyr::summarize(Leray=n_distinct(ID, na.rm=TRUE), 
                   .groups = "keep") %>%
  column_to_rownames("Species")



#The first entry of each column should be the total number of sampling units
#Step 1: Calculate the abundance of each species, averaging between duplicate samples
iNEXT_NIS1 <- all18S_rare_NIS %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Kingdom, Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

iNEXT_NIS2 <- SSU_rare_NIS %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Kingdom, Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

iNEXT_NIS4 <- Leray_rare_NIS %>%
  psmelt() %>% #Melt to long format
  select(!c(Phylum, Class, Order, Family, Genus)) %>%
  group_by(ID,
           Kingdom, Species) %>%
  dplyr::summarize(Mean = mean(Abundance, na.rm=TRUE), 
                   .groups = "keep")

#Step 2; find number of sites per year and change the output dataframe's column to the same name as the columns in the GLphyseqReads_iNEXT_2021_OCS dataframes
all18S_NIS_sites <- as.data.frame(n_distinct(iNEXT_NIS1$ID, na.rm=TRUE))
colnames(all18S_NIS_sites)[1] <- "all18S" 

SSU_NIS_sites <- as.data.frame(n_distinct(iNEXT_NIS2$ID, na.rm=TRUE))
colnames(SSU_NIS_sites)[1] <- "SSU" 

Leray_NIS_sites <- as.data.frame(n_distinct(iNEXT_NIS4$ID, na.rm=TRUE))
colnames(Leray_NIS_sites)[1] <- "Leray"

#Step 3: Add to the dataframes; number of sites MUST be the first row
all18S_NIS_iNEXT_final <- rbind(all18S_NIS_sites, all18S_NIS_species_occ[])
SSU_NIS_iNEXT_final <- rbind(SSU_NIS_sites, SSU_NIS_species_occ[])
Leray_NIS_iNEXT_final <- rbind(Leray_NIS_sites, Leray_NIS_species_occ[])



#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_NIS_iNEXT_all18S <- list(all18S_NIS_iNEXT_final$all18S)
list_NIS_iNEXT_SSU <- list(SSU_NIS_iNEXT_final$SSU)
list_NIS_iNEXT_Leray <- list(Leray_NIS_iNEXT_final$Leray)

#Step 2: Make list for iNEXT
iNEXT_all_NIS <- list(list_NIS_iNEXT_SSU[[1]], list_NIS_iNEXT_Leray[[1]]) %>%
  setNames(c("SSU", "Leray"))

#Note: all18S had too few observations for the rarefaction curve to successfully be calculated with that data included, so I had to remove the all18S NIS data from these R&E curves

#Create iNEXT object
NIS.out.inc <- iNEXT(iNEXT_all_NIS, q=0, datatype="incidence_freq")

#Choose color palette (these are colorblind-friendly)
molecular_cols <- c("SSU" = "#009E73", "Leray"= "#56B4E9")

#Sample‐size‐based R/E curves
NIS_rarecurve <- ggiNEXT(NIS.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(NIS_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/NIS%20rare%20curve-1.png)<!-- -->

Now create a second plot showing the sample coverage (type=2):

``` r
#Sample‐size‐based R/E curves
NIS_cov_rarecurve <- ggiNEXT(NIS.out.inc, type=2, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(NIS_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/NIS%20sample%20coverage%20curve%20NIS-1.png)<!-- -->

Combine these plots:

``` r
#Remove legend from the first plot
NIS_rarecurve2 <- ggiNEXT(NIS.out.inc, type=1, color.var="Assemblage") + 
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  theme_minimal()+
  theme(panel.border = element_rect(fill=NA, colour = "black"), 
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(), 
        axis.text.x  = element_text(vjust = 0.5, hjust=1, 
                                    size=8, colour="black"), 
        axis.text.y = element_text(size=8, colour="black"), 
        plot.title = element_text(hjust = 0.5), 
        axis.ticks.x = element_line(colour="#000000", linewidth = 0.1), 
        axis.ticks.y = element_line(colour="#000000", linewidth = 0.1),
        legend.position="none")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(NIS_rarecurve2)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/NIS%20curve%20combine%20NIS-1.png)<!-- -->

``` r
#Combine with the sample coverage plot using patchwork
NIS_rarecurve_combo <- NIS_rarecurve2 + NIS_cov_rarecurve

#Save as an png file
ggsave(filename="R output/NIS_combined_rarecurve.png", 
       plot=NIS_rarecurve_combo, width=10, height=4, device=png)
```

### 11.4.1 Point estimation function

``` r
#estimate number of samples needed to achieve  50% coverage
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.50, conf = 0.95)

#estimate number of samples needed to achieve 90% coverage
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.90, conf = 0.95)

#estimate number of samples needed to achieve 95% coverage
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.95, conf = 0.95)

#estimate number of samples needed to achieve 99% coverage
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.99, conf = 0.95)

#estimate number of samples needed to achieve 100% coverage
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 1.0, conf = 0.95)



#estimate coverage associated with sample size
##estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 1, conf = 0.95)

#estimate coverage associated with sample size
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 2, conf = 0.95)

#estimate coverage associated with sample size
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 3, conf = 0.95)

#estimate coverage associated with sample size
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 4, conf = 0.95)

#estimate coverage associated with sample size
#estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 5, conf = 0.95)
```

# 12 Make species-level table for each dataset

Using the rarefied, species-agglomerated phyloseq objects here.

``` r
#all18S
OTU1 = as.data.frame(tax_table(all18S_rare))
all18S_species_df<- rownames_to_column(OTU1, "OTU")
OTU2 = as.data.frame(otu_table(all18S_rare))
all18S_species_num_df<- rownames_to_column(OTU2, "OTU")

all18S_species_final_df <- merge(all18S_species_df, all18S_species_num_df, by = "OTU")

#Save
write.csv(all18S_species_final_df,"R output/all18S_species.csv", row.names = FALSE)

#SSU
OTU1 = as.data.frame(tax_table(SSU_rare))
SSU_species_df<- rownames_to_column(OTU1, "OTU")
OTU2 = as.data.frame(otu_table(SSU_rare))
SSU_species_num_df<- rownames_to_column(OTU2, "OTU")

SSU_species_final_df <- merge(SSU_species_df, SSU_species_num_df, by = "OTU")

#Save
write.csv(SSU_species_final_df,"R output/SSU_species.csv", row.names = FALSE)


#Leray
OTU1 = as.data.frame(tax_table(Leray_rare))
Leray_species_df<- rownames_to_column(OTU1, "OTU")
OTU2 = as.data.frame(otu_table(Leray_rare))
Leray_species_num_df<- rownames_to_column(OTU2, "OTU")

Leray_species_final_df <- merge(Leray_species_df, Leray_species_num_df, by = "OTU")

#Save
write.csv(Leray_species_final_df,"R output/Leray_species.csv", row.names = FALSE)
```

## 12.1 ASV tables with edited taxonomy

Using rarefied ASV phyloseq objects, and then editing taxonomy before
exporting.

``` r
#Leray replacements
#Replace Eukaryota_kingdom_phylum with Myzozoa when Class = Dinophyceae 
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Eukaryota_kingdom_phylum' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Replace Eukaryota_kingdom_phylum with Ochrophyta when Class = Raphidophyceae 
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Eukaryota_kingdom_phylum' &
                Class == 'Raphidophyceae', 
                          "Ochrophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Metazoa Kingdom' &
                Class == 'Metazoa Kingdom', 
                          "Un. Animalia Phylum", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Replace phylum level name with Heterokontophyta when class = Coscinodiscophytina, Coscinodiscophyceae, or Mediophyceae
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Coscinodiscophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#If genus = Chaetoceros and Phylum = Diatomea, make Phylum Heterokontophyta
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#If class = Mediophyceae (no genus or species level assignment given) then Phylum should be Ochrophyta
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#If phylum level = Diatomea with no lower level taxonomic assignment, 


#SSU replacements
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'd__Eukaryota Kingdom' &
                Class == 'd__Eukaryota Kingdom', 
                          "Un. Eukaryota Phylum", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Animalia' &
                Species == 'Anthopleura_elegantissima', 
                          "Cnidaria", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Nematozoa Phylum', 
                          "Nematoda", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Lophophorata' &
                Class == 'Phoroniformea', 
                          "Phoronida", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Protalveolata' &
                Class == 'Syndiniales', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#all18S replacements
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Chromadorea', 
                          "Nematoda", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Tunicata' &
                Class == 'Ascidiacea', 
                          "Chordata", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Species == 'Ditylum_brightwellii', 
                          "Heterokontophyta", as.character(Phylum)))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Double check the taxonomy tables
View(tax_table(all18S_rare_ASV))
View(tax_table(SSU_rare_ASV))
View(tax_table(Leray_rare_ASV))



#all18S
OTU1 = as.data.frame(tax_table(all18S_rare_ASV))
all18S_species_df<- rownames_to_column(OTU1, "OTU")
OTU2 = as.data.frame(otu_table(all18S_rare_ASV))
all18S_species_num_df<- rownames_to_column(OTU2, "OTU")

all18S_species_final_df <- merge(all18S_species_df, all18S_species_num_df, by = "OTU")

#Save
write.csv(all18S_species_final_df,"R output/all18S_ASV.csv", row.names = FALSE)

#SSU
OTU1 = as.data.frame(tax_table(SSU_rare_ASV))
SSU_species_df<- rownames_to_column(OTU1, "OTU")
OTU2 = as.data.frame(otu_table(SSU_rare_ASV))
SSU_species_num_df<- rownames_to_column(OTU2, "OTU")

SSU_species_final_df <- merge(SSU_species_df, SSU_species_num_df, by = "OTU")

#Save
write.csv(SSU_species_final_df,"R output/SSU_ASV.csv", row.names = FALSE)


#Leray
OTU1 = as.data.frame(tax_table(Leray_rare_ASV))
Leray_species_df<- rownames_to_column(OTU1, "OTU")
OTU2 = as.data.frame(otu_table(Leray_rare_ASV))
Leray_species_num_df<- rownames_to_column(OTU2, "OTU")

Leray_species_final_df <- merge(Leray_species_df, Leray_species_num_df, by = "OTU")

#Save
write.csv(Leray_species_final_df,"R output/Leray_ASV.csv", row.names = FALSE)
```

# 13 Filter ASVs to determine how many were given species-level assignments

``` r
#Use tax_mutate to edit the species level names
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Calculate average community composition for each marker
all18S_species <- all18S_rare_ASV %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum, Class, Order, Family, Genus, 
           Species, OTU) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## `summarise()` has grouped output by 'Kingdom', 'Phylum', 'Class', 'Order',
    ## 'Family', 'Genus', 'Species'. You can override using the `.groups` argument.

``` r
SSU_species <- SSU_rare_ASV %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum, Class, Order, Family, Genus, 
           Species, OTU) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'. You can override using the `.groups` argument.

``` r
Leray_species <- Leray_rare_ASV %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Kingdom, Phylum, Class, Order, Family, Genus, 
           Species, OTU) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Species)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'
    ## `summarise()` has grouped output by 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'. You can override using the `.groups` argument.

``` r
#Remove 'Unassigned Kingdom' and similar, since these can't be accurately compared across datasets
species_all18S_filt <- all18S_species %>%
  filter(!Species %in% 
           c("uncultured eukaryote", "uncultured marine")) 

species_SSU_filt <- SSU_species %>%
  filter(!Species %in% 
           c("d  Eukaryota Kingdom", "uncultured eukaryote", "uncultured marine",
             "uncultured metazoan"))

species_Leray_filt <- Leray_species %>%
  filter(!Species %in% 
           c("Unassigned Kingdom"))



#Remove non species level assignments from the dataset
#Remove non-species from all18S
species_all18S_filt <- species_all18S_filt %>%
  filter(!Species %in% 
           c("Actiniaria Genus", "Anthoathecata Genus", "Aphragmophora Genus",
             "Bivalvia Class", "Caenogastropoda Genus", "Calanoida Genus",
             "Capitella sp.", "Capitellida Genus", "Chaetoceros Genus", 
             "Clausia sp.", "Cyclopoida Genus", "Cylindrostoma cf.", 
             "Dinophyceae Class", "Doris sp.", "Echinoidea Genus", 
             "Enterogona Genus", "Eucarida Genus", "Eunicida Genus", 
             "Gymnolaemata Class", "Heterobranchia Genus", "Holothuroidea Genus",
             "Hydrozoa Class", "Labyrinthulomycetes Order", "Leptothecata Genus",
             "Loxosomatidae Genus", "Macrostomida Genus", "Maxillopoda Class", 
             "Monostilifera Genus", "Nemertean sp.", "Ochetostoma sp.",
             "Ophiuroidea Genus", "Ostreoida Genus", "Palaeonemertea Genus", 
             "Paleanotus sp.", "Peracarida Genus", "Phascolosomatiformes Genus", 
             "Phyllochaetopterus sp.", "Phyllodocida Genus", 
             "Poecilostomatoida Genus", "Polychaeta Class", "Polycladida Genus",
             "Sabellida Genus", "Sabelliphilidae sp.", "Sagitta sp.", 
             "Sessilia Genus", "Siphonophorae Genus", "Siphonostomatoida Genus",
             "Spionida Genus", "Teleostei Genus", "Thalassionema Genus", 
             "Veneroida Genus")) 

#Remove non-species from SSU
species_SSU_filt <- species_SSU_filt %>%
  filter(!Species %in% 
           c("Acanthometra sp.", "Actiniaria Genus", "Alcyonacea Genus", 
             "Anthoathecata Genus", "Aspergillus Genus", 
             "Bacillariophyceae Family", "Caenogastropoda Genus", 
             "Calanoida Genus", "Catiniidae sp.", "Chaetoceros Genus",
             "Chaetoceros sp.", "Coscinodiscus sp.", "Cyclopoida Genus",
             "Diatomea Phylum", "Echiuroinea Genus", "Eucarida Genus", 
             "Facetotecta sp.", "Gymnodoris sp.", "Harpacticoida Genus",
             "Heterobranchia Genus", "Holothuroidea Genus", 
             "Lecanoromycetes Class", "Lissomyema sp.", "Maxillopoda Class", 
             "Mediophyceae Family", "Mediophyceae Genus", "Monostilifera Genus",
             "Nematozoa Phylum", "Nemertean sp.", "Neoloricata Genus", 
             "Ophiuroidea Genus", "Orbiniidae Genus", "Palaeonemertea Genus",
             "Paleanotus sp.", "Phoroniformea Genus", "Phyllodocida Genus",
             "Poecilostomatoida Genus", "Ptychoderidae Genus", 
             "Sabellida Genus", "Sagitta sp.", "Siphonophorae Genus", 
             "Spionida Genus", "Syndiniales Family", "Syndinium Genus", 
             "Teleostei Genus", "Thalassionema sp.", "Veneroida Genus",
             "uncultured Skeletonema", "Haplosporidian parasite"))

#Remove non-species from Leray
species_Leray_filt <- species_Leray_filt %>%
  filter(!Species %in% 
           c("Acartia Genus", "Annelida Phylum", "Aphragmophora Order", 
             "Arachnida Class", "Arthropoda Phylum", "Bivalvia Class", 
             "Bougainvillia Genus", "Calanoida Order", "Capitella Genus", 
             "Clausia Genus", "Corambe Genus", "Corycaeidae Family", 
             "Ctenostomatida Order", "Cyclopoida Order", "Decapoda Order",
             "Dinophyceae Class", "Echinodermata Phylum", 
             "Ectinosomatidae Family", "Edwardsia Genus", "Edwardsiidae Family",
             "Enteropneusta Class", "Eumida Genus", "Gastropoda Class", 
             "Hematodinium Genus", "Hemioniscus Genus", "Heptacarpus Genus",
             "Hexanauplia Class", "Hydrozoa Class", "Isopoda Order", 
             "Leotiomycetes Class", "Leptogorgia Genus", "Leptothecata Order",
             "Leuconidae Family", "Lichenoporidae Family", "Loxosomella Genus",
             "Malacostraca Class", "Membranipora Genus", "Metazoa Kingdom",
             "Microsetella Genus", "Mollusca Phylum", "Monostilifera Order",
             "Nemertea Phylum", "Nicolea Genus", "Nitzschia Genus", 
             "Ophiuroidea Class", "Ostrea Genus", "Ostreidae Family",
             "Paracalanus Genus", "Pentamera Genus", "Phoronida Phylum", 
             "Phoronis Genus", "Phoronopsis Genus", "Phyllodocidae Family",
             "Pinnotheridae Family", "Poecilostomatoida Order", 
             "Polychaeta Class", "Polycladida Order", "Polynoidae Family",
             "Pontellidae Family", "Pseudoceros Genus", "Pseudocerotidae Family",
             "Rhabditida Order", "Sabellariidae Family", "Solidobalanus Genus", 
             "Spiochaetopterus Genus", "Tubulanus Genus", "Carcinonemertes Genus"))
```

# 14 Filter ASVs for NIS to get individual ASVs for each NIS

``` r
#Use tax_mutate to edit the species level names
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#Filter phyloseq objects based on NIS list
all18S_ASV_rare_NIS <- subset_taxa(all18S_rare_ASV, Species %in% NIS_chr)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
SSU_ASV_rare_NIS <- subset_taxa(SSU_rare_ASV, Species %in% NIS_chr)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
Leray_ASV_rare_NIS <- subset_taxa(Leray_rare_ASV, Species %in% NIS_chr)
```

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'
    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

    ## Found more than one class "phylo" in cache; using the first, from namespace 'phyloseq'

    ## Also defined by 'tidytree'

``` r
#View tax_table of phyloseq objects
View(tax_table(all18S_ASV_rare_NIS))
View(tax_table(SSU_ASV_rare_NIS))
View(tax_table(Leray_ASV_rare_NIS))

#View ASV tables of phyloseq objecs
View(otu_table(all18S_ASV_rare_NIS))
View(otu_table(SSU_ASV_rare_NIS))
View(otu_table(Leray_ASV_rare_NIS))
```
