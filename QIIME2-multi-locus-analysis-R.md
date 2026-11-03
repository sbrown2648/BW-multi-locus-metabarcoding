multi-locus-analysis-R
================
Sarah Brown
2026-11-03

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
  - [3.6 Remove singletons](#36-remove-singletons)
  - [3.7 Create a table displaying the number of reads per
    sample](#37-create-a-table-displaying-the-number-of-reads-per-sample)
  - [3.8 Filter samples](#38-filter-samples)
  - [3.9 Plot rarefaction curves per
    sample](#39-plot-rarefaction-curves-per-sample)
  - [3.10 General taxonomy fix](#310-general-taxonomy-fix)
  - [3.11 Convert ASVs to OTUs using
    speedyseq](#311-convert-asvs-to-otus-using-speedyseq)
  - [3.12 Agglomerate by species](#312-agglomerate-by-species)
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
  - [5.1 Rarefy OTUs](#51-rarefy-otus)
  - [5.2 Species-level subsets](#52-species-level-subsets)
  - [5.3 Alpha diversity - with
    rarefaction](#53-alpha-diversity---with-rarefaction)
    - [5.3.1 Calculate Shannon diversity and the number of species
      observed per
      sample](#531-calculate-shannon-diversity-and-the-number-of-species-observed-per-sample)
    - [5.3.2 Create alpha diversity
      boxplots](#532-create-alpha-diversity-boxplots)
  - [5.4 Alpha diversity statistics](#54-alpha-diversity-statistics)
    - [5.4.1 Pairwise Shannon
      diversity](#541-pairwise-shannon-diversity)
    - [5.4.2 Pairwise richness](#542-pairwise-richness)
    - [5.4.3 Shannon - Tank](#543-shannon---tank)
    - [5.4.4 Richness - Tank](#544-richness---tank)
  - [5.5 Rarefaction and extrapolation
    curves](#55-rarefaction-and-extrapolation-curves)
    - [5.5.1 Combined R+E curves (OTU
      level)](#551-combined-re-curves-otu-level)
    - [5.5.2 Individual ballast water tanks per
      marker](#552-individual-ballast-water-tanks-per-marker)
  - [5.6 NMDS plots](#56-nmds-plots)
    - [5.6.1 Individual markers](#561-individual-markers)
- [6 Community composition (ASVs from here
  down)](#6-community-composition-asvs-from-here-down)
  - [6.1 Phylum level plots](#61-phylum-level-plots)
    - [6.1.1 Edit Phylum names](#611-edit-phylum-names)
    - [6.1.2 Create a manual color scale
      function](#612-create-a-manual-color-scale-function)
    - [6.1.3 Group by tank and sample
      number](#613-group-by-tank-and-sample-number)
    - [6.1.4 Group by tank and sample number with taxa = \<1% grouped
      together](#614-group-by-tank-and-sample-number-with-taxa--1-grouped-together)
    - [6.1.5 Average community composition for each
      marker](#615-average-community-composition-for-each-marker)
- [7 Multi-set Intersection
  Analysis](#7-multi-set-intersection-analysis)
  - [7.1 Species level](#71-species-level)
    - [7.1.1 Edit Species names](#711-edit-species-names)
    - [7.1.2 Make dataframes, edit to remove
      non-species](#712-make-dataframes-edit-to-remove-non-species)
    - [7.1.3 Verify the species-level
      filter](#713-verify-the-species-level-filter)
    - [7.1.4 Using SuperExactTest](#714-using-superexacttest)
  - [7.2 Phylum level](#72-phylum-level)
    - [7.2.1 Using SuperExactTest](#721-using-superexacttest)
- [8 Rarefaction curves - species
  level](#8-rarefaction-curves---species-level)
  - [8.1 Grouped markers](#81-grouped-markers)
    - [8.1.1 Combined R+E curves across markers (OTU
      level)](#811-combined-re-curves-across-markers-otu-level)
    - [8.1.2 Print sample coverage
      values](#812-print-sample-coverage-values)
    - [8.1.3 Point estimation function](#813-point-estimation-function)
  - [8.2 Individual markers](#82-individual-markers)
    - [8.2.1 Point estimation function](#821-point-estimation-function)
    - [8.2.2 Tables 2 and 3 - species
      level](#822-tables-2-and-3---species-level)
- [9 Testing classifier confidence](#9-testing-classifier-confidence)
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
  - [13.1 Proportion of ASVs with a species-level
    assignment](#131-proportion-of-asvs-with-a-species-level-assignment)
- [14 Filter ASVs for NIS to get individual ASVs for each
  NIS](#14-filter-asvs-for-nis-to-get-individual-asvs-for-each-nis)
- [15 Table S3](#15-table-s3)
- [16 Table 4](#16-table-4)
- [17 Export tables to Excel](#17-export-tables-to-excel)
- [18 Session information](#18-session-information)

# 1 Load packages

``` r
library(qiime2R)
library(ggplot2)
library(vegan)
```

    ## Loading required package: permute

``` r
library(plyr)
library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following objects are masked from 'package:plyr':
    ## 
    ##     arrange, count, desc, mutate, rename, summarise, summarize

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
library(ranacapa)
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

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following object is masked from 'package:dplyr':
    ## 
    ##     explain

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following object is masked from 'package:dplyr':
    ## 
    ##     combine

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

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

    ## Loading required package: Seqinfo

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
    ## ComplexHeatmap version 2.26.1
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
    ## ✔ forcats   1.0.1     ✔ readr     2.2.0
    ## ✔ lubridate 1.9.5     ✔ stringr   1.6.0
    ## ✔ purrr     1.2.2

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
    ## ✖ plotly::filter()         masks dplyr::filter(), stats::filter()
    ## ✖ S4Vectors::first()       masks dplyr::first()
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

    ## microViz version 0.13.1 - Copyright (C) 2021-2026 David Barnett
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
    ## The following object is masked from 'package:Seqinfo':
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
    ## The following objects are masked from 'package:generics':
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
    ##  Copyright (C) 2011-2025 Leo Lahti, 
    ##     Sudarshan Shetty et al. <microbiome.github.io>
    ##     
    ##  
    ##     Note: we recommend switching to the SummarizedExperiment
    ##     framework, see microbiome.github.io/OMA and the mia package.
    ##     Minimum maintenance is provided microbiome R package but the
    ##     development efforts have switched to mia.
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
library(iNEXT)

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

#Add rep seqs to the refseq phyloseq slot
all18S_reference_seqs <- readDNAStringSet(file = "Input files/BW-all18S-dna-sequences.fasta",
  format = "fasta", nrec = -1L, skip = 0L, seek.first.rec = FALSE, use.names = TRUE)

#Add to the refseq file slot
all18S_physeq <- merge_phyloseq(all18S_physeq, all18S_reference_seqs)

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

#Add rep seqs to the refseq phyloseq slot
SSU_reference_seqs <- readDNAStringSet(file = "Input files/BW-SSU-dna-sequences.fasta",
  format = "fasta", nrec = -1L, skip = 0L, seek.first.rec = FALSE, use.names = TRUE)

#Add to the refseq file slot
SSU_physeq <- merge_phyloseq(SSU_physeq, SSU_reference_seqs)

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

#Add rep seqs to the refseq phyloseq slot
Leray_reference_seqs <- readDNAStringSet(file = "Input files/BW-Leray-dna-sequences.fasta",
  format = "fasta", nrec = -1L, skip = 0L, seek.first.rec = FALSE, use.names = TRUE)

#Add to the refseq file slot
Leray_physeq <- merge_phyloseq(Leray_physeq, Leray_reference_seqs)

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

sample_data(all18S_physeq)$Tank <- factor(sample_data(all18S_physeq)$Tank, 
               levels = c("57", "58"),
               labels = c("Tank 57", "Tank 58"))
```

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

sample_data(SSU_physeq)$Tank <- factor(sample_data(SSU_physeq)$Tank, 
               levels = c("57", "58"),
               labels = c("Tank 57", "Tank 58"))
```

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

sample_data(Leray_physeq)$Tank <- factor(sample_data(Leray_physeq)$Tank, 
               levels = c("57", "58"),
               labels = c("Tank 57", "Tank 58"))
```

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

## 3.4 Clean COI taxonomy

COI taxonomy includes numbers; removing these.

``` r
#Remove numbers from F230 taxonomy
tax_table(Leray_physeq)[, colnames(tax_table(Leray_physeq))] <- gsub(tax_table(Leray_physeq)[, colnames(tax_table(Leray_physeq))],     pattern = "_[0-9]+", replacement = "")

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

## 3.6 Remove singletons

Global singletons (ASVs with a total count of 1 across all samples) are
removed here, along with any ASVs retaining a count of zero. Note that
DADA2 does not report singleton ASVs by default, so few or no ASVs are
expected to be removed at this step; the chunk reports exactly what was
removed so that the filtering applied to the dataset is documented.

``` r
#Report singleton/doubleton counts and drop ASVs with a total count <= 1
drop_singletons <- function(ps, marker) {
  totals <- taxa_sums(ps)

  summary_row <- data.frame(
    Marker          = marker,
    ASVs_before     = ntaxa(ps),
    Reads_before    = sum(totals),
    Zero_count      = sum(totals == 0),
    Singletons      = sum(totals == 1),
    Doubletons      = sum(totals == 2),
    ASVs_removed    = sum(totals <= 1),
    Reads_removed   = sum(totals[totals <= 1]),
    ASVs_after      = sum(totals > 1)
  )

  list(ps = prune_taxa(totals > 1, ps), summary = summary_row)
}

all18S_singletons <- drop_singletons(all18S_physeq, "all18S")
SSU_singletons    <- drop_singletons(SSU_physeq,    "SSU")
Leray_singletons  <- drop_singletons(Leray_physeq,  "COI")

#Overwrite the phyloseq objects so all downstream analyses use the filtered data
all18S_physeq <- all18S_singletons$ps
SSU_physeq    <- SSU_singletons$ps
Leray_physeq  <- Leray_singletons$ps

singleton_summary <- rbind(all18S_singletons$summary,
                           SSU_singletons$summary,
                           Leray_singletons$summary) %>%
  mutate(Percent_ASVs_removed  = round(ASVs_removed / ASVs_before * 100, 2),
         Percent_reads_removed = round(Reads_removed / Reads_before * 100, 4))

knitr::kable(singleton_summary,
             caption = "ASVs removed as singletons or zero-count features") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

ASVs removed as singletons or zero-count features
</caption>

<thead>

<tr>

<th style="text-align:left;">

Marker
</th>

<th style="text-align:right;">

ASVs_before
</th>

<th style="text-align:right;">

Reads_before
</th>

<th style="text-align:right;">

Zero_count
</th>

<th style="text-align:right;">

Singletons
</th>

<th style="text-align:right;">

Doubletons
</th>

<th style="text-align:right;">

ASVs_removed
</th>

<th style="text-align:right;">

Reads_removed
</th>

<th style="text-align:right;">

ASVs_after
</th>

<th style="text-align:right;">

Percent_ASVs_removed
</th>

<th style="text-align:right;">

Percent_reads_removed
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

1181
</td>

<td style="text-align:right;">

832814
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

1181
</td>

<td style="text-align:right;">

0.00
</td>

<td style="text-align:right;">

0e+00
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

296
</td>

<td style="text-align:right;">

510048
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

17
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

294
</td>

<td style="text-align:right;">

0.68
</td>

<td style="text-align:right;">

4e-04
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

1400
</td>

<td style="text-align:right;">

335217
</td>

<td style="text-align:right;">

0
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

52
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

1399
</td>

<td style="text-align:right;">

0.07
</td>

<td style="text-align:right;">

3e-04
</td>

</tr>

</tbody>

</table>

``` r
write.csv(singleton_summary, "R output/singleton_removal_summary.csv", row.names = FALSE)
```

## 3.7 Create a table displaying the number of reads per sample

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

28609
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

19565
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

## 3.8 Filter samples

``` r
#Remove samples with low numbers of reads, including controls; using 10,000 reads as my cutoff

all18S_physeq_filt <- subset_samples(all18S_physeq, ID != "VMT-58-09") 

Leray_physeq_filt <- subset_samples(Leray_physeq, ID != "VMT58-02-80") 
Leray_physeq_filt <- subset_samples(Leray_physeq_filt, ID != "VMT58-01-80") 
Leray_physeq_filt <- subset_samples(Leray_physeq_filt, ID != "VMT57-01-80") 
```

## 3.9 Plot rarefaction curves per sample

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

## 3.10 General taxonomy fix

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

## 3.11 Convert ASVs to OTUs using speedyseq

ASVs are clustered at 97% similarity for the OTU-level rarefaction and
extrapolation analysis reported in the Supplementary Information (Figure
S5, Table S6). That analysis is a taxonomy-independent check that the
undersampling seen in the main results is not an artefact of restricting
the data to named species; it is not used for any species-level
inference.

The DECIPHER alignment and distance matrix are the slowest step in this
document, so each clustered object is cached to `Cached objects/` on the
first run and read back on later knits. Delete the .rds files to force a
re-run - necessary if the upstream filtering changes, or if DECIPHER is
updated (the submitted OTU estimates of 544 / 742 / 425 came from an
older release; the current one gives 542 / 714 / 353).

``` r
dir.create("Cached objects", showWarnings = FALSE)

#Cluster at 97% similarity and merge, or return the cached result if one exists
cluster_to_otus <- function(ps, cache_file, nproc = 1) {
  path <- file.path("Cached objects", cache_file)
  if (file.exists(path)) {
    message("reading cached OTUs from ", path)
    return(readRDS(path))
  }

  aln <- DECIPHER::AlignSeqs(refseq(ps), processors = nproc)
  d   <- DECIPHER::DistanceMatrix(aln, processors = nproc)
  clusters <- DECIPHER::Treeline(
    myDistMatrix = d,
    method     = "complete",
    type       = "clusters",
    cutoff     = 0.03,   # corresponds to 97% OTUs
    processors = nproc
  )

  ps_otu <- merge_taxa_vec(ps, group = clusters$cluster, tax_adjust = 2)
  saveRDS(ps_otu, path)
  ps_otu
}
```

all18S

``` r
ps_all18S_OTU <- cluster_to_otus(all18S_physeq_filt, "ps_all18S_OTU.rds")
```

    ## reading cached OTUs from Cached objects/ps_all18S_OTU.rds

SSU

NOTE: this clusters `SSU_physeq` because no SSU sample fell below the
10,000 read threshold, so there is no `SSU_physeq_filt` to use -
`SSU_physeq` is already the filtered object for this marker. See “Filter
samples” above.

``` r
ps_SSU_OTU <- cluster_to_otus(SSU_physeq, "ps_SSU_OTU.rds")
```

    ## reading cached OTUs from Cached objects/ps_SSU_OTU.rds

Leray

``` r
ps_Leray_OTU <- cluster_to_otus(Leray_physeq_filt, "ps_Leray_OTU.rds")
```

    ## reading cached OTUs from Cached objects/ps_Leray_OTU.rds

## 3.12 Agglomerate by species

This concatenates the data at the species level, rather than having
multiple ASVs listed for each species.

all18S

``` r
#Examining BCC in each individual sample 
all18S_physeq_sp <- all18S_physeq_fix %>%
  tax_glom(taxrank = "Species")                  #Agglomerate at species level


#View the tax_table
View(tax_table(all18S_physeq_sp))
```

SSU

``` r
#Examining BCC in each individual sample 
SSU_physeq_sp <- SSU_physeq_fix %>%
  tax_glom(taxrank = "Species")                   #Agglomerate at species level


#View the tax_table
View(tax_table(SSU_physeq_sp))
```

Leray

``` r
#Examining BCC in each individual sample 
Leray_physeq_sp <- Leray_physeq_fix %>%
  tax_glom(taxrank = "Species")                   #Agglomerate at species level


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

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

    ## Warning: The `size` argument of `element_rect()` is deprecated as of ggplot2 3.4.0.
    ## ℹ Please use the `linewidth` argument instead.
    ## This warning is displayed once per session.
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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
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
#========================================================================
# SUPPLEMENTARY FIGURE S2, panel A
# Average number of reads per marker AND tank, before rarefying (samples
# excluded from the analysis have already been removed).
# Output: R output/reads_boxplot_tank_marker_no_rarefy.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
print(reads_tank_box)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/reads%20boxplot%20tank%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/reads_boxplot_tank_marker_no_rarefy.svg", 
       plot=reads_tank_box, width=6, height=4, device=svg)
```

### 4.4.2 Reads: marker type

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S3, panel A
# Average number of reads per marker (no tank split), before rarefying.
# Output: R output/reads_boxplot_marker_no_rarefy.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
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

    ## 16OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

``` r
SSU_rare_ASV <- rarefy_even_depth(SSU_physeq_fix, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## 13OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

``` r
Leray_rare_ASV <- rarefy_even_depth(Leray_physeq_fix, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## 118OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

``` r
#Then agglomerate
all18S_rare <- all18S_rare_ASV %>%
  tax_glom(taxrank = "Species")

SSU_rare <- SSU_rare_ASV %>%
  tax_glom(taxrank = "Species")

Leray_rare <- Leray_rare_ASV %>%
  tax_glom(taxrank = "Species")
```

## 5.1 Rarefy OTUs

Rarefied at the same depth as the species-level data (14,156 reads) so
the two analyses are comparable. Used only by the supplementary OTU
analysis.

``` r
all18S_rare_OTU <- rarefy_even_depth(ps_all18S_OTU, rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## 7OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

``` r
SSU_rare_OTU    <- rarefy_even_depth(ps_SSU_OTU,    rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## 12OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

``` r
Leray_rare_OTU  <- rarefy_even_depth(ps_Leray_OTU,  rngseed = 1643, sample.size = 14156)
```

    ## `set.seed(1643)` was used to initialize repeatable random subsampling.

    ## Please record this for your records so others can reproduce.

    ## Try `set.seed(1643); .Random.seed` for the full vector

    ## ...

    ## 54OTUs were removed because they are no longer 
    ## present in any sample after random subsampling

    ## ...

``` r
cat("OTUs retained after rarefying:\n")
```

    ## OTUs retained after rarefying:

``` r
cat("  all18S:", ntaxa(all18S_rare_OTU), "\n")
```

    ##   all18S: 495

``` r
cat("  SSU   :", ntaxa(SSU_rare_OTU),    "\n")
```

    ##   SSU   : 200

``` r
cat("  COI   :", ntaxa(Leray_rare_OTU),  "\n")
```

    ##   COI   : 418

## 5.2 Species-level subsets

The alpha diversity comparisons and the tank comparisons below use only
those ASVs that received a species-level assignment, so that they report
the same unit as the main results. The `*_rare` objects still contain
placeholder labels left by `tax_fix` (e.g. “Polychaeta Class”, “Acartia
Genus”, “uncultured eukaryote”) for ASVs the classifier could not name
to species; those are excluded here.

``` r
#NOTE: do NOT rewrite Species names in *_rare here. Two taxonomy corrections
#further down match on underscored names (Anthopleura_elegantissima,
#Ditylum_brightwellii) and silently stop firing if the underscores are removed
#early. is_species_label() normalises internally instead.

#TRUE for a binomial species name, FALSE for a rank placeholder or an
#uninformative label. Checked against the hard-coded exclusion lists used for the
#intersection analysis - see the verification chunk in that section.
is_species_label <- function(x) {
  x <- trimws(gsub("_", " ", as.character(x)))
  grepl("[[:space:]]", x) &
    !grepl("(Kingdom|Phylum|Class|Order|Family|Genus|Clade)$", x) &
    #"sp"/"cf" must be followed by a period, whitespace or end of string, so that
    #real epithets beginning with those letters (e.g. Ophiothrix spiculata) are kept
    !grepl("(^|[[:space:]])(sp|cf)([.]|[[:space:]]|$)", x, ignore.case = TRUE) &
    !grepl("(^|[[:space:]])(uncultured|unidentified|environmental|metagenome|Unassigned|Haplosporidian)",
           x, ignore.case = TRUE)
}

all18S_rare_sp <- subset_taxa(all18S_rare, is_species_label(Species))
SSU_rare_sp    <- subset_taxa(SSU_rare,    is_species_label(Species))
Leray_rare_sp  <- subset_taxa(Leray_rare,  is_species_label(Species))

cat("species-level taxa retained / total taxa in *_rare:\n")
```

    ## species-level taxa retained / total taxa in *_rare:

``` r
cat("  all18S:", ntaxa(all18S_rare_sp), "/", ntaxa(all18S_rare), "\n")
```

    ##   all18S: 41 / 93

``` r
cat("  SSU   :", ntaxa(SSU_rare_sp),    "/", ntaxa(SSU_rare),    "\n")
```

    ##   SSU   : 61 / 117

``` r
cat("  COI   :", ntaxa(Leray_rare_sp),  "/", ntaxa(Leray_rare),  "\n")
```

    ##   COI   : 107 / 175

## 5.3 Alpha diversity - with rarefaction

### 5.3.1 Calculate Shannon diversity and the number of species observed per sample

First, creating copies of the rarefied physeq objects so that changes
applied here don’t affect later code.

``` r
all18S_rare_alpha <- all18S_rare_sp
SSU_rare_alpha <- SSU_rare_sp
Leray_rare_alpha <- Leray_rare_sp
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

### 5.3.2 Create alpha diversity boxplots

#### 5.3.2.1 Shannon diversity: tank and marker type

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S2, panel C
# Average Shannon diversity per marker and tank, after rarefying.
# NOTE: now species-level assignments only (*_rare_sp); was OTU-based before.
# Output: R output/shannon_boxplot_tank_marker_rarefy.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
print(shannon_box_rare)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Shannon%20rare%20boxplot%20tank%20marker-1.png)<!-- -->

``` r
ggsave(filename="R output/shannon_boxplot_tank_marker_rarefy.svg", 
       plot=shannon_box_rare, width=6, height=4, device=svg)
```

#### 5.3.2.2 Shannon diversity: marker type

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S3, panel C
# Average Shannon diversity per marker (no tank split), after rarefying.
# NOTE: now species-level assignments only (*_rare_sp); was OTU-based before.
# Output: R output/shannon_boxplot_marker_rarefy.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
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

    ##       ymin     lower    middle     upper     ymax     outliers notchupper
    ## 1 0.405059 0.6840189 0.7370712 0.8881337 1.151115 1.265304....  0.8110581
    ## 2 0.979001 1.7328267 2.1066902 2.3130641 2.568782 0.803987....  2.3116873
    ## 3 1.303993 1.4917086 1.8891203 2.1923691 2.544361               2.1749578
    ##   notchlower x flipped_aes    fill PANEL group ymin_final ymax_final  xmin
    ## 1  0.6630843 1       FALSE #E69F00     1     1  0.4050590   1.265305 0.625
    ## 2  1.9016930 2       FALSE #009E73     1     2  0.8039872   2.568782 1.625
    ## 3  1.6032829 3       FALSE #56B4E9     1     3  1.3039927   2.544361 2.625
    ##    xmax order xid newx new_width weight    colour size alpha shape linetype
    ## 1 1.375     1   1    1      0.75      1 #333333FF  1.5    NA    19        1
    ## 2 2.375     1   2    2      0.75      1 #333333FF  1.5    NA    19        1
    ## 3 3.375     1   3    3      0.75      1 #333333FF  1.5    NA    19        1
    ##   linewidth width
    ## 1       0.5   0.9
    ## 2       0.5   0.9
    ## 3       0.5   0.9

#### 5.3.2.3 Richness: tank and marker type

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S2, panel B
# Average richness per marker and tank, after rarefying.
# NOTE: now species-level assignments only (*_rare_sp); was OTU richness in the
# version, so both the caption and the axis label need updating.
# Output: R output/observed_boxplot_tank_marker_rarefy.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
print(observed_box_rare)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/richness%20boxplot%20tank%20marker%20rare-1.png)<!-- -->

``` r
ggsave(filename="R output/observed_boxplot_tank_marker_rarefy.svg", 
       plot=observed_box_rare, width=6, height=4, device=svg)
```

#### 5.3.2.4 Richness: marker type

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S3, panel B
# Average richness per marker (no tank split), after rarefying. This is the
# source of the marker richness comparison reported in the Results.
# NOTE: now species-level assignments only (*_rare_sp); was OTU richness
# the submitted version - that value must be recomputed.
# Output: R output/observed_boxplot_marker_rarefy.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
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

    ##   ymin lower middle upper ymax outliers notchupper notchlower x flipped_aes
    ## 1    3  6.00   10.0  14.0   17            12.89981   7.100185 1       FALSE
    ## 2    6 14.75   17.5  21.5   29            19.88477  15.115234 2       FALSE
    ## 3   16 22.50   26.0  31.5   40            29.67159  22.328412 3       FALSE
    ##      fill PANEL group ymin_final ymax_final  xmin  xmax order xid newx
    ## 1 #E69F00     1     1          3         17 0.625 1.375     1   1    1
    ## 2 #009E73     1     2          6         29 1.625 2.375     1   2    2
    ## 3 #56B4E9     1     3         16         40 2.625 3.375     1   3    3
    ##   new_width weight    colour size alpha shape linetype linewidth width
    ## 1      0.75      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 2      0.75      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 3      0.75      1 #333333FF  1.5    NA    19        1       0.5   0.9

## 5.4 Alpha diversity statistics

Use section 7.2
<https://microbiome.github.io/course_2021_radboud/alpha-diversity.html>

Some information from the tutorial linked above: “To further investigate
if patient status could explain the variation of Shannon index, let’s do
a Wilcoxon test. This is a non-parametric test that doesn’t make
specific assumptions about the distribution, unlike popular parametric
tests, such as the t test, which assumes normally distributed
observations. Wilcoxon test can be used to estimate whether the
differences between two groups is statistically significant.”

### 5.4.1 Pairwise Shannon diversity

``` r
#========================================================================
# SUPPLEMENTARY TABLE S2, part b
# Pairwise Wilcoxon Rank Sum tests of SHANNON DIVERSITY between the three
# amplicons (Benjamini-Hochberg / fdr adjusted).
# NOTE: now species-level assignments only (*_rare_sp); was OTU-based before.
#========================================================================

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
    ## SSU   2.2e-08 -   
    ## Leray 3.2e-09 0.68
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

0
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

0
</td>

<td style="text-align:right;">

0.6807783
</td>

</tr>

</tbody>

</table>

</div>

### 5.4.2 Pairwise richness

``` r
#========================================================================
# SUPPLEMENTARY TABLE S2, part a
# Pairwise Wilcoxon Rank Sum tests of RICHNESS (Observed) between the three
# amplicons (Benjamini-Hochberg / fdr adjusted). Also the source of the
# Results statement that richness is significantly higher for COI.
# NOTE: now species-level assignments only (*_rare_sp); was OTU richness in the
# version, so the reported median (98) must be recomputed.
#========================================================================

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
    ## SSU   0.00044 -      
    ## Leray 4.1e-06 0.00144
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

0.0004361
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

0.0000041
</td>

<td style="text-align:right;">

0.0014425
</td>

</tr>

</tbody>

</table>

</div>

### 5.4.3 Shannon - Tank

``` r
#========================================================================
# SUPPLEMENTARY TABLE S1, Shannon rows
# Wilcoxon Rank Sum tests comparing SHANNON DIVERSITY between the two tanks,
# separately for each amplicon. Supports pooling samples across tanks.
# NOTE: now species-level assignments only (*_rare_sp); was OTU-based before.
#========================================================================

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
    ## W = 59, p-value = 0.2775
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
    ## W = 39, p-value = 0.4359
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
    ## W = 35, p-value = 0.4634
    ## alternative hypothesis: true location shift is not equal to 0

### 5.4.4 Richness - Tank

``` r
#========================================================================
# SUPPLEMENTARY TABLE S1, Observed rows
# Wilcoxon Rank Sum tests comparing RICHNESS (Observed) between the two tanks,
# separately for each amplicon. The COI comparison is the one reported as
# significant in the Results.
# NOTE: now species-level assignments only (*_rare_sp); was OTU-based before.
#========================================================================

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
    ## W = 55.5, p-value = 0.4107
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
    ## W = 69, p-value = 0.161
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
    ## W = 44, p-value = 0.07234
    ## alternative hypothesis: true location shift is not equal to 0

## 5.5 Rarefaction and extrapolation curves

The colour palette used by every marker-level plot below.

``` r
#Colorblind-friendly palette, shared by the tank-level and species-level R+E
#curves and the phylum bar charts
molecular_cols <- c("all18S" = "#E69F00", "SSU" = "#009E73", "Leray"= "#56B4E9")
```

### 5.5.1 Combined R+E curves (OTU level)

Taxonomy-independent rarefaction and extrapolation, on the rarefied OTU
data so that read depth does not influence the curves. Reported in the
Supplementary Information as Figure S5 and Table S6 - see “Convert ASVs
to OTUs using speedyseq” above for why these are kept out of the main
results.

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S5, panels A-B
# OTU-level accumulation (panel A) and sample-coverage (panel B) curves,
# from ASVs clustered at 97% similarity and rarefied at 14,156 reads.
# Output: R output/FigS5_OTU_rarecurve.svg
#========================================================================

set.seed(163984)  #reproducible bootstrap CIs

#iNEXT incidence_freq input: the number of sampling units, followed by the
#number of samples each OTU occurs in
otu_incidence <- function(ps) {
  melted <- ps %>%
    psmelt() %>%
    group_by(ID, OTU) %>%
    dplyr::summarize(Mean = mean(Abundance, na.rm = TRUE), .groups = "drop")

  #Counted before absences are dropped, so it matches the sample count reported
  #elsewhere even if some sample held no OTUs at all
  n_samples <- n_distinct(melted$ID, na.rm = TRUE)

  freq <- melted %>%
    dplyr::filter(Mean > 0) %>%
    group_by(OTU) %>%
    dplyr::summarize(n = n_distinct(ID, na.rm = TRUE), .groups = "drop") %>%
    pull(n)

  c(n_samples, freq)
}

iNEXT_all_primers <- list(
  all18S = otu_incidence(all18S_rare_OTU),
  SSU    = otu_incidence(SSU_rare_OTU),
  Leray  = otu_incidence(Leray_rare_OTU))

primers.out.inc <- iNEXT(iNEXT_all_primers, q = 0,
                         datatype = "incidence_freq", endpoint = 50)

#Shared theme for the two panels
otu_curve_theme <- theme_minimal() +
  theme(panel.border = element_rect(fill = NA, colour = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.text.x = element_text(vjust = 0.5, hjust = 1, size = 8, colour = "black"),
        axis.text.y = element_text(size = 8, colour = "black"),
        plot.title  = element_text(hjust = 0.5),
        axis.ticks.x = element_line(colour = "#000000", linewidth = 0.1),
        axis.ticks.y = element_line(colour = "#000000", linewidth = 0.1),
        legend.text = element_text(size = 7))

#Panel A: OTU richness. The legend lives on panel B only.
otu_rarecurve <- ggiNEXT(primers.out.inc, type = 1, color.var = "Assemblage") +
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  otu_curve_theme +
  labs(y = "OTU richness") +
  theme(legend.position = "none")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
#Panel B: sample coverage
otu_cov_rarecurve <- ggiNEXT(primers.out.inc, type = 2, color.var = "Assemblage") +
  scale_colour_manual(values = molecular_cols) +
  scale_fill_manual(values = molecular_cols) +
  otu_curve_theme
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(otu_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/OTU%20curves-1.png)<!-- -->

``` r
print(otu_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/OTU%20curves-2.png)<!-- -->

``` r
otu_rarecurve_combo <- otu_rarecurve + otu_cov_rarecurve

ggsave(filename = "R output/FigS5_OTU_rarecurve.svg",
       plot = otu_rarecurve_combo, width = 10, height = 4, device = svg)
```

#### 5.5.1.1 Table S6 - OTU level sampling requirements

Table S6a: samples needed to reach each level of sample coverage. Table
S6b: coverage achieved with one to five samples. Same form as the
species-level Tables 2 and 3, from the iNEXT object built above.

``` r
#========================================================================
# SUPPLEMENTARY TABLE S6
# a: samples required per coverage level; b: coverage at n = 1-5.
# Also prints observed/estimated OTU richness for the supplementary text.
# Outputs: R output/table_S6a_OTU_samples.csv, table_S6b_OTU_coverage.csv,
#          R output/otu_richness_per_marker.csv, otu_coverage_at_full_n.csv
#========================================================================

set.seed(163984)  #reproducible bootstrap CIs

marker_labels_otu <- c(all18S = "all18S", SSU = "SSU", Leray = "COI")

#Observed number of samples per marker, read off the iNEXT input itself so it
#cannot drift from the data
observed_n_otu <- tibble(
  Locus      = unname(marker_labels_otu[names(iNEXT_all_primers)]),
  Observed_n = vapply(iNEXT_all_primers, function(x) x[1], numeric(1)))

tableS6a <- purrr::map_dfr(c(0.50, 0.90, 0.95, 0.99), function(lvl) {
  estimateD(iNEXT_all_primers, datatype = "incidence_freq",
            base = "coverage", level = lvl, conf = 0.95) %>%
    dplyr::filter(Order.q == 0) %>%
    transmute(Locus         = unname(marker_labels_otu[as.character(Assemblage)]),
              Coverage      = paste0(lvl * 100, "%"),
              Samples_exact = t,
              Samples       = round(t),
              Method        = Method)
}) %>%
  left_join(observed_n_otu, by = "Locus") %>%
  #Flag estimates needing more than twice the observed number of samples
  mutate(Uncertain = Samples_exact > 2 * Observed_n)

tableS6a_wide <- tableS6a %>%
  mutate(Samples = ifelse(Uncertain, paste0(Samples, "*"), as.character(Samples))) %>%
  dplyr::select(Locus, Coverage, Samples) %>%
  pivot_wider(names_from = Coverage, values_from = Samples)

knitr::kable(tableS6a_wide,
             caption = "Table S6a: samples required per coverage level (OTU level)") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Table S6a: samples required per coverage level (OTU level)
</caption>

<thead>

<tr>

<th style="text-align:left;">

Locus
</th>

<th style="text-align:left;">

50%
</th>

<th style="text-align:left;">

90%
</th>

<th style="text-align:left;">

95%
</th>

<th style="text-align:left;">

99%
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:left;">

7
</td>

<td style="text-align:left;">

20
</td>

<td style="text-align:left;">

25
</td>

<td style="text-align:left;">

35
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:left;">

15
</td>

<td style="text-align:left;">

39
</td>

<td style="text-align:left;">

96\*
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:left;">

20
</td>

<td style="text-align:left;">

35\*
</td>

<td style="text-align:left;">

72\*
</td>

</tr>

</tbody>

</table>

``` r
tableS6b <- purrr::map_dfr(1:5, function(n) {
  estimateD(iNEXT_all_primers, datatype = "incidence_freq",
            base = "size", level = n, conf = 0.95) %>%
    dplyr::filter(Order.q == 0) %>%
    transmute(Locus    = unname(marker_labels_otu[as.character(Assemblage)]),
              Samples  = n,
              Percent  = round(SC * 100),
              Richness = round(qD, 1))
})

tableS6b_wide <- tableS6b %>%
  dplyr::select(Locus, Samples, Percent) %>%
  pivot_wider(names_from = Samples, values_from = Percent)

knitr::kable(tableS6b_wide,
             caption = "Table S6b: percent coverage at n = 1-5 samples (OTU level)") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Table S6b: percent coverage at n = 1-5 samples (OTU level)
</caption>

<thead>

<tr>

<th style="text-align:left;">

Locus
</th>

<th style="text-align:right;">

1
</th>

<th style="text-align:right;">

2
</th>

<th style="text-align:right;">

3
</th>

<th style="text-align:right;">

4
</th>

<th style="text-align:right;">

5
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

10
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

26
</td>

<td style="text-align:right;">

32
</td>

<td style="text-align:right;">

38
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

58
</td>

<td style="text-align:right;">

70
</td>

<td style="text-align:right;">

76
</td>

<td style="text-align:right;">

79
</td>

<td style="text-align:right;">

82
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

54
</td>

<td style="text-align:right;">

65
</td>

<td style="text-align:right;">

71
</td>

<td style="text-align:right;">

75
</td>

<td style="text-align:right;">

78
</td>

</tr>

</tbody>

</table>

``` r
#Observed and asymptotic OTU richness, quoted in the supplementary text
otu_richness <- primers.out.inc$AsyEst %>%
  dplyr::filter(Diversity == "Species richness") %>%
  transmute(Locus     = unname(marker_labels_otu[as.character(Assemblage)]),
            Observed  = round(Observed, 0),
            Estimated = round(Estimator, 0),
            LCL       = round(LCL, 0),
            UCL       = round(UCL, 0))

knitr::kable(otu_richness,
             caption = "Estimated OTU richness per marker (97% clustering)") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Estimated OTU richness per marker (97% clustering)
</caption>

<thead>

<tr>

<th style="text-align:left;">

Locus
</th>

<th style="text-align:right;">

Observed
</th>

<th style="text-align:right;">

Estimated
</th>

<th style="text-align:right;">

LCL
</th>

<th style="text-align:right;">

UCL
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

495
</td>

<td style="text-align:right;">

542
</td>

<td style="text-align:right;">

505
</td>

<td style="text-align:right;">

579
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

418
</td>

<td style="text-align:right;">

714
</td>

<td style="text-align:right;">

628
</td>

<td style="text-align:right;">

801
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

200
</td>

<td style="text-align:right;">

353
</td>

<td style="text-align:right;">

285
</td>

<td style="text-align:right;">

422
</td>

</tr>

</tbody>

</table>

``` r
#Coverage reached at each marker's own number of samples, for the supplement
coverage_at_n_otu <- purrr::pmap_dfr(
  list(observed_n_otu$Locus, observed_n_otu$Observed_n),
  function(loc, n) {
    estimateD(iNEXT_all_primers, datatype = "incidence_freq",
              base = "size", level = n, conf = 0.95) %>%
      dplyr::filter(Order.q == 0,
                    unname(marker_labels_otu[as.character(Assemblage)]) == loc) %>%
      transmute(Locus = loc, Samples = n, Percent = round(SC * 100))
  })

knitr::kable(coverage_at_n_otu,
             caption = "OTU coverage reached at each marker's full sample size") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

OTU coverage reached at each marker’s full sample size
</caption>

<thead>

<tr>

<th style="text-align:left;">

Locus
</th>

<th style="text-align:right;">

Samples
</th>

<th style="text-align:right;">

Percent
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

87
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

20
</td>

<td style="text-align:right;">

92
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

15
</td>

<td style="text-align:right;">

88
</td>

</tr>

</tbody>

</table>

``` r
write.csv(tableS6a,          "R output/table_S6a_OTU_samples.csv",   row.names = FALSE)
write.csv(tableS6b,          "R output/table_S6b_OTU_coverage.csv",  row.names = FALSE)
write.csv(otu_richness,      "R output/otu_richness_per_marker.csv", row.names = FALSE)
write.csv(coverage_at_n_otu, "R output/otu_coverage_at_full_n.csv",  row.names = FALSE)
```

### 5.5.2 Individual ballast water tanks per marker

#### 5.5.2.1 all18S

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and tank and remove unessessary columns
all18S_tanks_sample_occurrance <- all18S_rare_sp %>%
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
set.seed(163984)  #reproducible bootstrap/permutation/ordination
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

#### 5.5.2.2 SSU

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and tank and remove unessessary columns
SSU_tanks_sample_occurrance <- SSU_rare_sp %>%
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
set.seed(163984)  #reproducible bootstrap/permutation/ordination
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

#### 5.5.2.3 Leray

``` r
#Need species as row, number of samples each species occurs in as data

#calculate average abundance of each species in each sample and tank and remove unessessary columns
Leray_tanks_sample_occurrance <- Leray_rare_sp %>%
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
set.seed(163984)  #reproducible bootstrap/permutation/ordination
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

#### 5.5.2.4 Combine

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S1, panel a
# Accumulation and sample-coverage curves for each BW tank separately, per
# marker. Supports the statement that samples could be pooled across tanks.
# NOTE: now built from species-level assignments (*_rare_sp); was OTU-based in
# submitted version, so the caption wording needs updating.
# Output: R output/Combined_rare_tank.svg
#========================================================================

combined_RE_plot <- all18S_tank_rarecurve + SSU_tank_rarecurve + Leray_tank_rarecurve +
  all18S_sample_cov_rarecurve + SSU_sample_cov_rarecurve + Leray_sample_cov_rarecurve +  plot_layout(ncol = 3) +   plot_layout(guides = 'collect')

ggsave(filename="R output/Combined_rare_tank.svg", 
       plot=combined_RE_plot, width=8, height=4, device=svg)
```

## 5.6 NMDS plots

Transform dataframes to relative abundance

``` r
all18S_rare_RA = transform_sample_counts(all18S_rare_sp, function(x){x / sum(x)})
SSU_rare_RA = transform_sample_counts(SSU_rare_sp, function(x){x / sum(x)})
Leray_rare_RA = transform_sample_counts(Leray_rare_sp, function(x){x / sum(x)})
```

### 5.6.1 Individual markers

#### 5.6.1.1 all18S

``` r
all18S.nmds.ord <- ordinate(
  physeq = all18S_rare_RA, 
  method = "NMDS", 
  distance = "bray"
)
```

    ## Run 0 stress 0.05847994 
    ## Run 1 stress 0.1250967 
    ## Run 2 stress 0.05847993 
    ## ... New best solution
    ## ... Procrustes: rmse 2.357137e-06  max resid 8.616595e-06 
    ## ... Similar to previous best
    ## Run 3 stress 0.05847994 
    ## ... Procrustes: rmse 3.879561e-06  max resid 8.859011e-06 
    ## ... Similar to previous best
    ## Run 4 stress 0.05847993 
    ## ... Procrustes: rmse 7.538124e-06  max resid 2.687371e-05 
    ## ... Similar to previous best
    ## Run 5 stress 0.05847993 
    ## ... Procrustes: rmse 7.089406e-06  max resid 2.461754e-05 
    ## ... Similar to previous best
    ## Run 6 stress 0.05847994 
    ## ... Procrustes: rmse 1.637379e-05  max resid 5.97628e-05 
    ## ... Similar to previous best
    ## Run 7 stress 0.05847993 
    ## ... New best solution
    ## ... Procrustes: rmse 3.061031e-06  max resid 9.830706e-06 
    ## ... Similar to previous best
    ## Run 8 stress 0.05847994 
    ## ... Procrustes: rmse 5.54832e-06  max resid 1.930273e-05 
    ## ... Similar to previous best
    ## Run 9 stress 0.05847994 
    ## ... Procrustes: rmse 4.843049e-06  max resid 1.723958e-05 
    ## ... Similar to previous best
    ## Run 10 stress 0.05847993 
    ## ... Procrustes: rmse 4.75563e-06  max resid 1.659188e-05 
    ## ... Similar to previous best
    ## Run 11 stress 0.05847994 
    ## ... Procrustes: rmse 5.090491e-06  max resid 1.528975e-05 
    ## ... Similar to previous best
    ## Run 12 stress 0.05847993 
    ## ... Procrustes: rmse 1.496186e-06  max resid 3.072217e-06 
    ## ... Similar to previous best
    ## Run 13 stress 0.05847993 
    ## ... Procrustes: rmse 3.170694e-06  max resid 1.076989e-05 
    ## ... Similar to previous best
    ## Run 14 stress 0.05847994 
    ## ... Procrustes: rmse 7.212042e-06  max resid 2.207051e-05 
    ## ... Similar to previous best
    ## Run 15 stress 0.2043892 
    ## Run 16 stress 0.05847993 
    ## ... Procrustes: rmse 1.700331e-06  max resid 4.822867e-06 
    ## ... Similar to previous best
    ## Run 17 stress 0.05847994 
    ## ... Procrustes: rmse 5.969704e-06  max resid 2.093576e-05 
    ## ... Similar to previous best
    ## Run 18 stress 0.05847994 
    ## ... Procrustes: rmse 2.366451e-05  max resid 8.489153e-05 
    ## ... Similar to previous best
    ## Run 19 stress 0.1250978 
    ## Run 20 stress 0.05847994 
    ## ... Procrustes: rmse 5.04059e-06  max resid 1.475446e-05 
    ## ... Similar to previous best
    ## *** Best solution repeated 12 times

``` r
#Plot, color coding by Tank
all18S.nmds.tank <- plot_ordination(
  physeq = all18S_rare_RA,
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
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
print(all18S.nmds.tank)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all%2018S%20NMDS%20bray-1.png)<!-- -->

##### 5.6.1.1.1 Run PERMANOVA

``` r
#Run PERMANOVA with Bray-Curtis dissimilarity

#all18S
all18S_bray <- phyloseq::distance(all18S_rare_RA, method = "bray")
all18S_bray_df <- data.frame(sample_data(all18S_rare_RA))
set.seed(163984)  #reproducible bootstrap/permutation/ordination
all18S_output <- adonis2(all18S_bray ~ Tank, data = all18S_bray_df)
all18S_output
```

    ## Permutation test for adonis under reduced model
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = all18S_bray ~ Tank, data = all18S_bray_df)
    ##          Df SumOfSqs      R2      F Pr(>F)  
    ## Model     1  0.02537 0.11505 2.2102  0.089 .
    ## Residual 17  0.19514 0.88495                
    ## Total    18  0.22051 1.00000                
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

#### 5.6.1.2 SSU

``` r
SSU.nmds.ord <- ordinate(
  physeq = SSU_rare_RA, 
  method = "NMDS", 
  distance = "bray"
)
```

    ## Run 0 stress 0.1152205 
    ## Run 1 stress 0.112962 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1300974  max resid 0.3928903 
    ## Run 2 stress 0.1788901 
    ## Run 3 stress 0.1152205 
    ## Run 4 stress 0.1805291 
    ## Run 5 stress 0.1152205 
    ## Run 6 stress 0.1129621 
    ## ... Procrustes: rmse 0.0004506055  max resid 0.00137767 
    ## ... Similar to previous best
    ## Run 7 stress 0.120727 
    ## Run 8 stress 0.1129619 
    ## ... New best solution
    ## ... Procrustes: rmse 0.0003221339  max resid 0.0009847631 
    ## ... Similar to previous best
    ## Run 9 stress 0.196685 
    ## Run 10 stress 0.1152205 
    ## Run 11 stress 0.1152205 
    ## Run 12 stress 0.1823627 
    ## Run 13 stress 0.1152205 
    ## Run 14 stress 0.112962 
    ## ... Procrustes: rmse 7.65414e-05  max resid 0.0002319872 
    ## ... Similar to previous best
    ## Run 15 stress 0.112962 
    ## ... Procrustes: rmse 0.0001113608  max resid 0.000337855 
    ## ... Similar to previous best
    ## Run 16 stress 0.1788895 
    ## Run 17 stress 0.1788889 
    ## Run 18 stress 0.1152205 
    ## Run 19 stress 0.1129619 
    ## ... Procrustes: rmse 0.0002515442  max resid 0.0007677035 
    ## ... Similar to previous best
    ## Run 20 stress 0.1129619 
    ## ... Procrustes: rmse 2.393275e-05  max resid 6.735146e-05 
    ## ... Similar to previous best
    ## *** Best solution repeated 5 times

``` r
#Plot, color coding by Tank
SSU.nmds.tank <- plot_ordination(
  physeq = SSU_rare_RA,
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

##### 5.6.1.2.1 Run PERMANOVA

``` r
#Run PERMANOVA with Bray-Curtis dissimilarity

#SSU
SSU_bray <- phyloseq::distance(SSU_rare_RA, method = "bray")
SSU_bray_df <- data.frame(sample_data(SSU_rare_RA))
set.seed(163984)  #reproducible bootstrap/permutation/ordination
SSU_output <- adonis2(SSU_bray ~ Tank, data = SSU_bray_df)
SSU_output
```

    ## Permutation test for adonis under reduced model
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = SSU_bray ~ Tank, data = SSU_bray_df)
    ##          Df SumOfSqs      R2      F Pr(>F)  
    ## Model     1  0.26498 0.08978 1.7754   0.09 .
    ## Residual 18  2.68658 0.91022                
    ## Total    19  2.95156 1.00000                
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

#### 5.6.1.3 Leray

``` r
Leray.nmds.ord <- ordinate(
  physeq = Leray_rare_RA, 
  method = "NMDS", 
  distance = "bray"
)
```

    ## Run 0 stress 0.09590672 
    ## Run 1 stress 0.1104535 
    ## Run 2 stress 0.09590671 
    ## ... New best solution
    ## ... Procrustes: rmse 0.0003710617  max resid 0.0008473788 
    ## ... Similar to previous best
    ## Run 3 stress 0.09590676 
    ## ... Procrustes: rmse 6.577153e-05  max resid 0.0001469696 
    ## ... Similar to previous best
    ## Run 4 stress 0.08541331 
    ## ... New best solution
    ## ... Procrustes: rmse 0.1652585  max resid 0.332535 
    ## Run 5 stress 0.08541331 
    ## ... New best solution
    ## ... Procrustes: rmse 0.0001669222  max resid 0.0004191893 
    ## ... Similar to previous best
    ## Run 6 stress 0.09590667 
    ## Run 7 stress 0.09590677 
    ## Run 8 stress 0.09590681 
    ## Run 9 stress 0.09590674 
    ## Run 10 stress 0.0959068 
    ## Run 11 stress 0.1124815 
    ## Run 12 stress 0.1104535 
    ## Run 13 stress 0.09590676 
    ## Run 14 stress 0.09590684 
    ## Run 15 stress 0.1104535 
    ## Run 16 stress 0.1104535 
    ## Run 17 stress 0.1104536 
    ## Run 18 stress 0.09590695 
    ## Run 19 stress 0.1104535 
    ## Run 20 stress 0.09590667 
    ## *** Best solution repeated 1 times

``` r
#Plot, color coding by Tank
Leray.nmds.tank <- plot_ordination(
  physeq = Leray_rare_RA,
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

##### 5.6.1.3.1 Run PERMANOVA

``` r
#Run PERMANOVA with Bray-Curtis dissimilarity

#F230
Leray_bray <- phyloseq::distance(Leray_rare_RA, method = "bray")
Leray_bray_df <- data.frame(sample_data(Leray_rare_RA))
set.seed(163984)  #reproducible bootstrap/permutation/ordination
Leray_output <- adonis2(Leray_bray ~ Tank, data = Leray_bray_df)
Leray_output
```

    ## Permutation test for adonis under reduced model
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = Leray_bray ~ Tank, data = Leray_bray_df)
    ##          Df SumOfSqs      R2      F Pr(>F)
    ## Model     1  0.15938 0.09033 1.2908   0.22
    ## Residual 13  1.60516 0.90967              
    ## Total    14  1.76455 1.00000

#### 5.6.1.4 Combine plots

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S1, panel b
# NMDS ordination (Bray-Curtis) showing tank differences for each marker.
# PERMANOVA results for these panels are in the preceding chunks; the COI
# tank difference is the one reported as significant in the Results.
# NOTE: now species-level assignments only (*_rare_sp); was OTU-based before.
# Output: R output/Combined_NMDS_tank_plots.svg
#========================================================================

combined_NMDS_tank_plot <- all18S.nmds.tank + SSU.nmds.tank + Leray.nmds.tank +  plot_layout(ncol = 4) + plot_layout(guides = 'collect')

ggsave(filename="R output/Combined_NMDS_tank_plots.svg", 
       plot=combined_NMDS_tank_plot, width=16, height=4, device=svg)
```

# 6 Community composition (ASVs from here down)

## 6.1 Phylum level plots

### 6.1.1 Edit Phylum names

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

#Replace Eukaryota_kingdom_phylum with Ochrophyta when Class = Raphidophyceae 
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Eukaryota_kingdom_phylum' &
                Class == 'Raphidophyceae', 
                          "Ochrophyta", as.character(Phylum)))

tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Metazoa Kingdom' &
                Class == 'Metazoa Kingdom', 
                          "Un. Animalia Phylum", as.character(Phylum)))

#Replace phylum level name with Heterokontophyta when class = Coscinodiscophytina, Coscinodiscophyceae, or Mediophyceae
tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Coscinodiscophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))

#If genus = Chaetoceros and Phylum = Diatomea, make Phylum Heterokontophyta
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))

#If class = Mediophyceae (no genus or species level assignment given) then Phylum should be Ochrophyta
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

#If phylum level = Diatomea with no lower level taxonomic assignment, 


#SSU replacements
tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'd__Eukaryota Kingdom' &
                Class == 'd__Eukaryota Kingdom', 
                          "Un. Eukaryota Phylum", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Animalia' &
                Species == 'Anthopleura_elegantissima', 
                          "Cnidaria", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Nematozoa Phylum', 
                          "Nematoda", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Lophophorata' &
                Class == 'Phoroniformea', 
                          "Phoronida", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Protalveolata' &
                Class == 'Syndiniales', 
                          "Myzozoa", as.character(Phylum)))

#all18S replacements
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Chromadorea', 
                          "Nematoda", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Tunicata' &
                Class == 'Ascidiacea', 
                          "Chordata", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))

tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Species == 'Ditylum_brightwellii', 
                          "Heterokontophyta", as.character(Phylum)))


#Double check the taxonomy tables
View(tax_table(all18S_rare))
View(tax_table(SSU_rare))
View(tax_table(Leray_rare))
```

### 6.1.2 Create a manual color scale function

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

#### 6.1.2.1 Color scale function for bar plots containing only taxa with overall abundance \>1%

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

### 6.1.3 Group by tank and sample number

#### 6.1.3.1 All 18S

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

    ## Warning: The `size` argument of `element_line()` is deprecated as of ggplot2 3.4.0.
    ## ℹ Please use the `linewidth` argument instead.
    ## This warning is displayed once per session.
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

#### 6.1.3.2 SSU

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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
```

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

``` r
print(SSU_SeqR_tank_phylum_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/SSUSeqR_phylum_tank_bar.svg", 
       plot=SSU_SeqR_tank_phylum_bar, width=6, height=5, device=svg)
```

#### 6.1.3.3 Leray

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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
```

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

``` r
print(Leray_SeqR_tank_phylum_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/LeraySeqR_phylum_tank_bar.svg", 
       plot=Leray_SeqR_tank_phylum_bar, width=6, height=5, device=svg)
```

#### 6.1.3.4 Combine plots

Combining using patchwork.

``` r
combined_community_plot <- (all18SSeqR_tank_phylum_bar + SSU_SeqR_tank_phylum_bar + Leray_SeqR_tank_phylum_bar) + plot_layout(guides = "collect") & theme(legend.position = 'bottom')

ggsave(filename="R output/Combined_phylum_tank_bar_morethan1.svg", 
       plot=combined_community_plot, width=12, height=8, device=svg)
```

### 6.1.4 Group by tank and sample number with taxa = \<1% grouped together

#### 6.1.4.1 Create new color scale function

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

#### 6.1.4.2 All 18S

``` r
#Trying to group taxa that are <1% together
all18SSeqR_phylum_tank_1percentgrouped <- all18S_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Abundance = sum(Abundance, na.rm = TRUE), 
                   .groups = "drop") %>%
  #Relabel phyla below 1% relative abundance, then re-sum within the new labels
  #(samples already sum to 1 after transform_sample_counts, so no totalSum needed)
  mutate(Phylum = ifelse(Abundance < 0.01, "<1%", Phylum)) %>%
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(RelAb = sum(Abundance), 
                   .groups = "drop")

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
```

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

``` r
print(all18SSeqR_tank_phylum_bar_1percentgrouped)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all18S%20phylum%20bar%20chart%201%20percent%20grouped-1.png)<!-- -->

``` r
ggsave(filename="R output/all18SSeqR_phylum_tank_bar_1percentgrouped.svg", 
       plot=all18SSeqR_tank_phylum_bar_1percentgrouped, width=5, height=5, device=svg)
```

#### 6.1.4.3 SSU

``` r
#Trying to group taxa that are <1% together
SSU_SeqR_phylum_tank_1percentgrouped <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Abundance = sum(Abundance, na.rm = TRUE), 
                   .groups = "drop") %>%
  #Relabel phyla below 1% relative abundance, then re-sum within the new labels
  #(samples already sum to 1 after transform_sample_counts, so no totalSum needed)
  mutate(Phylum = ifelse(Abundance < 0.01, "<1%", Phylum)) %>%
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(RelAb = sum(Abundance), 
                   .groups = "drop")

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
```

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

``` r
print(SSU_SeqR_tank_phylum_bar_1percentgrouped)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/SSU%20phylum%20bar%20chart%201%20percent%20grouped-1.png)<!-- -->

``` r
ggsave(filename="R output/SSU_SeqR_phylum_tank_bar_1percentgrouped.svg", 
       plot=SSU_SeqR_tank_phylum_bar_1percentgrouped, width=5, height=5, device=svg)
```

#### 6.1.4.4 Leray

``` r
#Trying to group taxa that are <1% together
Leray_SeqR_phylum_tank_1percentgrouped <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Abundance = sum(Abundance, na.rm = TRUE), 
                   .groups = "drop") %>%
  #Relabel phyla below 1% relative abundance, then re-sum within the new labels
  #(samples already sum to 1 after transform_sample_counts, so no totalSum needed)
  mutate(Phylum = ifelse(Abundance < 0.01, "<1%", Phylum)) %>%
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(RelAb = sum(Abundance), 
                   .groups = "drop")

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
```

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

``` r
print(Leray_SeqR_tank_phylum_bar_1percentgrouped)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/Leray%20phylum%20bar%20chart%201%20percent%20grouped-1.png)<!-- -->

``` r
ggsave(filename="R output/Leray_SeqR_phylum_tank_bar_1percentgrouped.svg", 
       plot=Leray_SeqR_tank_phylum_bar_1percentgrouped, width=5, height=5, device=svg)
```

#### 6.1.4.5 Combine plots

``` r
#========================================================================
# MANUSCRIPT FIGURE 3
# Stacked barplot of phylum relative abundance per sample, faceted by tank
# and marker. Phyla below 1% relative abundance are pooled into the '<1%'
# category (NOTE: the submitted caption calls this category 'other' - see
# Reviewer 2's comment; caption and legend need to be made consistent).
# Output: R output/Combined_phylum_tank_bar_final.svg
#========================================================================

combined_community_plot_2 <- (
    all18SSeqR_tank_phylum_bar_1percentgrouped +
    SSU_SeqR_tank_phylum_bar_1percentgrouped +
    Leray_SeqR_tank_phylum_bar_1percentgrouped) + 
  plot_layout(guides = "collect") & theme(legend.position = 'right')

ggsave(filename="R output/Combined_phylum_tank_bar_final.svg", 
       plot=combined_community_plot_2, width=12, height=7, device=svg)
```

### 6.1.5 Average community composition for each marker

#### 6.1.5.1 Plot as a bar chart

##### 6.1.5.1.1 Create and combine dataframes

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

SSU_SeqR_phylum_avg <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)

Leray_SeqR_phylum_avg <- Leray_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)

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

##### 6.1.5.1.2 Plot combined markers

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
```

    ## Warning in geom_bar(stat = "identity", colour = "black", size = 0.3, position =
    ## "fill"): Ignoring unknown parameters: `size`

``` r
print(all_marker_phylum_avg_bar)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/all%20marker%20average%20phylum%20bar%20chart-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_bar.svg", 
       plot=all_marker_phylum_avg_bar, width=6, height=5, device=svg)
```

#### 6.1.5.2 Plot as a boxplot (rel. abund.)

Seeing if this will be easier to decipher than having so many colors on
one chart. Calculating relative abundance and plotting.

##### 6.1.5.2.1 Create and combine dataframes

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

##### 6.1.5.2.2 Plot combined markers

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S4
# Box plots of relative abundance for ALL phyla across the three markers,
# based on data rarefied at 14,156 reads. (Figure 4 shows the top 10 only.)
# NOTE: the submitted caption says '4 genomic loci' - should be 3, per
# Reviewer 2's comment.
# Output: R output/all_marker_phylum_avg_boxplot.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
print(combined_boxplot)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phyla%20boxplot-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_boxplot.svg", 
       plot=combined_boxplot, width=16, height=12, device=svg)
```

##### 6.1.5.2.3 Print all boxplot values

Print the 5 main boxplot values, where whisker endpoints are ymin and
ymax, box endpoints are lower and upper, and the median is middle.

``` r
boxplot_all_phyla_stats <- as.data.frame(layer_data(combined_boxplot))
boxplot_all_phyla_stats
```

    ##            ymin        lower       middle        upper         ymax
    ## 1  1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 2  7.064142e-05 4.556372e-03 9.677875e-03 1.674202e-02 3.249506e-02
    ## 3  2.966940e-03 6.887539e-03 8.971461e-03 1.112602e-02 1.638881e-02
    ## 4  2.825657e-04 6.499011e-03 1.631817e-02 2.205778e-02 4.210229e-02
    ## 5  5.084770e-01 6.859635e-01 7.947160e-01 8.851017e-01 9.785250e-01
    ## 6  1.887539e-01 2.657530e-01 3.095507e-01 4.271687e-01 6.691156e-01
    ## 7  3.146369e-01 5.844165e-01 7.369667e-01 8.535603e-01 9.947019e-01
    ## 8  1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 9  7.064142e-05 8.830178e-05 1.059621e-04 1.236225e-04 1.412828e-04
    ## 10 3.532071e-04 3.532071e-04 3.532071e-04 3.532071e-04 3.532071e-04
    ## 11 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 12 7.064142e-05 1.236225e-04 1.766036e-04 2.295846e-04 2.825657e-04
    ## 13 7.064142e-05 9.889799e-04 1.412828e-03 2.119243e-03 2.755016e-03
    ## 14 1.412828e-04 1.412828e-04 1.766036e-04 2.295846e-04 2.825657e-04
    ## 15 7.064142e-05 7.064142e-05 1.059621e-04 1.942639e-04 2.825657e-04
    ## 16 2.825657e-04 7.417350e-04 1.200904e-03 2.048601e-03 2.896298e-03
    ## 17 3.108223e-03 4.711783e-02 1.155694e-01 1.583074e-01 2.446313e-01
    ## 18 2.386267e-01 4.733682e-01 5.958604e-01 6.417420e-01 7.233682e-01
    ## 19 3.673354e-03 8.544080e-02 1.749082e-01 2.506888e-01 3.048177e-01
    ## 20 2.119243e-04 6.710935e-04 1.130263e-03 8.159084e-03 1.518791e-02
    ## 21 7.064142e-05 2.138669e-02 4.270274e-02 6.401879e-02 8.533484e-02
    ## 22 8.406329e-03 8.406329e-03 8.406329e-03 8.406329e-03 8.406329e-03
    ## 23 2.472450e-03 4.114863e-03 6.145804e-03 8.900819e-03 1.250353e-02
    ## 24 2.331167e-03 3.708675e-03 4.591693e-03 7.487991e-03 1.250353e-02
    ## 25 3.532071e-04 6.181125e-04 1.801356e-03 3.002261e-03 4.167844e-03
    ## 26 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 27 4.238485e-04 7.770557e-04 9.889799e-04 1.483470e-03 2.260526e-03
    ## 28 1.483470e-03 4.238485e-03 7.134784e-03 1.285674e-02 2.317039e-02
    ## 29 7.064142e-05 5.827917e-04 1.306866e-03 2.207545e-03 3.390788e-03
    ## 30 7.064142e-05 1.412828e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 31 1.412828e-04 1.589432e-04 2.825657e-04 3.532071e-04 3.532071e-04
    ## 32 1.412828e-04 3.532071e-04 5.651314e-04 6.534332e-04 9.889799e-04
    ## 33 2.825657e-04 8.123764e-04 9.889799e-04 1.518791e-03 2.119243e-03
    ## 34 7.064142e-05 1.412828e-04 2.119243e-04 2.825657e-04 3.532071e-04
    ## 35 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 36 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 37 9.889799e-04 2.119243e-03 5.510031e-03 1.504662e-02 2.790336e-02
    ## 38 7.064142e-05 1.236225e-04 1.766036e-04 4.415089e-04 9.183385e-04
    ## 39 2.825657e-04 2.060964e-02 4.602289e-02 1.428370e-01 2.914665e-01
    ## 40 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 41 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 42 3.814637e-03 7.629274e-03 1.200904e-02 2.076858e-02 3.426109e-02
    ## 43 5.510031e-03 1.257417e-02 1.497598e-02 1.988556e-02 3.044645e-02
    ## 44 2.119243e-04 6.534332e-03 1.116135e-02 1.373976e-02 2.288782e-02
    ## 45 7.064142e-05 3.532071e-04 4.944900e-04 7.240746e-04 1.059621e-03
    ## 46 7.064142e-05 2.825657e-04 5.651314e-04 6.357728e-04 1.059621e-03
    ## 47 7.064142e-05 1.412828e-04 2.825657e-04 3.532071e-04 4.238485e-04
    ## 48 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 49 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 50 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04 1.412828e-04
    ## 51 1.412828e-04 3.178864e-04 4.944900e-04 8.476971e-04 1.412828e-03
    ## 52 1.412828e-04 2.825657e-04 7.417350e-04 1.236225e-03 2.189884e-03
    ## 53 6.357728e-04 1.024301e-03 1.554111e-03 3.143543e-03 3.743995e-03
    ## 54 2.825657e-04 2.825657e-04 2.825657e-04 2.825657e-04 2.825657e-04
    ## 55 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05 7.064142e-05
    ## 56 1.412828e-04 4.944900e-04 1.236225e-03 2.101582e-03 3.532071e-03
    ## 57 7.064142e-05 6.004521e-04 1.977960e-03 3.037581e-03 4.309127e-03
    ## 58 1.829613e-02 3.712207e-02 5.552416e-02 9.836818e-02 1.460865e-01
    ## 59 7.064142e-03 2.447725e-02 2.684374e-02 3.853490e-02 5.022605e-02
    ## 60 5.651314e-04 5.651314e-04 5.651314e-04 5.651314e-04 5.651314e-04
    ## 61 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04 2.119243e-04
    ## 62 1.412828e-04 2.649053e-04 3.885278e-04 5.121503e-04 6.357728e-04
    ## 63 2.119243e-03 3.108223e-03 4.521051e-03 5.757276e-03 9.465951e-03
    ## 64 2.825657e-04 7.064142e-04 2.119243e-03 4.026561e-03 6.569652e-03
    ## 65 1.412828e-04 8.830178e-04 1.448149e-03 2.172224e-03 3.390788e-03
    ##        outliers   notchupper    notchlower x flipped_aes    fill            y
    ## 1               1.412828e-04  1.412828e-04 1       FALSE #009E73 1.412828e-04
    ## 2               1.409489e-02  5.260861e-03 1       FALSE #E69F00           NA
    ## 3  0.026702.... 1.070057e-02  7.242353e-03 2       FALSE #56B4E9           NA
    ## 4               2.181506e-02  1.082127e-02 3       FALSE #009E73           NA
    ## 5               8.668990e-01  7.225330e-01 1       FALSE #E69F00           NA
    ## 6               3.754009e-01  2.437005e-01 2       FALSE #56B4E9           NA
    ## 7               8.320548e-01  6.418785e-01 3       FALSE #009E73           NA
    ## 8               1.412828e-04  1.412828e-04 1       FALSE #56B4E9           NA
    ## 9               1.454234e-04  6.650082e-05 2       FALSE #009E73           NA
    ## 10              3.532071e-04  3.532071e-04 1       FALSE #56B4E9 3.532071e-04
    ## 11              7.064142e-05  7.064142e-05 1       FALSE #E69F00 7.064142e-05
    ## 12              2.949875e-04  5.821962e-05 1       FALSE #E69F00           NA
    ## 13              1.951272e-03  8.743849e-04 2       FALSE #56B4E9           NA
    ## 14              2.463620e-04  1.068452e-04 3       FALSE #009E73           NA
    ## 15              1.857026e-04  2.622164e-05 1       FALSE #E69F00           NA
    ## 16              2.393045e-03  8.763184e-06 2       FALSE #009E73           NA
    ## 17              1.558730e-01  7.526571e-02 1       FALSE #E69F00           NA
    ## 18              6.645492e-01  5.271716e-01 2       FALSE #56B4E9           NA
    ## 19              2.332901e-01  1.165263e-01 3       FALSE #009E73           NA
    ## 20              7.960909e-03 -5.700383e-03 1       FALSE #E69F00           NA
    ## 21              9.033255e-02 -4.927065e-03 2       FALSE #56B4E9           NA
    ## 22              8.406329e-03  8.406329e-03 3       FALSE #009E73           NA
    ## 23              8.036257e-03  4.255351e-03 1       FALSE #E69F00           NA
    ## 24 0.017165.... 6.133481e-03  3.049904e-03 2       FALSE #56B4E9           NA
    ## 25 0.007629.... 2.743095e-03  8.596178e-04 3       FALSE #009E73           NA
    ## 26              1.412828e-04  1.412828e-04 1       FALSE #009E73 1.412828e-04
    ## 27 0.003885.... 1.298540e-03  6.794199e-04 1       FALSE #E69F00           NA
    ## 28 0.039064.... 1.065064e-02  3.618931e-03 2       FALSE #56B4E9           NA
    ## 29 0.004662.... 1.911940e-03  7.017929e-04 3       FALSE #009E73           NA
    ## 30              2.763643e-04  1.474842e-04 1       FALSE #E69F00           NA
    ## 31 0.000847.... 4.078722e-04  1.572592e-04 2       FALSE #56B4E9           NA
    ## 32              7.328420e-04  3.974208e-04 1       FALSE #E69F00           NA
    ## 33              1.277165e-03  7.007952e-04 2       FALSE #56B4E9           NA
    ## 34              3.408044e-04  8.304416e-05 3       FALSE #009E73           NA
    ## 35              2.119243e-04  2.119243e-04 1       FALSE #56B4E9 2.119243e-04
    ## 36              2.119243e-04  2.119243e-04 2       FALSE #009E73 2.119243e-04
    ## 37              1.046388e-02  5.561775e-04 1       FALSE #E69F00           NA
    ## 38 0.001130.... 3.541795e-04 -9.723514e-07 2       FALSE #56B4E9           NA
    ## 39              8.920565e-02  2.840128e-03 3       FALSE #009E73           NA
    ## 40              7.064142e-05  7.064142e-05 1       FALSE #009E73 7.064142e-05
    ## 41              7.064142e-05  7.064142e-05 1       FALSE #E69F00 7.064142e-05
    ## 42              1.704411e-02  6.973978e-03 1       FALSE #E69F00           NA
    ## 43              1.795869e-02  1.199327e-02 2       FALSE #56B4E9           NA
    ## 44 0.026702.... 1.370701e-02  8.615677e-03 3       FALSE #009E73           NA
    ## 45              6.636451e-04  3.253348e-04 1       FALSE #E69F00           NA
    ## 46 0.002896.... 7.199114e-04  4.103514e-04 2       FALSE #56B4E9           NA
    ## 47 0.001342.... 3.941791e-04  1.709522e-04 3       FALSE #009E73           NA
    ## 48              7.064142e-05  7.064142e-05 1       FALSE #E69F00 7.064142e-05
    ## 49              1.412828e-04  1.412828e-04 2       FALSE #56B4E9 1.412828e-04
    ## 50              1.412828e-04  1.412828e-04 3       FALSE #009E73 1.412828e-04
    ## 51              8.108844e-04  1.780956e-04 1       FALSE #E69F00           NA
    ## 52              1.274463e-03  2.090072e-04 2       FALSE #56B4E9           NA
    ## 53              2.819689e-03  2.885338e-04 3       FALSE #009E73           NA
    ## 54              2.825657e-04  2.825657e-04 1       FALSE #56B4E9 2.825657e-04
    ## 55              7.064142e-05  7.064142e-05 2       FALSE #009E73 7.064142e-05
    ## 56 0.004521.... 1.914856e-03  5.575936e-04 1       FALSE #56B4E9           NA
    ## 57 0.011443.... 3.138979e-03  8.169410e-04 2       FALSE #009E73           NA
    ## 58              7.772446e-02  3.332386e-02 1       FALSE #E69F00           NA
    ## 59              3.257862e-02  2.110887e-02 2       FALSE #56B4E9           NA
    ## 60              5.651314e-04  5.651314e-04 3       FALSE #009E73           NA
    ## 61              2.119243e-04  2.119243e-04 1       FALSE #009E73 2.119243e-04
    ## 62              6.647570e-04  1.122986e-04 1       FALSE #56B4E9           NA
    ## 63 0.023241.... 5.601744e-03  3.440359e-03 1       FALSE #56B4E9           NA
    ## 64 0.012362.... 3.391544e-03  8.469415e-04 1       FALSE #009E73           NA
    ## 65              2.466622e-03  4.296765e-04 1       FALSE #56B4E9           NA
    ##    PANEL group   ymin_final   ymax_final  xmin  xmax order xid newx new_width
    ## 1      1     3 1.412828e-04 1.412828e-04 0.625 1.375     1   1    1      0.75
    ## 2      2     1 7.064142e-05 3.249506e-02 0.625 1.375     1   1    1      0.75
    ## 3      2     2 2.966940e-03 6.166996e-02 1.625 2.375     1   2    2      0.75
    ## 4      2     3 2.825657e-04 4.210229e-02 2.625 3.375     1   3    3      0.75
    ## 5      3     1 5.084770e-01 9.785250e-01 0.625 1.375     1   1    1      0.75
    ## 6      3     2 1.887539e-01 6.691156e-01 1.625 2.375     1   2    2      0.75
    ## 7      3     3 3.146369e-01 9.947019e-01 2.625 3.375     1   3    3      0.75
    ## 8      4     2 1.412828e-04 1.412828e-04 0.625 1.375     1   1    1      0.75
    ## 9      4     3 7.064142e-05 1.412828e-04 1.625 2.375     1   2    2      0.75
    ## 10     5     2 3.532071e-04 3.532071e-04 0.625 1.375     1   1    1      0.75
    ## 11     6     1 7.064142e-05 7.064142e-05 0.625 1.375     1   1    1      0.75
    ## 12     7     1 7.064142e-05 2.825657e-04 0.625 1.375     1   1    1      0.75
    ## 13     7     2 7.064142e-05 2.755016e-03 1.625 2.375     1   2    2      0.75
    ## 14     7     3 1.412828e-04 2.825657e-04 2.625 3.375     1   3    3      0.75
    ## 15     8     1 7.064142e-05 2.825657e-04 0.625 1.375     1   1    1      0.75
    ## 16     8     3 2.825657e-04 2.896298e-03 1.625 2.375     1   2    2      0.75
    ## 17     9     1 3.108223e-03 2.446313e-01 0.625 1.375     1   1    1      0.75
    ## 18     9     2 2.386267e-01 7.233682e-01 1.625 2.375     1   2    2      0.75
    ## 19     9     3 3.673354e-03 3.048177e-01 2.625 3.375     1   3    3      0.75
    ## 20    10     1 2.119243e-04 1.518791e-02 0.625 1.375     1   1    1      0.75
    ## 21    10     2 7.064142e-05 8.533484e-02 1.625 2.375     1   2    2      0.75
    ## 22    10     3 8.406329e-03 8.406329e-03 2.625 3.375     1   3    3      0.75
    ## 23    11     1 2.472450e-03 1.250353e-02 0.625 1.375     1   1    1      0.75
    ## 24    11     2 2.331167e-03 1.716587e-02 1.625 2.375     1   2    2      0.75
    ## 25    11     3 3.532071e-04 1.483470e-02 2.625 3.375     1   3    3      0.75
    ## 26    12     3 1.412828e-04 1.412828e-04 0.625 1.375     1   1    1      0.75
    ## 27    13     1 4.238485e-04 3.885278e-03 0.625 1.375     1   1    1      0.75
    ## 28    13     2 1.483470e-03 3.906471e-02 1.625 2.375     1   2    2      0.75
    ## 29    13     3 7.064142e-05 4.662334e-03 2.625 3.375     1   3    3      0.75
    ## 30    14     1 7.064142e-05 2.119243e-04 0.625 1.375     1   1    1      0.75
    ## 31    14     2 1.412828e-04 8.476971e-04 1.625 2.375     1   2    2      0.75
    ## 32    15     1 1.412828e-04 9.889799e-04 0.625 1.375     1   1    1      0.75
    ## 33    15     2 2.825657e-04 2.119243e-03 1.625 2.375     1   2    2      0.75
    ## 34    15     3 7.064142e-05 3.532071e-04 2.625 3.375     1   3    3      0.75
    ## 35    16     2 2.119243e-04 2.119243e-04 0.625 1.375     1   1    1      0.75
    ## 36    16     3 2.119243e-04 2.119243e-04 1.625 2.375     1   2    2      0.75
    ## 37    17     1 9.889799e-04 2.790336e-02 0.625 1.375     1   1    1      0.75
    ## 38    17     2 7.064142e-05 1.130263e-03 1.625 2.375     1   2    2      0.75
    ## 39    17     3 2.825657e-04 2.914665e-01 2.625 3.375     1   3    3      0.75
    ## 40    18     3 7.064142e-05 7.064142e-05 0.625 1.375     1   1    1      0.75
    ## 41    19     1 7.064142e-05 7.064142e-05 0.625 1.375     1   1    1      0.75
    ## 42    20     1 3.814637e-03 3.426109e-02 0.625 1.375     1   1    1      0.75
    ## 43    20     2 5.510031e-03 3.044645e-02 1.625 2.375     1   2    2      0.75
    ## 44    20     3 2.119243e-04 2.670246e-02 2.625 3.375     1   3    3      0.75
    ## 45    21     1 7.064142e-05 1.059621e-03 0.625 1.375     1   1    1      0.75
    ## 46    21     2 7.064142e-05 2.896298e-03 1.625 2.375     1   2    2      0.75
    ## 47    21     3 7.064142e-05 1.342187e-03 2.625 3.375     1   3    3      0.75
    ## 48    22     1 7.064142e-05 7.064142e-05 0.625 1.375     1   1    1      0.75
    ## 49    22     2 1.412828e-04 1.412828e-04 1.625 2.375     1   2    2      0.75
    ## 50    22     3 1.412828e-04 1.412828e-04 2.625 3.375     1   3    3      0.75
    ## 51    23     1 1.412828e-04 1.412828e-03 0.625 1.375     1   1    1      0.75
    ## 52    23     2 1.412828e-04 2.189884e-03 1.625 2.375     1   2    2      0.75
    ## 53    23     3 6.357728e-04 3.743995e-03 2.625 3.375     1   3    3      0.75
    ## 54    24     2 2.825657e-04 2.825657e-04 0.625 1.375     1   1    1      0.75
    ## 55    24     3 7.064142e-05 7.064142e-05 1.625 2.375     1   2    2      0.75
    ## 56    25     2 1.412828e-04 4.591693e-03 0.625 1.375     1   1    1      0.75
    ## 57    25     3 7.064142e-05 1.144391e-02 1.625 2.375     1   2    2      0.75
    ## 58    26     1 1.829613e-02 1.460865e-01 0.625 1.375     1   1    1      0.75
    ## 59    26     2 7.064142e-03 5.022605e-02 1.625 2.375     1   2    2      0.75
    ## 60    26     3 5.651314e-04 5.651314e-04 2.625 3.375     1   3    3      0.75
    ## 61    27     3 2.119243e-04 2.119243e-04 0.625 1.375     1   1    1      0.75
    ## 62    28     2 1.412828e-04 6.357728e-04 0.625 1.375     1   1    1      0.75
    ## 63    29     2 2.119243e-03 2.324103e-02 0.625 1.375     1   1    1      0.75
    ## 64    30     3 2.825657e-04 1.236225e-02 0.625 1.375     1   1    1      0.75
    ## 65    31     2 1.412828e-04 3.390788e-03 0.625 1.375     1   1    1      0.75
    ##    weight    colour size alpha shape linetype linewidth width
    ## 1       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 2       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 3       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 4       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 5       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 6       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 7       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 8       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 9       1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 10      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 11      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 12      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 13      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 14      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 15      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 16      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 17      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 18      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 19      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 20      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 21      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 22      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 23      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 24      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 25      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 26      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 27      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 28      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 29      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 30      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 31      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 32      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 33      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 34      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 35      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 36      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 37      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 38      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 39      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 40      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 41      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 42      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 43      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 44      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 45      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 46      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 47      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 48      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 49      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 50      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 51      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 52      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 53      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 54      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 55      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 56      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 57      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 58      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 59      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 60      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 61      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 62      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 63      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 64      1 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 65      1 #333333FF  1.5    NA    19        1       0.5   0.9

##### 6.1.5.2.4 Only plot top 10

Not including unassigned

``` r
#========================================================================
# MANUSCRIPT FIGURE 4
# Box plots of relative abundance for the 10 most abundant phyla, compared
# across the three markers, based on data rarefied at 14,156 reads.
# Output: R output/all_marker_phylum_avg_boxplot_top10.svg
#========================================================================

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
print(combined_boxplot_top_phyla)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phyla%20boxplot%20top%20taxa-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_boxplot_top10.svg", 
       plot=combined_boxplot_top_phyla, width=12, height=8, device=svg)
```

##### 6.1.5.2.5 Print boxplot values

Print the 5 main boxplot values, where whisker endpoints are ymin and
ymax, box endpoints are lower and upper, and the median is middle.

``` r
boxplot_top_phyla_stats <- as.data.frame(layer_data(combined_boxplot_top_phyla))
boxplot_top_phyla_stats
```

    ##            ymin        lower       middle        upper         ymax
    ## 1  7.064142e-05 0.0045563719 0.0096778751 0.0167420175 0.0324950551
    ## 2  2.825657e-04 0.0064990110 0.0163181690 0.0220577847 0.0421022888
    ## 3  2.966940e-03 0.0068875389 0.0089714609 0.0111260243 0.0163888104
    ## 4  5.084770e-01 0.6859635490 0.7947160215 0.8851017237 0.9785250071
    ## 5  3.146369e-01 0.5844165018 0.7369666572 0.8535603278 0.9947018932
    ## 6  1.887539e-01 0.2657530376 0.3095507205 0.4271686917 0.6691155694
    ## 7  3.108223e-03 0.0471178299 0.1155693699 0.1583074315 0.2446312518
    ## 8  3.673354e-03 0.0854408025 0.1749081661 0.2506887539 0.3048177451
    ## 9  2.386267e-01 0.4733681831 0.5958604125 0.6417420175 0.7233681831
    ## 10 2.119243e-04 0.0006710935 0.0011302628 0.0081590845 0.0151879062
    ## 11 8.406329e-03 0.0084063295 0.0084063295 0.0084063295 0.0084063295
    ## 12 7.064142e-05 0.0213866912 0.0427027409 0.0640187906 0.0853348404
    ## 13 2.472450e-03 0.0041148630 0.0061458039 0.0089008194 0.0125035321
    ## 14 3.532071e-04 0.0006181125 0.0018013563 0.0030022605 0.0041678440
    ## 15 2.331167e-03 0.0037086748 0.0045916926 0.0074879910 0.0125035321
    ## 16 4.238485e-04 0.0007770557 0.0009889799 0.0014834699 0.0022605256
    ## 17 7.064142e-05 0.0005827917 0.0013068663 0.0022075445 0.0033907884
    ## 18 1.483470e-03 0.0042384854 0.0071347838 0.0128567392 0.0231703871
    ## 19 9.889799e-04 0.0021192427 0.0055100311 0.0150466233 0.0279033625
    ## 20 2.825657e-04 0.0206096355 0.0460228878 0.1428369596 0.2914665160
    ## 21 7.064142e-05 0.0001236225 0.0001766036 0.0004415089 0.0009183385
    ## 22 3.814637e-03 0.0076292738 0.0120090421 0.0207685787 0.0342610907
    ## 23 2.119243e-04 0.0065343317 0.0111613450 0.0137397570 0.0228878214
    ## 24 5.510031e-03 0.0125741735 0.0149759819 0.0198855609 0.0304464538
    ## 25 7.064142e-05 0.0006004521 0.0019779599 0.0030375812 0.0043091269
    ## 26 1.412828e-04 0.0004944900 0.0012362249 0.0021015824 0.0035320712
    ## 27 1.829613e-02 0.0371220684 0.0555241594 0.0983681831 0.1460864651
    ## 28 5.651314e-04 0.0005651314 0.0005651314 0.0005651314 0.0005651314
    ## 29 7.064142e-03 0.0244772535 0.0268437412 0.0385348969 0.0502260526
    ##        outliers   notchupper    notchlower x flipped_aes    fill PANEL group
    ## 1               0.0140948897  5.260861e-03 1       FALSE #E69F00     1     1
    ## 2               0.0218150641  1.082127e-02 2       FALSE #009E73     1     2
    ## 3  0.026702.... 0.0107005690  7.242353e-03 3       FALSE #56B4E9     1     3
    ## 4               0.8668990016  7.225330e-01 1       FALSE #E69F00     2     1
    ## 5               0.8320548320  6.418785e-01 2       FALSE #009E73     2     2
    ## 6               0.3754009220  2.437005e-01 3       FALSE #56B4E9     2     3
    ## 7               0.1558730275  7.526571e-02 1       FALSE #E69F00     3     1
    ## 8               0.2332900592  1.165263e-01 2       FALSE #009E73     3     2
    ## 9               0.6645492332  5.271716e-01 3       FALSE #56B4E9     3     3
    ## 10              0.0079609087 -5.700383e-03 1       FALSE #E69F00     4     1
    ## 11              0.0084063295  8.406329e-03 2       FALSE #009E73     4     2
    ## 12              0.0903325466 -4.927065e-03 3       FALSE #56B4E9     4     3
    ## 13              0.0080362567  4.255351e-03 1       FALSE #E69F00     5     1
    ## 14 0.007629.... 0.0027430948  8.596178e-04 2       FALSE #009E73     5     2
    ## 15 0.017165.... 0.0061334807  3.049904e-03 3       FALSE #56B4E9     5     3
    ## 16 0.003885.... 0.0012985400  6.794199e-04 1       FALSE #E69F00     6     1
    ## 17 0.004662.... 0.0019119398  7.017929e-04 2       FALSE #009E73     6     2
    ## 18 0.039064.... 0.0106506370  3.618931e-03 3       FALSE #56B4E9     6     3
    ## 19              0.0104638846  5.561775e-04 1       FALSE #E69F00     7     1
    ## 20              0.0892056475  2.840128e-03 2       FALSE #009E73     7     2
    ## 21 0.001130.... 0.0003541795 -9.723514e-07 3       FALSE #56B4E9     7     3
    ## 22              0.0170441063  6.973978e-03 1       FALSE #E69F00     8     1
    ## 23 0.026702.... 0.0137070127  8.615677e-03 2       FALSE #009E73     8     2
    ## 24              0.0179586934  1.199327e-02 3       FALSE #56B4E9     8     3
    ## 25 0.011443.... 0.0031389788  8.169410e-04 1       FALSE #009E73     9     2
    ## 26 0.004521.... 0.0019148563  5.575936e-04 2       FALSE #56B4E9     9     3
    ## 27              0.0777244587  3.332386e-02 1       FALSE #E69F00    10     1
    ## 28              0.0005651314  5.651314e-04 2       FALSE #009E73    10     2
    ## 29              0.0325786165  2.110887e-02 3       FALSE #56B4E9    10     3
    ##      ymin_final   ymax_final  xmin  xmax order xid newx new_width weight
    ## 1  7.064142e-05 0.0324950551 0.625 1.375     1   1    1      0.75      1
    ## 2  2.825657e-04 0.0421022888 1.625 2.375     1   2    2      0.75      1
    ## 3  2.966940e-03 0.0616699633 2.625 3.375     1   3    3      0.75      1
    ## 4  5.084770e-01 0.9785250071 0.625 1.375     1   1    1      0.75      1
    ## 5  3.146369e-01 0.9947018932 1.625 2.375     1   2    2      0.75      1
    ## 6  1.887539e-01 0.6691155694 2.625 3.375     1   3    3      0.75      1
    ## 7  3.108223e-03 0.2446312518 0.625 1.375     1   1    1      0.75      1
    ## 8  3.673354e-03 0.3048177451 1.625 2.375     1   2    2      0.75      1
    ## 9  2.386267e-01 0.7233681831 2.625 3.375     1   3    3      0.75      1
    ## 10 2.119243e-04 0.0151879062 0.625 1.375     1   1    1      0.75      1
    ## 11 8.406329e-03 0.0084063295 1.625 2.375     1   2    2      0.75      1
    ## 12 7.064142e-05 0.0853348404 2.625 3.375     1   3    3      0.75      1
    ## 13 2.472450e-03 0.0125035321 0.625 1.375     1   1    1      0.75      1
    ## 14 3.532071e-04 0.0148346991 1.625 2.375     1   2    2      0.75      1
    ## 15 2.331167e-03 0.0171658661 2.625 3.375     1   3    3      0.75      1
    ## 16 4.238485e-04 0.0038852783 0.625 1.375     1   1    1      0.75      1
    ## 17 7.064142e-05 0.0046623340 1.625 2.375     1   2    2      0.75      1
    ## 18 1.483470e-03 0.0390647075 2.625 3.375     1   3    3      0.75      1
    ## 19 9.889799e-04 0.0279033625 0.625 1.375     1   1    1      0.75      1
    ## 20 2.825657e-04 0.2914665160 1.625 2.375     1   2    2      0.75      1
    ## 21 7.064142e-05 0.0011302628 2.625 3.375     1   3    3      0.75      1
    ## 22 3.814637e-03 0.0342610907 0.625 1.375     1   1    1      0.75      1
    ## 23 2.119243e-04 0.0267024583 1.625 2.375     1   2    2      0.75      1
    ## 24 5.510031e-03 0.0304464538 2.625 3.375     1   3    3      0.75      1
    ## 25 7.064142e-05 0.0114439107 0.625 1.375     1   1    1      0.75      1
    ## 26 1.412828e-04 0.0045916926 1.625 2.375     1   2    2      0.75      1
    ## 27 1.829613e-02 0.1460864651 0.625 1.375     1   1    1      0.75      1
    ## 28 5.651314e-04 0.0005651314 1.625 2.375     1   2    2      0.75      1
    ## 29 7.064142e-03 0.0502260526 2.625 3.375     1   3    3      0.75      1
    ##       colour size alpha shape linetype linewidth width
    ## 1  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 2  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 3  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 4  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 5  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 6  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 7  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 8  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 9  #333333FF  1.5    NA    19        1       0.5   0.9
    ## 10 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 11 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 12 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 13 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 14 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 15 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 16 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 17 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 18 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 19 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 20 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 21 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 22 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 23 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 24 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 25 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 26 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 27 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 28 #333333FF  1.5    NA    19        1       0.5   0.9
    ## 29 #333333FF  1.5    NA    19        1       0.5   0.9

##### 6.1.5.2.6 Print list of Phyla per marker

``` r
#Create a list of all the phyla per marker
marker_all_combined_sample_list_all <- marker_all_combined_sample %>%              group_by(Phylum, marker) %>%
  dplyr::summarize(Mean = 
                     mean(Mean, na.rm=TRUE)) %>% #Calculate average
  arrange(marker)
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Phylum and marker.
    ## ℹ Output is grouped by Phylum.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Phylum, marker))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

``` r
#Filter into seperate dataframes for each marker
marker_all18S_phyla <- marker_all_combined_sample_list_all %>% 
  filter(marker %in% c("all18S"))

marker_SSU_phyla <- marker_all_combined_sample_list_all %>% 
  filter(marker %in% c("SSU"))

marker_Leray_phyla <- marker_all_combined_sample_list_all %>% 
  filter(marker %in% c("Leray"))
```

#### 6.1.5.3 Calculate average relative abundance of each phylum per marker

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

SSU_SeqR_total_phylum_avg <- SSU_rare %>%
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at phylum level
  transform_sample_counts(function(x) {x/sum(x)}) %>% #Transform to rel. abundance
  psmelt() %>%                                        #Melt to long format
  group_by(Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)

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

#### 6.1.5.4 Plot as a boxplot (number of reads)

##### 6.1.5.4.1 Create and combine dataframes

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

##### 6.1.5.4.2 Plot combined markers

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
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic argument:
    ## • alpha = 0.1
    ## ℹ Did you misspell an argument name?

``` r
print(combined_boxplot_num)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/phyla%20boxplot%20num-1.png)<!-- -->

``` r
ggsave(filename="R output/all_marker_phylum_avg_boxplot_num.svg", 
       plot=combined_boxplot_num, width=16, height=12, device=svg)
```

# 7 Multi-set Intersection Analysis

## 7.1 Species level

### 7.1.1 Edit Species names

Edit the species names in the phyloseq object; we’ll be using the
correct species names here to search for NIS later.

``` r
#Use tax_mutate to edit the species level names
tax_table(all18S_rare) <- tax_table(all18S_rare) %>%
  tax_mutate(Species=gsub("_", " ", Species))

tax_table(SSU_rare) <- tax_table(SSU_rare) %>%
  tax_mutate(Species=gsub("_", " ", Species))

tax_table(Leray_rare) <- tax_table(Leray_rare) %>%
  tax_mutate(Species=gsub("_", " ", Species))

#Double check the taxonomy tables
View(tax_table(all18S_rare))
View(tax_table(SSU_rare))
View(tax_table(Leray_rare))
```

### 7.1.2 Make dataframes, edit to remove non-species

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom, Phylum, Class, Order, Family,
    ##   Genus, and Species.
    ## ℹ Output is grouped by Kingdom, Phylum, Class, Order, Family, and Genus.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum, Class, Order, Family, Genus,
    ##   Species))` for per-operation grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom, Phylum, Class, Order, Family,
    ##   Genus, and Species.
    ## ℹ Output is grouped by Kingdom, Phylum, Class, Order, Family, and Genus.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum, Class, Order, Family, Genus,
    ##   Species))` for per-operation grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom, Phylum, Class, Order, Family,
    ##   Genus, and Species.
    ## ℹ Output is grouped by Kingdom, Phylum, Class, Order, Family, and Genus.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum, Class, Order, Family, Genus,
    ##   Species))` for per-operation grouping (`?dplyr::dplyr_by`) instead.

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

### 7.1.3 Verify the species-level filter

The rule-based filter used earlier (`is_species_label`, in the
“Species-level subsets” section) should select exactly the same species
names as the hard-coded exclusion lists above. This chunk checks that;
if it reports a mismatch, update whichever of the two is out of date
before interpreting Figures S1-S3 or Tables S1-S2.

``` r
check_species_filter <- function(ps, sp_only, marker) {
  a <- sort(unique(gsub("_", " ", as.character(tax_table(ps)[, "Species"]))))
  b <- sort(unique(as.character(sp_only)))
  cat(marker, "- rule:", length(a), " lists:", length(b),
      " identical:", identical(a, b), "\n")
  if (!identical(a, b)) {
    if (length(setdiff(a, b))) cat("    only via rule :", setdiff(a, b), "\n")
    if (length(setdiff(b, a))) cat("    only via lists:", setdiff(b, a), "\n")
  }
}

check_species_filter(all18S_rare_sp, taxa_all18S_sp_only$Species, "all18S")
```

    ## all18S - rule: 41  lists: 41  identical: TRUE

``` r
check_species_filter(SSU_rare_sp,    taxa_SSU_sp_only$Species,    "SSU")
```

    ## SSU - rule: 61  lists: 61  identical: TRUE

``` r
check_species_filter(Leray_rare_sp,  taxa_Leray_sp_only$Species,  "COI")
```

    ## COI - rule: 107  lists: 107  identical: TRUE

### 7.1.4 Using SuperExactTest

``` r
#========================================================================
# MANUSCRIPT FIGURE 2, panel D
# SuperExactTest intersection plot: overlap of SPECIES across the three
# markers. This is the source of the statement that only two species were
# detected by all three markers. Drawn with plot(res, ...) - not written by
# ggsave; exported manually (R output/Intersection_species.png).
#========================================================================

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

## 7.2 Phylum level

Don’t need to edit the Phylum-level names, as they were already edited
in the Community composition; make sure that that section is run before
this one.

### 7.2.1 Using SuperExactTest

``` r
#========================================================================
# MANUSCRIPT FIGURE 2, panel B
# SuperExactTest intersection plot: overlap of PHYLA across the three markers.
# Drawn with plot(res, ...) - not written by ggsave; exported manually
# (R output/Intersection_phylum.png).
#========================================================================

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom and Phylum.
    ## ℹ Output is grouped by Kingdom.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom and Phylum.
    ## ℹ Output is grouped by Kingdom.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom and Phylum.
    ## ℹ Output is grouped by Kingdom.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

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

# 8 Rarefaction curves - species level

## 8.1 Grouped markers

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
           c("VMT-57-01", "VMT-57-07", "VMT-58-01", "VMT-58-02", "VMT-58-08"))

SSU_rare_occurrance <- SSU_rare_occurrance %>%
  filter(!ID %in% 
           c("VMT-57-01", "VMT-57-07", "VMT-58-01", "VMT-58-02", "VMT-58-08", 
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


#The first entry of each column should be the total number of sampling units.
#Derived from the data rather than hard-coded so it cannot disagree with the
#samples actually retained above. This is 14: the samples sequenced for all
#three markers. It read 15 until the "VNT-57-07" typo in the exclusion lists
#above was corrected to "VMT-57-07" - that sample has no COI data, so it was
#being counted as a combined-marker sample while contributing 18S only.
Samples <- c(n_distinct(marker_combined_rare_final_clean$ID))
marker_number <- data.frame(Samples)

cat("samples in the combined species-level analysis:", Samples, "\n")
```

    ## samples in the combined species-level analysis: 14

``` r
#Add to the dataframe; number of amplicons MUST be the first row
all_markers_rare_species_occ2 <- rbind(marker_number, 
                                       marker_combined_rare_final_clean_species[])


#For use in iNEXT, dataframes must be combined into a list
#Step 1: Make each dataframe into a list
list_iNEXT_primers_combined <- list(all_markers_rare_species_occ2$Samples)%>%
  setNames(c("Combined markers"))


#Create iNEXT object
set.seed(163984)  #reproducible bootstrap/permutation/ordination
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
#========================================================================
# MANUSCRIPT FIGURE 1, panels C-D (submitted version: panels E and F)
# Species-level accumulation and sample-coverage curves with the three
# markers combined, over the 14 samples sequenced for all three markers.
# Output: R output/Combined_rarecurve_Species_grouped.png
#========================================================================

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

### 8.1.1 Combined R+E curves across markers (OTU level)

The OTU counterpart of Figure 1C, D: all three markers pooled into a
single assemblage. Reported as Figure S5 panels C and D.

This runs on the same samples as the species-level combined analysis
above. The sample set is taken from `marker_combined_rare_final_clean`
rather than by repeating the exclusion lists, so the two figures cannot
drift apart - if that analysis’s sample set changes, this one follows.

Pooled OTU counts index the molecular lineages recovered by the
three-marker assay. They are not a taxon count: the same organism can
contribute one OTU per marker, so the pooled total exceeds the number of
organisms present.

``` r
#========================================================================
# SUPPLEMENTARY FIGURE S5, panels C-D
# OTU richness (C) and sample coverage (D) with the three markers pooled,
# the OTU counterpart of Figure 1C-D.
# Output: R output/FigS5_OTU_rarecurve_combined.svg
#========================================================================

set.seed(163984)  #reproducible bootstrap CIs

#Relabel the COI sample IDs to the 18S form (VMT57-02-80 -> VMT-57-02), the
#same mapping Leray_rare2 applies for the species-level combined analysis
Leray_rare_OTU2 <- Leray_rare_OTU
sample_data(Leray_rare_OTU2)$ID <- sub(
  "^VMT([0-9]+)-([0-9]+)-80$", "VMT-\\1-\\2",
  as.character(sample_data(Leray_rare_OTU2)$ID))

#One row per sample per present OTU, with the marker prepended so OTUs from
#different gene regions can never be conflated
otu_long <- function(ps, marker) {
  ps %>%
    psmelt() %>%
    group_by(ID, OTU) %>%
    dplyr::summarize(Mean = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
    dplyr::filter(Mean > 0) %>%
    transmute(ID  = as.character(ID),
              OTU = paste(marker, OTU, sep = "_"))
}

otu_combined <- bind_rows(
  otu_long(all18S_rare_OTU, "all18S"),
  otu_long(SSU_rare_OTU,    "SSU"),
  otu_long(Leray_rare_OTU2, "COI")) %>%
  dplyr::filter(ID %in% unique(as.character(marker_combined_rare_final_clean$ID))) %>%
  distinct(ID, OTU)

#Derived from the data, not hard-coded, so it cannot disagree with the samples
#actually used
n_samples_combined_otu <- n_distinct(otu_combined$ID)
cat("samples in the combined OTU analysis:", n_samples_combined_otu, "\n")
```

    ## samples in the combined OTU analysis: 14

``` r
cat("distinct marker-OTU combinations:", n_distinct(otu_combined$OTU), "\n")
```

    ## distinct marker-OTU combinations: 1046

``` r
otu_combined_freq <- otu_combined %>%
  dplyr::count(OTU, name = "Samples") %>%
  pull(Samples)

iNEXT_otu_combined <- list(
  "Combined markers" = c(n_samples_combined_otu, otu_combined_freq))

otu_markers.out.inc <- iNEXT(iNEXT_otu_combined, q = 0,
                             datatype = "incidence_freq", endpoint = 50)

#Same grey as the species-level combined panels
otu_marker_cols <- c("Combined markers" = "#999999")

#Panel C: pooled OTU richness. Legend sits on panel D.
otu_marker_rarecurve <- ggiNEXT(otu_markers.out.inc, type = 1,
                                color.var = "Assemblage") +
  scale_colour_manual(values = otu_marker_cols) +
  scale_fill_manual(values = otu_marker_cols) +
  otu_curve_theme +
  labs(y = "OTU richness") +
  theme(legend.position = "none")
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
#Panel D: sample coverage
otu_marker_cov_rarecurve <- ggiNEXT(otu_markers.out.inc, type = 2,
                                    color.var = "Assemblage") +
  scale_colour_manual(values = otu_marker_cols) +
  scale_fill_manual(values = otu_marker_cols) +
  otu_curve_theme
```

    ## Scale for colour is already present.
    ## Adding another scale for colour, which will replace the existing scale.
    ## Scale for fill is already present.
    ## Adding another scale for fill, which will replace the existing scale.

``` r
print(otu_marker_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/OTU%20combined%20markers%20curve-1.png)<!-- -->

``` r
print(otu_marker_cov_rarecurve)
```

![](QIIME2-multi-locus-analysis-R_files/figure-gfm/OTU%20combined%20markers%20curve-2.png)<!-- -->

``` r
otu_combined_combo <- otu_marker_rarecurve + otu_marker_cov_rarecurve

ggsave(filename = "R output/FigS5_OTU_rarecurve_combined.svg",
       plot = otu_combined_combo, width = 10, height = 4, device = svg)

#Asymptotic pooled OTU richness, for the supplementary text
otu_richness_combined <- otu_markers.out.inc$AsyEst %>%
  dplyr::filter(Diversity == "Species richness") %>%
  transmute(Assemblage = "Combined markers",
            Samples    = n_samples_combined_otu,
            Observed   = round(Observed, 0),
            Estimated  = round(Estimator, 0),
            LCL        = round(LCL, 0),
            UCL        = round(UCL, 0))

knitr::kable(otu_richness_combined,
             caption = "Pooled OTU richness across the three markers") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Pooled OTU richness across the three markers
</caption>

<thead>

<tr>

<th style="text-align:left;">

Assemblage
</th>

<th style="text-align:right;">

Samples
</th>

<th style="text-align:right;">

Observed
</th>

<th style="text-align:right;">

Estimated
</th>

<th style="text-align:right;">

LCL
</th>

<th style="text-align:right;">

UCL
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

Combined markers
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

1046
</td>

<td style="text-align:right;">

1349
</td>

<td style="text-align:right;">

1269
</td>

<td style="text-align:right;">

1429
</td>

</tr>

</tbody>

</table>

``` r
#Coverage reached at the full number of samples, and at n = 1-5
otu_combined_coverage <- purrr::map_dfr(
  c(1:5, n_samples_combined_otu), function(n) {
    estimateD(iNEXT_otu_combined, datatype = "incidence_freq",
              base = "size", level = n, conf = 0.95) %>%
      dplyr::filter(Order.q == 0) %>%
      transmute(Samples = n, Percent = round(SC * 100), Richness = round(qD, 1))
  })

knitr::kable(otu_combined_coverage,
             caption = "Pooled OTU coverage at n = 1-5 and at the full sample size") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Pooled OTU coverage at n = 1-5 and at the full sample size
</caption>

<thead>

<tr>

<th style="text-align:right;">

Samples
</th>

<th style="text-align:right;">

Percent
</th>

<th style="text-align:right;">

Richness
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

44
</td>

<td style="text-align:right;">

220.5
</td>

</tr>

<tr>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

54
</td>

<td style="text-align:right;">

343.8
</td>

</tr>

<tr>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

61
</td>

<td style="text-align:right;">

444.4
</td>

</tr>

<tr>

<td style="text-align:right;">

4
</td>

<td style="text-align:right;">

65
</td>

<td style="text-align:right;">

531.3
</td>

</tr>

<tr>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

69
</td>

<td style="text-align:right;">

608.3
</td>

</tr>

<tr>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

87
</td>

<td style="text-align:right;">

1046.0
</td>

</tr>

</tbody>

</table>

``` r
write.csv(otu_richness_combined, "R output/otu_richness_combined.csv",  row.names = FALSE)
write.csv(otu_combined_coverage, "R output/otu_coverage_combined.csv",  row.names = FALSE)
```

### 8.1.2 Print sample coverage values

``` r
species_cov_rarecurve_values <- as.data.frame(marker_cov_rarecurve$data)
species_cov_rarecurve_values
```

    ##     datatype plottype       Assemblage        Method Order.q  x         y
    ## 1  incidence        2 Combined markers   Rarefaction       0  1 0.5663680
    ## 2  incidence        2 Combined markers   Rarefaction       0  2 0.6975595
    ## 3  incidence        2 Combined markers   Rarefaction       0  3 0.7638760
    ## 4  incidence        2 Combined markers   Rarefaction       0  4 0.8047856
    ## 5  incidence        2 Combined markers   Rarefaction       0  5 0.8321585
    ## 6  incidence        2 Combined markers   Rarefaction       0  6 0.8516420
    ## 7  incidence        2 Combined markers   Rarefaction       0  7 0.8662287
    ## 8  incidence        2 Combined markers   Rarefaction       0  8 0.8775927
    ## 9  incidence        2 Combined markers   Rarefaction       0  9 0.8867170
    ## 10 incidence        2 Combined markers   Rarefaction       0 10 0.8942109
    ## 11 incidence        2 Combined markers   Rarefaction       0 11 0.9004737
    ## 12 incidence        2 Combined markers   Rarefaction       0 12 0.9057770
    ## 13 incidence        2 Combined markers   Rarefaction       0 13 0.9103079
    ## 14 incidence        2 Combined markers   Rarefaction       0 14 0.9146210
    ## 15 incidence        2 Combined markers Extrapolation       0 15 0.9187266
    ## 16 incidence        2 Combined markers Extrapolation       0 16 0.9226348
    ## 17 incidence        2 Combined markers Extrapolation       0 18 0.9298965
    ## 18 incidence        2 Combined markers Extrapolation       0 20 0.9364766
    ## 19 incidence        2 Combined markers Extrapolation       0 22 0.9424391
    ## 20 incidence        2 Combined markers Extrapolation       0 24 0.9478419
    ## 21 incidence        2 Combined markers Extrapolation       0 26 0.9527376
    ## 22 incidence        2 Combined markers Extrapolation       0 27 0.9550103
    ## 23 incidence        2 Combined markers Extrapolation       0 29 0.9592331
    ## 24 incidence        2 Combined markers Extrapolation       0 31 0.9630596
    ## 25 incidence        2 Combined markers Extrapolation       0 33 0.9665269
    ## 26 incidence        2 Combined markers Extrapolation       0 35 0.9696688
    ## 27 incidence        2 Combined markers Extrapolation       0 37 0.9725158
    ## 28 incidence        2 Combined markers Extrapolation       0 38 0.9738374
    ## 29 incidence        2 Combined markers Extrapolation       0 40 0.9762931
    ## 30 incidence        2 Combined markers Extrapolation       0 42 0.9785183
    ## 31 incidence        2 Combined markers Extrapolation       0 44 0.9805346
    ## 32 incidence        2 Combined markers Extrapolation       0 46 0.9823617
    ## 33 incidence        2 Combined markers Extrapolation       0 48 0.9840173
    ## 34 incidence        2 Combined markers Extrapolation       0 50 0.9855174
    ##        y.lwr     y.upr            shape              col           lty
    ## 1  0.5396832 0.5930529 Combined markers Combined markers   Rarefaction
    ## 2  0.6723838 0.7227351 Combined markers Combined markers   Rarefaction
    ## 3  0.7398648 0.7878872 Combined markers Combined markers   Rarefaction
    ## 4  0.7821932 0.8273779 Combined markers Combined markers   Rarefaction
    ## 5  0.8111171 0.8531999 Combined markers Combined markers   Rarefaction
    ## 6  0.8320822 0.8712018 Combined markers Combined markers   Rarefaction
    ## 7  0.8479316 0.8845259 Combined markers Combined markers   Rarefaction
    ## 8  0.8602541 0.8949314 Combined markers Combined markers   Rarefaction
    ## 9  0.8699899 0.9034442 Combined markers Combined markers   Rarefaction
    ## 10 0.8777353 0.9106864 Combined markers Combined markers   Rarefaction
    ## 11 0.8839043 0.9170431 Combined markers Combined markers   Rarefaction
    ## 12 0.8888110 0.9227430 Combined markers Combined markers   Rarefaction
    ## 13 0.8927100 0.9279058 Combined markers Combined markers   Rarefaction
    ## 14 0.8963670 0.9328749 Combined markers Combined markers   Rarefaction
    ## 15 0.8998541 0.9375992 Combined markers Combined markers Extrapolation
    ## 16 0.9032147 0.9420550 Combined markers Combined markers Extrapolation
    ## 17 0.9096479 0.9501452 Combined markers Combined markers Extrapolation
    ## 18 0.9157631 0.9571901 Combined markers Combined markers Extrapolation
    ## 19 0.9215851 0.9632931 Combined markers Combined markers Extrapolation
    ## 20 0.9271149 0.9685689 Combined markers Combined markers Extrapolation
    ## 21 0.9323488 0.9731263 Combined markers Combined markers Extrapolation
    ## 22 0.9348540 0.9751667 Combined markers Combined markers Extrapolation
    ## 23 0.9396405 0.9788258 Combined markers Combined markers Extrapolation
    ## 24 0.9441316 0.9819876 Combined markers Combined markers Extrapolation
    ## 25 0.9483333 0.9847206 Combined markers Combined markers Extrapolation
    ## 26 0.9522543 0.9870833 Combined markers Combined markers Extrapolation
    ## 27 0.9559056 0.9891259 Combined markers Combined markers Extrapolation
    ## 28 0.9576339 0.9900409 Combined markers Combined markers Extrapolation
    ## 29 0.9609038 0.9916824 Combined markers Combined markers Extrapolation
    ## 30 0.9639360 0.9931005 Combined markers Combined markers Extrapolation
    ## 31 0.9667443 0.9943249 Combined markers Combined markers Extrapolation
    ## 32 0.9693423 0.9953810 Combined markers Combined markers Extrapolation
    ## 33 0.9717435 0.9962910 Combined markers Combined markers Extrapolation
    ## 34 0.9739611 0.9970738 Combined markers Combined markers Extrapolation

### 8.1.3 Point estimation function

``` r
set.seed(163984)  #reproducible bootstrap CIs

#estimate number of samples needed to achieve  50% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.50, conf = 0.95)
```

    ##         Assemblage t      Method Order.q       SC       qD  qD.LCL   qD.UCL
    ## 1 Combined markers 1 Rarefaction       0 0.566368 53.35714 50.9139 55.80039
    ## 2 Combined markers 1 Rarefaction       1 0.566368 53.35714 50.9139 55.80039
    ## 3 Combined markers 1 Rarefaction       2 0.566368 53.35714 50.9139 55.80039

``` r
#estimate number of samples needed to achieve 90% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.90, conf = 0.95)
```

    ##         Assemblage        t      Method Order.q        SC        qD    qD.LCL
    ## 1 Combined markers 10.92435 Rarefaction       0 0.8999999 157.44935 138.80749
    ## 2 Combined markers 10.92435 Rarefaction       1 0.8999999 110.39839 102.93859
    ## 3 Combined markers 10.92435 Rarefaction       2 0.8999999  88.03566  83.69454
    ##      qD.UCL
    ## 1 176.09121
    ## 2 117.85820
    ## 3  92.37678

``` r
#estimate number of samples needed to achieve 95% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.95, conf = 0.95)
```

    ##         Assemblage        t        Method Order.q   SC        qD    qD.LCL
    ## 1 Combined markers 24.85745 Extrapolation       0 0.95 212.25609 181.60497
    ## 2 Combined markers 24.85745 Extrapolation       1 0.95 123.41237 113.65918
    ## 3 Combined markers 24.85745 Extrapolation       2 0.95  91.39427  86.12616
    ##      qD.UCL
    ## 1 242.90720
    ## 2 133.16556
    ## 3  96.66238

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 0.99, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##         Assemblage        t        Method Order.q   SC        qD   qD.LCL
    ## 1 Combined markers 57.51511 Extrapolation       0 0.99 256.63953 206.5034
    ## 2 Combined markers 57.51511 Extrapolation       1 0.99 132.27082 123.3477
    ## 3 Combined markers 57.51511 Extrapolation       2 0.99  92.97168  89.2900
    ##      qD.UCL
    ## 1 306.77569
    ## 2 141.19395
    ## 3  96.65336

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "coverage", level = 1.0, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##         Assemblage   t        Method Order.q SC        qD    qD.LCL   qD.UCL
    ## 1 Combined markers Inf Extrapolation       0  1 267.73539 227.20505 308.2657
    ## 2 Combined markers Inf Extrapolation       1  1 133.88777 123.20974 144.5658
    ## 3 Combined markers Inf Extrapolation       2  1  94.20931  87.50886 100.9098

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 1, conf = 0.95)
```

    ##         Assemblage t      Method Order.q       SC       qD   qD.LCL   qD.UCL
    ## 1 Combined markers 1 Rarefaction       0 0.566368 53.35714 51.03747 55.67682
    ## 2 Combined markers 1 Rarefaction       1 0.566368 53.35714 51.03747 55.67682
    ## 3 Combined markers 1 Rarefaction       2 0.566368 53.35714 51.03747 55.67682

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 2, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1 Combined markers 2 Rarefaction       0 0.6975595 76.49451 72.58557 80.40344
    ## 2 Combined markers 2 Rarefaction       1 0.6975595 72.06573 68.39584 75.73562
    ## 3 Combined markers 2 Rarefaction       2 0.6975595 68.12849 64.71316 71.54381

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 3, conf = 0.95)
```

    ##         Assemblage t      Method Order.q       SC       qD   qD.LCL   qD.UCL
    ## 1 Combined markers 3 Rarefaction       0 0.763876 92.63187 88.11969 97.14404
    ## 2 Combined markers 3 Rarefaction       1 0.763876 82.73642 78.80930 86.66353
    ## 3 Combined markers 3 Rarefaction       2 0.763876 75.05449 71.61879 78.49020

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 4, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC        qD   qD.LCL    qD.UCL
    ## 1 Combined markers 4 Rarefaction       0 0.8047856 105.23077 99.58298 110.87856
    ## 2 Combined markers 4 Rarefaction       1 0.8047856  89.85854 85.18091  94.53616
    ## 3 Combined markers 4 Rarefaction       2 0.8047856  79.07386 75.15116  82.99656

``` r
#estimate coverage associated with sample size
estimateD(list_iNEXT_primers_combined, datatype = "incidence_freq", base = "size", level = 5, conf = 0.95)
```

    ##         Assemblage t      Method Order.q        SC        qD    qD.LCL
    ## 1 Combined markers 5 Rarefaction       0 0.8321585 115.64685 109.53742
    ## 2 Combined markers 5 Rarefaction       1 0.8321585  95.03382  90.22311
    ## 3 Combined markers 5 Rarefaction       2 0.8321585  81.69897  77.66149
    ##      qD.UCL
    ## 1 121.75628
    ## 2  99.84453
    ## 3  85.73645

## 8.2 Individual markers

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
set.seed(163984)  #reproducible bootstrap/permutation/ordination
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
#========================================================================
# MANUSCRIPT FIGURE 1, panels A-B (submitted version: panels C and D)
# Species-level accumulation and sample-coverage curves, the three markers
# plotted separately. Panel objects: all_rarecurve_species2 (richness) and
# sample_cov_rarecurve_species (coverage).
# Output: R output/Combined_rarecurve_species.svg
#========================================================================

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
rarecurve_species_combined <- all_rarecurve_species2 + sample_cov_rarecurve_species

#Save as an png file
ggsave(filename="R output/Combined_rarecurve_species.svg", 
       plot=rarecurve_species_combined, width=10, height=4, device=svg)
```

### 8.2.1 Point estimation function

``` r
set.seed(163984)  #reproducible bootstrap CIs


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
    ## 1     all18S Inf Extrapolation       0  1  83.75000  22.28990 145.21010
    ## 2     all18S Inf Extrapolation       1  1  28.83353  22.84276  34.82431
    ## 3     all18S Inf Extrapolation       2  1  18.60649  16.27123  20.94175
    ## 4        SSU Inf Extrapolation       0  1  80.05278  61.81844  98.28712
    ## 5        SSU Inf Extrapolation       1  1  42.37775  38.00321  46.75228
    ## 6        SSU Inf Extrapolation       2  1  31.38931  28.49594  34.28267
    ## 7      Leray Inf Extrapolation       0  1 204.22222 140.26498 268.17946
    ## 8      Leray Inf Extrapolation       1  1  84.64501  75.39724  93.89277
    ## 9      Leray Inf Extrapolation       2  1  53.45321  49.26924  57.63719

``` r
#coverage at each marker's actual number of samples
estimateD(iNEXT_all_species, datatype = "incidence_freq", base = "size", level = 19, conf = 0.95)  #all18S
```

    ##   Assemblage  t        Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 19      Observed       0 0.9057578  41.00000  34.09042  47.90958
    ## 2     all18S 19      Observed       1 0.9057578  24.00839  20.67556  27.34121
    ## 3     all18S 19      Observed       2 0.9057578  17.85964  15.71938  19.99990
    ## 4        SSU 19   Rarefaction       0 0.9476584  60.05000  54.31864  65.78136
    ## 5        SSU 19   Rarefaction       1 0.9476584  38.29489  35.21154  41.37824
    ## 6        SSU 19   Rarefaction       2 0.9476584  30.22878  28.07883  32.37872
    ## 7      Leray 19 Extrapolation       0 0.8956933 119.26439 103.53813 134.99065
    ## 8      Leray 19 Extrapolation       1 0.8956933  70.49991  63.13736  77.86246
    ## 9      Leray 19 Extrapolation       2 0.8956933  50.83202  46.43153  55.23252

``` r
estimateD(iNEXT_all_species, datatype = "incidence_freq", base = "size", level = 20, conf = 0.95)  #SSU
```

    ##   Assemblage  t        Method Order.q        SC        qD    qD.LCL    qD.UCL
    ## 1     all18S 20 Extrapolation       0 0.9079119  41.97714  35.16645  48.78783
    ## 2     all18S 20 Extrapolation       1 0.9079119  24.17566  21.26802  27.08329
    ## 3     all18S 20 Extrapolation       2 0.9079119  17.89556  16.23259  19.55852
    ## 4        SSU 20      Observed       0 0.9501443  61.00000  54.72962  67.27038
    ## 5        SSU 20      Observed       1 0.9501443  38.47711  35.69847  41.25574
    ## 6        SSU 20      Observed       2 0.9501443  30.28476  28.40680  32.16272
    ## 7      Leray 20 Extrapolation       0 0.8991509 122.08067 107.16315 136.99819
    ## 8      Leray 20 Extrapolation       1 0.8991509  71.13666  64.32539  77.94792
    ## 9      Leray 20 Extrapolation       2 0.8991509  50.95696  47.13041  54.78352

``` r
estimateD(iNEXT_all_species, datatype = "incidence_freq", base = "size", level = 15, conf = 0.95)  #COI
```

    ##   Assemblage  t      Method Order.q        SC        qD   qD.LCL    qD.UCL
    ## 1     all18S 15 Rarefaction       0 0.8958893  36.84727 29.51427  44.18026
    ## 2     all18S 15 Rarefaction       1 0.8958893  23.22988 19.61900  26.84076
    ## 3     all18S 15 Rarefaction       2 0.8958893  17.67050 15.57936  19.76164
    ## 4        SSU 15 Rarefaction       0 0.9353811  55.72149 49.56290  61.88008
    ## 5        SSU 15 Rarefaction       1 0.9353811  37.38093 33.95302  40.80885
    ## 6        SSU 15 Rarefaction       2 0.9353811  29.93366 27.51141  32.35590
    ## 7      Leray 15    Observed       0 0.8806357 107.00000 97.43737 116.56263
    ## 8      Leray 15    Observed       1 0.8806357  67.63831 62.42957  72.84704
    ## 9      Leray 15    Observed       2 0.8806357  50.17589 46.60000  53.75178

### 8.2.2 Tables 2 and 3 - species level

Species-level equivalents of Tables 2 and 3. Table 2: number of samples
needed to reach a given sample coverage. Table 3: sample coverage
achieved with n = 1 to 5 samples. Both are taken from the same iNEXT
object used for Figure 1 (species level, individual markers).

``` r
set.seed(163984)  #reproducible bootstrap CIs

marker_labels <- c(all18S = "all18S", SSU = "SSU", Leray = "COI")

#Table 2: samples required to reach each coverage level
table2_species <- purrr::map_dfr(c(0.50, 0.90, 0.95, 0.99), function(lvl) {
  estimateD(iNEXT_all_species, datatype = "incidence_freq",
            base = "coverage", level = lvl, conf = 0.95) %>%
    dplyr::filter(Order.q == 0) %>%
    transmute(Locus = marker_labels[as.character(Assemblage)],
              Coverage = paste0(lvl * 100, "%"),
              Samples_exact = t,
              Samples = round(t),
              Method = Method)
}) %>%
  #Flag estimates requiring more than twice the observed number of samples
  left_join(tibble(Locus = c("all18S", "SSU", "COI"),
                   Observed_n = c(19, 20, 15)), by = "Locus") %>%
  mutate(Uncertain = Samples_exact > 2 * Observed_n)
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
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.
    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

``` r
table2_species_wide <- table2_species %>%
  mutate(Samples = ifelse(Uncertain, paste0(Samples, "*"), as.character(Samples))) %>%
  dplyr::select(Locus, Coverage, Samples) %>%
  pivot_wider(names_from = Coverage, values_from = Samples)

knitr::kable(table2_species_wide,
             caption = "Table 2 (species level): samples required per coverage level") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Table 2 (species level): samples required per coverage level
</caption>

<thead>

<tr>

<th style="text-align:left;">

Locus
</th>

<th style="text-align:left;">

50%
</th>

<th style="text-align:left;">

90%
</th>

<th style="text-align:left;">

95%
</th>

<th style="text-align:left;">

99%
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:left;">

16
</td>

<td style="text-align:left;">

46\*
</td>

<td style="text-align:left;">

116\*
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:left;">

9
</td>

<td style="text-align:left;">

20
</td>

<td style="text-align:left;">

53\*
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

1
</td>

<td style="text-align:left;">

20
</td>

<td style="text-align:left;">

41\*
</td>

<td style="text-align:left;">

89\*
</td>

</tr>

</tbody>

</table>

``` r
#Table 3: coverage achieved at n = 1 to 5 samples
table3_species <- purrr::map_dfr(1:5, function(n) {
  estimateD(iNEXT_all_species, datatype = "incidence_freq",
            base = "size", level = n, conf = 0.95) %>%
    dplyr::filter(Order.q == 0) %>%
    transmute(Locus = marker_labels[as.character(Assemblage)],
              Samples = n,
              Coverage = SC,
              Percent = round(SC * 100),
              Richness = round(qD, 1))
})

table3_species_wide <- table3_species %>%
  dplyr::select(Locus, Samples, Percent) %>%
  pivot_wider(names_from = Samples, values_from = Percent)

knitr::kable(table3_species_wide,
             caption = "Table 3 (species level): percent coverage at n = 1-5 samples") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Table 3 (species level): percent coverage at n = 1-5 samples
</caption>

<thead>

<tr>

<th style="text-align:left;">

Locus
</th>

<th style="text-align:right;">

1
</th>

<th style="text-align:right;">

2
</th>

<th style="text-align:right;">

3
</th>

<th style="text-align:right;">

4
</th>

<th style="text-align:right;">

5
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

56
</td>

<td style="text-align:right;">

68
</td>

<td style="text-align:right;">

75
</td>

<td style="text-align:right;">

79
</td>

<td style="text-align:right;">

82
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

58
</td>

<td style="text-align:right;">

72
</td>

<td style="text-align:right;">

79
</td>

<td style="text-align:right;">

83
</td>

<td style="text-align:right;">

85
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

51
</td>

<td style="text-align:right;">

64
</td>

<td style="text-align:right;">

71
</td>

<td style="text-align:right;">

75
</td>

<td style="text-align:right;">

78
</td>

</tr>

</tbody>

</table>

``` r
#Save both
write.csv(table2_species, "R output/table2_species_level.csv", row.names = FALSE)
write.csv(table3_species, "R output/table3_species_level.csv", row.names = FALSE)
```

# 9 Testing classifier confidence

Examining the impact of classifier confidence level on putative
non-native species identifications.

``` r
set.seed(163984)  #reproducible bootstrap CIs

#Classifier confidence per ASV, pulled from the QIIME2 taxonomy artifacts
#(the confidence column is discarded by qza_to_phyloseq)
get_confidence <- function(path) {
  read_qza(path)$data %>%
    dplyr::select(Feature.ID, Confidence) %>%
    mutate(Confidence = as.numeric(Confidence))
}

conf_all18S <- get_confidence("Input files/BW-all18S-taxonomy-rescript-naive-bayes-classified.qza")
conf_SSU    <- get_confidence("Input files/BW-SSU-taxonomy-rescript-naive-bayes-classified.qza")
conf_Leray  <- get_confidence("Input files/BW-CO1-Leray-taxonomy-rescript-naive-bayes-classified.qza")

#Check that every ASV in the rarefied phyloseq objects has a confidence value
stopifnot(all(taxa_names(all18S_rare_ASV) %in% conf_all18S$Feature.ID),
          all(taxa_names(SSU_rare_ASV)    %in% conf_SSU$Feature.ID),
          all(taxa_names(Leray_rare_ASV)  %in% conf_Leray$Feature.ID))

#Species-level names accepted in the main (0.7) analysis; used to drop
#genus/family/etc. placeholders exactly as the exclusion lists above do
species_level_names <- unique(c(taxa_all18S_sp_only$Species,
                                taxa_SSU_sp_only$Species,
                                taxa_Leray_sp_only$Species))

#Per-sample species occurrence table for one marker at a given threshold
species_occurrence <- function(ps_asv, conf, threshold) {
  keep <- conf %>%
    dplyr::filter(Confidence >= threshold) %>%
    pull(Feature.ID)

  prune_taxa(taxa_names(ps_asv) %in% keep, ps_asv) %>%
    tax_glom(taxrank = "Species") %>%
    psmelt() %>%
    dplyr::select(ID, Species, Abundance) %>%
    mutate(Species = gsub("_", " ", Species),

#Harmonise COI sample IDs (VMT57-02-80 -> VMT-57-02) with the 18S datasets
           ID = str_replace(as.character(ID), "^VMT(\\d+)-(\\d+)-80$", "VMT-\\1-\\2")) %>%
    group_by(ID, Species) %>%
    dplyr::summarize(Mean = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
    dplyr::filter(Mean > 0,
           Species %in% species_level_names)
}

#Observed richness and iNEXT asymptotic (Chao2-type) estimate from an occurrence table
richness_summary <- function(occ, label) {
  incidence <- occ %>%
    group_by(Species) %>%
    dplyr::summarize(n = n_distinct(ID), .groups = "drop") %>%
    pull(n)

  n_samples <- n_distinct(occ$ID)

#iNEXT incidence_freq input: first element is the number of sampling units
  out <- iNEXT(setNames(list(c(n_samples, incidence)), label),
               q = 0, datatype = "incidence_freq", endpoint = 50)

  out$AsyEst %>%
    dplyr::filter(Diversity == "Species richness") %>%
    transmute(Dataset   = label,
              Samples   = n_samples,
              Observed  = Observed,
              Estimated = Estimator,
              LCL       = LCL,
              UCL       = UCL)
}

#Run the full species-level analysis at one threshold
species_at_confidence <- function(threshold) {
  occ_all18S <- species_occurrence(all18S_rare_ASV, conf_all18S, threshold)
  occ_SSU    <- species_occurrence(SSU_rare_ASV,    conf_SSU,    threshold)
  occ_Leray  <- species_occurrence(Leray_rare_ASV,  conf_Leray,  threshold)

#Combined-marker analysis uses only the samples present in all three datasets.
#This is 14, derived here by intersection rather than from the exclusion lists,
#so it was unaffected by the "VNT-57-07" typo corrected above.
  shared_ids <- Reduce(intersect, list(unique(occ_all18S$ID),
                                       unique(occ_SSU$ID),
                                       unique(occ_Leray$ID)))

  occ_combined <- bind_rows(occ_all18S, occ_SSU, occ_Leray) %>%
    dplyr::filter(ID %in% shared_ids) %>%
    distinct(ID, Species)

  bind_rows(
    richness_summary(occ_all18S,   "all18S"),
    richness_summary(occ_SSU,      "SSU"),
    richness_summary(occ_Leray,    "COI"),
    richness_summary(occ_combined, "Combined markers")
  ) %>%
    mutate(Threshold = threshold, .before = 1)
}

#0.7 is the published analysis. It currently gives Table 4 observed counts of
#41 / 61 / 107, a COI-only estimate of 204, and a combined estimate of 268
#(95% CI 218-317) over 14 samples - the values reported in the revision.
#The initial submission reported 272 (223-321) from a 15-sample combined set.
confidence_sensitivity <- map_dfr(c(0.7, 0.8, 0.9, 0.95), species_at_confidence) %>%
  mutate(across(c(Estimated, LCL, UCL), ~ round(.x, 0)))

knitr::kable(confidence_sensitivity) %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<thead>

<tr>

<th style="text-align:right;">

Threshold
</th>

<th style="text-align:left;">

Dataset
</th>

<th style="text-align:right;">

Samples
</th>

<th style="text-align:right;">

Observed
</th>

<th style="text-align:right;">

Estimated
</th>

<th style="text-align:right;">

LCL
</th>

<th style="text-align:right;">

UCL
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:right;">

0.70
</td>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

84
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

151
</td>

</tr>

<tr>

<td style="text-align:right;">

0.70
</td>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

20
</td>

<td style="text-align:right;">

61
</td>

<td style="text-align:right;">

80
</td>

<td style="text-align:right;">

61
</td>

<td style="text-align:right;">

107
</td>

</tr>

<tr>

<td style="text-align:right;">

0.70
</td>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

15
</td>

<td style="text-align:right;">

107
</td>

<td style="text-align:right;">

204
</td>

<td style="text-align:right;">

142
</td>

<td style="text-align:right;">

267
</td>

</tr>

<tr>

<td style="text-align:right;">

0.70
</td>

<td style="text-align:left;">

Combined markers
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

173
</td>

<td style="text-align:right;">

268
</td>

<td style="text-align:right;">

218
</td>

<td style="text-align:right;">

317
</td>

</tr>

<tr>

<td style="text-align:right;">

0.80
</td>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

35
</td>

<td style="text-align:right;">

62
</td>

<td style="text-align:right;">

35
</td>

<td style="text-align:right;">

105
</td>

</tr>

<tr>

<td style="text-align:right;">

0.80
</td>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

20
</td>

<td style="text-align:right;">

54
</td>

<td style="text-align:right;">

86
</td>

<td style="text-align:right;">

54
</td>

<td style="text-align:right;">

139
</td>

</tr>

<tr>

<td style="text-align:right;">

0.80
</td>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

15
</td>

<td style="text-align:right;">

105
</td>

<td style="text-align:right;">

211
</td>

<td style="text-align:right;">

142
</td>

<td style="text-align:right;">

280
</td>

</tr>

<tr>

<td style="text-align:right;">

0.80
</td>

<td style="text-align:left;">

Combined markers
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

162
</td>

<td style="text-align:right;">

253
</td>

<td style="text-align:right;">

203
</td>

<td style="text-align:right;">

302
</td>

</tr>

<tr>

<td style="text-align:right;">

0.90
</td>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

25
</td>

<td style="text-align:right;">

48
</td>

<td style="text-align:right;">

25
</td>

<td style="text-align:right;">

88
</td>

</tr>

<tr>

<td style="text-align:right;">

0.90
</td>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

20
</td>

<td style="text-align:right;">

47
</td>

<td style="text-align:right;">

71
</td>

<td style="text-align:right;">

47
</td>

<td style="text-align:right;">

107
</td>

</tr>

<tr>

<td style="text-align:right;">

0.90
</td>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

15
</td>

<td style="text-align:right;">

102
</td>

<td style="text-align:right;">

188
</td>

<td style="text-align:right;">

129
</td>

<td style="text-align:right;">

246
</td>

</tr>

<tr>

<td style="text-align:right;">

0.90
</td>

<td style="text-align:left;">

Combined markers
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

151
</td>

<td style="text-align:right;">

242
</td>

<td style="text-align:right;">

196
</td>

<td style="text-align:right;">

288
</td>

</tr>

<tr>

<td style="text-align:right;">

0.95
</td>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

22
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

22
</td>

<td style="text-align:right;">

101
</td>

</tr>

<tr>

<td style="text-align:right;">

0.95
</td>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

20
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

64
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

98
</td>

</tr>

<tr>

<td style="text-align:right;">

0.95
</td>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

15
</td>

<td style="text-align:right;">

96
</td>

<td style="text-align:right;">

165
</td>

<td style="text-align:right;">

118
</td>

<td style="text-align:right;">

212
</td>

</tr>

<tr>

<td style="text-align:right;">

0.95
</td>

<td style="text-align:left;">

Combined markers
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

138
</td>

<td style="text-align:right;">

224
</td>

<td style="text-align:right;">

174
</td>

<td style="text-align:right;">

273
</td>

</tr>

</tbody>

</table>

``` r
write.csv(confidence_sensitivity, "R output/confidence_sensitivity.csv", row.names = FALSE)
```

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
  tax_glom(taxrank = "Phylum") %>%                    #Agglomerate at class level
  psmelt() %>%                                        #Melt to long format
  group_by(Tank, Sample_number, Phylum) %>%
  dplyr::summarize(Mean = 
                     mean(Abundance, na.rm=TRUE)) %>% #Calculate average
  filter(Mean > 0.00) %>%                             #Filter 
  arrange(Phylum)
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, and Phylum.
    ## ℹ Output is grouped by Tank and Sample_number.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Phylum))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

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
#========================================================================
# MANUSCRIPT FIGURE 2, panel A
# NMDS ordination (Bray-Curtis) of community composition at PHYLUM level.
# PERMANOVA for this panel is in the following chunk.
# Output: R output/phylum_NMDS_all_markers.svg
#========================================================================

#make community matrix - extract columns with abundance information
com = marker_all_combined_phylum_wide[,4:ncol(marker_all_combined_phylum_wide)]

#turn abundance data frame into a matrix
m_com = as.matrix(com)

#run the metaMDS command from the vegan package to generate an NMDS plot
set.seed(163984)  #reproducible bootstrap/permutation/ordination
nmds = metaMDS(m_com, distance = "bray")
```

    ## Square root transformation
    ## Wisconsin double standardization
    ## Run 0 stress 0.1646169 
    ## Run 1 stress 0.1846493 
    ## Run 2 stress 0.1755014 
    ## Run 3 stress 0.1606576 
    ## ... New best solution
    ## ... Procrustes: rmse 0.05862005  max resid 0.3994623 
    ## Run 4 stress 0.1605868 
    ## ... New best solution
    ## ... Procrustes: rmse 0.009563333  max resid 0.06605948 
    ## Run 5 stress 0.1605869 
    ## ... Procrustes: rmse 4.459923e-05  max resid 0.0002593299 
    ## ... Similar to previous best
    ## Run 6 stress 0.1763102 
    ## Run 7 stress 0.1729384 
    ## Run 8 stress 0.1683758 
    ## Run 9 stress 0.2192283 
    ## Run 10 stress 0.2371177 
    ## Run 11 stress 0.1646169 
    ## Run 12 stress 0.1738129 
    ## Run 13 stress 0.2268757 
    ## Run 14 stress 0.1605868 
    ## ... Procrustes: rmse 3.183967e-06  max resid 1.528455e-05 
    ## ... Similar to previous best
    ## Run 15 stress 0.16481 
    ## Run 16 stress 0.1671235 
    ## Run 17 stress 0.1680935 
    ## Run 18 stress 0.1680935 
    ## Run 19 stress 0.1683758 
    ## Run 20 stress 0.1646169 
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
    ## Stress:     0.1605868 
    ## Stress type 1, weak ties
    ## Best solution was repeated 2 times in 20 tries
    ## The best solution was from try 4 (random start)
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
    ## 1 -1.0193042  0.54348641 all18S Tank 57             1
    ## 2 -1.0998512  0.01973825    SSU Tank 57             1
    ## 3 -0.7253891 -0.11100390    SSU Tank 57             2
    ## 4 -0.8062984  0.27811149 all18S Tank 57             2
    ## 5  0.5275044  0.28415541  Leray Tank 57             2
    ## 6  0.2725961  0.10512271  Leray Tank 57             3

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

ggsave(filename="R output/phylum_NMDS_all_markers.svg", 
       plot=xx, width=7, height=6, device=svg)
```

    ## Ignoring unknown labels:
    ## • colour : "marker"

#### 10.1.1.3 Run PERMANOVA

``` r
#Run PERMANOVa using adonis2
set.seed(163984)  #reproducible bootstrap/permutation/ordination
adonis_result_phylum_all <- adonis2(m_com ~ marker, 
                                    data = marker_all_combined_phylum_wide, 
                                    method = "bray")
adonis_result_phylum_all
```

    ## Permutation test for adonis under reduced model
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = m_com ~ marker, data = marker_all_combined_phylum_wide, method = "bray")
    ##          Df SumOfSqs      R2      F Pr(>F)    
    ## Model     2   2.3173 0.62791 43.031  0.001 ***
    ## Residual 51   1.3732 0.37209                  
    ## Total    53   3.6906 1.00000                  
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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, Kingdom, Phylum,
    ##   Class, Order, Family, Genus, and Species.
    ## ℹ Output is grouped by Tank, Sample_number, Kingdom, Phylum, Class, Order,
    ##   Family, and Genus.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Kingdom, Phylum, Class, Order,
    ##   Family, Genus, Species))` for per-operation grouping (`?dplyr::dplyr_by`)
    ##   instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, Kingdom, Phylum,
    ##   Class, Order, Family, Genus, and Species.
    ## ℹ Output is grouped by Tank, Sample_number, Kingdom, Phylum, Class, Order,
    ##   Family, and Genus.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Kingdom, Phylum, Class, Order,
    ##   Family, Genus, Species))` for per-operation grouping (`?dplyr::dplyr_by`)
    ##   instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Tank, Sample_number, Kingdom, Phylum,
    ##   Class, Order, Family, Genus, and Species.
    ## ℹ Output is grouped by Tank, Sample_number, Kingdom, Phylum, Class, Order,
    ##   Family, and Genus.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Tank, Sample_number, Kingdom, Phylum, Class, Order,
    ##   Family, Genus, Species))` for per-operation grouping (`?dplyr::dplyr_by`)
    ##   instead.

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
#========================================================================
# MANUSCRIPT FIGURE 2, panel C
# NMDS ordination (Bray-Curtis) of community composition at SPECIES level.
# PERMANOVA for this panel is in the following chunk.
# Output: R output/species_NMDS_all_markers.svg
#========================================================================

#make community matrix - extract columns with abundance information
com = marker_all_combined_species_wide[,4:ncol(marker_all_combined_species_wide)]

#turn abundance data frame into a matrix
m_com = as.matrix(com)

#run the metaMDS command from the vegan package to generate an NMDS plot
set.seed(163984)  #reproducible bootstrap/permutation/ordination
nmds = metaMDS(m_com, distance = "bray")
```

    ## Square root transformation
    ## Wisconsin double standardization
    ## Run 0 stress 0.1039427 
    ## Run 1 stress 0.1037483 
    ## ... New best solution
    ## ... Procrustes: rmse 0.01448894  max resid 0.07326886 
    ## Run 2 stress 0.1039361 
    ## ... Procrustes: rmse 0.01478815  max resid 0.07387797 
    ## Run 3 stress 0.1038635 
    ## ... Procrustes: rmse 0.006009239  max resid 0.0401985 
    ## Run 4 stress 0.1037483 
    ## ... New best solution
    ## ... Procrustes: rmse 1.554911e-05  max resid 0.0001019786 
    ## ... Similar to previous best
    ## Run 5 stress 0.1037483 
    ## ... Procrustes: rmse 1.125971e-05  max resid 5.205993e-05 
    ## ... Similar to previous best
    ## Run 6 stress 0.1112223 
    ## Run 7 stress 0.103979 
    ## ... Procrustes: rmse 0.007325274  max resid 0.04207214 
    ## Run 8 stress 0.1111721 
    ## Run 9 stress 0.1116852 
    ## Run 10 stress 0.1039149 
    ## ... Procrustes: rmse 0.007504546  max resid 0.04712517 
    ## Run 11 stress 0.1112704 
    ## Run 12 stress 0.1037888 
    ## ... Procrustes: rmse 0.01805536  max resid 0.07729216 
    ## Run 13 stress 0.104034 
    ## ... Procrustes: rmse 0.008488026  max resid 0.04786917 
    ## Run 14 stress 0.1111721 
    ## Run 15 stress 0.1040007 
    ## ... Procrustes: rmse 0.01371709  max resid 0.07334108 
    ## Run 16 stress 0.1040384 
    ## ... Procrustes: rmse 0.008590248  max resid 0.04791472 
    ## Run 17 stress 0.1094932 
    ## Run 18 stress 0.1038269 
    ## ... Procrustes: rmse 0.002664362  max resid 0.01390112 
    ## Run 19 stress 0.1037906 
    ## ... Procrustes: rmse 0.01825622  max resid 0.07707395 
    ## Run 20 stress 0.1101185 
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
    ## Stress:     0.1037483 
    ## Stress type 1, weak ties
    ## Best solution was repeated 2 times in 20 tries
    ## The best solution was from try 4 (random start)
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
    ## 1 -0.17956323  0.7337359    SSU Tank 57             1
    ## 2 -0.05423969 -1.2269414 all18S Tank 57             1
    ## 3 -0.11472890 -1.2024312 all18S Tank 57             2
    ## 4 -0.89048053  0.9561473    SSU Tank 57             2
    ## 5  1.27286342  0.4064840  Leray Tank 57             2
    ## 6 -0.71876388  0.6007043    SSU Tank 57             3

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

    ## Ignoring unknown labels:
    ## • colour : "marker"

#### 10.1.2.3 Run PERMANOVA

``` r
#Run PERMANOVa using adonis2
set.seed(163984)  #reproducible bootstrap/permutation/ordination
adonis_result_species_all <- adonis2(m_com ~ marker, 
                                    data = marker_all_combined_species_wide, 
                                    method = "bray")
adonis_result_species_all
```

    ## Permutation test for adonis under reduced model
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## adonis2(formula = m_com ~ marker, data = marker_all_combined_species_wide, method = "bray")
    ##          Df SumOfSqs      R2      F Pr(>F)    
    ## Model     2  10.7737 0.58692 36.232  0.001 ***
    ## Residual 51   7.5825 0.41308                  
    ## Total    53  18.3562 1.00000                  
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
SSU_rare_NIS <- subset_taxa(SSU_rare, Species %in% NIS_chr)
Leray_rare_NIS <- subset_taxa(Leray_rare, Species %in% NIS_chr)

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
set.seed(163984)  #reproducible bootstrap/permutation/ordination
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
#========================================================================
# MANUSCRIPT FIGURE 5
# Accumulation and sample-coverage curves for non-native (NEMESIS-matched)
# species. all18S could not be interpolated (too few observations).
# Output: R output/NIS_combined_rarecurve.png
#========================================================================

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
#========================================================================
# SUPPLEMENTARY TABLE S4
# Samples required to reach 50/90/95/99% coverage of estimated non-native
# species richness (part a), and coverage achieved at n = 1 to 5 samples
# (part b), per locus.
# Every estimateD call below was commented out in the submitted version;
# they are now live, so Table S4 regenerates on knit. Check the values
# against the published table - the non-native analysis now runs on
# species-level data, as elsewhere. Note iNEXT_all_NIS holds only SSU and
# COI: all18S had too few non-native observations to interpolate.
#========================================================================

set.seed(163984)  #reproducible bootstrap CIs

#estimate number of samples needed to achieve  50% coverage
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.50, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC       qD    qD.LCL   qD.UCL
    ## 1        SSU 1 Rarefaction       0 0.5614035 1.200000 0.9315811 1.468419
    ## 2        SSU 1 Rarefaction       1 0.5614035 1.200000 0.9380508 1.461949
    ## 3        SSU 1 Rarefaction       2 0.5614035 1.200000 0.9431835 1.456816
    ## 4      Leray 1 Rarefaction       0 0.5227273 2.933333 2.3090742 3.557592
    ## 5      Leray 1 Rarefaction       1 0.5227273 2.933333 2.3271026 3.539564
    ## 6      Leray 1 Rarefaction       2 0.5227273 2.933333 2.3426189 3.524048

``` r
#estimate number of samples needed to achieve 90% coverage
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.90, conf = 0.95)
```

    ##   Assemblage         t      Method Order.q  SC       qD   qD.LCL    qD.UCL
    ## 1        SSU  9.558621 Rarefaction       0 0.9 3.425579 2.459307  4.391852
    ## 2        SSU  9.558621 Rarefaction       1 0.9 2.448214 1.809279  3.087149
    ## 3        SSU  9.558621 Rarefaction       2 0.9 1.975619 1.441740  2.509499
    ## 4      Leray 11.306675 Rarefaction       0 0.9 8.965717 3.367054 14.564380
    ## 5      Leray 11.306675 Rarefaction       1 0.9 6.431870 4.034132  8.829609
    ## 6      Leray 11.306675 Rarefaction       2 0.9 5.191723 3.791924  6.591521

``` r
#estimate number of samples needed to achieve 95% coverage
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.95, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage        t        Method Order.q        SC        qD   qD.LCL
    ## 1        SSU 13.57868   Rarefaction       0 0.9499999  3.810660 2.553916
    ## 2        SSU 13.57868   Rarefaction       1 0.9499999  2.575869 1.850796
    ## 3        SSU 13.57868   Rarefaction       2 0.9499999  2.021070 1.393422
    ## 4      Leray 31.03661 Extrapolation       0 0.9500000 13.213333 1.121295
    ## 5      Leray 31.03661 Extrapolation       1 0.9500000  7.376419 4.230639
    ## 6      Leray 31.03661 Extrapolation       2 0.9500000  5.451228 4.096431
    ##      qD.UCL
    ## 1  5.067405
    ## 2  3.300941
    ## 3  2.648719
    ## 4 25.305371
    ## 5 10.522199
    ## 6  6.806026

``` r
#estimate number of samples needed to achieve 99% coverage
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 0.99, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage        t        Method Order.q   SC        qD   qD.LCL    qD.UCL
    ## 1        SSU 17.86000   Rarefaction       0 0.99  3.986526 2.909165  5.063887
    ## 2        SSU 17.86000   Rarefaction       1 0.99  2.649677 2.020064  3.279291
    ## 3        SSU 17.86000   Rarefaction       2 0.99  2.047886 1.468275  2.627496
    ## 4      Leray 76.90088 Extrapolation       0 0.99 16.616000 4.183764 29.048236
    ## 5      Leray 76.90088 Extrapolation       1 0.99  7.886981 5.439924 10.334038
    ## 6      Leray 76.90088 Extrapolation       2 0.99  5.545750 4.493982  6.597517

``` r
#estimate number of samples needed to achieve 100% coverage
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "coverage", level = 1.0, conf = 0.95)
```

    ## Warning in FUN(X[[i]], ...): The maximum size of the extrapolation exceeds
    ## double reference sample size, the results for q = 0 may be subject to large
    ## prediction bias.

    ##   Assemblage   t        Method Order.q SC        qD   qD.LCL    qD.UCL
    ## 1        SSU  20      Observed       0  1  4.000000 2.515797  5.484203
    ## 2        SSU  20      Observed       1  1  2.672696 2.048657  3.296735
    ## 3        SSU  20      Observed       2  1  2.057143 1.430701  2.683585
    ## 4      Leray Inf Extrapolation       0  1 17.466667 4.120142 30.813191
    ## 5      Leray Inf Extrapolation       1  1  7.948086 5.448971 10.447201
    ## 6      Leray Inf Extrapolation       2  1  5.611594 4.313164  6.910024

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 1, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC       qD    qD.LCL   qD.UCL
    ## 1        SSU 1 Rarefaction       0 0.5614035 1.200000 0.9394016 1.460598
    ## 2        SSU 1 Rarefaction       1 0.5614035 1.200000 0.9394016 1.460598
    ## 3        SSU 1 Rarefaction       2 0.5614035 1.200000 0.9394016 1.460598
    ## 4      Leray 1 Rarefaction       0 0.5227273 2.933333 2.3212088 3.545458
    ## 5      Leray 1 Rarefaction       1 0.5227273 2.933333 2.3212088 3.545458
    ## 6      Leray 1 Rarefaction       2 0.5227273 2.933333 2.3212088 3.545458

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 2, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1        SSU 2 Rarefaction       0 0.7105263 1.726316 1.319286 2.133345
    ## 2        SSU 2 Rarefaction       1 0.7105263 1.626342 1.243922 2.008762
    ## 3        SSU 2 Rarefaction       2 0.7105263 1.537079 1.177910 1.896248
    ## 4      Leray 2 Rarefaction       0 0.6775724 4.333333 3.489563 5.177103
    ## 5      Leray 2 Rarefaction       1 0.6775724 4.083521 3.288242 4.878800
    ## 6      Leray 2 Rarefaction       2 0.6775724 3.852736 3.105166 4.600306

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 3, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1        SSU 3 Rarefaction       0 0.7605779 2.073684 1.485988 2.661381
    ## 2        SSU 3 Rarefaction       1 0.7605779 1.861289 1.342288 2.380290
    ## 3        SSU 3 Rarefaction       2 0.7605779 1.695868 1.236158 2.155578
    ## 4      Leray 3 Rarefaction       0 0.7552448 5.279121 4.204776 6.353466
    ## 5      Leray 3 Rarefaction       1 0.7552448 4.739497 3.767167 5.711827
    ## 6      Leray 3 Rarefaction       2 0.7552448 4.302222 3.422343 5.182101

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 4, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1        SSU 4 Rarefaction       0 0.7899897 2.360991 1.664087 3.057894
    ## 2        SSU 4 Rarefaction       1 0.7899897 2.021447 1.424121 2.618773
    ## 3        SSU 4 Rarefaction       2 0.7899897 1.788235 1.266641 2.309830
    ## 4      Leray 4 Rarefaction       0 0.8024930 5.997070 4.699585 7.294554
    ## 5      Leray 4 Rarefaction       1 0.8024930 5.173560 4.057075 6.290045
    ## 6      Leray 4 Rarefaction       2 0.8024930 4.568732 3.601040 5.536423

``` r
#estimate coverage associated with sample size
estimateD(iNEXT_all_NIS, datatype = "incidence_freq", base = "size", level = 5, conf = 0.95)
```

    ##   Assemblage t      Method Order.q        SC       qD   qD.LCL   qD.UCL
    ## 1        SSU 5 Rarefaction       0 0.8145855 2.613003 1.852888 3.373118
    ## 2        SSU 5 Rarefaction       1 0.8145855 2.141240 1.481666 2.800814
    ## 3        SSU 5 Rarefaction       2 0.8145855 1.848649 1.276177 2.421120
    ## 4      Leray 5 Rarefaction       0 0.8328490 6.576424 4.949756 8.203091
    ## 5      Leray 5 Rarefaction       1 0.8328490 5.485797 4.201116 6.770478
    ## 6      Leray 5 Rarefaction       2 0.8328490 4.745098 3.696298 5.793898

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

#Replace Eukaryota_kingdom_phylum with Ochrophyta when Class = Raphidophyceae 
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Eukaryota_kingdom_phylum' &
                Class == 'Raphidophyceae', 
                          "Ochrophyta", as.character(Phylum)))

tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Metazoa Kingdom' &
                Class == 'Metazoa Kingdom', 
                          "Un. Animalia Phylum", as.character(Phylum)))

#Replace phylum level name with Heterokontophyta when class = Coscinodiscophytina, Coscinodiscophyceae, or Mediophyceae
tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Coscinodiscophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Bacillariophyta' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Bacillariophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Coscinodiscophytina', 
                          "Heterokontophyta", as.character(Phylum)))

#If genus = Chaetoceros and Phylum = Diatomea, make Phylum Heterokontophyta
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Genus == 'Chaetoceros', 
                          "Heterokontophyta", as.character(Phylum)))

#If class = Mediophyceae (no genus or species level assignment given) then Phylum should be Ochrophyta
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Class == 'Mediophyceae', 
                          "Heterokontophyta", as.character(Phylum)))

#If phylum level = Diatomea with no lower level taxonomic assignment, 


#SSU replacements
tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'd__Eukaryota Kingdom' &
                Class == 'd__Eukaryota Kingdom', 
                          "Un. Eukaryota Phylum", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Animalia' &
                Species == 'Anthopleura_elegantissima', 
                          "Cnidaria", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Nematozoa Phylum', 
                          "Nematoda", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Lophophorata' &
                Class == 'Phoroniformea', 
                          "Phoronida", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Protalveolata' &
                Class == 'Syndiniales', 
                          "Myzozoa", as.character(Phylum)))

#all18S replacements
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Vertebrata' &
                Class == 'Actinopterygii', 
                          "Chordata", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Nematozoa' &
                Class == 'Chromadorea', 
                          "Nematoda", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Prymnesiophyceae' &
                Class == 'Prymnesiophyceae', 
                          "Haptophyta", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Tunicata' &
                Class == 'Ascidiacea', 
                          "Chordata", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Dinoflagellata' &
                Class == 'Dinophyceae', 
                          "Myzozoa", as.character(Phylum)))

tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Phylum = ifelse(
                Phylum == 'Diatomea' &
                Species == 'Ditylum_brightwellii', 
                          "Heterokontophyta", as.character(Phylum)))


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

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))

tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))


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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom, Phylum, Class, Order, Family,
    ##   Genus, Species, and OTU.
    ## ℹ Output is grouped by Kingdom, Phylum, Class, Order, Family, Genus, and
    ##   Species.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum, Class, Order, Family, Genus, Species,
    ##   OTU))` for per-operation grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom, Phylum, Class, Order, Family,
    ##   Genus, Species, and OTU.
    ## ℹ Output is grouped by Kingdom, Phylum, Class, Order, Family, Genus, and
    ##   Species.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum, Class, Order, Family, Genus, Species,
    ##   OTU))` for per-operation grouping (`?dplyr::dplyr_by`) instead.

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

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Kingdom, Phylum, Class, Order, Family,
    ##   Genus, Species, and OTU.
    ## ℹ Output is grouped by Kingdom, Phylum, Class, Order, Family, Genus, and
    ##   Species.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Kingdom, Phylum, Class, Order, Family, Genus, Species,
    ##   OTU))` for per-operation grouping (`?dplyr::dplyr_by`) instead.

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

## 13.1 Proportion of ASVs with a species-level assignment

The percentages reported in the Results. Denominator is every ASV
retained in the rarefied dataset for that marker; numerator is those
whose Species label is a binomial, using the same `is_species_label()`
test applied elsewhere.

``` r
asv_assignment_rate <- function(ps, marker) {
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  lab <- as.character(tax_table(ps)[, "Species"])
  data.frame(Marker         = marker,
             ASVs_total     = ntaxa(ps),
             ASVs_species   = sum(is_species_label(lab)),
             Percent        = round(sum(is_species_label(lab)) / ntaxa(ps) * 100, 1))
}

asv_assignment <- bind_rows(
  asv_assignment_rate(all18S_rare_ASV, "all18S"),
  asv_assignment_rate(SSU_rare_ASV,    "SSU"),
  asv_assignment_rate(Leray_rare_ASV,  "COI"))

knitr::kable(asv_assignment,
             caption = "Proportion of ASVs given a species-level assignment") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Proportion of ASVs given a species-level assignment
</caption>

<thead>

<tr>

<th style="text-align:left;">

Marker
</th>

<th style="text-align:right;">

ASVs_total
</th>

<th style="text-align:right;">

ASVs_species
</th>

<th style="text-align:right;">

Percent
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:right;">

1165
</td>

<td style="text-align:right;">

207
</td>

<td style="text-align:right;">

17.8
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:right;">

281
</td>

<td style="text-align:right;">

83
</td>

<td style="text-align:right;">

29.5
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:right;">

1281
</td>

<td style="text-align:right;">

284
</td>

<td style="text-align:right;">

22.2
</td>

</tr>

</tbody>

</table>

``` r
write.csv(asv_assignment, "R output/asv_species_assignment_rate.csv", row.names = FALSE)
```

# 14 Filter ASVs for NIS to get individual ASVs for each NIS

``` r
#Use tax_mutate to edit the species level names
tax_table(all18S_rare_ASV) <- tax_table(all18S_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))

tax_table(SSU_rare_ASV) <- tax_table(SSU_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))

tax_table(Leray_rare_ASV) <- tax_table(Leray_rare_ASV) %>%
  tax_mutate(Species=gsub("_", " ", Species))

#Filter phyloseq objects based on NIS list
all18S_ASV_rare_NIS <- subset_taxa(all18S_rare_ASV, Species %in% NIS_chr)
SSU_ASV_rare_NIS <- subset_taxa(SSU_rare_ASV, Species %in% NIS_chr)
Leray_ASV_rare_NIS <- subset_taxa(Leray_rare_ASV, Species %in% NIS_chr)

#View tax_table of phyloseq objects
View(tax_table(all18S_ASV_rare_NIS))
View(tax_table(SSU_ASV_rare_NIS))
View(tax_table(Leray_ASV_rare_NIS))

#View ASV tables of phyloseq objecs
View(otu_table(all18S_ASV_rare_NIS))
View(otu_table(SSU_ASV_rare_NIS))
View(otu_table(Leray_ASV_rare_NIS))
```

# 15 Table S3

Non-native species-level assignments for each marker, listing every
contributing ASV with its Feature ID, the classifier confidence for that
assignment, and read counts. `Confidence` is the QIIME2
`classify-sklearn` naive Bayes confidence value for the taxonomic
assignment of that ASV (range 0-1, minimum 0.7 because that is the
threshold at which assignments were made). It is NOT a confidence
interval.

Phylum labels are taken from the reference database and corrected where
they conflict with the World Register of Marine Species (WoRMS).

``` r
#========================================================================
# SUPPLEMENTARY TABLE S3
# Non-native species-level assignments per marker: every contributing ASV with
# its Feature ID, classifier confidence, and read counts. Also prints a
# recomputed Table 5 and the number of UNIQUE non-native species across markers
# (13), which is the figure Reviewer 2's comment turns on.
# Output: R output/Table_S3_non_native_ASVs.csv and
#         R output/Table_S3_non_native_species.csv
#========================================================================

#Classifier confidence per ASV, read directly from the QIIME2 taxonomy artifacts
#(qza_to_phyloseq discards the Confidence column)
tax_confidence <- function(path, marker) {
  read_qza(path)$data %>%
    transmute(Marker     = marker,
              Feature_ID = as.character(Feature.ID),
              Confidence = round(as.numeric(Confidence), 3))
}

confidence_all <- bind_rows(
  tax_confidence("Input files/BW-all18S-taxonomy-rescript-naive-bayes-classified.qza", "all18S"),
  tax_confidence("Input files/BW-SSU-taxonomy-rescript-naive-bayes-classified.qza",    "SSU"),
  tax_confidence("Input files/BW-CO1-Leray-taxonomy-rescript-naive-bayes-classified.qza", "COI"))

#Phylum corrections checked against WoRMS (marinespecies.org)
phylum_fix <- c("Ciona intestinalis" = "Chordata")

#One row per NIS ASV: taxonomy, rarefied reads, and number of samples detected in
nis_asvs <- function(ps_rare, ps_raw, marker) {
  nis <- subset_taxa(ps_rare, Species %in% NIS_chr)
  if (ntaxa(nis) == 0) return(NULL)

  melted <- psmelt(nis) %>%
    group_by(Feature_ID = OTU, Phylum, Class, Order, Family, Genus, Species) %>%
    dplyr::summarize(Reads_rarefied = sum(Abundance),
                     Samples_detected = sum(Abundance > 0),
                     .groups = "drop")

  #Raw (pre-rarefaction) totals for the same ASVs, matched on Feature ID
  raw_totals <- taxa_sums(ps_raw)
  melted %>%
    mutate(Marker = marker,
           Reads_raw = as.numeric(raw_totals[Feature_ID]),
           Phylum = ifelse(Species %in% names(phylum_fix),
                           phylum_fix[Species], as.character(Phylum)))
}

table_S3 <- bind_rows(
    nis_asvs(all18S_rare_ASV, all18S_physeq_fix, "all18S"),
    nis_asvs(SSU_rare_ASV,    SSU_physeq_fix,    "SSU"),
    nis_asvs(Leray_rare_ASV,  Leray_physeq_fix,  "COI")) %>%
  left_join(confidence_all, by = c("Marker", "Feature_ID")) %>%
  dplyr::select(Marker, Phylum, Class, Order, Family, Genus, Species,
                Feature_ID, Confidence, Reads_rarefied, Reads_raw,
                Samples_detected) %>%
  arrange(Marker, Phylum, Species, desc(Reads_rarefied))

knitr::kable(table_S3, caption = "Table S3. Non-native species-level assignments per marker") %>%
  kableExtra::kable_styling("striped") %>%
  kableExtra::scroll_box(width = "100%")
```

<div style="border: 1px solid #ddd; padding: 5px; overflow-x: scroll; width:100%; ">

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Table S3. Non-native species-level assignments per marker
</caption>

<thead>

<tr>

<th style="text-align:left;">

Marker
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

<th style="text-align:left;">

Feature_ID
</th>

<th style="text-align:right;">

Confidence
</th>

<th style="text-align:right;">

Reads_rarefied
</th>

<th style="text-align:right;">

Reads_raw
</th>

<th style="text-align:right;">

Samples_detected
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Polychaeta
</td>

<td style="text-align:left;">

Sabellida
</td>

<td style="text-align:left;">

Serpulidae
</td>

<td style="text-align:left;">

Hydroides
</td>

<td style="text-align:left;">

Hydroides elegans
</td>

<td style="text-align:left;">

69f146e25359278c21051711e948ce58
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

12
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Polychaeta
</td>

<td style="text-align:left;">

Phyllodocida
</td>

<td style="text-align:left;">

Syllidae
</td>

<td style="text-align:left;">

Myrianida
</td>

<td style="text-align:left;">

Myrianida pentadentata
</td>

<td style="text-align:left;">

bcf1bf2e180c1d5d6076bcb96115c3d5
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

820
</td>

<td style="text-align:right;">

1512
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Polychaeta
</td>

<td style="text-align:left;">

Phyllodocida
</td>

<td style="text-align:left;">

Syllidae
</td>

<td style="text-align:left;">

Myrianida
</td>

<td style="text-align:left;">

Myrianida pentadentata
</td>

<td style="text-align:left;">

a653ebdfff2abe254a4604bd5f6bfe3e
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

40
</td>

<td style="text-align:right;">

79
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Polychaeta
</td>

<td style="text-align:left;">

Spionida
</td>

<td style="text-align:left;">

Spionidae
</td>

<td style="text-align:left;">

Pseudopolydora
</td>

<td style="text-align:left;">

Pseudopolydora paucibranchiata
</td>

<td style="text-align:left;">

047a88da022200bb823c845961dcc600
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Thecostraca
</td>

<td style="text-align:left;">

Balanomorpha
</td>

<td style="text-align:left;">

Balanidae
</td>

<td style="text-align:left;">

Amphibalanus
</td>

<td style="text-align:left;">

Amphibalanus amphitrite
</td>

<td style="text-align:left;">

37a0a4b86e4fc2e8883e403c37272f4a
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Cyclopoida
</td>

<td style="text-align:left;">

Oithonidae
</td>

<td style="text-align:left;">

Oithona
</td>

<td style="text-align:left;">

Oithona davisae
</td>

<td style="text-align:left;">

cc8f7393e761b3bea6269d79e358e085
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

9
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Cyclopoida
</td>

<td style="text-align:left;">

Oithonidae
</td>

<td style="text-align:left;">

Oithona
</td>

<td style="text-align:left;">

Oithona davisae
</td>

<td style="text-align:left;">

a7d1f80825fdce903975113abdef1d3d
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

8
</td>

<td style="text-align:right;">

26
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Calanoida
</td>

<td style="text-align:left;">

Pseudodiaptomidae
</td>

<td style="text-align:left;">

Pseudodiaptomus
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

0d2aafdc27a44feb4e88f2b6ff6b83fb
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1453
</td>

<td style="text-align:right;">

2042
</td>

<td style="text-align:right;">

12
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Calanoida
</td>

<td style="text-align:left;">

Pseudodiaptomidae
</td>

<td style="text-align:left;">

Pseudodiaptomus
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

edf230d3cfdfe5fdfe08398b323e331e
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

393
</td>

<td style="text-align:right;">

629
</td>

<td style="text-align:right;">

6
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Calanoida
</td>

<td style="text-align:left;">

Pseudodiaptomidae
</td>

<td style="text-align:left;">

Pseudodiaptomus
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

c53143a88d02fe4cb7ded96615189f96
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

209
</td>

<td style="text-align:right;">

318
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Calanoida
</td>

<td style="text-align:left;">

Pseudodiaptomidae
</td>

<td style="text-align:left;">

Pseudodiaptomus
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

9c53f25d7154a3bfeab2f24c67c265de
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

155
</td>

<td style="text-align:right;">

173
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Calanoida
</td>

<td style="text-align:left;">

Pseudodiaptomidae
</td>

<td style="text-align:left;">

Pseudodiaptomus
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

d66498164ed69f576ae1c39a669ea895
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

40
</td>

<td style="text-align:right;">

54
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Hexanauplia
</td>

<td style="text-align:left;">

Calanoida
</td>

<td style="text-align:left;">

Pseudodiaptomidae
</td>

<td style="text-align:left;">

Pseudodiaptomus
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

544c270523ae14923f645a750c8dfab9
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

9
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Bryozoa
</td>

<td style="text-align:left;">

Gymnolaemata
</td>

<td style="text-align:left;">

Cheilostomatida
</td>

<td style="text-align:left;">

Membraniporidae
</td>

<td style="text-align:left;">

Membranipora
</td>

<td style="text-align:left;">

Membranipora membranacea
</td>

<td style="text-align:left;">

359e6ca0da39a64e0e205dc2b0aadc9e
</td>

<td style="text-align:right;">

0.945
</td>

<td style="text-align:right;">

30
</td>

<td style="text-align:right;">

28
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Chordata
</td>

<td style="text-align:left;">

Actinopteri
</td>

<td style="text-align:left;">

Clupeiformes
</td>

<td style="text-align:left;">

Clupeidae
</td>

<td style="text-align:left;">

Dorosoma
</td>

<td style="text-align:left;">

Dorosoma cepedianum
</td>

<td style="text-align:left;">

814aa35f82a0c7044f0b4e1d68d21bdd
</td>

<td style="text-align:right;">

0.940
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Gastropoda
</td>

<td style="text-align:left;">

Cephalaspidea
</td>

<td style="text-align:left;">

Philinidae
</td>

<td style="text-align:left;">

Philine
</td>

<td style="text-align:left;">

Philine auriformis
</td>

<td style="text-align:left;">

5e2b8ef539876d9c37bdfdbf797959f2
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

13
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Gastropoda
</td>

<td style="text-align:left;">

Cephalaspidea
</td>

<td style="text-align:left;">

Philinidae
</td>

<td style="text-align:left;">

Philine
</td>

<td style="text-align:left;">

Philine auriformis
</td>

<td style="text-align:left;">

0088fd1659cbed03babedf420ce8fcca
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

8
</td>

<td style="text-align:right;">

14
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Gastropoda
</td>

<td style="text-align:left;">

Cephalaspidea
</td>

<td style="text-align:left;">

Philinidae
</td>

<td style="text-align:left;">

Philine
</td>

<td style="text-align:left;">

Philine auriformis
</td>

<td style="text-align:left;">

93968353e78cbde33ef1542359c07d26
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

4
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Gastropoda
</td>

<td style="text-align:left;">

Cephalaspidea
</td>

<td style="text-align:left;">

Philinidae
</td>

<td style="text-align:left;">

Philine
</td>

<td style="text-align:left;">

Philine auriformis
</td>

<td style="text-align:left;">

1748c13dbef4be5397d86ac3cb58bb91
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

11
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Bivalvia
</td>

<td style="text-align:left;">

Cardiida
</td>

<td style="text-align:left;">

Semelidae
</td>

<td style="text-align:left;">

Theora
</td>

<td style="text-align:left;">

Theora lubrica
</td>

<td style="text-align:left;">

98fc6233e9aee07b3d1d86808be510b0
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

39
</td>

<td style="text-align:right;">

68
</td>

<td style="text-align:right;">

8
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Bivalvia
</td>

<td style="text-align:left;">

Cardiida
</td>

<td style="text-align:left;">

Semelidae
</td>

<td style="text-align:left;">

Theora
</td>

<td style="text-align:left;">

Theora lubrica
</td>

<td style="text-align:left;">

6d7d0457fe7c46cc1d2ba20d5e6c4403
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

4
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

6cc24d6367f6d9486fdee9ec6743d0f6
</td>

<td style="text-align:right;">

0.958
</td>

<td style="text-align:right;">

1052
</td>

<td style="text-align:right;">

1792
</td>

<td style="text-align:right;">

10
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

4a2f850526e9c4c4bcb28555c6bde4e6
</td>

<td style="text-align:right;">

0.991
</td>

<td style="text-align:right;">

542
</td>

<td style="text-align:right;">

849
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

d3bf937afe029c26fac9ab6b982d3b11
</td>

<td style="text-align:right;">

0.871
</td>

<td style="text-align:right;">

182
</td>

<td style="text-align:right;">

328
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

40f934c5d033632e89ea9af747f4f953
</td>

<td style="text-align:right;">

0.991
</td>

<td style="text-align:right;">

61
</td>

<td style="text-align:right;">

115
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

4cc20d275239115ace3d2cb1051774e7
</td>

<td style="text-align:right;">

0.788
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Bryozoa
</td>

<td style="text-align:left;">

Gymnolaemata
</td>

<td style="text-align:left;">

Ctenostomatida
</td>

<td style="text-align:left;">

Ctenostomatida
</td>

<td style="text-align:left;">

Ctenostomatida
</td>

<td style="text-align:left;">

Anguinella palmata
</td>

<td style="text-align:left;">

0c1d1f50c103dd7481e016fede839aa3
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

24
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Bryozoa
</td>

<td style="text-align:left;">

Gymnolaemata
</td>

<td style="text-align:left;">

Ctenostomatida
</td>

<td style="text-align:left;">

Ctenostomatida
</td>

<td style="text-align:left;">

Ctenostomatida
</td>

<td style="text-align:left;">

Anguinella palmata
</td>

<td style="text-align:left;">

506a7a326aa5e8db8214a47002ccde84
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

4
</td>

<td style="text-align:right;">

18
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Chordata
</td>

<td style="text-align:left;">

Arachnida
</td>

<td style="text-align:left;">

Opiliones
</td>

<td style="text-align:left;">

Opiliones
</td>

<td style="text-align:left;">

Opiliones
</td>

<td style="text-align:left;">

Ciona intestinalis
</td>

<td style="text-align:left;">

213578c85d82b2f9c79ed8669a4282ee
</td>

<td style="text-align:right;">

0.805
</td>

<td style="text-align:right;">

24
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Bivalvia
</td>

<td style="text-align:left;">

Pectinoida
</td>

<td style="text-align:left;">

Pectinoida
</td>

<td style="text-align:left;">

Pectinoida
</td>

<td style="text-align:left;">

Argopecten irradians
</td>

<td style="text-align:left;">

b179b0520c16365351a6ff90fee325ef
</td>

<td style="text-align:right;">

0.760
</td>

<td style="text-align:right;">

12
</td>

<td style="text-align:right;">

23
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Maxillopoda
</td>

<td style="text-align:left;">

Sessilia
</td>

<td style="text-align:left;">

Sessilia
</td>

<td style="text-align:left;">

Sessilia
</td>

<td style="text-align:left;">

Amphibalanus amphitrite
</td>

<td style="text-align:left;">

38a06d840bfcbac279d356fdff027ee5
</td>

<td style="text-align:right;">

0.891
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

f3f9979a4cf7c7900d8822c1e5958dc1
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

140
</td>

<td style="text-align:right;">

483
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

9e91f29a96632e07fd12c696465f7bf8
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

119
</td>

<td style="text-align:right;">

265
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

0652e2623724bc806b6f743103992cb3
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

73
</td>

<td style="text-align:right;">

243
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

f887af34f5cb52d9fa5a7f6c3aa25fc1
</td>

<td style="text-align:right;">

0.995
</td>

<td style="text-align:right;">

65
</td>

<td style="text-align:right;">

272
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

0180b2135d01de964e5691b79cb3dafb
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

64
</td>

<td style="text-align:right;">

243
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

a9bf7838eb06da648280f22a68d47be5
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

60
</td>

<td style="text-align:right;">

182
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

aece0f5b019fbb9e53e3d0c458f4047f
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

58
</td>

<td style="text-align:right;">

265
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

4546db6d3ecf316f050397023a9e2277
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

53
</td>

<td style="text-align:right;">

185
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

f19b2acd3136f993f45374553d0f3b10
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

47
</td>

<td style="text-align:right;">

105
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

2979f27477eb633bf37d112fa88e1208
</td>

<td style="text-align:right;">

0.995
</td>

<td style="text-align:right;">

43
</td>

<td style="text-align:right;">

164
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

9ca1f7ff55ad68b001195a483308b341
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

43
</td>

<td style="text-align:right;">

89
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

a91356030345b9ec76f5e7cfb70b274d
</td>

<td style="text-align:right;">

0.995
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

160
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

f4d783161ccddc511cd4b226fbdce65d
</td>

<td style="text-align:right;">

0.996
</td>

<td style="text-align:right;">

41
</td>

<td style="text-align:right;">

102
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

2e457db0b38f1fed24c32e157a735d81
</td>

<td style="text-align:right;">

0.995
</td>

<td style="text-align:right;">

40
</td>

<td style="text-align:right;">

100
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

29dcc432ddf53f81f37de3cfe6c7e8cf
</td>

<td style="text-align:right;">

0.979
</td>

<td style="text-align:right;">

36
</td>

<td style="text-align:right;">

118
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

335a57eead236ad08abc6a44a1ddf880
</td>

<td style="text-align:right;">

0.998
</td>

<td style="text-align:right;">

36
</td>

<td style="text-align:right;">

96
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

f73965f5bce9b7260e29537bd1b010d1
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

36
</td>

<td style="text-align:right;">

129
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

e44092ebf1f0d1a4ed90f0fc90d12136
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

34
</td>

<td style="text-align:right;">

184
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

eeac049acaffaedbb0d8ee1b6325dca7
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

116
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

fb544fb32abbe5a5e24512e259a37b4c
</td>

<td style="text-align:right;">

0.998
</td>

<td style="text-align:right;">

30
</td>

<td style="text-align:right;">

59
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

8e385c77f19c659b6616b2aa2b78b80b
</td>

<td style="text-align:right;">

0.995
</td>

<td style="text-align:right;">

29
</td>

<td style="text-align:right;">

70
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

87c3c333e402a85dd54d108e1bf60c48
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

28
</td>

<td style="text-align:right;">

87
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

3ccc553f6b0d67cc064f02162e33f83a
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

27
</td>

<td style="text-align:right;">

82
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

c573c0d0c540b19f42e4b19aeb73a752
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

27
</td>

<td style="text-align:right;">

106
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

565e81d4d38da8a44c3fa47dd7941a62
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

25
</td>

<td style="text-align:right;">

84
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

63c608a831c64b5279e607cdfeee09c4
</td>

<td style="text-align:right;">

0.996
</td>

<td style="text-align:right;">

24
</td>

<td style="text-align:right;">

62
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

cfb2af6aba7dc9d07c4c3fe090a028cc
</td>

<td style="text-align:right;">

0.996
</td>

<td style="text-align:right;">

21
</td>

<td style="text-align:right;">

45
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

2b33a3a7845f38169e2bc8d70031907d
</td>

<td style="text-align:right;">

0.996
</td>

<td style="text-align:right;">

19
</td>

<td style="text-align:right;">

91
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

cf283decc12ea8e6124ea6eaed05fbb4
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

17
</td>

<td style="text-align:right;">

62
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

b3c1abd4aee19c7d207bf87bf38dc8b0
</td>

<td style="text-align:right;">

0.985
</td>

<td style="text-align:right;">

15
</td>

<td style="text-align:right;">

44
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

39566213331888538ddc5459d613ac9d
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

13
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

1e50d92d032c2d145dae37b8773f64b0
</td>

<td style="text-align:right;">

0.984
</td>

<td style="text-align:right;">

10
</td>

<td style="text-align:right;">

45
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

9e865ba5700a5defff8a860c01ebed17
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

9
</td>

<td style="text-align:right;">

30
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

939632f0297b2ecb7b494c93a6c0c15a
</td>

<td style="text-align:right;">

0.995
</td>

<td style="text-align:right;">

8
</td>

<td style="text-align:right;">

32
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

a4393809a9476fc5282976dcb9a34cec
</td>

<td style="text-align:right;">

0.985
</td>

<td style="text-align:right;">

8
</td>

<td style="text-align:right;">

30
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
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

Pseudodiaptomus marinus
</td>

<td style="text-align:left;">

e34e4ca60b439356157d3cd121337c5f
</td>

<td style="text-align:right;">

0.996
</td>

<td style="text-align:right;">

8
</td>

<td style="text-align:right;">

53
</td>

<td style="text-align:right;">

1
</td>

</tr>

</tbody>

</table>

</div>

``` r
write.csv(table_S3, "R output/Table_S3_non_native_ASVs.csv", row.names = FALSE)


#Species-level summary: this is what Table 5 is counted from
table_S3_species <- table_S3 %>%
  group_by(Marker, Phylum, Species) %>%
  dplyr::summarize(n_ASVs = n(),
                   Confidence_min = min(Confidence),
                   Confidence_max = max(Confidence),
                   Reads_rarefied = sum(Reads_rarefied),
                   Reads_raw = sum(Reads_raw),
                   Samples_detected = max(Samples_detected),
                   .groups = "drop")

knitr::kable(table_S3_species, caption = "Non-native species per marker (basis for Table 5)") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Non-native species per marker (basis for Table 5)
</caption>

<thead>

<tr>

<th style="text-align:left;">

Marker
</th>

<th style="text-align:left;">

Phylum
</th>

<th style="text-align:left;">

Species
</th>

<th style="text-align:right;">

n_ASVs
</th>

<th style="text-align:right;">

Confidence_min
</th>

<th style="text-align:right;">

Confidence_max
</th>

<th style="text-align:right;">

Reads_rarefied
</th>

<th style="text-align:right;">

Reads_raw
</th>

<th style="text-align:right;">

Samples_detected
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Hydroides elegans
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

12
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Myrianida pentadentata
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

860
</td>

<td style="text-align:right;">

1591
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Annelida
</td>

<td style="text-align:left;">

Pseudopolydora paucibranchiata
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Amphibalanus amphitrite
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

7
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Oithona davisae
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

17
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:right;">

6
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

2253
</td>

<td style="text-align:right;">

3225
</td>

<td style="text-align:right;">

12
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Bryozoa
</td>

<td style="text-align:left;">

Membranipora membranacea
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

0.945
</td>

<td style="text-align:right;">

0.945
</td>

<td style="text-align:right;">

30
</td>

<td style="text-align:right;">

28
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Chordata
</td>

<td style="text-align:left;">

Dorosoma cepedianum
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

0.940
</td>

<td style="text-align:right;">

0.940
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Philine auriformis
</td>

<td style="text-align:right;">

4
</td>

<td style="text-align:right;">

0.999
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

43
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

COI
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Theora lubrica
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

42
</td>

<td style="text-align:right;">

72
</td>

<td style="text-align:right;">

8
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

0.788
</td>

<td style="text-align:right;">

0.991
</td>

<td style="text-align:right;">

1839
</td>

<td style="text-align:right;">

3087
</td>

<td style="text-align:right;">

10
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Bryozoa
</td>

<td style="text-align:left;">

Anguinella palmata
</td>

<td style="text-align:right;">

2
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

11
</td>

<td style="text-align:right;">

42
</td>

<td style="text-align:right;">

3
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Chordata
</td>

<td style="text-align:left;">

Ciona intestinalis
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

0.805
</td>

<td style="text-align:right;">

0.805
</td>

<td style="text-align:right;">

24
</td>

<td style="text-align:right;">

33
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

SSU
</td>

<td style="text-align:left;">

Mollusca
</td>

<td style="text-align:left;">

Argopecten irradians
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

0.760
</td>

<td style="text-align:right;">

0.760
</td>

<td style="text-align:right;">

12
</td>

<td style="text-align:right;">

23
</td>

<td style="text-align:right;">

2
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Amphibalanus amphitrite
</td>

<td style="text-align:right;">

1
</td>

<td style="text-align:right;">

0.891
</td>

<td style="text-align:right;">

0.891
</td>

<td style="text-align:right;">

3
</td>

<td style="text-align:right;">

5
</td>

<td style="text-align:right;">

1
</td>

</tr>

<tr>

<td style="text-align:left;">

all18S
</td>

<td style="text-align:left;">

Arthropoda
</td>

<td style="text-align:left;">

Pseudodiaptomus marinus
</td>

<td style="text-align:right;">

36
</td>

<td style="text-align:right;">

0.979
</td>

<td style="text-align:right;">

1.000
</td>

<td style="text-align:right;">

1380
</td>

<td style="text-align:right;">

4516
</td>

<td style="text-align:right;">

1
</td>

</tr>

</tbody>

</table>

``` r
write.csv(table_S3_species, "R output/Table_S3_non_native_species.csv", row.names = FALSE)


#Table 5 counts, and the number of UNIQUE species across markers
table5_check <- table_S3_species %>%
  dplyr::count(Phylum, Marker) %>%
  pivot_wider(names_from = Marker, values_from = n, values_fill = 0)

cat("Table 5 (recomputed):
"); print(as.data.frame(table5_check))
```

    ## Table 5 (recomputed):

    ##       Phylum COI SSU all18S
    ## 1   Annelida   3   0      0
    ## 2 Arthropoda   3   1      2
    ## 3    Bryozoa   1   1      0
    ## 4   Chordata   1   1      0
    ## 5   Mollusca   2   1      0

``` r
cat("
Per-marker totals:
")
```

    ## 
    ## Per-marker totals:

``` r
print(table_S3_species %>% dplyr::count(Marker, name = "Species"))
```

    ## # A tibble: 3 × 2
    ##   Marker Species
    ##   <chr>    <int>
    ## 1 COI         10
    ## 2 SSU          4
    ## 3 all18S       2

``` r
cat("
Unique non-native species across all markers:",
    n_distinct(table_S3_species$Species), "
")
```

    ## 
    ## Unique non-native species across all markers: 13

``` r
cat("Species detected by more than one marker:
")
```

    ## Species detected by more than one marker:

``` r
print(table_S3_species %>% dplyr::count(Species, name = "n_markers") %>% dplyr::filter(n_markers > 1))
```

    ## # A tibble: 2 × 2
    ##   Species                 n_markers
    ##   <chr>                       <int>
    ## 1 Amphibalanus amphitrite         2
    ## 2 Pseudodiaptomus marinus         3

# 16 Table 4

Species-level assignments per phylum per marker, regenerated from the
data rather than tallied by hand. Counts use the same accepted-species
lists as the intersection analysis above (`taxa_*_sp_only`), so the
exclusions applied here are identical to those used elsewhere in the
document. Phylum labels are corrected against the World Register of
Marine Species (WoRMS) where the reference database disagrees. A value
of 0 means the phylum was detected by that marker but no member was
assigned at species level; “-” means the phylum was not detected by that
marker at all.

``` r
#WoRMS-checked phylum corrections (same lookup as the Table S3 chunk)
phylum_fix_t4 <- c("Ciona intestinalis" = "Chordata")

#Placeholder phylum labels created by tax_fix; excluded from the table
placeholder_phylum <- "^Un[.]|^Unassigned|Kingdom$|Phylum$"

#Species-level assignments per phylum for one marker.
#sp_only is that marker's accepted species list from the intersection analysis.
phylum_species_counts <- function(ps, sp_only, marker) {
  #drop any taxa left with zero reads after rarefying
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)

  tax <- as.data.frame(tax_table(ps)) %>%
    rownames_to_column("Feature_ID") %>%
    mutate(Species = gsub("_", " ", Species),
           Phylum  = ifelse(Species %in% names(phylum_fix_t4),
                            phylum_fix_t4[Species], as.character(Phylum))) %>%
    dplyr::filter(!grepl(placeholder_phylum, Phylum))

  #phyla detected by this marker at ANY taxonomic rank -> distinguishes 0 from "-"
  detected <- tibble(Phylum = sort(unique(tax$Phylum)))

  #species-level assignments only, each unique species name counted once
  assigned <- tax %>%
    dplyr::filter(Species %in% sp_only) %>%
    distinct(Phylum, Species) %>%
    dplyr::count(Phylum, name = "n")

  detected %>%
    left_join(assigned, by = "Phylum") %>%
    mutate(n = ifelse(is.na(n), 0L, as.integer(n)),
           Marker = marker)
}

table4_long <- bind_rows(
  phylum_species_counts(all18S_rare, taxa_all18S_sp_only$Species, "all18S"),
  phylum_species_counts(SSU_rare,    taxa_SSU_sp_only$Species,    "SSU"),
  phylum_species_counts(Leray_rare,  taxa_Leray_sp_only$Species,  "COI"))

#Wide form; NA means the phylum was not detected by that marker at all
table4_wide <- table4_long %>%
  dplyr::select(Phylum, Marker, n) %>%
  pivot_wider(names_from = Marker, values_from = n) %>%
  arrange(Phylum)

#Column totals: sum of species-level assignments per marker
table4_totals <- table4_long %>%
  group_by(Marker) %>%
  dplyr::summarize(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = Marker, values_from = n) %>%
  mutate(Phylum = "Total")

table4 <- bind_rows(table4_wide, table4_totals) %>%
  dplyr::select(Phylum, all18S, SSU, COI) %>%
  mutate(across(c(all18S, SSU, COI),
                ~ ifelse(is.na(.x), "-", as.character(.x))))

knitr::kable(table4,
             caption = "Table 4. Species-level assignments in each phylum per marker") %>%
  kableExtra::kable_styling("striped")
```

<table class="table table-striped" style="color: black; margin-left: auto; margin-right: auto;">

<caption>

Table 4. Species-level assignments in each phylum per marker
</caption>

<thead>

<tr>

<th style="text-align:left;">

Phylum
</th>

<th style="text-align:left;">

all18S
</th>

<th style="text-align:left;">

SSU
</th>

<th style="text-align:left;">

COI
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

Amoebozoa
</td>

<td style="text-align:left;">

- </td>

  <td style="text-align:left;">

  1
  </td>

  <td style="text-align:left;">

  - </td>

    </tr>

    <tr>

    <td style="text-align:left;">

    Annelida
    </td>

    <td style="text-align:left;">

    7
    </td>

    <td style="text-align:left;">

    12
    </td>

    <td style="text-align:left;">

    21
    </td>

    </tr>

    <tr>

    <td style="text-align:left;">

    Arthropoda
    </td>

    <td style="text-align:left;">

    11
    </td>

    <td style="text-align:left;">

    13
    </td>

    <td style="text-align:left;">

    27
    </td>

    </tr>

    <tr>

    <td style="text-align:left;">

    Ascomycota
    </td>

    <td style="text-align:left;">

    - </td>

      <td style="text-align:left;">

      0
      </td>

      <td style="text-align:left;">

      0
      </td>

      </tr>

      <tr>

      <td style="text-align:left;">

      Basidiomycota
      </td>

      <td style="text-align:left;">

      - </td>

        <td style="text-align:left;">

        - </td>

          <td style="text-align:left;">

          1
          </td>

          </tr>

          <tr>

          <td style="text-align:left;">

          Bicosoecida
          </td>

          <td style="text-align:left;">

          1
          </td>

          <td style="text-align:left;">

          - </td>

            <td style="text-align:left;">

            - </td>

              </tr>

              <tr>

              <td style="text-align:left;">

              Bryozoa
              </td>

              <td style="text-align:left;">

              1
              </td>

              <td style="text-align:left;">

              1
              </td>

              <td style="text-align:left;">

              1
              </td>

              </tr>

              <tr>

              <td style="text-align:left;">

              Cercozoa
              </td>

              <td style="text-align:left;">

              2
              </td>

              <td style="text-align:left;">

              1
              </td>

              <td style="text-align:left;">

              - </td>

                </tr>

                <tr>

                <td style="text-align:left;">

                Chaetognatha
                </td>

                <td style="text-align:left;">

                0
                </td>

                <td style="text-align:left;">

                1
                </td>

                <td style="text-align:left;">

                0
                </td>

                </tr>

                <tr>

                <td style="text-align:left;">

                Chordata
                </td>

                <td style="text-align:left;">

                0
                </td>

                <td style="text-align:left;">

                1
                </td>

                <td style="text-align:left;">

                2
                </td>

                </tr>

                <tr>

                <td style="text-align:left;">

                Cnidaria
                </td>

                <td style="text-align:left;">

                0
                </td>

                <td style="text-align:left;">

                2
                </td>

                <td style="text-align:left;">

                5
                </td>

                </tr>

                <tr>

                <td style="text-align:left;">

                Diatomea
                </td>

                <td style="text-align:left;">

                - </td>

                  <td style="text-align:left;">

                  0
                  </td>

                  <td style="text-align:left;">

                  - </td>

                    </tr>

                    <tr>

                    <td style="text-align:left;">

                    Echinodermata
                    </td>

                    <td style="text-align:left;">

                    0
                    </td>

                    <td style="text-align:left;">

                    2
                    </td>

                    <td style="text-align:left;">

                    6
                    </td>

                    </tr>

                    <tr>

                    <td style="text-align:left;">

                    Entoprocta
                    </td>

                    <td style="text-align:left;">

                    0
                    </td>

                    <td style="text-align:left;">

                    - </td>

                      <td style="text-align:left;">

                      1
                      </td>

                      </tr>

                      <tr>

                      <td style="text-align:left;">

                      Haptophyta
                      </td>

                      <td style="text-align:left;">

                      1
                      </td>

                      <td style="text-align:left;">

                      1
                      </td>

                      <td style="text-align:left;">

                      1
                      </td>

                      </tr>

                      <tr>

                      <td style="text-align:left;">

                      Hemichordata
                      </td>

                      <td style="text-align:left;">

                      - </td>

                        <td style="text-align:left;">

                        0
                        </td>

                        <td style="text-align:left;">

                        0
                        </td>

                        </tr>

                        <tr>

                        <td style="text-align:left;">

                        Heterokontophyta
                        </td>

                        <td style="text-align:left;">

                        9
                        </td>

                        <td style="text-align:left;">

                        7
                        </td>

                        <td style="text-align:left;">

                        4
                        </td>

                        </tr>

                        <tr>

                        <td style="text-align:left;">

                        Holozoa
                        </td>

                        <td style="text-align:left;">

                        - </td>

                          <td style="text-align:left;">

                          0
                          </td>

                          <td style="text-align:left;">

                          - </td>

                            </tr>

                            <tr>

                            <td style="text-align:left;">

                            Labyrinthulomycetes
                            </td>

                            <td style="text-align:left;">

                            0
                            </td>

                            <td style="text-align:left;">

                            - </td>

                              <td style="text-align:left;">

                              - </td>

                                </tr>

                                <tr>

                                <td style="text-align:left;">

                                Mollusca
                                </td>

                                <td style="text-align:left;">

                                5
                                </td>

                                <td style="text-align:left;">

                                12
                                </td>

                                <td style="text-align:left;">

                                33
                                </td>

                                </tr>

                                <tr>

                                <td style="text-align:left;">

                                Myzozoa
                                </td>

                                <td style="text-align:left;">

                                0
                                </td>

                                <td style="text-align:left;">

                                1
                                </td>

                                <td style="text-align:left;">

                                0
                                </td>

                                </tr>

                                <tr>

                                <td style="text-align:left;">

                                Nematoda
                                </td>

                                <td style="text-align:left;">

                                1
                                </td>

                                <td style="text-align:left;">

                                0
                                </td>

                                <td style="text-align:left;">

                                0
                                </td>

                                </tr>

                                <tr>

                                <td style="text-align:left;">

                                Nemertea
                                </td>

                                <td style="text-align:left;">

                                1
                                </td>

                                <td style="text-align:left;">

                                1
                                </td>

                                <td style="text-align:left;">

                                1
                                </td>

                                </tr>

                                <tr>

                                <td style="text-align:left;">

                                Ochrophyta
                                </td>

                                <td style="text-align:left;">

                                - </td>

                                  <td style="text-align:left;">

                                  1
                                  </td>

                                  <td style="text-align:left;">

                                  1
                                  </td>

                                  </tr>

                                  <tr>

                                  <td style="text-align:left;">

                                  Phoronida
                                  </td>

                                  <td style="text-align:left;">

                                  - </td>

                                    <td style="text-align:left;">

                                    3
                                    </td>

                                    <td style="text-align:left;">

                                    0
                                    </td>

                                    </tr>

                                    <tr>

                                    <td style="text-align:left;">

                                    Platyhelminthes
                                    </td>

                                    <td style="text-align:left;">

                                    2
                                    </td>

                                    <td style="text-align:left;">

                                    1
                                    </td>

                                    <td style="text-align:left;">

                                    2
                                    </td>

                                    </tr>

                                    <tr>

                                    <td style="text-align:left;">

                                    Retaria
                                    </td>

                                    <td style="text-align:left;">

                                    - </td>

                                      <td style="text-align:left;">

                                      0
                                      </td>

                                      <td style="text-align:left;">

                                      - </td>

                                        </tr>

                                        <tr>

                                        <td style="text-align:left;">

                                        Rhodophyta
                                        </td>

                                        <td style="text-align:left;">

                                        - </td>

                                          <td style="text-align:left;">

                                          - </td>

                                            <td style="text-align:left;">

                                            1
                                            </td>

                                            </tr>

                                            <tr>

                                            <td style="text-align:left;">

                                            Total
                                            </td>

                                            <td style="text-align:left;">

                                            41
                                            </td>

                                            <td style="text-align:left;">

                                            61
                                            </td>

                                            <td style="text-align:left;">

                                            107
                                            </td>

                                            </tr>

                                            </tbody>

                                            </table>

``` r
write.csv(table4, "R output/table4_species_per_phylum.csv", row.names = FALSE)


#Cross-checks: these should agree with confidence_sensitivity.csv at threshold 0.7
cat("\nPhyla in table:", nrow(table4_wide), "\n")
```

    ## 
    ## Phyla in table: 28

``` r
cat("Per-marker totals:\n")
```

    ## Per-marker totals:

``` r
print(as.data.frame(table4_totals))
```

    ##   COI SSU all18S Phylum
    ## 1 107  61     41  Total

``` r
cat("\nUnique species across markers (union):",
    n_distinct(c(taxa_all18S_sp_only$Species,
                 taxa_SSU_sp_only$Species,
                 taxa_Leray_sp_only$Species)), "\n")
```

    ## 
    ## Unique species across markers (union): 183

``` r
cat("Species shared by all three markers:",
    length(Reduce(intersect, list(taxa_all18S_sp_only$Species,
                                  taxa_SSU_sp_only$Species,
                                  taxa_Leray_sp_only$Species))), "\n")
```

    ## Species shared by all three markers: 2

# 17 Export tables to Excel

Writes every numbered table in the manuscript and supplement to two
Excel workbooks, one sheet per table, so values can be pasted into Word
rather than transcribed by hand. Run this chunk last: it depends on
objects created throughout the document.

Tables S2, S3 and S5 are assembled here from the test objects and the
iNEXT output, because those analyses print to the console rather than
producing a tidy data frame.

``` r
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

set.seed(163984)  #reproducible bootstrap CIs

## ---- Table 5: non-native species per phylum per marker -------------------
table5 <- table5_check %>%
  dplyr::select(Phylum, any_of(c("all18S", "SSU", "COI"))) %>%
  mutate(across(any_of(c("all18S", "SSU", "COI")),
                ~ ifelse(is.na(.x) | .x == 0, "-", as.character(.x))))

table5_totals <- table_S3_species %>%
  dplyr::count(Marker, name = "n") %>%
  pivot_wider(names_from = Marker, values_from = n) %>%
  mutate(Phylum = "Total") %>%
  dplyr::select(Phylum, any_of(c("all18S", "SSU", "COI"))) %>%
  mutate(across(any_of(c("all18S", "SSU", "COI")), as.character))

table5_unique <- tibble(Phylum = "Unique species across markers",
                        all18S = "", SSU = "",
                        COI    = as.character(n_distinct(table_S3_species$Species)))

table5_final <- bind_rows(table5, table5_totals, table5_unique)

## ---- Table S2: tank Wilcoxon tests ---------------------------------------
tidy_wilcox <- function(x, marker, measure) {
  data.frame(Marker = marker, Measure = measure,
             W = unname(x$statistic), p_value = x$p.value)
}
tableS2 <- bind_rows(
  tidy_wilcox(wilcoxon_shannon_tank_all18S,  "all18S", "Shannon"),
  tidy_wilcox(wilcoxon_observed_tank_all18S, "all18S", "Observed"),
  tidy_wilcox(wilcoxon_shannon_tank_SSU,     "SSU",    "Shannon"),
  tidy_wilcox(wilcoxon_observed_tank_SSU,    "SSU",    "Observed"),
  tidy_wilcox(wilcoxon_shannon_tank_Leray,   "COI",    "Shannon"),
  tidy_wilcox(wilcoxon_observed_tank_Leray,  "COI",    "Observed"))

## ---- Table S3: pairwise Wilcoxon between markers -------------------------
#marker.rich.wil and marker.shan.wil were converted to data frames earlier
tableS3_richness <- marker.rich.wil %>% rownames_to_column("Comparison")
tableS3_shannon  <- marker.shan.wil %>% rownames_to_column("Comparison")

## ---- Table S5: non-native coverage ---------------------------------------
nis_labels <- c(SSU = "SSU", Leray = "COI")

tableS5a <- purrr::map_dfr(c(0.50, 0.90, 0.95, 0.99), function(lvl) {
  estimateD(iNEXT_all_NIS, datatype = "incidence_freq",
            base = "coverage", level = lvl, conf = 0.95) %>%
    dplyr::filter(Order.q == 0) %>%
    transmute(Locus         = unname(nis_labels[as.character(Assemblage)]),
              Coverage      = paste0(lvl * 100, "%"),
              Samples_exact = t,
              Samples       = round(t))
}) %>%
  left_join(tibble(Locus = c("SSU", "COI"), Observed_n = c(20, 15)), by = "Locus") %>%
  mutate(Uncertain = Samples_exact > 2 * Observed_n,
         Samples   = ifelse(Uncertain, paste0(Samples, "*"), as.character(Samples)))

tableS5a_wide <- tableS5a %>%
  dplyr::select(Locus, Coverage, Samples) %>%
  pivot_wider(names_from = Coverage, values_from = Samples)

tableS5b <- purrr::map_dfr(1:5, function(n) {
  estimateD(iNEXT_all_NIS, datatype = "incidence_freq",
            base = "size", level = n, conf = 0.95) %>%
    dplyr::filter(Order.q == 0) %>%
    transmute(Locus   = unname(nis_labels[as.character(Assemblage)]),
              Samples = n,
              Percent = round(SC * 100))
}) %>%
  pivot_wider(names_from = Samples, values_from = Percent)

## ---- Write the workbooks -------------------------------------------------
manuscript_tables <- list(
  "Table 2"           = table2_species,
  "Table 3"           = table3_species,
  "Table 4"           = table4,
  "Table 5"           = table5_final)

supplementary_tables <- list(
  "Table S1 confidence"  = confidence_sensitivity,
  "Table S2 tank"        = tableS2,
  "Table S3a richness"   = tableS3_richness,
  "Table S3b Shannon"    = tableS3_shannon,
  "Table S4 non-native"  = table_S3_species,
  "Table S4 ASV level"   = table_S3,
  "Table S5a samples"    = tableS5a_wide,
  "Table S5b coverage"   = tableS5b,
  "Table S6a samples"    = tableS6a_wide,
  "Table S6b coverage"   = tableS6b_wide,
  "OTU richness"         = otu_richness,
  "OTU richness combined" = otu_richness_combined,
  "OTU coverage combined" = otu_combined_coverage,
  "ASV assignment rate"  = asv_assignment,
  "Singleton removal"    = singleton_summary)

write_xlsx(manuscript_tables,    "R output/Manuscript_tables.xlsx")
write_xlsx(supplementary_tables, "R output/Supplementary_tables.xlsx")

cat("wrote R output/Manuscript_tables.xlsx (", length(manuscript_tables), "sheets )\n")
```

    ## wrote R output/Manuscript_tables.xlsx ( 4 sheets )

``` r
cat("wrote R output/Supplementary_tables.xlsx (", length(supplementary_tables), "sheets )\n")
```

    ## wrote R output/Supplementary_tables.xlsx ( 15 sheets )

# 18 Session information

Recorded on every knit, so the exact environment that produced these
results is documented alongside them. Package versions and sources are
pinned in renv.lock; run renv::restore() to reproduce the library. See
the README.

``` r
cat("Knit:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
```

    ## Knit: 2026-11-03 11:57:46 EST

``` r
sessionInfo()
```

    ## R version 4.5.2 (2025-10-31 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26100)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United States.utf8 
    ## [2] LC_CTYPE=English_United States.utf8   
    ## [3] LC_MONETARY=English_United States.utf8
    ## [4] LC_NUMERIC=C                          
    ## [5] LC_TIME=English_United States.utf8    
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    grid      stats     graphics  grDevices datasets  utils    
    ## [8] methods   base     
    ## 
    ## other attached packages:
    ##  [1] writexl_1.5.4                iNEXT_3.0.2                 
    ##  [3] microbiome_1.32.0            dada2_1.38.0                
    ##  [5] Rcpp_1.1.1-1                 DECIPHER_3.6.0              
    ##  [7] Biostrings_2.78.0            XVector_0.50.0              
    ##  [9] speedyseq_0.5.3.9021         SuperExactTest_1.2.0        
    ## [11] microViz_0.13.1              kableExtra_1.4.0            
    ## [13] ggh4x_0.3.1                  lubridate_1.9.5             
    ## [15] forcats_1.0.1                stringr_1.6.0               
    ## [17] purrr_1.2.2                  readr_2.2.0                 
    ## [19] tidyverse_2.0.0              tibble_3.3.1                
    ## [21] seecolor_0.2.0               plotly_4.12.0               
    ## [23] ComplexHeatmap_2.26.1        RColorBrewer_1.1-3          
    ## [25] patchwork_1.3.2              DESeq2_1.50.2               
    ## [27] SummarizedExperiment_1.40.0  Biobase_2.70.0              
    ## [29] MatrixGenerics_1.22.0        matrixStats_1.5.0           
    ## [31] GenomicRanges_1.62.1         Seqinfo_1.0.0               
    ## [33] IRanges_2.44.0               S4Vectors_0.48.0            
    ## [35] BiocGenerics_0.56.0          generics_0.1.4              
    ## [37] viridis_0.6.5                viridisLite_0.4.3           
    ## [39] tidyr_1.3.2                  ranacapa_0.1.0              
    ## [41] phyloseq.extended_0.0.0.9000 phyloseq_1.54.2             
    ## [43] reshape2_1.4.5               scales_1.4.0                
    ## [45] dplyr_1.2.1                  plyr_1.8.9                  
    ## [47] vegan_2.7-3                  permute_0.9-10              
    ## [49] ggplot2_4.0.3                qiime2R_0.99.6              
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] rstudioapi_0.19.0        jsonlite_2.0.0           shape_1.4.6.1           
    ##   [4] magrittr_2.0.4           farver_2.1.2             rmarkdown_2.31          
    ##   [7] GlobalOptions_0.1.4      vctrs_0.7.1              multtest_2.66.0         
    ##  [10] Rsamtools_2.26.0         base64enc_0.1-6          htmltools_0.5.9         
    ##  [13] S4Arrays_1.10.1          truncnorm_1.0-9          Rhdf5lib_1.32.0         
    ##  [16] SparseArray_1.10.10      Formula_1.2-5            rhdf5_2.54.1            
    ##  [19] htmlwidgets_1.6.4        GenomicAlignments_1.46.0 igraph_2.3.0            
    ##  [22] lifecycle_1.0.5          iterators_1.0.14         pkgconfig_2.0.3         
    ##  [25] Matrix_1.7-4             R6_2.6.1                 fastmap_1.2.0           
    ##  [28] clue_0.3-68              digest_0.6.39            colorspace_2.1-2        
    ##  [31] ShortRead_1.68.0         textshaping_1.0.5        Hmisc_5.2-6             
    ##  [34] hwriter_1.3.2.1          labeling_0.4.3           timechange_0.4.0        
    ##  [37] httr_1.4.8               abind_1.4-8              mgcv_1.9-3              
    ##  [40] compiler_4.5.2           withr_3.0.3              doParallel_1.0.17       
    ##  [43] htmlTable_2.5.0          S7_0.2.2                 backports_1.5.1         
    ##  [46] BiocParallel_1.44.0      DBI_1.3.0                MASS_7.3-65             
    ##  [49] DelayedArray_0.36.1      rjson_0.2.23             biomformat_1.38.3       
    ##  [52] tools_4.5.2              foreign_0.8-90           otel_0.2.0              
    ##  [55] ape_5.8-1                nnet_7.3-20              glue_1.8.0              
    ##  [58] nlme_3.1-168             rhdf5filters_1.22.0      Rtsne_0.17              
    ##  [61] checkmate_2.3.4          cluster_2.1.8.2          ade4_1.7-24             
    ##  [64] gtable_0.3.6             tzdb_0.5.0               data.table_1.18.2.1     
    ##  [67] hms_1.1.4                utf8_1.2.6               xml2_1.6.0              
    ##  [70] foreach_1.5.2            pillar_1.11.1            circlize_0.4.18         
    ##  [73] splines_4.5.2            lattice_0.22-7           deldir_2.0-4            
    ##  [76] renv_1.2.3               survival_3.8-3           tidyselect_1.2.1        
    ##  [79] locfit_1.5-9.12          knitr_1.51               gridExtra_2.3           
    ##  [82] svglite_2.2.2            zCompositions_1.6.1      xfun_0.59               
    ##  [85] DT_0.34.0                stringi_1.8.7            lazyeval_0.2.3          
    ##  [88] yaml_2.3.12              cigarillo_1.0.0          evaluate_1.0.5          
    ##  [91] codetools_0.2-20         interp_1.1-6             BiocManager_1.30.27     
    ##  [94] cli_3.6.5                RcppParallel_5.1.11-2    rpart_4.1.24            
    ##  [97] systemfonts_1.3.2        png_0.1-9                parallel_4.5.2          
    ## [100] jpeg_0.1-11              latticeExtra_0.6-31      bitops_1.0-9            
    ## [103] pwalign_1.6.0            crayon_1.5.3             GetoptLong_1.1.1        
    ## [106] rlang_1.2.0
