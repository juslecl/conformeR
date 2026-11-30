# Example single-cell dataset

A small SingleCellExperiment object used to demonstrate the conformeR
workflow. Random subset from a real dataset (see source). Code for
reproducing from original dataset at:
<https://github.com/juslecl/conformeR-paper/tree/main/data_preparation>
3k cells and 100 genes for 2 patients, 2 conditions, 3 cell-types.

## Usage

``` r
data("sce_reduced")
```

## Format

A `SingleCellExperiment` object.

## Source

Zhao, W., Dovas, A., Spinazzi, E., et al. (2021). Deconvolution of cell
type-specific drug responses in human tumor tissue with single-cell
RNA-seq. *Genome Medicine*, 13, 82. GEO accession: GSE148842.

## Details

This object is a subset of the dataset from Zhao et al. (2021),
processed for use as an example dataset in conformeR.
