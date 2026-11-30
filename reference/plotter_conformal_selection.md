# Plot conformal selection results on the LEMUR embedding

Visualizes gene-level differential expression and conformal selection
results on the aligned LEMUR UMAP embedding. For each gene, the cells of
the LEMUR neighborhood are colored by their predicted differential
expression, and every conformally selected cell is circled in green.
When a gene has at least `min_cells_contour` selected cells, density
contours of the selected cells are added to show where they concentrate.
The number of selected cells is given in each panel title.

## Usage

``` r
plotter_conformal_selection(
  conformer_output,
  genes_to_plot,
  min_cells_contour = 30
)
```

## Arguments

- conformer_output:

  A `SingleCellExperiment` returned by
  [`conformeR`](https://juslecl.github.io/conformeR/reference/conformeR.md)
  with `"conf_selection"` in `what`. Only the test cells
  (`conformeR_split == "test"`) are plotted.

- genes_to_plot:

  Character vector specifying the genes to plot. They must be among the
  `genes_of_interest` passed to
  [`conformeR()`](https://juslecl.github.io/conformeR/reference/conformeR.md).

- min_cells_contour:

  Minimum number of selected cells for a gene before density contours
  are drawn (default 30). Use `Inf` to never draw contours.

## Value

A single combined `ggplot`/`cowplot` object showing differential
expression and conformal selection results for all requested genes on
the aligned LEMUR UMAP embedding, with one shared "Conformal selection"
legend below the grid of gene panels.

## Details

Density contours are normalized to their maximum, so they look the same
whether they summarise six cells or six hundred. They are therefore only
drawn for genes with enough selected cells; below that threshold the
individual cells are shown instead.

## Examples

``` r
data("sce_reduced")
sce_conformer <- conformeR(sce_reduced,
    design_lemur = ~ patient_id + condition,
    contrast_column = "condition",
    n_embedding = 15,
    genes_of_interest = c(
        "ENSG00000163453",
        "ENSG00000163734"
    )
)
#> Select cells that are considered close with 'harmony'
#> Storing 20% of the data (600 cells) as test data.
#> Regress out global effects using linear method.
#> Find base point for differential embedding
#> Fit differential embedding model
#> Initial error: 4.57e+05
#> ---Fit Grassmann linear model
#> Final error: 1.39e+05
#> Find optimal neighborhood using zscore.
#> Validate neighborhoods using test data
#> Form pseudobulk (summing counts)
#> Calculate size factors for each gene
#> Fit edgeR model on pseudobulk data
#> Fit diff-in-diff effect
#> Find optimal neighborhood using zscore.
#> Validate neighborhoods using test data
#> Form pseudobulk (summing counts)
#> Calculate size factors for each gene
#> Fit edgeR model on pseudobulk data
#> Fit diff-in-diff effect
#> Find optimal neighborhood using zscore.
#> Validate neighborhoods using test data
#> Form pseudobulk (summing counts)
#> Calculate size factors for each gene
#> Fit edgeR model on pseudobulk data
#> Fit diff-in-diff effect
#> Running conformal procedures on 2 gene(s).
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
plotter_conformal_selection(sce_conformer,
    genes_to_plot = c(
        "ENSG00000163453",
        "ENSG00000163734"
    )
)

```
