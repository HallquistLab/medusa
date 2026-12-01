# Extract an epoch table with its retained operator metadata

The fitted list owns the fitted model, lag matrices and trial operators.
Use its ordinary panel and coefficient fields for tabular work. Use this
extractor to pass or save a standalone table for operator-based
inference. Stacking or exporting rows to CSV uses the embedded panel
vectors.

## Usage

``` r
epoch_regression_table(fit, table = c("panel", "coefficients"))
```

## Arguments

- fit:

  A result from
  [`decon_epoch_regression`](https://hallquistlab.github.io/medusa/reference/decon_epoch_regression.md).

- table:

  The table to extract.

## Value

The requested table with its available operator attributes.
