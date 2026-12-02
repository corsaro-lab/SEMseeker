# Title

Title

## Usage

``` r
io_data_preparation(
  family_test,
  transformation_y,
  tempDataFrame,
  independent_variable,
  g_start,
  g_end,
  covariates,
  key,
  transformation_x = "none",
  independent_variable_order = NULL
)
```

## Arguments

- family_test:

  test or regression to apply

- transformation_y:

  transformation_y to apply to data

- tempDataFrame:

  data frame to use for test/regression

- independent_variable:

  regressor

- g_start:

  index of the first burden column in tempDataFrame. Checked, not
  trusted: the burden columns are found by name (every column but the
  independent variable and the covariates) and the run stops if
  g_start:g_end does not point at exactly those.

- g_end:

  index of the last burden column in tempDataFrame

- covariates:

  vector of covariates to be found in the sample sheet

- key:

  named list with AREA, SUBAREA, MARKER and FIGURE identifiers, used to
  name the artefact in the log when degenerate columns are dropped

- transformation_x:

  not applied here: the independent variable is transformed upstream, in
  assoc_predictors_prepare(), into a column of its own. Kept so the
  callers' signature does not change.

- independent_variable_order:

  optional order of the levels of an ordinal independent variable,
  "+"-separated. See util_level_order(). before the fit; "none" leaves
  it untouched

## Value

A named list: `tempDataFrame` (the prepared and optionally transformed
data.frame), `independent_variableLevels` (the factor levels of the
independent variable, or `NULL` for continuous outcomes) and
`burden_columns` (the names of the burden columns that survived, which
is what the callers iterate over).
