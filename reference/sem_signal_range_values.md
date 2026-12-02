# calculate the range of signal values to define the outlier

calculate the range of signal values to define the outlier

## Usage

``` r
sem_signal_range_values(
  populationMatrix,
  batch_id,
  probe_features,
  left_out_ids = character(0)
)
```

## Arguments

- populationMatrix:

  matrix of methylation for the population under calculation (probes ×
  samples)

- batch_id:

  character string identifying the batch; used to name the cached
  parquet output file

- probe_features:

  data.frame of probe annotations (from anno_probe_features_get) with
  columns PROBE, CHR, START, END

- left_out_ids:

  character vector of the two-role samples of a run with reference_mode
  = "leave_one_out" (empty otherwise, the default). For each of them the
  thresholds are computed again on the reference without it and added as
  the columns named by sem_thresholds_columns(); the cache then has its
  own name, so a run of the other mode never reads it.

## Value

data.frame of per-probe thresholds with columns
signal_inferior_thresholds, signal_superior_thresholds,
signal_median_values, iqr, q1, q3, CHR, START, END and the annotation
columns; the probe id is used for the join and not kept, because results
are indexed by coordinates only
