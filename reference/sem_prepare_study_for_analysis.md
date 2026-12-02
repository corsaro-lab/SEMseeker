# Prepare study_summary, covariates, and sample_names for one inference job

Extracted from association_analysis() (was inline at lines 143-214).
Wraps assoc_predictors_prepare() + independent_variable validation +
factor conversion for dichotomous families + sample_names construction
with complete_cases filtering.

## Usage

``` r
sem_prepare_study_for_analysis(inference_detail, study_summary, family_test)
```

## Arguments

- inference_detail:

  single-row data.frame.

- study_summary:

  data.frame returned by sem_study_summary_get().

- family_test:

  character. Already util_split_and_clean'd.

## Value

list(study_summary, covariates, sample_names, independent_variable,
transformation_y, inference_detail, file_result_prefix) OR NULL if the
job must be skipped (logged via core_log_event).
