# Statistical test model dispatcher

Statistical test model dispatcher

## Usage

``` r
assoc_test_model(
  family_test,
  tempDataFrame,
  sig.formula,
  burdenValue,
  independent_variable,
  transformation_y,
  plot,
  samples_sql_condition = samples_sql_condition,
  key
)
```

## Arguments

- family_test:

  which family test to apply (e.g. "wilcoxon", "t.test", "kruskal.test",
  "pearson", "spearman")

- tempDataFrame:

  data frame to use with the test

- sig.formula:

  formula to apply

- burdenValue:

  name of the burden (dependent) column in tempDataFrame

- independent_variable:

  name of the independent variable column

- transformation_y:

  transformation applied to the dependent variable (for labelling plots)

- plot:

  logical; if TRUE, generate and save diagnostic box/scatter plots

- samples_sql_condition:

  SQL condition string used to filter samples (used for plot file
  naming)

- key:

  named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this
  test

## Value

A list (as a data.frame row) with test results including the p-value,
test statistic, effect size, power, and model identifier; the exact
fields depend on the chosen `family_test`.

## What the rank comparison reports, and the one number behind three names

For `"wilcoxon"` three columns describe the same comparison and it is
worth knowing which is which, because two of them were once the same
number.

Vargha-Delaney A is the probability that a value drawn from the first
group exceeds one drawn from the second. It is therefore the area under
the curve, and it is also the Mann-Whitney statistic divided by the
product of the group sizes: `A`, `AUC` and `W/(n1 n2)` are one quantity
under three names, which was measured and not assumed.

- `C_STATISTIC_AUC`:

  That quantity, under the name the metric registry already carried for
  it, with `_CI_LOWER` and `_CI_UPPER` from
  `assoc_auc_confidence_interval()`.

- `RANK_BISERIAL_CORRELATION`:

  `2A - 1`. Until 0.99.5 this column held `W/(n1 n2)`, that is A itself,
  so it reported the AUC under the name of a different statistic. The
  two are not a rescaling a reader can undo: on a worked example A was
  0.2667 while `2A - 1` was -0.4667, the opposite sign.

- `effect_size_estimate`, `effect_size_magnitude`:

  A again, and the qualitative label `effsize` attaches to it. The
  estimate duplicates `C_STATISTIC_AUC` on purpose, because consumers
  read it.

The **sign** of `RANK_BISERIAL_CORRELATION` depends on which group is
first, that is on the order of the levels of the independent variable.
Since `inference_details$independent_variable_order` exists that order
is the request's to declare, so the sign is decided by the question
rather than by the alphabetical accident of the labels.

## The power is post-hoc and standardised

[`pwr::pwr.t2n.test()`](https://rdrr.io/pkg/pwr/man/pwr.t2n.test.html)
takes Cohen's `d`, and both branches used to hand it something else. The
conversion now happens in `assoc_power_from_d()`, in one place, and the
two failures it ends are worth stating because the column looks like
evidence:

- `"wilcoxon"` passed A, bounded in `[0, 1]`. At `A = 0.5`, the exact
  null, that reads as a medium effect and the reported power was 0.532
  where the truth is the significance level. Most positions carry no
  effect, so the column sat above a half across the genome. It is now
  `d = sqrt(2) * qnorm(A)`.

- `"t.test"` passed the raw difference of the means, which carries the
  units of the data. The same comparison read on the beta and the
  M-value scale has `d = -1.50` either way and true power 1.000; the
  reported power was 0.053 and 0.171. A large effect read as no power,
  and the number moved with the scale, which is what standardising
  exists to prevent. It is now
  [`effsize::cohen.d()`](https://rdrr.io/pkg/effsize/man/cohen.d.html).

Post-hoc power computed from the observed effect is a description of the
comparison that was run, not an argument that it was adequately sized.
That question is prospective and `assoc_statistical_power()` answers it.
