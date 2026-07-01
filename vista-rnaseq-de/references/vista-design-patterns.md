# VISTA Design Patterns

Use this reference only when the user asks for non-default model design, consensus DE, covariate adjustment, or multiple DE result sources. Keep simple projects on the compact pattern in `vista-qmd-patterns.md`.

## Design Decision Checklist

Confirm these before coding advanced models:

- group column and numerator/denominator levels
- whether batch, donor, sex, passage, lane, or library prep should be additive covariates
- whether the user wants DESeq2, edgeR, limma, or consensus output
- whether a contrast is simple group-versus-group or needs an explicit formula
- whether the report should expose one active DE source or compare sources side by side

Do not infer covariates, interactions, paired designs, or repeated measures from sample names alone.

## Covariate-Adjusted Pattern

Use `covariates` for ordinary additive adjustment while keeping the VISTA comparison API readable.

```r
vista_cov <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "treated",
  group_denominator = "control",
  method = "deseq2",
  covariates = c("batch"),
  min_counts = 10,
  min_replicates = 1,
  log2fc_cutoff = 0.6,
  pval_cutoff = 0.05,
  p_value_type = "padj",
  validate = TRUE
)
```

Report the covariates in the QMD text and include a metadata table showing each covariate by sample.

## Explicit Formula Pattern

Use `design_formula` only when the formula is intentional and all referenced metadata columns are present.

```r
stopifnot(all(c("condition", "batch") %in% colnames(matched_inputs$sample_info)))

vista_design <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "treated",
  group_denominator = "control",
  method = "deseq2",
  design_formula = ~ batch + condition,
  validate = TRUE
)
```

If a formula includes interaction terms, add a plain-language note describing exactly which biological question the contrast answers.

## Consensus DE Pattern

Use `method = "both"` when the user wants DESeq2 and edgeR together. Set `result_source` intentionally so downstream VISTA helpers know which table is active.

```r
vista_consensus <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "treated",
  group_denominator = "control",
  method = "both",
  result_source = "consensus",
  min_counts = 10,
  min_replicates = 1,
  log2fc_cutoff = 0.6,
  pval_cutoff = 0.05,
  p_value_type = "padj",
  validate = TRUE
)

VISTA::validate_vista(vista_consensus, level = "full")
```

When reporting consensus DE, export the active consensus table and optionally switch active sources for method-specific sensitivity checks.

```r
active_consensus <- vista_consensus
active_edger <- VISTA::set_de_source(vista_consensus, "edger")
active_deseq2 <- VISTA::set_de_source(vista_consensus, "deseq2")

for (source_name in c("consensus", "edger", "deseq2")) {
  vista_source <- VISTA::set_de_source(vista_consensus, source_name)
  source_comps <- names(VISTA::comparisons(vista_source))
  summary_file <- file.path(vista_table_dir, paste0("deg_summary_", source_name, ".csv"))
  readr::write_csv(dplyr::bind_rows(VISTA::deg_summary(vista_source), .id = "comparison"), summary_file)
}
```

## Multi-Comparison QMD Pattern

For reports with several contrasts, create one VISTA object per contrast only when VISTA cannot express all requested comparisons in a single call. Keep shared helpers source-agnostic by passing the VISTA object and comparison name.

```r
comparison_plan <- tibble::tribble(
  ~comparison, ~numerator, ~denominator,
  "treated_VS_control", "treated", "control",
  "stim_VS_unstim", "stim", "unstim"
)

vista_objects <- purrr::pmap(
  comparison_plan,
  function(comparison, numerator, denominator) {
    obj <- VISTA::create_vista(
      counts = matched_inputs$counts,
      sample_info = matched_inputs$sample_info,
      column_geneid = matched_inputs$column_geneid,
      group_column = "condition",
      group_numerator = numerator,
      group_denominator = denominator,
      method = "deseq2",
      validate = TRUE
    )
    obj <- VISTA::set_rowdata(obj, orgdb = org.Hs.eg.db::org.Hs.eg.db, keytype = "ENSEMBL")
    obj
  }
)
names(vista_objects) <- comparison_plan$comparison
```

## Design Validation Notes

Include these checks in advanced-design QMDs:

```r
metadata_design_check <- matched_inputs$sample_info |>
  dplyr::count(condition, batch, name = "n_samples")

stopifnot(!any(is.na(matched_inputs$sample_info$condition)))
stopifnot(all(table(matched_inputs$sample_info$condition) >= 2))
metadata_design_check
```

If a covariate is confounded with condition, stop and ask for design guidance rather than producing a misleading adjusted model.
