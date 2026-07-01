# VISTA Export and Reporting

Use this reference when the user asks for native VISTA export bundles, quick report automation, or saved VISTA assets instead of a fully custom project QMD. For project-specific analysis narratives, keep using numbered QMDs in the analysis directory.

## Directory Pattern

```r
vista_dir <- file.path(analysis_dir, "02_vista")
vista_table_dir <- file.path(vista_dir, "tables")
vista_plot_dir <- file.path(vista_dir, "plots")
vista_object_dir <- file.path(vista_dir, "objects")
vista_asset_dir <- file.path(vista_dir, "asset_bundle")
for (x in c(vista_dir, vista_table_dir, vista_plot_dir, vista_object_dir, vista_asset_dir)) {
  dir.create(x, recursive = TRUE, showWarnings = FALSE)
}
```

## Save VISTA Object and Tables

```r
saveRDS(vista, file.path(vista_object_dir, paste0(project_label, "_vista_object.rds")))
VISTA::save_vista_data(vista, output_dir = vista_table_dir)
```

For custom annotated DE tables, still use the QMD export pattern that avoids duplicate `gene_id` and relocates `SYMBOL` after `gene_id`.

## Save Plots

Use `save_vista_plot()` for VISTA ggplot-like outputs.

```r
p_pca <- VISTA::get_pca_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE)
VISTA::save_vista_plot(p_pca, file.path(vista_plot_dir, "PCA.pdf"), width = 10, height = 8)
```

For ComplexHeatmap outputs, open a PDF device and draw the object.

```r
hm <- VISTA::get_expression_heatmap(vista, genes = genes, group_column = "condition", value_transform = "zscore")
pdf(file.path(vista_plot_dir, "expression_heatmap.pdf"), width = 10, height = 9)
ComplexHeatmap::draw(hm)
dev.off()
```

## Export Asset Bundle

Use this for a VISTA-native bundle of reusable outputs. Keep the bundle under `02_vista` unless the user requests another destination.

```r
VISTA::export_vista_assets(
  vista,
  output_dir = vista_asset_dir
)
```

## Native VISTA Report Workflow

Use `run_vista_report()` when the user asks for the VISTA-native report rather than a custom Quarto notebook. Copy the package template so the project owns the YAML that was used.

```r
report_yml <- file.path(vista_dir, "vista-report.yml")
file.copy(
  system.file("reports", "vista-report-template.yml", package = "VISTA"),
  report_yml,
  overwrite = TRUE
)

# Edit report_yml for project paths, comparisons, labels, and output directory before running.
VISTA::run_vista_report(report_yml)
```

Do not run the native report in a skill-generated workflow unless the user explicitly asks to render/run.

## Handoff Notes

For final user messages after creating export/report QMDs, state:

- where the object, tables, plots, and asset bundle will be written
- whether rendering or report execution was intentionally skipped
- what static validation was performed
