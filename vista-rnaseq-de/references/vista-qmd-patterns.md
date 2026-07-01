# VISTA QMD Patterns

## Contents

- Quarto Defaults
- FeatureCounts QMD Skeleton
- VISTA DE QMD Skeleton
- Input and Metadata Patterns
- Advanced Design Patterns
- VISTA Color Policy
- Export and Report Patterns
- Plot and Enrichment Checklist
- Focused Phase 2 References
- Static Checks

## Quarto Defaults

Use this YAML shape for shareable reports:

```yaml
format:
  html:
    toc: true
    toc-depth: 3
    number-sections: true
    code-fold: true
    code-summary: "Show code"
    code-tools: true
    embed-resources: true
execute:
  echo: true
  warning: true
  message: true
```

Set global figures wide enough for long labels:

```r
knitr::opts_chunk$set(
  echo = TRUE,
  message = TRUE,
  warning = TRUE,
  fig.width = 11,
  fig.height = 7
)
```

## FeatureCounts QMD Skeleton

Expected inputs:

```r
project_dir <- "<project_dir>"
alignment_dir <- file.path(project_dir, "02_alignment")
analysis_dir <- "<analysis_dir>"
counts_dir <- file.path(analysis_dir, "01_featurecounts")
gtf_file <- "/spectrum/GSCT/REF/mouse/Mouse-GRCm38-release86/transcripts.gtf"
dir.create(counts_dir, showWarnings = FALSE, recursive = TRUE)
```

Discover BAMs from the standard STAR layout:

```r
sample_dirs <- list.dirs(alignment_dir, recursive = FALSE, full.names = TRUE)
samples <- basename(sample_dirs)
bam_files <- file.path(sample_dirs, paste0(samples, "_star_alignAligned.sortedByCoord.out.bam"))
stopifnot(all(file.exists(bam_files)))
names(bam_files) <- samples
```

Run featureCounts with unstranded default unless the user gives strandedness:

```r
fc <- Rsubread::featureCounts(
  files = bam_files,
  annot.ext = gtf_file,
  isGTFAnnotationFile = TRUE,
  GTF.featureType = "exon",
  GTF.attrType = "gene_id",
  useMetaFeatures = TRUE,
  isPairedEnd = TRUE,
  requireBothEndsMapped = TRUE,
  strandSpecific = 0,
  nthreads = 8
)
```

Write a matrix with `gene_id` plus one count column per sample, plus metadata and QC outputs:

```r
count_matrix <- as.data.frame(fc$counts)
colnames(count_matrix) <- samples
count_matrix <- tibble::rownames_to_column(count_matrix, "gene_id")
readr::write_tsv(count_matrix, file.path(counts_dir, "<project_label>_gene_counts.tsv"))

sample_metadata <- tibble::tibble(
  sample_id = samples,
  condition = NA_character_
)
readr::write_tsv(sample_metadata, file.path(counts_dir, "<project_label>_sample_metadata.tsv"))

readr::write_tsv(as.data.frame(fc$annotation), file.path(counts_dir, "<project_label>_featurecounts_annotation.tsv"))
readr::write_tsv(as.data.frame(fc$stat), file.path(counts_dir, "<project_label>_featurecounts_assignment_stats.tsv"))
saveRDS(fc, file.path(counts_dir, "<project_label>_featurecounts.rds"))
```

## Input and Metadata Patterns

VISTA DE should use raw counts. Stop and ask or document the limitation if the supplied matrix is TPM, CPM, FPKM, or log-normalized expression.

```r
if (any(count_matrix[,-1] %% 1 != 0, na.rm = TRUE)) {
  warning("Counts are not integer-like; confirm these are raw counts before VISTA DE modeling.")
}
```

When metadata is missing, bootstrap a starter sheet but do not infer biological groups from sample names alone:

```r
starter_metadata <- VISTA::derive_vista_metadata(
  matched_inputs$counts,
  column_geneid = matched_inputs$column_geneid,
  parser = "auto"
)
readr::write_tsv(starter_metadata, file.path(analysis_dir, "starter_sample_metadata.tsv"))
```

If a `SummarizedExperiment` is already available, keep the Bioconductor object path:

```r
vista <- VISTA::as_vista(se, group_column = "condition")
VISTA::validate_vista(vista, level = "full")
```

## VISTA DE QMD Skeleton

Set project paths and output directories:

```r
analysis_dir <- "<analysis_dir>"
counts_dir <- file.path(analysis_dir, "01_featurecounts")
vista_dir <- file.path(analysis_dir, "02_vista")
vista_plot_dir <- file.path(vista_dir, "plots")
vista_table_dir <- file.path(vista_dir, "tables")
vista_object_dir <- file.path(vista_dir, "objects")
for (x in c(vista_dir, vista_plot_dir, vista_table_dir, vista_object_dir)) {
  dir.create(x, showWarnings = FALSE, recursive = TRUE)
}

count_file <- file.path(counts_dir, "<project_label>_gene_counts.tsv")
metadata_file <- file.path(counts_dir, "<project_label>_sample_metadata.tsv")
stopifnot(file.exists(count_file), file.exists(metadata_file))
```

Load through VISTA:

```r
vista_counts <- VISTA::read_vista_counts(
  count_file,
  format = "matrix",
  gene_id_column = "gene_id",
  repair_sample_names = "none",
  verbose = TRUE
)

vista_metadata <- VISTA::read_vista_metadata(
  metadata_file,
  sample_column = "sample_id",
  required_columns = c("condition"),
  verbose = TRUE
)

vista_metadata$condition <- factor(vista_metadata$condition, levels = c("<denominator>", "<numerator>"))

matched_inputs <- VISTA::match_vista_inputs(
  counts = vista_counts,
  sample_info = vista_metadata
)
```

Create and annotate the VISTA object:

```r
vista <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "<numerator>",
  group_denominator = "<denominator>",
  method = "deseq2",
  min_counts = 10,
  min_replicates = 1,
  log2fc_cutoff = 0.6,
  pval_cutoff = 0.05,
  p_value_type = "padj",
  validate = TRUE
)

vista <- VISTA::set_rowdata(
  vista,
  orgdb = org.Mm.eg.db::org.Mm.eg.db,
  keytype = "ENSEMBL",
  columns = c("SYMBOL", "GENENAME", "ENTREZID"),
  drop_version = TRUE,
  overwrite = FALSE
)

VISTA::validate_vista(vista, level = "full")
comp_names <- names(VISTA::comparisons(vista))
```

## Advanced Design Patterns

Covariate-adjusted model:

```r
vista_cov <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "treated",
  group_denominator = "control",
  method = "deseq2",
  covariates = c("batch")
)
```

Explicit design formula:

```r
vista_design <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "treated",
  group_denominator = "control",
  method = "deseq2",
  design_formula = ~ batch + condition
)
```

DESeq2/edgeR consensus mode:

```r
vista_consensus <- VISTA::create_vista(
  counts = matched_inputs$counts,
  sample_info = matched_inputs$sample_info,
  column_geneid = matched_inputs$column_geneid,
  group_column = "condition",
  group_numerator = "treated",
  group_denominator = "control",
  method = "both",
  result_source = "consensus"
)

vista_consensus <- VISTA::set_de_source(vista_consensus, "edger")
```

## VISTA Color Policy

Set VISTA group and comparison colors once, after the VISTA object exists and before plotting. Names must match VISTA group labels and active comparison names exactly.

```r
group_color_map <- stats::setNames(
  colorspace::qualitative_hcl(length(levels(vista_metadata$condition)), palette = "Dark 3"),
  levels(vista_metadata$condition)
)

vista <- VISTA::set_vista_group_colors(vista, group_color_map)
VISTA::group_colors(vista)
VISTA::group_palette(vista)

comparison_color_map <- stats::setNames(
  colorspace::qualitative_hcl(length(comp_names), palette = "Dark 3"),
  comp_names
)

vista <- VISTA::set_vista_comparison_colors(vista, comparison_color_map)
```

Use the stored group colors in VISTA embedding plots:

```r
p_pca <- VISTA::get_pca_plot(
  vista,
  group_column = "condition",
  color_by = "condition",
  use_group_colors = TRUE,
  top_n_genes = 500,
  label = TRUE
)

p_umap <- VISTA::get_umap_plot(
  vista,
  group_column = "condition",
  color_by = "condition",
  use_group_colors = TRUE,
  top_n_genes = 500,
  label = TRUE,
  seed = 123
)
```

Use stored group colors for heatmap annotations when annotation colors should match PCA/UMAP:

```r
hm <- VISTA::get_expression_heatmap(
  vista,
  genes = genes,
  sample_group = c("control", "treated"), # group labels, not sample IDs
  group_column = "condition",
  value_transform = "zscore",
  summarise_replicates = FALSE,
  annotate_columns = TRUE,
  column_anno_colors = list(condition = VISTA::group_colors(vista)),
  heatmap_name = "Z-score"
)
```

Regulation colors are separate from VISTA group/comparison colors. Use named `Up`, `Down`, and `Other` colors only for regulation-based plots:

```r
regulation_colors <- c(Up = "#a40000", Down = "#16317d", Other = "gray70")

p_volcano <- VISTA::get_volcano_plot(vista, sample_comparison = comp, colors = regulation_colors)
p_ma <- VISTA::get_ma_plot(vista, sample_comparison = comp, colors = regulation_colors)
p_deg <- VISTA::get_deg_count_barplot(vista, sample_comparisons = comp_names, colors = regulation_colors[c("Up", "Down")])
```

Export annotated DE tables without duplicating `gene_id`:

```r
saveRDS(vista, file.path(vista_object_dir, "<project_label>_vista_object.rds"))

for (comp in comp_names) {
  de_results <- VISTA::comparisons(vista)[[comp]] |> as.data.frame()
  if (!"gene_id" %in% colnames(de_results)) {
    de_results <- tibble::rownames_to_column(de_results, "gene_id")
  }

  gene_annotation <- VISTA::row_data(vista) |>
    as.data.frame() |>
    tibble::rownames_to_column("gene_id") |>
    dplyr::select(gene_id, SYMBOL, GENENAME, ENTREZID)

  de_results_annotated <- de_results |>
    dplyr::left_join(gene_annotation, by = "gene_id") |>
    dplyr::relocate(SYMBOL, .after = gene_id) |>
    dplyr::relocate(GENENAME, ENTREZID, .after = dplyr::last_col())

  write.csv(de_results_annotated, file.path(vista_table_dir, paste0(comp, "_de_results.csv")), row.names = FALSE)
  write.csv(as.data.frame(VISTA::deg_summary(vista)[[comp]]), file.path(vista_table_dir, paste0(comp, "_deg_summary.csv")), row.names = FALSE)
}
```

## Export and Report Patterns

Use native export/report helpers when the user asks for a VISTA asset bundle or fast standard report instead of a custom QMD:

```r
VISTA::save_vista_data(vista, output_dir = file.path(vista_dir, "tables"))

VISTA::export_vista_assets(
  vista,
  output_dir = file.path(vista_dir, "asset_bundle")
)

file.copy(
  system.file("reports", "vista-report-template.yml", package = "VISTA"),
  file.path(vista_dir, "vista-report.yml"),
  overwrite = TRUE
)

VISTA::run_vista_report(file.path(vista_dir, "vista-report.yml"))
```

## Plot and Enrichment Checklist

Use VISTA functions and save plots with `VISTA::save_vista_plot()` when available:

```r
p_deg <- VISTA::get_deg_count_barplot(vista, sample_comparisons = comp_names, label = TRUE, base_size = 14, facet_by = "none")
p_pca <- VISTA::get_pca_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE, top_n_genes = 500, label = TRUE, point_size = 10)
p_umap <- VISTA::get_umap_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE, top_n_genes = 500, label = TRUE, n_neighbors = 3, min_dist = 0.1, seed = 123)
p_mds <- VISTA::get_mds_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE, label = TRUE)
p_corr <- VISTA::get_corr_heatmap(vista, group_column = "condition", corr_method = "pearson", triangle = "full", cluster_by = "correlation", label = TRUE)
p_pairwise <- VISTA::get_pairwise_corr_plot(vista, group_column = "condition")
```

Additional native plot families to prefer when requested:

```r
VISTA::get_deg_count_donutplot(vista)
VISTA::get_expression_violinplot(vista, genes = genes, group_column = "condition")
VISTA::get_expression_boxplot(vista, genes = genes, group_column = "condition")
VISTA::get_expression_barplot(vista, genes = genes, by = "sample")
VISTA::get_expression_lollipop(vista, genes = genes, by = "sample")
VISTA::get_expression_scatter(vista, genes = genes[1:2])
VISTA::get_expression_density(vista, genes = genes)
VISTA::get_expression_joyplot(vista, genes = genes, group_column = "condition")
VISTA::get_expression_raincloud(vista, genes = genes, group_column = "condition")
VISTA::get_foldchange_scatter(vista, sample_comparisons = comp_names)
VISTA::get_foldchange_barplot(vista, sample_comparisons = comp_names, genes = genes)
VISTA::get_foldchange_lollipop(vista, sample_comparison = comp_names[1], genes = genes)
VISTA::get_foldchange_boxplot(vista, sample_comparisons = comp_names, genes = genes)
VISTA::get_foldchange_raincloud(vista, sample_comparisons = comp_names, genes = genes)
```

For enrichment:

```r
hallmark_both <- VISTA::get_msigdb_enrichment(
  vista,
  sample_comparison = comp_names[1],
  regulation = "Both",
  from_type = "ENSEMBL",
  orgdb = org.Mm.eg.db::org.Mm.eg.db,
  msigdb_category = "H",
  species = "Mus musculus",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)
write.csv(as.data.frame(hallmark_both$enrich), file.path(vista_table_dir, paste0(comp_names[1], "_ORA_Hallmark_Both.csv")), row.names = FALSE)

# get_gsea returns a wrapper list; use $enrich.
gsea_hallmark <- VISTA::get_gsea(
  vista,
  sample_comparison = comp_names[1],
  from_type = "ENSEMBL",
  orgdb = org.Mm.eg.db::org.Mm.eg.db,
  msigdb_category = "H",
  species = "Mus musculus",
  pAdjustMethod = "BH"
)
write.csv(as.data.frame(gsea_hallmark$enrich), file.path(vista_table_dir, paste0(comp_names[1], "_GSEA_Hallmark.csv")), row.names = FALSE)

kegg_up <- VISTA::get_kegg_enrichment(
  vista,
  sample_comparison = comp_names[1],
  regulation = "Up",
  from_type = "ENSEMBL",
  orgdb = org.Mm.eg.db::org.Mm.eg.db,
  species = "Mus musculus"
)

if (!is.null(hallmark_both$enrich)) {
  VISTA::get_enrichment_chord(
    hallmark_both$enrich,
    color_by = "pathway"
  )
}
```

Cell-type/deconvolution plots are available when the VISTA object contains appropriate cell-type estimates:

```r
VISTA::get_celltype_heatmap(vista)
VISTA::get_celltype_group_dotplot(vista, group_column = "condition")
```

Guard Venn plots:

```r
if (length(comp_names) >= 2 && length(comp_names) <= 4) {
  p_venn <- VISTA::get_deg_venn_diagram(vista, sample_comparisons = comp_names)
  p_venn
}
```

## Focused Phase 2 References

For ordinary project-local notebooks, this file is enough. Load these focused references only when the request needs the extra detail:

- `vista-design-patterns.md`: deeper consensus, covariate-adjusted, formula-driven, and active-source reporting patterns.
- `vista-plot-catalog.md`: expanded VISTA-native plot calls, pathway/chord/KEGG examples, and special heatmap/line-plot patterns.
- `vista-export-reporting.md`: native VISTA export bundles, saved plot conventions, and `run_vista_report()` YAML workflow.

## Static Checks

Before handing off a QMD without rendering, run a non-render parse check when possible:

```r
knitr::purl("02_vista_de_analysis.qmd", output = tempfile(fileext = ".R"), quiet = TRUE)
```

Then parse the extracted R file if saved to a known temporary path.
