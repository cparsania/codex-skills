# VISTA Plot Catalog

Use this reference for plot-heavy VISTA reports. Prefer VISTA-native plotting functions first; use ggplot2 or ComplexHeatmap directly only when VISTA does not expose the required visualization or layout.

## QC and Sample-Space Plots

```r
p_pca <- VISTA::get_pca_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE, top_n_genes = 500, label = TRUE)
p_umap <- VISTA::get_umap_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE, top_n_genes = 500, seed = 123, label = TRUE)
p_mds <- VISTA::get_mds_plot(vista, group_column = "condition", color_by = "condition", use_group_colors = TRUE, label = TRUE)
p_corr <- VISTA::get_corr_heatmap(vista, group_column = "condition", corr_method = "pearson", triangle = "full", cluster_by = "correlation")
p_pairwise <- VISTA::get_pairwise_corr_plot(vista, group_column = "condition")
```

Use `VISTA::save_vista_plot()` for ggplot-like outputs and PDF devices for ComplexHeatmap objects when needed.

## DEG Overview Plots

```r
VISTA::get_deg_count_barplot(vista, sample_comparisons = comp_names, label = TRUE)
VISTA::get_deg_count_donutplot(vista, sample_comparisons = comp_names)
VISTA::get_deg_count_pieplot(vista, sample_comparisons = comp_names)
VISTA::get_deg_alluvial(vista, sample_comparisons = comp_names)
```

If a function is unavailable in the installed VISTA version, skip that optional plot or replace it with the closest VISTA-native plot.

## Per-Comparison DE Plots

```r
for (comp in comp_names) {
  p_volcano <- VISTA::get_volcano_plot(vista, sample_comparison = comp, display_id = "SYMBOL")
  p_ma <- VISTA::get_ma_plot(vista, sample_comparison = comp, display_id = "SYMBOL")
  VISTA::save_vista_plot(p_volcano, file.path(vista_plot_dir, paste0("volcano_", make_safe_name(comp), ".pdf")))
  VISTA::save_vista_plot(p_ma, file.path(vista_plot_dir, paste0("MA_", make_safe_name(comp), ".pdf")))
}
```

Use regulation colors only for `Up`, `Down`, and `Other`; use VISTA group/comparison colors for group- or comparison-level aesthetics.

## Expression Plots

```r
VISTA::get_expression_violinplot(vista, genes = genes, group_column = "condition")
VISTA::get_expression_boxplot(vista, genes = genes, group_column = "condition")
VISTA::get_expression_barplot(vista, genes = genes, by = "sample")
VISTA::get_expression_lollipop(vista, genes = genes, by = "sample")
VISTA::get_expression_scatter(vista, genes = genes[1:2])
VISTA::get_expression_density(vista, genes = genes)
VISTA::get_expression_joyplot(vista, genes = genes, group_column = "condition")
VISTA::get_expression_raincloud(vista, genes = genes, group_column = "condition")
VISTA::get_expression_lineplot(vista, genes = genes, group_column = "condition", value_transform = "zscore")
```

For expression heatmaps, pass group labels to `sample_group`, not sample IDs.

```r
hm <- VISTA::get_expression_heatmap(
  vista,
  genes = genes,
  sample_group = c("control", "treated"),
  group_column = "condition",
  value_transform = "zscore",
  summarise_replicates = FALSE,
  annotate_columns = TRUE,
  column_anno_colors = list(condition = VISTA::group_colors(vista)),
  show_row_names = FALSE,
  show_row_dend = FALSE,
  cluster_columns = FALSE,
  heatmap_name = "Z-score"
)
```

## Fold-Change Plots

```r
VISTA::get_foldchange_scatter(vista, sample_comparisons = comp_names)
VISTA::get_foldchange_barplot(vista, sample_comparisons = comp_names, genes = genes)
VISTA::get_foldchange_lollipop(vista, sample_comparison = comp_names[1], genes = genes)
VISTA::get_foldchange_boxplot(vista, sample_comparisons = comp_names, genes = genes)
VISTA::get_foldchange_raincloud(vista, sample_comparisons = comp_names, genes = genes)
VISTA::get_foldchange_lineplot(vista, genes = genes, sample_comparisons = comp_names)
VISTA::get_foldchange_heatmap(vista, genes = genes, sample_comparisons = comp_names, show_row_names = TRUE)
```

When a special heatmap needs matching row order across expression and fold-change views, compute the row order once from a VISTA expression matrix, then reuse the ordered gene vector in VISTA heatmap calls.

## ORA, GSEA, KEGG, and Chord

Always treat enrichment objects as nullable. Export empty CSVs when enrichment is absent and skip plots for `NULL` or zero-row results.

```r
hallmark_up <- VISTA::get_msigdb_enrichment(vista, sample_comparison = comp, regulation = "Up", msigdb_category = "H", species = "Homo sapiens")
hallmark_down <- VISTA::get_msigdb_enrichment(vista, sample_comparison = comp, regulation = "Down", msigdb_category = "H", species = "Homo sapiens")
hallmark_both <- VISTA::get_msigdb_enrichment(vista, sample_comparison = comp, regulation = "Both", msigdb_category = "H", species = "Homo sapiens")

go_bp <- VISTA::get_go_enrichment(vista, sample_comparison = comp, ontology = "BP", regulation = "Both", orgdb = org.Hs.eg.db::org.Hs.eg.db)
kegg_up <- VISTA::get_kegg_enrichment(vista, sample_comparison = comp, regulation = "Up", orgdb = org.Hs.eg.db::org.Hs.eg.db, species = "Homo sapiens")
gsea_h <- VISTA::get_gsea(vista, sample_comparison = comp, msigdb_category = "H", species = "Homo sapiens")
```

Use VISTA plots for ordinary enrichment summaries and VISTA pathway heatmaps for pathway genes.

```r
if (!is.null(hallmark_both$enrich) && nrow(as.data.frame(hallmark_both$enrich)) > 0) {
  VISTA::get_enrichment_plot(hallmark_both$enrich, top_n = 15, title = paste(comp, "Hallmark ORA"))

  VISTA::get_pathway_heatmap(
    vista,
    enrichment = hallmark_both$enrich,
    sample_group = c("control", "treated"),
    pathways = as.data.frame(hallmark_both$enrich)$ID[1],
    pathway_column = "ID",
    group_column = "condition",
    value_transform = "zscore",
    summarise_replicates = FALSE,
    annotate_columns = TRUE,
    column_anno_colors = list(condition = VISTA::group_colors(vista)),
    show_row_names = FALSE,
    show_row_dend = FALSE,
    cluster_columns = FALSE
  )

  VISTA::get_enrichment_chord(hallmark_both$enrich, color_by = "pathway")
}
```

For GSEA, remember `get_gsea()` returns a wrapper list and the enrichment object is `$enrich`.

## Cell-Type and Deconvolution Plots

Use only when the VISTA object contains the needed cell-type/deconvolution data.

```r
VISTA::get_celltype_heatmap(vista)
VISTA::get_celltype_group_dotplot(vista, group_column = "condition")
```

## Plot Version Guard

VISTA plotting APIs can grow over time. For optional catalog plots, use a compact guard in generated QMDs when portability matters:

```r
if ("get_deg_count_donutplot" %in% getNamespaceExports("VISTA")) {
  VISTA::get_deg_count_donutplot(vista, sample_comparisons = comp_names)
}
```
