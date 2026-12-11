# Manuscript panels → targets (Visium HD)

This table lists the manuscript panels and tables produced by this pipeline, with the target that
makes each one. `targets::tar_make()` writes them to `output/`. Panels were assembled and
restyled for publication (e.g. in Affinity), so fonts and layout differ from the PDFs.

## Main figures

| Panel | Target | Output |
|---|---|---|
| Fig 4L | `HD_KO_WT_Tbet_barcodeplot_all` | naive B and GC panels of `HD_KO_WT_Tbet_barcodeplot_all.pdf`; P values from `roast_table_tbet_hd_ko_wt_cut_8um` |
| Fig 5F | `venn_dz_lz` | `venn_dz_lz_8um.pdf` |
| Fig 5G | `HD_DZ_LZ_volcano_plot_8um` | `HD_DZ_LZ_volcano_plot_8um.pdf` |
| Fig 5H | `go_dz_lz_barplot_wt_cut_8um` | `go_dz_barplot_wt_cut_8um.pdf`, `go_lz_barplot_wt_cut_8um.pdf` |
| Fig 5H source data | `go_dz_lz_wt_cut_8um_xlsx` | `go_dz_lz_wt_cut_8um.xlsx` |

## Supplementary figures

| Panel | Target | Output |
|---|---|---|
| Supp Fig 7 | `dotplot_rctd_hd_ko_wt_8um` | `dotplot_rctd_hd_ko_wt_8um.pdf` |
| Supp Fig 11A | `HD_KO_WT_volcano_plot_other` | `HD_KO_WT_volcano_plot_other_cell_types_8um.pdf` |
| Supp Fig 11B | `dotplot_Tbx21_hd_ko_wt_8um` | `dotplot_Tbx21_hd_ko_wt_8um.pdf` |
| Supp Fig 14 | `HD_KO_WT_Tbet_barcodeplot_all` | `HD_KO_WT_Tbet_barcodeplot_all.pdf` |
| Supp Fig 15A | `dotplot_dzlz_rctd_hd_ko_wt_8um` | `dotplot_dzlz_rctd_hd_ko_wt_8um.pdf` |
| Supp Fig 15B–D | `zoomed_spatial_plot` | `zoomed_spatial_plot.pdf` |
| Supp Fig 21 | `HD_WT_dzlz_barcodeplot` | `dz_lz_barcodeplot.pdf` |

## Supplementary tables

| Table | Target | Output |
|---|---|---|
| Supp Table 4 | `hd_ko_wt_cut_8um_xlsx` | `hd_ko_wt_cut_8um.xlsx` (KO vs WT per cell type) |
| Supp Table 5 | `roast_table_tbet_hd_ko_wt_cut_8um` | R object: `targets::tar_read()` |
| Supp Table 6 | `roast_table_sex_hd_ko_wt_cut_8um` | R object |
| Supp Table 9 | `dz_lz_cut_8um_xlsx` | `dz_lz_cut_8um.xlsx`, sheet `wt` |

The ROAST result quoted in the Supp Fig 21 legend comes from `roast_table_dz_lz_hd_ko_wt_cut_8um`.

## Other outputs (not manuscript panels)

| Target | Output | Content |
|---|---|---|
| `spe_hd_ko_wt_libsize_8um` | `spe_hd_ko_wt_libsize_8um.pdf` | Library size maps |
| `spe_hd_ko_wt_mt_pct_8um` | `spe_hd_ko_wt_mt_pct_8um.pdf` | Mitochondrial % maps |
| `spe_hd_ko_wt_debris_8um` | `spe_hd_ko_wt_debris_8um.pdf` | Debris (detached fragments) |
| `spe_hd_ko_wt_mt_filtered_8um` | `spe_hd_ko_wt_mt_filtered_8um.pdf` | Bins removed by the mito % filter |
| `spe_hd_ko_wt_local_outliers_8um` | `spe_hd_ko_wt_local_outliers_8um.pdf` | SpotSweeper local outliers |
| `spe_hd_ko_wt_qc_removed_8um` | `spe_hd_ko_wt_qc_removed_8um.pdf` | All bins removed by QC |
| `spe_zone_hd_ko_wt_ggplot_8um` | `spe_zone_hd_ko_wt_8um.pdf` | Cell type and GC zone maps |
| `spe_zone_hd_ko_wt_ggplot_8um_ash` | `spe_zone_hd_ko_wt_8um_ash.pdf` | Same, cross-platform palette |
| `banksy_umap_hd_ko_wt_8um` | `banksy_umap_hd_ko_wt_8um.pdf` | Joint Banksy UMAP |
| `umap_hd_ko_wt_8um` | `umap_hd_ko_wt_8um.pdf` | Expression-only UMAP |
| `spe_hd_ko_wt_tbx21_8um` | `spe_hd_ko_wt_tbx21_8um.pdf` | *Tbx21* counts on tissue |
| `cell_type_composition_hd_ko_wt_ggplot_8um` | `cell_type_composition_hd_ko_wt_ggplot_8um.pdf` | Cell type proportions |
| `dotplot_dzlz_rctd_hd_ko_wt_8um_dzfirst` | `dotplot_dzlz_rctd_hd_ko_wt_8um_dzfirst.pdf` | DZ/LZ markers, DZ first, no unassigned row |
| `GC_markers_heatmap_hd_8um_ko`, `_wt` | `GC_markers_heatmap_hd_8um_{ko,wt}.pdf` | Marker expression per GC subcluster (all 28 markers) |
| `GC_markers_heatmap_hd_8um_ko_novic`, `_wt_novic` | `GC_markers_heatmap_hd_8um_{ko,wt}_novic.pdf` | Same, 14 non-Victora markers (basis of the manual DZ/LZ annotation) |
| `HD_KO_WT_volcano_plot_gc_8um` | `HD_KO_WT_volcano_plot_gc_8um.pdf` | KO vs WT volcano, germinal centre |
| `HD_KO_WT_Tbet_MAplot_all` | `HD_KO_WT_Tbet_MAplot_all.pdf` | T-bet signature MA plots |
| `HD_KO_WT_sex_MAplot_all` | `HD_KO_WT_sex_MAplot_all.pdf` | Sex-linked gene MA plots |
| `HD_KO_WT_sex_barcodeplot_all` | `HD_KO_WT_sex_barcodeplot_all.pdf` | Sex-linked gene barcode plots |
