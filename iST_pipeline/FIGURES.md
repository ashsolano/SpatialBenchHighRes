# Figure and table outputs → targets (imaging ST pipeline)

This file lists every figure and table output of this pipeline and the Snakemake target that makes
it. `snakemake <target> --profile profiles/slurm` writes them to `figures/`, `extended_figures/` and
`results/`. Panels were assembled and restyled for publication (e.g. in Affinity), so fonts and
layout differ from the PDFs.

## Main figures

| Figure | Snakemake target | Output |
|---|---|---|
| Fig 1 | `manuscript_fig1` | `figures/fig1/fig1_barplot.pdf` |
| Fig 1 | `manuscript_fig1` | `figures/fig1/fig1_venn.pdf` |
| Fig 1 | `manuscript_fig1` | `figures/fig1/fig1_scrna_correlation.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/spatial_ncount.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/spatial_nfeature.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_counts_spatial.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_genes_spatial.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_counts_spatial_roi2mm.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_genes_spatial_roi2mm.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_counts_flex_all.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_genes_flex_all.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_counts_flex_visiumhd.pdf` |
| Fig 2 | `manuscript_fig2_qc` | `figures/fig2/qc_genes_flex_visiumhd.pdf` |
| Fig 2 | `manuscript_fig2_background` | `figures/fig2/background_vs_target.pdf` |
| Fig 2 | `manuscript_fig2_background` | `figures/fig2/moransi.pdf` |
| Fig 2 | `manuscript_fig2_background` | `figures/fig2/fdr.pdf` |
| Fig 2 | `manuscript_fig2_background` | `figures/fig2/probe_scurves.pdf` |
| Fig 2 | `manuscript_fig2_gene_comparison` | `figures/fig2/pseudobulk_mds.pdf` |
| Fig 2 | `manuscript_fig2_gene_comparison` | `figures/fig2/variance_explained.pdf` |
| Fig 2 | `manuscript_fig2_gene_comparison` | `figures/fig2/avgexpr_scatter_visiumhd_merscope.pdf` |
| Fig 2 | `manuscript_fig2_gene_comparison` | `figures/fig2/avgexpr_scatter_visiumhd_xenium.pdf` |
| Fig 2 | `manuscript_fig2_gene_comparison` | `figures/fig2/avgexpr_scatter_merscope_xenium.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_metrics_merscope.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_metrics_xenium.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_mecr.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_purity_scatter.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_purity_heatmap.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_umaps.pdf` |
| Fig 3 | `manuscript_fig3` | `figures/fig3/fig3_cell_type_proportions.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_umaps.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_asw.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_cell_type_maps.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_cell_type_proportions.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_gc_b_proportion.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_tbx21_maps.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_tbx21_proportion.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_tbx21_cell_types.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_de_volcano.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_tbet_effect_sizes.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_tbet_treat.pdf` |
| Fig 4 | `manuscript_fig4` | `figures/fig4/fig4_de_logfc_concordance.pdf` |
| Fig 5 | `manuscript_fig5` | `figures/fig5/fig5_gc_zonation_maps.pdf` |
| Fig 5 | `manuscript_fig5` | `figures/fig5/fig5_gc_zonation_legends.pdf` |
| Fig 5 | `manuscript_fig5` | `figures/fig5/fig5_gc_density.pdf` |
| Fig 5 | `manuscript_fig5` | `figures/fig5/fig5_gc_diameter.pdf` |

`roi2mm` follows `roi.size_um` in `config/config.yaml`.

## Extended figures

| Figure | Snakemake target | Output |
|---|---|---|
| Fig 1 extended | `extended_fig1ext_scrna_correlation` | `extended_figures/fig1ext_scrna_correlation/scrna_correlation_grid.pdf` |
| Fig 2 extended | `extended_fig2ext_background` | `extended_figures/fig2ext_background/background_counts_persample.pdf` |
| Fig 2 extended | `extended_fig2ext_background` | `extended_figures/fig2ext_background/moransi_persample.pdf` |
| Fig 2 extended | `extended_fig2ext_probe_rank` | `extended_figures/fig2ext_probe_rank/probe_rank_persample.pdf` |
| Fig 2 extended | `extended_fig2ext_probe_rank` | `extended_figures/fig2ext_probe_rank/moransi_low_rank_genes.pdf` |
| Fig 2 extended | `extended_fig2ext_qc_violins` | `extended_figures/fig2ext_qc_violins/qc_violins_8um.pdf` |
| Fig 2 extended | `extended_fig2ext_qc_violins` | `extended_figures/fig2ext_qc_violins/qc_violins_16um.pdf` |
| Fig 2 extended | `extended_fig2ext_qc_spatial` | `extended_figures/fig2ext_qc_spatial/qc_spatial_{xenium,merscope,visiumhd}_8um.pdf` |
| Fig 2 extended | `extended_fig2ext_qc_spatial` | `extended_figures/fig2ext_qc_spatial/tiles/` |
| Fig 3 extended | `extended_fig3ext_segmentation_depth` | `extended_figures/fig3ext_segmentation_depth/fig3ext_segmentation_depth.pdf` (assembled) |
| Fig 3 extended | `extended_fig3ext_segmentation_depth` | `extended_figures/fig3ext_segmentation_depth/{mecr,purity}_{depth,matched}.pdf` |
| Fig 3 extended | `extended_fig3ext_segmentation_depth` | `extended_figures/fig3ext_segmentation_depth/purity_heatmap_matched.pdf` |
| Fig 4 extended | `extended_fig4ext_cell_type_markers` | `extended_figures/fig4ext_cell_type_markers/fig4ext_cell_type_markers.pdf` (assembled) |
| Fig 4 extended | `extended_fig4ext_cell_type_markers` | `extended_figures/fig4ext_cell_type_markers/{merscope,xenium}.pdf` |
| Fig 4 extended | `extended_fig4ext_cell_type_maps_all` | `extended_figures/fig4ext_cell_type_maps_all/fig4ext_cell_type_maps_all.pdf` (assembled) |
| Fig 4 extended | `extended_fig4ext_cell_type_maps_all` | `extended_figures/fig4ext_cell_type_maps_all/maps.pdf` |
| Fig 4 extended | `extended_fig4ext_cell_type_maps_all` | `extended_figures/fig4ext_cell_type_maps_all/composition.pdf` |
| Fig 4 extended | `extended_fig4ext_fcer2a_maps` | `extended_figures/fig4ext_fcer2a_maps/fig4ext_fcer2a_maps.pdf` |
| Fig 4 extended | `extended_fig4ext_de_volcano` | `extended_figures/fig4ext_de_volcano/fig4ext_de_volcano.pdf` (assembled) |
| Fig 4 extended | `extended_fig4ext_de_volcano` | `extended_figures/fig4ext_de_volcano/{merscope,xenium}.pdf` |
| Fig 4 extended | `extended_fig4ext_de_logfc_concordance` | `extended_figures/fig4ext_de_logfc_concordance/de_logfc_concordance.pdf` |
| Fig 4 extended | `extended_fig4ext_de_ctrl_contrasts` | `extended_figures/fig4ext_de_ctrl_contrasts/tbet_signature_{overlap,rank}.pdf` |
| Fig 4 extended | `extended_fig4ext_de_ctrl_contrasts` | `extended_figures/fig4ext_de_ctrl_contrasts/contrast_{volcano,logfc_concordance,effect_sizes,treat}.pdf` |
| Fig 4 extended | `extended_fig4ext_de_roast` | `extended_figures/fig4ext_de_roast/roast_{platform}_{contrast}.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/fig4ext_de_bins.pdf` (assembled) |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/gc_b_proportion.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/de_logfc.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/de_logfc_ko_ctrl.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/tbet_effect_sizes.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/roast.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/composition.pdf` |
| Fig 4 extended | `extended_fig4ext_de_bins` | `extended_figures/fig4ext_de_bins/de_counts.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_quantification` | `extended_figures/fig5ext_gc_quantification/fig5ext_gc_quantification.pdf` (assembled) |
| Fig 5 extended | `extended_fig5ext_gc_quantification` | `extended_figures/fig5ext_gc_quantification/{maps,density,diameter}.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/fig5ext_gc_zonation.pdf` (assembled) |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/umap_subclusters.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/zone_heatmaps.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/marker_dotplot.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/zone_alluvia.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/gc_maps.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/zone_share_animal.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_gallery` | `extended_figures/fig5ext_gc_gallery/fig5ext_gc_gallery_{platform}.pdf` |
| Fig 5 extended | `extended_fig5ext_gc_gallery` | `extended_figures/fig5ext_gc_gallery/{platform}_{animal}_{map,gallery}.pdf` |

Placeholders: ROAST `{platform}` is `merscope` or `xenium` and `{contrast}` is `kovswt` or `kovsctrl`;
the GC gallery `{platform}` is `visiumhd`, `merscope` or `xenium` and `{animal}` is `wt709`, `wt713`,
`ko167` or `ko168`.

## Tables

| Figure | Snakemake target | Output |
|---|---|---|
| Fig 3 extended | `extended_fig3ext_segmentation_depth` | `extended_figures/fig3ext_segmentation_depth/fig3ext_segmentation_depth_{targets,pooled_targets}.csv` |
| Fig 4 extended | `extended_fig4ext_de_roast` | `extended_figures/fig4ext_de_roast/roast_{platform}_{contrast}.csv`; notes in `table_notes.txt` |
| Fig 5 extended | `extended_fig5ext_gc_zonation` | `extended_figures/fig5ext_gc_zonation/{zone_clusters,k2_log2fc,zone_share_animal,key_numbers}.csv` |
| Fig 5 extended | `extended_fig5ext_gc_gallery` | `extended_figures/fig5ext_gc_gallery/{gc_zone_fractions,gc_both_zones_animal}.csv` |
| GC quantification | `benchmarking_all` | `results/03_benchmarking/gc_quantification/{welch_tests,ratio_ci,pct_change,sensitivity}.csv` |
