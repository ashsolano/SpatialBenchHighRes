# Rules:   fig1ext_scrna_correlation, fig2ext_background_persample,
#          fig2ext_probe_rank_persample, fig2ext_qc_violins, fig2ext_qc_spatial, fig3ext_segmentation_depth,
#          fig4ext_de_logfc_concordance, fig4ext_de_volcano, fig4ext_de_ctrl_contrasts,
#          fig4ext_de_roast, fig4ext_de_bins, fig4ext_cell_type_markers,
#          fig4ext_cell_type_maps_all, fig4ext_fcer2a_maps, fig5ext_gc_quantification, fig5ext_gc_zonation, fig5ext_gc_gallery
# Purpose: Extended manuscript figures from pre-computed benchmarking outputs
#          (plotting only). Extended Data numbers are mapped in CLAUDE.md.
# Inputs:  results/03_benchmarking/scrna_correlation/correlation_by_reference.rds
#          results/03_benchmarking/qc_backgrounds/{background_per_sample,moransi_combined}.rds
#          results/03_benchmarking/probe_rank/{ranked_sample.rds,label_pool_genes.csv}
#          results/03_benchmarking/qc_metrics/metadata_combined.rds
#          results/03_benchmarking/qc_spatial/bins_8um.rds, config/qc_spatial.yaml
#          results/03_benchmarking/de_concordance/{logfc_pairs,concordance,de_tables,treat,
#            contrast_pairs,contrast_concordance,tbet_signature,roast,bins_de_tables,
#            bins_pairs,bins_concordance,bins_composition,bins_de_counts}.rds
#          results/03_benchmarking/cell_type_embedding/{platform}/marker_expression.rds
#          results/03_benchmarking/gc_quantification/{animals,gcs,outlines}.rds
#          results/03_benchmarking/segmentation_depth/{platform}/{method}/{curves,matched,ct_matched}.rds,
#            results/03_benchmarking/segmentation_depth/{targets,pooled_targets}.csv (fig3ext_segmentation_depth)
#          results/03_benchmarking/gc_zone_recovery/{platform}/zones.rds,
#            results/03_benchmarking/cell_type_embedding/{platform}/{umap_coords,gc_coords}.rds
#          results/03_benchmarking/cell_type_embedding/visiumhd/gc_coords.rds (fig5ext_gc_gallery)
#          results/03_benchmarking/cell_type_embedding/{platform}/{gc_coords,composition}.rds (fig4ext_cell_type_maps_all)
#          results/03_benchmarking/{cell_type_embedding/{platform}/gc_coords,spatial_gene_expression/{platform}/expression,
#            gc_quantification/outlines}.rds (fig4ext_fcer2a_maps)
# Config keys used (fig2ext rules; fig1ext WT animals are set upstream in
# scrna_correlation.R from config["scrna"]["wt_ids"]):
#   config["spatial_analysis"]["merscope_samples"]       — animal columns
#   config["spatial_analysis"]["xenium_default_samples"] — animal columns
#   config["qc_backgrounds"]["exclude_samples"]          — expected missing animals
#   config["gene_comparison"]["animals"]                 — VisiumHD animal IDs (qc_violins, qc_spatial)
#   config["stalign"]                                    — matched animals (qc_spatial)
#   config["de_concordance"]                             — platforms, pairs and plot settings (fig4ext)
#   config["cell_type_embedding"]["markers"]             — platforms and marker genes (fig4ext_cell_type_markers)
#   config["cell_type_maps_all"], config["cell_type_embedding"]["spatial"] — platforms, order, sizes, display (fig4ext_cell_type_maps_all)
#   config["fcer2a_maps"], config["cell_type_embedding"] — gene, animals, framing, sizes; display, expression map style (fig4ext_fcer2a_maps)
#   config["segmentation_comp"]                          — platforms, methods, cell types (fig3ext_segmentation_depth)
#   config["gc_quantification"], config["cell_type_embedding"]["spatial"] — map animals, scale bar, display (fig5ext_gc_quantification)
#   config["gc_zonation"]                                — platforms, k, markers, map animals, map window, scale bar (fig5ext_gc_zonation)
#   config["gc_gallery"]                                 — platforms, animals, zone k, GC selection, dot and page sizes (fig5ext_gc_gallery)
# Targets (Snakefile): extended_fig1ext_scrna_correlation,
#   extended_fig2ext_background, extended_fig2ext_probe_rank,
#   extended_fig2ext_qc_violins, extended_fig2ext_qc_spatial, extended_fig3ext_segmentation_depth,
#   extended_fig4ext_de_logfc_concordance, extended_fig4ext_de_volcano,
#   extended_fig4ext_de_ctrl_contrasts, extended_fig4ext_de_roast,
#   extended_fig4ext_de_bins, extended_fig4ext_cell_type_markers, extended_fig4ext_cell_type_maps_all,
#   extended_fig4ext_fcer2a_maps,
#   extended_fig5ext_gc_quantification, extended_fig5ext_gc_zonation,
#   extended_fig5ext_gc_gallery, extended_all

# ---------------------------------------------------------------------------
# Rule: fig1ext_scrna_correlation
# ---------------------------------------------------------------------------
# Supports: fig1.R — spatial vs single-cell agreement holds for a second
#           reference (3' GEX) and on the gene set common to all three platforms
# Panels (single PDF, 2 x 6 grid):
#   - rows: 10X FLEX, 10X 3' GEX; columns: Visium HD, MERSCOPE, Xenium on
#     pairwise gene sets, then on the 90-gene common set

rule fig1ext_scrna_correlation:
    input:
        script      = "04_manuscript/R/extended/fig1ext_scrna_correlation.R",   # edits to the script trigger a rerun
        helpers     = "04_manuscript/R/utils/plot_helpers.R",   # generate_density_plot()
        palettes    = "04_manuscript/R/utils/palettes.R",       # pal_density, pal_muted
        corr_by_ref = "results/03_benchmarking/scrna_correlation/correlation_by_reference.rds"
    output:
        grid = "extended_figures/fig1ext_scrna_correlation/scrna_correlation_grid.pdf"
    log:
        "logs/04_manuscript/extended/fig1ext_scrna_correlation.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig1ext_scrna_correlation.txt"
    params:
        out_dir = "extended_figures/fig1ext_scrna_correlation"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --in_file {input.corr_by_ref} \
            --out_dir {params.out_dir}    \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig2ext_background_persample
# ---------------------------------------------------------------------------
# Supports: fig2_background.R — background signal is low and spatially
#           unstructured relative to genes, per sample (not only pooled)
# Panels (one row per platform, MERSCOPE top, one facet per animal):
#   - background_counts_persample: total counts per assay type per sample
#   - moransi_persample: Moran's I of gene vs background features per sample

rule fig2ext_background_persample:
    input:
        script        = "04_manuscript/R/extended/fig2ext_background_persample.R",
        helpers       = "04_manuscript/R/utils/extended_helpers.R",
        config        = "config/config.yaml",   # sample lists, exclude_samples
        bg_per_sample = "results/03_benchmarking/qc_backgrounds/background_per_sample.rds",
        moransi       = "results/03_benchmarking/qc_backgrounds/moransi_combined.rds"
    output:
        counts  = "extended_figures/fig2ext_background/background_counts_persample.pdf",
        moransi = "extended_figures/fig2ext_background/moransi_persample.pdf"
    log:
        "logs/04_manuscript/extended/fig2ext_background_persample.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig2ext_background_persample.txt"
    params:
        qc_backgrounds_dir = "results/03_benchmarking/qc_backgrounds",
        out_dir            = "extended_figures/fig2ext_background"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --qc_backgrounds_dir {params.qc_backgrounds_dir} \
            --config             {input.config}               \
            --out_dir            {params.out_dir}             \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig2ext_probe_rank_persample
# ---------------------------------------------------------------------------
# Supports: fig2_background.R — low-rank MERSCOPE genes fall within the
#           background distribution in individual samples (not only pooled),
#           and their spatial structure differs between platforms
# Panels:
#   - probe_rank_persample: per-sample probe rank curves vs the sample's
#     background threshold (one row per platform, MERSCOPE top)
#   - moransi_low_rank_genes: Moran's I of the main Fig 2 low-rank genes,
#     MERSCOPE vs Xenium, one facet per gene

rule fig2ext_probe_rank_persample:
    input:
        script        = "04_manuscript/R/extended/fig2ext_probe_rank_persample.R",
        helpers       = "04_manuscript/R/utils/extended_helpers.R",
        config        = "config/config.yaml",   # sample lists, exclude_samples
        ranked_sample = "results/03_benchmarking/probe_rank/ranked_sample.rds",
        label_pool    = "results/03_benchmarking/probe_rank/label_pool_genes.csv",
        moransi       = "results/03_benchmarking/qc_backgrounds/moransi_combined.rds"
    output:
        probe_rank = "extended_figures/fig2ext_probe_rank/probe_rank_persample.pdf",
        moransi    = "extended_figures/fig2ext_probe_rank/moransi_low_rank_genes.pdf"
    log:
        "logs/04_manuscript/extended/fig2ext_probe_rank_persample.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig2ext_probe_rank_persample.txt"
    params:
        probe_rank_dir     = "results/03_benchmarking/probe_rank",
        qc_backgrounds_dir = "results/03_benchmarking/qc_backgrounds",
        out_dir            = "extended_figures/fig2ext_probe_rank"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --probe_rank_dir     {params.probe_rank_dir}     \
            --qc_backgrounds_dir {params.qc_backgrounds_dir} \
            --config             {input.config}               \
            --out_dir            {params.out_dir}             \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig2ext_qc_violins
# ---------------------------------------------------------------------------
# Supports: fig2_qc.R — the per-animal median counts/genes per bin summarise
#           per-bin distributions that are consistent across animals
# Panels (one PDF per bin size, 2 x 4 grid):
#   - rows: counts/bin, genes/bin; columns: Visium HD all genes, then Visium HD,
#     MERSCOPE and Xenium on the 90 common genes; one violin per animal

rule fig2ext_qc_violins:
    input:
        script   = "04_manuscript/R/extended/fig2ext_qc_violins.R",
        helpers  = "04_manuscript/R/utils/extended_helpers.R",
        config   = "config/config.yaml",   # sample lists, gene_comparison.animals
        metadata = "results/03_benchmarking/qc_metrics/metadata_combined.rds"
    output:
        violins_8um  = "extended_figures/fig2ext_qc_violins/qc_violins_8um.pdf",
        violins_16um = "extended_figures/fig2ext_qc_violins/qc_violins_16um.pdf"
    log:
        "logs/04_manuscript/extended/fig2ext_qc_violins.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig2ext_qc_violins.txt"
    params:
        out_dir = "extended_figures/fig2ext_qc_violins"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 16000,
        cpus_per_task   = 2,
        runtime         = 30,
        slurm_partition = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --metadata {input.metadata} \
            --config   {input.config}   \
            --out_dir  {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig2ext_qc_spatial
# ---------------------------------------------------------------------------
# Supports: fig2_qc.R — per-bin counts/genes are spatially consistent within
#           and across animals (same bins as fig2ext_qc_violins)
# Panels (one PDF per platform, 2 rows x one tile per animal; each tile a
# separate image, also written to tiles/ as PNG):
#   - rows: counts/bin, genes/bin (all genes, 8 µm)

rule fig2ext_qc_spatial:
    input:
        script     = "04_manuscript/R/extended/fig2ext_qc_spatial.R",
        helpers    = "04_manuscript/R/utils/extended_helpers.R",
        config     = "config/config.yaml",
        qc_spatial = "config/qc_spatial.yaml",
        bins       = "results/03_benchmarking/qc_spatial/bins_8um.rds"
    output:
        xenium   = "extended_figures/fig2ext_qc_spatial/qc_spatial_xenium_8um.pdf",
        merscope = "extended_figures/fig2ext_qc_spatial/qc_spatial_merscope_8um.pdf",
        visiumhd = "extended_figures/fig2ext_qc_spatial/qc_spatial_visiumhd_8um.pdf",
        tiles    = directory("extended_figures/fig2ext_qc_spatial/tiles")
    log:
        "logs/04_manuscript/extended/fig2ext_qc_spatial.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig2ext_qc_spatial.txt"
    params:
        out_dir = "extended_figures/fig2ext_qc_spatial"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 48000,
        cpus_per_task   = 2,
        runtime         = 30,
        slurm_partition = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --bins       {input.bins}       \
            --config     {input.config}     \
            --qc_spatial {input.qc_spatial} \
            --out_dir    {params.out_dir}   \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig3ext_segmentation_depth
# ---------------------------------------------------------------------------
# Supports: fig3.R — fig3_mecr, fig3_purity_scatter, fig3_purity_heatmap
# Panels: MECR and negative-marker purity vs median depth (per-sample mean +- SEM);
#   MECR and purity at the platform's matched depth (per-sample boxplots); purity per
#   cell type matched per cell type, with target depths; each as a PDF and assembled
#   (A-E); target tables copied from segmentation_depth_targets
# Each job runs its own copy of the script.

rule fig3ext_segmentation_depth:
    input:
        script   = "04_manuscript/R/extended/fig3ext_segmentation_depth.R",
        helpers  = "04_manuscript/R/utils/plot_helpers.R",   # save_assembled()
        palettes = "04_manuscript/R/utils/palettes.R",       # pal_segmentation, cell_type_display
        depth    = expand("results/03_benchmarking/segmentation_depth/{platform}/{method}/{file}.rds",
                          platform = list(config["segmentation_comp"]["platforms"]),
                          method   = list(config["segmentation_comp"]["methods"]),
                          file     = ["curves", "matched", "ct_matched"]),
        targets  = expand("results/03_benchmarking/segmentation_depth/{table}.csv",
                          table = ["targets", "pooled_targets"])
    output:
        expand("extended_figures/fig3ext_segmentation_depth/{panel}.pdf",
               panel = ["mecr_depth", "purity_depth", "mecr_matched", "purity_matched",
                        "purity_heatmap_matched", "fig3ext_segmentation_depth"]),
        expand("extended_figures/fig3ext_segmentation_depth/fig3ext_segmentation_depth_{table}.csv",
               table = ["targets", "pooled_targets"])
    log:
        "logs/04_manuscript/extended/fig3ext_segmentation_depth.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig3ext_segmentation_depth.txt"
    params:
        configs    = _config_files(),
        depth_dir  = "results/03_benchmarking/segmentation_depth",
        out_dir    = "extended_figures/fig3ext_segmentation_depth",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig3ext_segmentation_depth_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config    {params.configs}   \
            --depth_dir {params.depth_dir} \
            --out_dir   {params.out_dir}   \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_de_logfc_concordance
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_de_logfc_concordance, per platform pair on its own
#           axes, with DE and all-gene r / DC and all Tbet signature genes labelled
# Panels (single PDF): rows Naive B, GC B cells; columns platform pairs
# Each job runs its own copy of the script.

rule fig4ext_de_logfc_concordance:
    input:
        script      = "04_manuscript/R/extended/fig4ext_de_logfc_concordance.R",
        logfc_pairs = "results/03_benchmarking/de_concordance/logfc_pairs.rds",
        concordance = "results/03_benchmarking/de_concordance/concordance.rds"
    output:
        pdf = "extended_figures/fig4ext_de_logfc_concordance/de_logfc_concordance.pdf"
    log:
        "logs/04_manuscript/extended/fig4ext_de_logfc_concordance.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_de_logfc_concordance.txt"
    params:
        configs    = _config_files(),
        de_dir     = "results/03_benchmarking/de_concordance",
        out_dir    = "extended_figures/fig4ext_de_logfc_concordance",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_de_logfc_concordance_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --de_dir  {params.de_dir}  \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_de_volcano
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_de_volcano, extended to every cell type
# Panels: KO vs WT volcano per imaging platform (one PDF each), cell types in
#   columns; assembled figure with both platforms stacked (A, B)
# Each job runs its own copy of the script.

rule fig4ext_de_volcano:
    input:
        script    = "04_manuscript/R/extended/fig4ext_de_volcano.R",
        helpers   = "04_manuscript/R/utils/plot_helpers.R",   # plot_de_volcano(), save_assembled()
        palettes  = "04_manuscript/R/utils/palettes.R",       # cell_type_display
        de_tables = "results/03_benchmarking/de_concordance/de_tables.rds"
    output:
        panels    = expand("extended_figures/fig4ext_de_volcano/{platform}.pdf",
                           platform = config["de_concordance"]["plot"]["ext_platforms"]),
        assembled = "extended_figures/fig4ext_de_volcano/fig4ext_de_volcano.pdf"
    log:
        "logs/04_manuscript/extended/fig4ext_de_volcano.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_de_volcano.txt"
    params:
        configs    = _config_files(),
        de_dir     = "results/03_benchmarking/de_concordance",
        out_dir    = "extended_figures/fig4ext_de_volcano",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_de_volcano_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --de_dir  {params.de_dir}  \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_de_ctrl_contrasts
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_de_volcano, fig4_tbet_effect_sizes, fig4_tbet_treat,
#   with the floxed-control contrasts (KO vs CTRL, WT vs CTRL) on MERSCOPE and Xenium
# Panels (one PDF each, sized for an A4 extended data page; assembled manually):
#   Tbet signature panel overlap, ranked Tbet signature, contrast volcanoes,
#   KO vs WT vs KO vs CTRL log2 FC, Tbet gene effect sizes, Tbet gene TREAT
# Each job runs its own copy of the script.

rule fig4ext_de_ctrl_contrasts:
    input:
        script               = "04_manuscript/R/extended/fig4ext_de_ctrl_contrasts.R",
        helpers              = "04_manuscript/R/utils/plot_helpers.R",   # plot_de_volcano(), gene_labels()
        palettes             = "04_manuscript/R/utils/palettes.R",       # contrast_labels, pal_contrast
        de_tables            = "results/03_benchmarking/de_concordance/de_tables.rds",
        treat                = "results/03_benchmarking/de_concordance/treat.rds",
        contrast_pairs       = "results/03_benchmarking/de_concordance/contrast_pairs.rds",
        contrast_concordance = "results/03_benchmarking/de_concordance/contrast_concordance.rds",
        tbet_signature       = "results/03_benchmarking/de_concordance/tbet_signature.rds"
    output:
        expand("extended_figures/fig4ext_de_ctrl_contrasts/{panel}.pdf",
               panel = ["tbet_signature_overlap", "tbet_signature_rank", "contrast_volcano",
                        "contrast_logfc_concordance", "contrast_effect_sizes", "contrast_treat"])
    log:
        "logs/04_manuscript/extended/fig4ext_de_ctrl_contrasts.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_de_ctrl_contrasts.txt"
    params:
        configs    = _config_files(),
        de_dir     = "results/03_benchmarking/de_concordance",
        out_dir    = "extended_figures/fig4ext_de_ctrl_contrasts",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_de_ctrl_contrasts_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --de_dir  {params.de_dir}  \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_de_roast
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_tbet_effect_sizes, fig4_tbet_treat, as a gene set test
#   of the Tbet signature genes on both imaging panels
# Panels: one ROAST summary table (CSV and PDF) per imaging platform x contrast,
#   cell-segmented fits; legend notes in table_notes.txt (placed manually)
# Each job runs its own copy of the script.

rule fig4ext_de_roast:
    input:
        script     = "04_manuscript/R/extended/fig4ext_de_roast.R",
        palettes   = "04_manuscript/R/utils/palettes.R",       # cell_type_display
        roast      = "results/03_benchmarking/de_concordance/roast.rds",
        signature  = "results/03_benchmarking/de_concordance/tbet_signature.rds"
    output:
        tables = expand("extended_figures/fig4ext_de_roast/roast_{platform}_{contrast}.{ext}",
                        platform = list(config["de_concordance"]["bins"]["methods"]),
                        contrast = [c.lower() for c in config["de_concordance"]["roast"]["contrasts"]],
                        ext      = ["csv", "pdf"]),
        notes  = "extended_figures/fig4ext_de_roast/table_notes.txt"
    log:
        "logs/04_manuscript/extended/fig4ext_de_roast.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_de_roast.txt"
    params:
        configs    = _config_files(),
        de_dir     = "results/03_benchmarking/de_concordance",
        out_dir    = "extended_figures/fig4ext_de_roast",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_de_roast_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --de_dir  {params.de_dir}  \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_de_bins
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_gc_b_proportion, fig4_de_volcano, fig4_tbet_effect_sizes,
#   repeated with 8um bins instead of segmented cells (MERSCOPE, Xenium)
# Panels: GC B proportion, Tbet gene effect sizes, Tbet signature ROAST, KO vs WT
#   and KO vs CTRL log2 FC (cells vs bins), each as a PDF and assembled (A-E);
#   composition and DE counts as separate PDFs
# Each job runs its own copy of the script.

rule fig4ext_de_bins:
    input:
        script     = "04_manuscript/R/extended/fig4ext_de_bins.R",
        helpers    = "04_manuscript/R/utils/plot_helpers.R",   # gene_labels(), theme_de, save_assembled()
        palettes   = "04_manuscript/R/utils/palettes.R",       # pal_condition, pal_de_status, contrast_labels
        de_tables  = "results/03_benchmarking/de_concordance/bins_de_tables.rds",
        pairs      = "results/03_benchmarking/de_concordance/bins_pairs.rds",
        concord    = "results/03_benchmarking/de_concordance/bins_concordance.rds",
        compos     = "results/03_benchmarking/de_concordance/bins_composition.rds",
        de_counts  = "results/03_benchmarking/de_concordance/bins_de_counts.rds",
        roast      = "results/03_benchmarking/de_concordance/roast.rds"
    output:
        expand("extended_figures/fig4ext_de_bins/{panel}.pdf",
               panel = ["gc_b_proportion", "de_logfc", "tbet_effect_sizes", "roast", "de_logfc_ko_ctrl",
                        "composition", "de_counts", "fig4ext_de_bins"])
    log:
        "logs/04_manuscript/extended/fig4ext_de_bins.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_de_bins.txt"
    params:
        configs    = _config_files(),
        de_dir     = "results/03_benchmarking/de_concordance",
        out_dir    = "extended_figures/fig4ext_de_bins",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_de_bins_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --de_dir  {params.de_dir}  \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_cell_type_markers
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_umaps, fig4_cell_type_maps (annotation)
# Panels: marker gene dot plots per annotated cell type (MERSCOPE, Xenium),
#   each as a PDF and assembled (A-B)
# Each job runs its own copy of the script.

rule fig4ext_cell_type_markers:
    input:
        script   = "04_manuscript/R/extended/fig4ext_cell_type_markers.R",
        helpers  = "04_manuscript/R/utils/plot_helpers.R",   # save_assembled()
        palettes = "04_manuscript/R/utils/palettes.R",       # cell_type_levels, cell_type_display
        markers  = expand("results/03_benchmarking/cell_type_embedding/{platform}/marker_expression.rds",
                          platform = config["cell_type_embedding"]["markers"]["platforms"])
    output:
        panels    = expand("extended_figures/fig4ext_cell_type_markers/{platform}.pdf",
                           platform = config["cell_type_embedding"]["markers"]["platforms"]),
        assembled = "extended_figures/fig4ext_cell_type_markers/fig4ext_cell_type_markers.pdf"
    log:
        "logs/04_manuscript/extended/fig4ext_cell_type_markers.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_cell_type_markers.txt"
    params:
        configs    = _config_files(),
        input_dir  = "results/03_benchmarking/cell_type_embedding",
        out_dir    = "extended_figures/fig4ext_cell_type_markers",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_cell_type_markers_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config    {params.configs}   \
            --input_dir {params.input_dir} \
            --out_dir   {params.out_dir}   \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig4ext_cell_type_maps_all
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_cell_type_maps, fig4_cell_type_proportions
# Panels: A cell type maps of every sample, one row per platform (display orientation,
#   shared scale, 1 mm scale bars); B cell type composition per sample (stacked bars);
#   assembled page plus one PDF per panel
# Each job runs its own copy of the script.

_CTMA_PLATFORMS = list(config["cell_type_maps_all"]["platforms"])

rule fig4ext_cell_type_maps_all:
    input:
        script      = "04_manuscript/R/extended/fig4ext_cell_type_maps_all.R",
        helpers     = "04_manuscript/R/utils/plot_helpers.R",       # save_assembled, tag_panels
        ext_helpers = "04_manuscript/R/utils/extended_helpers.R",   # order_animals, theme_ext, layout_height_mm
        palettes    = "04_manuscript/R/utils/palettes.R",           # pal_cell_type_display
        coords      = expand("results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds", platform = _CTMA_PLATFORMS),
        composition = expand("results/03_benchmarking/cell_type_embedding/{platform}/composition.rds", platform = _CTMA_PLATFORMS)
    output:
        expand("extended_figures/fig4ext_cell_type_maps_all/{file}.pdf",
               file = ["fig4ext_cell_type_maps_all", "maps", "composition"])
    log:
        "logs/04_manuscript/extended/fig4ext_cell_type_maps_all.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_cell_type_maps_all.txt"
    params:
        configs    = _config_files(),
        cte_dir    = "results/03_benchmarking/cell_type_embedding",
        out_dir    = "extended_figures/fig4ext_cell_type_maps_all",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 48000,
        cpus_per_task   = 2,
        runtime         = 45,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_cell_type_maps_all_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --cte_dir {params.cte_dir} \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """

# ---------------------------------------------------------------------------
# Rule: fig4ext_fcer2a_maps
# ---------------------------------------------------------------------------
# Supports: fig4.R — fig4_tbx21_maps
# Panel (single PDF): fcer2a_maps gene maps of its animals, one row per platform
#   (fig4_tbx21_maps style: colour limit per platform, grey undetected units;
#   framing as fig5ext_gc_quantification maps, 1 mm scale bars)
# Each job runs its own copy of the script.

_FCER2A_PLATFORMS = config["fcer2a_maps"]["platforms"]

rule fig4ext_fcer2a_maps:
    input:
        script     = "04_manuscript/R/extended/fig4ext_fcer2a_maps.R",
        maps       = "04_manuscript/R/utils/spatial_maps.R",        # orient_display, scale_bar, expression_layers, round_strips
        palettes   = "04_manuscript/R/utils/palettes.R",
        coords     = expand("results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds", platform = _FCER2A_PLATFORMS),
        expression = expand("results/03_benchmarking/spatial_gene_expression/{platform}/expression.rds", platform = _FCER2A_PLATFORMS),
        outlines   = "results/03_benchmarking/gc_quantification/outlines.rds"
    output:
        "extended_figures/fig4ext_fcer2a_maps/fig4ext_fcer2a_maps.pdf"
    log:
        "logs/04_manuscript/extended/fig4ext_fcer2a_maps.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig4ext_fcer2a_maps.txt"
    params:
        configs    = _config_files(),
        cte_dir    = "results/03_benchmarking/cell_type_embedding",
        expr_dir   = "results/03_benchmarking/spatial_gene_expression",
        gc_dir     = "results/03_benchmarking/gc_quantification",
        out_dir    = "extended_figures/fig4ext_fcer2a_maps",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 32000,
        cpus_per_task   = 1,
        runtime         = 30,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig4ext_fcer2a_maps_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}  \
            --cte_dir  {params.cte_dir}  \
            --expr_dir {params.expr_dir} \
            --gc_dir   {params.gc_dir}   \
            --out_dir  {params.out_dir}  \
            > {log} 2>&1
        """

# ---------------------------------------------------------------------------
# Rule: fig5ext_gc_quantification
# ---------------------------------------------------------------------------
# Supports: fig5.R — fig5_gc_density, fig5_gc_diameter
# Panels: GC segmentation maps (map animals, all spatial platforms); GC density
#   and GC diameter with WT, KO and CTRL (MERSCOPE, Xenium); each as a PDF and
#   assembled (A-B)
# Each job runs its own copy of the script.

rule fig5ext_gc_quantification:
    input:
        script   = "04_manuscript/R/extended/fig5ext_gc_quantification.R",
        helpers  = "04_manuscript/R/utils/plot_helpers.R",   # plot_gc_density(), plot_gc_diameter(), save_assembled()
        palettes = "04_manuscript/R/utils/palettes.R",       # pal_condition
        animals  = "results/03_benchmarking/gc_quantification/animals.rds",
        gcs      = "results/03_benchmarking/gc_quantification/gcs.rds",
        outlines = "results/03_benchmarking/gc_quantification/outlines.rds"
    output:
        expand("extended_figures/fig5ext_gc_quantification/{panel}.pdf",
               panel = ["maps", "density", "diameter", "fig5ext_gc_quantification"])
    log:
        "logs/04_manuscript/extended/fig5ext_gc_quantification.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig5ext_gc_quantification.txt"
    params:
        configs    = _config_files(),
        gc_dir     = "results/03_benchmarking/gc_quantification",
        out_dir    = "extended_figures/fig5ext_gc_quantification",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 8000,
        cpus_per_task   = 1,
        runtime         = 15,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig5ext_gc_quantification_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --gc_dir  {params.gc_dir}  \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig5ext_gc_zonation
# ---------------------------------------------------------------------------
# Supports: fig5.R — fig5_gc_zonation_maps
# Panels: all-cell UMAP with the GC B cut-out by k = 2 zone; matched-k marker
#   heatmaps with k = 2 log2 FC; zone marker detection; zone alluvia; example GCs
#   across k (map animals); zone share per animal (MERSCOPE, Xenium); each as a
#   PDF and assembled (A-F); zone, log2 FC, zone share and key number tables
# Each job runs its own copy of the script.

_GCZ_PLATFORMS = list(config["gc_zonation"]["platforms"])

rule fig5ext_gc_zonation:
    input:
        script   = "04_manuscript/R/extended/fig5ext_gc_zonation.R",
        helpers  = "04_manuscript/R/utils/plot_helpers.R",   # theme_gc, save_assembled()
        palettes = "04_manuscript/R/utils/palettes.R",       # pal_gc_zone, pal_cell_type_display
        zones    = expand("results/03_benchmarking/gc_zone_recovery/{platform}/zones.rds", platform = _GCZ_PLATFORMS),
        cte      = expand("results/03_benchmarking/cell_type_embedding/{platform}/{file}.rds", platform = _GCZ_PLATFORMS,
                          file = ["umap_coords", "marker_expression", "gc_coords"]),
        gcs      = "results/03_benchmarking/gc_quantification/gcs.rds",
        animals  = "results/03_benchmarking/gc_quantification/animals.rds",
        outlines = "results/03_benchmarking/gc_quantification/outlines.rds"
    output:
        expand("extended_figures/fig5ext_gc_zonation/{panel}.pdf",
               panel = ["umap_subclusters", "zone_heatmaps", "marker_dotplot", "zone_alluvia", "gc_maps",
                        "zone_share_animal", "fig5ext_gc_zonation"]),
        expand("extended_figures/fig5ext_gc_zonation/{table}.csv",
               table = ["zone_clusters", "k2_log2fc", "zone_share_animal", "key_numbers"])
    log:
        "logs/04_manuscript/extended/fig5ext_gc_zonation.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig5ext_gc_zonation.txt"
    params:
        configs    = _config_files(),
        zone_dir   = "results/03_benchmarking/gc_zone_recovery",
        cte_dir    = "results/03_benchmarking/cell_type_embedding",
        gc_dir     = "results/03_benchmarking/gc_quantification",
        out_dir    = "extended_figures/fig5ext_gc_zonation",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 48000,
        cpus_per_task   = 2,
        runtime         = 30,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig5ext_gc_zonation_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}  \
            --zone_dir {params.zone_dir} \
            --cte_dir  {params.cte_dir}  \
            --gc_dir   {params.gc_dir}   \
            --out_dir  {params.out_dir}  \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: fig5ext_gc_gallery
# ---------------------------------------------------------------------------
# Supports: fig5.R — fig5_gc_zonation_maps
# Pages: one per platform (Visium HD, MERSCOPE, Xenium); per animal, full-tissue map
#   and gallery of the largest segmented GCs, GC B units by zone (k = zone_k rule
#   labels; Visium HD original labels); each map and gallery as a PDF; per-GC zone
#   fraction and per-animal both-zones tables
# Each job runs its own copy of the script.

_GCG_PLATFORMS = list(config["gc_gallery"]["platforms"])
_GCG_ZONE_PLATFORMS = [p for p in _GCG_PLATFORMS if p in config["gc_zonation"]["platforms"]]

rule fig5ext_gc_gallery:
    input:
        script   = "04_manuscript/R/extended/fig5ext_gc_gallery.R",
        helpers  = "04_manuscript/R/utils/plot_helpers.R",   # assembled_max_mm
        palettes = "04_manuscript/R/utils/palettes.R",       # pal_gc_zone, pal_cell_type_display
        zones    = expand("results/03_benchmarking/gc_zone_recovery/{platform}/zones.rds", platform = _GCG_ZONE_PLATFORMS),
        cte      = expand("results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds", platform = _GCG_PLATFORMS),
        gcs      = "results/03_benchmarking/gc_quantification/gcs.rds",
        outlines = "results/03_benchmarking/gc_quantification/outlines.rds"
    output:
        expand("extended_figures/fig5ext_gc_gallery/fig5ext_gc_gallery_{platform}.pdf", platform = _GCG_PLATFORMS),
        expand("extended_figures/fig5ext_gc_gallery/{platform}_{animal}_{panel}.pdf", platform = _GCG_PLATFORMS,
               animal = config["gc_gallery"]["animals"], panel = ["map", "gallery"]),
        expand("extended_figures/fig5ext_gc_gallery/{table}.csv", table = ["gc_zone_fractions", "gc_both_zones_animal"])
    log:
        "logs/04_manuscript/extended/fig5ext_gc_gallery.log"
    benchmark:
        "benchmarks/04_manuscript/extended/fig5ext_gc_gallery.txt"
    params:
        configs    = _config_files(),
        zone_dir   = "results/03_benchmarking/gc_zone_recovery",
        cte_dir    = "results/03_benchmarking/cell_type_embedding",
        gc_dir     = "results/03_benchmarking/gc_quantification",
        out_dir    = "extended_figures/fig5ext_gc_gallery",
        script_dir = "logs/04_manuscript/extended/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 64000,
        cpus_per_task   = 2,
        runtime         = 45,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/fig5ext_gc_gallery_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}  \
            --zone_dir {params.zone_dir} \
            --cte_dir  {params.cte_dir}  \
            --gc_dir   {params.gc_dir}   \
            --out_dir  {params.out_dir}  \
            > {log} 2>&1
        """
