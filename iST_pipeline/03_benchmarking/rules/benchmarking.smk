# Purpose: Cross-platform benchmarking metrics and quality checks.
# Rules:   dataset_summary, scrna_correlation, qc_metrics, qc_metrics_roi, qc_spatial, moransi,
#          qc_backgrounds, probe_rank, gene_comparison, variance_partition,
#          segmentation_quality, segmentation_depth_curves, segmentation_depth_matched, segmentation_depth_targets,
#          cell_type_embedding, spatial_gene_expression, gc_quantification, gc_zone_recovery, de_concordance
#
# DAG (from 01_preprocessing binned objects; single job unless noted):
#   dataset_summary      all platforms, all resolutions
#   scrna_correlation    8µm; FLEX + 3' GEX; needs gene_lists
#   qc_metrics           all resolutions; needs gene_lists
#   qc_spatial           8µm; filtered + aligned objects; needs qc_metrics
#   moransi              one job per platform (MERSCOPE, Xenium); filtered 8µm
#   qc_backgrounds       MERSCOPE + Xenium, filtered 8µm; needs moransi
#   probe_rank           MERSCOPE + Xenium, 8µm
#   gene_comparison      all platforms, 8µm -> variance_partition
#   segmentation_quality one job per segmentation_comp platform x method; annotated objects + final metrics tables
#   segmentation_depth   curves: one job per platform x method; needs segmentation_quality (full-depth check)
#                        -> matched: one job per platform x method; needs all methods' curves (native depth)
#                        -> targets: single job; target tables
#   cell_type_embedding  one job per cell_type_embedding platform; annotated objects
#   spatial_gene_expression one job per platform; cell_type_embedding annotated objects
#   gc_quantification    all spatial platforms; needs cell_type_embedding gc_coords
#   gc_zone_recovery     one job per gc_zonation platform (MERSCOPE, Xenium); annotated objects
#   de_concordance       pseudobulk_de outputs (MERSCOPE, Xenium; cells and 8um bins) + Visium HD fits and Tbet reference DE table (external)
#
# Config keys used:
#   visiumhd.data_dir, visiumhd.samples          VisiumHD objects (external) and mapping
#   spatial_analysis.merscope_samples            9 MERSCOPE samples
#   spatial_analysis.xenium_default_samples      9 Xenium samples
#   bin_resolutions                              [8, 16]
#   scrna.path, scrna.sc_path                    FLEX / 3' GEX references (external)
#   scrna.wt_ids                                 matched WT animals (709, 713)
#   output_dir                                   results root
#   cell_type_embedding                          platforms, objects, silhouette, spatial, expression and marker settings
#   stalign.microns_per_pixel                    Visium HD pixel size (cell_type_embedding spatial)
#   spatial_analysis.scale_factor                LogNormalize scale factor (cell_type_embedding expression)
#   spatial_gene_expression                      platforms, genes, animals, resources
#   segmentation_comp                            metrics tables, methods, objects, MECR markers, purity settings, scRNA reference
#   segmentation_depth                           thinning fractions, seeds, calibration, resources
#   gc_quantification                            segmentation default, sensitivity alternatives, map animals
#   gc_zonation                                  GC B subclustering, matched k, zone markers and rule
#   de_concordance                               fits per platform, TREAT thresholds, platform and contrast pairs, Tbet signature, binned methods, ROAST
#
# Named sub-targets (Snakefile): benchmarking_{dataset_summary, scrna_correlation,
#   qc_metrics, qc_backgrounds, probe_rank, gene_comparison, variance_partition,
#   segmentation_quality, segmentation_depth, cell_type_embedding, gc_quantification, gc_zone_recovery,
#   de_concordance}, benchmarking_all

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _binning_inputs(platforms, resolutions, filtered = False):
    """Expand preprocessing binning paths for each platform/sample/resolution.

    filtered = True points at the post-QC (empty-bin + DBSCAN) objects written
    by filter_binned_{xenium,merscope}; False points at the raw binned objects.
    """
    suffix = "_filtered" if filtered else ""
    inputs = []
    for platform, samples in platforms.items():
        inputs += expand(
            "results/01_preprocessing/{platform}_{res}um{suffix}/{sample}_{res}um{suffix}.rds",
            platform = platform,
            sample   = samples,
            res      = resolutions,
            suffix   = suffix,
        )
    return inputs


def _config_files():
    """config/config.yaml plus any --configfile files, comma-separated in merge
    order, for scripts that read the config themselves (cell_type_embedding.R, fig4.R)."""
    extra = [str(f) for f in workflow.overwrite_configfiles if str(f) != "config/config.yaml"]
    return ",".join(["config/config.yaml"] + extra)


def _qc_bg_samples(platform):
    """Samples used for qc_backgrounds / moransi: the platform's 8µm sample
    list minus config["qc_backgrounds"]["exclude_samples"][platform]."""
    samples = {
        "merscope": config["spatial_analysis"]["merscope_samples"],
        "xenium":   config["spatial_analysis"]["xenium_default_samples"],
    }[platform]
    excluded = config["qc_backgrounds"]["exclude_samples"].get(platform) or []
    return [s for s in samples if s not in excluded]


# ---------------------------------------------------------------------------
# Rule: dataset_summary
# ---------------------------------------------------------------------------
# Per-sample dataset metrics and gene-panel lists for fig1.R.
# VisiumHD objects are external (config["visiumhd"]["data_dir"]), not listed in input:.

rule dataset_summary:
    input:
        _binning_inputs(
            platforms = {
                "merscope": config["spatial_analysis"]["merscope_samples"],
                "xenium":   config["spatial_analysis"]["xenium_default_samples"],
            },
            resolutions = config["bin_resolutions"],
            filtered    = True,
        )
    output:
        metrics    = "results/03_benchmarking/dataset_summary/metrics.rds",
        gene_lists = "results/03_benchmarking/dataset_summary/gene_lists.rds"
    log:
        "logs/03_benchmarking/dataset_summary.log"
    benchmark:
        "benchmarks/03_benchmarking/dataset_summary.txt"
    params:
        out_dir = "results/03_benchmarking/dataset_summary"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 300000,
        cpus_per_task = 16,
        runtime       = 360,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/dataset_summary.R \
            --config  config/config.yaml \
            --out_dir {params.out_dir}   \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: scrna_correlation
# ---------------------------------------------------------------------------
# Pseudobulk log10(CPM + 1) of the matched WT animals (config["scrna"]["wt_ids"])
# vs the FLEX and 3' GEX references, with Pearson r:
#   avg_expr.rds                  FLEX only, for fig1c (fig1.R)
#   correlation_by_reference.rds  both references, pairwise and common gene
#                                 sets, for fig1ext_scrna_correlation
# scRNA references and VisiumHD objects are external, not listed in input:.

rule scrna_correlation:
    input:
        script     = "03_benchmarking/R/scrna_correlation.R",   # edits to the script trigger a rerun
        gene_lists = "results/03_benchmarking/dataset_summary/gene_lists.rds",
        binned     = _binning_inputs(
            platforms = {
                "merscope": config["spatial_analysis"]["merscope_samples"],
                "xenium":   config["spatial_analysis"]["xenium_default_samples"],
            },
            resolutions = [config["bin_resolutions"][0]],
            filtered    = True,
        )
    output:
        avg_expr    = "results/03_benchmarking/scrna_correlation/avg_expr.rds",
        corr_by_ref = "results/03_benchmarking/scrna_correlation/correlation_by_reference.rds"
    log:
        "logs/03_benchmarking/scrna_correlation.log"
    benchmark:
        "benchmarks/03_benchmarking/scrna_correlation.txt"
    params:
        out_dir = "results/03_benchmarking/scrna_correlation"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 400000,
        cpus_per_task = 16,
        runtime       = 480,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --config     config/config.yaml  \
            --gene_lists {input.gene_lists}  \
            --out_dir    {params.out_dir}    \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: qc_metrics
# ---------------------------------------------------------------------------
# Per-bin nCount / nFeature (all genes and common genes) for fig2_qc.R, plus
# FLEX / scRNA-seq / VisiumHD intersect-gene metadata. VisiumHD objects are
# external (config["visiumhd"]["data_dir"]).

rule qc_metrics:
    input:
        gene_lists = "results/03_benchmarking/dataset_summary/gene_lists.rds",
        binning    = _binning_inputs(
            platforms = {
                "merscope": config["spatial_analysis"]["merscope_samples"],
                "xenium":   config["spatial_analysis"]["xenium_default_samples"],
            },
            resolutions = config["bin_resolutions"],
            filtered    = True,
        ),
        flex_rds   = config["scrna"]["path"],
        sc_rds     = config["scrna"]["sc_path"]
    output:
        metadata        = "results/03_benchmarking/qc_metrics/metadata_combined.rds",
        meta_flex       = "results/03_benchmarking/qc_metrics/metadata_flex_scrna.rds",
        genes_intersect = "results/03_benchmarking/qc_metrics/genes_intersect_flex.rds"
    log:
        "logs/03_benchmarking/qc_metrics.log"
    benchmark:
        "benchmarks/03_benchmarking/qc_metrics.txt"
    params:
        out_dir = "results/03_benchmarking/qc_metrics"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 200000,
        cpus_per_task = 16,
        runtime       = 360,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/qc_metrics.R \
            --config     config/config.yaml \
            --out_dir    {params.out_dir}   \
            --gene_lists {input.gene_lists} \
            --sc_rds     {input.sc_rds}     \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: qc_metrics_roi
# ---------------------------------------------------------------------------
# ROI-restricted qc_metrics on the fixed-size 8µm ROIs of the matched animals
# (config["stalign"]), for the Figure 2 ROI QC boxplots.

rule qc_metrics_roi:
    input:
        gene_lists = "results/03_benchmarking/dataset_summary/gene_lists.rds",
        visium     = expand(
            "results/01_preprocessing/visium_8um_roi/{sample}_8um_roi_" + ROI_SIZE_LABEL + ".rds",
            sample = config["stalign"]["visiumhd"].values(),
        ),
        merscope   = expand(
            "results/01_preprocessing/merscope_8um_roi/{sample}_8um_roi_" + ROI_SIZE_LABEL + ".rds",
            sample = config["stalign"]["matched_samples"]["merscope"].values(),
        ),
        xenium     = expand(
            "results/01_preprocessing/xenium_8um_roi/{sample}_8um_roi_" + ROI_SIZE_LABEL + ".rds",
            sample = config["stalign"]["matched_samples"]["xenium"].values(),
        )
    output:
        metadata = "results/03_benchmarking/qc_metrics/metadata_roi" + ROI_SIZE_LABEL + ".rds"
    log:
        "logs/03_benchmarking/qc_metrics_roi.log"
    benchmark:
        "benchmarks/03_benchmarking/qc_metrics_roi.txt"
    params:
        out_dir   = "results/03_benchmarking/qc_metrics",
        roi_label = ROI_SIZE_LABEL
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 32000,
        cpus_per_task = 2,
        runtime       = 60,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/qc_metrics_roi.R \
            --config     config/config.yaml \
            --out_dir    {params.out_dir}   \
            --gene_lists {input.gene_lists} \
            --roi_label  {params.roi_label} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: qc_spatial
# ---------------------------------------------------------------------------
# Per-bin coordinates and nCount / nFeature (all genes, 8µm) for the
# fig2ext_qc_spatial maps; same bins as qc_metrics (checked). Matched animals
# (config["stalign"]) use aligned coordinates. Map parameters are in
# config/qc_spatial.yaml.

rule qc_spatial:
    input:
        script     = "03_benchmarking/R/qc_spatial.R",
        helpers    = ["03_benchmarking/R/utils/qc_utils.R", "01_preprocessing/R/roi_utils.R"],
        config     = "config/config.yaml",
        qc_spatial = "config/qc_spatial.yaml",
        filtered   = _binning_inputs(
            platforms = {
                "merscope": config["spatial_analysis"]["merscope_samples"],
                "xenium":   config["spatial_analysis"]["xenium_default_samples"],
            },
            resolutions = [8],
            filtered    = True,
        ),
        aligned    = expand(
            "results/01_preprocessing/{platform}_8um_aligned/{sample}_8um_aligned.rds",
            zip,
            platform = ["merscope"] * len(config["stalign"]["matched_samples"]["merscope"])
                     + ["xenium"]   * len(config["stalign"]["matched_samples"]["xenium"]),
            sample   = list(config["stalign"]["matched_samples"]["merscope"].values())
                     + list(config["stalign"]["matched_samples"]["xenium"].values()),
        ),
        visium     = expand(
            config["visiumhd"]["data_dir"] + "/{file}",
            file = config["visiumhd"]["samples"].values(),
        ),
        metadata   = "results/03_benchmarking/qc_metrics/metadata_combined.rds"
    output:
        bins = "results/03_benchmarking/qc_spatial/bins_8um.rds"
    log:
        "logs/03_benchmarking/qc_spatial.log"
    benchmark:
        "benchmarks/03_benchmarking/qc_spatial.txt"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb          = 24000,
        cpus_per_task   = 2,
        runtime         = 60,
        slurm_partition = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose {input.script} \
            --config     {input.config}     \
            --qc_spatial {input.qc_spatial} \
            --metadata   {input.metadata}   \
            --bin_size   8                  \
            --out_rds    {output.bins}      \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: moransi
# ---------------------------------------------------------------------------
# Moran's I of background (MERSCOPE Blanks / Xenium unassigned codewords) vs
# target features, filtered 8µm. Samples exclude
# config["qc_backgrounds"]["exclude_samples"] (MERSCOPE Batch22 samples have
# no blank-probe signal).
# sf and magick need the geos/proj/gdal and ImageMagick modules.

rule moransi:
    wildcard_constraints:
        platform = "merscope|xenium"
    input:
        lambda wc: _binning_inputs(
            platforms   = {wc.platform: _qc_bg_samples(wc.platform)},
            resolutions = [config["bin_resolutions"][0]],
            filtered    = True,
        )
    output:
        rds = "results/03_benchmarking/moransi/{platform}_moransi.rds"
    log:
        "logs/03_benchmarking/moransi/{platform}.log"
    benchmark:
        "benchmarks/03_benchmarking/moransi/{platform}.txt"
    params:
        resolution = 100
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "proj/9.4.0",
        "gdal/3.9.0",
        "ImageMagick/7.1.1"
    resources:
        mem_mb        = 64000,
        cpus_per_task = 2,
        runtime       = 240,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/moransi.R \
            --config     config/config.yaml \
            --platform   {wildcards.platform} \
            --resolution {params.resolution} \
            --out_rds    {output.rds} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: qc_backgrounds
# ---------------------------------------------------------------------------
# Background vs target count summaries and FDR, plus combined Moran's I, for
# fig2_background.R.

rule qc_backgrounds:
    input:
        rds = _binning_inputs(
            platforms = {
                "merscope": _qc_bg_samples("merscope"),
                "xenium":   _qc_bg_samples("xenium"),
            },
            resolutions = [config["bin_resolutions"][0]],
            filtered    = True,
        ),
        moransi_mer = "results/03_benchmarking/moransi/merscope_moransi.rds",
        moransi_xen = "results/03_benchmarking/moransi/xenium_moransi.rds"
    output:
        bg_per_sample = "results/03_benchmarking/qc_backgrounds/background_per_sample.rds",
        bg_summary    = "results/03_benchmarking/qc_backgrounds/background_summary.rds",
        fdr           = "results/03_benchmarking/qc_backgrounds/fdr_results.rds",
        moransi       = "results/03_benchmarking/qc_backgrounds/moransi_combined.rds"
    log:
        "logs/03_benchmarking/qc_backgrounds.log"
    benchmark:
        "benchmarks/03_benchmarking/qc_backgrounds.txt"
    params:
        out_dir = "results/03_benchmarking/qc_backgrounds"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 100000,
        cpus_per_task = 8,
        runtime       = 180,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/qc_backgrounds.R \
            --config      config/config.yaml   \
            --out_dir     {params.out_dir}     \
            --moransi_mer {input.moransi_mer}  \
            --moransi_xen {input.moransi_xen}  \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: probe_rank
# ---------------------------------------------------------------------------
# Per-probe rank tables, target probes within background levels (is_overlap),
# and the S-curve label pool for fig2_background.R. Same sample exclusions as
# qc_backgrounds / moransi.

rule probe_rank:
    input:
        _binning_inputs(
            platforms = {
                "merscope": _qc_bg_samples("merscope"),
                "xenium":   _qc_bg_samples("xenium"),
            },
            resolutions = [config["bin_resolutions"][0]],
            filtered    = True,
        )
    output:
        ranked        = "results/03_benchmarking/probe_rank/ranked_plat.rds",
        ranked_sample = "results/03_benchmarking/probe_rank/ranked_sample.rds",
        label_pool    = "results/03_benchmarking/probe_rank/label_pool_genes.csv"
    log:
        "logs/03_benchmarking/probe_rank.log"
    benchmark:
        "benchmarks/03_benchmarking/probe_rank.txt"
    params:
        out_dir      = "results/03_benchmarking/probe_rank"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 100000,
        cpus_per_task = 8,
        runtime       = 180,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/probe_rank.R \
            --config       config/config.yaml      \
            --out_dir      {params.out_dir}        \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: gene_comparison
# ---------------------------------------------------------------------------
# 8µm pseudobulk counts for the four matched animals
# (config["gene_comparison"]["animals"]) on genes present in all 12 datasets,
# for fig2_gene_comparison.R.
# External VisiumHD objects are listed as inputs so a missing file fails at
# DAG build time.

def _gene_comparison_samples(platform):
    """Sample names on one platform for the matched gene_comparison animals."""
    return [a[platform] for a in config["gene_comparison"]["animals"].values()]


def _gene_comparison_visiumhd_inputs():
    """Paths to the VisiumHD 8µm objects for the matched animals."""
    vhd = config["visiumhd"]
    return [f'{vhd["data_dir"].rstrip("/")}/{vhd["samples"][s]}'
            for s in _gene_comparison_samples("visiumhd")]


rule gene_comparison:
    input:
        binned = _binning_inputs(
            platforms = {
                "merscope": _gene_comparison_samples("merscope"),
                "xenium":   _gene_comparison_samples("xenium"),
            },
            resolutions = [config["bin_resolutions"][0]],
            filtered    = True,
        ),
        visiumhd = _gene_comparison_visiumhd_inputs()
    output:
        dge        = "results/03_benchmarking/gene_comparison/dge.rds",
        counts_mat = "results/03_benchmarking/gene_comparison/counts_mat.rds"
    log:
        "logs/03_benchmarking/gene_comparison.log"
    benchmark:
        "benchmarks/03_benchmarking/gene_comparison.txt"
    params:
        out_dir = "results/03_benchmarking/gene_comparison"
    envmodules:
        "R/4.4.1",
        "geos/3.12.1",
        "hdf5/1.12.3",
        "proj/9.4.0",
        "gdal/3.9.0"
    resources:
        mem_mb        = 200000,
        cpus_per_task = 16,
        runtime       = 240,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/gene_comparison.R \
            --config  config/config.yaml \
            --out_dir {params.out_dir}   \
            > {log} 2>&1
        """

# ---------------------------------------------------------------------------
# Rule: variance_partition
# ---------------------------------------------------------------------------
# PERMANOVA of the matched pseudobulk profiles (~ Platform + Group, sequential
# SS) for fig2_gene_comparison.R. Platform is permuted within Animal; Group
# (constant within Animal) is not tested.

rule variance_partition:
    input:
        dge = "results/03_benchmarking/gene_comparison/dge.rds"
    output:
        permanova          = "results/03_benchmarking/variance_partition/permanova_results.rds",
        variance_explained = "results/03_benchmarking/variance_partition/variance_explained.rds"
    log:
        "logs/03_benchmarking/variance_partition.log"
    benchmark:
        "benchmarks/03_benchmarking/variance_partition.txt"
    params:
        out_dir = "results/03_benchmarking/variance_partition"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb        = 8000,
        cpus_per_task = 1,
        runtime       = 30,
        slurm_partition     = "regular"
    shell:
        """
        Rscript --no-save --no-restore --verbose 03_benchmarking/R/variance_partition.R \
            --dge     {input.dge}      \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: segmentation_quality
# ---------------------------------------------------------------------------
# Summary metrics, UMAP coordinates, cell type composition, MECR and
# negative-marker purity (pooled, per cell type, per sample) for one platform x
# segmentation method (config segmentation_comp). Metrics come from the final
# summary metrics tables (external); input object is the spatial_annotate output
# unless overridden by config/dev_overrides.yaml (--configfile).
# Each job runs its own copy of the script.

def _seg_settings(platform, method):
    """Method block of config["segmentation_comp"] with platform defaults and override applied."""
    p = config["segmentation_comp"]["platforms"][platform]
    m = dict(p.get("defaults") or {})
    m.update(p["methods"][method])
    m.update(m.pop("override", None) or {})
    return m


rule segmentation_quality:
    wildcard_constraints:
        platform = "|".join(config["segmentation_comp"]["platforms"]),
        method   = "|".join(config["segmentation_comp"]["methods"])
    input:
        script  = "03_benchmarking/R/segmentation_quality.R",
        utils   = "03_benchmarking/R/utils/segmentation_metrics.R",
        object  = lambda wc: _seg_settings(wc.platform, wc.method)["object"],
        metrics = lambda wc: config["segmentation_comp"]["platforms"][wc.platform]["metrics_csv"],
        scrna   = config["segmentation_comp"]["scrna_path"]
    output:
        expand("results/03_benchmarking/segmentation_quality/{{platform}}/{{method}}/{file}.rds",
               file = ["metrics", "umap_coords", "composition", "mecr",
                       "purity", "purity_ct", "purity_sample"])
    log:
        "logs/03_benchmarking/segmentation_quality/{platform}_{method}.log"
    benchmark:
        "benchmarks/03_benchmarking/segmentation_quality/{platform}_{method}.txt"
    params:
        configs    = _config_files(),
        out_dir    = "results/03_benchmarking/segmentation_quality/{platform}/{method}",
        script_dir = "logs/03_benchmarking/segmentation_quality/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 64000,
        cpus_per_task   = 1,
        runtime         = 30,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/{wildcards.platform}_{wildcards.method}_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}     \
            --platform {wildcards.platform} \
            --method   {wildcards.method}   \
            --out_dir  {params.out_dir}     \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: segmentation_depth_curves, segmentation_depth_matched, segmentation_depth_targets
# ---------------------------------------------------------------------------
# Segmentation quality under binomial thinning (config segmentation_depth), for
# fig3ext_segmentation_depth. curves: MECR and purity per depth fraction x seed;
# full depth must equal the segmentation_quality outputs; also full-depth median
# transcripts per cell (pooled, per cell type). matched: thinned to the platform's
# lowest method median (pooled) and per cell type to the lowest method median for
# that type; needs all methods' native depth. targets: target tables.
# Each job runs its own copy of the script.

_depth_res = config["segmentation_depth"]["resources"]


rule segmentation_depth_curves:
    wildcard_constraints:
        platform = "|".join(config["segmentation_comp"]["platforms"]),
        method   = "|".join(config["segmentation_comp"]["methods"])
    input:
        script  = "03_benchmarking/R/segmentation_depth.R",
        utils   = "03_benchmarking/R/utils/segmentation_metrics.R",
        object  = lambda wc: _seg_settings(wc.platform, wc.method)["object"],
        scrna   = config["segmentation_comp"]["scrna_path"],
        quality = expand("results/03_benchmarking/segmentation_quality/{{platform}}/{{method}}/{file}.rds",
                         file = ["mecr", "purity", "purity_ct", "purity_sample"])
    output:
        curves = "results/03_benchmarking/segmentation_depth/{platform}/{method}/curves.rds",
        native = "results/03_benchmarking/segmentation_depth/{platform}/{method}/native_depth.rds"
    log:
        "logs/03_benchmarking/segmentation_depth/{platform}_{method}_curves.log"
    benchmark:
        "benchmarks/03_benchmarking/segmentation_depth/{platform}_{method}_curves.txt"
    params:
        configs    = _config_files(),
        out_dir    = "results/03_benchmarking/segmentation_depth/{platform}/{method}",
        script_dir = "logs/03_benchmarking/segmentation_depth/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = _depth_res["curves"]["mem_mb"],
        cpus_per_task   = 1,
        runtime         = _depth_res["curves"]["runtime"],
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/{wildcards.platform}_{wildcards.method}_curves_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}     \
            --platform {wildcards.platform} \
            --method   {wildcards.method}   \
            --mode     curves               \
            --out_dir  {params.out_dir}     \
            > {log} 2>&1
        """


rule segmentation_depth_matched:
    wildcard_constraints:
        platform = "|".join(config["segmentation_comp"]["platforms"]),
        method   = "|".join(config["segmentation_comp"]["methods"])
    input:
        script = "03_benchmarking/R/segmentation_depth.R",
        utils  = "03_benchmarking/R/utils/segmentation_metrics.R",
        object = lambda wc: _seg_settings(wc.platform, wc.method)["object"],
        scrna  = config["segmentation_comp"]["scrna_path"],
        native = expand("results/03_benchmarking/segmentation_depth/{{platform}}/{m}/native_depth.rds",
                        m = list(config["segmentation_comp"]["methods"]))
    output:
        matched    = "results/03_benchmarking/segmentation_depth/{platform}/{method}/matched.rds",
        ct_matched = "results/03_benchmarking/segmentation_depth/{platform}/{method}/ct_matched.rds"
    log:
        "logs/03_benchmarking/segmentation_depth/{platform}_{method}_matched.log"
    benchmark:
        "benchmarks/03_benchmarking/segmentation_depth/{platform}_{method}_matched.txt"
    params:
        configs    = _config_files(),
        depth_dir  = "results/03_benchmarking/segmentation_depth",
        out_dir    = "results/03_benchmarking/segmentation_depth/{platform}/{method}",
        script_dir = "logs/03_benchmarking/segmentation_depth/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = _depth_res["matched"]["mem_mb"],
        cpus_per_task   = 1,
        runtime         = _depth_res["matched"]["runtime"],
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/{wildcards.platform}_{wildcards.method}_matched_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config    {params.configs}     \
            --platform  {wildcards.platform} \
            --method    {wildcards.method}   \
            --mode      matched              \
            --depth_dir {params.depth_dir}   \
            --out_dir   {params.out_dir}     \
            > {log} 2>&1
        """


rule segmentation_depth_targets:
    input:
        script  = "03_benchmarking/R/segmentation_depth_targets.R",
        matched = expand("results/03_benchmarking/segmentation_depth/{platform}/{method}/{file}.rds",
                         platform = list(config["segmentation_comp"]["platforms"]),
                         method   = list(config["segmentation_comp"]["methods"]),
                         file     = ["matched", "ct_matched"])
    output:
        targets = "results/03_benchmarking/segmentation_depth/targets.csv",
        pooled  = "results/03_benchmarking/segmentation_depth/pooled_targets.csv"
    log:
        "logs/03_benchmarking/segmentation_depth/targets.log"
    benchmark:
        "benchmarks/03_benchmarking/segmentation_depth/targets.txt"
    params:
        configs    = _config_files(),
        depth_dir  = "results/03_benchmarking/segmentation_depth",
        script_dir = "logs/03_benchmarking/segmentation_depth/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 4000,
        cpus_per_task   = 1,
        runtime         = 10,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/targets_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config    {params.configs}   \
            --depth_dir {params.depth_dir} \
            --out_dir   {params.depth_dir} \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: cell_type_embedding
# ---------------------------------------------------------------------------
# UMAP coordinates and ASW of annotated cell types in the stored embedding,
# cell type composition per sample, cell centroids (µm, DBSCAN in_tissue, GC zone)
# for the spatial animals (all animals in gc_coords, for gc_quantification),
# and gene detection per sample x cell type plus log-normalised expression for
# the spatial animals, per platform, for fig4.R and fig5.R; panel gene summaries
# per sample x cell type for fig4ext_cell_type_markers.
# Input object from config cell_type_embedding: external object or the
# spatial_annotate output, plus the GC zone object (platforms.*.zones.object,
# e.g. spatial_merge_gc_zones output), unless overridden by config/dev_overrides.yaml
# (--configfile); see _cell_type_embedding_inputs().
# Each job runs its own copy of the script.

_CTE_PLATFORMS = list(config["cell_type_embedding"]["platforms"])

_CTE_RESOURCES = {
    "snrna":    {"mem_mb": 16000,  "cpus_per_task": 1, "runtime": 30},
    "visiumhd": {"mem_mb": 128000, "cpus_per_task": 4, "runtime": 120},
    "merscope": {"mem_mb": 64000,  "cpus_per_task": 2, "runtime": 60},
    "xenium":   {"mem_mb": 64000,  "cpus_per_task": 2, "runtime": 60},
}


def _cte_settings(platform):
    """Platform block of config["cell_type_embedding"] with its override applied."""
    p = dict(config["cell_type_embedding"]["platforms"][platform])
    p.update(p.pop("override", None) or {})
    return p


def _cell_type_embedding_inputs(wc):
    """Object (and Visium HD embedding object, GC zone object) for one platform."""
    p = _cte_settings(wc.platform)
    objects = [p.get("object") or f"results/02_spatial_analysis/{p['method']}/annotated.rds"]
    if "embedding_object" in p:
        objects.append(p["embedding_object"])
    zone_object = (p.get("zones") or {}).get("object")
    if zone_object and wc.platform in config["cell_type_embedding"]["spatial"]["platforms"]:
        objects.append(zone_object)
    return objects


rule cell_type_embedding:
    wildcard_constraints:
        platform = "|".join(_CTE_PLATFORMS)
    input:
        script  = "03_benchmarking/R/cell_type_embedding.R",
        utils   = "03_benchmarking/R/utils/cell_objects.R",
        objects = _cell_type_embedding_inputs
    output:
        umap_coords = "results/03_benchmarking/cell_type_embedding/{platform}/umap_coords.rds",
        repeats     = "results/03_benchmarking/cell_type_embedding/{platform}/asw_repeats.rds",
        summary     = "results/03_benchmarking/cell_type_embedding/{platform}/asw_summary.rds",
        cluster     = "results/03_benchmarking/cell_type_embedding/{platform}/asw_cluster.rds",
        exclusions  = "results/03_benchmarking/cell_type_embedding/{platform}/exclusions.rds",
        composition = "results/03_benchmarking/cell_type_embedding/{platform}/composition.rds",
        spatial     = "results/03_benchmarking/cell_type_embedding/{platform}/spatial_coords.rds",
        gc_coords   = "results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds",
        detection   = "results/03_benchmarking/cell_type_embedding/{platform}/gene_detection.rds",
        expression  = "results/03_benchmarking/cell_type_embedding/{platform}/spatial_expression.rds",
        genes       = "results/03_benchmarking/cell_type_embedding/{platform}/spatial_genes.rds",
        markers     = "results/03_benchmarking/cell_type_embedding/{platform}/marker_expression.rds"
    log:
        "logs/03_benchmarking/cell_type_embedding/{platform}.log"
    benchmark:
        "benchmarks/03_benchmarking/cell_type_embedding/{platform}.txt"
    params:
        configs    = _config_files(),
        out_dir    = "results/03_benchmarking/cell_type_embedding/{platform}",
        script_dir = "logs/03_benchmarking/cell_type_embedding/scripts"
    envmodules:
        "R/4.4.1",
        "ImageMagick/7.1.1"
    resources:
        mem_mb          = lambda wc: _CTE_RESOURCES[wc.platform]["mem_mb"],
        cpus_per_task   = lambda wc: _CTE_RESOURCES[wc.platform]["cpus_per_task"],
        runtime         = lambda wc: _CTE_RESOURCES[wc.platform]["runtime"],
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/{wildcards.platform}_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}     \
            --platform {wildcards.platform} \
            --out_dir  {params.out_dir}     \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: spatial_gene_expression
# ---------------------------------------------------------------------------
# Per-unit counts and log-normalised expression of config spatial_gene_expression
# genes for its animals, from the cell_type_embedding object of each platform
# (same units and cell ids as gc_coords.rds), for fig4ext_fcer2a_maps.
# Each job runs its own copy of the script.

_sge = config["spatial_gene_expression"]


rule spatial_gene_expression:
    wildcard_constraints:
        platform = "|".join(_sge["platforms"])
    input:
        script = "03_benchmarking/R/spatial_gene_expression.R",
        utils  = "03_benchmarking/R/utils/cell_objects.R",
        object = lambda wc: _cell_type_embedding_inputs(wc)[0]
    output:
        "results/03_benchmarking/spatial_gene_expression/{platform}/expression.rds"
    log:
        "logs/03_benchmarking/spatial_gene_expression/{platform}.log"
    benchmark:
        "benchmarks/03_benchmarking/spatial_gene_expression/{platform}.txt"
    params:
        configs    = _config_files(),
        out_dir    = "results/03_benchmarking/spatial_gene_expression/{platform}",
        script_dir = "logs/03_benchmarking/spatial_gene_expression/scripts"
    envmodules:
        "R/4.4.1",
        "ImageMagick/7.1.1"
    resources:
        mem_mb          = lambda wc: _sge["resources"][wc.platform]["mem_mb"],
        cpus_per_task   = 2,
        runtime         = lambda wc: _sge["resources"][wc.platform]["runtime"],
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/{wildcards.platform}_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}     \
            --platform {wildcards.platform} \
            --out_dir  {params.out_dir}     \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: gc_quantification
# ---------------------------------------------------------------------------
# GC segmentation per animal from cell_type_embedding gc_coords (all animals,
# spatial platforms): DBSCAN on GC B units, then a smoothed GC B fraction mask;
# default run plus one-at-a-time sensitivity runs (config gc_quantification).
# Per-GC and per-animal tables, GC and tissue outlines of the map animals, Welch
# t-tests on animal values, KO/WT ratios with 95% CIs, % change and sensitivity
# CSVs. For fig5.R and fig5ext_gc_quantification.

rule gc_quantification:
    input:
        script = "03_benchmarking/R/gc_quantification.R",
        coords = expand("results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds",
                        platform = config["cell_type_embedding"]["spatial"]["platforms"])
    output:
        gcs         = "results/03_benchmarking/gc_quantification/gcs.rds",
        animals     = "results/03_benchmarking/gc_quantification/animals.rds",
        outlines    = "results/03_benchmarking/gc_quantification/outlines.rds",
        welch       = "results/03_benchmarking/gc_quantification/welch_tests.csv",
        ratio_ci    = "results/03_benchmarking/gc_quantification/ratio_ci.csv",
        pct_change  = "results/03_benchmarking/gc_quantification/pct_change.csv",
        sensitivity = "results/03_benchmarking/gc_quantification/sensitivity.csv"
    log:
        "logs/03_benchmarking/gc_quantification.log"
    benchmark:
        "benchmarks/03_benchmarking/gc_quantification.txt"
    params:
        configs    = _config_files(),
        input_dir  = "results/03_benchmarking/cell_type_embedding",
        out_dir    = "results/03_benchmarking/gc_quantification",
        script_dir = "logs/03_benchmarking/gc_quantification/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 160000,
        cpus_per_task   = 16,
        runtime         = 120,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/gc_quantification_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config    {params.configs}   \
            --input_dir {params.input_dir} \
            --out_dir   {params.out_dir}   \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: gc_zone_recovery
# ---------------------------------------------------------------------------
# Joint GC B subclustering of all animals per platform (config gc_zonation): Harmony
# by sample, Leiden at the resolution giving each matched k, DZ/LZ zone call per
# cluster from marker z-scores; zone marker detection. For fig5ext_gc_zonation.
# Object as cell_type_embedding (config/dev_overrides.yaml applies).
# Each job runs its own copy of the script.

rule gc_zone_recovery:
    wildcard_constraints:
        platform = "|".join(config["gc_zonation"]["platforms"])
    input:
        script = "03_benchmarking/R/gc_zone_recovery.R",
        utils  = "03_benchmarking/R/utils/cell_objects.R",
        object = lambda wc: _cte_settings(wc.platform).get("object")
                 or f"results/02_spatial_analysis/{_cte_settings(wc.platform)['method']}/annotated.rds"
    output:
        zones = "results/03_benchmarking/gc_zone_recovery/{platform}/zones.rds"
    log:
        "logs/03_benchmarking/gc_zone_recovery/{platform}.log"
    benchmark:
        "benchmarks/03_benchmarking/gc_zone_recovery/{platform}.txt"
    params:
        configs    = _config_files(),
        out_dir    = "results/03_benchmarking/gc_zone_recovery/{platform}",
        script_dir = "logs/03_benchmarking/gc_zone_recovery/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 192000,
        cpus_per_task   = 8,
        runtime         = 120,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/{wildcards.platform}_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config   {params.configs}     \
            --platform {wildcards.platform} \
            --out_dir  {params.out_dir}     \
            > {log} 2>&1
        """


# ---------------------------------------------------------------------------
# Rule: de_concordance
# ---------------------------------------------------------------------------
# Top tables (with CIs) and TREAT for every platform, cell type and contrast;
# log2 FC concordance (r, directional concordance) between platform pairs and
# between contrast pairs within a platform; Tbet reference signature with panel
# membership and its ROAST (imaging cells and bins); cell-segmented vs 8um
# binned DE, concordance and composition. For fig4.R and the fig4ext_de_*
# extended figures. Imaging outputs from spatial_de_pseudobulk; Visium HD fits
# and the Tbet reference DE table are external.

def _de_concordance_inputs(wildcards):
    """Pseudobulk fits per imaging method and the Visium HD fits."""
    return [
        p["fits"] if "fits" in p else f"results/02_spatial_analysis/{p['method']}/pseudobulk_de/de_results.rds"
        for p in config["de_concordance"]["platforms"].values()
    ]


def _de_concordance_pseudobulk(wildcards):
    """voom and replicates for every imaging method; fits for the binned methods."""
    dc = config["de_concordance"]
    cells = [p["method"] for p in dc["platforms"].values() if "method" in p]
    bins = list(dc["bins"]["methods"].values())
    out = [f"results/02_spatial_analysis/{m}/pseudobulk_de/{f}.rds"
           for m in cells + bins for f in ("voom", "replicates")]
    return out + [f"results/02_spatial_analysis/{m}/pseudobulk_de/de_results.rds" for m in bins]


rule de_concordance:
    input:
        script         = "03_benchmarking/R/de_concordance.R",
        fits           = _de_concordance_inputs,
        pseudobulk     = _de_concordance_pseudobulk,
        tbet_signature = config["de_concordance"]["tbet_signature"]["file"]
    output:
        de_tables            = "results/03_benchmarking/de_concordance/de_tables.rds",
        treat                = "results/03_benchmarking/de_concordance/treat.rds",
        logfc_pairs          = "results/03_benchmarking/de_concordance/logfc_pairs.rds",
        concordance          = "results/03_benchmarking/de_concordance/concordance.rds",
        contrast_pairs       = "results/03_benchmarking/de_concordance/contrast_pairs.rds",
        contrast_concordance = "results/03_benchmarking/de_concordance/contrast_concordance.rds",
        tbet_signature       = "results/03_benchmarking/de_concordance/tbet_signature.rds",
        bins_de_tables       = "results/03_benchmarking/de_concordance/bins_de_tables.rds",
        bins_pairs           = "results/03_benchmarking/de_concordance/bins_pairs.rds",
        bins_concordance     = "results/03_benchmarking/de_concordance/bins_concordance.rds",
        bins_composition     = "results/03_benchmarking/de_concordance/bins_composition.rds",
        bins_de_counts       = "results/03_benchmarking/de_concordance/bins_de_counts.rds",
        roast                = "results/03_benchmarking/de_concordance/roast.rds",
        roast_csv            = "results/03_benchmarking/de_concordance/roast.csv"
    log:
        "logs/03_benchmarking/de_concordance.log"
    benchmark:
        "benchmarks/03_benchmarking/de_concordance.txt"
    params:
        configs    = _config_files(),
        out_dir    = "results/03_benchmarking/de_concordance",
        script_dir = "logs/03_benchmarking/de_concordance/scripts"
    envmodules:
        "R/4.4.1"
    resources:
        mem_mb          = 16000,
        cpus_per_task   = 1,
        runtime         = 30,
        slurm_partition = "regular"
    shell:
        """
        mkdir -p {params.script_dir}
        script_copy={params.script_dir}/de_concordance_${{SLURM_JOB_ID:-local}}.R
        cp {input.script} $script_copy
        Rscript --no-save --no-restore --verbose $script_copy \
            --config  {params.configs} \
            --out_dir {params.out_dir} \
            > {log} 2>&1
        """
