# SpatialBench - Imaging Spatial Transcriptomics Pipeline

## About the Snakemake workflow

This project uses [Snakemake](https://snakemake.readthedocs.io/) to manage a
multi-stage spatial transcriptomics analysis pipeline that tracks dependencies
between rules automatically, caches every result as an `.rds` binary under
`results/`, and dispatches heavy jobs to the HPC via SLURM.  Only rules whose
inputs have changed are re-run, so a partially complete run can always be
resumed.

All parameters (sample paths, QC thresholds, BANKSY settings, DE contrasts)
are controlled through `config/config.yaml`.

### Quickstart

```bash
# Dry-run to see what would be executed
snakemake -n

# Run (or resume) the default target: all_bin + all_cell
snakemake --profile profiles/slurm

# All binned objects (both platforms, 8 and 16 µm)
snakemake all_bin --profile profiles/slurm

# All cell-segmented objects (default, Cellpose, Proseg, Proseg v3
# default and Cellpose; both platforms)
snakemake all_cell --profile profiles/slurm

# Run a single preprocessing target
snakemake xenium_default --profile profiles/slurm
snakemake merscope_cellpose --profile profiles/slurm

# Run all seven spatial analysis methods
snakemake spatial_analysis --profile profiles/slurm

# Run annotation for one method (after filling in config["annotations"])
snakemake spatial_annotate_merscope_default --profile profiles/slurm

# Override bin resolution
snakemake xenium_binning --config bin_resolutions=[8] --profile profiles/slurm
```

---

## Platforms and segmentation methods

| Platform  | Segmentation methods                                                |
|-----------|---------------------------------------------------------------------|
| Xenium    | Default (XeniumRanger v2), Cellpose, Proseg, Binning (8 µm, 16 µm) |
| MERSCOPE  | Default (Vizgen), Cellpose, Proseg, Binning (8 µm, 16 µm)          |

The Xenium cohort is split into two batches. **Xenium default** (9 samples,
batch24 + batch27) is used for expression analysis and pseudobulk DE.
**Xenium batch34** (5 samples) is used for cross-segmentation benchmarking
only — it contains no KO samples, so DE is not run.

---

## Input data

Nine fresh-frozen mouse spleen samples captured on both platforms:

| Sample ID | Genotype    |
|-----------|-------------|
| wt709     | Wild-type   |
| wt710     | Wild-type   |
| wt713     | Wild-type   |
| ctrl172   | Control     |
| ctrl173   | Control     |
| ctrl174   | Control     |
| ko166     | *Tbx21* KO  |
| ko167     | *Tbx21* KO  |
| ko168     | *Tbx21* KO  |

Raw data live under `/vast/projects/SpatialBench/data/` and are not tracked by
Git. Paths to each sample directory are defined per-method in
`config/config.yaml`.

---

## Analysis pipeline

### 01 — Preprocessing

One Seurat object is built per sample per method from raw platform output.
Named targets: `xenium_default`, `xenium_cellpose`, `xenium_proseg`,
`xenium_binning`, `merscope_default`, `merscope_cellpose`, `merscope_proseg`,
`merscope_binning`.

### 02 — Spatial analysis

Seven method-cohorts (e.g. `xenium_default`, `merscope_cellpose`) are
processed through the same analysis chain. Per-sample objects are QC-filtered
and LogNormalised, then merged and jointly embedded using
[BANKSY](https://github.com/prabhakarlab/Banksy) (spatial neighbourhood
augmentation) and Harmony batch correction. Leiden clusters are annotated
with cell type labels defined in `config["annotations"]`. GC B cells are
re-embedded at higher resolution to resolve Dark Zone and Light Zone
subpopulations, with zone assignments stored in `config["gc_zones"]`. Finally,
limma-voom pseudobulk DE (WT, KO and CTRL animals fitted together; KO vs WT,
KO vs CTRL and WT vs CTRL contrasts) is run per cell type on the four
cell-segmented methods that include KO samples and on the 8 µm binned MERSCOPE
and Xenium data (`xenium_binned`, `merscope_binned`).


Named targets follow the pattern:
`spatial_analysis`, `spatial_annotate_all`, `spatial_subcluster_gc_all`,
`spatial_merge_gc_zones_all`, `spatial_de_all` — or per-method variants such
as `spatial_de_merscope_default`.

### 03 — Benchmarking

Computes and compares metrics across segmentation methods and platforms,
feeding data into the manuscript figure scripts.

| Script | Description |
|---|---|
| `dataset_summary.R` | Dataset-level summary (bins, transcripts, sparsity) across VisiumHD, MERSCOPE, Xenium |
| `qc_metrics.R` | Per-bin nCount/nFeature for all platforms and resolutions; FLEX vs scRNA-seq intersect |
| `qc_backgrounds.R` | Background vs target counts, FDR, and Moran's I for MERSCOPE and Xenium |
| `probe_rank.R` | Per-probe rank tables and background-overlap gene lists for MERSCOPE and Xenium |
| `gene_comparison.R` | Pseudobulk count matrices across platforms for gene-comparison panels |
| `scrna_correlation.R` | Pseudobulk correlations between 10X FLEX scRNA-seq and each ST platform |
| `segmentation_quality.R` | Segmentation metrics, UMAP embeddings, cell type composition, MECR, and purity scores |
| `cell_composition.R` | Cell type proportions across segmentation methods |
| `de_concordance.R` | Cross-platform pseudobulk DE: top tables with CIs and TREAT for every platform, cell type and contrast (MERSCOPE, Xenium and Visium HD fits); KO vs WT log2 FC concordance (r, directional concordance) between platform pairs, and KO vs WT vs KO vs CTRL concordance within each imaging platform; Ly et al. (2019) Tbet reference signature (adj. P < 0.05) with imaging panel membership; Tbet signature ROAST (limma::roast, signature t as gene weights) on imaging cell and bin fits; cell-segmented vs 8 µm binned DE concordance, cell type composition and DE counts |
| `gc_zone_recovery.R` | Joint GC B subclustering of all animals per platform (MERSCOPE, Xenium; Harmony by sample, Leiden at the resolution giving each of k = 2-5 clusters), DZ / LZ zone call per cluster from marker z-scores, k = 2 log2 FC and zone marker detection |
| `cell_type_embedding.R` | Per-platform cell type UMAP coordinates, average silhouette width, composition per sample, cell centroids (µm, DBSCAN in-tissue flag, GC zone) for the spatial maps and for GC quantification (all animals), gene detection per sample and cell type with log-normalised expression for the spatial maps, and log-normalised GC zone marker genes for the zonation maps |
| `spatial_gene_expression.R` | Per-unit counts and log-normalised expression of configured genes (Fcer2a) for the map animals, from the `cell_type_embedding` objects and units, for `fig4ext_fcer2a_maps` |
| `gc_quantification.R` | GC segmentation per animal on Visium HD, MERSCOPE and Xenium (DBSCAN on GC B units, then a smoothed GC B fraction mask) with one-at-a-time parameter sensitivity; GC density and diameter, GC outlines for maps, KO vs WT % change and ratios with 95% CIs, Welch t-tests on animal values |
| `utils/cell_objects.R` | Shared readers for annotated Seurat / SpatialExperiment objects: metadata, reductions, centroids and gene counts (sourced by `cell_type_embedding.R` and `pseudobulk_de.R`) |

### 04 — Manuscript figures

Assembles publication-ready figures (1–5) from benchmarking outputs.

| Script | Description |
|---|---|
| `fig1.R` | Figure 1: cross-platform dataset summary (bar charts, Venn, scRNA-seq correlation) |
| `fig2_qc.R` | Figure 2: platform QC panels (spatial scatter, count/gene boxplots, FLEX comparison) |
| `fig2_background.R` | Figure 2: background/signal panels (background counts, Moran's I, FDR, probe rank-curves) |
| `fig2_gene_comparison.R` | Figure 2: gene comparison panels (pseudobulk MDS, average-expression scatter) |
| `fig3.R` | Figure 3: segmentation quality (metric boxplots, UMAP, composition, MECR, purity) |
| `fig4.R` | Figure 4: cell type UMAPs, average silhouette width, cell type spatial maps, cell type proportions, GC B cell proportion, *Tbx21* spatial maps, *Tbx21*+ unit proportion, cell type composition of *Tbx21*+ units, and pseudobulk DE (volcano, Tbet gene effect sizes and TREAT, KO vs WT log2 FC concordance between platforms) |
| `fig5.R` | Figure 5: GC zonation maps (cell types with dark and light zones, *Bcl6*, *Aicda*, *Cd83*; whole tissue and ROI) and their legends; GC density and GC diameter, KO vs WT |

---

## Repository layout

```
Snakefile                        Pipeline entry point — rule all and named sub-targets
config/
  config.yaml                    Sample paths, QC thresholds, BANKSY/Harmony/DE parameters
profiles/
  slurm/                         Snakemake SLURM profile
01_preprocessing/
  R/                             Per-platform and per-method Seurat object creation scripts
  rules/
    preprocessing.smk            Snakemake rules for all preprocessing targets
02_spatial_analysis/
  R/
    preprocess_sample.R          QC, normalisation and BANKSY
    merge_samples.R              Combine per-sample objects into one cohort object
    embed_harmony.R              BANKSY embedding + Harmony batch correction
    annotate_clusters.R          Assign cell type labels from config["annotations"]
    subcluster_gc.R              GC B cell re-embedding and subclustering
    merge_gc_zones.R             Add DZ/LZ zone labels into the full object
    pseudobulk_de.R              limma-voom pseudobulk DE per cell type (KO, WT, CTRL contrasts)
  rules/
    spatial_analysis.smk         Snakemake rules for all spatial analysis targets
03_benchmarking/
  R/
    dataset_summary.R            Dataset-level summary metrics across platforms
    qc_metrics.R                 Per-bin QC metadata for all platforms and resolutions
    qc_backgrounds.R             Background vs target counts, FDR, and Moran's I
    probe_rank.R                 Per-probe rank tables and background-overlap gene lists
    gene_comparison.R            Pseudobulk count matrices for cross-platform gene comparison
    scrna_correlation.R          scRNA-seq vs ST pseudobulk correlation
    segmentation_quality.R       Segmentation metrics, UMAP, composition, MECR, purity
    cell_composition.R           Cell type proportions across platforms
    de_concordance.R             Cross-platform DE tables, TREAT, log2 FC concordance and Tbet signature
    gc_zone_recovery.R           GC B subclustering at matched k and DZ / LZ zone calls
    cell_type_embedding.R        Cell type UMAP, ASW, composition, spatial coordinates and gene expression
    spatial_gene_expression.R    Per-unit expression of selected genes for spatial maps
    gc_quantification.R          GC segmentation, density, diameter, sensitivity and Welch tests
    utils/
      cell_objects.R             Shared readers for annotated cell objects (incl. gene counts)
  rules/
    benchmarking.smk             Snakemake rules for benchmarking targets
04_manuscript/
  R/
    fig1.R                       Figure 1: cross-platform dataset summary
    fig2_qc.R                    Figure 2: platform QC panels
    fig2_background.R            Figure 2: background and probe quality panels
    fig2_gene_comparison.R       Figure 2: gene comparison panels
    fig3.R                       Figure 3: segmentation quality comparison
    fig4.R                       Figure 4: cell type embedding, spatial maps, composition, Tbx21 and DE
    fig5.R                       Figure 5: GC zonation maps, GC density and diameter
    extended/
      fig1ext_scrna_correlation.R      Fig 1 extended: scRNA-seq correlation, two references
      fig2ext_background_persample.R   Fig 2 extended: background counts and Moran's I per sample
      fig2ext_probe_rank_persample.R   Fig 2 extended: probe rank curves per sample
      fig2ext_qc_violins.R             Fig 2 extended: QC violins
      fig2ext_qc_spatial.R             Fig 2 extended: QC spatial maps
      fig4ext_de_logfc_concordance.R   Fig 4 extended: KO vs WT log2 FC per platform pair
      fig4ext_de_volcano.R             Fig 4 extended: KO vs WT volcanoes, all cell types, MERSCOPE and Xenium
      fig4ext_de_ctrl_contrasts.R      Fig 4 extended: floxed-control contrasts, Tbet signature, effect sizes, TREAT
      fig4ext_de_roast.R               Fig 4 extended: Tbet signature ROAST tables, MERSCOPE and Xenium
      fig4ext_de_bins.R                Fig 4 extended: cell-segmented vs 8 µm binned GC B proportion, DE and ROAST
      fig4ext_cell_type_maps_all.R     Fig 4 extended: cell type maps of every sample per platform; composition per sample
      fig4ext_fcer2a_maps.R            Fig 4 extended: Fcer2a (CD23) maps, WT709, WT713, KO167, KO168, all platforms
      fig5ext_gc_quantification.R      Fig 5 extended: GC segmentation maps; GC density and diameter (all platforms; Visium HD WT and KO only)
      fig5ext_gc_zonation.R            Fig 5 extended: GC B subclustering, zone calls across k, example GCs and zone share
      fig5ext_gc_gallery.R             Fig 5 extended: per-platform GC gallery; full-tissue maps and largest GCs by zone
  rules/
    manuscript.smk               Snakemake rules for manuscript figure targets
    extended.smk                 Snakemake rules for extended figure targets
utils/
  binning_utils.R                Shared helpers for binning workflows
  segmentation_utils.R           Shared helpers for segmentation workflows
data/
  raw/                           Links to /vast/projects/SpatialBench/data (not in Git)
results/                         Pipeline outputs, one subdirectory per stage (not in Git)
benchmarks/                      Snakemake benchmark TSVs (wall time, peak memory)
logs/                            Rule-level and SLURM worker logs
figures/                         Publication-ready figures (not in Git)
```
