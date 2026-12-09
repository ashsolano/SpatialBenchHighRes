# Imaging spatial transcriptomics benchmarking of *Tbx21* conditional knockout mouse spleen

Analysis code for the MERSCOPE and Xenium data, and the cross-platform comparisons with
Visium HD, in:

> Solano, Yip, Wang, Amann-Zalcenstein *et al.* *SpatialBenchHighRes*: Comparative
> cross-platform benchmarking of high-resolution spatial transcriptomics using matched mouse
> lymphoid tissue.

This folder covers:
- Seurat object creation for every segmentation method and for 8 / 16 µm bins
- STalign registration of matched sections and a shared region of interest (ROI)
- BANKSY / Harmony embedding, cell type annotation and germinal centre (GC) subclustering
- pseudo-bulk differential expression (KO vs WT, KO vs CTRL, WT vs CTRL)
- cross-platform benchmarking (QC, background, segmentation, DE and GC metrics)
- the manuscript and extended figures

The Visium HD differential expression analysis is in
[`../VisiumHD_DE_analysis`](../VisiumHD_DE_analysis).

[`FIGURES.md`](FIGURES.md) lists every figure and table output and the target that makes it.

## Data

Raw data: BioStudies [S-BSST2361](https://doi.org/10.6019/S-BSST2361).

Nine mouse spleens (WT 709, 710, 713; floxed control 172, 173, 174; *Tbx21* KO 166, 167, 168)
were profiled on MERSCOPE and Xenium. **Xenium default** (batch24 + batch27) is used for
expression analysis and DE. **Xenium batch34** (5 samples, no KO) is used for segmentation
benchmarking only.

| Platform | Segmentation methods |
|---|---|
| Xenium | Default (Xenium Ranger v2), Cellpose, Proseg, Proseg v3 (default and Cellpose), bins (8 µm, 16 µm) |
| MERSCOPE | Default (Vizgen), Cellpose, Proseg, Proseg v3 (default and Cellpose), bins (8 µm, 16 µm) |

All input paths are in [`config/config.yaml`](config/config.yaml); the scripts contain none.
After download, edit these keys:

| Key | Content |
|---|---|
| `xenium`, `merscope` | Platform output directory per sample (Xenium: including `/outs`) |
| `xenium_cellpose`, `merscope_cellpose` | Cellpose segmentation per sample |
| `xenium_proseg`, `merscope_proseg` | Proseg and Proseg v3 segmentation per sample |
| `visiumhd` | Visium HD Seurat objects |
| `scrna` | Flex snRNA-seq reference (`scFlex_seu.rds`) |
| `segmentation_comp`, `cell_type_embedding`, `de_concordance` | Visium HD objects and fits from `VisiumHD_DE_analysis` |
| `stalign.python_bin` | Python of the STalign environment (see below) |

Outputs go under `output_dir` (default `results/`).

## Running the pipeline

The pipeline uses [Snakemake](https://snakemake.readthedocs.io/).

### Environment

**R:** R 4.4.1 and Bioconductor 3.19, with package versions pinned by
[`renv`](https://rstudio.github.io/renv/). Load the HPC modules below, then in this folder:

```r
renv::restore()
```

**Python:** two conda environments, one for Snakemake and one for STalign:

```bash
conda env create -p <prefix>/snakemake -f envs/snakemake.yml
conda env create -p <prefix>/stalign   -f envs/stalign.yml
```

Then set `stalign.python_bin` in `config/config.yaml` to `<prefix>/stalign/bin/python`.

**HPC modules** (not installed by `renv`): `R/4.4.1`, `geos/3.12.1`, `proj/9.4.0`,
`gdal/3.9.0`, `ImageMagick/7.1.1`. Load them before `renv::restore()`, or `sf` and
`magick` fail to install.

Where to find the details:

| File | Contents |
|---|---|
| `renv.lock` | Every R package version, with GitHub packages pinned to commits |
| `renv/settings.json` | `hdf5r` is excluded on purpose: if installed, it changes how MERSCOPE boundaries are read (`utils/segmentation_utils.R`) |
| `envs/*.yml` | Python package versions, with STalign pinned to v1.0.1 |
| `*/rules/*.smk` | The modules each rule loads (`envmodules:`) |

### Run

On a SLURM cluster, with the Snakemake environment active, from this folder:

```bash
snakemake -n --profile profiles/slurm      # dry run
snakemake --profile profiles/slurm         # run or resume the default target
```

[`profiles/slurm/config.yaml`](profiles/slurm/config.yaml) holds all SLURM settings and loads
each rule's modules (`software-deployment-method: env-modules`). Resources per rule are set in
the `.smk` files.

Without SLURM, load the modules above (or add `--sdm env-modules`) and drop the profile:

```bash
snakemake --cores 8 --rerun-triggers input mtime params
```

`--rerun-triggers` matches the profile, so editing a rule's shell command or modules doesn't
rerun finished jobs. Some rules need up to 400 GB of memory (see `resources:` in the rules).

Named targets include `all_bin`, `all_cell`, `xenium_default`, `merscope_cellpose`,
`spatial_analysis`, `spatial_de_all` and per-method variants such as
`spatial_de_merscope_default`.

## Analysis

### 01 — Preprocessing

One Seurat object per sample and method from raw platform output, plus 8 and 16 µm bins.
Matched MERSCOPE and Xenium sections are registered to Visium HD with STalign, and a shared
ROI is extracted from each.

### 02 — Spatial analysis

Seven method cohorts (e.g. `xenium_default`, `merscope_cellpose`) go through the same chain.
Per-sample objects are QC-filtered and log-normalised, merged, and embedded with
[BANKSY](https://github.com/prabhakarlab/Banksy) and Harmony. Leiden clusters are labelled
from `config["annotations"]`. GC B cells are re-embedded to resolve dark zone (DZ) and light
zone (LZ) subpopulations (`config["gc_zones"]`).

Pseudo-bulk DE (`pseudobulk_de.R`) sums counts per cell type and animal and fits limma-voom
with `~ 0 + condition` (WT, KO and CTRL animals together). The contrasts, conditions, minimum
replicates and voom span are read from `config["pseudobulk_de"]`. It runs on the four
cell-segmented methods with KO samples and on the 8 µm MERSCOPE and Xenium bins.

### 03 — Benchmarking

| Script | Description |
|---|---|
| `dataset_summary.R` | Dataset-level summary (bins, transcripts, sparsity) across VisiumHD, MERSCOPE, Xenium |
| `qc_metrics.R` | Per-bin nCount/nFeature for all platforms and resolutions; FLEX vs scRNA-seq intersect |
| `qc_backgrounds.R` | Background vs target counts, FDR, and Moran's I for MERSCOPE and Xenium |
| `moransi.R` | Moran's I of background vs target features on SEraster hexagonal pixels (MERINGUE) |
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

| Script | Description |
|---|---|
| `fig1.R` | Figure 1: cross-platform dataset summary (bar charts, Venn, scRNA-seq correlation) |
| `fig2_qc.R` | Figure 2: platform QC panels (spatial scatter, count/gene boxplots, FLEX comparison) |
| `fig2_background.R` | Figure 2: background/signal panels (background counts, Moran's I, FDR, probe rank-curves) |
| `fig2_gene_comparison.R` | Figure 2: gene comparison panels (pseudobulk MDS, average-expression scatter) |
| `fig3.R` | Figure 3: segmentation quality (metric boxplots, UMAP, composition, MECR, purity) |
| `fig4.R` | Figure 4: cell type UMAPs, average silhouette width, cell type spatial maps, cell type proportions, GC B cell proportion, *Tbx21* spatial maps, *Tbx21*+ unit proportion, cell type composition of *Tbx21*+ units, and pseudobulk DE (volcano, Tbet gene effect sizes and TREAT, KO vs WT log2 FC concordance between platforms) |
| `fig5.R` | Figure 5: GC zonation maps (cell types with dark and light zones, *Bcl6*, *Aicda*, *Cd83*; whole tissue and ROI) and their legends; GC density and GC diameter, KO vs WT |

Extended figure scripts are in `04_manuscript/R/extended/` (`fig{N}ext_{topic}.R`, outputs in
`extended_figures/fig{N}ext_{topic}/`).

## Folder layout

```
Snakefile             Pipeline entry point: rule all and named targets
config/
  config.yaml         All paths and parameters
profiles/slurm/       Snakemake SLURM profile
renv.lock, renv/      Pinned R package versions (.Rprofile activates renv)
envs/                 Conda environments: Snakemake, STalign
utils/                Shared helpers for binning and segmentation
01_preprocessing/     Object creation, binning, STalign registration, ROI (R/, Python/, rules/)
02_spatial_analysis/  BANKSY, annotation, GC subclustering, pseudo-bulk DE (R/, rules/)
03_benchmarking/      Benchmarking metrics (R/, R/utils/, rules/)
04_manuscript/        Figure scripts (R/, R/extended/, R/utils/, rules/)
results/              Pipeline outputs, one folder per stage (created on first run)
figures/              Main figure panels, one PDF per panel (created on first run)
extended_figures/     Extended figure panels (created on first run)
logs/, benchmarks/    Rule logs and Snakemake benchmark tables (created on first run)
```
