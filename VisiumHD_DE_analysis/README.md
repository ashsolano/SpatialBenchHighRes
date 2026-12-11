# Visium HD analysis of *Tbx21* conditional knockout mouse spleen

Analysis code for the Visium HD data in:

> Solano, Yip, Wang, Amann-Zalcenstein *et al.* *SpatialBenchHighRes*: Comparative
> cross-platform benchmarking of high-resolution spatial transcriptomics using matched mouse
> lymphoid tissue.

This folder covers the Visium HD analysis:
- bin-level QC
- cell type annotation with RCTD
- germinal centre (GC) dark zone (DZ) / light zone (LZ) assignment
- pseudo-bulk differential expression (KO vs WT, and DZ vs LZ)
- gene set tests and GO enrichment

[`FIGURES.md`](FIGURES.md) lists the manuscript panels made here and the target that makes each one.

## Data

Raw data: Visium HD in BioStudies [S-BSST2361](https://doi.org/10.6019/S-BSST2361);
snRNA-seq in ArrayExpress
[E-MTAB-17245](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-17245).

### Large inputs

Only needed to rerun from scratch. Download from [S-BSST2361](https://doi.org/10.6019/S-BSST2361)
into `data/`:  
- `normalized_obj_08016um/batch33_{167,168,709,713}.rds`: the Visium HD Seurat objects
- `scFlex_seu.rds`: the annotated Flex snRNA-seq reference for RCTD

### Small inputs (in `data/`)

| File | Content |
|---|---|
| `probe_set.csv` | SpaceRanger probe set (gene symbol ↔ Ensembl ID) |
| `ensembl_chromosome_annotation.tsv` | Ensembl gene → chromosome, from biomaRt (Apr 2025) |
| `GCB-DE-D15.TbetKO_GCB.v.WT_GCB.csv` | *Tbx21* KO vs WT GC B cell DE from [Ly *et al.* 2019][ly] |
| `Gabriel_etal_supp.xlsx` | Human DZ/LZ signature, Supp. Table 4a of [Victora *et al.* 2012][vic] |
| `DZLZ_signature.csv` | DZ and LZ marker genes for GC zone assignment |
| `go-dzinwt.xlsx`, `go-lzinwt.xlsx` | GO terms and gene labels selected for Fig 5H (sheet 2) |

[ly]: https://doi.org/10.1016/j.celrep.2019.10.087
[vic]: https://doi.org/10.1182/blood-2012-03-415380

## Running the pipeline

The pipeline uses [`targets`](https://books.ropensci.org/targets/).

### R environment

R 4.5.2 (FlexiBLAS) and Bioconductor 3.22, with package versions pinned by
[`renv`](https://rstudio.github.io/renv/):

```r
# in this folder, with R 4.5.2 active
renv::restore()
```

- `renv/cellar/` vendors three packages:
  - `spacexr` 1.1.0: the Bioconductor-style RCTD fork,
    [ggrajeda/spacexr](https://github.com/ggrajeda/spacexr)
  - `Banksy` 1.0.0 and `scater` 1.36.0: these predate Bioconductor 3.22; they built the frozen
    upstream objects
- `renv::snapshot()` can't see three packages the pipeline needs, because the code never calls
  them directly:
  - `qs` and `qs2`: the store contains objects written by both
  - `GO.db`: used inside `limma::goana()`

  Keep all three in `renv.lock`.

*Build troubleshooting:* on some HPC toolchains, a package's `configure` step aborts with
`Bad file descriptor` / `C compiler cannot create executables` (seen with `httpuv`). This is a
build-wrapper quirk, not a compiler fault. Install that one package outside the wrapper, then
resume:

```r
install.packages("httpuv", INSTALL_opts = "--no-clean-on-error")
renv::restore()
```

**System libraries** (not installed by `renv`). These are the HPC modules and versions we used:

- `R/flexiblas/4.5.2` with `flexiblas/3.4.2` (BLAS/LAPACK)
- `curl/8.6.0`
- `glpk/5.0` (igraph / leidenAlg → Banksy)
- `ImageMagick/7.1.1` (magick)
- `cairo/1.19.0`, `libpng/1.6.43`, `libjpeg-turbo/3.0.2`, `libtiff/4.6.0`, `freetype/2.14.1`
  (graphics)
- `pcre2/10.42`, `bzip2/1.0.8`, `zlib/1.3.1`, `hdf5/1.12.3`
- `gdal/3.9.0`, `proj/9.4.0`, `netcdf/4.9.2`, plus GEOS and udunits2 from the OS:
  - needed by SpotSweeper's dependencies `sf`, `terra` and `units`
  - for the SpotSweeper jobs, `_targets.R` puts these libraries on `LD_LIBRARY_PATH`
    (`hpc_script_lines_geo`)

### Run

Start R in this folder and run `targets::tar_make()`. With the precomputed store
*(link to be added)* unpacked as `_targets/`, this only writes the plots and tables in
`output/`, and `targets::tar_read(<target>)` returns any result. A run from scratch needs the
large inputs and sends the heavy steps to SLURM (set up in `_targets.R`).

## Analysis

Targets are in `targets/hd_ko_wt_8um.R` unless noted; helper functions are in `R/`.

1. **Preprocessing** of the 8 µm bins: normalisation, highly variable genes,
   [Banksy](https://doi.org/10.1038/s41588-024-01664-3) PCA and UMAP
2. **Cell type annotation** with [RCTD](https://doi.org/10.1038/s41587-021-00830-w) and the Flex
   snRNA-seq reference
3. **Bin QC**, removing tissue debris, bins with high mitochondrial %, RCTD rejects and
   [SpotSweeper](https://doi.org/10.1038/s41592-025-02713-3) local outliers
4. **GC dark and light zones:** GC B cell bins are subclustered per genotype, and each subcluster
   is annotated DZ, LZ or unassigned manually by inspecting the 14 DZ/LZ markers that are
   not in the Victora *et al.* signature (`GC_markers_heatmap_hd_8um_{ko,wt}_novic`). The
   mapping is in `gc_subcluster_zones_manual_hd_ko_wt_8um`
5. **Pseudo-bulk DE** (limma-voom): KO vs WT per cell type, and DZ vs LZ per genotype
6. **Gene set tests** (ROAST): the T-bet signature of [Ly *et al.* 2019][ly], sex-linked genes
   as a positive control (KO mice are male, WT female), and the DZ/LZ signature of
   [Victora *et al.* 2012][vic]
7. **GO enrichment** (`targets/GO.R`) of the genes up in DZ and in LZ, in WT
8. **Plots and tables** (`targets/hd_ko_wt_plots.R`), written to `output/`

Not in the manuscript: an SCDC deconvolution of the pseudo-bulk counts, as a sanity check.

## Folder layout

```
_targets.R          Pipeline entry point: crew/SLURM controllers, options, loads R/ and targets/
targets/            Target lists (each file returns a list() of tar_target() calls)
  hd_ko_wt_8um.R    Preprocessing, RCTD, QC, GC zones, pseudo-bulk DE, ROAST, XLSX exports
  hd_ko_wt_plots.R  Plots
  GO.R              GO enrichment
R/                  Helper functions (sourced by tar_source())
  pre-processing.R
  clustering.R
  DE.R
  visualization.R
  convertions.R
data/               Small inputs; the large inputs go here too
renv.lock, renv/    Pinned package versions
output/             Plots and tables (created on first run)
logs/               Worker logs (created on first run)
```
