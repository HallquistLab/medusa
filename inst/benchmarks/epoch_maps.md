# Voxelwise epoch regression peak memory

This comparison uses a synthetic 50 × 50 × 40 volume (100,000 fitted voxels), two 100-volume runs, 12 target trials per run, one numeric predictor and two lags (0 and 2 s). Both fits load the same serialized deconvolution. Both use GLS, a fixed demixing ridge of 0.05 and graph-EB variance and scale moderation. The dense reference has panel, epoch and cross-unit covariance outputs disabled. The map path uses blocks of 1,024 columns and writes six double-precision NIfTIs.

Each measurement starts a fresh R process on arm64 macOS 27.2.1 with R 4.5.2 and Accelerate BLAS. Python reads the child process high-water resident set size from the OS after exit. The measured interval includes package and input loading, graph construction during epoch regression, fitting and output serialization. Input simulation, HRF fitting and deconvolution run in a separate preparation process.

| Operation | Peak RSS (MiB) |
|---|---:|
| Load the deconvolution only | 823.9 |
| Dense epoch regression | 2,163.4 |
| Coefficient-only NIfTI maps | 1,835.0 |

The map path saved 328.4 MiB (15.2% of total peak RSS) on this workload. The comparison reads back every beta, SE and coverage value. All 100,000 voxels have 24 usable trials at each lag.

| Lag (s) | Maximum absolute beta difference | Maximum absolute SE difference |
|---:|---:|---:|
| 0 | 3.50e-14 | 7.33e-15 |
| 2 | 2.38e-14 | 4.33e-15 |

Peak RAM depends on the input, run length, trial count, graph neighborhoods and operator strata. Adaptive demixing can use an entire stratum to select the ridge or screen non-target events. The block size controls regression reads and the graph residual workspace. Each graph residual block also includes the neighbors of its voxels. The full sparse graph and voxel-level summaries remain in memory. Allow about 24 bytes of temporary disk per voxel × trial × lag for raw, demixed and SE readouts, plus 8 bytes per voxel × trial for graph residuals at the active lag.

## Reproduction

Run these commands from the package checkout. The map output directory is created under the new benchmark directory.

```sh
bench_dir=$(mktemp -d)
python3 inst/benchmarks/epoch_maps_rss.py prepare "$bench_dir"
python3 inst/benchmarks/epoch_maps_rss.py load "$bench_dir"
python3 inst/benchmarks/epoch_maps_rss.py dense "$bench_dir"
python3 inst/benchmarks/epoch_maps_rss.py maps "$bench_dir"
Rscript --vanilla inst/benchmarks/epoch_maps.R compare "$bench_dir"
```

The regression tests also exercise adaptive demixing, duration events, three weighting choices, missing and outside-mask voxels, within-trial demixing, interrupted map writes and graph neighbors that cross block boundaries.
