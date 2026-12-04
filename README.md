# cluster

[한국어](README.ko.md)

## Performance work in this fork

Based on the CRAN Git mirror of cluster 2.1.8.3. Set `OMP_NUM_THREADS=8` before starting R to try the OpenMP build. The implementation matched the packed-distance and matrix results on the tested cases. It offered no consistent performance improvement on these workloads.

**Benchmark.** 5,000 observations, eight clusters and precomputed distances. Warm elapsed time was measured three times on a
Ryzen 5 5600 host. Median time went from 0.1713 s to 0.1702 s
with 8 worker(s) in the measured configuration.

```sh
git clone --branch silhouette-openmp-experiment https://github.com/ACORN0415/cluster.git
cd cluster
R CMD INSTALL .
```

<!-- fork-validation: start -->
## Original vs. modified validation

Same inputs in separate R processes on a Ryzen 5 5600 with R 4.1.2. Synthetic inputs use seed 20261203. Timings are medians of three elapsed calls after one warm-up, in milliseconds. CPU worker counts are shown in the column headings. Extremely short timings are sensitive to call overhead.

Times cover silhouette calculations on an already constructed packed distance object. The 150-row case uses the serial fallback. The parallel implementation remains experimental.

| Input | Original 1 | Modified 1 | Modified 8 | Result |
| --- | ---: | ---: | ---: | --- |
| iris, 150 rows with observed species groups | 0.145 | 0.142 | 0.159 | Identical |
| 1200 rows x 8, four groups, packed dist | 4.042 | 3.887 | 3.878 | Identical |
| 4200 rows x 8, four groups, packed dist | 121.38 | 115.87 | 147.98 | Identical |

Results matched in all 3 cases. Equality checks cover return values, attributes and warning messages. Numeric comparisons allow a relative tolerance of 1e-12 when values are not identical.
<!-- fork-validation: end -->

## Expanded optimization

The expanded path reads packed or matrix distances directly and gives workers bounded row-tile scratch space. For 4,200 observations with distances precomputed, the first modification took 125.6 ms and the expanded path took 12.3 ms.

[Project benchmarks](https://github.com/ACORN0415/r-package-performance#expanded-validation)
