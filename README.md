# cluster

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
