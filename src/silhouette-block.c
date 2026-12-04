#include <math.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* Offset of the first value after the diagonal in a packed column. */
static R_xlen_t column_start(int col, int n, int matrix)
{
    if (matrix)
        return (R_xlen_t) col * n + col + 1;
    return (R_xlen_t) col * (2 * (R_xlen_t) n - col - 1) / 2;
}

static void silhouette_block(const double *distance, const int *groups,
                             const int *counts, double *sums, double *width,
                             int *neighbor, int n, int k, int is_matrix,
                             int first, int last)
{
    memset(sums, 0, (size_t) (last - first) * k * sizeof(double));

    /* Read lower-triangle segments in column order. Each row receives its
       contributions in ascending subject order, as in sildist(). */
    for (int col = 0; col < last - 1; ++col) {
        int row = first > col + 1 ? first : col + 1;
        const double *values = distance + column_start(col, n, is_matrix)
            + (row - col - 1);
        double *out = sums + (R_xlen_t) (row - first) * k + (groups[col] - 1);
        for (; row < last; ++row) {
            *out += *values++;
            if (row + 1 < last)
                out += k;
        }
    }

    for (int row = first; row < last; ++row) {
        double *total = sums + (R_xlen_t) (row - first) * k;
        const double *values = distance + column_start(row, n, is_matrix);
        for (int col = row + 1; col < n; ++col)
            total[groups[col] - 1] += *values++;

        const int own = groups[row] - 1;
        for (int group = 0; group < k; ++group) {
            if (group != own)
                total[group] /= counts[group];
            else if (counts[group] > 1)
                total[group] /= counts[group] - 1;
        }
        int nearest = own == 0 ? 1 : 0;
        for (int group = 1; group < k; ++group)
            if (group != own && total[nearest] > total[group])
                nearest = group;

        double a = total[own], b = total[nearest];
        width[row] = counts[own] > 1 && b != a ? (b - a) / fmax2(a, b) : 0.;
        neighbor[row] = nearest + 1;
    }
}

SEXP cl_silhouette_block(SEXP d, SEXP x, SEXP clusters, SEXP matrix)
{
    const int n = length(x), k = asInteger(clusters), is_matrix = asLogical(matrix);
    if (TYPEOF(x) != INTSXP || k < 2 || k >= n || is_matrix == NA_LOGICAL)
        error("invalid silhouette input");
    const R_xlen_t needed = is_matrix ? (R_xlen_t) n * n :
        (R_xlen_t) n * (n - 1) / 2;
    const R_xlen_t input_length = XLENGTH(d);
    if (input_length < needed)
        error("distance data are incomplete");
    if (TYPEOF(d) != REALSXP)
        d = PROTECT(coerceVector(d, REALSXP));
    else
        PROTECT(d);

    /* .C used to validate every distance, including the unused triangle of
       a matrix. Validate here before dispatching to the workers. */
    const double *distance = REAL(d);
    for (R_xlen_t i = 0; i < input_length; ++i) {
        if ((i & 1048575) == 0)
            R_CheckUserInterrupt();
        if (!isfinite(distance[i]))
            error("NA/NaN/Inf in foreign function call (arg 1)");
    }
    int *counts = (int *) R_alloc(k, sizeof(int));
    memset(counts, 0, (size_t) k * sizeof(int));
    const int *groups = INTEGER(x);
    for (int row = 0; row < n; ++row) {
        if (groups[row] < 1 || groups[row] > k)
            error("cluster code outside 1..k");
        ++counts[groups[row] - 1];
    }

    SEXP si = PROTECT(allocVector(REALSXP, n));
    SEXP neighbor = PROTECT(allocVector(INTSXP, n));
    double *widths = REAL(si);
    int *neighbors = INTEGER(neighbor);

    /* Use a small per-worker row tile rather than n * k temporary values. */
    int tile = 16384 / k; /* about 128 KiB of scratch doubles */
    if (tile < 1) tile = 1;
    if (tile > 64) tile = 64;
    const int blocks = (n - 1) / tile + 1;
    int workers = 1;
#ifdef _OPENMP
    if (n >= 1024) {
        workers = omp_get_max_threads();
        if (workers > omp_get_num_procs())
            workers = omp_get_num_procs();
        if (workers > blocks)
            workers = blocks;
    }
#endif
    const size_t scratch = (size_t) tile * k;
    double *storage = (double *) R_alloc(scratch * workers, sizeof(double));
    /* Bound the work between main-thread interrupt checks. */
    for (int start = 0; start < blocks;) {
        R_CheckUserInterrupt();
        const int batch = workers * 4;
        const int stop = blocks - start < batch ? blocks : start + batch;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
#endif
        for (int block = start; block < stop; ++block) {
            int worker = 0;
#ifdef _OPENMP
            worker = omp_get_thread_num();
#endif
            const int first = block * tile;
            const int last = n - first < tile ? n : first + tile;
            silhouette_block(distance, groups, counts, storage + worker * scratch,
                             widths, neighbors, n, k, is_matrix, first, last);
        }
        start = stop;
    }
    SEXP result = PROTECT(allocVector(VECSXP, 2));
    SEXP names = PROTECT(allocVector(STRSXP, 2));
    SET_VECTOR_ELT(result, 0, si);
    SET_VECTOR_ELT(result, 1, neighbor);
    SET_STRING_ELT(names, 0, mkChar("si"));
    SET_STRING_ELT(names, 1, mkChar("neighbor"));
    setAttrib(result, R_NamesSymbol, names);
    UNPROTECT(5);
    return result;
}
