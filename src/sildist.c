/* Donated by Francois Romain */

#include <stddef.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <Rmath.h>  /* fmax2() */
#include <R_ext/Boolean.h>

#include "cluster.h"

void sildist(double *d,		/* distance : in matrix or dist format; i.e.,
				   of length n^2 or n*(n-1)/2; see 'ismat' */
	     int    *n,		/* number of Subjects (attr(d,'Size')) */
	     int    *clustering,/* clustering vector, values from {1..k} */
	     int    *k,		/* number of clusters */
	     double *diC,	/* diC */
	     int    *counts,	/* counts[k] :=	 #{cluster k} */
	     double *si,	/* (a_i - b_i) / max(ai,bi) */
	     int    *neighbor,	/* neighbor */
	     int    *ismat)	/* boolean : is 'd' a
				   matrix (1) or a dist vector (0) */
{
    int i,j,l, ci;
    Rboolean computeSi ; /* do we compute si[i] */
    double ai, bi ;

#ifdef _OPENMP
    const int parallel = *n >= 1024 && omp_get_max_threads() > 1;
    if (parallel) {
        for (i = 0; i < *n; ++i)
            ++counts[clustering[i] - 1];

        /* Assign each output row to one worker. Visit the other subjects
           in ascending order, just as the triangular traversal does. */
        #pragma omp parallel for schedule(static)
        for (int row = 0; row < *n; ++row) {
            double *sums = diC + (size_t) row * *k;
            size_t index = *ismat || row == 0 ? (size_t) row : (size_t) (row - 1);
            for (int col = 0; col < row; ++col) {
                sums[clustering[col] - 1] += d[index];
                index += *ismat ? (size_t) *n : (size_t) (*n - col - 2);
            }
            index = *ismat ? (size_t) *n * row + row + 1 :
                (size_t) row * (2 * (size_t) *n - row - 1) / 2;
            for (int col = row + 1; col < *n; ++col)
                sums[clustering[col] - 1] += d[index++];
        }
    } else
#endif
    {
        for(i = 0, l = 0; i < *n; i++) {
            ci = clustering[i] - 1;
            counts[ci]++;

            if(*ismat)
                l = (*n)*i + i+1;

            for(j = i+1; j < *n; j++, l++) {
                int cj = clustering[j]-1;
                /* TODO:  d_ij += dist(x_i, x_j) -- computed "on the fly",
                 * ----           but not stored in a length n(n-1)/2 = O(n^2)
                 *        distance object */
                diC[(*k)*i + cj] += d[l];
                diC[(*k)*j + ci] += d[l];
            }
        }
    }

    for(i = 0; i < *n; i++) {
	int ki = (*k)*i;
	ci = clustering[i] - 1;
	computeSi = TRUE;

	for(j=0; j < *k; j++) {
	    if(j == ci) {
		if(counts[j] == 1) /* only one subject in the cluster */
		    computeSi = FALSE;
		else
		    diC[ki + j] /= (counts[j]-1);
	    }
	    else {
		diC[ki + j] /= counts[j];
	    }
	}

	ai = diC[ki+ci];

	/* bi = min_C diC : */

	if(ci == 0) { /* cluster #1 */
	    bi = diC[ki+1]; neighbor[i] = 2;
	}
	else {
	    bi = diC[ki];   neighbor[i] = 1;
	}

	for(j = 1; j < *k; j++)
	    if(j != ci) {
		if(bi > diC[ki + j]) {
		    bi = diC[ki + j];
		    neighbor[i] = j+1;
		}
	    }

	si[i] = (computeSi && (bi != ai)) ?
	    (bi - ai) / fmax2(ai, bi) : 0.;
    }
}
