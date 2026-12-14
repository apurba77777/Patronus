#include <stdio.h>
#include <stdlib.h>
#include <spewhead.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#include <gsl/gsl_sort_float.h>
#include <gsl/gsl_statistics_float.h>

/* ----------------------------------------------------------------------------------------------------

    Functions to calculate staistics of a (multi dimensional) data cube

                                                            Last updated: AB (8 December 2026)

-------------------------------------------------------------------------------------------------------*/


int calcubenoise (float *datac, int datadim, int *dimlens, float *noise, int thrds) {

//  Function to calcluate noise in a 3 dimensional data cube

//      datac   = datacube, C order (dimlens[0], dimlens[1], dimlens[2]); the last axis is contiguous
//      datadim = number of dimensions (must be 3: average any further axes before calling)
//      dimlens = Array of dimension lengths
//                  The first two are spatial dimentions
//      noise   = Array to store the computed noise (dimlens[0] x dimlens[1])
//      thrds   = number of OpenMP threads
//
//  The noise of each pixel is the MAD of its spectrum along the last axis, scaled by 1.4826 (GSL's
//  gsl_stats_float_mad). NaN and infinite values are ignored; a pixel with no finite values gets NaN.

    int i;

    if (datadim != 3) {
        fprintf(stderr, "\n calcubenoise: expected a 3 dimensional cube, got %d dimensions.\n", datadim);
        fprintf(stderr, " Average the extra (inner) axes before calling.\n\n");
        return -1;
    }

    //  size_t: a large cube has more than 2^31 elements, which would overflow an int index
    const size_t nx = (size_t) dimlens[0];
    const size_t ny = (size_t) dimlens[1];
    const size_t nz = (size_t) dimlens[2];

    // printf("\nComputing noise in a %d dimensional array (",datadim);
    // for(i = 0; i < datadim; i++)
    //     printf(" %d ",dimlens[i]);
    // printf(")\n");

    int failed = 0;

    #pragma omp parallel num_threads(thrds)
    {
        //  One work buffer per thread, not one malloc per pixel
        float  *vals = (float *)  malloc(nz * sizeof(float));      //  finite values of one spectrum

        if (vals == NULL) {
            #pragma omp atomic write
            failed = 1;
        }

        #pragma omp for collapse(2) schedule(dynamic, 64)
        for(size_t ix = 0; ix < nx; ix++) {
            for(size_t iy = 0; iy < ny; iy++) {

                if (failed) {
                    noise[ix*ny + iy] = NAN;
                    continue;
                }

                const float *spec   = datac + (ix*ny + iy) * nz;
                size_t       nvalid = 0;

                for(size_t k = 0; k < nz; k++)
                    if (isfinite(spec[k]))
                        vals[nvalid++] = spec[k];

                if (nvalid == 0) {
                    noise[ix*ny + iy] = NAN;
                    continue;
                }

                //  MAD = 1.4826 x median(|x - median(x)|), as gsl_stats_float_mad, but computed in place on
                //  the float copy with GSL's quickselect median (no extra copies into a double buffer)
                const float med = (float) gsl_stats_float_median(vals, 1, nvalid);

                for(size_t k = 0; k < nvalid; k++)
                    vals[k] = fabsf(vals[k] - med);

                noise[ix*ny + iy] = (float) (1.482602218505602 * gsl_stats_float_median(vals, 1, nvalid));
            }
        }

        free(vals);
    }

    if (failed) {
        fprintf(stderr, "\n calcubenoise: could not allocate work buffer.\n\n");
        return -2;
    }

    // printf("\n   Returning noise map \n");

    return 0;
}
//  -------------------------------------------------------------------------------------------------------
