import os,sys
import warnings
import numpy as np
import ctypes as ctp
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord

#   --------------------------------------------------------------------------------------------------------------------------
#   Calculate statistics of the data cube
#
#                                              AB  [last updated: 5 August 2026] 
#
#   --------------------------------------------------------------------------------------------------------------------------


def cube_to_3d (cubedata):

    #   Return a 3-D cube. Extra inner axes (3, 4, ...) are averaged away, ignoring NaNs, with a clear
    #   warning; a pixel whose values are all NaN stays NaN.

    if (np.ndim(cubedata) < 3):
        raise ValueError(f"noisemap needs at least a 3-D cube, got shape {np.shape(cubedata)}")

    if (np.ndim(cubedata) > 3):
        inaxes  = tuple(range(3, np.ndim(cubedata)))
        
        print("\n  ********************************************************************************")
        print(f"  CAUTION: averaging over axes {','.join(str(a) for a in inaxes)} (counting from 0) of the")
        print(f"  {np.ndim(cubedata)}-D cube of shape {np.shape(cubedata)} to convert it to a 3-D cube")
        print("  ********************************************************************************\n")
        
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)     #   "Mean of empty slice" for all-NaN pixels
            cubedata    = np.nanmean(cubedata, axis=inaxes)

    return (cubedata)
#   -----------------------------------------------------------------------------------------------------



def noisemap (cubedata, spewdir, pars=None):

    #   Generate noise map for the cube

    spew        = ctp.CDLL( os.path.abspath(f"{spewdir}/cubestatfns.so") ) 
    #int calcubenoise (float *datac, int datadim, int *dimlens, float *noise, int thrds)

    #   The noise is the (NaN-ignoring) MAD along axis 2 of a 3-D cube
    cubedata    = cube_to_3d(cubedata)

    tdata       = np.ascontiguousarray(cubedata, dtype='float32')    
    spatnoise   = np.ascontiguousarray(np.zeros((tdata.shape[0], tdata.shape[1]), dtype='float32'))
    datadims    = np.ascontiguousarray(tdata.shape, dtype='intc')

    print(f"\nCube dimensions {tdata.shape} type {tdata.dtype}")
    
    spew.calcubenoise.argtypes = [
        ctp.POINTER(ctp.c_float),
        ctp.c_int,
        ctp.POINTER(ctp.c_int),
        ctp.POINTER(ctp.c_float),
        ctp.c_int
    ]

    spew.calcubenoise.restype = ctp.c_int

    tdataptr    = tdata.ctypes.data_as(ctp.POINTER(ctp.c_float))
    noiseptr    = spatnoise.ctypes.data_as(ctp.POINTER(ctp.c_float))
    dimptr      = datadims.ctypes.data_as(ctp.POINTER(ctp.c_int))

    retval      = spew.calcubenoise(tdataptr, np.intc(tdata.ndim), dimptr, noiseptr, np.intc(pars['Threads']))

    if (retval != 0):
        raise RuntimeError(f"calcubenoise failed (return value {retval})")

    spatnoise   = np.reshape(spatnoise, (tdata.shape[0], tdata.shape[1]))

    return(spatnoise)
#   -----------------------------------------------------------------------------------------------------



def noisemap_gpu (cubedata, spewdir, pars=None):

    #   Generate noise map for the cube on a GPU 

    try:
        import cupy as cp
        ngpu    = cp.cuda.runtime.getDeviceCount()
        if (ngpu < 1):
            raise RuntimeError("no GPU found")
    except Exception as err:
        print(f"\n  WARNING: cannot use the GPU ({err}); computing the noise map on the CPU instead\n")
        return (noisemap(cubedata, spewdir, pars=pars))

    cubedata    = cube_to_3d(cubedata)
    nx, ny, nz  = np.shape(cubedata)
    spatnoise   = np.empty((nx, ny), dtype='float32')

    #   Slab size: the slab plus about three working copies (medians and |x - median|) on the GPU
    freemem, totmem = cp.cuda.Device().mem_info
    rowbytes    = ny * nz * 4 * 4
    slab        = int(max(1, min(nx, (0.8 * freemem) // rowbytes)))

    print(f"\nComputing noise in a 3 dimensional array ({nx} {ny} {nz}) on GPU {cp.cuda.Device().id}")
    print(f"   {freemem/1e9:.1f} of {totmem/1e9:.1f} GB free; {-(-nx // slab)} slab(s) of up to {slab} rows")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)         #   "All-NaN slice" for empty pixels
        for i0 in range(0, nx, slab):
            dslab   = cp.asarray(cubedata[i0:i0+slab], dtype=cp.float32)
            dslab[~cp.isfinite(dslab)]  = cp.nan                         #   Inf ignored, as in the C version
            med     = cp.nanmedian(dslab, axis=2, keepdims=True)
            mad     = cp.nanmedian(cp.abs(dslab - med), axis=2)
            spatnoise[i0:i0+slab]       = cp.asnumpy(1.482602218505602 * mad)
            del dslab, med, mad

    cp.get_default_memory_pool().free_all_blocks()

    print("\n   Returning noise map \n")

    return (spatnoise)
#   -----------------------------------------------------------------------------------------------------



def timeavg (cubedata, psfdata, mjdsecs, dtsec, tavgfac=1, tshift=0, pars=None):

    #   Average datacubes in time

    if (tavgfac <= 1):
        print("No averaging required...")
        return(cubedata, mjdsecs)

    print(f"Original time resolution = {dtsec: .2f} seconds ")

    avgmjdsecs  = []
    bindices    = []
    tstart      = tshift

    while (tstart < len(mjdsecs)):
        mjd0        = mjdsecs[tstart] - 0.5*dtsec
        tindices    = [tstart]
        ti          = 1

        while ( (tstart + ti < len(mjdsecs)) and ((mjdsecs[tstart + ti] - mjd0) <= dtsec*tavgfac)):
            tindices.append(tstart + ti)
            ti      = ti + 1

        if (len(tindices) == tavgfac):
            bindices.append(tindices)
            avgmjdsecs.append(np.nanmedian(mjdsecs[tindices]))
        tstart      = tstart + ti

    avgmjdsecs  = np.array(avgmjdsecs)
    print(f"After averaging length = {len(avgmjdsecs)} \
                \n  resolution = {np.nanmedian(avgmjdsecs[1:] - avgmjdsecs[:-1]): .2f} sec")   

    avgcube     = np.zeros((len(avgmjdsecs), cubedata.shape[1], cubedata.shape[2]), dtype='float32')
    avgpsf      = np.zeros((len(avgmjdsecs), cubedata.shape[1], cubedata.shape[2]), dtype='float32')

    for i in range(0, len(avgmjdsecs)):
        avgcube[i]  = np.nanmean(cubedata[bindices[i]], axis=0)
        avgpsf[i]   = np.nanmean(psfdata[bindices[i]], axis=0)        

    return(avgcube, avgpsf, avgmjdsecs)
#   -----------------------------------------------------------------------------------------------------

