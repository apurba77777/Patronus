import os,sys
import shutil
import warnings
import numpy as np
import ctypes as ctp
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from dynspecripts.plotfns import plot_noisemap, plot_noisehist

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

    # print(f"\nCube dimensions {tdata.shape} type {tdata.dtype}")
    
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

    #   Slab size
    freemem, totmem = cp.cuda.Device().mem_info
    rowbytes    = ny * nz * 4 * 4
    slab        = int(max(1, min(nx, (0.5 * freemem) // rowbytes)))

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

    # print("\n   Returning noise map \n")

    return (spatnoise)
#   -----------------------------------------------------------------------------------------------------



def timeavg (cubedata, psfdata, mjdsecs, dtsec, tavgfac=1, tshift=0, pars=None, alloc=None):

    #   Average datacubes in time
    #   alloc       = function (shape, kind) giving the arrays for the averaged cube ('cube') and PSF ('psf')

    if (tavgfac <= 1):
        print("No averaging required...")
        return(cubedata, psfdata, mjdsecs)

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

    #   No complete bin, e.g. too few time steps, or CDELT4 not matching the MJDSEC spacing
    if (len(avgmjdsecs) == 0):
        print(f"\n  WARNING: no complete bins of {tavgfac} time steps (from step {tshift}) -- skipping this averaging")
        print(f"           {len(mjdsecs)} time steps; CDELT4 = {dtsec} s; median MJDSEC spacing = "
              f"{np.nanmedian(np.diff(mjdsecs)) if len(mjdsecs) > 1 else float('nan'):.2f} s\n")
        return(None, None, avgmjdsecs)

    print(f"After averaging length = {len(avgmjdsecs)}")
    if (len(avgmjdsecs) > 1):
        print(f"  resolution = {np.nanmedian(avgmjdsecs[1:] - avgmjdsecs[:-1]): .2f} sec")

    if (alloc is None):
        avgcube = np.zeros((len(avgmjdsecs), cubedata.shape[1], cubedata.shape[2]), dtype='float32')
        avgpsf  = np.zeros((len(avgmjdsecs), psfdata.shape[1], psfdata.shape[2]), dtype='float32')
    else:
        avgcube = alloc((len(avgmjdsecs), cubedata.shape[1], cubedata.shape[2]), 'cube')
        avgpsf  = alloc((len(avgmjdsecs), psfdata.shape[1], psfdata.shape[2]), 'psf')

    for i in range(0, len(avgmjdsecs)):
        avgcube[i]  = np.nanmean(cubedata[bindices[i]], axis=0)
        avgpsf[i]   = np.nanmean(psfdata[bindices[i]], axis=0)        

    return(avgcube, avgpsf, avgmjdsecs)
#   -----------------------------------------------------------------------------------------------------



def mapnoise (cubedata, hdr, spewdir, pars, outstem, plotstem, tag="", ongpu=False):

    #   Make the spatial noise map of a 3-D cube (time, FITS axis 2, FITS axis 1)
    
    #   hdr         = FITS header of the cube, used to orient the plot
    #   outstem     = path and stem for the .npy file (e.g. tcubes/<cube>)
    #   plotstem    = path and stem for the plots (e.g. plots/<cube>)
    #   tag         = added to the file names, e.g. "_tavg2_shift1"
    #   Returns the noise map in Jy, with FITS axis 1 along its rows (as cleancube/searchcube expect)

    noisefn     = noisemap_gpu if (ongpu) else noisemap
    print(f"\n   --- Noise map{tag} computed on the {'GPU' if (ongpu) else 'CPU'} \n")

    spatpix     = (cubedata.shape[1], cubedata.shape[2])
    spatnoise   = np.zeros((cubedata.shape[2], cubedata.shape[1]), dtype='float32')
    subpix      = 1 + (np.array(spatpix) // pars['SubIms'])
    print(f"   Cube spatial size {spatpix}")
    print(f"       --- Dividing in {pars['SubIms']} sub-images of {subpix}")

    for sx in range (0, pars['SubIms']):
        xstart = sx * subpix[0]
        xstop  = min(xstart + subpix[0], spatpix[0])
        for sy in range (0, pars['SubIms']):
            ystart = sy * subpix[1]
            ystop  = min(ystart + subpix[1], spatpix[1])
            if (xstart >= xstop or ystart >= ystop):
                continue
            tilecube    = np.transpose(cubedata[:, xstart:xstop, ystart:ystop], axes=(2,1,0))
            nsmap       = noisefn (tilecube, spewdir, pars=pars)
            spatnoise[ystart:ystop, xstart:xstop]   = nsmap
            del nsmap, tilecube

    np.save(outstem+tag+'_noisemap.npy', spatnoise)
    plot_noisemap(spatnoise, hdr, plotstem+tag+'_noisemap.png')
    plot_noisehist(spatnoise, plotstem+tag+'_noisehist.png')

    return(spatnoise)
#   -----------------------------------------------------------------------------------------------------


def available_ram ():

    #   Memory available to this process in bytes (Linux MemAvailable, or psutil); None if unknown

    try:
        import psutil
        return (int(psutil.virtual_memory().available))
    except Exception:
        pass
    try:
        with open('/proc/meminfo') as fmem:
            for line in fmem:
                if (line.startswith('MemAvailable:')):
                    return (int(line.split()[1]) * 1024)
    except Exception:
        pass

    return (None)
#   -----------------------------------------------------------------------------------------------------


def need_scratch (cubeshape, psfshape, avgfacs, pars, workdir="."):

    #   Decide whether the working cubes of cleansweep go into scratch files on disk (in workdir)
    #   instead of memory: when ForceScratch is set, or when the estimated peak memory use is more than
    #   the memory available. Stops with an error if the disk does not have room for the scratch files.
    #   cubeshape, psfshape = (time, rows, columns) of the channel-averaged cube and PSF cube

    gb          = 1024**3
    cubebytes   = float(np.prod(cubeshape)) * 4
    psfbytes    = float(np.prod(psfshape)) * 4
    avgfrac     = (1.0 / min(avgfacs)) if (avgfacs) else 0.0        #   largest averaged cube, relative
    tilebytes   = cubebytes / pars['SubIms']**2                     #   copy of one noise-map tile
    readbytes   = 1.5 * gb                                          #   reading in chunks, and other work

    #   In memory: the cube, its PSF, one averaged cube and PSF at a time, a noise tile, and some work
    ramneed     = 1.15 * ((cubebytes + psfbytes) * (1.0 + avgfrac) + tilebytes + readbytes)
    #   With scratch files: only the noise tile and the working memory
    scrneed     = 1.15 * (tilebytes + readbytes)
    diskneed    = 1.05 * (cubebytes + psfbytes) * (1.0 + avgfrac)
    avail       = available_ram()
    force       = bool(pars.get('ForceScratch', False))

    print(f"\n   Cube {cubeshape} ({cubebytes/gb:.2f} GB) and PSF {psfshape} ({psfbytes/gb:.2f} GB)")
    print(f"   Estimated memory needed: {ramneed/gb:.2f} GB;  available: "
          f"{'unknown' if avail is None else f'{avail/gb:.2f} GB'}")

    if (force):
        use     = True
        print("   ForceScratch is set: working cubes go into scratch files")
    elif (avail is None):
        use     = False
        print("   WARNING: could not find out the available memory; keeping the cubes in memory")
    else:
        use     = ramneed > avail
        if (use):
            print("   Not enough memory: working cubes go into scratch files")

    if (use):
        diskfree    = shutil.disk_usage(workdir).free
        print(f"   Scratch files in {os.path.abspath(workdir)}: {diskneed/gb:.2f} GB needed, {diskfree/gb:.2f} GB free")
        if (diskneed > diskfree):
            raise RuntimeError(f"Not enough disk space for the scratch files in {os.path.abspath(workdir)}: "
                               f"{diskneed/gb:.2f} GB needed, {diskfree/gb:.2f} GB free")
        if (avail is not None and scrneed > avail):
            print(f"   WARNING: even with scratch files about {scrneed/gb:.2f} GB of memory is needed: one noise-map "
                  f"tile ({tilebytes/gb:.2f} GB; a larger SubIms makes it smaller) plus about {readbytes/gb:.1f} GB "
                  f"for reading the cube in chunks and other work")

    return (use)
#   -----------------------------------------------------------------------------------------------------


def alloc_cube (shape, scratchfile=None, registry=None):

    #   A float32 array of this shape: in memory, or (scratchfile given) backed by a scratch file on disk.
    #   The file name is added to registry (a list), so that it can be removed later with free_scratch.

    if (scratchfile is None):
        return (np.empty(shape, dtype='float32'))

    if (registry is not None):
        registry.append(scratchfile)
    return (np.memmap(scratchfile, dtype='float32', mode='w+', shape=tuple(int(n) for n in shape)))
#   -----------------------------------------------------------------------------------------------------


def free_scratch (registry):

    #   Remove the scratch files listed in registry (drop all references to their arrays first)

    import gc
    gc.collect()
    for fname in list(registry):
        try:
            os.remove(fname)
        except FileNotFoundError:
            pass
        registry.remove(fname)

    return (0)
#   -----------------------------------------------------------------------------------------------------


def read_cube (data, out, chunkbytes=512*1024**2):

    #   Fill out (time, rows, columns) from a 4-D FITS cube (time, channel, rows, columns), averaging the
    #   channels, a few time planes at a time so that only a small part of the file is in memory at once

    nt, nf      = data.shape[0], data.shape[1]
    step        = int(max(1, chunkbytes // (np.prod(data.shape[1:]) * 4)))

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)         #   "Mean of empty slice" for blank pixels
        for t0 in range(0, nt, step):
            block       = data[t0:t0+step]
            if (nf > 1):
                out[t0:t0+step] = np.nanmean(block, axis=1)
            else:
                out[t0:t0+step] = block[:, 0]
            del block

    if (isinstance(out, np.memmap)):
        out.flush()

    return (out)
#   -----------------------------------------------------------------------------------------------------
