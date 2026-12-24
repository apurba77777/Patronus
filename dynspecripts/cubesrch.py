import os,sys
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


def noise_to_plane (nsmap, planeshape):

    #   Transpose the noise map

    spatnoise   = np.ascontiguousarray(np.transpose(nsmap), dtype='float32')
    if (spatnoise.shape != tuple(planeshape)):
        raise ValueError(f"Noise map shape {nsmap.shape} (transposed {spatnoise.shape}) \
                         does not match the cube planes {tuple(planeshape)}")

    return (spatnoise)
#   -----------------------------------------------------------------------------------------------------


def cleancube (cubedata, cubepsf, spewdir, nsmap, pars=None):

    #   Clean the data cube in place

    spew        = ctp.CDLL( os.path.abspath(f"{spewdir}/cubesrchfns.so") ) 
    #int cubecln (float *datac, float *datap, int datadim, int *dimlens, int *psflens, float *noise, 
    #                                    int thrds, float sigthresh, float restbeam, int spikemax)

    tdata       = np.ascontiguousarray(cubedata, dtype='float32') 
    pdata       = np.ascontiguousarray(cubepsf, dtype='float32')    
    spatnoise   = noise_to_plane(nsmap, tdata.shape[1:])
    datadims    = np.ascontiguousarray(tdata.shape, dtype='intc')
    psfdims     = np.ascontiguousarray(pdata.shape, dtype='intc')

    if (pdata.ndim != 3 or pdata.shape[0] != tdata.shape[0]):
        raise ValueError(f"PSF cube {pdata.shape} must be 3-D with as many time planes as the data cube {tdata.shape}")

    print(f"\nCube dimensions {tdata.shape} type {tdata.dtype}, PSF {pdata.shape}")
    
    spew.cubecln.argtypes = [
        ctp.POINTER(ctp.c_float),
        ctp.POINTER(ctp.c_float),
        ctp.c_int,
        ctp.POINTER(ctp.c_int),
        ctp.POINTER(ctp.c_int),
        ctp.POINTER(ctp.c_float),
        ctp.c_int,
        ctp.c_float,
        ctp.c_float,
        ctp.c_int
    ]

    spew.cubecln.restype = ctp.c_int

    tdataptr    = tdata.ctypes.data_as(ctp.POINTER(ctp.c_float))
    pdataptr    = pdata.ctypes.data_as(ctp.POINTER(ctp.c_float))
    noiseptr    = spatnoise.ctypes.data_as(ctp.POINTER(ctp.c_float))
    dimptr      = datadims.ctypes.data_as(ctp.POINTER(ctp.c_int))
    psfdimptr   = psfdims.ctypes.data_as(ctp.POINTER(ctp.c_int))

    retval      = spew.cubecln(tdataptr, pdataptr, np.intc(tdata.ndim), dimptr, psfdimptr, noiseptr, np.intc(pars['Threads']), \
                            np.single(pars['SigThresh']), np.single(pars['RestBeam']), np.intc(pars['MaxSrc']))

    return(0)
#   -----------------------------------------------------------------------------------------------------


GPU_CHUNK_ELEMS = 2**25            #   Most image pixels copied at a time on the GPU (2**25 float32 = 134 MB)


def rowpeaks (xp, work, active, maxelem=None):

    #   Peak (index and value) of each active plane of work (flattened planes), finding the peaks a few
    #   planes at a time, so that the temporary copy stays below maxelem pixels

    maxelem     = GPU_CHUNK_ELEMS if (maxelem is None) else maxelem
    step        = max(1, maxelem // work.shape[1])
    if (active.size <= step):
        kmax    = xp.argmax(work[active], axis=1)
    else:
        kmax    = xp.concatenate([xp.argmax(work[active[c0:c0+step]], axis=1) for c0 in range(0, active.size, step)])

    return (kmax, work[active, kmax])
#   -----------------------------------------------------------------------------------------------------


def add_patches (xp, scatter_add, work, ny, nx, planes, r0, c0, vals, maxelem=2**23):

    #   Add 2-D patches to planes of work (flattened planes, shape [nplanes, ny*nx]) in place,
    #   cutting each patch at the image edges. Used by cleancube_gpu.
    #   planes      = plane index of each patch;  r0, c0 = image row/column of each patch's first pixel
    #   vals        = patches, shape [npatch, h, w];  done in chunks of at most maxelem patch pixels

    npatch, h, w    = vals.shape
    chunk       = max(1, maxelem // (h * w))
    roff        = xp.arange(h)
    coff        = xp.arange(w)

    for k0 in range(0, npatch, chunk):
        k1      = min(npatch, k0 + chunk)
        rows    = r0[k0:k1, None] + roff[None, :]
        cols    = c0[k0:k1, None] + coff[None, :]
        ok      = ((rows >= 0) & (rows < ny))[:, :, None] & ((cols >= 0) & (cols < nx))[:, None, :]
        idx     = xp.clip(rows, 0, ny-1)[:, :, None] * nx + xp.clip(cols, 0, nx-1)[:, None, :]
        pln     = xp.broadcast_to(planes[k0:k1, None, None], idx.shape)
        scatter_add(work, (pln[ok], idx[ok]), vals[k0:k1][ok])

    return (0)
#   -----------------------------------------------------------------------------------------------------


def cleancube_gpu (cubedata, cubepsf, spewdir, nsmap, pars=None, xp=None):

    #   GPU (CuPy) version of cleancube: cleans the cube in place, like the C version (cubecln).
    #   It follows cubecln step by step, but works on all time planes of a slab at once: every pass
    #   finds the peak of each plane still being cleaned; while it is above 0.8 x SigThresh x noise,
    #   it subtracts that plane's PSF, shifted to the peak and scaled to it, where the PSF overlaps the
    #   image. A plane stops after MaxSrc subtractions. The subtracted peaks are then restored as
    #   Gaussians of FWHM RestBeam over the same PSF footprint.
    #   Falls back to cleancube (C, OpenMP) if CuPy or a GPU is not available.
    #   xp          = array module to use instead of CuPy (for testing; e.g. numpy)

    if (xp is None):
        try:
            import cupy as xp
            if (xp.cuda.runtime.getDeviceCount() < 1):
                raise RuntimeError("no GPU found")
        except Exception as err:
            print(f"\n  WARNING: cannot use the GPU ({err}); cleaning on the CPU instead\n")
            return (cleancube(cubedata, cubepsf, spewdir, nsmap, pars=pars))
    ongpu       = (xp.__name__ == 'cupy')
    if (ongpu):
        import cupyx
        scatter_add = cupyx.scatter_add
    else:
        scatter_add = xp.add.at

    tdata       = np.ascontiguousarray(cubedata, dtype='float32') 
    pdata       = np.ascontiguousarray(cubepsf, dtype='float32')    
    spatnoise   = noise_to_plane(nsmap, tdata.shape[1:])

    if (pdata.ndim != 3 or pdata.shape[0] != tdata.shape[0]):
        raise ValueError(f"PSF cube {pdata.shape} must be 3-D with as many time planes as the data cube {tdata.shape}")

    nt, ny, nx  = tdata.shape
    _, py, px   = pdata.shape
    npix        = ny * nx
    thresh      = 0.8 * float(pars['SigThresh'])
    restbeam    = float(pars['RestBeam'])
    spikemax    = int(pars['MaxSrc'])

    #   Slab size
    if (ongpu):
        freemem, totmem = xp.cuda.Device().mem_info
        planebytes  = (npix + py * px) * 4
        reserve     = GPU_CHUNK_ELEMS * 4 + (2**23) * 48
        slab        = int(max(1, min(nt, (0.6 * freemem - reserve) // planebytes)))
        print(f"\nCleaning a 3 dimensional array ({nt} {ny} {nx}) with a PSF cube of ({nt} {py} {px}) on GPU {xp.cuda.Device().id}")
        print(f"   {freemem/1e9:.1f} of {totmem/1e9:.1f} GB free; {-(-nt // slab)} slab(s) of up to {slab} planes")
    else:
        slab        = nt
        print(f"\nCleaning a 3 dimensional array ({nt} {ny} {nx}) with a PSF cube of ({nt} {py} {px}) with {xp.__name__}")

    gnoise      = xp.asarray(spatnoise.ravel())
    #   Restoring Gaussian over the PSF footprint depends only on the offset from the PSF peak
    gfac        = -4.0 * np.log(2.0) / (restbeam * restbeam)

    for t0 in range(0, nt, slab):
        work    = xp.array(tdata[t0:t0+slab], dtype=xp.float32).reshape(-1, npix)
        psf     = xp.array(pdata[t0:t0+slab], dtype=xp.float32)
        nslab   = work.shape[0]

        #   PSF peak of each plane, in the PSF's own pixel grid
        qmax    = xp.argmax(psf.reshape(nslab, -1), axis=1)
        psfmax  = psf.reshape(nslab, -1)[xp.arange(nslab), qmax]
        lpk     = qmax // px
        mpk     = qmax % px

        active  = xp.arange(nslab)
        ncln    = xp.zeros(nslab, dtype=xp.int32)
        comps   = []                                    #   (plane, row, col, peak) of every subtracted peak

        while (active.size > 0):
            kmax, maxval    = rowpeaks(xp, work, active)
            keep    = maxval > gnoise[kmax] * thresh    #   NaN peaks also stop, as in the C version
            active, kmax, maxval    = active[keep], kmax[keep], maxval[keep]
            if (active.size == 0):
                break
            i0      = kmax // nx
            j0      = kmax % nx
            comps.append((active, i0, j0, maxval))

            #   Subtract the PSF of each plane, shifted so that its peak lands on the image peak
            scale   = (maxval / psfmax[active]).astype(xp.float32)
            pstep   = max(1, (GPU_CHUNK_ELEMS // 4) // (py * px))
            for c0 in range(0, active.size, pstep):
                ca      = active[c0:c0+pstep]
                add_patches(xp, scatter_add, work, ny, nx, ca, i0[c0:c0+pstep] - lpk[ca], j0[c0:c0+pstep] - mpk[ca],
                            -(scale[c0:c0+pstep, None, None] * psf[ca]))

            #   Planes that reached MaxSrc stop after this subtraction (as cubecln)
            ncln[active]   += 1
            full    = ncln[active] >= spikemax
            for tt in np.asarray((active[full] + t0).get() if ongpu else (active[full] + t0)):
                print(f"Triggers exceed limit ({spikemax}) at t = {int(tt)}")
            active  = active[~full]

        #   Restore the subtracted peaks as circular Gaussians over the PSF footprint
        if (comps):
            cpl     = xp.concatenate([c[0] for c in comps])
            ci0     = xp.concatenate([c[1] for c in comps])
            cj0     = xp.concatenate([c[2] for c in comps])
            cmv     = xp.concatenate([c[3] for c in comps])
            #   Footprint pixel (x,y) of plane p lies (x - l_p, y - m_p) from the peak
            chunk   = max(1, (2**23) // (py * px))
            xs      = xp.arange(py)
            ys      = xp.arange(px)
            for k0 in range(0, cpl.size, chunk):
                k1      = min(cpl.size, k0 + chunk)
                dx      = (xs[None, :] - lpk[cpl[k0:k1], None]).astype(xp.float32)
                dy      = (ys[None, :] - mpk[cpl[k0:k1], None]).astype(xp.float32)
                gval    = cmv[k0:k1, None, None] * xp.exp(gfac * (dx[:, :, None]**2 + dy[:, None, :]**2)).astype(xp.float32)
                add_patches(xp, scatter_add, work, ny, nx, cpl[k0:k1],
                            ci0[k0:k1] - lpk[cpl[k0:k1]], cj0[k0:k1] - mpk[cpl[k0:k1]], gval)

        tdata[t0:t0+nslab]  = (work.get() if ongpu else work).reshape(nslab, ny, nx)
        del work, psf

    if (ongpu):
        xp.get_default_memory_pool().free_all_blocks()

    print("\n   Cleaning done!!! \n")

    return (0)
#   -----------------------------------------------------------------------------------------------------


def subtract_spikes (cubedata, spikes, restbeam, boxfac=5.0):

    #   Subtract detected spikes from the cube in place, each as a circular Gaussian with FWHM restbeam
    #   (pixels) and the spike's peak value -- the same kernel srchspike subtracts while searching.
    #   spikes      = array of rows [t, px, py, maxv, tsnr, psnr] as made by searchcube
    #   boxfac      = the Gaussian is evaluated within +/- boxfac*restbeam pixels of the peak

    if (len(spikes) == 0):
        return (0)

    nrow, ncol  = cubedata.shape[1], cubedata.shape[2]
    half        = int(np.ceil(boxfac * restbeam))
    fac         = -4.0 * np.log(2.0) / (restbeam * restbeam)

    for t, i0, j0, maxv in spikes[:, :4]:
        t, i0, j0   = int(t), int(i0), int(j0)
        ilo, ihi    = max(0, i0-half), min(nrow, i0+half+1)
        jlo, jhi    = max(0, j0-half), min(ncol, j0+half+1)
        di          = (np.arange(ilo, ihi) - i0)[:, None]
        dj          = (np.arange(jlo, jhi) - j0)[None, :]
        cubedata[t, ilo:ihi, jlo:jhi] -= (maxv * np.exp(fac * (di*di + dj*dj))).astype(cubedata.dtype)

    print(f"  Subtracted {len(spikes)} spikes from the cube")

    return (0)
#   -----------------------------------------------------------------------------------------------------


def searchcube (cubedata, spewdir, nsmap, pars=None, candname=None):

    #   Search for spikes in the data cube, then subtract the detected spikes from cubedata in place
    #   candname    = no longer used (candidate plots are made after refinecands)
    #   Returns (spikes, cutouts): the detections as an array of rows [t, px, py, maxv, tsnr, psnr],
    #   and a LocNoise x LocNoise cut-out around each (see finish_search)

    spew        = ctp.CDLL( os.path.abspath(f"{spewdir}/cubesrchfns.so") ) 
    #int srchspike (float *datac, float *spikes, int datadim, int *dimlens, float *noise, 
    #                int thrds, float sigthresh, float imgthresh, float restbeam, int spikemax, int locnoise)

    tdata       = np.ascontiguousarray(cubedata, dtype='float32') 
    spikes      = np.ascontiguousarray(np.zeros( pars['MaxSrc']*cubedata.shape[0]*6, dtype='float32'))    
    spatnoise   = noise_to_plane(nsmap, tdata.shape[1:])
    datadims    = np.ascontiguousarray(tdata.shape, dtype='intc')

    print(f"\nCube dimensions {tdata.shape} type {tdata.dtype}")
    
    spew.srchspike.argtypes = [
        ctp.POINTER(ctp.c_float),
        ctp.POINTER(ctp.c_float),
        ctp.c_int,
        ctp.POINTER(ctp.c_int),
        ctp.POINTER(ctp.c_float),
        ctp.c_int,
        ctp.c_float,
        ctp.c_float,
        ctp.c_float,
        ctp.c_int,
        ctp.c_int, 
    ]

    spew.srchspike.restype = ctp.c_int

    tdataptr    = tdata.ctypes.data_as(ctp.POINTER(ctp.c_float))
    spikeptr    = spikes.ctypes.data_as(ctp.POINTER(ctp.c_float))
    noiseptr    = spatnoise.ctypes.data_as(ctp.POINTER(ctp.c_float))
    dimptr      = datadims.ctypes.data_as(ctp.POINTER(ctp.c_int))

    retval      = spew.srchspike(tdataptr, spikeptr, np.intc(tdata.ndim), dimptr, noiseptr, np.intc(pars['Threads']), \
                                np.single(pars['SigThresh']), np.single(pars['ImgThresh']), np.single(pars['RestBeam']), \
                                    np.intc(pars['MaxSrc']), np.intc(pars['LocNoise']))
    

    spikes      = np.reshape(spikes,(cubedata.shape[0]*pars['MaxSrc'], 6))
    #   t   px  py  maxv    tsnr    psnr
    #   0   1   2   3       4       5

    spikes      = spikes[spikes[:,4] > pars['SigThresh']]

    return (finish_search(cubedata, tdata, spikes, pars, candname))
#   -----------------------------------------------------------------------------------------------------


def finish_search (cubedata, tdata, spikes, pars, candname=None):

    #   Common last steps of searchcube and searchcube_gpu: cut out a LocNoise x LocNoise box around each
    #   detection (from the plane as searched, before subtraction), then subtract the detections from
    #   cubedata in place. Returns (spikes, cutouts).
    #   cutouts     = float32 array [len(spikes), LocNoise, LocNoise]; box k is centred on spike k and
    #                 starts at row px - LocNoise//2, column py - LocNoise//2 (NaN outside the image)
    #   candname    = no longer used (candidate plots are made after refinecands)

    print(f"\n  Found {len(spikes)} objects")

    box         = int(pars['LocNoise'])
    half        = box // 2
    ny, nx      = tdata.shape[1], tdata.shape[2]
    cutouts     = np.full((len(spikes), box, box), np.nan, dtype='float32')
    for k in range(len(spikes)):
        t, i0, j0   = int(spikes[k, 0]), int(spikes[k, 1]), int(spikes[k, 2])
        ilo, jlo    = i0 - half, j0 - half
        ia, ib      = max(0, ilo), min(ny, ilo + box)
        ja, jb      = max(0, jlo), min(nx, jlo + box)
        cutouts[k, ia-ilo:ib-ilo, ja-jlo:jb-jlo]    = tdata[t, ia:ib, ja:jb]

    subtract_spikes (cubedata, spikes, pars['RestBeam'])

    return (spikes, cutouts)
#   -----------------------------------------------------------------------------------------------------


def searchcube_gpu (cubedata, spewdir, nsmap, pars=None, candname=None, xp=None):

    #   GPU (CuPy) version of searchcube: same inputs, outputs (spikes, cutouts) and side effects.
    #   It follows srchspike step by step, but works on all time planes of a slab at once:
    #   every pass finds the peak of each plane still being searched, tests it against the noise map
    #   (SigThresh) and the local MAD in a LocNoise box (ImgThresh), records it if it passes both,
    #   and subtracts a Gaussian of FWHM RestBeam at the peak, until each plane has no peak above
    #   SigThresh or reaches MaxSrc detections.
    #   Falls back to searchcube (C, OpenMP) if CuPy or a GPU is not available.
    #   xp          = array module to use instead of CuPy (for testing; e.g. numpy)

    if (xp is None):
        try:
            import cupy as xp
            if (xp.cuda.runtime.getDeviceCount() < 1):
                raise RuntimeError("no GPU found")
        except Exception as err:
            print(f"\n  WARNING: cannot use the GPU ({err}); searching on the CPU instead\n")
            return (searchcube(cubedata, spewdir, nsmap, pars=pars, candname=candname))
    ongpu       = (xp.__name__ == 'cupy')
    if (ongpu):
        import cupyx
        scatter_add = cupyx.scatter_add
    else:
        scatter_add = xp.add.at

    tdata       = np.ascontiguousarray(cubedata, dtype='float32') 
    spatnoise   = noise_to_plane(nsmap, tdata.shape[1:])
    nt, ny, nx  = tdata.shape
    npix        = ny * nx

    sigthresh   = float(pars['SigThresh'])
    imgthresh   = float(pars['ImgThresh'])
    restbeam    = float(pars['RestBeam'])
    spikemax    = int(pars['MaxSrc'])
    locnoise    = int(pars['LocNoise'])

    #   Offsets of the local-noise box (as calclocalnoise) and of the Gaussian subtraction box.
    #   Beyond 5 FWHM the Gaussian is below 1e-30 of the peak, i.e. zero in float32 as in the C version.
    boff        = xp.arange(locnoise) - locnoise // 2
    ghalf       = int(np.ceil(5.0 * restbeam))
    goff        = xp.arange(-ghalf, ghalf+1)
    gfac        = -4.0 * np.log(2.0) / (restbeam * restbeam)

    #   Slab size
    if (ongpu):
        freemem, totmem = xp.cuda.Device().mem_info
        planebytes  = npix * 4 + locnoise * locnoise * 48
        reserve     = GPU_CHUNK_ELEMS * 4 + (2**23) * 48
        slab        = int(max(1, min(nt, (0.6 * freemem - reserve) // planebytes)))
        print(f"\nSearching in a 3 dimensional array ({nt} {ny} {nx}) on GPU {xp.cuda.Device().id}")
        print(f"   {freemem/1e9:.1f} of {totmem/1e9:.1f} GB free; {-(-nt // slab)} slab(s) of up to {slab} planes")
    else:
        slab        = nt
        print(f"\nSearching in a 3 dimensional array ({nt} {ny} {nx}) with {xp.__name__}")

    gnoise      = xp.asarray(spatnoise.ravel())
    found       = []

    for t0 in range(0, nt, slab):
        work    = xp.array(tdata[t0:t0+slab], dtype=xp.float32).reshape(-1, npix)   #   working copies, as plnim in srchspike
        nslab   = work.shape[0]
        active  = xp.arange(nslab)
        nfound  = xp.zeros(nslab, dtype=xp.int32)

        while (active.size > 0):
            kmax, maxval    = rowpeaks(xp, work, active)
            #   Planes with no peak above SigThresh are done (NaN peaks also stop, as in the C version)
            keep    = maxval > gnoise[kmax] * sigthresh
            active, kmax, maxval    = active[keep], kmax[keep], maxval[keep]
            if (active.size == 0):
                break
            i0      = kmax // nx
            j0      = kmax % nx
            tsnr    = maxval / gnoise[kmax]

            #   Local noise: MAD (x 1.4826) in the LocNoise x LocNoise box around each peak, cut at the edges
            rows    = i0[:, None] + boff[None, :]
            cols    = j0[:, None] + boff[None, :]
            rok     = (rows >= 0) & (rows < ny)
            cok     = (cols >= 0) & (cols < nx)
            idx     = xp.clip(rows, 0, ny-1)[:, :, None] * nx + xp.clip(cols, 0, nx-1)[:, None, :]
            box     = work[active[:, None, None], idx]
            box     = xp.where(rok[:, :, None] & cok[:, None, :], box, xp.nan)
            box     = box.reshape(active.size, -1)
            med     = xp.nanmedian(box, axis=1)
            rmsloc  = 1.4826 * xp.nanmedian(xp.abs(box - med[:, None]), axis=1)
            del box, idx

            #   Record the peaks that also pass ImgThresh
            hit     = maxval > rmsloc * imgthresh
            if (bool(hit.any())):
                rec     = xp.stack([(active[hit] + t0).astype(xp.float32), i0[hit].astype(xp.float32), j0[hit].astype(xp.float32),
                                    maxval[hit], tsnr[hit], (maxval / rmsloc)[hit]], axis=1)
                found.append(np.asarray(rec.get() if ongpu else rec, dtype='float32'))
                nfound[active[hit]]  += 1

            #   Planes that reached MaxSrc stop here, without subtracting (as srchspike)
            full    = nfound[active] >= spikemax
            sub     = ~full
            for tt in np.asarray((active[full] + t0).get() if ongpu else (active[full] + t0)):
                print(f"Triggers exceed limit ({spikemax}) at t = {int(tt)}")

            #   Subtract a Gaussian of FWHM RestBeam at each remaining peak
            pa, pi, pj, pm  = active[sub], i0[sub], j0[sub], maxval[sub]
            if (pa.size > 0):
                gr      = pi[:, None] + goff[None, :]
                gc      = pj[:, None] + goff[None, :]
                gval    = pm[:, None, None] * xp.exp(gfac * (goff[None, :, None]**2 + goff[None, None, :]**2)).astype(xp.float32)
                gok     = ((gr >= 0) & (gr < ny))[:, :, None] & ((gc >= 0) & (gc < nx))[:, None, :]
                gidx    = xp.clip(gr, 0, ny-1)[:, :, None] * nx + xp.clip(gc, 0, nx-1)[:, None, :]
                gplane  = xp.broadcast_to(pa[:, None, None], gidx.shape)
                scatter_add(work, (gplane[gok], gidx[gok]), -gval[gok])

            active  = pa

        del work

    if (ongpu):
        xp.get_default_memory_pool().free_all_blocks()

    #   Same layout and order as the C version: sorted by time plane, then in the order found
    spikes      = np.concatenate(found) if (found) else np.zeros((0, 6), dtype='float32')
    spikes      = spikes[np.argsort(spikes[:, 0], kind='stable')]
    spikes      = spikes[spikes[:,4] > pars['SigThresh']]

    return (finish_search(cubedata, tdata, spikes, pars, candname))
#   -----------------------------------------------------------------------------------------------------


def add_timescale (spikes, tavg, tshift, mjdsecs):

    #   Add the time resolution of a search to its detections, so that detections from all searches
    #   can be kept in one list. Columns of the result:
    #       0 t     1 px    2 py    3 maxv    4 tsnr    5 psnr    6 tavg    7 tshift    8 mjdsec
    #   t is the plane index in the (averaged) cube that was searched; mjdsec is the MJDSEC of that
    #   plane (the median time of its bin when averaged), which is comparable across time resolutions.

    spikes      = np.asarray(spikes, dtype='float64').reshape(-1, 6)
    cands       = np.zeros((len(spikes), 9), dtype='float64')
    cands[:, :6]    = spikes
    cands[:, 6]     = tavg
    cands[:, 7]     = tshift
    if (len(spikes) > 0):
        cands[:, 8] = np.asarray(mjdsecs)[spikes[:, 0].astype(int)]

    return (cands)
#   -----------------------------------------------------------------------------------------------------


def print_candsummary (cubename, cands, refined=None, candinfo=None):

    #   Print how many detections each time resolution contributed to the combined list and, if given,
    #   a table of the refined candidates (from refinecands) with their bursts: time (MJD seconds),
    #   width, best time-domain and image-plane S/N, and the averaging factor of the best detection

    print(f"\n\n *** {len(cands)} detections in total for {cubename} ***")
    for tavg, tshift in sorted(set(map(tuple, cands[:, 6:8].astype(int)))) if (len(cands) > 0) else []:
        nsel    = int(np.sum((cands[:, 6] == tavg) & (cands[:, 7] == tshift)))
        print(f"       averaging {tavg:3d}, shift {tshift:3d} : {nsel}")

    if (refined is not None and candinfo is not None):
        nburst  = sum(c['nbursts'] for c in candinfo.values())
        print(f"\n *** {len(refined)} unique candidates, {nburst} burst(s) ***")
        if (len(refined) > 0):
            print(f"\n     {'#':>3s}  {'px':>5s}  {'py':>5s}  {'psnr':>6s}  {'tsnr':>6s}  {'ndet':>4s}  {'bursts':>6s}")
        for k in range(len(refined)):
            ci      = candinfo[k]
            print(f"     {k:3d}  {ci['px']:5d}  {ci['py']:5d}  {refined[k,5]:6.1f}  {refined[k,4]:6.1f}  {ci['ndet']:4d}  {ci['nbursts']:6d}")
            for n, bu in enumerate(ci['bursts']):
                print(f"            burst {n+1}: MJD {bu['time']:.1f} s  width {bu['width']:7.1f} s  "
                      f"tsnr {bu['tsnr']:6.1f}  psnr {bu['psnr']:6.1f}  (tavg {bu['tavg']}, {len(bu['detections'])} detection(s))")
    print("")

    return (0)
#   -----------------------------------------------------------------------------------------------------


def refinecands (cands, restbeam, tstep):

    #   Combine candidates at the same position: starting from the candidate with the highest image-plane S/N 
    #
    #   Returns (refined, candinfo)
    #   refined     = the refined candidates, highest psnr first, with one more column:
    #                   9 ncomb  (number of detections combined into this candidate, itself included)
    #   candinfo    = dict, one entry per row of refined (key: row index), each a dict with
    #                   px, py      position of the candidate (pixels)
    #                   ndet        number of detections
    #                   nbursts     number of bursts
    #                   bursts      list of bursts in time order, each a dict with
    #                                 start, end, width   time span (MJD seconds) and its length (s)
    #                                 time                mjdsec of the burst's highest-psnr detection
    #                                 tsnr, psnr          time-domain and image-plane S/N of that detection
    #                                 tavg                its averaging factor
    #                                 row                 its row in the input list (also for its cut-out)
    #                                 detections          list of its detections, in time order, each with
    #                                                     time, width, tavg, tshift, t, tsnr, psnr, maxv, row

    cands       = np.asarray(cands, dtype='float64')
    if (len(cands) == 0):
        return (np.zeros((0, cands.shape[1] + 1 if cands.ndim == 2 else 10)), {})

    order       = np.argsort(-cands[:, 5], kind='stable')        #   highest psnr first (ties: as listed)
    cands       = cands[order]                                  #   order[n]: row of cands[n] in the input
    alive       = np.ones(len(cands), dtype=bool)
    owner       = np.arange(len(cands))                         #   row of the candidate each detection joined
    rb2         = float(restbeam)**2

    for i in range(len(cands)):
        if (not alive[i]):
            continue
        lower       = np.arange(i+1, len(cands))                #   candidates with lower psnr
        d2          = (cands[lower, 1] - cands[i, 1])**2 + (cands[lower, 2] - cands[i, 2])**2
        close       = lower[alive[lower] & (d2 < rb2)]
        alive[close]    = False
        owner[close]    = i

    keep        = np.flatnonzero(alive)
    ncomb       = np.array([np.sum(owner == i) for i in keep])
    refined     = np.column_stack([cands[keep], ncomb])

    #   Bursts of each candidate: merge detections whose time spans overlap or touch
    #   (gaps shorter than half a time step are taken as touching, for jitter in the time stamps)
    candinfo    = {}
    for k, i in enumerate(keep):
        dets        = cands[owner == i]
        detrow      = order[owner == i]                         #   rows of these detections in the input
        half        = 0.5 * dets[:, 6] * tstep
        tlo, thi    = dets[:, 8] - half, dets[:, 8] + half
        tord        = np.lexsort((thi, tlo))
        bursts      = []
        for j in tord:
            if (bursts and tlo[j] <= bursts[-1]['end'] + 0.5 * tstep):
                bursts[-1]['end']   = max(bursts[-1]['end'], thi[j])
                bursts[-1]['rows'].append(j)
            else:
                bursts.append({'start': tlo[j], 'end': thi[j], 'rows': [j]})

        for bu in bursts:
            rows        = bu.pop('rows')
            best        = rows[int(np.argmax(dets[rows, 5]))]
            bu['width'] = bu['end'] - bu['start']
            bu['time']  = dets[best, 8]
            bu['tsnr']  = dets[best, 4]
            bu['psnr']  = dets[best, 5]
            bu['tavg']  = int(dets[best, 6])
            bu['row']   = int(detrow[best])
            bu['detections']    = [{'time': dets[j, 8], 'width': dets[j, 6] * tstep, 'tavg': int(dets[j, 6]),
                                    'tshift': int(dets[j, 7]), 't': int(dets[j, 0]), 'tsnr': dets[j, 4],
                                    'psnr': dets[j, 5], 'maxv': dets[j, 3], 'row': int(detrow[j])} for j in rows]

        candinfo[k] = {'px': int(cands[i, 1]), 'py': int(cands[i, 2]), 'ndet': len(dets),
                       'nbursts': len(bursts), 'bursts': bursts}

    nburst      = sum(c['nbursts'] for c in candinfo.values())
    print(f"\n  {len(cands)} candidates combined into {len(refined)} (within {restbeam} pixels), with {nburst} burst(s) in all")

    return (refined, candinfo)
#   -----------------------------------------------------------------------------------------------------


def cand_radec (refined, hdr):

    #   RA and Dec (degrees, in the cube's frame) of the refined candidates, from the cube's WCS
    #   px is the row (FITS axis 2) and py the column (FITS axis 1), counted from 0

    import warnings
    from astropy.wcs import FITSFixedWarning

    if (len(refined) == 0):
        return (np.zeros(0), np.zeros(0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=FITSFixedWarning)
        cwcs    = WCS(hdr).celestial
    world   = cwcs.wcs_pix2world(np.column_stack([refined[:, 2], refined[:, 1]]), 0)

    return (world[:, cwcs.wcs.lng], world[:, cwcs.wcs.lat])
#   -----------------------------------------------------------------------------------------------------


def save_candidates (refined, candinfo, hdr, outstem):

    #   Save the refined candidates and their burst details
    #   refined, candinfo   = as returned by refinecands
    #   hdr                 = FITS header of the cube (its WCS gives RA and Dec)
    #   outstem             = path and file stem, e.g. cands/<cube>; writes
    #       <outstem>_candidates.tsv    one row per candidate, tab separated: serial number (the row of
    #                                   refined and the key in candinfo), px, py, RA and Dec (deg), and the
    #                                   psnr, tsnr and mjdsec of its primary (highest-psnr) burst, the number
    #                                   of detections and the number of bursts
    #       <outstem>_candinfo.json     the candinfo dictionary

    import json

    ra, dec     = cand_radec(refined, hdr)                      #   sky positions from the cube's WCS

    with open(outstem+'_candidates.tsv', 'w') as ftsv:
        ftsv.write("serial\tpx\tpy\tra_deg\tdec_deg\tpsnr\ttsnr\tmjdsec\tndet\tbursts\n")
        for k in range(len(refined)):
            ci      = candinfo[k]
            prim    = max(ci['bursts'], key=lambda bu: bu['psnr'])
            ftsv.write(f"{k}\t{ci['px']}\t{ci['py']}\t{ra[k]:.7f}\t{dec[k]:.7f}\t{prim['psnr']:.2f}\t"
                       f"{prim['tsnr']:.2f}\t{prim['time']:.2f}\t{ci['ndet']}\t{ci['nbursts']}\n")

    #   JSON wants plain Python numbers and string keys
    def plain(obj):
        if (isinstance(obj, dict)):
            return {str(key): plain(val) for key, val in obj.items()}
        if (isinstance(obj, (list, tuple))):
            return [plain(val) for val in obj]
        if (isinstance(obj, np.integer)):
            return int(obj)
        if (isinstance(obj, np.floating)):
            return float(obj)
        return obj

    with open(outstem+'_candinfo.json', 'w') as fjs:
        json.dump(plain(candinfo), fjs, indent=2)

    print(f"  Candidates saved as {outstem}_candidates.tsv and {outstem}_candinfo.json")

    return (0)
#   -----------------------------------------------------------------------------------------------------
