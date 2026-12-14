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
    #   candname    = path and file stem for the candidate plots 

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
    print(f"\n  Found {len(spikes)} objects")

    #   Keep the planes with detections for the candidate plots, then remove the detections from the cube
    candplanes  = {int(t): np.array(tdata[int(t)]) for t in np.unique(spikes[:,0])} if (candname is not None) else {}
    subtract_spikes (cubedata, spikes, pars['RestBeam'])

    if (candname is None):
        return(0)

    half    = int(pars['LocNoise']) // 2                 #   Close-up of CimSize x CimSize pixels around each candidate

    for i in range(0, len(spikes)):
        tpl     = int(spikes[i,0])
        i0, j0  = int(spikes[i,1]), int(spikes[i,2])
        plane   = candplanes[tpl]
        ilo, ihi    = max(0, i0-half), min(plane.shape[0], i0-half+int(pars['LocNoise']))
        jlo, jhi    = max(0, j0-half), min(plane.shape[1], j0-half+int(pars['LocNoise']))

        fig     = plt.figure(figsize=(5,4))     
        ax5     = fig.add_subplot(111)
        
        #   Axes in pixel indices of the full plane (rows: first index, columns: second index)
        plt.imshow(plane[ilo:ihi, jlo:jhi], origin='lower', interpolation='none', aspect='auto', cmap='plasma',
                   extent=[jlo-0.5, jhi-0.5, ilo-0.5, ihi-0.5])
        plt.colorbar()
        ax5.set_title(f"t = {tpl}  pixel ({int(spikes[i,1])}, {int(spikes[i,2])})  S/N {spikes[i,4]:.1f} / {spikes[i,5]:.1f}", fontsize='small')
        plt.tight_layout()
        candpng = f"{candname}_t{tpl:05d}_x{int(spikes[i,1]):05d}_y{int(spikes[i,2]):05d}.png"
        plt.savefig(candpng, dpi=300)
        plt.close(fig)
        # plt.show()   

    print(f"  Candidate plots saved as {candname}_t*.png")

    return(0)
#   -----------------------------------------------------------------------------------------------------




