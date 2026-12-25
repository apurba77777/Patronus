import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from dynspecripts.cubestats import available_ram

#   --------------------------------------------------------------------------------------------------------------------------
#   Functions for transient search in time series
#
#                                              AB  [last updated: 1 July 2026] 
#
#   --------------------------------------------------------------------------------------------------------------------------

def getdynspec (fitsfile, targets):

    #   Dynamic spectra (frequency x time) of a time cube at a list of sky positions
    #   fitsfile    = cube file name without .fits; a 4-D cube (time, frequency, Dec axis, RA axis)
    #                 with the times in the MJDSEC column of its first table
    #   targets     = list of (RA, Dec) pairs in decimal degrees, in the cube's frame (RADESYS); a single
    #                 (RA, Dec) pair also works
    #   Returns (dynspecs, fmhz, mjds, valid)
    #   dynspecs    = list with one float32 array per valid target, shape (frequency, time)
    #   fmhz        = channel frequencies (MHz)
    #   mjds        = times (MJD)
    #   valid       = indices (into targets) of the targets within the image, in the order of dynspecs;
    #                 targets outside the image are left out
    #   Returns (None, None, None, None) if the results would need more than half of the available memory.

    targets     = np.asarray(targets, dtype='float64')
    if (targets.ndim == 1 and targets.size == 2):
        targets = targets.reshape(1, 2)                         #   a single (RA, Dec) pair
    if (targets.ndim != 2 or targets.shape[1] != 2):
        raise ValueError(f"targets must be (RA, Dec) pairs, got an array of shape {targets.shape}")
    ratars, dectars = targets[:, 0], targets[:, 1]

    with fits.open(fitsfile+".fits", mode='denywrite') as hdulist:
        hdr         = hdulist[0].header
        cube        = hdulist[0].data                           #   (time, frequency, row, column)
        nt, nf, ny, nx  = cube.shape
        imwcs       = WCS(hdr).celestial
        skyframe    = str(hdr.get('RADESYS', 'ICRS')).strip().lower()

        #   Pixel of each target (x = column, FITS axis 1; y = row, FITS axis 2), and which fall on the image
        skypos      = SkyCoord(ratars * u.deg, dectars * u.deg, frame=skyframe)
        xpix, ypix  = imwcs.world_to_pixel(skypos)
        xpix        = np.rint(np.atleast_1d(xpix)).astype(int)
        ypix        = np.rint(np.atleast_1d(ypix)).astype(int)
        inside      = (xpix >= 0) & (xpix < nx) & (ypix >= 0) & (ypix < ny)
        print(f"\n    {int(inside.sum())} of {len(targets)} targets are within the sky covered by {fitsfile}.fits")

        valid       = np.flatnonzero(inside)
        for k in np.flatnonzero(~inside):
            print(f"    WARNING: RA {ratars[k]:.6f}  Dec {dectars[k]:+.6f} is outside the image -- left out")

        #   Memory for the results: one frequency x time array per valid target, plus the two axes
        needbytes   = len(valid) * nf * nt * 4 + (nf + nt) * 8
        availbytes  = available_ram()
        if (availbytes is None):
            print(f"    WARNING: could not find out the available memory; going ahead ({needbytes/1024**2:.1f} MB needed)")
        elif (needbytes > 0.5 * availbytes):
            print(f"    ERROR: the dynamic spectra need {needbytes/1024**3:.2f} GB, more than half of the "
                  f"{availbytes/1024**3:.2f} GB of memory available -- not making them")
            return (None, None, None, None)

        #   Frequency axis (MHz) from the FITS header, and times (MJD) from MJDSEC
        fax         = next((i for i in range(1, hdr['NAXIS']+1) if str(hdr.get(f'CTYPE{i}', '')).upper().startswith('FREQ')), None)
        if (fax is None):
            raise ValueError(f"No FREQ axis in the header of {fitsfile}.fits")
        fmhz        = (hdr[f'CRVAL{fax}'] + (np.arange(nf) + 1 - hdr.get(f'CRPIX{fax}', 1.0)) * hdr[f'CDELT{fax}']) / 1e6
        mjds        = np.array(hdulist[1].data['MJDSEC'], dtype='float64') / 86400.0

        dynspecs    = []
        for k in valid:
            print(f"    RA {ratars[k]:.6f}  Dec {dectars[k]:+.6f}  at pixel (row {ypix[k]}, column {xpix[k]})")
            dynspecs.append(np.array(cube[:, :, ypix[k], xpix[k]], dtype='float32').T)

    return(dynspecs, fmhz, mjds, valid)
#   -----------------------------------------------------------------------------------------------------


def candynspec (fitsfile, pars=None):

    #   Inspect the dynamic spectra of the candidates

    

    return(0)
#   -----------------------------------------------------------------------------------------------------







