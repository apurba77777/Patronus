import os,sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter

#   --------------------------------------------------------------------------------------------------------------------------
#   Functions for plotting 
#
#                                              AB  [last updated: 12 December 2026] 
#
#   --------------------------------------------------------------------------------------------------------------------------


def sym_ticks (ext, step):

    #   Ticks every step, symmetric about 0, reaching only as far as the shorter side of the axis

    reach   = min(abs(ext[0]), abs(ext[1]))
    nstep   = int(reach // step)

    return (np.arange(-nstep, nstep+1) * step)
#   --------------------------------------------------------------------------------------------------------------------------


def plot_noisemap (spatnoise, hdr, outpng):

    #   Plot a spatial noise map (in Jy, as made by mapnoise) in mJy, with RA along x and Dec along y.
    #   spatnoise rows follow FITS axis 1 and its columns FITS axis 2; hdr is the cube's FITS header.
    #   Axes show pixel offsets from the image centre, increasing with RA (to the left) and Dec (upwards).

    ctype1      = str(hdr.get('CTYPE1', '')).upper()
    ctype2      = str(hdr.get('CTYPE2', '')).upper()
    if (ctype2.startswith('RA')):
        plotmap = spatnoise                     #   rows: FITS 1 (Dec), columns: FITS 2 (RA)
        raax, decax = 2, 1
    else:
        if (not ctype1.startswith('RA')):
            print(f"No RA axis found among CTYPE1 ({ctype1}) and CTYPE2 ({ctype2}); assuming axis 1 is RA")
        plotmap = spatnoise.T                   #   rows: FITS 2 (Dec), columns: FITS 1 (RA)
        raax, decax = 1, 2
    rasign      = np.sign(hdr.get(f'CDELT{raax}',  -1.0)) or -1.0
    decsign     = np.sign(hdr.get(f'CDELT{decax}',  1.0)) or  1.0

    nrow, ncol  = plotmap.shape
    xext        = [rasign  * (-(ncol//2) - 0.5), rasign  * (ncol - ncol//2 - 0.5)]
    yext        = [decsign * (-(nrow//2) - 0.5), decsign * (nrow - nrow//2 - 0.5)]

    fig     = plt.figure(figsize=(12,10))     
    ax5     = fig.add_subplot(111)
        
    img     = ax5.imshow(plotmap*1e3, origin='lower', interpolation='none', aspect='auto', cmap='plasma',
                         extent=xext+yext)
    ax5.set_xlim(max(xext), min(xext))          #   RA increases to the left, as on the sky
    ax5.set_ylim(min(yext), max(yext))          #   Dec increases upwards
    ax5.xaxis.set_major_locator(FixedLocator(sym_ticks(xext, 500)))
    ax5.yaxis.set_major_locator(FixedLocator(sym_ticks(yext, 500)))
    ax5.set_xlabel("RA offset (pixels)")
    ax5.set_ylabel("Declination offset (pixels)")
    cbar    = fig.colorbar(img, ax=ax5)
    cbar.set_label("Noise (mJy)")
    plt.tight_layout()
    plt.savefig(outpng, dpi=300)
    plt.close(fig)
    print(f"Noise map saved to {outpng}")
    # plt.show()

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def plot_noisehist (spatnoise, outpng, nbins=100):

    #   Histogram of the noise values (in Jy, as made by mapnoise) in a noise map, shown in mJy on a log scale
    #   with ticks a factor of 2 apart. NaN/Inf and non-positive pixels are left out; the median and the
    #   5th-95th percentile range are marked.

    vals    = spatnoise[np.isfinite(spatnoise)] * 1e3
    nbad    = int(np.sum(vals <= 0))
    vals    = vals[vals > 0]
    if (nbad > 0):
        print(f"Leaving {nbad} pixels with zero or negative noise out of the histogram")
    if (vals.size == 0):
        print(f"No positive noise values -- histogram {outpng} not made")
        return (-1)

    med             = np.median(vals)
    plo, phi        = np.percentile(vals, [5, 95])

    fig     = plt.figure(figsize=(5,4))
    ax6     = fig.add_subplot(111)

    vmin, vmax      = vals.min(), vals.max()
    if (vmax <= vmin):
        vmin, vmax  = vmin/1.1, vmax*1.1
    bins            = np.logspace(np.log10(vmin), np.log10(vmax), nbins+1)

    #   Ticks a factor of 2 apart, anchored on the power of 10 at or below the median
    anchor          = 10.0**np.floor(np.log10(med))
    kmin            = int(np.floor(np.log2(vmin/anchor)))
    kmax            = int(np.ceil(np.log2(vmax/anchor)))
    xticks          = anchor * 2.0**np.arange(kmin, kmax+1)

    ax6.hist(vals, bins=bins, histtype='stepfilled', color='tab:purple', alpha=0.7)
    ax6.set_xscale('log')
    ax6.xaxis.set_major_locator(FixedLocator(xticks))
    ax6.xaxis.set_major_formatter(FormatStrFormatter('%g'))
    ax6.xaxis.set_minor_locator(NullLocator())
    ax6.axvline(med, color='k', ls='-', lw=1.2, label=f"Median {med:.4g} mJy")
    ax6.axvspan(plo, phi, color='0.6', alpha=0.25, label=f"5-95% {plo:.4g}-{phi:.4g} mJy")
    ax6.set_xlabel("Noise (mJy)")
    ax6.set_ylabel("Number of pixels")
    ax6.legend(loc='upper right', fontsize='small')
    plt.tight_layout()
    plt.savefig(outpng, dpi=150)
    plt.close(fig)
    print(f"Noise histogram saved to {outpng}  (median {med:.4g} mJy, 5-95% {plo:.4g}-{phi:.4g} mJy)")

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------
