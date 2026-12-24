import os,sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter, FuncFormatter
from matplotlib.colors import PowerNorm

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

    #   Plot a spatial noise map (in Jy, as made by mapnoise()) in mJy, with RA along x and Dec along y.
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
    print(f"\n ------- Noise map saved to {outpng}")
    # plt.show()

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def plot_noisehist (spatnoise, outpng, nbins=100):

    #   Histogram of the noise values (in Jy, as made by mapnoise()) in a noise map, shown in mJy on a log scale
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
    print(f"\n             Noise histogram saved to {outpng}")

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def plot_candidates (refined, candinfo, getcut, hdr, refs, pars, outstem, frame='icrs'):

    #   One figure per unique candidate (from refinecands):
    #     top row     the MaxBrsts bursts with the highest image-plane S/N, each a CloseUp x CloseUp arcsec
    #                 close-up (from the LocNoise x LocNoise cut-out of the burst's best detection), all on
    #                 one colour scale with one colour bar; titles give the time (MJD), width (s), both S/N
    #     bottom row  a CloseUp x CloseUp arcsec close-up of the candidate on each reference image
    #   The candidate is marked with an unfilled cyan circle in every panel.
    #   getcut      = function giving (cut-out, px, py) for a row of the combined candidate list
    #   hdr         = FITS header of the cube (for the WCS of the cut-outs)
    #   refs        = reference images from load_refimgs (empty list: top row only)
    #   outstem     = path and file stem; files are <outstem>_cand<serial>.png

    import warnings
    import astropy.units as u
    from astropy.wcs import WCS, FITSFixedWarning
    from astropy.coordinates import SkyCoord
    from astropy.nddata import Cutout2D
    from astropy.nddata.utils import NoOverlapError
    from astropy.wcs.utils import proj_plane_pixel_scales

    if (len(refined) == 0):
        return (0)

    box         = int(pars['LocNoise'])
    half        = box // 2
    maxbrsts    = int(pars.get('MaxBrsts', 3))
    closeup     = float(pars.get('CloseUp', 60.0)) * u.arcsec
    bunit       = str(hdr.get('BUNIT', 'Jy/beam')).strip()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=FITSFixedWarning)
        cwcs    = WCS(hdr).celestial

    #   The cut-outs only cover LocNoise pixels: a larger CloseUp is filled with blank (NaN) pixels
    cutsize     = box * float(np.min(np.abs(proj_plane_pixel_scales(cwcs)))) * 3600.0
    if (closeup.value > cutsize):
        print(f"  NOTE: CloseUp ({closeup.value:g} arcsec) is larger than the cut-outs (LocNoise = {box} pixels, "
              f"{cutsize:.0f} arcsec); the top-row panels are padded with blank pixels")

    ncols       = max(maxbrsts, len(refs), 1)
    nrows       = 2 if (refs) else 1

    for k in range(len(refined)):
        ci      = candinfo[k]
        i0, j0  = int(refined[k, 1]), int(refined[k, 2])          #   candidate position (row, column)
        cpos    = cwcs.pixel_to_world(j0, i0)
        bursts  = sorted(ci['bursts'], key=lambda bu: -bu['psnr'])[:maxbrsts]

        fig     = plt.figure(figsize=(3.2 * ncols + 1.2, 3.4 * nrows))

        #   Top row: CloseUp x CloseUp arcsec of each burst's cut-out, centred on the candidate
        closes  = []
        for bu in bursts:
            cut, dpx, dpy   = getcut(bu['row'])
            #   WCS of this cut-out: it starts at row (px - LocNoise//2) and column (py - LocNoise//2)
            #   of its detection's plane
            dwcs    = cwcs.deepcopy()
            dwcs.wcs.crpix  = dwcs.wcs.crpix - np.array([dpy - half, dpx - half])
            closes.append(Cutout2D(np.asarray(cut), cpos, (closeup, closeup), wcs=dwcs, mode='partial', fill_value=np.nan))
        #   One colour scale for the whole row, from the pixels shown
        vals    = np.concatenate([c.data[np.isfinite(c.data)] for c in closes]) if (closes) else np.zeros(0)
        vmin, vmax  = (float(vals.min()), float(vals.max())) if (vals.size > 0) else (0.0, 1.0)
        topaxes = []
        for n, (bu, close) in enumerate(zip(bursts, closes)):
            ax      = fig.add_subplot(nrows, ncols, n + 1, projection=close.wcs)
            im      = ax.imshow(close.data, origin='lower', interpolation='none', cmap='plasma', vmin=vmin, vmax=vmax)
            cx, cy  = close.wcs.world_to_pixel(cpos)
            ax.scatter([cx], [cy], s=60, facecolors='none', edgecolors='cyan', linewidths=1.0)
            ax.set_xlim(-0.5, close.data.shape[1] - 0.5)
            ax.set_ylim(-0.5, close.data.shape[0] - 0.5)
            ax.set_title(f"MJD {bu['time']/86400.0:.6f}\nwidth {bu['width']:.1f} s  tsnr {bu['tsnr']:.1f}  psnr {bu['psnr']:.1f}",
                         fontsize='small')
            tidy_wcsaxes(ax, left=(n == 0), bottom=(nrows == 1))
            topaxes.append(ax)
        if (topaxes):
            mjy_colorbar(fig, im, topaxes, bunit, pad=0.01, aspect=30, fraction=0.03)

        #   Bottom row: close-ups on the reference images
        for n, ref in enumerate(refs):
            try:
                cut     = Cutout2D(ref['img'], cpos, (closeup, closeup), wcs=ref['wcs'], mode='partial', fill_value=np.nan)
            except NoOverlapError:
                ax      = fig.add_subplot(nrows, ncols, ncols + n + 1)
                ax.text(0.5, 0.5, f"outside\n{ref['name']}", ha='center', va='center', transform=ax.transAxes)
                ax.set_axis_off()
                continue
            ax      = fig.add_subplot(nrows, ncols, ncols + n + 1, projection=cut.wcs)
            im      = ax.imshow(cut.data, origin='lower', interpolation='none', cmap='magma',
                                norm=PowerNorm(gamma=0.3, vmin=ref['vmin'], vmax=ref['vmax']))
            cx, cy  = cut.wcs.world_to_pixel(cpos)
            ax.scatter([cx], [cy], s=60, facecolors='none', edgecolors='cyan', linewidths=1.0, alpha=0.8)
            ax.set_xlim(-0.5, cut.data.shape[1] - 0.5)
            ax.set_ylim(-0.5, cut.data.shape[0] - 0.5)
            ax.set_title(f"{ref['name']}", fontsize='small')
            tidy_wcsaxes(ax, left=(n == 0), bottom=True)
            mjy_colorbar(fig, im, ax, ref['bunit'], pad=0.01, aspect=20, fraction=0.04)

        fig.suptitle(f"Candidate {k}:  RA {cpos.icrs.ra.deg:.5f}  Dec {cpos.icrs.dec.deg:+.5f}  "
                     f"({ci['nbursts']} burst(s), {ci['ndet']} detection(s))", fontsize='medium')
        plt.savefig(f"{outstem}_cand{k}.png", dpi=150, bbox_inches='tight')
        plt.close(fig)

    print(f"  Candidate plots saved as {outstem}_cand*.png")

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def tidy_wcsaxes (ax, left=True, bottom=True):

    #   Keep RA/Dec tick labels and axis labels only on the outer panels of a grid

    ax.coords[0].set_axislabel("Right Ascension" if (bottom) else "")
    ax.coords[1].set_axislabel("Declination" if (left) else "")
    ax.coords[0].set_ticklabel_visible(bottom)
    ax.coords[1].set_ticklabel_visible(left)
    ax.coords[0].set_ticks(number=3)
    ax.coords[1].set_ticks(number=3)

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def load_refimgs (refdir, refimgs):

    #   Read the reference images once: for each, the first image plane, its sky WCS, its unit and its
    #   colour range from the noise s = 1.48 x MAD in a central box one tenth of the image on each side
    #   (-1 s to 100 s; the full pixel range if s cannot be found). Missing or unusable images are skipped.
    #   Returns a list of dicts with name, fname, img, wcs, bunit, vmin, vmax.

    import warnings
    from astropy.io import fits
    from astropy.wcs import WCS, FITSFixedWarning

    refs    = []
    if (not refimgs):
        print("  No reference images (RefImgs) given -- skipping the reference image plots")
        return (refs)
    if (isinstance(refimgs, str)):
        refimgs = [refimgs]

    for refname in refimgs:
        refname = str(refname)
        fname   = os.path.join(refdir, refname if refname.lower().endswith(('.fits', '.fit')) else refname + '.fits')
        if (not os.path.exists(fname)):
            print(f"  Reference image {fname} not found -- skipping it")
            continue

        #   First HDU with an image; extra axes (frequency, Stokes) are taken at their first plane
        with fits.open(fname, mode='denywrite') as hdul:
            hdu     = next((h for h in hdul if (h.data is not None and h.data.ndim >= 2)), None)
            if (hdu is None):
                print(f"  No image found in {fname} -- skipping it")
                continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=FITSFixedWarning)
                full    = WCS(hdu.header)
            if (not full.has_celestial or (full.wcs.lng, full.wcs.lat) not in ((0, 1), (1, 0))):
                print(f"  {fname} has no sky axes as its first two axes -- skipping it")
                continue
            img     = np.array(hdu.data[(0,) * (hdu.data.ndim - 2)], dtype='float32')
            bunit   = str(hdu.header.get('BUNIT', '')).strip()

        ny, nx  = img.shape
        good    = np.isfinite(img)
        by, bx  = max(1, ny // 10), max(1, nx // 10)
        cbox    = img[(ny - by)//2:(ny - by)//2 + by, (nx - bx)//2:(nx - bx)//2 + bx]
        cbox    = cbox[np.isfinite(cbox)]
        rms     = 1.48 * float(np.median(np.abs(cbox - np.median(cbox)))) if (cbox.size > 0) else 0.0
        if (rms > 0):
            vmin, vmax  = -1.0 * rms, 100.0 * rms
        else:
            vmin, vmax  = (float(img[good].min()), float(img[good].max())) if (good.any()) else (0.0, 1.0)
            print(f"  Could not estimate the noise at the centre of {fname}; using the full pixel range")

        refs.append({'name': os.path.splitext(os.path.basename(fname))[0], 'fname': fname, 'img': img,
                     'wcs': full.celestial, 'bunit': bunit, 'vmin': vmin, 'vmax': vmax})

    return (refs)
#   --------------------------------------------------------------------------------------------------------------------------


def mjy_colorbar (fig, im, ax, bunit, **kwargs):

    #   Colour bar with tick labels in mJy (the image is taken to be in Jy)

    cbar    = fig.colorbar(im, ax=ax, **kwargs)
    cbar.ax.yaxis.set_major_formatter(FuncFormatter(lambda val, pos: f"{val*1e3:g}"))
    cbar.set_label("mJy/beam" if ('beam' in bunit.lower()) else "mJy")

    return (cbar)
#   --------------------------------------------------------------------------------------------------------------------------


def plot_refimg_cands (ra, dec, refs, outstem, frame='icrs'):

    #   Mark the candidates on each reference image, in WCS coordinates, as small unfilled cyan circles
    #   ra, dec     = candidate positions in degrees (e.g. from cand_radec), in the given frame
    #   refs        = reference images from load_refimgs (empty list: nothing to do)
    #   outstem     = path and file stem of the plots: <outstem>_on_<image>.png
    #   frame       = sky frame of ra, dec ('icrs', 'fk5', ...); converted to each image's own frame

    from astropy.coordinates import SkyCoord
    import astropy.units as u

    if (not refs):
        return (0)
    if (len(ra) == 0):
        print("  No candidates -- skipping the reference image plots")
        return (0)

    cands   = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg, frame=frame)

    for ref in refs:
        img, rwcs   = ref['img'], ref['wcs']
        ny, nx  = img.shape
        xpix, ypix  = rwcs.world_to_pixel(cands)
        inside  = (xpix >= -0.5) & (xpix < nx - 0.5) & (ypix >= -0.5) & (ypix < ny - 0.5)

        fig     = plt.figure(figsize=(12, 10))
        ax      = fig.add_subplot(111, projection=rwcs)
        #   Colour range from the image noise (see load_refimgs), power-law stretch
        im      = ax.imshow(img, origin='lower', interpolation='none', cmap='magma',
                            norm=PowerNorm(gamma=0.3, vmin=ref['vmin'], vmax=ref['vmax']))
        ax.scatter(xpix[inside], ypix[inside], s=40, facecolors='none', edgecolors='cyan', linewidths=1.0, alpha=0.8)
        ax.set_xlim(-0.5, nx - 0.5)
        ax.set_ylim(-0.5, ny - 0.5)
        ax.coords[0].set_axislabel("Right Ascension")
        ax.coords[1].set_axislabel("Declination")
        #   Half the default colour bar width; tick labels in mJy (the image is taken to be in Jy)
        mjy_colorbar(fig, im, ax, ref['bunit'], pad=0.02, aspect=40)
        ax.set_title(f"{int(inside.sum())} of {len(ra)} candidates on {os.path.basename(ref['fname'])}", fontsize='small')
        plt.tight_layout()
        outpng  = f"{outstem}_on_{ref['name']}.png"
        plt.savefig(outpng, dpi=300)
        plt.close(fig)

        nout    = int((~inside).sum())
        print(f"  Candidates marked on {ref['fname']}: {outpng}" + (f"  ({nout} outside the image)" if nout else ""))

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------
