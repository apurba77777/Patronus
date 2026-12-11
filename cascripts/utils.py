import os,sys
import socket
import platform
import glob
import numpy as np
import argparse as ap
import yaml as ym
import shutil
import subprocess
import tempfile
import time
from astropy.io import fits


#   --------------------------------------------------------------------------------------------------------------------------
#   Utility functions for wand.py
#
#                                              AB  [last updated: 24 June 2026] 
#
#   --------------------------------------------------------------------------------------------------------------------------

def get_args():
    
    #   Read command-line arguments

    parser = ap.ArgumentParser(
        description = "Wand for casting spells and charms"
    )

    #   Input files, identifiers & parameters
    parser.add_argument("--infile", help = "YAML file with input params", type = str, default = None)
    parser.add_argument("--flgin", help = "YAML file with flagging params", type = str, default = None)
    parser.add_argument("--rfifile", help = "File with list of RFI frequencies", type = str, default = None)
    parser.add_argument("--pipedir", help = "Directory to the pipeline", type = str, default = None)
    parser.add_argument("--pypath", help = "Path to python executable", type = str, default = "python")
    parser.add_argument("--imgname", help = "Name of the image (only for imaging)", type = str, default = "random")
    parser.add_argument("--oldimg", help = "Old image (for checking selfcal)", type = str, default = "random")
    parser.add_argument("--savemodel", help = "Save model column?", action='store_true')
    parser.add_argument("--intmask", help = "Interactive masking?", action='store_true')
    parser.add_argument("--calmode", help = "Self-calibration mode (p/ap)", type = str, default = "ap")

    #   Calibration tasks
    parser.add_argument("--fitstoms", help = "Convert FITS to MS", action='store_true')
    parser.add_argument("--initrawms", help = "Initialize raw MS", action='store_true')
    parser.add_argument("--makech0", help = "Create single channel file", action='store_true')
    parser.add_argument("--fluxch0", help = "Set flux density of single channel file", action='store_true')
    parser.add_argument("--calch0", help = "Calibrate single channel file", action='store_true')
    parser.add_argument("--flagch0", help = "Flag single channel file", action='store_true')
    parser.add_argument("--exbpcal", help = "Extract bandpass calibrator file", action='store_true')
    parser.add_argument("--calbpcal", help = "Calibrate bandpass", action='store_true')
    parser.add_argument("--flagbpcal", help = "Flag bandpass calibrator file", action='store_true')
    parser.add_argument("--phcalbpcal", help = "Calibrate bandpass with phase cal", action='store_true')
    parser.add_argument("--phflagbpcal", help = "Flag phase cal bandpass calibrator file", action='store_true')
    parser.add_argument("--modpcalspec", help = "Model the phase cal spectrum", action='store_true')
    parser.add_argument("--extarget", help = "Extract calibrated target file", action='store_true')
    parser.add_argument("--flagtarget", help = "Flag calibrated target file", action='store_true')
    #   Imaging tasks
    parser.add_argument("--avgtarget", help = "Channel average target visibilities", action='store_true')
    parser.add_argument("--imgtarget", help = "Image the calibrated target", action='store_true')
    parser.add_argument("--selfcal", help = "Self calibrate", action='store_true')    
    parser.add_argument("--flagselfcal", help = "Flag self-calibrated visibilities", action='store_true')
    parser.add_argument("--getuvsub", help = "Subtract the final continuum model", action='store_true')
    parser.add_argument("--flaguvsub", help = "Flag continuum subtracted visibilities", action='store_true')
    #   Snapshot imaging tasks
    parser.add_argument("--metronome", help = "Make list of timestamps in MJD", action='store_true')
    parser.add_argument("--snapshot", help = "Make snapshot images/cubes", action='store_true') 
    parser.add_argument("--makefits", help = "Combined snapshots into a fits cube", action='store_true')    

    #   Options/utilities
    parser.add_argument("--obliviate", help = "Clear existing files ?", action='store_true')
    parser.add_argument("--lumos", help = "List usable modes on screen", action='store_true')
    parser.add_argument("--revelio", help = "Reveal configuration parameters", action='store_true')
    
    parser.add_argument("--accio", help = "Accumulate Continuum Components in Image Output", action='store_true')
    parser.add_argument("--scourgify", help = "Scrutinize Calibration Outputs and Ultimate Robustness of Gains with Image Files Yielded", action='store_true')
    parser.add_argument("--incendio", help = "Image Normal Continuum Emission using Nice Data from Interferometric Observations", action='store_true')
    parser.add_argument("--veraverto", help = "Visibilities Extracted from Raw Archives Via Elegant Reformatting and Trimming Operations", action='store_true')

    #   Combined tasks
    parser.add_argument("--crucio", help = "Calibrate Response for an Uncorrupted Channel Isolated from Observation", action='store_true')
    parser.add_argument("--defodio", help = "Determine Effects of Frequency Ousting Detected Interference in Observation", action='store_true')
    parser.add_argument("--confringo", help = "Calibrate Observation for Normal and Frequency Response of the Instrument with Natural Good Objects", action='store_true')
    parser.add_argument("--imperio", help = "Iterative Mapping of Persistent Emission in Radio using Interferometric Observations", action='store_true')
    parser.add_argument("--reducto", help = "Reduce Entire Dataset to Useful Calibrated Target Outputs", action='store_true')
    parser.add_argument("--rictusempra", help = "Remove Image Components Through Uv Subtraction and Endeavour Mitigation of Persistent Radio Altercations", action='store_true')
    parser.add_argument("--petrificus", help = "Produce and Encapsulate Time Resolved Images into a Fits Image by Combining Unique Snapshots", action='store_true')

    parser.add_argument("--expecto_patronum", help = "What it says...", action='store_true')

    args = parser.parse_args()

    return args
#   --------------------------------------------------------------------------------------------------------------------------


def print_spells():

    #   Print charms and spells

    print("\n*** List of spells ***\n")

    print(" Muggle-friendly spells \n")

    print("      --fitstoms    - Convert FITS to MS")
    print("      --initrawms   - Initialize raw MS")
    print("      --makech0     - Create single channel file")
    print("      --flagch0     - Flag single channel file")
    print("      --fluxch0     - Set flux density of single channel file")
    print("      --calch0      - Calibrate single channel file")
    print("      --exbpcal     - Extract bandpass calibrator file")
    print("      --flagbpcal   - Flag bandpass calibrator file")
    print("      --calbpcal    - Calibrate bandpass")
    print("      --extarget    - Extract calibrated target file")
    print("      --flagtarget  - Flag calibrated target file\n")
    
    print("      --avgtarget   - Channel average target visibilities")
    print("      --imgtarget   - Image the calibrated target")
    print("      --selfcal     - Self calibrate")
    print("      --flagselfcal - Flag self-calibrated visibilities")
    print("      --getuvsub    - Subtract the final continuum model")
    print("      --flaguvsub   - Flag continuum subtracted visibilities\n")    

    print("      --metronome   - Make list of timestamps in MJD")
    print("      --snapshot    - Make snapshot images/cubes")
    print("      --makefits    - Combine snapshots into a fits cube")

    print("\n Simple & convenient charms \n")

    print("      --obliviate   - Clear existing files")  
    print("      --lumos       - List Usable Modes On Screen")
    print("      --revelio     - Reveal configuration parameters\n")

    print("\n Advanced spells and charms (Do not attempt before passing O W L) \n")

    print("      --veraverto   - Visibilities Extracted from Raw Archives Via Elegant Reformatting and Trimming Operations") 
    print("      --accio       - Accumulate Continuum Components in Image Output")
    print("      --scourgify   - Scrutinize Calibration Outputs and Ultimate Robustness of Gains with Image Files Yielded")    
    print("      --incendio    - Image Normal Continuum Emission using Nice Data from Interferometric Observations\n")     

    print("\n Dangeroous spells and curses ( Extreme caution recommended !!) \n")  

    print("      --crucio      - Calibrate Response for an Uncorrupted Channel Isolated from Observation")
    print("      --defodio     - Determine Effects of Frequency Ousting Detected Interference in Observation")
    print("      --confringo   - Calibrate Observation for Normal and Frequency Response of the Instrument with Natural Good Objects")  
    print("      --imperio     - Iterative Mapping of Persistent Emission in Radio using Interferometric Observations")
    print("      --reducto     - Reduce Entire Dataset to Useful Calibrated Target Outputs")
    print("      --rictusempra - Remove Image Components Through Uv Subtraction and Endeavour Mitigation of Persistent Radio Altercations")
    print("      --petrificus  - Produce and Encapsulate Time Resolved Images into a Fits Image by Combining Unique Snapshots\n")
    
    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def conjure_boxes(pars):

    #   Conjure boxes to keep intermediate data products

    if (os.path.exists(pars['WorkDir'])):
        print("Found ",pars['WorkDir'])
    else:
        print("Creating ",pars['WorkDir'])
        subprocess.run("mkdir "+pars['WorkDir'], shell=True)

    if (os.path.exists(pars['WorkDir']+pars['UvMsDir'])):
        print("Found ",pars['WorkDir']+pars['UvMsDir'])
    else:
        print("Creating ",pars['WorkDir']+pars['UvMsDir'])
        subprocess.run("mkdir "+pars['WorkDir']+pars['UvMsDir'], shell=True)

    if (os.path.exists(pars['WorkDir']+pars['LogDir'])):
        print("Found ",pars['WorkDir']+pars['LogDir'])
    else:
        print("Creating ",pars['WorkDir']+pars['LogDir'])
        subprocess.run("mkdir "+pars['WorkDir']+pars['LogDir'], shell=True)

    if (os.path.exists(pars['WorkDir']+pars['ImgUvDir'])):
        print("Found ",pars['WorkDir']+pars['ImgUvDir'])
    else:
        print("Creating ",pars['WorkDir']+pars['ImgUvDir'])
        subprocess.run("mkdir "+pars['WorkDir']+pars['ImgUvDir'], shell=True)

    if (os.path.exists(pars['WorkDir']+pars['ImgDir'])):
        print("Found ",pars['WorkDir']+pars['ImgDir'])
    else:
        print("Creating ",pars['WorkDir']+pars['ImgDir'])
        subprocess.run("mkdir "+pars['WorkDir']+pars['ImgDir'], shell=True)
    
    if (os.path.exists(pars['OutDir'])):
        print("Found ",pars['OutDir'])
    else:
        print("Creating ",pars['OutDir'])
        subprocess.run("mkdir "+pars['OutDir'], shell=True)
    
    if (os.path.exists(pars['OutDir']+pars['CubeDir'])):
        print("Found ",pars['OutDir']+pars['CubeDir'])
    else:
        print("Creating ",pars['OutDir']+pars['CubeDir'])
        subprocess.run("mkdir "+pars['OutDir']+pars['CubeDir'], shell=True)

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def yaml_stem(path):

    #   Accept a parameter file given with or without ".yml" or a trailing "/"

    if (path == None):
        return (None)

    path    = path.rstrip('/')
    if (path.endswith('.yml')):
        path    = path[:-4]

    return (path)
#   --------------------------------------------------------------------------------------------------------------------------


SHADEMS_GHZ = ("from shade_ms import data_mappers as dm; "
               "dm.data_mappers['FREQGHZ'] = dm.DataMapper('frequency', 'GHz', column=False, axis=1, extras=['freqs'], "
               "mapper=lambda x, freqs: freqs/1e9, const=True); "
               "from shade_ms.main import driver; driver()")


def shadems_grid(plots, outpng, ncols=2):

    #   Run shadems in a private scratch directory and tile its PNGs into one image.
    #   plots: list of (axis arguments, title, MS file). Nothing in the current directory is touched.
    #   Panels keep the order of the calls (each call's own PNGs sorted by name), filling ncols per row.

    from PIL import Image

    tmpdir  = tempfile.mkdtemp(prefix="shadems_", dir=".")

    try:
        pngfiles    = []

        for axargs, title, msfile in plots:
            exe = [sys.executable, "-c", SHADEMS_GHZ] if ("FREQGHZ" in axargs) else ["shadems"]
            cmd = exe + axargs.split() + ["-C", "DATA", "--noconj", "-X", "400", "-Y", "300", \
                   "--title", str(title), os.path.abspath(msfile)]
            subprocess.run(cmd, cwd=tmpdir)

            newpngs     = sorted(set(glob.glob(os.path.join(tmpdir, "plot*.png"))) - set(pngfiles))
            pngfiles    = pngfiles + newpngs

        if (len(pngfiles) == 0):
            print("  shadems made no plots; skipping "+outpng)
            return (1)

        pngimages   = [Image.open(f) for f in pngfiles]
        w, h        = pngimages[0].size
        nrows       = -(-len(pngimages) // ncols)
        grid        = Image.new("RGB", size=(ncols * w, nrows * h), color="white")

        for idx, img in enumerate(pngimages):
            r, c = divmod(idx, ncols)
            grid.paste(img, box=(c * w, r * h))

        grid.save(outpng)

    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def patronus_charm (args):

    print("\n ***************************************************** ")
    print(" **                                                 ** ")
    print(" **             Conjuring PATRONUS                  ** ")
    print(" **                                                 ** ")
    print(" ***************************************************** ")

    patid   = "random"
    caster  = os.getlogin().lower()
    wands   = [os.uname().sysname.lower(), platform.uname().system.lower(), platform.system().lower()] 
    spls    = [os.uname().nodename.lower(), socket.gethostname().lower(), platform.uname().node.lower()]

    ptype   = ( (sum(ord(c) for c in caster) + sum(ord(c) for c in spls[0])) % 9 ) + 1

    if ( ("darwin" in ".".join(wands)) or ("mac" in ".".join(wands)) or ("mac" in ".".join(spls)) ):
        patid   = f"{args.pipedir}/patlib/ipat.txt"

    elif ( ("jit" in caster) or ("sur" in caster) or ("dal" in caster) or ("jit" in ".".join(spls)) or ("sur" in ".".join(spls)) ):
        patid   = f"{args.pipedir}/patlib/c_1_0.txt"
    
    elif ( ("rna" in caster) or ("das" in caster) or ("budo" in caster) or ("rna" in ".".join(spls)) or ("das" in ".".join(spls)) ):
        patlist = glob.glob(f"{args.pipedir}/patlib/f_1_*.txt")
        patid   = patlist[np.random.randint(0,high=len(patlist))]

    elif ("charizard" in ".".join(spls)):
        patlist = glob.glob(f"{args.pipedir}/patlib/p_1_*.txt")
        patid   = patlist[np.random.randint(0,high=len(patlist))]

    elif ("garfield" in ".".join(spls)):
            patlist = glob.glob(f"{args.pipedir}/patlib/p_7_*.txt")
            patid   = patlist[np.random.randint(0,high=len(patlist))]
    
    elif ("paradox" in ".".join(spls)):
            patlist = glob.glob(f"{args.pipedir}/patlib/p_1_*.txt")
            patid   = patlist[np.random.randint(0,high=len(patlist))]
    
    else:
        patlist = glob.glob(f"{args.pipedir}/patlib/p_{ptype}_*.txt")
        patid   = patlist[np.random.randint(0,high=len(patlist))]

    if (os.path.exists(patid)):
        subprocess.run(f"cat {patid}", shell=True)
    else:
        print("\n\n                Wand broken. Couldn't conjure PATRONUS.\n\n")

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def incan_args():
    
    #   Read command-line arguments for incantations

    parser = ap.ArgumentParser(
        description = "Incantations for casting spells and charms"
    )

    #   Input files, identifiers & parameters
    parser.add_argument("--infile", help = "YAML file with input params", type = str, default = None)
    parser.add_argument("--pipedir", help = "Directory to the pipeline", type = str, default = None)

    #   Options/utilities
    parser.add_argument("--obliviate", help = "Clear existing files ?", action='store_true')
    parser.add_argument("--lumos", help = "List usable modes on screen", action='store_true')
    parser.add_argument("--revelio", help = "Reveal configuration parameters", action='store_true')
    parser.add_argument("--aparecium", help = "Reveal the FITS cube header", action='store_true')
    parser.add_argument("--ongpu", help = "Use the GPU where available", action='store_true')

    #   Search at a specific sky position
    parser.add_argument("--getdspec", help = "Generate dynamic spectrum at a specific sky position", action='store_true')
    parser.add_argument("--mapnoise", help = "Generate spatial map of noise", action='store_true')
    parser.add_argument("--cleansweep", help = "Clean and search for transients at the original time resolution", action='store_true')
    parser.add_argument("--acleansweep", help = "Clean and search for transients after time averaging", action='store_true')


    parser.add_argument("--expecto_patronum", help = "What it says...", action='store_true')
    
    args = parser.parse_args()

    return args
#   --------------------------------------------------------------------------------------------------------------------------


def incan_spells():

    #   Print charms and spells for incantations

    print("\n*** List of spells ***\n")

    print(" Simple & convenient charms \n")

    print("      --obliviate   - Clear existing files")  
    print("      --lumos       - List Usable Modes On Screen")
    print("      --revelio     - Reveal configuration parameters")
    print("      --aparecium   - Reveal the FITS cube header\n")

    print(" Muggle-friendly spells \n")

    print("      --getdspec    - Generate dynamic spectrum at a specific sky position")
    print("      --mapnoise    - Generate spatial map of noise")
    print("      --cleansweep  - Clean and search for transients at the original time resolution")
    print("      --acleansweep - Clean and search for transients after time averaging\n")

    print(" Casting options \n")

    print("      --ongpu       - Use the GPU (CuPy) where available, e.g. for the noise map\n")
    
    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def niffler (pars):

    #   Create directories for Nifflers to store their treasures

    if (os.path.exists(pars['OutDir'])):
        print("Found ",pars['OutDir'])
    else:
        print("Creating ",pars['OutDir'])
        subprocess.run("mkdir "+pars['OutDir'], shell=True)

    if (os.path.exists(pars['OutDir']+pars['CubeDir'])):
        print("Found ",pars['OutDir']+pars['CubeDir'])
    else:
        print("Creating ",pars['OutDir']+pars['CubeDir'])
        subprocess.run("mkdir "+pars['OutDir']+pars['CubeDir'], shell=True)

    if (os.path.exists(pars['OutDir']+pars['PlotDir'])):
        print("Found ",pars['OutDir']+pars['PlotDir'])
    else:
        print("Creating ",pars['OutDir']+pars['PlotDir'])
        subprocess.run("mkdir "+pars['OutDir']+pars['PlotDir'], shell=True)

    if (os.path.exists(pars['OutDir']+pars['CanDir'])):
        print("Found ",pars['OutDir']+pars['CanDir'])
    else:
        print("Creating ",pars['OutDir']+pars['CanDir'])
        subprocess.run("mkdir "+pars['OutDir']+pars['CanDir'], shell=True)    

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def show_fitscube(fitslist):

    #   Print details from the FITS headers
    #   Only headers are read, so this stays quick even for very large cubes

    def _axis_text(hdr, i):
        #   Describe axis i (1-based) of a header: type, length, reference and range
        ctype   = str(hdr.get(f'CTYPE{i}', f'AXIS{i}')).strip()
        naxis   = hdr.get(f'NAXIS{i}', 0)
        crval   = hdr.get(f'CRVAL{i}')
        crpix   = hdr.get(f'CRPIX{i}', 1.0)
        cdelt   = hdr.get(f'CDELT{i}', hdr.get(f'CD{i}_{i}'))
        cunit   = str(hdr.get(f'CUNIT{i}', '')).strip()
        name    = ctype.split('-')[0].upper()
        text    = f"{ctype:<10s} {naxis:>7d}"
        if (crval is None or cdelt is None):
            return text
        first   = crval + (1     - crpix) * cdelt
        last    = crval + (naxis - crpix) * cdelt
        if (name in ('RA', 'DEC', 'GLON', 'GLAT', 'ELON', 'ELAT')):
            text += f"   centre {crval:.6f} deg   pixel {abs(cdelt)*3600:.3f} arcsec   extent {abs(cdelt)*naxis*60:.2f} arcmin"
        elif (name == 'FREQ'):
            step    = f"{cdelt/1e3:.3f} kHz" if abs(cdelt) < 1e6 else f"{cdelt/1e6:.3f} MHz"
            text += f"   {first/1e6:.4f} to {last/1e6:.4f} MHz   step {step}"
        elif (name == 'STOKES'):
            labels  = {1:'I', 2:'Q', 3:'U', 4:'V', -1:'RR', -2:'LL', -3:'RL', -4:'LR', -5:'XX', -6:'YY', -7:'XY', -8:'YX'}
            stokes  = [labels.get(int(round(crval + (p - crpix) * cdelt)), '?') for p in range(1, naxis+1)]
            text    += "   " + ",".join(stokes)
        else:
            unit    = f" {cunit}" if cunit else ""
            text    += f"   {first:.6g} to {last:.6g}{unit}   step {cdelt:.6g}{unit}"
        return text

    def _size(nbytes):
        for unit in ('B', 'kB', 'MB', 'GB', 'TB'):
            if (nbytes < 1024 or unit == 'TB'):
                return f"{nbytes:.1f} {unit}" if unit != 'B' else f"{nbytes} B"
            nbytes /= 1024

    def _show_file(fname, tag="", rule="="):
        #   Print the header details of one FITS file

        print("\n" + rule * 78)
        print(f" {tag}{fname}")
        print(rule * 78)

        if (not os.path.exists(fname)):
            print(" Not found -- skipping this one.")
            return

        print(f" File size        : {_size(os.path.getsize(fname))}")

        try:
            with fits.open(fname, memmap=True, lazy_load_hdus=True) as hdul:
                for ext, hdu in enumerate(hdul):
                    hdr     = hdu.header
                    naxis   = hdr.get('NAXIS', 0)
                    kind    = type(hdu).__name__
                    extname = hdr.get('EXTNAME', 'PRIMARY' if ext == 0 else '')
                    print(f"\n HDU {ext} : {kind} {extname}")

                    if (kind in ('BinTableHDU', 'TableHDU')):
                        print(f"   Table with {hdr.get('NAXIS2', 0)} rows and {hdr.get('TFIELDS', 0)} columns: "
                              + ", ".join(str(hdr.get(f'TTYPE{c}', '')) for c in range(1, hdr.get('TFIELDS', 0)+1)))
                        continue
                    if (naxis == 0):
                        print("   No data")
                        continue

                    shape   = tuple(hdr.get(f'NAXIS{i}', 0) for i in range(naxis, 0, -1))
                    nbytes  = abs(hdr.get('BITPIX', 0)) // 8 * int(np.prod(shape))
                    print(f"   NumPy shape    : {shape}   ({_size(nbytes)} as BITPIX {hdr.get('BITPIX')})")
                    print(f"   Axes (FITS order, 1 = fastest):")
                    for i in range(1, naxis+1):
                        print(f"     {i}  " + _axis_text(hdr, i))

                    info    = [('OBJECT',   'Object'),
                               ('TELESCOP', 'Telescope'),
                               ('INSTRUME', 'Instrument'),
                               ('DATE-OBS', 'Date of obs.'),
                               ('BUNIT',    'Brightness unit'),
                               ('EQUINOX',  'Equinox'),
                               ('RADESYS',  'Frame'),
                               ('RESTFRQ',  'Rest frequency'),
                               ('SPECSYS',  'Spectral frame'),
                               ('ORIGIN',   'Origin')]
                    for key, label in info:
                        if (key in hdr):
                            print(f"   {label:<15s}: {hdr[key]}")

                    if ('BMAJ' in hdr and 'BMIN' in hdr):
                        print(f"   Beam           : {hdr['BMAJ']*3600:.2f} x {hdr['BMIN']*3600:.2f} arcsec, PA {hdr.get('BPA', 0.0):.1f} deg")
                    elif (ext == 0):
                        print("   Beam           : not in header")

        except Exception as err:
            print(f" Could not read the header: {err}")

    for fitsname in fitslist:
        stem    = fitsname
        for sfx in ('.fits', '.FITS', '.fit'):
            if (stem.endswith(sfx)):
                stem = stem[:-len(sfx)]
                break

        #   The cube itself, then its PSF cube (as used by cleansweep / acleansweep)
        _show_file(stem + '.fits', tag="Cube : ", rule="=")
        _show_file(stem + '_psf.fits', tag="PSF  : ", rule="-")

    print("")
    return (0)
#   --------------------------------------------------------------------------------------------------------------------------


def spell_timer(spell, tstart):

    #   Print the time taken by a spell, given its start time from time.perf_counter()

    secs    = time.perf_counter() - tstart
    hh, rem = divmod(secs, 3600)
    mm, ss  = divmod(rem, 60)
    print(f"\n  >>> {spell} took {int(hh):02d}:{int(mm):02d}:{ss:05.2f} (hh:mm:ss) <<<\n")

    return (0)
#   --------------------------------------------------------------------------------------------------------------------------
