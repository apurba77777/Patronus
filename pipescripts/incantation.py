import os,sys
import time
import numpy as np
import yaml as ym
from astropy.io import fits
from cascripts.utils import *
from dynspecripts.transearch import *
from dynspecripts.cubestats import *
from dynspecripts.cubesrch import *
from dynspecripts.plotfns import *

#	---------------------------------------------------------------------------------------------------------
#
#	Incantations for spells and charms  
#                                                   AB  [last updated: 1 July 2026]
#
#   This programme can be used to identify transient events in a time-resolved image cube
#
#   To run this programme, use the following command with a python executor
#
#   incantation.py      --[spell(s)]                //  processing step(s) -- see description below
#                       --infile [param_YAML]       //  YAML file containing input parameters
#                       --pipedir [pipe_directory]   //  Path to the pipeline itself
#
#   Simple & convenient charms          
#                       obliviate   //  Clear existing files 
#                       lumos       //  List Usable Modes On Screen
#                       revelio     //  Reveal configuration parameters
#                       aparecium   //  Reveal the FITS cube header
#
#   Muggle-friendly spells              
#                       getdspec    //  Generate dynamic spectrum at a specific sky position
#                       vestigium   //  Variable Emission Search Through Images, Gauging Intensity Under Multiple timescales
#                                       (clean and search for transients, with time averaging set by TavgFacs)
#
#   Casting options             
#                       ongpu       //  Use the GPU (CuPy) where available, e.g. for the noise map
#
#	--------------------------------------------------------------------------------------------------------


#   Get command line arguments
argus   = incan_args()

print("\n-------------------------------------------------------\n")
print("        Concentrate And Search Transients (CAST) ")
print("\n-------------------------------------------------------\n")

#   Read and complain about input parameters
if (argus.infile is None):
    print(" Missing input YAML file! Please provide one...")
    sys.exit()
else:
    with open(argus.infile+'.yml', 'r') as infl:
        pars = ym.load(infl, Loader=ym.SafeLoader)
        if (argus.revelio):
            print(" Inputs provided -- \n")
            print(ym.dump(pars, sort_keys=False))

#   Make data directories
niffler(pars)

#   List supported modes
if (argus.lumos):  
    incan_spells()


#   --------------------------- Spells   ----------------------------------------------

fitslist   = [ pars['OutDir']+pars['CubeDir']+fname for fname in pars['FitsNames'] ]

#   Show details of the FITS cube
if (argus.aparecium):  
    show_fitscube(fitslist)


#   Clean and search for transients, at the original time resolution and then after time averaging
#   (--cleansweep is a hidden alias of --vestigium)
if (argus.vestigium or argus.cleansweep):      
    tstart      = time.perf_counter()

    tavgraw     = pars.get('TavgFacs')
    if (tavgraw is None or (isinstance(tavgraw, str) and tavgraw.strip() == "")):
        tavgraw = []
    avgfacs     = sorted(set(int(f) for f in np.atleast_1d(tavgraw) if int(f) >= 2))

    print("\n\n *** Searching at the original time resolution"
          + (f", then after averaging by {', '.join(str(f) for f in avgfacs)}" if avgfacs else " only") + " ***\n")

    srchfn      = searchcube_gpu if (argus.ongpu) else searchcube         #   --ongpu: search on the GPU
    cleanfn     = cleancube_gpu if (argus.ongpu) else cleancube           #   --ongpu: clean on the GPU
    allcands    = {}        #   {cube name: array of candidates}, columns as in add_timescale()
    refcands    = {}        #   {cube name: candidates without duplicates}, columns as in refinecands()
    candinfo    = {}        #   {cube name: {candidate row: number of bursts, their S/N, times, widths}}

    for fitsname in fitslist:    
        cubename    = os.path.basename(fitsname)
        scratch     = []        #   scratch files of this cube
        avgscratch  = []        #   scratch files of the current averaged cube

        try:
            #   Read-only memory maps ('denywrite'): the FITS data are only read, never changed
            with fits.open(fitsname+".fits", mode='denywrite') as hdulist, fits.open(fitsname+"_psf.fits", mode='denywrite') as hdulisp:
                tfdata      = hdulist[0].data
                psfdata     = hdulisp[0].data
                hdr         = hdulist[0].header.copy()
                mjdtime     = np.array(hdulist[1].data['MJDSEC'])
                if (avgfacs):
                    dtsec       = hdr['CDELT4']

                #   Keep the working cubes in memory, or in scratch files in the current directory 
                cubeshape   = (tfdata.shape[0], tfdata.shape[2], tfdata.shape[3])
                psfshape    = (psfdata.shape[0], psfdata.shape[2], psfdata.shape[3])
                onscratch   = need_scratch(cubeshape, psfshape, avgfacs, pars, workdir=".")
                scrstem     = f"./{cubename}_scratch" if (onscratch) else None

                #   Channel-averaged native float32 cubes, read a few planes at a time
                cubedata    = alloc_cube(cubeshape, scrstem and scrstem+"_cube.dat", scratch)
                cubepsf     = alloc_cube(psfshape, scrstem and scrstem+"_psf.dat", scratch)
                read_cube(tfdata, cubedata)
                read_cube(psfdata, cubepsf)
            del tfdata, psfdata
            
            print("\n\n ***********************************************")
            print(" Working at the original time resolution...\n")

            print("   Computing noise map...")
            noisestem   = pars['OutDir']+pars['NoiseDir']+cubename      #   noise maps (.npy) and their plots

            nsmap       = mapnoise (cubedata, hdr, argus.pipedir+"/spew/", pars, noisestem, noisestem, tag="_tavg1", ongpu=argus.ongpu)

            print("   Attempting to clean...")
            cleanfn (cubedata, cubepsf, argus.pipedir+"/spew/", nsmap, pars=pars)

            #   Cut-outs around the detections, kept for the candidate plots (in scratch files when the
            #   working cubes are); cutstore[n] holds those of search n
            cutstore    = []
            def keep_cuts (cuts):
                if (onscratch and len(cuts) > 0):
                    stored      = alloc_cube(cuts.shape, f"{scrstem}_cutouts{len(cutstore)}.dat", scratch)
                    stored[:]   = cuts
                    cutstore.append(stored)
                else:
                    cutstore.append(cuts)

            print("   Searching...")
            spikes, cuts    = srchfn (cubedata, argus.pipedir+"/spew/", nsmap, pars=pars)
            candlist    = [ add_timescale(spikes, 1, 0, mjdtime) ]
            keep_cuts(cuts)
            del cuts

            #   After time averaging (TavgFacs values >= 2)
            for tavg in avgfacs:
                for tmov in [0, tavg//2]:
                    print("\n\n ***********************************************")
                    print(f" Time averaging by a factor of {tavg}, sliding by {tmov} \n")

                    tag         = f"_tavg{tavg}_shift{tmov}"
                    avgscratch  = []
                    alloc       = (lambda shape, kind: alloc_cube(shape, f"{scrstem}{tag}_{kind}.dat", avgscratch)) if (onscratch) else None
                    avgcube, avgpsf, avgmjdsec  = timeavg (cubedata, cubepsf, mjdtime, dtsec, tavgfac=tavg, tshift=tmov, alloc=alloc)
                    if (avgcube is None):
                        continue

                    print("   Computing noise map...")
                    nsmap       = mapnoise (avgcube, hdr, argus.pipedir+"/spew/", pars, noisestem, noisestem,
                                            tag=tag, ongpu=argus.ongpu)

                    print("   Attempting to clean...")                
                    cleanfn (avgcube, avgpsf, argus.pipedir+"/spew/", nsmap, pars=pars)

                    print("   Searching...")
                    spikes, cuts    = srchfn (avgcube, argus.pipedir+"/spew/", nsmap, pars=pars)
                    candlist.append( add_timescale(spikes, tavg, tmov, avgmjdsec) )
                    keep_cuts(cuts)
                    del cuts

                    #   Free this averaged cube before making the next one
                    del avgcube, avgpsf
                    free_scratch(avgscratch)

            #   All detections of this cube, from every time resolution, in one list
            allcands[cubename]  = np.vstack(candlist)
            tstep       = float(np.nanmedian(np.diff(mjdtime))) if (len(mjdtime) > 1) else float(hdr.get('CDELT4', 0.0))
            refcands[cubename], candinfo[cubename]  = refinecands (allcands[cubename], pars['RestBeam'], tstep)
            print_candsummary (cubename, allcands[cubename], refcands[cubename], candinfo[cubename])
            save_candidates (refcands[cubename], candinfo[cubename], hdr, pars['OutDir']+pars['CanDir']+cubename)

            #   Reference images of the field, read once (an empty list if there are none)
            refs        = load_refimgs (pars.get('RefDir', ''), pars.get('RefImgs'))
            radesys     = str(hdr.get('RADESYS', 'ICRS')).strip().lower()
            frame       = radesys if radesys in ('icrs', 'fk5', 'fk4') else 'icrs'

            #   Mark the candidates on the reference images (skipped if there are none)
            candra, canddec = cand_radec(refcands[cubename], hdr)
            plot_refimg_cands (candra, canddec, refs, pars['OutDir']+pars['CanDir']+cubename, frame=frame)

            #   One figure per unique candidate: its brightest bursts, and close-ups on the reference images
            cutoffs     = np.cumsum([0] + [len(c) for c in cutstore])
            cutmb       = sum(c.nbytes for c in cutstore) / 1024**2
            print(f"\n   Making candidate plots ({int(cutoffs[-1])} cut-outs, {cutmb:.0f} MB)")
            def getcut (row, cutstore=cutstore, cutoffs=cutoffs, rows=allcands[cubename]):
                n       = int(np.searchsorted(cutoffs, row, side='right') - 1)
                return (cutstore[n][row - cutoffs[n]], int(rows[row, 1]), int(rows[row, 2]))
            plot_candidates (refcands[cubename], candinfo[cubename], getcut, hdr, refs, pars,
                             pars['OutDir']+pars['CanDir']+cubename)
            del refs, cutstore, getcut

        finally:
            #   Remove the scratch files of this cube, also if something went wrong
            cubedata    = cubepsf   = avgcube   = avgpsf    = cutstore  = None
            if (scratch or avgscratch):
                free_scratch(avgscratch)
                free_scratch(scratch)
                print(f"   Scratch files of {cubename} removed")

    spell_timer("vestigium", tstart)

    
#   Search at a specific sky position
if (argus.getdspec):      
    for fitsname in fitslist:
        getdynspec (fitsname, pars=pars)


#   Show patronus
if (argus.expecto_patronum or argus.lumos or argus.revelio):
    patronus_charm (argus)


print("\n----------------------------------------------------------------------------")
print("----------------------------------------------------------------------------")

