import os,sys
import time
import argparse as ap
import yaml as ym
from cascripts.utils import *
import copy
from dynspecripts.transearch import *
from dynspecripts.cubestats import *
from dynspecripts.cubesrch import *
from dynspecripts.plotfns import *

#	---------------------------------------------------------------------------------------------------------
#
#	Incatations for spells and charms  
#                                                   AB  [last updated: 1 July 2026]
#
#   This programme can be used to identify transient events in a time-resolved image cube
#
#   To run this programme, use the following command with a python executor
#
#   incantation.py      --[spell(s)]                //  processing step(s) -- see description below
#                       --infile [param_YAML]       //  YAML file containing input parameters
#                       --pipedir [pipe_direcory]   //  Path to the pipeline itself
#
#   Simple & convenient charms          
#                       obliviate   //  Clear existing files 
#                       lumos       //  List Usable Modes On Screen
#                       revelio     //  Reveal configuration parameters
#                       aparecium   //  Reveal the FITS cube header
#
#   Muggle-friendly spells              
#                       getdspec    //  Generate dynamic spectrum at a specific sky position
#                       cleansweep  //  Clean and search for transients, with time averaging set by TavgFacs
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
if (argus.infile == None):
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


#   Clean and search for transients, at the original time resolution and/or after time averaging
if (argus.cleansweep):      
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

    for fitsname in fitslist:    
        with fits.open(fitsname+".fits") as hdulist, fits.open(fitsname+"_psf.fits") as hdulisp:
            tfdata      = hdulist[0].data
            psfdata     = hdulisp[0].data
            if (tfdata.shape[1] > 1):
                cubedata    = np.nanmean(tfdata, axis=1)
                cubepsf     = np.nanmean(psfdata, axis=1)
            else:
                #   Native float32 copies (FITS data are big-endian), so that cleaning in place reaches them
                cubedata    = np.array(tfdata[:,0], dtype='float32')
                cubepsf     = np.array(psfdata[:,0], dtype='float32')
            hdr         = hdulist[0].header.copy()
            mjdtime     = np.array(hdulist[1].data['MJDSEC'])
            if (avgfacs):
                dtsec       = hdulist[0].header['CDELT4']
        del tfdata, psfdata

        print("\n\n ***********************************************")
        print(" Working at the original time resolution...\n")

        print("   Computing noise map...")
        noisestem   = pars['OutDir']+pars['NoiseDir']+os.path.basename(fitsname)      #   noise maps (.npy) and their plots

        nsmap       = mapnoise (cubedata, hdr, argus.pipedir+"/spew/", pars, noisestem, noisestem, tag="_tavg1", ongpu=argus.ongpu)

        candname    = pars['OutDir']+pars['CanDir']+os.path.basename(fitsname)
        print("   Attempting to clean...")
        cleanfn (cubedata, cubepsf, argus.pipedir+"/spew/", nsmap, pars=pars)

        print("   Searching...")
        spikes      = srchfn (cubedata, argus.pipedir+"/spew/", nsmap, pars=pars, candname=candname)
        candlist    = [ add_timescale(spikes, 1, 0, mjdtime) ]

        #   After time averaging (TavgFacs values >= 2)
        for tavg in avgfacs:
            for tmov in [0, tavg//2]:
                print("\n\n ***********************************************")
                print(f" Time averaging by a factor of {tavg}, sliding by {tmov} \n")

                avgcube, avgpsf, avgmjdsec  = timeavg (cubedata, cubepsf, mjdtime, dtsec, tavgfac=tavg, tshift=tmov, pars=None)
                if (avgcube is None):
                    continue

                print("   Computing noise map...")
                candname    = pars['OutDir']+pars['CanDir']+os.path.basename(fitsname)+f"_tavg{tavg}_shift{tmov}"
                nsmap       = mapnoise (avgcube, hdr, argus.pipedir+"/spew/", pars, noisestem, noisestem,
                                        tag=f"_tavg{tavg}_shift{tmov}", ongpu=argus.ongpu)

                print("   Attempting to clean...")                
                cleanfn (avgcube, avgpsf, argus.pipedir+"/spew/", nsmap, pars=pars)

                print("   Searching...")
                spikes      = srchfn (avgcube, argus.pipedir+"/spew/", nsmap, pars=pars, candname=candname)
                candlist.append( add_timescale(spikes, tavg, tmov, avgmjdsec) )

        #   All detections of this cube, from every time resolution, in one list
        allcands[os.path.basename(fitsname)]    = np.vstack(candlist)
        print_candsummary (os.path.basename(fitsname), allcands[os.path.basename(fitsname)])

    spell_timer("cleansweep", tstart)

    
#   Search at a specific sky position
if (argus.getdspec):      
    fitslist   = [ pars['OutDir']+pars['CubeDir']+fname for fname in pars['FitsNames'] ]
    for fitsname in fitslist:
        getdynspec (fitsname, pars=pars)


#   Show patronus
if (argus.expecto_patronum or argus.lumos or argus.revelio):
    patronus_charm (argus)


print("\n----------------------------------------------------------------------------")
print("----------------------------------------------------------------------------")

