import os,sys
import time
import argparse as ap
import yaml as ym
from cascripts.utils import *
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
#                       mapnoise    //  Generate spatial map of noise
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


#   Generate a spatial map of noise
if (argus.mapnoise):      
    tstart      = time.perf_counter()
    noisefn     = noisemap_gpu if (argus.ongpu) else noisemap
    print(f"Noise maps will be computed on the {'GPU' if (argus.ongpu) else 'CPU'}")
    
    for fitsname in fitslist:
        # tfdata      = fits.getdata(fitsname+".fits", ext=0)
        # cubedata    = np.transpose(np.nanmean(tfdata, axis=1), axes=(2,1,0))
        # nsmap       = noisemap (cubedata, argus.pipedir+"/spew/", pars=pars)
        # np.save(fitsname+'_noisemap.npy', nsmap)
        
        with fits.open(fitsname+".fits") as tfdhu:
            tfdata      = tfdhu[0].data
            spatpix     = (tfdata.shape[2], tfdata.shape[3])
            spatnoise   = np.zeros((tfdata.shape[3], tfdata.shape[2]), dtype='float32')
            subpix      = 1 + (np.array(spatpix) // pars['SubIms'])
            print(f"Spatial size {spatpix}")
            print(f"Dividing in {pars['SubIms']} sub-images of {subpix}")

            for sx in range (0, pars['SubIms']):
                xstart = sx * subpix[0]
                xstop  = min(xstart + subpix[0], spatpix[0])
                for sy in range (0, pars['SubIms']):
                    ystart = sy * subpix[1]
                    ystop  = min(ystart + subpix[1], spatpix[1])
                    print(xstart,xstop,ystart,ystop)
                    tfcrop      = tfdata[:, :, xstart:xstop, ystart:ystop]
                    cubedata    = np.transpose(np.nanmean(tfcrop, axis=1), axes=(2,1,0))
                    nsmap       = noisefn (cubedata, argus.pipedir+"/spew/", pars=pars)
                    spatnoise[ystart:ystop, xstart:xstop]   = nsmap
                    del nsmap
                    del cubedata

            np.save(fitsname+'_noisemap.npy', spatnoise)

            plotname    = pars['OutDir']+pars['PlotDir']+os.path.basename(fitsname)+'_noisemap.png'
            plot_noisemap(spatnoise, tfdhu[0].header, plotname)
            plot_noisehist(spatnoise, pars['OutDir']+pars['PlotDir']+os.path.basename(fitsname)+'_noisehist.png')

    spell_timer("mapnoise", tstart)



#   Clean and search for transients, at the original time resolution and/or after time averaging
if (argus.cleansweep):      
    tstart      = time.perf_counter()

    tavgfacs    = np.atleast_1d(pars.get('TavgFacs', [1])).astype(int)
    noavg       = bool(np.any(tavgfacs <= 1))
    avgfacs     = sorted(set(int(f) for f in tavgfacs if f >= 2))
    print(f"Searching {'at the original time resolution' if noavg else ''}"
          f"{' and ' if (noavg and avgfacs) else ''}"
          f"{'after averaging by '+', '.join(str(f) for f in avgfacs) if avgfacs else ''}")

    for fitsname in fitslist:    
        with fits.open(fitsname+".fits") as hdulist, fits.open(fitsname+"_psf.fits") as hdulisp:
            tfdata      = hdulist[0].data
            psfdata     = hdulisp[0].data
            if (tfdata.shape[1] > 1):
                cubedata    = np.nanmean(tfdata, axis=1)
                cubepsf     = np.nanmean(psfdata, axis=1)
            else:
                cubedata    = np.array(tfdata[:,0], dtype='float32')
                cubepsf     = np.array(psfdata[:,0], dtype='float32')
            if (avgfacs):
                mjdtime     = np.array(hdulist[1].data['MJDSEC'])
                dtsec       = hdulist[0].header['CDELT4']
        del tfdata, psfdata

        #   Original time resolution (TavgFacs contains 0 or 1)
        if (noavg):
            print("Attempting to clean cube at the original time resolution...")
            nsmap       = np.load(fitsname+'_noisemap.npy')
            candname    = pars['OutDir']+pars['CanDir']+os.path.basename(fitsname)
            #   cleancube cleans a copy here, so cubedata stays unchanged for the averaged searches
            cleaned     = cleancube (np.array(cubedata), cubepsf, argus.pipedir+"/spew/", nsmap, pars=pars)
            searchcube (cleaned, argus.pipedir+"/spew/", nsmap, pars=pars, candname=candname)
            del cleaned

        #   After time averaging (TavgFacs values >= 2)
        for tavg in avgfacs:
            print(f"Time averaging by a factor of {tavg}")
            nsmap       = np.load(fitsname+'_noisemap.npy') / np.sqrt(float(tavg))
            for tmov in [0, tavg//2]:
                avgcube, avgpsf, avgmjdsec  = timeavg (cubedata, cubepsf, mjdtime, dtsec, tavgfac=tavg, tshift=tmov, pars=None)
                candname    = pars['OutDir']+pars['CanDir']+os.path.basename(fitsname)+f"_tavg{tavg}_shift{tmov}"
                avgcube     = cleancube (avgcube, avgpsf, argus.pipedir+"/spew/", nsmap, pars=pars)
                searchcube (avgcube, argus.pipedir+"/spew/", nsmap, pars=pars, candname=candname)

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

