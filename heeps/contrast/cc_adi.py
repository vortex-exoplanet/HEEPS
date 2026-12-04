from .background import background
from heeps.util.save2fits import save2fits
from heeps.util.img_processing import crop_cube
from heeps.util.paralang import paralang, field_rotation
from heeps.util.psf_template import psf_template
import multiprocessing as mpro
import vip_hci
import numpy as np
from astropy.io import fits
import os.path
import warnings
from packaging import version

vvip = vip_hci.__version__

def cc_adi(dir_output='output_files', band='L', mode='RAVC', add_bckg=False,
        pscale=5.47, dit=0.3, mag=5, lat=-24.59, dec=-5, app_strehl=0.64, 
        nscreens=None, ndet=None, tag=None, f_oat=None, student_distrib=True, 
        savepsf=False, savebckg=False, starphot=1e11, duration=3600, cpu_count=None,
        cpu_count_vip=1, savefits=False, return_hdr=False, verbose=False, imlib='opencv', **conf):

    """
    This function calculates and draws the contrast curve (5-sigma sensitivity) 
    for a specific set of off-axis PSF and on-axis cube of PSFs,
    using the VIP package to perform ADI post-processing.

    Args:
        dir_output (str):
            path to output fits files and input PSFs (onaxis & offaxis)
        band (str):
            spectral band (e.g. 'L', 'M', 'N1', 'N2')
        mode (str):
            HCI mode: RAVC, CVC, APP, CLC
        add_bckg (bool)
            true means background flux and photon noise are added
        pscale (float):
            pixel scale in mas/pix (e.g. METIS LM=5.47, NQ=6.79)
        dit (float):
            detector integration time in s
        mag (float):
            star magnitude at selected band
        lat (float):
            telescope latitude in deg (Armazones=-24.59 ,Paranal -24.63)
        dec (float):
            star declination in deg (e.g. 51 Eri -2.47)
        app_strehl (float):
            APP Strehl ratio
        nscreens (int):
            number of screens of PSF cube taken into account, default to None for full cube
        ndet (int):
            size of the screens at the detector, default to None for full size
        tag (str):
            tag added to the saved filename
        f_oat (str):
            path to off-axis transmission file, default to None
        student_distrib (bool):
            true if using a Student's t-distribution sensitivity, else Gaussian
        savepsf (bool):
            true if ADI psf is saved in a fits file
        savefits (bool):
            true if ADI contrast curve is saved in a fits file
        return_hdr (bool):
            true to also return the provenance header dict as a third return
            value, i.e. (sep, adi, hdr). Useful when the caller saves the
            curve itself (savefits=False, e.g. to control the filename) but
            still wants the header in the saved fits file.
        savebckg (bool):
            true if PSF cubes with background and photon noise are saved as fits files
        starphot (float):
            normalization factor for aperture photometry with VIP
        cpu_count (int):
            number of CPU cores to use, 'None' means use maximum number of cores
        cpu_count_vip (int):
            number of CPU cores to use for VIP, 'None' means use maximum number of cores.
            Default : 1


    Return:
        sep (float ndarray):
            angular separation in arcsec
        adi (float ndarray):
            ADI 5-sigma sensitivity (contrast)
    """

    # load PSFs: on-axis (star) and off-axis (planet)
    tag = '' if tag is None else '%s_'%tag
    loadname = os.path.join(dir_output, '%s%s_PSF_%s_%s.fits'%(tag,'%s', band, mode))
    psf_OFF, header_OFF = fits.getdata(loadname%'offaxis', header=True)
    psf_ON, header_ON = fits.getdata(loadname%'onaxis', header=True)
    assert psf_ON.ndim == 3, "on-axis PSF cube must be 3-dimensional"
    assert psf_OFF.ndim == 2, "off-axis PSF frame must be 2-dimensional"
    # cut/crop cube
    if nscreens is not None:
        psf_ON = psf_ON[:nscreens]
    if ndet is not None:
        # Use cpu_count directly; crop_cube skips multiprocessing when already
        # the right size, and uses cpu_count=1 serial path when cpu_count=1
        # (avoids spawning unnecessary workers that inflate memory usage on HPC)
        psf_ON = crop_cube(psf_ON, ndet, cpu_count=cpu_count)
    if verbose is True:
        print('Apply ADI technique: add_bckg=%s'%add_bckg)
        print('\u203e'*20)
        print('   mode=%s, band=%s, pscale=%s mas'%(mode, band, pscale))
        print('   ncube=%s, ndet=%s, duration=%s s'%(psf_ON.shape[0], psf_ON.shape[1], duration))
    # add background and photon noise: include star flux and HCI mode transmission
    if add_bckg is True:
        conf.update(mode=mode, dit=dit, mag=mag)
        psf_ON, psf_OFF, det_entries = background(psf_ON, psf_OFF,
                                                  header=header_ON,
                                                  verbose=True,
                                                  return_det_flux=True,
                                                  **conf)
        if savebckg is True:
            header_ON.update(det_entries)
            header_OFF.update(det_entries)
            savename = os.path.join(dir_output, '%s%s_PSF_bckg1_%s_%s.fits'%(tag, '%s', band, mode))
            fits.writeto(savename%'onaxis', psf_ON, header=header_ON, overwrite=True)
            fits.writeto(savename%'offaxis', psf_OFF, header=header_OFF, overwrite=True)
            if verbose is True:
                print('   saved background on-axis PSFs  : %s'%os.path.basename(savename%'onaxis'))
                print('   saved background off-axis PSFs : %s'%os.path.basename(savename%'offaxis'))
    # apply APP Strehl to off-axis PSF (which otherwise would be too nice and optimistic to inject planets)
    if 'APP' in mode:
        psf_OFF *= app_strehl
    # parallactic angle in deg
    pa = paralang(psf_ON.shape[0], dec, lat, duration=duration)
    # get off-axis transmission
    if 'VC' in mode and f_oat is not None:
        OAT = fits.getdata(f_oat)
        if version.parse(vvip) < version.parse("1.3.0"):
            OAT = (OAT[1], OAT[0])
        else:
            pass
        if verbose is True:
            print("   load vortex off-axis transmission from '%s'"%os.path.basename(f_oat))
    else:
        OAT = None
    # aperture photometry of an off-axis PSF template, used to scale the contrast
    psf_OFF_crop, fwhm, ap_flux = psf_template(psf_OFF)
    # normalize to starphot (for VIP)
    if starphot is None:
        starphot = ap_flux
    else:
        # scale the PSFs to the starphot value (for VIP) -- this is an arbitrary scaling
        # to avoid numerical issues in the VIP contrast curve calculation
        # NB: PSF were saved before with the correct photometry
        psf_ON *= starphot/ap_flux
        psf_OFF_crop *= starphot/ap_flux
    # VIP post-processing algorithm
    if cpu_count_vip == None:
        cpu_count_vip = mpro.cpu_count()
    algo_dict = dict(nproc=cpu_count_vip)
    if version.parse(vvip) <= version.parse("1.0.3"):
        algo = vip_hci.medsub.median_sub
    else:
        algo = vip_hci.psfsub.median_sub    
    # contrast curve after post-processing (pscale in arcsec)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # for AstropyDeprecationWarning
        cc_pp = vip_hci.metrics.contrast_curve(psf_ON, pa, psf_OFF_crop,
                fwhm, pscale/1e3, starphot, algo=algo, nbranch=1, sigma=5,
                debug=False, plot=False, transmission=OAT, imlib=imlib,
                verbose=verbose, **algo_dict)
        if verbose is True:
            print('')
    # angular separations (in arcsec)
    sep = cc_pp.loc[:,'distance_arcsec'].values
    # sensitivities (Student's or Gaussian distribution)
    distrib = 'sensitivity_student' if student_distrib == True else 'sensitivity_gaussian'
    adi = cc_pp.loc[:,distrib].values
    # filename for fitsfiles
    if add_bckg is True:
        name = 'adi_bckg%s_mag%s'%(int(add_bckg), mag)
    else:
        name = 'adi_bckg%s'%int(add_bckg)
    # tag
    # tag = '_%s'%tag.replace('/', '_') if tag != None else ''
    tag = '' if tag == None or tag == '' else '_%s'%tag.replace('/', '_')
    # provenance header for output fits files
    hdr = {
        'BAND':    band,
        'MODE':    mode,
        'PSCAL':   pscale,
        'DIT':     dit,
        'PSFON':   os.path.abspath(loadname % 'onaxis'),
        'PSFOFF':  os.path.abspath(loadname % 'offaxis'),
        'DEC':     dec,
        'LAT':     lat,
        'DURAT':   duration,
        'PA_MIN':  float(np.unwrap(pa, period=360).min()),
        'PA_MAX':  float(np.unwrap(pa, period=360).max()),
        'PA_ROT':  float(field_rotation(pa)),
        'FWHM_PX': float(fwhm),
        'FWHM_AS': float(fwhm * pscale / 1e3),
        'STARPH':  float(starphot),
        'SIGMA':   5,
        'NBRANCH': 1,
        'IMLIB':   imlib,
        'NPROC':   cpu_count_vip,
        'STUDNT':  bool(student_distrib),
        'ADD_BCK': bool(add_bckg),
        'MAG':     mag,
        'APPSTR':  app_strehl,
        'NSCRNS':  psf_ON.shape[0],
        'NDET':    psf_ON.shape[1],
        'FOAT':    f_oat if f_oat is not None else '',
    }
    # save contrast curves as fits file
    if savefits == True:
        save2fits(np.array([sep, adi]), 'cc_%s%s%s'%(name, '_%s_%s', tag),
            dir_output=dir_output, band=band, mode=mode, header=hdr)
    # psf after post-processing
    if savepsf is True:
        _, _, psf_pp = algo(psf_ON, pa, full_output=True, verbose=False, imlib=imlib)
        save2fits(psf_pp, 'psf_%s%s%s'%(name, '_%s_%s', tag), 
            dir_output=dir_output, band=band, mode=mode, header=hdr)

    if return_hdr:
        return sep, adi, hdr
    return sep, adi