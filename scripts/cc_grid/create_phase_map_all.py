from heeps.util.multiCPU import multiCPU
from heeps.util.freq_decomp import fit_zer, remove_zernike
from heeps.util.img_processing import resize_cube
import numpy as np
import os
from astropy.io import fits
from copy import deepcopy
import proper
import gc

# Temporal sampling of the SCAO phase cubes [s]
# Used to convert NCPA loop frequency [Hz] → frame-decimation factor
PHASE_SCREEN_DIT = 0.1   # s  (i.e. 10 Hz cubes)


class PhaseCubeGenerator():
    """
    Build and write a combined NCPA+SCAO+WV phase cube to a FITS file.

    All selection logic (filenames, noise levels, loop parameters) is resolved
    upstream by Sacred and passed in via the config dict.  This class is
    responsible only for the numerical assembly and caching of intermediate
    products (Zernike polynomial fits).

    Typical usage (from Sacred run_simulation)::

        sigLF     = get_wfe_tip_tilt(band)
        sigHF     = get_wfe_higher_order(band, magnitude, mode, ncpa_freq)
        generator = PhaseCubeGenerator(_config)
        generator.run(sigLF, sigHF)
    """

    # RMS of the reference SCAO phase screen used for WV normalisation [nm]
    # (see temporal_rms_matisse.ipynb)
    TEMPORAL_RMS_REF = 8814.1

    def __init__(self, config):
        """
        Parameters
        ----------
        config : dict
            Sacred ``_config`` dictionary.  Required keys (all provided by
            ``derived_config`` in the Sacred experiment):
            ``f_scao``, ``f_wv``, ``f_cbw``, ``f_pupil``, ``f_phase``,
            ``band``, ``npupil``, ``wv_rms``, ``ncpa_freq``,
            ``ncpa`` (sub-dict with keys ``lag``, ``nmodes``, ``gain_I``).
        """
        # Input / output filenames
        dir_inputs = config['dir_input'] + '/'
        self.scao_filename  = dir_inputs + config['f_scao']
        self.wv_filename    = dir_inputs + config['f_wv']
        self.cbw_filename   = dir_inputs + config['f_cbw']
        self.pup_filename   = dir_inputs + config['f_pupil']
        self.phase_filename = dir_inputs + config['f_phase']

        # Scalar parameters from config
        self.band     = config['band']
        self.npupil   = config['npupil']
        self.wv_rms   = config['wv_rms']
        # Optional provenance keys (present in the Sacred grid configs); recorded
        # in the output header when available.
        self.seeing   = config.get('seeing')
        self.scao_K   = config.get('scao_K')

        # NCPA closed-loop parameters (from ncpa ingredient)
        # nzern = number of ALF-corrected higher-order modes (excludes piston, tip, tilt)
        # total Zernike array size = 3 + nzern  (index 0=piston, 1-2=tip-tilt, 3…=HO)
        self.nzern    = config['ncpa']['nmodes']
        self.lag      = config['ncpa']['lag']
        self.gain_I   = config['ncpa']['gain_I']

        # Frame-decimation factors: how many phase-screen frames per correction step.
        # Phase screens are sampled at PHASE_SCREEN_DIT; ncpa_freq is the loop rate.
        # Both tip-tilt (LF) and higher-order (HF) use the same NCPA frequency here;
        # extend with a separate key if they need to differ.
        self.ncpa_freq = config['ncpa_freq']
        # n_decim is only used by the closed-loop correction; tolerate
        # ncpa_freq=None (normal imaging: no NCPA loop) so that the same class
        # can build the plain scao+wv+cbw sum via run(..., apply_correction=False).
        self.n_decim   = (max(1, round(1.0 / (PHASE_SCREEN_DIT * self.ncpa_freq)))
                          if self.ncpa_freq is not None else 1)

        self.cpu_count=config['cpu_count']

    # ------------------------------------------------------------------
    def run(self, sigLF, sigHF, apply_correction=True, add_wv=True, add_cbw=True):
        """
        Build the combined phase cube and write it to ``self.phase_filename``.

        If the output file already exists it is left untouched (cache hit).

        Parameters
        ----------
        sigLF : float
            Tip-tilt sensor noise [nm rms]  (from ``get_wfe_tip_tilt``).
        sigHF : float
            Higher-order sensor noise [nm rms]  (from ``get_wfe_higher_order``).

        Returns
        -------
        str
            Path of the (new or existing) output FITS file.
        """
        # sigLF and sigHF need to be in units of meter rms for load_zpols_integ
        sigLF *= 1e-9
        sigHF *= 1e-9
        if os.path.isfile(self.phase_filename):
            print('file already exists: ' + self.phase_filename)
            return self.phase_filename

        print('write to ' + self.phase_filename)
        pup, ncpa = self.build_all_phase(add_wv, add_cbw)
        if apply_correction is False:
            hdr = self._build_fits_header(sigLF, sigHF, apply_correction=False)
            fits.writeto(self.phase_filename, ncpa, hdr)
            return self.phase_filename

        zpols_integ = self.load_zpols_integ(pup, ncpa, sigLF, sigHF)

        wf = proper.prop_begin(1, 1, self.npupil, 1)  # initial wavefront

        print(f'[DEBUG] {pup.shape}, {ncpa.shape}, {len(zpols_integ)}')

        _, HSF = multiCPU(remove_zernike, multi_out=True, verbose=True,
            posargs=[deepcopy(wf), pup],
            posvars=[ncpa, zpols_integ],
            cpu_count=self.cpu_count,
            reuse_pool=False)

        # Free inputs before np.float32(HSF) possibly allocates another full cube
        del ncpa, zpols_integ, pup, wf
        gc.collect()

        hdr = self._build_fits_header(sigLF, sigHF, apply_correction=True)
        fits.writeto(self.phase_filename, np.float32(HSF), hdr)

        return self.phase_filename


    # ------------------------------------------------------------------
    def build_all_phase(self, add_wv=True, add_cbw=True):
        """
        Load and combine SCAO, water-vapour, and CBW-NCPA phase cubes.

        The WV cube is scaled so that its temporal RMS matches ``self.wv_rms``
        (the value from the Sacred config).

        Memory layout
        -------------
        All cubes are kept as float32 throughout.  Intermediate terms are added
        in-place (``ncpa +=``) and deleted immediately after use, so that at most
        two cube-sized arrays (``ncpa`` + one term being applied) are alive at the
        same time.  For L-band (36000 × 285² frames) this limits peak RAM to
        ~25 GB, versus ~140 GB if all arrays were kept alive simultaneously as
        float64 (which the previous implementation did due to implicit Python-float
        upcast in ``wv_unscaled * scalar_float64``).

        Returns
        -------
        pup : ndarray
            Binary pupil mask (values 0 or 1).
        ncpa : ndarray, float32
            Combined phase cube [same units as input FITS files].
        """
        # Load SCAO cube and immediately take ownership as a writable float32 array.
        # np.array(..., dtype=np.float32) copies the data (freeing the mmap handle),
        # after which we can del the original reference and use += in place.
        # This avoids keeping 6 large arrays alive simultaneously (which would
        # require ~6 × cube_size RAM for L-band: scao + wv_unscaled + cbw + wv +
        # two temporaries from the chained addition = ~140 GB for L-band).
        ncpa = np.array(fits.getdata(self.scao_filename), dtype=np.float32)

        if add_wv:
            # np.array(..., dtype=np.float32) always allocates a fresh float32
            # array regardless of the FITS file's native type, which lets us
            # immediately release the mmap handle and then scale in-place.
            # Peak memory here = ncpa (11.7 GB L-band) + wv_f32 (11.7 GB) = ~23 GB.
            wv_f32 = np.array(fits.getdata(self.wv_filename), dtype=np.float32)
            # Cast scale to float32 to prevent numpy from upcasting wv_f32 to float64.
            scale = np.float32(self.wv_rms / self.TEMPORAL_RMS_REF)
            wv_f32 *= scale   # in-place: no extra allocation
            ncpa += wv_f32    # in-place: no extra allocation
            del wv_f32

        if add_cbw:
            cbw = np.array(fits.getdata(self.cbw_filename), dtype=np.float32)
            if cbw.shape[0] > ncpa.shape[0]:
                nframes = cbw.shape[0] - ncpa.shape[0]
                print(f'Warning: trimming cbw ncpa by {nframes} frames')
                cbw = cbw[:-nframes]
            if cbw.shape[0] < ncpa.shape[0]:
                print(f'Warning: cbw ncpa has only {cbw.shape[0]} frames')
                nrepeat = ncpa.shape[0] // cbw.shape[0]
                print(f'     repeating {nrepeat} times')
                cbw = np.repeat(cbw, repeats=nrepeat, axis=0)
            ncpa += cbw
            del cbw

        gc.collect()

        pup = fits.getdata(self.pup_filename)
        pup[pup <= 0.5] = 0

        return pup, ncpa


    # ------------------------------------------------------------------
    def _build_fits_header(self, sigLF, sigHF, apply_correction=True):
        """
        Build a FITS header recording the key simulation parameters.

        Parameters
        ----------
        sigLF : float
            Tip-tilt sensor noise (converted to [m rms] in ``run``).
        sigHF : float
            Higher-order sensor noise (converted to [m rms] in ``run``).
        apply_correction : bool
            Whether the closed-loop NCPA correction was applied.  When False,
            correction-specific keys are omitted and ``CORRECTED`` is set to
            False so the header does not imply a correction was applied.
        """
        hdr = fits.Header()
        entries = {
            'BAND':     (self.band,                          'observing band'),
            'NPUPIL':   (self.npupil,                        'pupil grid size [pix]'),
            'SEEING':   (self.seeing,                        'seeing percentile'),
            'SCAO_K':   (self.scao_K,                        'SCAO K-mag of the residuals cube'),
            'WVRMS':    (self.wv_rms,                        'water-vapour OPD rms [nm]'),
            'WVRMSREF': (self.TEMPORAL_RMS_REF,              'ref. temporal rms for WV scaling [nm]'),
            'CORRECTED': (bool(apply_correction),             'closed-loop NCPA correction applied'),
            'F_SCAO':   (os.path.basename(self.scao_filename), 'SCAO phase cube filename'),
            'F_WV':     (os.path.basename(self.wv_filename),   'water-vapour phase cube filename'),
            'F_CBW':    (os.path.basename(self.cbw_filename),  'CBW NCPA phase cube filename'),
        }
        if apply_correction:
            entries.update({
                'NZERN':    (self.nzern,                        'ALF HO Zernike modes (no piston/tip/tilt)'),
                'LAG':      (self.lag,                          'NCPA loop lag [frames]'),
                'GAIN_I':   (self.gain_I,                       'integrator gain'),
                'NCPAFREQ': (self.ncpa_freq,                    'NCPA loop frequency [Hz]'),
                'NDECIM':   (self.n_decim,                      'decim. factor (phase frames per corr step)'),
                'SIGLF':    (np.round(sigLF*1e9, decimals=1),   'tip-tilt sensor noise [nm rms]'),
                'SIGHF':    (np.round(sigHF*1e9, decimals=1),   'higher-order sensor noise [nm rms]'),
            })
        for key, (value, comment) in entries.items():
            hdr.set(key, value, comment)
        return hdr


    # ------------------------------------------------------------------
    def load_zpols(self, pup, ncpa):
        """
        Fit Zernike modes to every frame of the NCPA cube.

        Results are cached to a sidecar ``.fits`` file next to
        ``self.phase_filename`` so that repeated runs are fast.

        Parameters
        ----------
        pup : ndarray
            Binary pupil mask.
        ncpa : ndarray
            Combined phase cube.

        Returns
        -------
        zpols : ndarray, shape (nframes, nzern)
        """
        zpols_name = (self.phase_filename.replace('.fits', '')
                      + f'_zpols_{self.nzern}.fits')

        if os.path.isfile(zpols_name):
            print('    getdata ' + zpols_name)
            return fits.getdata(zpols_name)

        print('    writeto ' + zpols_name)
        zpols = multiCPU(fit_zer,
                         posargs=[pup, self.npupil / 2, 3 + self.nzern],
                         posvars=[ncpa],
                         case='get zpols',
                         cpu_count=self.cpu_count,
                         reuse_pool=False)
        fits.writeto(zpols_name, np.float32(zpols))
        return zpols


    # ------------------------------------------------------------------
    def load_zpols_integ(self, pup, ncpa, sigLF, sigHF):
        """
        Emulate a focal-plane closed-loop NCPA correction with an integrator.

        The correction is applied separately for tip-tilt (modes 1-2) and
        higher-order modes (3 … nzern-1) using the same frame-decimation factor
        ``self.n_decim`` and lag ``self.lag``.  Sensor noise is injected as
        zero-mean Gaussian noise with standard deviations ``sigLF`` and ``sigHF``.

        Results are cached to a sidecar ``.fits`` file.

        Parameters
        ----------
        pup   : ndarray  – binary pupil mask
        ncpa  : ndarray  – combined phase cube
        sigLF : float    – tip-tilt sensor noise [m rms]
        sigHF : float    – higher-order sensor noise [m rms]

        Returns
        -------
        zpols_integ : ndarray, shape (nframes, nzern)
        """
        nLF = nHF = self.n_decim
        zpols_integ_name = (
            self.phase_filename.replace('.fits', '')
            + f'_zpols_{self.nzern}_nLF_{nLF}_nHF_{nHF}'
            + f'_G_{self.gain_I}_lag_{self.lag}'
            + f'_sigLF_{sigLF*1e9:.0f}_sigHF_{sigHF*1e9:.0f}.fits'
        )

        if os.path.isfile(zpols_integ_name):
            print('  getdata ' + zpols_integ_name)
            return fits.getdata(zpols_integ_name)

        print('  write to ' + zpols_integ_name)
        zpols       = self.load_zpols(pup, ncpa)
        zpols_integ = np.zeros(zpols.shape)
        nframes     = len(zpols)

        # Piston: pass through uncorrected
        zpols_integ[:, 0] = zpols[:, 0]

        # Closed-loop correction: tip-tilt (modes 1-2) and higher order (3…3+nzern-1)
        for m, freq, sig in zip(
                [range(1, 3), range(3, 3 + self.nzern)],
                [nLF,         nHF],
                [sigLF,       sigHF]):
            for n in range(freq + self.lag, nframes, freq):
                error = (
                    np.mean(zpols[n-freq-self.lag : n-self.lag, m]
                            - zpols_integ[n-freq-self.lag : n-self.lag, m], axis=0)
                    + np.random.normal(0, sig, (1, len(m)))
                )
                zpols_integ[n : n+freq, m] = zpols_integ[n-1, m] + self.gain_I * error

        fits.writeto(zpols_integ_name, np.float32(zpols_integ))
        return zpols_integ




if __name__=='__main__':
    '''
        Non-portable user-specific standalone application
    '''
    # ================================================================
    # Original single-cube script (commented out)
    # ================================================================
    # HOMEDIR = os.environ["HOME"] + '/'
    # PHASE_DIR  = 'wavefront/dfull/2026_grid/'
    # WV_DIR     = 'wavefront/wv/2026_grid/'
    # _ncpa_dir   = 'wavefront/cbw/20260127/ncpa/'
    #
    # seeing='Q2'
    # npupil=119
    # scao_K=6
    # band='N2'
    # WV_TABLE = {
    #     'L':  {'Q1': 14,  'Q2': 21,  'Q3': 29,  'Q4':  40, 'median':  24},
    #     'M':  {'Q1': 42,  'Q2': 60,  'Q3': 83,  'Q4': 115, 'median':  71},
    #     'N1': {'Q1': 79,  'Q2': 114, 'Q3': 158, 'Q4': 220, 'median': 136},
    #     'N2': {'Q1': 178, 'Q2': 257, 'Q3': 356, 'Q4': 495, 'median': 305},
    # }
    # CBW_FILENAMES = {
    #     'L':  _ncpa_dir + 'L_rep_1.fits',
    #     'M':  _ncpa_dir + 'M_rep_1.fits',
    #     'N1': _ncpa_dir + 'N1_rep_1.fits',
    #     'N2': _ncpa_dir + 'N2_rep_1.fits',
    # }
    #
    # config={'dir_input': HOMEDIR+'heeps_metis/'+'input_files',
    #         'f_scao': (PHASE_DIR + f'cube_Dfull_2026_{seeing}_3600_100ms'
    #                     + f'_Kmag{scao_K}_0piston_meters_scao_only_{npupil}.fits'),
    #         'f_cbw': CBW_FILENAMES[band],
    #         'f_pupil':PHASE_DIR + f'mask4heeps_Telescope_Pupil_{npupil}.fits',
    #         'f_phase':(PHASE_DIR + f'cube_Dfull_2026_{seeing}_3600_100ms'
    #                     + f'_Kmag{scao_K}_{band}_scao+cbw2022_no_noise_lag0_gain1_{npupil}.fits'),
    #         'f_wv': (WV_DIR     + f'cube_WV_20260225_3600_100ms_'
    #                     + f'Kmag2_0piston_meters_scao_only_{npupil}.fits'),
    #         'band': band,
    #         'npupil': npupil,
    #         'wv_rms': WV_TABLE[band][seeing],
    #         'ncpa':{'nmodes':20, 'lag':0, 'gain_I':1},
    #         'ncpa_freq':10,
    #         'cpu_count':12}
    #
    # gen = PhaseCubeGenerator(config)
    # gen.run(0, 0, apply_correction=True, add_wv=False, add_cbw=True)
       
        
    ## -------------------------
    ## --- WTT check Sept 2026 --
    # HOMEDIR = os.environ["HOME"] + '/'
    # PHASE_DIR  = 'wavefront/dfull/wtt_check/'
    # WV_DIR     = 'wavefront/wv/2026_grid/'
    # _ncpa_dir   = 'wavefront/cbw/20260127/ncpa/'

    # seeing='Q2'
    # npupil=285
    # scao_K=6
    # band='L'
    # WV_TABLE = {
    #     'L':  {'Q1': 14,  'Q2': 21,  'Q3': 29,  'Q4':  40, 'median':  24},
    #     'M':  {'Q1': 42,  'Q2': 60,  'Q3': 83,  'Q4': 115, 'median':  71},
    #     'N1': {'Q1': 79,  'Q2': 114, 'Q3': 158, 'Q4': 220, 'median': 136},
    #     'N2': {'Q1': 178, 'Q2': 257, 'Q3': 356, 'Q4': 495, 'median': 305},
    # }
    # CBW_FILENAMES = {
    #     'L':  _ncpa_dir + 'L_rep_1.fits',
    #     'M':  _ncpa_dir + 'M_rep_1.fits',
    #     'N1': _ncpa_dir + 'N1_rep_1.fits',
    #     'N2': _ncpa_dir + 'N2_rep_1.fits',
    # }

    # config={'dir_input': HOMEDIR+'heeps_metis/'+'input_files',
    #         'f_scao': (PHASE_DIR + f'cube_Dfull_WTT_2026_{seeing}_3600_100ms'
    #                     + f'_Kmag{scao_K}_0piston_meters_scao_only_{npupil}.fits'),
    #         'f_cbw': 'wavefront/cbw/20260127/ncpa/L_rep_1.fits',
    #         'f_pupil':PHASE_DIR + f'mask4heeps_Telescope_Pupil_{npupil}.fits',
    #         'f_phase':(PHASE_DIR + f'cube_Dfull_WTT_2026_{seeing}_3600_100ms'
    #                     + f'_Kmag{scao_K}_{band}mag6_CVC_all_{npupil}.fits'),
    #         'f_wv': (WV_DIR     + f'cube_WV_20260225_3600_100ms_'
    #                     + f'Kmag2_0piston_meters_scao_only_{npupil}.fits'),
    #         'band': band,
    #         'npupil': npupil,
    #         'wv_rms': WV_TABLE[band][seeing],
    #         'ncpa':{'nmodes':20, 'lag':2, 'gain_I':0.33},
    #         'ncpa_freq':10, 
    #         'cpu_count':12}
  
    # # Sig values read from 2026_grid database:
    # # L-band CVC Q2, Lmag=6, Kmag=6, ncpa_freq=10, ncpa_lag=2, ncpa_gain_I=0.33
    # # /mnt/disk20tb/METIS/DATABASE_SACRED/2026_contrast_curve_grid/78 (found via notebook database_explorer.ipynb)
    # sigHF = 3.3249549319663734
    # sigLF = 22.36506180404994
    # gen = PhaseCubeGenerator(config)
    # gen.run(sigLF, sigHF, apply_correction=True, add_wv=True, add_cbw=True)

    # ------------- #
    # ** Re-generate phase cubes of 2026 grid for L-CVC, magnitude 3, 6, 9
    # cube_Dfull_2026_Q2_3600_100ms_Kmag9_0piston_meters_scao_only_285.fits
    # cube_Dfull_2026_Q2_3600_100ms_Kmag6_0piston_meters_scao_only_285.fits

    # gain_I=0.33, lag=2, 
    # magnitudes = [3, 6, 9]
    # sigLF_list = [22.36506180404994, 22.36506180404994, 22.36506180404994]
    # sigHF_list = [1.8045791946414025, 3.3249549319663734, 5.201048779386267]
    # ncpa_freq=[10, 10, 1]

        # ------------- #
    # ** Re-generate phase cubes of 2026 grid for L-CVC, magnitude 3, 6, 9

#     HOMEDIR = os.environ["HOME"] + '/'
#     PHASE_DIR = 'wavefront/dfull/2026_grid/'
#     WV_DIR = 'wavefront/wv/2026_grid/'

#     seeing = 'Q2'
#     band = 'L'
#     npupil = 285

#     # Parameters for the loop
#     magnitudes = [3, 6, 9]
#     sigLF_list = [22.36506180404994, 22.36506180404994, 22.36506180404994]
#     sigHF_list = [1.8045791946414025, 3.3249549319663734, 5.201048779386267]
#     ncpa_freq_list = [10, 10, 1]

#     for mag, sigLF, sigHF, ncpa_freq in zip(magnitudes, sigLF_list, sigHF_list, ncpa_freq_list):
#         scao_K = 6 if mag in [3, 6] else 9

#         config = {
#             'dir_input': HOMEDIR + 'heeps_metis/' + 'input_files',
#             'f_scao': (PHASE_DIR + f'cube_Dfull_2026_{seeing}_3600_100ms'
#                        + f'_Kmag{scao_K}_0piston_meters_scao_only_{npupil}.fits'),
#             'f_cbw': 'wavefront/cbw/20260127/ncpa/L_rep_1.fits',
#             'f_pupil': PHASE_DIR + f'mask4heeps_Telescope_Pupil_{npupil}.fits',
#             'f_phase': (PHASE_DIR + f'cube_Dfull_2026_{seeing}_3600_100ms'
#                         + f'_Kmag{scao_K}_Lmag{mag}_CVC_all_{npupil}.fits'),
#             'f_wv': (WV_DIR + f'cube_WV_20260225_3600_100ms_'
#                      + f'Kmag2_0piston_meters_scao_only_{npupil}.fits'),
#             'band': band,
#             'npupil': npupil,
#             'wv_rms': 21,  # Q2 for L-band
#             'ncpa': {'nmodes': 20, 'lag': 2, 'gain_I': 0.33},
#             'ncpa_freq': ncpa_freq,
#             'cpu_count': 12
#         }

#         gen = PhaseCubeGenerator(config)
#         gen.run(sigLF, sigHF, apply_correction=True, add_wv=True, add_cbw=True)
        
    # ================================================================
    # New: build 4 phase cubes — SCAO+WV and SCAO+CBW, each for
    # L-band (npupil=285) and N2-band (npupil=119)
    # ================================================================
    HOMEDIR = os.environ["HOME"] + '/'
    PHASE_DIR  = 'wavefront/dfull/2026_grid/'
    WV_DIR     = 'wavefront/wv/2026_grid/'
    _ncpa_dir  = 'wavefront/cbw/20260127/ncpa/'

    seeing = 'Q2'
    scao_K = 6

    WV_TABLE = {
        'L':  {'Q1': 14,  'Q2': 21,  'Q3': 29,  'Q4':  40, 'median':  24},
        'M':  {'Q1': 42,  'Q2': 60,  'Q3': 83,  'Q4': 115, 'median':  71},
        'N1': {'Q1': 79,  'Q2': 114, 'Q3': 158, 'Q4': 220, 'median': 136},
        'N2': {'Q1': 178, 'Q2': 257, 'Q3': 356, 'Q4': 495, 'median': 305},
    }
    CBW_FILENAMES = {
        'L':  _ncpa_dir + 'L_rep_1.fits',
        'M':  _ncpa_dir + 'M_rep_1.fits',
        'N1': _ncpa_dir + 'N1_rep_1.fits',
        'N2': _ncpa_dir + 'N2_rep_1.fits',
    }

    # (band, npupil, add_wv, add_cbw, label)
    COMBINATIONS = [
        ('N2', 119, True,  False, 'scao+wv'),
        ('N2', 119, False, True,  'scao+cbw'),
        ('L',  285, True,  False, 'scao+wv'),
        ('L',  285, False, True,  'scao+cbw'),
    ]

    for band, npupil, add_wv, add_cbw, label in COMBINATIONS:
        config = {
            'dir_input': HOMEDIR + 'heeps_metis/' + 'input_files',
            'f_scao': (PHASE_DIR + f'cube_Dfull_2026_{seeing}_3600_100ms'
                        + f'_Kmag{scao_K}_0piston_meters_scao_only_{npupil}.fits'),
            'f_cbw': CBW_FILENAMES[band],
            'f_pupil': PHASE_DIR + f'mask4heeps_Telescope_Pupil_{npupil}.fits',
            'f_phase': (PHASE_DIR + f'cube_Dfull_2026_{seeing}_3600_100ms'
                        + f'_Kmag{scao_K}_{band}_{label}_{npupil}.fits'),
            'f_wv': (WV_DIR + f'cube_WV_20260225_3600_100ms_'
                        + f'Kmag2_0piston_meters_scao_only_{npupil}.fits'),
            'band': band,
            'npupil': npupil,
            'wv_rms': WV_TABLE[band][seeing],
            'seeing': seeing,
            'scao_K': scao_K,
            'ncpa': {'nmodes': 20, 'lag': 0, 'gain_I': 1},
            'ncpa_freq': 10,
            'cpu_count': 12,
        }
        gen = PhaseCubeGenerator(config)
        gen.run(0, 0, apply_correction=False, add_wv=add_wv, add_cbw=add_cbw)
