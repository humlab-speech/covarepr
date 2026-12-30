# Licence audit of the MATLAB sources to be ported

Generated from the comment headers; “none stated” needs the owner’s
decision before the file is ported.

**Owner decision 2026-12-13:** the 18 files that state no licence are
treated as MIT licensed, which is compatible with distributing covarepr
under GPL (\>= 3). This is the maintainer’s assumption, not a grant from
the original authors (named in the table below where the header gives
one); it should be confirmed with them when possible, and
`inst/COPYRIGHTS` must name each such file when it is ported.

| Statement       | Files |
|-----------------|-------|
| LGPL (\>= 3)    | 101   |
| GPL (\>= 3)     | 28    |
| **none stated** | 18    |
| GPL             | 13    |
| GPL (\>= 2)     | 4     |

| File | Licence stated | Authors / copyright as stated |
|----|----|----|
| `envelope/bandwidth2rootradius.m` | LGPL (\>= 3) | 2007 Ircam-CNRS UMR9912-STMS |
| `envelope/env_dap.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/env_dce_mfa.m` | LGPL (\>= 3) | Yannis Stylianou, 2011, Bilbao |
| `envelope/env_dce_sfa.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/env_dli_mfa.m` | LGPL (\>= 3) | 2013 Foundation for Research and Technology-Hellas - Institute; of Computer Science (FORTH |
| `envelope/env_extrap_sins_dcny.m` | **none stated** | 2012 University of Crete |
| `envelope/env_fihr.m` | GPL (\>= 3) | 2014 Toshiba Cambridge Research Laboratory |
| `envelope/env_fihrzp.m` | GPL (\>= 3) | 2014 Toshiba Cambridge Research Laboratory |
| `envelope/env_interp.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/env_swlp_ste.m` | LGPL (\>= 3) | 2013 Aalto University |
| `envelope/env_te.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/env_wlp_ste.m` | LGPL (\>= 3) | 2013 Aalto University |
| `envelope/env_xlp_avs.m` | LGPL (\>= 3) | 2013 Aalto University |
| `envelope/fwcep2hspec.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/gba2hspec.m` | LGPL (\>= 3) | 2007 Ircam-CNRS UMR9912-STMS |
| `envelope/hspec2fwcep.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/phase_rpspd.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `envelope/polystab2.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `feature_extraction/COVAREP_feature_extraction.m` | LGPL (\>= 3) | 2013 Trinity College Dublin - Phonetics & Speech Lab |
| `feature_extraction/COVAREP_feature_formant_extraction.m` | **none stated** | Florian Helmhold based on; COVAREP_feature_formant_extraction_perfile (Torsten Wörtwein ) |
| `feature_extraction/COVAREP_feature_formant_extraction_perfile.m` | **none stated** | Torsten Wörtwein based on; COVAREP_feature_extraction.m (John Kane ) and; COVAREP_formant |
| `feature_extraction/COVAREP_formant_extraction.m` | LGPL (\>= 3) | 2014 University of Southern California, Insitute for; Creative Technologies |
| `feature_extraction/filterbanks/Config.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/compute/FrameComputer.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/compute/LinearFilterBankFrameComputer.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/compute/ShortTimeFourierTransformFrameComputer.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/FBank.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/GaborFilterBank.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/GammaWindow.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/HammingWindow.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/HannWindow.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/LinearFilterBank.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/filters/WindowFunction.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/scales/MelScaling.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/scales/ScalingFunction.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/test/test_compute.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/test/test_fbank.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/test/test_filters.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/test/test_gabor.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/test/test_scales.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/filterbanks/util/Util.m` | LGPL (\>= 3) | 2018 Department of Computer Science; University of Toronto, Canada; Vector Institute, Cana |
| `feature_extraction/modified_group_delay_feature.m` | **none stated** |  |
| `formant/formant_CGDZP.m` | GPL (\>= 3) | 2011 University of Mons, FNRS |
| `formant/getVowelSpace.m` | LGPL (\>= 3) | 2014 University of Southern California, Institute for; Creative Technologies |
| `glottalsource/complex_cepstrum.m` | GPL (\>= 3) | 2011 University of Mons, FNRS |
| `glottalsource/cpp.m` | **none stated** | John Kane |
| `glottalsource/creaky_voice_detection/detect_creaky_voice.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/creaky_voice_do_detection.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_all_creak_features.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_creak_h2h1.m` | GPL (\>= 3) | 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_delta_mat.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_ifp.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_ishi_params_inter.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_kd_creak_features.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_res_peak_prom.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_short_pow.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/get_zero_x_rate.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/ishi_creak_detection.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/res_peak.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/creaky_voice_detection/private/sil_unv_features.m` | GPL (\>= 3) | 2013 University of Mons, FNRS & 2013 Trinity College Dublin |
| `glottalsource/daless/daless_MW.m` | GPL | 2011 Trinity College Dublin |
| `glottalsource/daless/do_daless_decomp.m` | GPL | 2011 Trinity College Dublin |
| `glottalsource/daless/do_daless_filt.m` | GPL | 2011 Trinity College Dublin |
| `glottalsource/egg/decom/decom.m` | LGPL (\>= 3) | 2006 CNRS, Laboratoire d’Acoustique Musicale (Paris); and Institut de la Communication Par |
| `glottalsource/egg/decom/decom_sig.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department |
| `glottalsource/egg/decom/oq_egg.m` | LGPL (\>= 3) | 2005 CNRS, Laboratoire d’Acoustique Musicale (Paris); and Institut de la Communication Par |
| `glottalsource/egg/decom/oq_egg_sig.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department |
| `glottalsource/egg/decom/private/NombredePics.m` | LGPL (\>= 3) | 2006 CNRS, Laboratoire d’Acoustique Musicale (Paris); and Institut de la Communication Par |
| `glottalsource/egg/decom/private/PicDetect.m` | LGPL (\>= 3) | 2006 CNRS, Laboratoire d’Acoustique Musicale (Paris); and Institut de la Communication Par |
| `glottalsource/egg/peakdet/peakdet.m` | LGPL (\>= 3) | Alexis Michaud; CNRS (Centre National de la Recherche Scientifique, France) |
| `glottalsource/egg/peakdet/private/AMPOS.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/CRO.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/FO.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/OP.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/beginend.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/detectmult.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/peakdetprogram.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/peakshape.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/rim.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/simp.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/smoo.m` | **none stated** |  |
| `glottalsource/egg/peakdet/private/trimmer.m` | **none stated** |  |
| `glottalsource/gci_sedreams.m` | GPL (\>= 3) | 2011 University of Mons, FNRS |
| `glottalsource/get_vq_params.m` | LGPL (\>= 3) | 2013 Trinity College Dublin |
| `glottalsource/glottal_models/Rd2tetpta.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `glottalsource/glottal_models/gfm_spec_lf.m` | LGPL (\>= 3) | 2008 University of Crete - Computer Science Department, SigProcLab |
| `glottalsource/iaif.m` | LGPL (\>= 3) | 2013 Aalto University |
| `glottalsource/iaif_gci.m` | LGPL (\>= 3) | 2013 Aalto University |
| `glottalsource/iaif_ola.m` | LGPL (\>= 3) | 2013 Aalto University |
| `glottalsource/lpcresidual.m` | GPL (\>= 3) | 2011 University of Mons, FNRS |
| `glottalsource/maximum_voiced_frequency.m` | GPL (\>= 3) | 2014 Toshiba Cambridge Research Laboratory |
| `glottalsource/maxlpresidual.m` | GPL (\>= 3) | 2013 University of Mons, FNRS |
| `glottalsource/mdq.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/peakslope.m` | GPL | 2011 Trinity College Dublin |
| `glottalsource/pitch_srh.m` | GPL (\>= 3) | 2011 University of Mons, FNRS |
| `glottalsource/polarity_reskew.m` | GPL (\>= 3) | 2013 University of Mons, FNRS |
| `glottalsource/rd_msp.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `glottalsource/se_vq/private/GCI_creak_postproc.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/private/RCVD_reson_GCI.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/private/RESON_dyProg_mat.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/private/get_MBS.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/private/get_MBS_GCI_intervals.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/private/search_res_interval_peaks.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/se_vq.m` | GPL | 2013 Trinity College Dublin |
| `glottalsource/se_vq/se_vq_varf0.m` | GPL | 2013 Trinity College Dublin |
| `misc/circmap.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/delay2spec.m` | LGPL (\>= 3) | 2008 Ircam/CNRS-UMR9912-STMS |
| `misc/gen_analysis_times.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/harmscale2hertzscale.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/hspec2minphasehspec.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/hspec2minphaseloghspec.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/hspec2spec.m` | LGPL (\>= 3) | 2008 Ircam/CNRS-UMR9912-STMS |
| `misc/interp1_fixnan.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/interp1ordered.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/interp1td.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/irregsampling2uniformsampling.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/progressbar.m` | LGPL (\>= 3) | 2008 Ircam-CNRS UMR9912-STMS |
| `misc/replacezeros.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `misc/spec2hspec.m` | LGPL (\>= 3) | 2008 Ircam/CNRS-UMR9912-STMS |
| `misc/spec2minphasespec.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/spec_derivative.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `misc/wrap.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/wrappednormcdf.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/wrappednormestim.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/wrappednormpdf.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `misc/wrappednormrnd.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `sinusoidal/ahm_air_analysis2.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/hm_synthesis4.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/private/get_optimal_winlen.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/private/interp1_extrapbounds.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/private/mainlobebw.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/private/spec_fit_freq_amp.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/private/spec_getsins.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `sinusoidal/private/spec_getsins_f0.m` | LGPL (\>= 3) | 2011 University of Crete - Computer Science Department |
| `sinusoidal/sin2shm.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/sin2sig.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/sin_analysis.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `sinusoidal/sin_synthesis_ola.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `spectrum/drugmanunwrapping.m` | GPL (\>= 3) | 2014 Toshiba |
| `spectrum/fcht.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `spectrum/fchtgram.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department |
| `vocoder/hmpd/hmpd_analysis.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `vocoder/hmpd/hmpd_analysis_features.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department (UOC-CSD) |
| `vocoder/hmpd/hmpd_analysis_harmonic.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `vocoder/hmpd/hmpd_synthesis.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `vocoder/hmpd/private/fillf0.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `vocoder/hmpd/private/hlin2hlog.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/hmpd_amplitude_decompress.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department(UOC-CSD) |
| `vocoder/hmpd/private/hmpd_amplitude_envelope_estimate.m` | LGPL (\>= 3) | 2012 University of Crete - Computer Science Department (UOC-CSD) |
| `vocoder/hmpd/private/hmpd_features_compress.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/hmpd_phase_decompress.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/hmpd_phase_deviation.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/hmpd_phase_mean.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/hmpd_phase_pdd_correction.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/hmpd_phase_smooth.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `vocoder/hmpd/private/philin2philog.m` | LGPL (\>= 3) | 2013 University of Crete - Computer Science Department(UOC-CSD)/; Foundation for Research |
| `voiceactivity/VAD_Drugman.m` | GPL (\>= 3) | 2014 Toshiba Cambridge Research Laboratory |
| `voiceactivity/VAD_Drugman_FeatureExtraction.m` | GPL (\>= 3) | 2014 Toshiba Cambridge Research Laboratory |
| `voiceactivity/VAD_MFCC.m` | **none stated** |  |
| `voiceactivity/VAD_SRH.m` | GPL (\>= 3) | 2011 University of Mons, FNRS |
| `external/voicebox/enframe.m` | GPL (\>= 2) | Mike Brookes 1997-2012 |
| `external/voicebox/frq2mel.m` | GPL (\>= 2) | Mike Brookes 1998 |
| `external/voicebox/v_findpeaks.m` | GPL (\>= 2) | Mike Brookes 2005 |
| `external/voicebox/zerocros.m` | GPL (\>= 2) | Mike Brookes 2003 |

## Behaviour reproduced from other sources

`v_findpeaks`, `enframe` and `frq2mel` are ports of VOICEBOX (GPL).
`fminbnd` follows Brent’s method as MATLAB implements it; `smooth`
follows MATLAB’s moving-average and lowess behaviour; the elliptic
prototype follows Orfanidis.

## fdlibm (vendored C sources)

`src/numerics/fdlibm/`: netlib fdlibm 5.3 (including `s_erf.c`, same Sun
notice), Copyright (C) 1993 by Sun Microsystems, Inc. All rights
reserved. Permission to use, copy, modify, and distribute this software
is freely granted, provided that this notice is preserved. The notice
stays in each file; patches and checksums are in
`src/numerics/fdlibm/README`. Used so elementary functions match MATLAB
bit for bit.

## FFTW (vendored C sources)

`src/numerics/fftw/`: FFTW 3.3.8, scalar double-precision subset.
Copyright (c) 2003, 2007-14 Matteo Frigo and Copyright (c) 2003, 2007-14
Massachusetts Institute of Technology; authors Matteo Frigo and Steven
G. Johnson. GNU GPL version 2 or later (compatible with covarepr’s GPL
(\>= 3)); `COPYING`, `COPYRIGHT` and `AUTHORS` are kept in that
directory and the notice in each file. Source checksum, the file subset
and the patches (symbol prefix, stubbed abort/stdio, twiddles via
`__sincos_stret` on Apple, hand-written `config.h`) are in
`src/numerics/fftw/PATCHES`. Used so `fft`/`ifft` match MATLAB bit for
bit.
