# covarepr expansion plan: from 8 functions to the full COVAREP port

Status: **draft for owner review** 2026-12-13. Supersedes the phase 3-8 table in
`specs/2026-12-05-covarep-cpp-port-design.md` §7 (same functions, reordered by dependency, risk and licence).
Task-level plans (checkbox steps, as in `2026-12-05-covarepr-phase2.md`) are written per milestone when its
predecessor lands; this document fixes scope, order, shared groundwork, gates and open decisions.

## 1. Where we are

- Ported, exported, parity-tested: `lpcresidual`, `maxlpresidual`, `polarity_reskew`, `pitch_srh`,
  `gci_sedreams`, `iaif`, `iaif_gci`, `iaif_ola`. Phase 1 primitive layer (`src/prim.h`) and the four
  networks (`inst/extdata/nets/{creak,vad_mfcc,vad_new,vad_sadjadi}`) are done.
- Infrastructure already in place: MATLAB fixture harness (`tools/matlab/fx_*`), per-output bounds
  (`helper-bounds.R`), IIR coefficient tables for tabulated designs, SVD/EGG ground-truth eval, MATLAB timing
  baselines, 99.8 % C++ line coverage.
- Scope questions from users: creak, `env_te`, VAD, `peakslope`, CGDZP, HMPD are **in the design (phases 3-6) but
  not built**. `trk_gfmiaif` and the `vat_*` family are not COVAREP code (no `gfmiaif` in `../covarep`); they stay
  in `superassp`. Nothing in this plan ports them.

## 2. Remaining scope

Non-comment MATLAB lines (comments stripped), from a dependency scan of `../covarep`. `unlic.` = files whose header
states no licence (`LICENSES.md`, 18 files); they need the owner's decision before porting.

| Family | Functions | LOC | Needs beyond done primitives | Blockers |
|---|---|---|---|---|
| Voice quality | `daless_MW`, `do_daless_filt`, `do_daless_decomp`, `peakslope`, `mdq`, `get_vq_params`, `cpp` | ~340 | `conv`, `unique` | `cpp` unlic. |
| SE-VQ | `se_vq`, `se_vq_varf0` + 6 private | ~250 | `freqz`, `corrcoef`, `butter`/`buttord` designs | |
| Creak | `detect_creaky_voice` + 13 private | ~540 | none (xcorr, smooth, medfilt1, interp1, butter, net all exist) | Ishi band-pass unstable >= 22.05 kHz |
| VAD | `VAD_SRH`, `VAD_MFCC`, `VAD_Drugman`, `VAD_Drugman_FeatureExtraction` | ~235 | `hspec2fwcep` | `VAD_MFCC`, `cpp` unlic. |
| Formant / spectrum | `formant_CGDZP`, `getVowelSpace`, `modified_group_delay_feature`, `complex_cepstrum`, `drugmanunwrapping`, `fcht`, `fchtgram`, `maximum_voiced_frequency` | ~690 | RNG (drugman), kmeans singleton, `ellip` design | `modified_group_delay_feature` unlic. |
| Envelopes | 13 `env_*` and helpers, `phase_rpspd`, `polystab2`, `gba2hspec`, `hspec2fwcep`, `fwcep2hspec` | ~770 | `toeplitz`, `poly`, RNG | `env_extrap_sins_dcny` unlic. |
| `misc/` | spectrum, interpolation, wrapped-normal helpers | ~290 | RNG | |
| Sinusoidal | `sin_analysis`, `sin2sig`, `sin2shm`, `sin_synthesis_ola`, `ahm_air_analysis2`, `hm_synthesis4` + 6 private | ~800 | `spectrogram`, `nextpow2`, spline (exists) | |
| Glottal models | `Rd2tetpta`, `gfm_spec_lf`, `rd_msp` | ~115 | `fzero` | |
| HMPD | `hmpd_analysis`, `_features`, `_harmonic`, `hmpd_synthesis` + 11 private | ~430 | RNG, unwrap-heavy | |
| Pipeline | `COVAREP_feature_extraction`, `..._perfile`, `COVAREP_formant_extraction` | ~460 | everything above | 2 scripts unlic. |
| EGG | `peakdet`, `decom`, `oq_egg` + private | ~780 | | 12 files unlic. |
| Filterbanks | OO class library | ~910 | | optional |

Roughly 4.5k LOC core, plus pipeline, plus the two optional blocks. Voicebox needs stay at the four already
ported (`enframe`, `frq2mel`, `v_findpeaks`, `zerocros`); the scan's hits on `sigma` and `windows` are name
collisions (verify in F1). Out of scope: `distribution/`, `howtos/`, `external/octave_only`,
`external/backcompatibility_2015`, `progressbar`, plots, VAT and anything not in `../covarep`.

## 3. Principles (carried over, plus four new)

Carried over: bugs reproduced and listed in `QUIRKS.md`; discrete outputs exact; continuous outputs within
owner-approved per-output bounds; never loosen a bound to pass; core files use no Rcpp types and throw
`"<matlab_name>: "` errors; exports only after parity.

New:
1. **Conditioning twin.** Every fixture script also runs MATLAB on the input perturbed by ~1e-13 relative noise and
   saves the deviation and any discrete flips. It tells a porting bug from an ill-conditioned function *before*
   anyone chases it, and gives a-priori bounds (phase 2 needed a final review to establish this).
2. **Flip budget.** Where a threshold, `unwrap` branch or peak pick can flip on 1e-9 differences (VAD, creak,
   CGDZP, HMPD), the test compares intermediates exactly where possible and states a per-case count of frames
   allowed to differ. Budgets are owner-approved like bounds.
3. **RNG is injected.** Algorithms take a `cvp::Rng` (uniform, normal). The R binding draws from R's RNG
   (`set.seed` works); parity tests feed the draws recorded from MATLAB. No Mersenne-Twister or ziggurat clone.
4. **Ledger.** `tools/inventory.csv` lists every `.m` file under scope with status; a test fails if a new public
   file appears in `../covarep` without a row. The README coverage table is generated from it.

## 4. Foundation (F1-F8), before parallel work

| # | Task | Output / acceptance |
|---|---|---|
| F1 | Inventory ledger | `tools/inventory.csv` (file, kind public/private/helper/out-of-scope + reason, milestone, status, R name); test; README table. Verify the `sigma`/`windows` collisions and which `interp1ordered` runs (`.mexa64` is Linux-only, so MATLAB on macOS runs the `.m`). |
| F2 | Seams for parallel work | Split `alg.h`, `bind_alg.cpp`, `helper-bounds.R` and `QUIRKS.md` per family (`alg_vq.h`, `alg_creak.h`, ...). Pure refactor: every existing test passes unchanged, outputs bit-identical. `RcppExports.cpp` and `NAMESPACE` are regenerated after a merge, never hand-merged. |
| F3 | Primitive delta | `conv`, `unique` (MATLAB sorted semantics), `corrcoef`, `freqz`, `nextpow2`, `toeplitz`, `poly`, stable `sort` with index, `fzero` (MATLAB's Brent steps), `spectrogram` (Signal Toolbox defaults), `kmeans` `'start'` + `'emptyaction','singleton'` (check `kmeans_start`). Each with phase-1-style fixtures. |
| F4 | RNG interface | `cvp::Rng`, R binding, `fx` shim that shadows `rand`/`randn` on the MATLAB path to log draws (some paths draw a data-dependent count, e.g. `drugmanunwrapping`). |
| F5 | IIR design register | **Already satisfied by phase 1** (checked 2026-12-13): `tools/matlab/fx_iir.m` covers `ccep`, `ishi`, `mbs` (`get_MBS`, 70/10 Hz), `hmpd` 20/50/100/300 Hz and the phase 2 designs at 8 rates; 71 designs tabulated; per-design error table in `QUIRKS.md`. The remaining filters are FIR `filtfilt(win,1,...)` (HMPD) and the 2nd-order resonator in `RCVD_reson_GCI`, both handled by the general `filtfilt`. Add a design only if a later port finds one not listed. |
| F6 | Fixture budget | `tests/fixtures` is 53 MB now (target < 50 MB; tarball 31 MB). Each new family <= 3 MB: a small input set (`fx_inputs('small')`: `syn_vowel`, 1 s each of `arctic_a0007` and `addf8`, `syn_silence`, `tiny`, `empty`), full set only under `CVP_FULL=1`. Decision D1 on where the rest lives. |
| F7 | Risk spike | Before M3-M5 are sized: run the conditioning twin on `sin_analysis`, `phase_rpspd`, `hmpd_analysis_harmonic`, `drugmanunwrapping`, `maximum_voiced_frequency`, `complex_cepstrum`. Report achievable bounds and flip rates; the owner decides D4 with numbers. |
| F8 | Licence gate | **Done 2026-12-13** (D3): the 18 unlicensed files are treated as MIT, recorded in `LICENSES.md`; each ported file is named in `inst/COPYRIGHTS`. Confirmation from the authors stays open. |

F1, F2, F5, F6, F8 are independent; F3 follows F2; F4 follows F2; F7 needs MATLAB only.

## 5. Milestones

```
F ──► M1 voice quality + creak ──► M2 VAD, formant, spectrum ──┐
 │                                                              ├──► M6 pipeline ──► M7 optional
 └──► F7 ──► M3 envelopes + misc ──► M4 sinusoidal + Rd ──► M5 HMPD
```

M1/M2 and M3-M5 are independent lanes after F. M6 needs M1-M5. Each milestone ends with its gate (§6).

### M1 Voice quality and creak (first: all dependencies exist)
1. `daless_*`, `peakslope`, `mdq` (~85 LOC). Needs `conv`, `unique`.
2. `get_vq_params` (NAQ, QOQ, H1H2, HRF, PSP; 138 LOC).
3. `se_vq`, `se_vq_varf0` (get_MBS design, `corrcoef`, dynamic programming).
4. `detect_creaky_voice` with the 13 private files and the bundled network. Uses `pitch_srh`, `lpcresidual`
   (done). Ishi band-pass: stable only below 22.05 kHz in MATLAB; behaviour above is decision D2.
5. `cpp` once D3 allows (needed again by M2).
Risks: threshold flips in creak features (flip budget); `medfilt1` edge handling; `xcorr` normalisation.
Truth/regression: synthetic LF vowels with analytic NAQ/QOQ; `glottalized` fixture for creak; SVD excerpts under
`CVP_SVD=1`; add a metric row in `tools/eval/metrics.R` and a stage in both `bench_svd` scripts.

### M2 VAD, formant, spectrum (parallel lane)
1. Small helpers: `hspec2spec`, `hspec2fwcep`, `fwcep2hspec`, `gba2hspec` (pulled forward from M3).
2. `VAD_SRH`; then `VAD_MFCC` and `VAD_Drugman_FeatureExtraction` (after D3: `cpp`, `VAD_MFCC` unlicensed);
   `VAD_Drugman` with the `vad_new` network and `medfilt1`.
3. `formant_CGDZP` (self-contained), `getVowelSpace` (kmeans with given start; deterministic).
4. `complex_cepstrum` (elliptic design, `unwrap`), `modified_group_delay_feature` (D3), `fcht`, `fchtgram`.
5. `drugmanunwrapping` (RNG via F4), `maximum_voiced_frequency` (`unwrap`, `smooth`).
Risks: phase-unwrap flips (2*pi jumps) in 4-5; kmeans empty clusters; VAD threshold flips.

### M3 Envelopes and `misc/`
1. Helpers: `hspec2spec`, `spec2hspec`, `spec2minphase*`, `delay2spec`, `spec_derivative`, `circmap`,
   `interp1_fixnan`, `interp1ordered`, `interp1td`, `irregsampling2uniformsampling`, `gen_analysis_times`,
   `harmscale2hertzscale`, `replacezeros`, `wrappednorm*`.
2. `env_te` first (the pipeline uses only it), then `env_interp`, `env_dap` (`levinson`, `toeplitz`, `polystab2`),
   `env_fihr`, `env_fihrzp`, `env_swlp_ste`, `env_wlp_ste`, `env_xlp_avs` (eps-scale `randn`, F4), then
   `env_dce_mfa/sfa`, `env_dli_mfa` after D3 (`env_extrap_sins_dcny`).
Breadth items after `env_te` do not block the pipeline; schedule by demand.

### M4 Sinusoidal analysis and glottal models
`get_optimal_winlen`, `mainlobebw` (`fminbnd` done), `spec_fit_freq_amp`, `spec_getsins(_f0)`, `sin_analysis`
(`spectrogram`, spline), `sin2sig`, `sin2shm`, `sin_synthesis_ola`, `Rd2tetpta`, `gfm_spec_lf` (`fzero`), `rd_msp`
(`fminbnd`), `ahm_air_analysis2`, `hm_synthesis4`.
Risks: `sin_analysis` is the largest single function (242 LOC) and sits under HMPD and the pipeline: its bound
decides M5. Truth: synthesise with `gfm_spec_lf` at known Rd and check `rd_msp` recovers it.

### M5 HMPD
`phase_rpspd` (RNG), `hmpd_analysis_harmonic`, `hmpd_analysis`, `hmpd_analysis_features` and the private
amplitude/phase files; then synthesis (`hmpd_synthesis`, decompress, `wrappednormrnd`).
Risks: highest of all. Phase means, `unwrap` and filtfilt on short sequences. Gate on F7 numbers; if the
achievable bounds are poor, the owner may keep analysis only and defer synthesis.

### M6 Pipeline
`cvp_extract_features()` reproducing `COVAREP_feature_extraction_perfile` (the reference per the spec): F0, VUV,
NAQ, QOQ, H1H2, HRF, PSP, MDQ, peakSlope, Rd, Rd_conf, creak, MCEP, HMPDM, HMPDD (+ formants and VAD variant
for the formant script) at the 10 ms rate, named columns. Reproduce and record the script quirks (missing `end`
after the `F0max` default, unvoiced-F0 handling) after verifying them in MATLAB. Every column compared with
MATLAB; end-to-end benchmark row.

### M7 EGG (in scope, owner 2026-12-13)
`peakdet` (+12 private), `decom`, `decom_sig`, `oq_egg`, `oq_egg_sig`. Unlicensed files treated as MIT (D3).
Inputs: EGG channel of the SVD excerpts (local, read via `av`) plus synthetic EGG; compare against
`tools/eval`'s existing EGG reference. Filterbanks are out of scope.

## 6. Per-function task template and milestone gate

Per function (phase 2 template, extended): `fx_<name>.m` with intermediates *and conditioning twin*; failing
test via `for_cases`; port in `src/alg_<name>.cpp`; bounds/flip budget approved; R wrapper `cvp_<name>` with roxygen
(MATLAB argument and output names, 1-based, reference); `QUIRKS.md` entry; MATLAB-vs-C++ benchmark row; truth
metric where one exists; commit `feat: port <name>`.

Hostile-input review focus (as phase 2): empty, 10 ms and 50 ms signals; digital silence; DC; NaN; no voiced frames
(`f0` all 0); unsorted or out-of-range GCIs; untabulated sampling rate warns but returns.

Gate: every function in the milestone passes parity or has an owner-approved exception; `R CMD check` OK;
C++ line coverage >= 98 % (now 99.8 %); no MATLAB slower-than-2.5x regression without a note (phase 2: 1.0-2.3x);
inventory ledger and README table updated; SVD 50 kHz groups included; final review for porting bugs.

## 7. Parallel work

After F2, one worktree per lane (`m1-vq`, `m2-vad-formant`, `m3-env`), one agent per family, merged in milestone
order. Shared files are only generated ones (`RcppExports.*`, `NAMESPACE`, `man/`), regenerated after each merge.
MATLAB runs under a timeout (earlier hangs); fixture generation is serialised through one MATLAB session per lane.

## 8. Risk register

| Risk | Where | Response |
|---|---|---|
| `unwrap` / phase flips | M2 (cepstrum, MVF, drugman), M4, M5 | conditioning twin, F7, flip budget |
| Threshold flips | creak, VAD, CGDZP | compare intermediates; per-frame list |
| Unstable or ill-conditioned IIR | creak >= 22.05 kHz, others | F5 table, warning, D2 |
| RNG | `env_*_ste`, `phase_rpspd`, HMPD synthesis, drugman | F4 injection |
| Unlicensed files block dependents | VAD, M3 breadth, pipeline, EGG | F8, D3 |
| Fixture size | all | F6, D1 |
| Merge conflicts | shared headers | F2 |
| MATLAB toolbox semantics | `spectrogram`, `fzero`, `kmeans`, `medfilt1`, `xcorr` | F3 fixtures with edge cases |
| Build time and size | growth to ~15k C++ lines | watch; split translation units; no new dependencies |
| Unproven pipeline script | M6 | verify in MATLAB first; record quirks |

## 9. Decisions

### Recorded 2026-12-13 (owner)

- **D1/F6 fixtures:** reassess to meet the 50 MB budget; consider `av` for FLAC. Findings: committed audio inputs are
  only ~2 MB; ~45 MB are MATLAB *outputs* (largest: `iir` 8.5, `iaif_ola` 6.9, `iaif` 6.6, `gci_sedreams` 5.6,
  `resample` 3.9, `iaif_gci` 3.4 MB). `av` therefore saves little for committed fixtures. SVD excerpts are clinical
  data: they stay local (`tests/fixtures-local`, read from FLAC via `av`) and never enter git. Budget below.
- **D2:** creak >= 22.05 kHz: reproduce and warn; resampling is an opt-in extra.
- **D3:** unlicensed files are treated as MIT (owner's assumption, to be recorded in `LICENSES.md` per file;
  compatible with GPL (>= 3)). Not a grant by the original authors: keep the file list and ask them when convenient.
  Unblocks `cpp`, `VAD_MFCC`, `modified_group_delay_feature`, `env_extrap_sins_dcny`, EGG, the two scripts.
- **D4 (flip budgets):** not answered; proceed with per-case budgets from F7 numbers, owner approves each.
- **D5:** EGG is **in scope** (SVD has EGG; `oq_egg` also feeds ground truth). Filterbanks stay out.
- **D6:** pipeline bug-compatible by default. **D7:** synthesis in scope. **D8:** `superassp` work is separate.

### Fixture budget (replaces the F6 row; corrected after measuring, step F6)

`du` over-reported: 6640 small files cost disk blocks. Apparent size of `tests/fixtures` is **30.2 MB**, under the
50 MB target. Inputs are 1.9 MB; the rest is MATLAB output (largest: `iaif_ola` 5.8, `iir` 4.9, `resample` 3.1,
`iaif_gci` 2.8, `gci_sedreams` 2.4 MB). xz saves only ~5 % over gzip (measured on `iaif_ola`, `iir`): not adopted.
`av` would save at most the 1.9 MB of inputs; SVD excerpts stay local (clinical data) and are read via `av`.
Remaining headroom is ~20 MB for ~12 families, so:
1. Each new family <= 2 MB, built from `fx_inputs('small')`.
2. `tests/testthat/test-fixture-budget.R` fails when the total exceeds 50 MB or a new family exceeds 2 MB.
3. Existing groups are not shrunk now; revisit if headroom runs out (candidates: `iir`, `iaif_ola`).
4. The 31 MB tarball matters only for CRAN; excluding fixtures from it (skip-if-absent) is deferred.

### Original questions

| # | Question | Recommendation |
|---|---|---|
| D1 | Fixtures are over budget (53 MB). Keep in git, exclude from the tarball, or move to a release asset/separate data repo? | Small sets in git; full sets and SVD local; add `^tests/fixtures$` to `.Rbuildignore` with `skip_if_no_fixtures()` |
| D2 | Creak at >= 22.05 kHz, where MATLAB's own filter is unstable: reproduce and warn (as now), or add opt-in resampling to 16 kHz? | Reproduce by default, warn, opt-in `fs_policy = "resample"` as a separate, non-parity feature |
| D3 | 18 unlicensed files (`cpp`, `VAD_MFCC`, `modified_group_delay_feature`, `env_extrap_sins_dcny`, 12 EGG files, 2 scripts): ask maintainers, or leave dependents out? | Ask (authors in `LICENSES.md`); until answered, port with the rest and do not export dependents |
| D4 | Accept flip budgets for phase/threshold algorithms after F7? | Yes, per case, stated in tests |
| D5 | Include EGG and filterbanks? | EGG after pipeline if licensed; filterbanks no |
| D6 | Pipeline output: data frame or matrix? Bug-compatible by default? | Data frame with COVAREP's column names, quirks on by default (spec decision 4) |
| D7 | Synthesis (HMPD, sinusoidal) in scope even if bounds are looser? | Yes, with F7 numbers |
| D8 | Repoint `superassp`'s `trk_covarep_*` to `covarepr` once parity holds? | Yes, tracked outside this repo; VAT and `trk_gfmiaif` stay there |

## 10. Order of work

1. F1, F2, F5, F6 start now (no MATLAB design questions); F7 in parallel (MATLAB only); send F8.
2. F3, F4 after F2.
3. M1 and M2 lanes start when F3-F5 land; M3 after F7 numbers; M4, M5 follow.
4. M6 when M1-M5 have merged. M7 on request.
