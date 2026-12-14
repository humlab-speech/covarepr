# Procedure-output parity expansion: plan

**Goal.** Raise procedure-level MATLAB parity coverage from 427 hand-picked cases on the native
rates of 15 signals to a tiered matrix that covers every public procedure across all eight
tabulated sampling rates, the signal cases that stress the shared primitives, and the argument
boundaries of each `.m` function. Keep the committed suite fast and small; put the large matrix in
the git-ignored local tier.

**Scope.** `polarity_reskew`, `pitch_srh`, `gci_sedreams`, `iaif`, `iaif_gci`, `iaif_ola`,
`lpcresidual`, `maxlpresidual`, and the per-file chain. Primitive unit parity is already strong
(`iir` has 71 designs, `lpc` has frame cases, `resample` has 37 rate pairs); this plan tests the
composition, which is where the remaining risk is.

**Non-goals.** Changing algorithm code to chase MATLAB unless a test proves a port bug. Raising an
existing bound, or adding an exception, without owner approval. Generating fixtures in CI, which
has no MATLAB.

**Measured on.** macOS arm64, Apple M1 Pro, R 4.6.1, testthat, MATLAB R2025b
(25.2.0.2998904), `maxNumCompThreads = 10`. All timings below were measured 2026-12-13 with the
planning scripts listed under [Reproducing the baseline](#reproducing-the-baseline); the permanent
versions belong in `tools/parity/` and `tools/matlab/`.

---

## 1. What the current tests cover

Committed fixtures total 31.7 MB; `tests/fixtures-local` totals 175 MB and is auto-loaded when
present. The full suite, with local fixtures present, takes **7 m 57 s** (3803 passing
assertions). The committed set alone is faster but still has no tier boundary.

| Group | Cases | Inputs | Rates (Hz) | Options | Outputs checked |
|---|---:|---|---|---|---|
| `polarity_reskew` | 60 | 15 | 8000, 16000, 22050, 32000, 44100 | `use_maxlpresidual` × negated | polarity only; `res`, `Val1`, `Val2` are saved but **not tested** |
| `pitch_srh` | 46 | 15 | same | `(50,500,10)`, `(20,500,10)`, `(50,500,5)`, swapped on one input | F0, VUV, `time` exact; SRHVal bounded |
| `gci_sedreams` | 120 | 15 | same | f0mean = median or 120; polarity ±1; maxlp on/off | GCI exact with exceptions; MBS/res bounded on a subset |
| `iaif` | 105 | 15 | same | 40 ms frame at 0.1 s; hpfilt 0/1/2; d 0.95/0.99; given filter; length p_vt/p_vt+1 | all five outputs |
| `iaif_gci` | 21 | 15 + hostile lists on `arctic_a0007` only | same | pipeline GCIs; empty, one, two, reversed, beyond, zero | all four outputs |
| `iaif_ola` | 30 | 15 | same | default and 32/8 ms windows | all four outputs |
| `lpcresidual` | 15 | 15 | same | one parameterization per input | res, LPCcoeff |
| `maxlpresidual` | 15 | 15 | same | one parameterization per input | res |
| `chain` | 15 | 15 | same | default pipeline | every stage |

Rates in the table are the native rates of the 15 audio fixtures. The SVD tier adds 16 kHz and the
non-tabulated 50 kHz. **No algorithm fixture exercises 11.025, 48, or 96 kHz end to end**, even
though `src/iir_tables.h` has tabulated designs for all eight rates and the primitives do.

### 1.1 Current numeric parity is tight

Worst observed error over all committed and local fixtures, scaled by the reference peak, and the
current bound (exceptions applied):

| Output | Worst measured | Bound | Headroom |
|---|---:|---:|---:|
| `pitch_srh` SRHVal | 1.04e-9 | 2e-9 | 1.9× |
| `lpcresidual` res | 4.20e-9 | 1e-8 | 2.4× |
| `lpcresidual` LPCcoeff | 1.95e-8 | 3e-8 | 1.5× |
| `maxlpresidual` res | 4.13e-10 | 7e-10 | 1.7× |
| `gci_sedreams` MBS (50 kHz) | 5.71e-5 | 1e-4 | 1.8× |
| `iaif` g | 1.77e-9 | 4e-9 | 2.3× |
| `iaif_gci` g (`syn_dc`) | 1.91e-4 | 3e-4 | 1.6× |
| `iaif_ola` g | 1.37e-10 | 3e-8 | 219× |
| `chain` res | 1.27e-9 | 1e-8 | 7.9× |

Every bound is within a factor of ~2.4 of the measured worst, except `iaif_ola`, whose bound is
still from the first port. **A new rate or signal that is even slightly less favorable will fail.**
That is the point of the expansion, but it means the bounds must be re-derived per axis, not
raised globally.

### 1.2 The high-rate pilot already fails

Six 1 s inputs (`arctic_a0007` and `syn_vowel` resampled to 11.025, 48, 96 kHz) were run through
all eight procedures in MATLAB and compared with R. 11 kHz stays inside the current bounds. 48 and
96 kHz do not:

| Case | Output | Max error / peak | Current bound |
|---|---|---:|---:|
| speech 48 kHz | `lpcresidual` res | 6.2e-4 | 1e-8 |
| speech 48 kHz | `iaif_ola` a | 5.4e-5 | 3e-8 |
| speech 48 kHz | `iaif_ola` gd | 9.2e-5 | 3e-8 |
| speech 48 kHz | `maxlpresidual` res | 1.8e-5 | 7e-10 |
| speech 96 kHz | `lpcresidual` res | 6.5e-3 | 1e-8 |
| speech 96 kHz | `maxlpresidual` res | 5.0e-6 | 7e-10 |
| speech 96 kHz | `iaif_ola` a | 5.9e-5 | 3e-8 |
| speech 96 kHz | `iaif_gci` gd | 7.5e-6 | 1e-9 |
| vowel 48 kHz | `lpcresidual` res | 4.0e-2 | 1e-8 |
| vowel 48 kHz | `iaif` g | 8.6e-3 | 4e-9 |
| vowel 48 kHz | `iaif_ola` g | 3.8e-4 | 3e-8 |
| vowel 96 kHz | `lpcresidual` res | **6.4e-1** | 1e-8 |
| vowel 96 kHz | `maxlpresidual` res | 1.1e-2 | 7e-10 |
| vowel 96 kHz | `iaif` g | 5.6e-3 | 4e-9 |
| vowel 96 kHz | `iaif_ola` g | 1.5e-3 | 3e-8 |
| vowel 96 kHz | `iaif_gci` gd | 6.5e-4 | 1e-9 |

Root cause, isolated on the first 25 ms frame:

- `cvp_levinson(r, p)` given MATLAB's own autocorrelation `r` is **bit-exact** for orders 50 and
  98. The recursion is not the problem.
- `cvp_lpc` differs because its autocorrelation is computed with pocketfft: `r` differs by
  ~2e-16 relative (about 47 % of lags are bit-identical), and at orders 50/98 the Levinson
  recursion amplifies that to a different polynomial. For `vowel_96k`, coefficient error is
  96 % of the coefficient peak; for `vowel_48k`, 3.2 %; for `speech_96k`, 2.8e-6.
- A direct-sum autocorrelation is **worse**, not better (1.02 relative for `vowel_96k`).
  Matching MATLAB here needs its FFTW result, not a more accurate sum.

This is a real ceiling of the current design, not a code bug. It must be a decision, not a silent
exception. Also, MATLAB's own `polarity_reskew` returns **NaN** at 96 kHz for speech 5 s and vowel
2 s / 5 s; downstream `gci_sedreams` then errors with `Expected L to be finite`. Those are MATLAB
behaviours to record and match, not R bugs.

### 1.3 MATLAB runtime of the procedures

Median of 3 calls after a warm-up. Startup is separate: **~29 s** per MATLAB invocation on this
machine; first launch from the external volume can take longer.

| Routine | 16 kHz, 1 s speech | 8 kHz | 22.05 kHz | 44.1 kHz | 96 kHz |
|---|---:|---:|---:|---:|---:|
| `polarity_reskew` | 0.0169 s | 0.0190 | 0.0272 | 0.0461 | 0.0903 |
| `pitch_srh` | 0.0231 s | 0.0169 | 0.0274 | 0.0308 | 0.0230 |
| `gci_sedreams` | 0.0146 s | 0.0143 | 0.0170 | 0.0257 | 0.0513 |
| `lpcresidual` | 0.0062 s | 0.0043 | 0.0115 | 0.0210 | 0.0368 |
| `maxlpresidual` | 0.0154 s | 0.0106 | 0.0275 | 0.0536 | 0.0972 |
| `iaif` (40 ms frame) | 0.0019 s | 0.0008 | 0.0058 | 0.0065 | 0.0313 |
| `iaif_gci` | 0.0155 s | 0.0125 | 0.0226 | 0.0502 | 0.1154 |
| `iaif_ola` | 0.3032 s | 0.1560 | 0.6856 | 1.505 | 5.483 |

Scaling at 16 kHz speech: `iaif_ola` is 0.142 s at 0.5 s, 0.303 s at 1 s, 0.600 s at 2 s,
1.538 s at 5 s. At 96 kHz: 2.97 s at 0.5 s, 5.48 s at 1 s, 10.33 s at 2 s, **26.0 s at 5 s**.
`pitch_srh` is 0.011 / 0.023 / 0.046 / 0.113 s for 0.5 / 1 / 2 / 5 s at 16 kHz.

Consequence: a full matrix at 96 kHz must cap `iaif_ola` inputs at 0.5-1 s, or the generation run
becomes an hour. One 1 s input through all eight procedures costs ~0.4 s at 16 kHz and ~5.9 s at
96 kHz. The six-input pilot (11/48/96 kHz × speech/vowel, 1 s) took **40 s** and produced 22 MB.

---

## 2. Expansion design

### 2.1 Tiers

| Tier | Where | Contents | Budget |
|---|---|---|---|
| `core` | committed `tests/fixtures` | every procedure at every tabulated rate on 0.1-0.25 s inputs; parameter and error boundaries; one signal family per axis | +8-10 MB, <2 min MATLAB generation, <2 min added R test time |
| `full` | git-ignored `tests/fixtures-local/parity` | 3 signals × 8 rates × 0.25/1/3 s, all procedures; 200 parameter cases; hostile GCI/window cases | 200-500 MB, 10-15 min MATLAB, 20-30 min R |
| `fuzz` | git-ignored `tests/fixtures-local/fuzz` | 100 deterministic random signals/arguments, fixed seed | ~50 MB, ~2 min |

The default `devtools::test()` runs `core` plus whatever local fixtures exist **only when**
`CVP_PARITY=full` or `CVP_PARITY=all` is set. Today local fixtures are auto-loaded, which is why
the suite takes 8 minutes; the tier switch is also a speed fix.

### 2.2 Axes

Procedure × axis matrix. `S` = speech, `V` = vowel, `N` = noise, `P` = pulse train, `D` = DC /
silence, `X` = clipped, `C` = chirp/glide, `I` = impulse, `L` = low F0, `H` = high F0.

| Axis | Values |
|---|---|
| rate | 8000, 11025, 16000, 22050, 32000, 44100, 48000, 96000; plus 12000, 24000, 50000 for warning/error paths |
| duration | empty, 1 sample, 10 ms, 99 ms, 100 ms, 101 ms, 25 ms, 40 ms, 0.25 s, 0.5 s, 1 s, 3 s, whole file |
| signal | S, V, N, P, D, X, C, I, L, H; gain ×1e-6/×1e-3/×1/×1e3; DC ±0.3; inverted polarity; SNR 30/10/0 dB |
| framing | `L` and `shift` around 1, 5 ms, 25 ms, `L`, `L+1`; frame start at 0, 0.1 s, end; `p_vt` 0/1/default/high; `p_gl` 0/1/default/high |
| GCI list | empty, 1, 2, 3, regular, irregular, duplicate, unsorted, reversed, 0, n, >n, negative, NaN, Inf, fractional, close pairs, long gaps |

### 2.3 Per-procedure case tables

**`polarity_reskew`.** Core: 2 signals × 8 rates × {plain, `use_maxlpresidual`} × {normal,
negated}; 0.1 s. Full: S/V/N/D/X × 8 rates × 0.25/1 s; lengths 0, 1, 10, 100; fs 12000/24000/50000;
constant, NaN, Inf. Check `res`, `Val1`, `Val2` against fixtures via a new internal
`.polarity_detail()` (not exported) or recompute the two-signal residual with existing primitives.

**`pitch_srh`.** Core: S/V/N × 8 rates × {default, hop 5, hop 1, f0min 20, f0max 5000,
swapped}; durations 99/100/101 ms. Full: S/V/N/P/D/C/L/H × 8 rates × 0.25/1/3 s; f0min
{0, 20, 50, 500, negative, NaN}; f0max {50, 500, 8000, Inf, NaN}; hop {1, 5, 10, 20}; fs 8000
with f0max 4000; fs 12000/50000. F0/VUV/time exact; SRH bound; check time monotonic and frame
count.

**`gci_sedreams`.** Core: S/V/N/D × 8 rates × {f0mean median, 120, 50, 500} × polarity {1, -1}
× maxlp {0,1}; 0.1 s. Full: add `f0mean` {0, negative, NaN, Inf, very small, very large};
polarity {0, 2}; durations 0, 1, 10 ms, 0.25/1/3 s; signals with no peaks, flat MBS, all-zero
residual; rates 12000/24000/50000. GCI exact with a structured exception table; MBS/res bounds;
check trailing `-1/fs`, length, finite values, non-monotonic output allowed.

**`iaif`.** Core: S/V/N/D × 8 rates × 40 ms frame at 0.1 s; `p_vt` {0,1,default,default+10};
`p_gl` {0,1,default}; `d` {0, 0.5, 0.99, 0.999, 1}; `hpfilt` {0,1,2,3}; supplied filter
{empty, 1, 2, previous output}; frame lengths {0,1,p_vt,p_vt+1,p_vt+2,5 ms,25 ms,40 ms,100 ms}.
Full: frame start {0, 0.1 s, end - frame}; signal families; gain; NaN/Inf. All five outputs;
empty behavior when `length(x) <= p_vt`.

**`iaif_gci`.** Core: S/V × 8 rates × GCI lists {pipeline, empty, 1, 2, 3, duplicate, reversed,
0, n, >n, negative, NaN, Inf, fractional}; plus `p_vt/p_gl/d/hpfilt` variants. Full: all signal
families; 0.25/1 s; lists with 100+ entries, close pairs, long gaps, random. Check `a`/`ag`
column count equals the number of analysed GCIs and skipped frames match.

**`iaif_ola`.** Core: S/V × 8 rates × windows {25/5 ms default, 32/8 ms, 5/1 ms, 10/5 ms,
50/10 ms, 25/1 ms}; 0.1 s. Full: 0.25/1 s (0.5 s max at 96 kHz); window edges {empty, 1,
winLen-1, winLen, winLen+1, winShift=1}; `winShift` {0, negative, > winLen}; all parameter
variants. Check g/gd/a/ag shapes and zero regions.

**`lpcresidual`.** Core: S/V/N/D × 8 rates × {default, L=1, shift=1, order=0, order=1,
order=2, order=default+20, shift=L, shift=L+1}; 0.1 s. Full: durations 0,1,L-1,L,L+1,0.25/1/3 s;
`shift=0`; non-integer L/shift/order; order > L+1; constant; NaN/Inf. Check res and LPCcoeff
shape/values; `shift=0` must error, not hang.

**`maxlpresidual`.** Core: S/V/N/D × 8 rates × order {0,1,2,default,default+20,4*default}.
Full: durations 0,1,10,0.25/1/3 s; order > length; constant; NaN/Inf. Check res and the
empty-input `0` quirk.

**`chain`.** Core: S/V × 4 rates {8,16,44.1,96 kHz} × 0.1/0.25 s; one variant with maxlp in
polarity/GCI. Full: 3 signals × 8 rates × 0.25/1/3 s; forced F0; skipped stages on error. Every
stage compared in order.

### 2.4 Metrics

Current `expect_parity` checks shape, NaN positions, Inf values, and a max scaled error. That is
necessary but not sufficient. Add a stats layer used by every algorithm test:

- **Structure**: length, dims, orientation, class; exact for index outputs (polarity, F0, VUV,
  time, GCI); NaN/Inf pattern.
- **Numeric**: max error / reference peak; p50/p99 error; fraction bit-exact; max ULP distance;
  max absolute error; worst index.
- **Local error**: `|a-e| <= rtol*|e| + atol`, with `rtol` and `atol` derived per output. This
  catches a large error on a large element that a peak-scaled bound hides.
- **Per-column**: for `LPCcoeff`, `a`, `ag`, compute max error per frame/column; report the worst
  column. This localizes the first divergent frame.
- **GCI matching**: exact, within ±1 sample, misses, false alarms, max shift, count; replaces the
  single `differ` number in `gci_exceptions`. The exception table records all categories, so a
  changed GCI count cannot pass by staying under an old count.
- **Sensitivity control**: run MATLAB twice with a mid-frame sample perturbed by 1 ULP; save the
  output change. For a case that fails the tight bound, allow `|R-M| <= C * max(bound, self_delta)`
  only after the owner approves the rule. This separates "port bug" from "MATLAB itself is
  ill-conditioned". Do not use it to hide a systematic mismatch.

`tools/parity/report.R` writes a long CSV: group, case, output, n, n_diff, bit_exact,
max_rel_peak, p99, bound, headroom. The bounds review reads this file. A test asserts every
output's headroom is between 1.2× and 10× unless the output is in an approved exception list; that
prevents both a silently loosened bound and a stale bound that no longer matches reality.

### 2.5 Fixture metadata and naming

Every manifest gets:

```json
{
  "matlab": "25.2.0.2998904 (R2025b)",
  "cpu": "Apple M1 Pro",
  "threads": 10,
  "case": "speech_96k__pitch_hop5__len0p25",
  "group": "pitch_srh",
  "tier": "full",
  "axes": {"signal": "speech", "fs": 96000, "len_s": 0.25, "variant": "hop5"},
  "input_hash": "sha256:...",
  "sensitivity": {"res_self": 4.5e-4}
}
```

Case IDs encode the axes: `<input>__<variant>[__fs<rate>][__len<seconds>][__seed<n>]`. The input
blob is content-addressed under `tests/fixtures[-local]/inputs/<sha256>/x.bin.gz`; a case
references it by hash. Resampled/transformed inputs are saved once and reused by every group,
instead of each group carrying its own `inputs` copy. This is what keeps the committed tier under
50 MB.

### 2.6 Harness behavior

- `parity_tier()` reads `CVP_PARITY` (`core` default, `full`, `all`). `for_cases()` skips cases
  above the tier and counts them separately, so a missing tier is not mistaken for coverage.
- `alg_input()` memoizes by `(root, hash)` for the duration of a test run. The current code
  re-reads and re-slices the audio for every case.
- `fx_each()` takes a case descriptor list (id, group, input, params, tier) instead of a
  hand-written `variants` cell. The descriptor is the single source of truth; R reads the saved
  manifest, so the matrix is not duplicated in two languages.
- A `test-parity-coverage.R` reads all manifests and asserts the core matrix has at least one case
  for every (procedure × rate × family) cell declared in `tools/parity/matrix.csv`, and that every
  declared full cell exists when `CVP_PARITY=all`.
- Error fixtures save `stage` and `error_id` in addition to `fn="error"`; tests assert the stage,
  not just the group prefix. This closes the current hole where a failure in the preparing stage
  can satisfy a later stage's error test.
- A fixture-freshness test recomputes the descriptor hash from the committed scripts and fails if
  a manifest was generated from a different descriptor. This prevents stale fixtures after a
  parameter change.

### 2.7 Runtime benchmarking

Keep one benchmark grid, generated by MATLAB and compared with R:

- `tools/matlab/bench_parity.m`: all eight procedures × rates {8,16,22.05,32,44.1,48,96 kHz} ×
  lengths {0.5,1,2,5 s} × signals {speech, vowel}; median of 5 after one warm-up; one repetition
  at 96 kHz/5 s; write MATLAB version, CPU, `maxNumCompThreads`.
- `tools/bench/bench_parity.R`: same arguments on an installed build; write `matlab_s`, `r_s`,
  ratio, allocated MB.
- `tools/parity/cost.R`: combine the benchmark with the case list to print the expected generation
  time and storage before a full run.

Do not add a runtime pass/fail threshold. The numbers are for planning; a noisy CI threshold would
create false failures.

---

## 3. Implementation tasks

### Task 1: Tier and manifest

**Files:** modify `tools/matlab/fx_save.m`, `fx_each.m`, `fx_inputs.m`, `fx_root.m`; modify
`tests/testthat/helper-fixtures.R`, `helper-alg.R`; create `tests/testthat/test-parity-coverage.R`.

- [ ] Extend `fx_save` with the metadata block of §2.5; keep the existing field format for
      compatibility. Add `fx_meta()` and `fx_input_blob()`.
- [ ] Add `parity_tier()`; filter `for_cases()` by tier and record skipped counts.
- [ ] Memoize `alg_input()`.
- [ ] Write the coverage test against `tools/parity/matrix.csv`.
- [ ] Acceptance: the existing 427 algorithm cases still pass in `core`; `CVP_PARITY=full` runs
      both; the suite without local fixtures is visibly faster than 7 m 57 s.

### Task 2: Metrics and report

**Files:** create `tests/testthat/helper-metrics.R`, `tools/parity/report.R`; modify
`helper-bounds.R` and `expect_bound`.

- [ ] Implement `parity_stats()`, `expect_structure()`, `expect_detail()`, `expect_gci_match()`,
      `parity_report()`.
- [ ] Make `expect_bound()` record its stats; keep the existing assertion semantics.
- [ ] Replace `gci_exceptions` with the structured table (case, n, exact, within1, miss, fa,
      max_shift).
- [ ] Add unit tests for the metrics with synthetic known errors.
- [ ] Acceptance: report CSV for the current fixtures matches §1.1 within rounding; all tests
      pass; a deliberately perturbed output is classified by the right metric.

### Task 3: Rate sweep

**Files:** create `tools/parity/cases_rate.m`, `tests/testthat/test-parity-rate.R`; extend
`matrix.csv`.

- [ ] Core: 2 signals × 8 rates × 0.1 s, all procedures; use the saved input blob.
- [ ] Full: 3 signals × 8 rates × {0.25,1,3 s} with `iaif_ola` capped at 1 s for 96 kHz.
- [ ] Record the `polarity_reskew` NaN cases at 96 kHz as MATLAB behaviours, not R failures.
- [ ] Acceptance: coverage complete; failures are reported, not skipped; generation time under
      the §2.1 budget.

### Task 4: Parameter boundaries

**Files:** create one `tools/parity/cases_<procedure>.m` per procedure; test files or extend the
existing `test-alg-*.R`.

- [ ] Implement the per-procedure tables of §2.3, core first, full second.
- [ ] Save every output the MATLAB function returns, including matrices and the supplied filter.
- [ ] Acceptance: every parameter in the `.m` signature has at least default, minimum, and
      maximum/degenerate cases; `shift=0` and invalid orders error rather than hang.

### Task 5: Signal families and transformations

**Files:** create `tools/parity/signals.m`, `tools/parity/cases_signal.m`,
`tests/testthat/test-parity-signal.R`.

- [ ] Generate the families S/V/N/P/D/X/C/I/L/H deterministically in MATLAB; save the transformed
      input blob; identify them by hash.
- [ ] Cover gain, DC, inversion, SNR, clipping, silence, near-silence, chirp, impulse.
- [ ] Acceptance: same input reaches MATLAB and R bit for bit; no NaNs introduced by the
      transformation except where intended; no crashes.

### Task 6: Hostile GCI and window edges

**Files:** extend `tools/matlab/fx_iaif_gci.m`, `fx_iaif_ola.m`, `fx_lpcresidual.m`; create
`tests/testthat/test-parity-edge.R`.

- [ ] Run the hostile GCI list on every core input, not just `arctic_a0007`.
- [ ] Add window lengths around `winLen`, `winShift` 0/1/negative, `p_vt`/`p_gl` at 0 and above
      the frame length.
- [ ] Add `lpcresidual` `shift=0`, `order > L+1`, empty, one-sample.
- [ ] Acceptance: no hang, no out-of-bounds crash; MATLAB's error is recorded and R matches the
      stage.

### Task 7: High-rate characterization and triage

**Files:** create `tools/parity/triage.R`, `tools/reports/parity_matrix.csv` (generated, commit
only the summary).

- [ ] Run the full matrix. For every failure, compute: R error, MATLAB 1-ULP mid-frame
      sensitivity, autocorrelation sensitivity (`levinson(r+eps) - levinson(r)`), and the
      conditioning of the LPC polynomial.
- [ ] Classify each failure: `port_bug`, `matlab_ill_conditioned`, `fixture_mismatch`,
      `unsupported_rate`.
- [ ] Report the table to the owner. Do not change a bound or add an exception in this task.
- [ ] Acceptance: every full-matrix failure has a classification and evidence; the report names
      the first divergent frame for each.

### Task 8: Runtime benchmark

**Files:** create `tools/matlab/bench_parity.m`, `tools/bench/bench_parity.R`,
`tools/reports/matlab_runtime.csv`.

- [ ] Implement the grid of §2.7 and run it once on this machine.
- [ ] Acceptance: all eight procedures, all eight rates, four lengths; MATLAB version/CPU/threads
      recorded; R comparison table produced; no pass/fail threshold.

### Task 9: Documentation and workflow

**Files:** modify `tools/README.md`, `QUIRKS.md`; create `docs/parity-matrix.md`.

- [ ] Document `CVP_PARITY`, generation commands, tier sizes, and the runtime table.
- [ ] Add the high-rate LPC ceiling and the 96 kHz polarity NaN to `QUIRKS.md` once the owner
      accepts the classification.
- [ ] Acceptance: a new contributor can generate core, run core, run full, and read the report
      from the docs alone.

### Task 10 (optional): Deterministic fuzz

**Files:** create `tools/parity/fuzz.m`, `tools/parity/fuzz.R`.

- [ ] Fixed seed; 100 cases; random family, rate, length, gain, SNR, and valid parameters.
- [ ] Save only failures and summary statistics; keep the signal generator seed in the manifest.
- [ ] Acceptance: same seed reproduces the same case list; every failure is triaged by Task 7.

---

## 4. Budget and sequencing

| Phase | Cases | MATLAB generation | R test time | Storage |
|---|---:|---:|---:|---:|
| Core (Tasks 1-6) | ~120 new | 1-2 min + 30 s startup | +1-2 min | +8-10 MB |
| Full rate/params (Tasks 3-6) | ~700 | 10-15 min | 20-30 min | 200-500 MB local |
| Fuzz (Task 10) | 100 | 2-3 min | 5 min | ~50 MB local |
| Benchmark (Task 8) | 448 timings | 20-30 min | 10 min | CSV only |

Sequencing: Task 1 → 2 → 3 → 7 (pilot triage) → 4/5/6 → 8 → 9 → 10. Task 7 must run before the
full parameter matrix is locked, because its result decides which high-rate cases are hard
requirements.

The committed fixture budget stays at 50 MB. If the core design exceeds it, use the content
addressed input store and 0.1 s inputs; do not raise the budget without asking.

---

## 5. Decisions needed

1. **High-rate LPC-derived parity.** The pilot shows errors up to 0.64 of the reference peak at
   96 kHz for a periodic vowel, with the root cause isolated to the FFT autocorrelation and the
   Levinson amplification. Candidate decisions:
   - (a) Conditioning-aware exceptions: keep tight bounds where `max|k|`/conditioning is low; for
     ill-conditioned frames, assert structure and `|R-M| <= C * self_delta` with owner approval.
   - (b) Restrict the parity claim to rates ≤44.1 kHz for LPC-derived outputs and document the
     limitation; still run the higher rates as diagnostic-only.
   - (c) Try to match MATLAB's FFT bit for bit (FFTW 3.3.8 or a clone). This is a large project
     and may still fail; not recommended before (a)/(b).
   The plan defaults to (a) for evidence collection and (b) for the public claim until the owner
   decides.
2. **Committed size.** Approve the 10 MB core addition or a content-addressed store that
   deduplicates the repeated `res`/input blobs.
3. **Polarity intermediates.** Approve an internal `.polarity_detail()` (not exported) so the
   saved `res`, `Val1`, `Val2` fixtures become assertions instead of dead weight.
4. **MATLAB invocation.** `tools/matlab/run.sh` uses `-batch`; the measured one-liners used
   `-r ...; exit`. If `-batch` remains reliable for the batch runs, keep it; otherwise switch
   `run.sh` and record the change. Do not run two MATLAB instances at once for fixture
   generation.

---

## 6. Acceptance criteria

- Every public procedure has core cases covering all eight tabulated rates, at least three signal
  families, the default and at least three boundary arguments, and the documented error paths.
- The full matrix is generated in one MATLAB session in under 20 minutes and stored under
  `tests/fixtures-local/parity`; it is reproducible from the committed scripts and a fixed seed.
- The coverage test fails if a declared cell is missing; no absent fixture is silently skipped.
- Every output comparison uses the stats layer and writes a row to the parity report; the report
  is the source for bound changes.
- No bound is raised and no GCI exception is added without an owner-approved entry and the
  measured error in the report.
- The committed suite runs in under 5 minutes; the full suite is documented and runs in under
  30 minutes on this machine.
- `R CMD check` passes with the core fixtures; `QUIRKS.md` records the high-rate findings once
  classified.

---

## Reproducing the baseline

```sh
# Current fixture errors and bounds
Rscript /tmp/cvp_fidelity.R            # writes /tmp/cvp_fidelity.csv

# MATLAB runtime grid (one session)
cd ../covarep
matlab -nosplash -nodesktop -nojvm -noawt \
  -r "run('startup.m'); addpath('/tmp'); cvp_runtime; exit"

# Pilot at 11.025/48/96 kHz
matlab -nosplash -nodesktop -nojvm -noawt \
  -r "run('startup.m'); addpath('/tmp'); pilot_parity; exit"
Rscript /tmp/pilot_compare.R
```

These scripts are evidence, not committed tools; Tasks 3-8 turn them into
`tools/parity/*` and `tools/matlab/*` with the metadata and coverage assertions above.
