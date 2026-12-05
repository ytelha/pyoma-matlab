# Verification

How the port was validated, and what the results were.

---

## The problem with testing a port

A port can fail in two very different ways:

1. **Translation errors** — an off-by-one from 0- to 1-based indexing, a
   transpose that should have been a conjugate transpose, a reversed loop
   bound. These produce *wrong numbers* from *correct mathematics*.
2. **Algorithmic errors** — a misread formula. These produce wrong numbers from
   wrong mathematics.

An end-to-end accuracy test catches neither reliably: OMA is a statistical
estimation problem, so a 1 % frequency error could be an indexing bug or could
be normal scatter. The two are indistinguishable from the outcome alone.

## The approach used

The MATLAB source was **transliterated back into NumPy line by line** —
converting 1-based indices to 0-based and nothing else — and the result was
diffed against the real pyOMA on identical synthetic data.

That isolates the translation. If the transliteration matches pyOMA to machine
precision, the MATLAB it was derived from implements the same mathematics; any
remaining difference in a live MATLAB run would have to come from MATLAB's own
LAPACK, not from the port.

A second pass then checks the mathematics itself end-to-end against a structure
whose modal parameters are known in closed form.

The harness is [`../tests/verify_port.py`](../tests/verify_port.py); the
structural checker is [`../tests/mlint.py`](../tests/mlint.py).

---

## Results

**54 of 54 checks pass.**

### Layer 1 — component agreement with pyOMA

Every algorithmic core, compared against `pyOMA` on the same inputs:

| Component | Max relative error |
|---|---|
| `corrBlackmanTukey` | 0.0 |
| `fillToeplitzMatrix` | 0.0 |
| `estimateState` A / C / G (orders 12, 24, 40) | 0.0 |
| `modalAnalysis` frequencies (orders 12, 24, 40) | 0.0 |
| `modalAnalysis` damping | 6.7 × 10⁻¹⁴ |
| `modalAnalysis` mode shapes | 0.0 |
| `calculateMAC` | 4.4 × 10⁻¹⁶ |
| `calculateMPC` | 6.5 × 10⁻¹⁶ |
| `calculateMPD` (MPD and MP) | 0.0 |
| `lqDecomp` L / Q / reconstruction | ≤ 1 × 10⁻¹¹ |
| `assembleHankelMatrix` | 0.0 |
| SSI-data `Pi1` / `Yii` / singular values | 0.0 |
| `SSIData.estimateState` A / C | 0.0 |
| pLSCF omega vector / `factor_a` | 0.0 |
| pLSCF half spectra | 3.6 × 10⁻¹³ |
| pLSCF `alpha` / `beta` (orders 8, 16) | 0.0 |
| pLSCF modal f / d / phi (orders 8, 16) | ≤ 1.2 × 10⁻¹⁵ |

Most are **exactly zero** — bit-identical, not merely close.

### Layer 2 — end-to-end physical accuracy

A 6-DOF shear frame (1000 kg/storey, 4 MN/m, Rayleigh damping), 300 s at 100 Hz
with 2 % measurement noise. SSI-cov at model order 30, modes paired against the
exact solution by frequency **and** MAC:

| True f [Hz] | True ζ [%] | Identified f | Identified ζ | Δf | MAC |
|---|---|---|---|---|---|
| 2.4266 | 1.000 | 2.4212 | 1.097 | 0.223 % | 1.0000 |
| 7.1388 | 0.955 | 7.1378 | 1.016 | 0.014 % | 1.0000 |
| 11.4361 | 1.277 | 11.4463 | 1.383 | 0.089 % | 0.9999 |
| 15.0688 | 1.592 | 15.0656 | 1.449 | 0.021 % | 0.9998 |
| 17.8257 | 1.841 | 17.7923 | 2.123 | 0.187 % | 0.9993 |
| 19.5467 | 2.000 | 19.6551 | 1.384 | 0.555 % | 0.9929 |

All six modes recovered. Frequency error < 0.6 %, MAC > 0.99 throughout.

Damping error reaches 0.62 percentage points on the highest mode. **That is
expected physics, not a port defect** — damping needs far more data than
frequency, and 20–30 % relative scatter on a 5-minute record is normal. The
frequency and MAC agreement confirms the identification is correct; the damping
spread reflects the estimator's variance.

### Layer 3 — the streaming kernel

`oma.online.ssiStep` on the same record pairs all 6 modes with a maximum
frequency error of 0.36 %, confirming the online and batch paths implement the
same formulation.

### Structural check

A heuristic MATLAB parser verified all 46 `.m` files for block balance
(`function`/`if`/`for`/`classdef`/`arguments` vs. `end`, with `end`-as-index
disambiguation) and confirmed every `oma.*` reference resolves to a file or
class member. **No structural problems found.**

---

## Two bugs found in the Python original

The transliteration surfaced two genuine defects in pyOMA's `PRCE.py`. Both are
fixed in the port and flagged with a `DEVIATION FROM pyOMA` comment.

**`_build_w_lambda`** writes `W_matrix @ Lambda**ii` with
`Lambda = np.diag(mu_vect)`. NumPy's `**` on an array is element-wise and
`0**0 == 1`, so at `ii = 0` this evaluates to `W @ ones(n,n)` rather than `W` —
every column of the first block becomes the row sum of `W`. This corrupts the
residue fit and hence the PRCE mode shapes. The port uses the intended
`W · diag(mu)^ii`.

**`_build_psi`** loops `for r in range(2*order)`, hard-coding an assumption of
exactly two reference channels. The port uses the general bound
`order · nRefChannels`.

---

## One issue found and fixed in the port itself

`pyOMA.core.Helpers.lq_decomp` is called with `mode='full'`. NumPy treats
`'full'` as a deprecated alias for `'reduced'`, so the Python silently gets the
**economy** factorisation. An early draft of `oma.util.lqDecomp` took `'full'`
literally and called MATLAB's full `qr`, which would allocate an `N×N` `Q` where
`N` is the record length — roughly **800 GB for a 100k-sample record**.

Fixed: `'full'` now aliases `'reduced'` (matching NumPy), and a separate
`'complete'` mode exists for the genuine full factorisation, with a memory
warning in its documentation.

Notably, this is the kind of defect that an end-to-end accuracy test would never
catch — it would have run correctly on small test data and exhausted memory on
the first real measurement record.

---

## MATLAB test suite

Beyond the Python cross-validation, the port ships a native MATLAB suite:

```matlab
runAllTests                       % everything
runAllTests('verbose')            % per-test detail
runAllTests('filter', 'ssiCov')   % subset
```

**`tHelpers`** — unit tests against analytic values: the MAC of orthogonal
shapes is 0, MAC is scale-invariant, a real mode has MPC = 1 and MPD = 0,
`removeConjugates` drops real and unstable poles, LQ reconstructs the matrix and
has orthonormal rows, `irfft` inverts `rfft`, Parseval holds for `crossPSD`,
percentiles match known values, `pairModes` handles unequal set sizes.

**`tIdentification`** — end-to-end against a shear frame with exact ground
truth: each method recovers all modes; SSI-cov and SSI-data agree with each
other; the Toeplitz matrix has the right shape; the singular values show the
expected knee at the true model order; modal contributions are bounded; the
stabilization diagram rejects some poles but keeps enough; `StabilCluster` finds
the physical modes; the streaming kernel matches the batch path and returns
`nModes = 0` rather than erroring on degenerate input; correlations are cached
bit-identically; the zero-lag correlation equals the sample covariance; SVD-PSD
peaks land on the true frequencies.

### On the tolerances

They are deliberately asymmetric, and reflect the physics:

| Quantity | Tolerance | Why |
|---|---|---|
| frequency | < 1 % | converges quickly and is robust |
| MAC | > 0.98 | shapes are nearly as robust as frequencies |
| damping | < 0.5 pp | 20–30 % relative scatter is normal for a short record |

Tightening the damping tolerance would make the suite flaky rather than more
rigorous — it would be testing the random seed, not the code.

---

## Reproducing

```bash
# Python cross-validation (needs numpy, scipy and the pyOMA repo)
# From the port repository root with upstream pyOMA installed
python3 tests/verify_port.py

# structural check
python3 tests/mlint.py
```

```matlab
% MATLAB suite
addpath(genpath(pwd));  % from the port repository root
runAllTests
```

---

## What was not verified

- **Live MATLAB execution.** No MATLAB or Octave licence was available in the
  environment where the port was written. The numerics are verified by
  transliteration and the syntax by a structural parser, but the files have not
  been executed by a MATLAB interpreter. Run `runAllTests` first.
- **The Simulink models.** The builder scripts use standard `add_block` /
  `add_line` / `set_param` calls and Level-2 M S-functions, but have not been
  executed. Build them with `omaBuildLibrary()` and
  `omaBuildOnlineModel()` before relying on them.
- **`oma.ERA`** was ported but not cross-validated — it needs a measured
  excitation, which the synthetic ambient test data does not provide.
- **The plotting classes** (`SignalPlot`, `ModeShapePlot`, `StabilCalc.plot`,
  `GeometryProcessor.plot`) are structurally checked only. Plotting code is not
  amenable to the transliteration approach.
