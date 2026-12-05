# pyOMA-MATLAB — Operational Modal Analysis for MATLAB & Simulink

A MATLAB/Simulink port of the core [pyOMA](https://github.com/pyOMA-dev/pyOMA)
toolbox (Marwitz, Zabel et al., Bauhaus-Universität Weimar).

Operational Modal Analysis identifies structural modal parameters — natural
frequencies, damping ratios and mode shapes — from **output-only** ambient
vibration measurements, without knowing the excitation. It is the standard
approach for large civil structures where artificial excitation is impractical.

In a simulation of a six-storey frame, the Python verification harness recovered **all six natural frequencies within 0.56%** of their analytical values using 300 seconds of vibration data at 100 Hz with 2% measurement noise. The report lists each identified frequency alongside its reference. [Per-mode results](docs/verification.md) · [Verification code](tests/verify_port.py)

This port covers the core pipeline: signal pre-processing, five identification
methods, stabilization diagrams with automatic mode selection, and mode-shape
post-processing — plus a Simulink layer that pyOMA has no equivalent of:
a structural plant simulator and streaming, real-time modal identification.

---

## Contents

| Document | What's in it |
|---|---|
| [`docs/getting-started.md`](docs/getting-started.md) | Install, five-minute walkthrough, first identification |
| [`docs/api-reference.md`](docs/api-reference.md) | Every class and function, with signatures |
| [`docs/algorithms.md`](docs/algorithms.md) | The mathematics behind each method |
| [`docs/simulink.md`](docs/simulink.md) | The block library, the models, online OMA |
| [`docs/pyoma-mapping.md`](docs/pyoma-mapping.md) | Python → MATLAB name map and every deliberate deviation |
| [`docs/verification.md`](docs/verification.md) | How the port was validated and what the results were |

---

## Install

```matlab
addpath(genpath(pwd));                    % from the repository root
savepath                                  % optional, to persist
```

**Requirements**

| | |
|---|---|
| MATLAB | R2019b or newer (uses `arguments` blocks, `xline`) |
| Required toolboxes | **none** — the whole identification pipeline runs on base MATLAB |
| Signal Processing Toolbox | only for `filterSignals` / `decimateSignals` |
| Simulink | only for the `simulink/` layer |

The correlation and PSD estimators, SVD/QR/eigen decompositions, k-means and
hierarchical clustering are all implemented in-package precisely so that the
core does not depend on any toolbox.

---

## Five-minute example

```matlab
% 1. A 6-storey shear frame with exactly known modal properties
sys = oma.sim.shearFrame('nDof', 6);
[y, t] = oma.sim.simulateAmbient(sys, 'samplingRate', 100, 'duration', 900);

% 2. Wrap the record
prep = oma.PreProcessSignals(y, 100, 'refChannels', [1 4], 'accelChannels', 1:6);
prep.correctOffset();
prep.corrBlackmanTukey(250);

% 3. Identify with SSI-cov at every model order up to 60
ssi = oma.BRSSICovRef(prep);
ssi.buildToeplitzCov('numBlockColumns', 120);
ssi.computeModalParams(60);

% 4. Pick the physical modes automatically (no thresholds to tune)
sc = oma.StabilCluster(ssi);
[f, d, phi] = sc.runAutomatic();
disp(sc.resultsTable());

% 5. Check against the ground truth
oma.util.compareModes(sys.freqs, sys.dampingRatios, sys.modeShapes, f, d, phi);
```

Runnable versions live in [`examples/`](examples/).

---

## What's included

### Identification methods

| Class | Method | Domain | Notes |
|---|---|---|---|
| `oma.BRSSICovRef` | SSI-cov | time | The workhorse. One SVD gives every model order. |
| `oma.SSIDataMC` | SSI-data | time | Better conditioned; yields noise covariances and Kalman-based modal contributions. |
| `oma.SSIData` | SSI-data (classic) | time | Faster; shift-invariance only, no noise model. |
| `oma.PLSCF` | pLSCF / PolyMAX | frequency | Exceptionally clean stabilization diagrams. |
| `oma.PRCE` | poly-reference complex exponential | time | Fast AR fit; good independent cross-check. |
| `oma.ERA` | Eigensystem Realisation | time | **Input-output** — needs a measured excitation. |

### Supporting classes

- `oma.PreProcessSignals` — the signal container: filtering, decimation, correlation (Blackman-Tukey and Welch), PSD, SVD spectrum, channel bookkeeping, caching
- `oma.StabilCalc` — stabilization criteria, masking, mode selection, plotting
- `oma.StabilCluster` — fully automatic three-stage mode selection
- `oma.StabCriteria` — the threshold parameter set
- `oma.GeometryProcessor` / `oma.ModeShapePlot` — 3-D geometry and animated mode shapes
- `oma.SignalPlot` — diagnostic plots
- `oma.util.*` — MAC, MPC, MPD, mode pairing and comparison, LQ, spectral helpers

### Simulink layer

- `oma.sim.shearFrame` / `oma.sim.simulateAmbient` — MATLAB-side plant and ambient simulation
- `omaStructureSFcn` — discrete-time structural plant block (exact ZOH)
- `omaAmbientSFcn` — white-noise excitation block
- `omaOnlineSSISFcn` — streaming SSI identification block
- `omaModeTrackerSFcn` — continuous mode tracking block
- `omaBuildLibrary` / `omaBuildStructureModel` / `omaBuildOnlineModel` — programmatic model builders
- `oma.online.ssiStep` — code-generation-ready identification kernel

Models and the library are **generated by scripts**, not shipped as binaries,
so they are reviewable in a diff and always match their sources.

---

## Verification

The port was validated by transliterating the MATLAB source back into NumPy
and diffing it against the real pyOMA on identical data. **54 of 54 checks
pass**; every algorithmic core (correlations, block-Toeplitz assembly, state
estimation, modal analysis, LQ, MAC/MPC/MPD, pLSCF normal equations) agrees to
machine precision — most to exactly 0.0.

End-to-end on a synthetic 6-DOF frame with 2 % measurement noise: all six
modes recovered, frequency error < 0.6 %, MAC > 0.99.

Details, including the two places where the port deliberately *fixes* a bug in
the Python original, are in [`docs/verification.md`](docs/verification.md).

Run the MATLAB test suite with:

```matlab
runAllTests
```

---

## Not included

Deliberately out of scope for this port (present in pyOMA):

- Variance / uncertainty quantification (`VarSSIRef`, `VarPLSCF`, `VarPreGERSSI`)
- Multi-setup merging (PoSER `MergePoSER`, PoGER `PogerSSICovRef`, PreGER `PreGERSSI`)
- The PyQt6 desktop GUI and the Jupyter widget frontend
- The pyvista mode-shape backend

The class hierarchy leaves room for these: a variance-estimating subclass would
extend `oma.BRSSICovRef` and set the `std` capability that `oma.StabilCalc`
already checks for.

---

## Relationship to the upstream Python toolbox

This is a **standalone repository**. It contains only the MATLAB/Simulink port —
no pyOMA Python source is vendored here, and nothing in this repo calls Python.

Upstream is [`pyOMA-dev/pyOMA`](https://github.com/pyOMA-dev/pyOMA). It is the
reference this port was written against, and the place to look when an
identification result is in dispute:

```bash
git clone https://github.com/pyOMA-dev/pyOMA.git
```

The port tracks upstream `master` at 2025-07-28. Every deliberate deviation
from Python behaviour — naming, indexing, and the handful of places where the
MATLAB implementation is not a literal translation — is catalogued in
[`docs/pyoma-mapping.md`](docs/pyoma-mapping.md). Check there first before
treating a numerical difference as a bug.

## License

GPL-3.0-or-later, matching the original pyOMA.

Original pyOMA © 2015–2025 Simon Marwitz, Volkmar Zabel, Andrei Udrea et al.,
Institute of Structural Mechanics, Bauhaus-Universität Weimar.

If you use this in published work, please cite the original toolbox:
<https://doi.org/10.5281/zenodo.14936576>
