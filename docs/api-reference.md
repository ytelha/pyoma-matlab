# API reference

Every class and function in the toolbox. All classes are **handle** classes —
methods mutate the object in place, matching the Python semantics.

---

## Result array layout

All identification classes fill the same arrays. **Row index = model order + 1**,
so row 1 holds model order 0 (always empty) and row `k` holds order `k−1`. This
keeps a 1:1 correspondence with the Python arrays.

| Property | Size | Units |
|---|---|---|
| `modalFrequencies` | `(maxOrder × nSolutions)` | Hz |
| `modalDamping` | `(maxOrder × nSolutions)` | % of critical |
| `eigenvalues` | `(maxOrder × nSolutions)` complex | — |
| `modeShapes` | `(nChannels × nSolutions × maxOrder)` complex | — |
| `modalContributions` | `(maxOrder × nSolutions)` or `[]` | — |

Unused entries are zero. Convenience accessor:

```matlab
[f, d, phi] = ssi.modesAtOrder(30);   % non-zero modes at order 30, sorted
```

---

## `oma.PreProcessSignals`

The signal container and pre-processing engine.

### Construction

```matlab
prep = oma.PreProcessSignals(signals, samplingRate, Name, Value, ...)
```

| Argument | Type | Meaning |
|---|---|---|
| `signals` | `(nSamples × nChannels)` | the measurement record |
| `samplingRate` | scalar | Hz |
| `'refChannels'` | vector | 1-based reference channels (default: all) |
| `'accelChannels'` | vector | acceleration channels |
| `'veloChannels'` | vector | velocity channels |
| `'dispChannels'` | vector | displacement channels |
| `'setupName'` | char | label |
| `'channelHeaders'` | cellstr | channel names |
| `'chanDofs'` | `(n × 4)` | `[channel, node, azimuth°, elevation°]` |
| `'startTime'` | datetime | first sample |
| `'F'` | `(nSamples × 1)` | measured excitation (ERA only) |

If none of accel/velo/disp is given, all channels are treated as accelerations.

### Dependent properties

`numAnalisedChannels`, `numRefChannels`, `totalTimeSteps`, `dt`, `duration`,
`t`, `nLines`, `mLags`, `nSegments`, `corrMatrix`, `psdMatrix`, `freqs`,
`lags`, `signalPower`, `signalRms`

### Signal conditioning

| Method | Description |
|---|---|
| `correctOffset()` | subtract each channel's mean |
| `preconditionSignals(method)` | centre and scale; `'iqr'` (default), `'range'`, `'std'` |
| `addNoise(amplitude, snr)` | add white Gaussian noise |
| `filterSignals(Name, Value)` | zero-phase IIR/FIR filtering **(Signal Processing Toolbox)** |
| `decimateSignals(factor, Name, Value)` | anti-alias then downsample **(Signal Processing Toolbox)** |
| `deleteChannels(channels)` | remove channels, re-index every list |
| `undo()` / `undoAvailable()` | revert the last modifying operation (5-deep) |
| `summary()` | one-line description |

`filterSignals` options: `'lowpass'`, `'highpass'`, `'order'`, `'ftype'`
(`'cheby1'`\|`'butter'`\|`'cheby2'`\|`'ellip'`\|`'brickwall'`), `'RpRs'`,
`'overwrite'`.

`decimateSignals` options: `'nyqRat'` (default 2.5, ≥ 2), `'highpass'`,
`'order'`, `'filterType'`.

### Spectral estimation

| Method | Returns |
|---|---|
| `corrBlackmanTukey(mLags, Name, Value)` | `(nCh × nRef × mLags)` — **recommended** |
| `corrWelch(mLags, Name, Value)` | same, via inverse FFT of Welch PSDs |
| `psdWelch(nLines, Name, Value)` | `(nCh × nRef × nLines/2+1)` complex |
| `psdBlackmanTukey(nLines, Name, Value)` | same, from windowed correlations |
| `correlation(mLags, method, ...)` | dispatcher |
| `psd(nLines, method, ...)` | dispatcher |
| `svPSD(nLines, ...)` | `(min(nCh,nRef) × nFreq)` singular values — the FDD view |

Options: `'nSegments'` (blocks for cross-validation / variance),
`'refsOnly'`, `'window'`, `'verbose'`.

Results are **cached**; any operation that modifies the signals clears the cache.

### Channel bookkeeping

`setRefChannels(ch)`, `addChanDofs(matrix)`

---

## `oma.ModalBase` (abstract)

Base class for every identification method. Provides the result layout,
`modesAtOrder(order)`, `summary()`, `saveState(fname)`, and the static helpers
`removeConjugates`, `integrateQuantities`, `rescaleModeShape`,
`discreteEigToModal(mu, fs)`.

---

## `oma.BRSSICovRef` — SSI-cov

```matlab
ssi = oma.BRSSICovRef(prep);
ssi.buildToeplitzCov(Name, Value);
ssi.computeModalParams(maxModelOrder, Name, Value);
```

### `buildToeplitzCov`

| Option | Default | Meaning |
|---|---|---|
| `'numBlockColumns'` | `floor((mLags−shift)/2)` | Toeplitz width in blocks |
| `'numBlockRows'` | = numBlockColumns | Toeplitz height in blocks |
| `'shift'` | 0 | lag offset of the first block column |
| `'numBlocks'` | `[]` | split the record for cross-validation |
| `'trainingBlocks'` | all | which blocks feed the estimate |
| `'verbose'` | true | |

Requires `numBlockRows + numBlockColumns + shift ≤ mLags`.

Sets `toeplitzMatrix`, `U`, `S`, `VT`.

### `computeModalParams`

| Option | Default | Meaning |
|---|---|---|
| `'maxModes'` | `[]` | truncate the observability pseudo-inverse ("Crystal Clear SSI") |
| `'algo'` | `'svd'` | or `'qr'` (faster, less robust) |
| `'modalContrib'` | true | also compute modal contributions |
| `'validationBlocks'` | `[]` | held-out blocks for cross-validated contributions |

### Lower-level

```matlab
[A, C, G]    = ssi.estimateState(order, maxModes, algo);
[f,d,phi,l]  = ssi.modalAnalysis(A, C, rescaleFun);
[Rsyn, rho]  = ssi.synthesizeCorrelation(A, C, G, validationBlocks);
T            = oma.BRSSICovRef.fillToeplitzMatrix(R, nL, nR, nbr, nbc, shift);
```

---

## `oma.SSIDataMC` / `oma.SSIData` — SSI-data

```matlab
ssi = oma.SSIDataMC(prep);          % with noise model + Kalman contributions
ssi = oma.SSIData(prep);            % classic: faster, no noise model

ssi.buildBlockHankel(numBlockRows, 'reducedProjection', true, 'verbose', true);
ssi.computeModalParams(maxModelOrder, 'synthSig', true, 'j', 5000);
```

`SSIData.computeModalParams` takes `'maxModes'` and `'algo'` instead.

### Lower-level

```matlab
[A,C,Q,R,S]      = ssi.estimateState(order);
[ysyn, rho]      = ssi.synthesizeSignals(A, C, Q, R, S, j);   % SSIDataMC only
H = oma.SSIDataMC.assembleHankelMatrix(y, refCh, nL, nR, p, q, N);
```

**Memory:** the Hankel matrix is `(q·nRef + (p+1)·nCh) × (nSamples − 2p)`.
`'reducedProjection', true` (default) avoids ever forming the full N-column
projection product.

---

## `oma.PLSCF` — poly-reference LSCF (PolyMAX)

```matlab
p = oma.PLSCF(prep);
p.buildHalfSpectra('nperseg', 512, 'beginFrequency', 0.5, 'endFrequency', 20);
p.computeModalParams(30, 'complexCoefficients', false);
```

| `buildHalfSpectra` option | Default | Meaning |
|---|---|---|
| `'nperseg'` | `prep.mLags` | correlation lags / FFT length |
| `'beginFrequency'` | 0 | lower band edge, Hz |
| `'endFrequency'` | Nyquist | upper band edge, Hz |
| `'windowDecay'` | 1e-3 | final value of the exponential window |
| `'numBlocks'` / `'trainingBlocks'` / `'weights'` | | cross-validation |

Order *n* yields up to *n × nRefChannels* poles, so keep `maxModelOrder` small
(20–40) and the band tight.

### Lower-level

```matlab
[alpha, beta]  = p.estimateModel(order, complexCoefficients);
[f,d,phi,lam]  = p.modalAnalysisStateSpace(alpha, beta);
```

---

## `oma.PRCE`

```matlab
p = oma.PRCE(prep);
p.buildCorrTensor(numCorrSamples);      % uses 2N+1 lags
p.computeModalParams(maxModelOrder);
```

---

## `oma.ERA` — input-output

Requires `prep.F` (the measured excitation).

```matlab
e = oma.ERA(prep);
e.calculateIRF();
e.buildHankelMatrix(numBlockColumns);
e.computeStateMatrices(maxModelOrder);
e.computeModalParams(maxModelOrder);
```

---

## `oma.StabCriteria`

```matlab
c = oma.StabCriteria('dfMax', 0.01, 'ddMax', 0.05, 'dmacMax', 0.02);
c = oma.StabCriteria.recommended();
```

**Difference criteria** (pole vs. previous order): `dfMax`, `ddMax`,
`dmacMax`, `devMin`, `dmtnMin`
**Absolute criteria** (single pole): `orderRange`, `dRange`, `mpcMin`,
`mpdMax`, `mtnMin`, `MCMin`, `stdfMax`, `stddMax`

`recommended()` = `dfMax 0.01`, `ddMax 0.05`, `dmacMax 0.02`,
`dRange [0.1 5]`, `mpcMin 0.85`, `mpdMax 15`.

---

## `oma.StabilCalc`

```matlab
sd = oma.StabilCalc(modalData, prepSignals);
sd.calculateSoftCriteriaMatrices(verbose);
sd.calculateStabilizationMasks(criteria);
sd.updateStabilizationMasks('dfMax', 0.02);
sd.plot('freqLim', [0 25], 'showSpec', true);
```

| Method | Purpose |
|---|---|
| `getStabilizationMask(name)` | logical mask by criterion name |
| `addMode(row, pole)` / `removeMode` / `clearModes` | manual selection |
| `getSelectedModalValues()` | `[f, d, phi, orders, mpc, mpd, mc]` |
| `resultsTable()` | selected modes as a `table` |
| `exportResults(fname)` | text export incl. mode shapes |

Computed arrays: `freqDiffs`, `dampDiffs`, `lambdaDiffs`, `MACDiffs`,
`MPDDiffs`, `MPDiffs` (3-D, `order × currentPole × previousPole`);
`MPCMatrix`, `MPDMatrix`, `MPMatrix` (2-D); `masks`, `nmasks`.

Static: `oma.StabilCalc.relDiffMatrix(prev, curr)`, `oma.StabilCalc.tPpf95(nu)`.

---

## `oma.StabilCluster`

Extends `StabilCalc` with fully automatic mode selection.

```matlab
sc = oma.StabilCluster(modalData);
[f, d, phi] = sc.runAutomatic(numModes);   % numModes = 0 -> automatic

% or stage by stage
sc.automaticClearing(numIter);
sc.automaticClassification(threshold, useStabil);
sc.automaticSelection(number);
sc.plotClusters();
```

Tunable: `numIter` (30), `weightLambda` (1), `weightMAC` (1).

Static, toolbox-free: `kmeans2(X, C0, nIter)`, `averageLinkage(D)`,
`flatClusterByDistance(Z, T, n)`.

---

## `oma.GeometryProcessor`

```matlab
g = oma.GeometryProcessor();
g.addNode(name, [x y z]);
g.addLine(nodeA, nodeB);
g.addSurface(a, b, c);
g.addParentChild(parent, child, [pAz pEl], [cAz cEl], factor);
g.rescaleGeometry(factor);
g.plot();

g = oma.GeometryProcessor.loadGeometry(nodeFile, lineFile, surfaceFile, pcFile);
g.saveGeometry(nodeFile, lineFile, surfaceFile, pcFile);
xyz = oma.GeometryProcessor.calcXYZ(azimuth, elevation, r);
```

---

## `oma.ModeShapePlot`

```matlab
mp = oma.ModeShapePlot(geometry, prep, f, d, phi);
mp.draw(k, 'phase', 0, 'showUndeformed', true);
mp.animate(k, 'nFrames', 40, 'nCycles', 3);
mp.saveAnimation(k, 'mode.gif');
[M, ax] = mp.macMatrix(doPlot);
U = mp.nodalDisplacements(k, phase);
```

Properties: `scaleFactor`, `amplitude`.

---

## `oma.SignalPlot`

```matlab
sp = oma.SignalPlot(prep);
sp.plotTimeseries(channels);
sp.plotPSD(nLines, channels, 'scale', 'db');
sp.plotCorrelation(mLags, channels, 'normalize', true);
sp.plotSVDSpectrum(nLines, 'numSV', 4);
sp.plotOverview(nLines);
```

---

## `oma.util.*`

| Function | Signature | Notes |
|---|---|---|
| `calculateMAC` | `MAC = calculateMAC(V1, V2)` | shapes in columns |
| `calculateMPC` | `MPC = calculateMPC(V)` | 1 = monophase |
| `calculateMPD` | `[MPD, MP] = calculateMPD(V, weighted, type)` | `'usv'`\|`'ortho'`\|`'arithm'`; MPD ≥ 0, MP ∈ [0,180] |
| `removeConjugates` | `idx = removeConjugates(lam, [], [], true)` | drops real, unstable and duplicate poles |
| `rescaleModeShape` | `phi = rescaleModeShape(phi, rotateOnly)` | |
| `integrateQuantities` | `v = integrateQuantities(v, accelCh, veloCh, omega)` | 1-based channels |
| `lqDecomp` | `[L, Q] = lqDecomp(A, mode, unique)` | `'full'` aliases `'reduced'` (NumPy behaviour) |
| `pairModes` | `[ia, ib, ua, ub] = pairModes(fA, fB, phiA, phiB, ...)` | frequency + MAC |
| `compareModes` | `stats = compareModes(fA, dA, phiA, fB, dB, phiB, ...)` | pairs, prints, plots |
| `crossPSD` | `[f, Pxy] = crossPSD(x, y, fs, win, nfft, noverlap, detrend)` | **SciPy** conjugation convention |
| `irfft` | `x = irfft(X, n)` | NumPy-equivalent |
| `percentile` | `p = percentile(x, q)` | no Statistics Toolbox |
| `progressBar` | `pb = progressBar(total, label, enabled)` | `pb.step()`, `pb.done()` |

> **`crossPSD` sign convention:** returns `conj(FFT(x)) .* FFT(y)`, which is
> SciPy's convention and the **conjugate** of MATLAB's built-in `cpsd`. pyOMA
> relies on the SciPy convention; substituting `cpsd` would flip every
> cross-spectrum phase and mirror the identified mode shapes.

---

## `oma.sim.*`

```matlab
sys = oma.sim.shearFrame('nDof', 6, 'mass', 1000, 'stiffness', 4e6, ...
                         'dampingRatios', [0.01 0.02], 'outputType', 'acc');
```

Returns `M K C A B Cout D freqs omega dampingRatios modeShapes rayleigh
nDof outputType outputDofs`. `freqs`, `dampingRatios` and `modeShapes` are the
**exact** ground truth.

```matlab
[y, t, f] = oma.sim.simulateAmbient(sys, 'samplingRate', 100, ...
    'duration', 600, 'forceStd', 100, 'forceDofs', [], ...
    'noiseLevel', 0.02, 'seed', 0, 'burnIn', 20);
```

Exact zero-order-hold integration — no solver-induced numerical damping.

---

## `oma.online.*`

```matlab
p = oma.online.defaultParams('order', 24, 'mLags', 60, 'refChannels', [1 3], ...
                             'maxModes', 12, 'fMin', 0.1, 'fMax', 45, ...
                             'zetaMin', 0.05, 'zetaMax', 15, ...
                             'windowSeconds', 60, 'updateSeconds', 10);

[f, zeta, phi, nModes, sv] = oma.online.ssiStep(buffer, fs, p);

[tracks, state] = oma.online.trackModes(f, zeta, phi, nModes, state, ...
                                        'freqTol', 0.03, 'macTol', 0.8);
```

`ssiStep` is `%#codegen`-tagged, fixed-size, and **never throws** — every
failure returns `nModes = 0`.

`trackModes` matches on frequency **and** MAC, which is what stops two closely
spaced modes from swapping tracks in a long monitoring series.

---

## Simulink

See [`simulink.md`](simulink.md).

| Function | Purpose |
|---|---|
| `omaBuildLibrary(outDir)` | build `omalib.slx` |
| `omaBuildStructureModel(Name, Value)` | plant-only model |
| `omaBuildOnlineModel(Name, Value)` | full online-OMA model |
| `omaStructureSFcn` | structural plant block |
| `omaAmbientSFcn` | excitation block |
| `omaOnlineSSISFcn` | streaming identification block |
| `omaModeTrackerSFcn` | mode tracking block |
