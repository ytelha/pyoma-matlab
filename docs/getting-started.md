# Getting started

## Install

```matlab
addpath(genpath(pwd));  % run from the pyoma-matlab repository root
```

Verify:

```matlab
sys = oma.sim.shearFrame('nDof', 3);
disp(sys.freqs)     % 3 frequencies -> the package is on the path
```

MATLAB R2019b or newer. No toolboxes required for the identification pipeline;
Signal Processing Toolbox only for filtering/decimation, Simulink only for the
`simulink/` layer.

---

## The five-step workflow

Every OMA analysis follows the same shape:

```
   geometry  ->  signals  ->  pre-processing  ->  identification  ->  stabilization
  (optional)                                                              |
                                                                     mode shapes
```

### Step 1 — Load your data

The toolbox takes an `(nSamples × nChannels)` array plus a sampling rate. How
you get there is up to you:

```matlab
raw = readmatrix('measurement.csv');
y   = raw(:, 2:end);            % column 1 was the time vector
fs  = 1 / mean(diff(raw(:,1)));
```

If you have no data yet, generate some with known answers:

```matlab
sys = oma.sim.shearFrame('nDof', 6, 'dampingRatios', [0.01 0.02]);
[y, t] = oma.sim.simulateAmbient(sys, 'samplingRate', 100, 'duration', 900);
```

### Step 2 — Wrap it in a `PreProcessSignals`

```matlab
prep = oma.PreProcessSignals(y, fs, ...
    'refChannels',   [1 4], ...      % projection references
    'accelChannels', 1:6, ...        % what each channel measures
    'setupName',     'north span');
```

**Reference channels** are the ones every mode gets projected onto. Pick
channels that participate in *all* the modes you care about — a channel sitting
at a node of mode 3 cannot serve as a reference for mode 3. Two or three
well-placed references are usually enough; using all channels is more accurate
but the Toeplitz/Hankel matrices grow proportionally.

**Measured quantity** matters because mode shapes must be converted to a common
basis (displacements) before they can be compared. Accelerations are divided by
−ω², velocities multiplied by i/ω. If you say nothing, all channels are assumed
to be accelerometers.

### Step 3 — Condition the signals

```matlab
prep.correctOffset();                 % always: remove DC
prep.decimateSignals(4);              % if fs is far above your band of interest
prep.filterSignals('lowpass', 12);    % optional band limiting
```

Decimation is the single highest-value step. SSI cost scales with the number of
samples *and* with the number of block rows needed to span the lowest mode's
period; halving the sampling rate roughly quarters the work. Decimate until
Nyquist sits just above your highest mode of interest.

Take a look before identifying:

```matlab
sp = oma.SignalPlot(prep);
sp.plotOverview();
```

Each peak in the first singular value of the PSD matrix is a mode. **If you
cannot count your modes in this plot, no amount of SSI tuning will find them.**

### Step 4 — Estimate correlations, then identify

```matlab
prep.corrBlackmanTukey(250);          % 250 lags

ssi = oma.BRSSICovRef(prep);
ssi.buildToeplitzCov('numBlockColumns', 120);
ssi.computeModalParams(60);
```

Three numbers to choose:

| Parameter | Meaning | How to pick it |
|---|---|---|
| `mLags` | correlation lags | long enough for the lowest mode's correlation to decay — roughly `10 × fs / f_min` |
| `numBlockColumns` | Toeplitz width | about `mLags/2`; must satisfy `numBlockRows + numBlockColumns ≤ mLags` |
| `maxModelOrder` | highest model order | 4–6× the number of modes you expect; you need spurious orders for stabilization to work |

Use **Blackman-Tukey**, not Welch. Welch's segment window introduces an
artificial damping that cannot be corrected afterwards, and damping is usually
the quantity you care most about getting right.

### Step 5 — Read the modes off the stabilization diagram

Manually:

```matlab
sd = oma.StabilCalc(ssi);
sd.calculateSoftCriteriaMatrices();
sd.calculateStabilizationMasks(oma.StabCriteria.recommended());
sd.plot();

sd.addMode(31, 2);                    % row 31 = model order 30, pole 2
[f, d, phi] = sd.getSelectedModalValues();
```

Or automatically:

```matlab
sc = oma.StabilCluster(ssi);
[f, d, phi] = sc.runAutomatic();
disp(sc.resultsTable());
```

The automatic path needs no thresholds: it separates physical from spurious
poles with 2-means on whitened difference features, clusters what survives with
average linkage, and keeps the populated clusters. See
[`algorithms.md`](algorithms.md) for the details.

---

## Reading a stabilization diagram

Identification is run at *many* model orders. Physical modes reappear at
essentially the same frequency, damping and shape at every order; numerical
artefacts jump around. Plotting all poles against model order makes the
physical modes visible as vertical columns.

A pole is marked **stable** when

1. it has at least one partner at the previous order passing **all** the active
   difference criteria at once (`dfMax`, `ddMax`, `dmacMax`), **and**
2. it passes all the absolute criteria itself (`dRange`, `mpcMin`, `mpdMax`,
   `MCMin`).

Tuning advice, in order of usefulness:

- **Tighten `dmacMax` before `dfMax`.** Mode-shape consistency separates
  physical from spurious poles far better than frequency alone. Two noise poles
  can easily land within 1 % in frequency; they almost never agree in shape.
- **Set `dRange` honestly.** Civil structures are 0.2–5 % damped. Anything
  outside that is either a numerical artefact or a measurement problem.
- **`mpcMin` / `mpdMax` catch complex shapes.** A physical mode of a lightly,
  proportionally damped structure is nearly real. `mpcMin = 0.85`,
  `mpdMax = 15°` are reasonable.
- **`MCMin` is the most physical criterion** and is only available from
  SSI-cov and SSI-data: it asks how much of the measured correlation the mode
  actually explains. Spurious modes contribute almost nothing even when they
  look numerically stable.

---

## Mode shapes in 3-D

You need two things: a geometry, and a mapping from channels to
(node, direction).

```matlab
g = oma.GeometryProcessor();
for k = 0:6
    g.addNode(num2str(k), [0, 0, k*3.0]);         % 3 m storey height
    if k > 0; g.addLine(num2str(k-1), num2str(k)); end
end

% [channel, node, azimuth_deg, elevation_deg]
prep.addChanDofs([(1:6).', (1:6).', zeros(6,1), zeros(6,1)]);

mp = oma.ModeShapePlot(g, prep, f, d, phi);
mp.draw(1);
mp.animate(1);
mp.saveAnimation(1, 'mode01.gif');
mp.macMatrix();                                    % auto-MAC sanity check
```

Directions are stored as **angles**, not axis labels, so an obliquely mounted
sensor resolves onto the global axes automatically — no manual pre-rotation.

The auto-MAC is worth a look every time: large off-diagonal values mean two
"modes" are really the same shape, which usually indicates over-selection or a
mode split across two clusters.

---

## Comparing two sets of modes

Against an FE model, a previous campaign, or another method:

```matlab
stats = oma.util.compareModes(fFE, dFE, phiFE, fId, dId, phiId);
```

Modes are paired by frequency proximity **and** shape similarity, so a missing
or extra mode cannot silently shift the whole comparison. You get printed
statistics, a MAC matrix with the accepted pairs marked, and a struct of the
differences.

---

## Common problems

**"Order cannot exceed N"** — the Toeplitz/Hankel matrix is too small. Increase
`numBlockColumns` (and therefore `mLags`), or lower `maxModelOrder`.

**Nothing stabilizes.** In order: check the SVD spectrum actually shows peaks;
check the analysis band contains them; increase `maxModelOrder`; loosen
`dmacMax` first. If the SVD spectrum is flat, the record has no identifiable
modes and no parameter choice will change that.

**Damping estimates scatter wildly.** Normal. Damping needs far more data than
frequency — hundreds of cycles of the mode in question. Lengthen the record
before touching any parameter.

**`SSIDataMC` warns "Could not solve the DARE".** The residual covariances are
degenerate, which happens with noise-free synthetic data. Use `oma.SSIData`
instead, or add a little measurement noise.

**Out of memory in SSI-data.** The Hankel matrix has one column per time step.
Decimate, or shorten the record, or use `oma.BRSSICovRef` — SSI-cov compresses
the data into correlations first and is far lighter.

---

## Where to go next

- [`examples/example01_singleSetupSSI.m`](../examples/example01_singleSetupSSI.m) — the full workflow, commented
- [`examples/example02_methodComparison.m`](../examples/example02_methodComparison.m) — SSI-cov vs SSI-data vs pLSCF
- [`examples/example03_simulinkOnline.m`](../examples/example03_simulinkOnline.m) — streaming identification
- [`api-reference.md`](api-reference.md) — every signature
- [`algorithms.md`](algorithms.md) — the mathematics
