# pyOMA → MATLAB mapping

Everything you need to translate a pyOMA script into this toolbox, plus every
place where the port deliberately differs.

---

## Naming conventions

| Python | MATLAB |
|---|---|
| `snake_case` methods and attributes | `camelCase` |
| `pyOMA.core.X` module | `oma.X` class |
| module-level functions in `Helpers.py` | `oma.util.*` |
| 0-based indices | **1-based** indices |
| `prep_signals.ref_channels = [0, 3]` | `prep.refChannels = [1 4]` |

Class names are unchanged so cross-referencing the Python source is direct.

---

## Result array layout

Both keep **row index = model order + 1**. Row 1 is model order 0 (empty),
row `k` is order `k−1`. Shapes are identical except for MATLAB's 1-based
indexing:

| Python | MATLAB |
|---|---|
| `modal_frequencies[order, :order]` | `modalFrequencies(order+1, 1:order)` |
| `mode_shapes[:, :order, order]` | `modeShapes(:, 1:order, order+1)` |
| `modal_damping[order, :]` | `modalDamping(order+1, :)` |

---

## Classes

| pyOMA | MATLAB | Status |
|---|---|---|
| `PreProcessingTools.PreProcessSignals` | `oma.PreProcessSignals` | ported |
| `PreProcessingTools.GeometryProcessor` | `oma.GeometryProcessor` | ported (core) |
| `PreProcessingTools.SignalPlot` | `oma.SignalPlot` | ported |
| `ModalBase.ModalBase` | `oma.ModalBase` | ported |
| `SSICovRef.BRSSICovRef` | `oma.BRSSICovRef` | ported |
| `SSIData.SSIDataMC` | `oma.SSIDataMC` | ported |
| `SSIData.SSIData` | `oma.SSIData` | ported |
| `PLSCF.PLSCF` | `oma.PLSCF` | ported (state-space modal analysis) |
| `PRCE.PRCE` | `oma.PRCE` | ported |
| `ERA.ERA` | `oma.ERA` | ported |
| `StabilDiagram.StabCriteria` | `oma.StabCriteria` | ported |
| `StabilDiagram.StabilCalc` | `oma.StabilCalc` | ported |
| `StabilDiagram.StabilCluster` | `oma.StabilCluster` | ported |
| `StabilDiagram.StabilPlot` | `oma.StabilCalc.plot` | merged into `StabilCalc` |
| `PlotMSH.ModeShapePlot` | `oma.ModeShapePlot` | ported (matplotlib backend) |
| `SSIData.SSIDataCV` | — | not ported (cross-validation) |
| `VarSSIRef.VarSSIRef` | — | not ported (UQ) |
| `VarPLSCF.VarPLSCF` | — | not ported (UQ) |
| `MultiSetupSSI.PreGERSSI` / `VarPreGERSSI` | — | not ported (multi-setup) |
| `SSICovRef.PogerSSICovRef` | — | not ported (multi-setup) |
| `PostProcessingTools.MergePoSER` | — | not ported (multi-setup) |
| `PlotMSHpv` | — | not ported (pyvista backend) |
| `pyOMA.GUI.*` | — | not ported (PyQt6 / Jupyter) |

---

## Methods

### PreProcessSignals

| Python | MATLAB |
|---|---|
| `correct_offset()` | `correctOffset()` |
| `precondition_signals(method)` | `preconditionSignals(method)` |
| `add_noise(amplitude, snr)` | `addNoise(amplitude, snr)` |
| `filter_signals(lowpass=, highpass=, ...)` | `filterSignals('lowpass',…,'highpass',…)` |
| `decimate_signals(factor, nyq_rat=)` | `decimateSignals(factor, 'nyqRat', …)` |
| `delete_channels(channels)` | `deleteChannels(channels)` |
| `corr_blackman_tukey(m_lags, n_segments=)` | `corrBlackmanTukey(mLags, 'nSegments', …)` |
| `corr_welch(m_lags, …)` | `corrWelch(mLags, …)` |
| `psd_welch(n_lines, …)` | `psdWelch(nLines, …)` |
| `psd_blackman_tukey(n_lines, …)` | `psdBlackmanTukey(nLines, …)` |
| `correlation(m_lags, method)` | `correlation(mLags, method)` |
| `psd(n_lines, method)` | `psd(nLines, method)` |
| `sv_psd(n_lines)` | `svPSD(nLines)` |
| `add_chan_dofs(chan_dofs)` | `addChanDofs(chanDofs)` |
| `undo()` | `undo()` |
| `num_analised_channels` | `numAnalisedChannels` |
| `total_time_steps` | `totalTimeSteps` |
| `corr_matrix` | `corrMatrix` |
| `m_lags` | `mLags` |

### BRSSICovRef

| Python | MATLAB |
|---|---|
| `build_toeplitz_cov(num_block_columns=, num_block_rows=, shift=)` | `buildToeplitzCov('numBlockColumns',…,'numBlockRows',…,'shift',…)` |
| `compute_modal_params(max_model_order, max_modes=, algo=, modal_contrib=)` | `computeModalParams(maxModelOrder, 'maxModes',…,'algo',…,'modalContrib',…)` |
| `estimate_state(order, max_modes, algo)` | `estimateState(order, maxModes, algo)` |
| `modal_analysis(A, C, rescale_fun)` | `modalAnalysis(A, C, rescaleFun)` |
| `synthesize_correlation(A, C, G, validation_blocks)` | `synthesizeCorrelation(A, C, G, validationBlocks)` |
| `_fill_toeplitz_matrix(...)` | `oma.BRSSICovRef.fillToeplitzMatrix(...)` (public) |
| `num_block_columns`, `U`, `S`, `V_T` | `numBlockColumns`, `U`, `S`, `VT` |

### SSIDataMC / SSIData

| Python | MATLAB |
|---|---|
| `build_block_hankel(num_block_rows, reduced_projection=)` | `buildBlockHankel(numBlockRows, 'reducedProjection', …)` |
| `compute_modal_params(max_model_order, j=, synth_sig=)` | `computeModalParams(maxModelOrder, 'j', …, 'synthSig', …)` |
| `estimate_state(order)` | `estimateState(order)` |
| `synthesize_signals(A, C, Q, R, S, j)` | `synthesizeSignals(A, C, Q, R, S, j)` |
| `_assemble_hankel_matrix(...)` | `oma.SSIDataMC.assembleHankelMatrix(...)` (public) |
| `P_i_ref`, `P_i_1`, `Y_i_i` | `PiRef`, `Pi1`, `Yii` |

### PLSCF

| Python | MATLAB |
|---|---|
| `build_half_spectra(nperseg=, begin_frequency=, end_frequency=, window_decay=)` | `buildHalfSpectra('nperseg',…,'beginFrequency',…,'endFrequency',…,'windowDecay',…)` |
| `estimate_model(order, complex_coefficients)` | `estimateModel(order, complexCoefficients)` |
| `modal_analysis_state_space(alpha, beta_l_i)` | `modalAnalysisStateSpace(alpha, betaLI)` |
| `compute_modal_params(max_model_order, complex_coefficients=)` | `computeModalParams(maxModelOrder, 'complexCoefficients', …)` |
| `selected_omega_vector`, `pos_half_spectra`, `factor_a` | `selectedOmegaVector`, `posHalfSpectra`, `factorA` |

### StabilCalc / StabilCluster

| Python | MATLAB |
|---|---|
| `calculate_soft_critera_matrices()` | `calculateSoftCriteriaMatrices()` (typo fixed) |
| `calculate_stabilization_masks(criteria)` | `calculateStabilizationMasks(criteria)` |
| `update_stabilization_masks(**kw)` | `updateStabilizationMasks('name', value, …)` |
| `get_stabilization_mask(name)` | `getStabilizationMask(name)` |
| `add_mode((row, pole))` | `addMode(row, pole)` |
| `get_selected_modal_values()` | `getSelectedModalValues()` |
| `export_results(fname)` | `exportResults(fname)` |
| `automatic_clearing(num_iter)` | `automaticClearing(numIter)` |
| `automatic_classification(threshold, use_stabil)` | `automaticClassification(threshold, useStabil)` |
| `automatic_selection(number)` | `automaticSelection(number)` |
| — | `runAutomatic(numModes)` (new convenience) |
| `masks['mask_stable']` | `masks.maskStable` |
| `mask_pre`, `mask_ad`, `mask_df`, `mask_dmac` | `maskPre`, `maskAd`, `maskDf`, `maskDmac` |

### Criteria field names

`df_max` → `dfMax`, `dd_max` → `ddMax`, `dmac_max` → `dmacMax`,
`d_range` → `dRange`, `mpc_min` → `mpcMin`, `mpd_max` → `mpdMax`,
`MC_min` → `MCMin`, `stdf_max` → `stdfMax`, `stdd_max` → `stddMax`,
`order_range` → `orderRange`

### Helpers

| Python (`pyOMA.core.Helpers`) | MATLAB |
|---|---|
| `calculateMAC(v1, v2)` | `oma.util.calculateMAC(v1, v2)` |
| `calculateMPC(v)` | `oma.util.calculateMPC(v)` |
| `calculateMPD(v, weighted, regression_type)` | `oma.util.calculateMPD(v, weighted, regressionType)` |
| `lq_decomp(a, mode, unique)` | `oma.util.lqDecomp(a, mode, unique)` |
| `calc_xyz(az, elev, r)` | `oma.GeometryProcessor.calcXYZ(az, elev, r)` |
| `simplePbar(total)` | `oma.util.progressBar(total, label, enabled)` |
| `ModalBase.remove_conjugates(...)` | `oma.util.removeConjugates(...)` |
| `ModalBase.rescale_mode_shape(...)` | `oma.util.rescaleModeShape(...)` |
| `ModalBase.integrate_quantities(...)` | `oma.util.integrateQuantities(...)` |
| `PostProcessingTools.pair_modes(...)` | `oma.util.pairModes(...)` |
| `PostProcessingTools.compare_modes(...)` | `oma.util.compareModes(...)` |

---

## Deliberate deviations

Everything below is an intentional difference, not an oversight.

### 1. Two bugs in the Python original are fixed

**`PRCE._build_w_lambda`.** The Python writes `W_matrix @ Lambda**ii` with
`Lambda = np.diag(mu)`. In NumPy `**` on an array is **element-wise**, and
`0**0 == 1`, so at `ii = 0` the expression evaluates to `W @ ones(n,n)` instead
of `W` — every column of the first block becomes the row sum of `W`. That
corrupts the residue fit and hence the PRCE mode shapes. The MATLAB port uses
the mathematically intended `W · diag(mu)^ii`.

**`PRCE._build_psi`.** The Python loop runs `for r in range(2*order)`, which
silently assumes exactly two reference channels. The MATLAB port uses the
general bound `order · nRefChannels`.

Both are flagged in the source with a `DEVIATION FROM pyOMA` comment.

### 2. `StabilPlot` merged into `StabilCalc`

pyOMA separates calculation from plotting because the PyQt6 GUI needs the split.
Without a GUI the separation is pure indirection, so `StabilCalc.plot()` does
the job.

### 3. `lqDecomp` mode names

pyOMA calls `lq_decomp(H, mode='full')`, but NumPy treats `'full'` as a
deprecated alias for `'reduced'` — so the Python actually gets the **economy**
factorisation. The MATLAB `lqDecomp` reproduces that (`'full'` aliases
`'reduced'`) and adds a genuine `'complete'` mode.

This is not cosmetic: taking `'full'` literally would allocate an `N×N` `Q`,
where `N` is the record length — around 800 GB for a 100k-sample record.

### 4. `crossPSD` instead of `cpsd`

MATLAB's built-in `cpsd(x,y)` returns `X · conj(Y)`; SciPy's `csd(x,y)` returns
`conj(X) · Y`. pyOMA relies on the SciPy convention. `oma.util.crossPSD`
implements SciPy's, from scratch with `fft`. Substituting `cpsd` would flip the
phase of every cross-spectrum and mirror the identified mode shapes.

### 5. Toolbox-free reimplementations

To keep the core dependency-free, the following are implemented in-package
rather than called from a toolbox:

| Instead of | The port uses |
|---|---|
| `scipy.signal.csd` / `cpsd` | `oma.util.crossPSD` |
| `numpy.fft.irfft` | `oma.util.irfft` |
| `scipy.signal.get_window` | `PreProcessSignals.getWindow` (periodic windows) |
| `numpy.percentile` / `prctile` | `oma.util.percentile` |
| `scipy.cluster.vq.kmeans2` | `oma.StabilCluster.kmeans2` |
| `scipy.cluster.hierarchy.linkage` | `oma.StabilCluster.averageLinkage` |
| `scipy.cluster.hierarchy.fcluster` | `oma.StabilCluster.flatClusterByDistance` |
| `scipy.stats.t.ppf` | `oma.StabilCalc.tPpf95` (Cornish-Fisher, or `tinv` if available) |

Only `filterSignals` / `decimateSignals` need a toolbox (Signal Processing), and
they say so with a clear error.

### 6. Masked arrays

NumPy masked arrays have no MATLAB equivalent. Masks are plain logical arrays
in `masks` / `nmasks`, and "excluded" entries in the difference matrices are
represented by `Inf` during reductions and `0` in storage — the same
`matrix == 0` sentinel pyOMA itself uses for "no partner at that slot".

### 7. Save/load

pyOMA uses `np.savez_compressed`. The port uses `save(fname, '-struct', s,
'-v7.3')`. Files are not interchangeable between the two.

### 8. New in the MATLAB port

- `oma.sim.*` — structural plant and ambient simulation with exact ground truth
- `oma.online.*` — streaming identification kernel and shape-aware mode tracking
- the entire Simulink layer
- `StabilCluster.runAutomatic()` — all three stages in one call
- `StabilCalc.resultsTable()` — results as a MATLAB `table`
- `ModeShapePlot.macMatrix()` — auto-MAC sanity check
- `SignalPlot.plotOverview()` — time history + SVD spectrum side by side

---

## Script translation example

**Python**

```python
from pyOMA.core import PreProcessSignals, BRSSICovRef, StabilCluster

prep = PreProcessSignals(signals, 128, ref_channels=[0, 3],
                         accel_channels=list(range(6)))
prep.correct_offset()
prep.decimate_signals(4)
prep.corr_blackman_tukey(200)

ssi = BRSSICovRef(prep)
ssi.build_toeplitz_cov(num_block_columns=95)
ssi.compute_modal_params(60)

sc = StabilCluster(ssi)
sc.automatic_clearing()
sc.automatic_classification()
sc.automatic_selection()
f, d, phi, *_ = sc.get_selected_modal_values()
```

**MATLAB**

```matlab
prep = oma.PreProcessSignals(signals, 128, 'refChannels', [1 4], ...
                             'accelChannels', 1:6);
prep.correctOffset();
prep.decimateSignals(4);
prep.corrBlackmanTukey(200);

ssi = oma.BRSSICovRef(prep);
ssi.buildToeplitzCov('numBlockColumns', 95);
ssi.computeModalParams(60);

sc = oma.StabilCluster(ssi);
[f, d, phi] = sc.runAutomatic();
```

The only substantive change is `ref_channels=[0, 3]` → `'refChannels', [1 4]`.
