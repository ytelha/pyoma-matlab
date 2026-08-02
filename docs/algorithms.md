# Algorithms

The mathematics behind each method, and why the implementation looks the way it
does. Notation follows Peeters & De Roeck (1999) and Reynders (2012).

---

## The common model

Every method here assumes the structure behaves as a linear time-invariant
system excited by unmeasured broadband noise. In discrete-time state-space form:

```
    x[k+1] = A x[k] + w[k]
    y[k]   = C x[k] + v[k]
```

with `x` the `n`-dimensional state, `y` the `nCh` measured outputs, and `w`, `v`
zero-mean white noise with covariances

```
    E[ [w;v] [w' v'] ] = [ Q  S ; S'  R ]
```

Identification means recovering `A` and `C` (and sometimes `Q`, `R`, `S`) from
`y` alone. The modal parameters then follow from the eigendecomposition of `A`.

### From discrete eigenvalues to modal parameters

If `A v = mu v`, the discrete-time pole `mu` maps to continuous time via
`lambda = ln(mu) · fs`, and

```
    a = |atan2(Im mu, Re mu)|
    b = ln|mu|
    f     = sqrt(a² + b²) · fs / (2*pi)        [Hz]
    zeta  = 100 · |b| / sqrt(a² + b²)          [% of critical]
```

The observed mode shape is `phi = C v`.

`oma.ModalBase.discreteEigToModal` implements this form (SSI-cov, SSI-data).
pLSCF, PRCE and ERA use the algebraically equivalent
`lambda = log(mu)·fs`, `f = |lambda|/2π`, `zeta = −100·Re(lambda)/|lambda|`.

### Which poles survive

`oma.util.removeConjugates` discards three kinds:

| Discarded | Test | Why |
|---|---|---|
| overdamped / real | `Im(mu) ≈ 0` | no oscillation — not a vibration mode |
| unstable | `\|mu\| > 1` | negative damping — physically impossible for a passive structure |
| conjugate duplicates | `mu_j ≈ conj(mu_i)` | each physical mode appears twice |

Comparisons use a tolerance (`rtol 1e-5`, `atol 1e-8`) rather than exact
equality, so different LAPACK builds produce identical pole sets.

### Mode shape normalisation

Two steps, always applied in this order:

1. **Integration to displacements.** Accelerometer channels are multiplied by
   `−1/ω²`, velocimeters by `i/ω`. Without this, a mixed sensor set produces
   shapes that cannot be compared or plotted.
2. **Scaling.** Divide by the largest-magnitude component, so it becomes
   exactly `1 + 0i`. OMA mode shapes have arbitrary scale; this is purely a
   convention that makes shapes from different orders and methods comparable.

---

## Correlation estimation

### Blackman-Tukey (recommended)

The direct unbiased estimator:

```
    R[tau]  =  1/(N − tau) · sum_k  y[k+tau] · y_ref[k]'
```

The `1/(N − tau)` denominator reverts the implicit rectangular window of the
finite record. **No taper is applied**, so no artificial damping is introduced.

This matters more than it sounds. Any window applied to a correlation function
adds a known exponential decay, which the identification then reports as
structural damping. pLSCF handles this by applying a *known* exponential window
and subtracting its effect analytically; Welch's segment taper cannot be undone
the same way.

Splitting the record into `nSegments` blocks and averaging gives both a
smoother estimate and — via the between-block variance — the raw material for
cross-validation and uncertainty quantification.

### Welch

FFT-based, then inverse-transformed back to correlations. Faster and smoother,
but the segment window biases damping. Provided for parity with pyOMA;
**not recommended for SSI or pLSCF.**

The scaling chain in `psdWelch` deliberately undoes SciPy's `'density'`
normalisation step by step (`× fs`, `÷ 2` for one-sided, `÷ 2` for zero-padding,
`× nLines` for short-segment energy loss) so the result sits on the same scale
as the Blackman-Tukey correlations.

---

## SSI-cov (`oma.BRSSICovRef`)

**Reference:** Peeters & De Roeck (1999), MSSP 13(6).

For the stochastic model above, the output correlations satisfy

```
    R[tau] = C · A^(tau−1) · G ,        G = E[x[k+1] y[k]']
```

so the block-Toeplitz matrix of correlations factors as

```
                 [ R_m    R_m-1  ...  R_1  ]
    T_{1|i}  =   [ R_m+1  R_m    ...  R_2  ]   =   O · Gamma
                 [  ...                    ]
                 [ R_2m-1 ...     ...  R_m ]
```

with `O = [C; CA; ...; CA^i]` the observability matrix and
`Gamma = [A^i G, ..., AG, G]` the stochastic controllability matrix.

A single truncated SVD `T = U S V'` then gives

```
    O     = U · sqrt(S)
    Gamma = sqrt(S) · V'
```

and `A` follows from the **shift-invariance** of `O` — deleting the first block
row of `O` and multiplying by `A` gives `O` with its last block row deleted:

```
    O_up · A = O_down       =>      A = pinv(O_up) · O_down
    C = O(1:nCh, :)
    G = Gamma(:, end−nRef+1:end)
```

**Why SSI-cov is fast.** Truncating `S` at successive orders reuses the *same*
SVD, so the entire stabilization diagram costs one SVD plus one small
eigendecomposition per order. This is the single most important structural
property of the method.

### Crystal Clear SSI

Passing `'maxModes'` additionally truncates the pseudo-inverse of `O_up` at
`maxModes` singular values. When the true number of modes is known, this
suppresses noise modes that would otherwise populate the higher orders.

### Modal contributions

`synthesizeCorrelation` resynthesises the correlation functions mode by mode
(Reynders 2012, Eq. 161). With `G_m = V^-1 G` the modal participation factors,
each conjugate pair contributes

```
    R_tau^(m) = sum over the pair of   phi_m · mu_m^tau · g_m
```

and the contribution of mode `m` is the normalised inner product with the
measured correlations, averaged over channel pairs:

```
    rho_m  =  mean over (i,j) of   <R_data, R_syn^(m)> / sqrt(<R_data,R_data> <R_syn,R_syn>)
```

This is the most *physical* stabilization criterion available: a spurious pole
can be numerically stable across orders yet explain essentially none of the
measured correlation.

---

## SSI-data (`oma.SSIDataMC`, `oma.SSIData`)

**Reference:** Peeters & De Roeck (1999); Van Overschee & De Moor (1996).

Instead of compressing the data into correlations, SSI-data works on the raw
time series. Past reference outputs `Y⁻` (q blocks) are stacked above future
outputs `Y⁺` (p+1 blocks) and scaled:

```
    H = [Y⁻ ; Y⁺] / sqrt(N)        (m × N, one column per time step)
```

An LQ decomposition `H = L Q` then makes the oblique projection of the future
onto the past trivially readable from the block structure:

```
    P_i = L(a+1:end, 1:a) · Q(1:a, :)        a = q · nRef
```

The SVD of `P_i` gives `O = U sqrt(S)` and the Kalman state sequence
`X_i = sqrt(S) V'`. Two variants then take over:

### `SSIDataMC` — least-squares state fit with a noise model

Solve

```
    [ X_{i+1} ; Y_{i|i} ] = [A ; C] · X_i + [w ; v]
```

in the least-squares sense. The residuals give the noise covariances directly:

```
    [Q S ; S' R] = rho · rho' ,   rho = [X_{i+1}; Y_{i|i}] − [A;C] X_i
```

With `Q`, `R`, `S` in hand, the steady-state Kalman gain follows from the
discrete algebraic Riccati equation, and running the modally decoupled filter
over the measured outputs synthesises each mode's contribution to the response
— the time-domain analogue of SSI-cov's correlation contributions.

### `SSIData` — shift-invariance only

Uses the same `O_up A = O_down` relation as SSI-cov. Faster, no noise model, no
Kalman filter, and immune to the degenerate-covariance failure that `SSIDataMC`
hits on noise-free synthetic data.

### The `reducedProjection` trick

`P_i = L21 · Q1` and `Q1` has orthonormal rows, so `L21` and `L21 Q1` have
identical singular values. Setting `'reducedProjection', true` (the default)
SVDs the small `L21` block and never forms the N-column product. The right
singular vectors are then unavailable, so the state sequence is recovered as
`X_i = pinv(O) P_i` instead — a small extra solve for a large memory saving.

### SSI-cov vs. SSI-data

| | SSI-cov | SSI-data |
|---|---|---|
| Data reduction | correlations first | none |
| Conditioning | squares the data | better conditioned |
| Memory | `O(nCh² · mLags)` | `O(m · nSamples)` |
| Speed | fast | slow |
| Noise model | no | yes (`SSIDataMC`) |
| Correlation-estimation bias | yes | no |

For most field data SSI-cov is the pragmatic default; SSI-data is worth the
cost when conditioning is marginal or the noise covariances are wanted.

---

## pLSCF / PolyMAX (`oma.PLSCF`)

**References:** Peeters et al. (2004), *Shock & Vibration* 11; Cauberghe (2004).

A frequency-domain method: fit a **right matrix-fraction description** to the
positive half spectra.

```
    H(omega)  =  ( sum_j z^j B_j ) · ( sum_j z^j A_j )^-1 ,     z = exp(i omega dt)
```

Writing the least-squares cost over all frequency lines and all output channels
gives normal equations in both `A_j` and `B_j`. Because `B_j` enters linearly
and separately per output channel, it can be **eliminated analytically**,
leaving reduced normal equations in the denominator coefficients alone:

```
    M = 2 · sum_l ( T_l − S_l^H R^-1 S_l )
```

with `R = X^H X`, `S_l = X^H Y_l`, `T_l = Y_l^H Y_l`, `X` the Vandermonde matrix
of `z^j` and `Y_l` built from the measured spectra. The factor 2 comes from the
derivative of the quadratic cost and applies to the whole channel sum.

Fixing the highest coefficient block to the identity (`alpha_p = I`) removes the
scaling ambiguity, and the remaining coefficients solve

```
    alpha_b = − M_aa^-1 M_ab
```

The polynomial is then converted to companion (state-space) form
(Reynders 2012, Lemma 2.2) and eigendecomposed.

### The exponential window

The correlation functions are truncated at `nperseg` lags, which leaks badly in
the frequency domain. pLSCF tapers them with an exponential window
`w[k] = exp(−k/tau)`, `tau = −nperseg / ln(decay)`.

That window adds an exactly known artificial damping `a = −1/tau`, which is
subtracted back out of every damping ratio:

```
    zeta = −100 · ( Re(lambda)/|lambda| − a·fs/(2*pi*f) )
```

Frequencies are unaffected. This is why pLSCF can use a taper where Welch-based
correlation estimation cannot: the taper here is chosen, known, and invertible.

### Real vs. complex coefficients

Verboven (2002) argues for complex coefficients on theoretical grounds. In
practice real coefficients give markedly cleaner stabilization diagrams, so
`complexCoefficients = false` is the default (as in pyOMA).

### Order counting

Order *n* produces up to *n × nRefChannels* poles — far more than SSI at the
same nominal order. Keep `maxModelOrder` in the 20–40 range and restrict the
analysis band: the polynomial only has to fit what you keep, so a tight band
around the modes of interest materially improves the diagram.

---

## PRCE (`oma.PRCE`)

The multi-reference generalisation of the classical Complex Exponential (Prony)
method. The free-decay response of an *n*-mode system satisfies an
auto-regressive recursion:

```
    sum_{j=0}^{p} B_j · R[k+j] = 0        for every k
```

Stacking this for many `k` and all channels gives an overdetermined linear
system for the matrix coefficients `B_j`, solved in the least-squares sense.
The eigenvalues of the resulting block companion matrix are the poles; the
residues, fitted against a Vandermonde matrix of those poles, give the shapes.

No SVD, no projection, no noise rejection — fast and simple, but noticeably
less robust than SSI on noisy data. Its value here is as an independent
cross-check with a completely different numerical path.

---

## ERA (`oma.ERA`)

**Reference:** Juang & Pappa (1985).

The one input-output method. Requires the measured excitation `F`. The FRF is
estimated by spectral division `Y(f)/F(f)` and inverse-transformed to impulse
responses (Markov parameters). Their Hankel matrix factors as `H = O Gamma`,
and `A` follows from shift-invariance — structurally identical to SSI-cov, with
impulse responses in place of correlation functions.

That equivalence is not a coincidence: under white excitation, output
correlation functions *are* impulse responses up to a scaling, which is why
SSI-cov is sometimes described as ERA applied to correlations.

**Limitation** (inherited from pyOMA): the FRF uses one Hamming window over the
whole record, with no averaging and no coherence weighting. Fine for clean
impact/shaker data, poor for noisy records.

---

## Stabilization criteria

### Soft (difference) criteria

For every pole at order `o`, its relative difference to *every* pole at order
`o−1`:

```
    D(i,j) = |p_j − c_i| / max(|p_j|, |c_i|)
```

Normalising by the **larger** magnitude keeps `D` symmetric and bounded in
[0,2], so a 1 % threshold means the same thing regardless of which pole is
bigger. This is computed for eigenvalues, frequencies, damping, mean phase, and
— as `1 − MAC` — for mode shapes.

A pole is stable when **one** partner at the previous order satisfies **all**
active criteria simultaneously. The distinction matters: taking `any` per
criterion and then `and`-ing would let a pole be called stable on frequency
against one partner and on shape against a different one.

### Hard (absolute) criteria

| Criterion | Rejects |
|---|---|
| `dRange` | implausible damping (outside ~0.2–5 % for civil structures) |
| `mpcMin` | complex shapes — a lightly, proportionally damped mode is nearly real |
| `mpdMax` | shapes whose components do not lie on one line in the complex plane |
| `MCMin` | modes that explain little of the measured correlation |
| `stdfMax`, `stddMax` | high-variance estimates (variance-estimating methods only) |

### MPC and MPD

**MPC** (Modal Phase Collinearity) is 1 for a perfectly real mode:

```
    MPC = |sum_i phi_i²|² / |sum_i phi_i conj(phi_i)|²
```

**MPD** (Mean Phase Deviation) fits a line through the shape components in the
complex plane by total least squares (SVD of the `[Re, Im]` matrix) and reports
the amplitude-weighted mean angular deviation from it, in degrees. 0° means
monophase.

MPD is returned in [0, 180] with a non-negative dispersion; `StabilCalc` folds
it back into [−90, 90] before differencing consecutive orders.

---

## Automatic mode selection (`oma.StabilCluster`)

**Reference:** Reynders, Houbrechts & De Roeck (2012), MSSP 29.

Three unsupervised stages, no thresholds to tune.

### Stage 1 — Clearing

Each pole is described by the vector of its **smallest** differences to the
previous order:

```
    [ d_lambda , d_f , d_zeta , d_MAC , d_MP ]
```

These are strictly positive and span several decades, so they are
log-transformed, then whitened (zero mean, unit variance per feature). A 2-means
split — initialised at −σ and +σ in every feature — separates "possibly
physical" from "certainly spurious". Physical poles have systematically smaller
differences, so the split needs no threshold.

The clearing threshold for stage 2 is then the **95th percentile** of
`d_lambda + d_MAC` among the retained poles.

### Stage 2 — Classification

The surviving poles are clustered with **average linkage** on

```
    d_ij  =  w_lambda · |lambda_i − lambda_j| / max(|lambda_i|,|lambda_j|)
           + w_MAC    · (1 − MAC(phi_i, phi_j))
```

cut at the stage-1 threshold. Each cluster is one candidate physical mode.

Combining pole distance with shape dissimilarity is what lets the method
separate two closely spaced modes: they may be 1 % apart in frequency but have
MAC ≈ 0.

### Stage 3 — Selection

Clusters are split by 2-means on their **population**. Real modes appear at
nearly every model order and so form large clusters; spurious ones appear
sporadically. From each retained cluster the **multivariate median** pole is
returned: repeatedly discard whichever of frequency/damping lies furthest from
its median until one pole remains.

Passing `runAutomatic(N)` overrides stage 3 and keeps the N most populated
clusters instead.

Both `kmeans2` and `averageLinkage` are implemented inside `StabilCluster`, so
the automatic path needs no Statistics and Machine Learning Toolbox.

---

## Mode pairing and comparison

`oma.util.pairModes` greedily matches two mode sets using **both**

```
    delta(i,j) = |f_B,j − f_A,i| / (0.5 · (f_B,j + f_A,i))     < freqThresh
    MAC(i,j)                                                    > macThresh
```

Ambiguities — where one mode is the best match for two others — are resolved in
favour of the highest MAC. Rejected candidates still consume their row and
column, so a mode is never paired twice.

Requiring shape agreement as well as frequency proximity is what prevents the
comparison silently crossing over two adjacent modes.

---

## Online SSI (`oma.online.ssiStep`)

The streaming kernel is SSI-cov applied to a sliding window: detrend, estimate
correlations, build the Toeplitz matrix, SVD, shift-invariance, eigendecompose,
filter poles by frequency and damping band, sort, zero-pad to a fixed width.

Three design constraints distinguish it from the batch class:

1. **Fixed-size output.** Simulink signal widths must be constant, so results
   are zero-padded to `maxModes` and a separate `nModes` reports how many are
   real.
2. **Never throws.** A streaming block that errors kills the whole simulation.
   Every failure mode — window too short, rank-deficient Toeplitz matrix, no
   physical poles — returns `nModes = 0`.
3. **Code-generation compatible.** No classes, no dynamic growth, `%#codegen`
   tagged, so it can be compiled into a MATLAB Function block or C.

### Choosing the window length

The window must contain enough cycles of the **lowest** mode for its correlation
function to be estimable. The usual guidance is 200–1000 cycles for damping to
settle — at 1 Hz that is 200–1000 s. Frequency estimates converge much sooner
than damping ones, so a window that gives clean frequencies may still give
scattered damping.

Shorter windows track structural change faster at the cost of noisier
estimates. That trade-off is the central design decision in any continuous
monitoring installation.

---

## References

- Peeters & De Roeck (1999). Reference-based stochastic subspace identification for output-only modal analysis. *MSSP* 13(6), 855–878.
- Van Overschee & De Moor (1996). *Subspace Identification for Linear Systems*. Kluwer.
- Peeters, Van der Auweraer, Guillaume & Leuridan (2004). The PolyMAX frequency-domain method. *Shock and Vibration* 11, 395–409.
- Cauberghe (2004). *Applied Frequency-Domain System Identification in the Field of Experimental and Operational Modal Analysis*. PhD thesis, VUB.
- Reynders (2012). System identification methods for (operational) modal analysis. *Arch. Comput. Methods Eng.* 19, 51–124.
- Reynders, Houbrechts & De Roeck (2012). Fully automated (operational) modal analysis. *MSSP* 29, 228–250.
- Döhler & Mevel (2013). Efficient multi-order uncertainty computation for stochastic subspace identification. *MSSP* 38(2), 346–366.
- Juang & Pappa (1985). An eigensystem realization algorithm for modal parameter identification. *J. Guidance* 8(5), 620–627.
