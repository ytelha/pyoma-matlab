"""
Verification harness for the MATLAB port of pyOMA.

Strategy: transliterate the MATLAB source line-by-line into NumPy (converting
1-based indexing back to 0-based), then compare against the real pyOMA on the
same synthetic data. Any discrepancy is an error introduced by the port, not
by the language.
"""
import sys, os
sys.path.insert(0, '/sessions/peaceful-intelligent-allen/mnt/pyOMA')
import numpy as np
import scipy.linalg
import logging
logging.disable(logging.CRITICAL)

from pyOMA.core.PreProcessingTools import PreProcessSignals
from pyOMA.core.SSICovRef import BRSSICovRef
from pyOMA.core.SSIData import SSIDataMC, SSIData
from pyOMA.core.PLSCF import PLSCF
from pyOMA.core.Helpers import calculateMAC, calculateMPC, calculateMPD, lq_decomp
from pyOMA.core.ModalBase import ModalBase

RESULTS = []
def check(name, a, b, tol=1e-9, rel=True):
    a = np.asarray(a); b = np.asarray(b)
    if a.shape != b.shape:
        RESULTS.append((name, 'FAIL', f'shape {a.shape} vs {b.shape}'))
        return False
    d = np.abs(a - b)
    if rel:
        scale = np.maximum(np.abs(a), np.abs(b))
        scale[scale == 0] = 1
        err = np.max(d / scale)
    else:
        err = np.max(d)
    ok = err <= tol
    RESULTS.append((name, 'PASS' if ok else 'FAIL', f'max err = {err:.3e}'))
    return ok

# ===========================================================================
# 1. Synthetic shear frame (transliteration of oma.sim.shearFrame)
# ===========================================================================
def shear_frame(n=6, mass=1000.0, stiff=4e6, zr=(0.01, 0.02)):
    M = np.eye(n) * mass
    K = np.zeros((n, n))
    for i in range(n):
        K[i, i] += stiff
        if i < n - 1:
            K[i, i] += stiff
            K[i, i+1] = -stiff
            K[i+1, i] = -stiff
    lam, Phi = scipy.linalg.eigh(K, M)
    omega = np.sqrt(lam)
    srt = np.argsort(omega); omega = omega[srt]; Phi = Phi[:, srt]
    for j in range(n):
        Phi[:, j] /= np.sqrt(Phi[:, j] @ M @ Phi[:, j])
        if Phi[np.argmax(np.abs(Phi[:, j])), j] < 0:
            Phi[:, j] = -Phi[:, j]
    w1, w2 = omega[0], omega[-1]
    A2 = np.array([[1/(2*w1), w1/2], [1/(2*w2), w2/2]])
    alpha, beta = np.linalg.solve(A2, np.array(zr))
    C = alpha*M + beta*K
    zeta = 0.5*(alpha/omega + beta*omega)
    Minv = np.linalg.inv(M)
    Z = np.zeros((n, n)); I = np.eye(n)
    A = np.block([[Z, I], [-np.linalg.solve(M, K), -np.linalg.solve(M, C)]])
    B = np.vstack([Z, Minv])
    Cout = np.hstack([-np.linalg.solve(M, K), -np.linalg.solve(M, C)])
    D = Minv
    return dict(n=n, A=A, B=B, Cout=Cout, D=D, freqs=omega/2/np.pi,
                zeta=zeta*100, Phi=Phi)

def simulate(sys, fs=100.0, dur=300.0, burn=20.0, fstd=100.0, noise=0.02, seed=42):
    dt = 1/fs
    nb, nk = int(burn*fs), int(dur*fs)
    nT = nb + nk
    n = sys['n']; A = sys['A']; B = sys['B']
    nx = A.shape[0]
    rng = np.random.default_rng(seed)
    f = fstd * rng.standard_normal((nT, n))
    Maug = np.block([[A, B], [np.zeros((n, nx+n))]]) * dt
    E = scipy.linalg.expm(Maug)
    Ad, Bd = E[:nx, :nx], E[:nx, nx:]
    x = np.zeros(nx)
    y = np.zeros((nT, sys['Cout'].shape[0]))
    for k in range(nT):
        y[k] = sys['Cout'] @ x + sys['D'] @ f[k]
        x = Ad @ x + Bd @ f[k]
    y = y[nb:]
    if noise > 0:
        y = y + noise * np.sqrt(np.mean(y**2, 0)) * rng.standard_normal(y.shape)
    return y

sys_ = shear_frame(6)
fs = 100.0
y = simulate(sys_, fs=fs, dur=300.0)
print(f'data: {y.shape},  true freqs = {np.round(sys_["freqs"],4)}')
print(f'                  true zeta  = {np.round(sys_["zeta"],4)}\n')

ref_channels = [0, 3]          # MATLAB [1 4]

# ===========================================================================
# 2. Correlation functions:  MATLAB corrBlackmanTukey  vs  pyOMA
# ===========================================================================
prep = PreProcessSignals(y, fs, ref_channels=ref_channels,
                         accel_channels=list(range(6)))
m_lags = 200
R_py = prep.corr_blackman_tukey(m_lags)

def matlab_corr_bt(y, ref_idx, m_lags, n_seg=1):
    """Transliteration of oma.PreProcessSignals/corrBlackmanTukey."""
    N, nL = y.shape
    nR = len(ref_idx)
    nBlock = N // n_seg
    acc = np.zeros((n_seg, nL, nR, m_lags))
    for b in range(n_seg):
        blk = y[b*nBlock:(b+1)*nBlock, :]
        for lag in range(m_lags):
            ya = blk[lag:nBlock, :]
            yr = blk[0:nBlock-lag, :][:, ref_idx]
            acc[b, :, :, lag] = (ya.T @ yr) / (nBlock - lag)
    return acc.mean(0)

R_ml = matlab_corr_bt(y, ref_channels, m_lags)
check('corrBlackmanTukey', R_ml, R_py, 1e-12)

# ===========================================================================
# 3. Block-Toeplitz assembly:  MATLAB fillToeplitzMatrix  vs  pyOMA
# ===========================================================================
def matlab_fill_toeplitz(R, nL, nR, nbr, nbc, shift=0):
    """Transliteration of oma.BRSSICovRef.fillToeplitzMatrix (1-based -> 0-based)."""
    T = np.zeros((nL*(nbr+1), nR*nbc))
    for ii in range(nbc):                    # MATLAB ii = 0:nbc-1
        tau = nbc - ii + shift               # MATLAB tau (1-based lag)
        T[0:nL, ii*nR:(ii+1)*nR] = R[:, :, tau-1]
    for i in range(1, nbr+1):                # MATLAB i = 1:nbr
        prev = (i-1)*nL
        T[i*nL:(i+1)*nL, nR:nR*nbc] = T[prev:prev+nL, 0:nR*(nbc-1)]
        tau = nbc + i + shift
        T[i*nL:(i+1)*nL, 0:nR] = R[:, :, tau-1]
    return T

nbc = nbr = 95
ssi_py = BRSSICovRef(prep)
ssi_py.build_toeplitz_cov(num_block_columns=nbc, num_block_rows=nbr)
T_py = ssi_py._fill_toeplitz_matrix(prep.correlation(nbr+1+nbc-1), 6, 2, nbr, nbc, 0)
T_ml = matlab_fill_toeplitz(prep.correlation(nbr+1+nbc-1), 6, 2, nbr, nbc, 0)
check('fillToeplitzMatrix', T_ml, T_py, 1e-14)

# ===========================================================================
# 4. estimateState:  MATLAB  vs  pyOMA
# ===========================================================================
def matlab_estimate_state(U, S, VT, nL, nR, nbr, order):
    """Transliteration of oma.BRSSICovRef/estimateState (algo='svd')."""
    Ur, Sr, VTr = U[:, :order], S[:order], VT[:order, :]
    S2 = np.sqrt(Sr)
    O = Ur * S2[np.newaxis, :]
    Z = S2[:, np.newaxis] * VTr
    OnUp   = O[0:nL*nbr, :order]
    OnDown = O[nL:nL*(nbr+1), :order]
    A = np.linalg.pinv(OnUp) @ OnDown
    C = O[0:nL, :order]
    G = Z[:order, -nR:]
    return A, C, G

for order in (12, 24, 40):
    A_py, C_py, G_py = ssi_py.estimate_state(order)
    A_ml, C_ml, G_ml = matlab_estimate_state(ssi_py.U, ssi_py.S, ssi_py.V_T, 6, 2, nbr, order)
    check(f'estimateState A (order {order})', A_ml, A_py, 1e-10)
    check(f'estimateState C (order {order})', C_ml, C_py, 1e-12)
    check(f'estimateState G (order {order})', G_ml, G_py, 1e-12)

# ===========================================================================
# 5. removeConjugates + modalAnalysis
# ===========================================================================
def matlab_remove_conjugates(eigval):
    """Transliteration of oma.util.removeConjugates -> returns 0-based indices."""
    n = len(eigval)
    rtol, atol = 1e-5, 1e-8
    drop = np.zeros(n, bool)
    for i in range(n):
        v = eigval[i]; cv = np.conj(v)
        if abs(v.imag) <= atol:
            drop[i] = True
        elif abs(v) > 1:
            drop[i] = True
        for j in range(i+1, n):
            if abs(eigval[j] - cv) <= atol + rtol*abs(cv):
                drop[j] = True
                break
    return np.flatnonzero(~drop)

def matlab_modal_analysis(A, C, fs, accel, velo, nL):
    order = A.shape[0]
    f = np.full(order, np.nan); d = np.full(order, np.nan)
    phi = np.full((nL, order), np.nan, complex)
    lam = np.full(order, np.nan, complex)
    ev, evec = np.linalg.eig(A)
    Phi = C @ evec
    idx = matlab_remove_conjugates(ev)
    for i, ind in enumerate(idx):
        li = ev[ind]
        a = abs(np.arctan2(li.imag, li.real)); b = np.log(abs(li))
        fi = np.sqrt(a*a + b*b) * fs / 2 / np.pi
        di = 100 * abs(b) / np.sqrt(a*a + b*b)
        s = Phi[:, ind].copy()
        s[accel] *= -1/(fi*2*np.pi)**2
        if len(velo): s[velo] *= 1j/(fi*2*np.pi)
        s = s / s[np.argmax(np.abs(s))]
        f[i] = fi; d[i] = di; phi[:, i] = s; lam[i] = li
    srt = np.argsort(f)
    return f[srt], d[srt], phi[:, srt], lam[srt]

for order in (12, 24, 40):
    A_py, C_py, _ = ssi_py.estimate_state(order)
    f_py, d_py, p_py, l_py = ssi_py.modal_analysis(A_py, C_py)
    f_ml, d_ml, p_ml, l_ml = matlab_modal_analysis(
        A_py, C_py, fs, list(range(6)), [], 6)
    check(f'modalAnalysis f (order {order})', np.nan_to_num(f_ml), np.nan_to_num(f_py), 1e-10)
    check(f'modalAnalysis d (order {order})', np.nan_to_num(d_ml), np.nan_to_num(d_py), 1e-10)
    check(f'modalAnalysis phi (order {order})',
          np.nan_to_num(p_ml), np.nan_to_num(p_py), 1e-9)

# ===========================================================================
# 6. MAC / MPC / MPD
# ===========================================================================
rng = np.random.default_rng(1)
v1 = rng.standard_normal((6, 5)) + 1j*rng.standard_normal((6, 5))
v2 = rng.standard_normal((6, 4)) + 1j*rng.standard_normal((6, 4))

def matlab_mac(a, b):
    an = np.sum(a*np.conj(a), 0)
    bn = np.sum(b*np.conj(b), 0)
    return np.real(np.abs(a.T @ np.conj(b))**2 / np.outer(an, bn))
check('calculateMAC', matlab_mac(v1, v2), calculateMAC(v1, v2), 1e-13)

def matlab_mpc(v):
    return np.abs(np.sum(v**2, 0))**2 / np.abs(np.sum(v*np.conj(v), 0))**2
check('calculateMPC', matlab_mpc(v1), calculateMPC(v1), 1e-13)

def matlab_mpd_usv(v, weighted=True):
    nM = v.shape[1]; MP = np.zeros(nM); MPD = np.zeros(nM)
    for k in range(nM):
        vk = v[:, k]
        Amat = np.column_stack([vk.real, vk.imag])
        _, _, VT = np.linalg.svd(Amat, full_matrices=False)
        absvk = np.abs(vk)
        arg = np.abs(VT[1,1]*vk.real - VT[1,0]*vk.imag) / (np.sqrt(VT[0,1]**2+VT[1,1]**2)*absvk)
        arg = np.clip(arg, -1, 1)
        ang = np.arccos(arg)
        w = absvk if weighted else np.ones_like(absvk)
        MPD[k] = np.degrees(np.sum(w*ang)/np.sum(w))
        MP[k]  = np.degrees(np.arctan(-VT[1,0]/VT[1,1]))
    return MPD, MP
mpd_ml, mp_ml = matlab_mpd_usv(v1)
mp_ml = np.where(mp_ml < 0, mp_ml + 180, mp_ml)      # calculateMPD post-processing
mpd_ml = np.abs(mpd_ml)
mpd_py, mp_py = calculateMPD(v1)
check('calculateMPD (MPD)', mpd_ml, mpd_py, 1e-11)
check('calculateMPD (MP)',  mp_ml,  mp_py,  1e-11)

# ===========================================================================
# 7. SSI-data: Hankel assembly + LQ + subspace extraction
# ===========================================================================
def matlab_assemble_hankel(sig, ref_idx, nL, nR, p, q, N):
    Ym = np.zeros((q*nR, N)); Yp = np.zeros(((p+1)*nL, N))
    for ii in range(q):
        Ym[(q-ii-1)*nR:(q-ii)*nR, :] = sig[ii:ii+N, :][:, ref_idx].T
    for ii in range(p+1):
        Yp[ii*nL:(ii+1)*nL, :] = sig[q+ii:q+ii+N, :].T
    return np.vstack([Ym, Yp]) / np.sqrt(N)

nbr_d = 25
prep_d = PreProcessSignals(y, fs, ref_channels=ref_channels, accel_channels=list(range(6)))
ssid_py = SSIData(prep_d)
ssid_py.build_block_hankel(nbr_d)

N = y.shape[0] - 2*nbr_d
H_ml = matlab_assemble_hankel(y, sorted(ref_channels), 6, 2, nbr_d, nbr_d, N)
H_py = SSIDataMC._assemble_hankel_matrix(y, sorted(ref_channels), 6, 2, nbr_d, nbr_d, N)
check('assembleHankelMatrix', H_ml, H_py, 1e-13)

def matlab_lq_decomp(a, unique=True):
    """Transliteration of oma.util.lqDecomp ('reduced')."""
    q, r = np.linalg.qr(a.T, mode='reduced')
    L = r.T.copy(); Q = q.T.copy()
    if unique:
        d = np.diag(L)
        sgn = np.sign(d); sgn[sgn == 0] = 1
        n = len(sgn)
        L[:, :n] = L[:, :n] * sgn[np.newaxis, :]
        Q[:n, :] = Q[:n, :] * sgn[:, np.newaxis]
    return L, Q

L_ml, Q_ml = matlab_lq_decomp(H_py)
L_py2, Q_py2 = lq_decomp(H_py, mode='full')
check('lqDecomp L', L_ml, L_py2, 1e-11)
check('lqDecomp Q', Q_ml, Q_py2, 1e-11)
check('lqDecomp reconstruction', L_ml @ Q_ml, H_py, 1e-10)

L, Q = lq_decomp(H_py, mode='full')
a, b, c, d_ = 2*nbr_d, 2, 6-2, 6*nbr_d
LBlock_ml = L[a:a+b+c+d_, :a]
Pi1_ml    = L[a+b+c:a+b+c+d_, :a+b] @ Q[:a+b, :]
Yii_ml    = H_py[a:a+b+c, :]
check('SSI-data Pi1', Pi1_ml, ssid_py.P_i_1, 1e-10)
check('SSI-data Yii', Yii_ml, ssid_py.Y_i_i, 1e-13)
U_ml, S_ml, _ = np.linalg.svd(LBlock_ml, full_matrices=False)
check('SSI-data singular values', S_ml, ssid_py.S, 1e-10)

def matlab_ssidata_estimate_state(U, S, nL, nbr, order):
    Ur, Sr = U[:, :order], S[:order]
    S2 = np.sqrt(Sr)
    O = Ur * S2[np.newaxis, :]
    OnUp = O[0:nL*nbr, :order]; OnDown = O[nL:nL*(nbr+1), :order]
    A = np.linalg.pinv(OnUp) @ OnDown
    C = O[0:nL, :order]
    return A, C

for order in (12, 24):
    Ap, Cp, _, _, _ = ssid_py.estimate_state(order)
    Am, Cm = matlab_ssidata_estimate_state(ssid_py.U, ssid_py.S, 6, nbr_d, order)
    check(f'SSIData estimateState A (order {order})', Am, Ap, 1e-9)
    check(f'SSIData estimateState C (order {order})', Cm, Cp, 1e-11)

# ===========================================================================
# 8. pLSCF: exponential window, half spectra, normal equations
# ===========================================================================
nperseg = 512
prep_p = PreProcessSignals(y, fs, ref_channels=ref_channels, accel_channels=list(range(6)))
prep_p.corr_blackman_tukey(nperseg)
plscf_py = PLSCF(prep_p)
plscf_py.build_half_spectra(nperseg=nperseg, begin_frequency=0.3, end_frequency=45.0)

def matlab_windowed_half_spectrum(R, nperseg, decay, f0, f1, fs):
    tau = -nperseg / np.log(decay)
    k = np.arange(nperseg)
    win = np.exp(-k / tau)
    factor_a = -1/tau
    Rw = R[:, :, :nperseg] * win[np.newaxis, np.newaxis, :]
    nF = nperseg//2 + 1
    spec = np.fft.fft(Rw, n=nperseg, axis=2)[:, :, :nF]
    freqs = np.arange(nF) * (fs/nperseg)
    keep = (freqs > f0) & (freqs < f1)
    return freqs[keep]*2*np.pi, spec[:, :, keep], factor_a

om_ml, sp_ml, fa_ml = matlab_windowed_half_spectrum(
    prep_p.corr_matrix, nperseg, 0.001, 0.3, 45.0, fs)
check('pLSCF omega vector', om_ml, plscf_py.selected_omega_vector, 1e-13)
check('pLSCF half spectra', sp_ml, plscf_py.pos_half_spectra, 1e-10)
check('pLSCF factor_a', np.array([fa_ml]), np.array([plscf_py.factor_a]), 1e-15)

def matlab_estimate_model(H, omega, fs, nL, nR, order):
    dt = 1/fs
    nOmega = len(omega)
    Xo = np.exp(1j * omega[:, None] * dt * np.arange(order+1)[None, :])
    XoH = np.conj(Xo.T)
    Ro = np.real(XoH @ Xo)
    nCoef = (order+1)*nR
    RS = np.zeros((order+1, nCoef, nL))
    M = np.zeros((nCoef, nCoef))
    Yo = np.empty((nOmega, nCoef), complex)
    for iL in range(nL):
        Hk = H[iL, :, :].T                       # nOmega x nR
        for j in range(order+1):
            Yo[:, j*nR:(j+1)*nR] = -Xo[:, [j]] * Hk
        So = np.real(XoH @ Yo)
        To = np.real(np.conj(Yo.T) @ Yo)
        RSs = np.linalg.solve(Ro, So)
        M = M + (To - np.conj(So).T @ RSs)
        RS[:, :, iL] = RSs
    M *= 2
    Maa = M[:order*nR, :order*nR]; Mab = M[:order*nR, -nR:]
    alpha = np.concatenate([-np.linalg.solve(Maa, Mab), np.eye(nR)], 0)
    beta = np.zeros((order+1, nR, nL))
    for iL in range(nL):
        beta[:, :, iL] = -RS[:, :, iL] @ alpha
    return alpha, beta

for order in (8, 16):
    a_py, b_py = plscf_py.estimate_model(order, False)
    a_ml, b_ml = matlab_estimate_model(plscf_py.pos_half_spectra,
                                       plscf_py.selected_omega_vector, fs, 6, 2, order)
    check(f'pLSCF alpha (order {order})', a_ml, a_py, 1e-8)
    check(f'pLSCF beta  (order {order})', b_ml, b_py, 1e-8)

def matlab_plscf_modal(alpha, beta, nL, nR, fs, factor_a, f0, f1, accel):
    order = alpha.shape[0]//nR - 1
    Ap = alpha[-nR:, :]
    Bp = beta[order, :, :].T
    Ac = np.zeros((order*nR, order*nR)); Cc = np.zeros((nL, order*nR))
    for pi_ in range(order):
        ApI = alpha[(order-pi_-1)*nR:(order-pi_)*nR, :]
        blk = -np.linalg.solve(Ap, ApI)
        Ac[:nR, pi_*nR:(pi_+1)*nR] = blk
        BpI = beta[order-pi_-1, :, :].T
        Cc[:, pi_*nR:(pi_+1)*nR] = BpI + Bp @ blk
    Ac[nR:, :(order-1)*nR] = np.eye((order-1)*nR)
    ev, evec = np.linalg.eig(Ac)
    idx = matlab_remove_conjugates(ev)
    Phi = Cc @ evec
    nM = len(idx)
    f = np.zeros(nM); d = np.zeros(nM); phi = np.zeros((nL, nM), complex)
    for i, ind in enumerate(idx[::-1]):
        li = np.log(ev[ind]) * fs
        fi = abs(li)/(2*np.pi)
        di = (li.real/abs(li) - factor_a*fs/(fi*2*np.pi)) * (-100)
        s = Phi[:, ind].copy()
        s[accel] *= -1/(fi*2*np.pi)**2
        s = s/s[np.argmax(np.abs(s))]
        f[i] = fi; d[i] = di; phi[:, i] = s
    srt = np.argsort(f)
    keep = (f[srt] >= f0) & (f[srt] <= f1)
    srt = srt[keep]
    return f[srt], d[srt], phi[:, srt]

for order in (8, 16):
    a_py, b_py = plscf_py.estimate_model(order, False)
    f_py, d_py, p_py, _ = plscf_py.modal_analysis_state_space(a_py, b_py)
    f_ml, d_ml, p_ml = matlab_plscf_modal(a_py, b_py, 6, 2, fs,
                                          plscf_py.factor_a, 0.3, 45.0, list(range(6)))
    check(f'pLSCF modal f (order {order})', f_ml, f_py, 1e-9)
    check(f'pLSCF modal d (order {order})', d_ml, d_py, 1e-9)
    check(f'pLSCF modal phi (order {order})', p_ml, p_py, 1e-8)

# ===========================================================================
# 9. End-to-end accuracy against the physical ground truth
# ===========================================================================
ssi_py.compute_modal_params(40, modal_contrib=False)
from pyOMA.core.PostProcessingTools import pair_modes
order_check = 30
f_row = ssi_py.modal_frequencies[order_check, :]
d_row = ssi_py.modal_damping[order_check, :]
msh   = ssi_py.mode_shapes[:, :, order_check]
valid = f_row > 0
f_id, d_id, p_id = f_row[valid], d_row[valid], msh[:, valid]

ia, ib, ua, ub = pair_modes(sys_['freqs'], f_id, sys_['Phi'].astype(complex), p_id,
                            freq_thresh=0.1, mac_thresh=0.7)
err  = np.abs(f_id[ib] - sys_['freqs'][ia]) / sys_['freqs'][ia] * 100
derr = np.abs(d_id[ib] - sys_['zeta'][ia])
mac  = np.array([calculateMAC(sys_['Phi'][:, [a]].astype(complex), p_id[:, [b]])[0,0]
                 for a, b in zip(ia, ib)])

print('\nEnd-to-end check at model order 30 (properly paired):')
print(f'  paired {len(ia)}/6 modes')
for a, b, e, de, m in zip(ia, ib, err, derr, mac):
    print(f'    true {sys_["freqs"][a]:7.4f} Hz / {sys_["zeta"][a]:5.3f} %'
          f'  ->  id {f_id[b]:7.4f} Hz / {d_id[b]:5.3f} %'
          f'   (df {e:5.3f} %, dz {de:5.3f} pp, MAC {m:.4f})')

RESULTS.append(('end-to-end: all 6 modes paired',
                'PASS' if len(ia) == 6 else 'FAIL', f'{len(ia)}/6'))
RESULTS.append(('end-to-end frequency error < 1 %',
                'PASS' if err.size and np.all(err < 1.0) else 'FAIL',
                f'max = {err.max():.4f} %' if err.size else 'no pairs'))
RESULTS.append(('end-to-end MAC > 0.98',
                'PASS' if mac.size and np.all(mac > 0.98) else 'FAIL',
                f'min = {mac.min():.4f}' if mac.size else 'no pairs'))
RESULTS.append(('end-to-end damping error < 1 pp (statistical, not a port check)',
                'PASS' if derr.size and np.all(derr < 1.0) else 'FAIL',
                f'max = {derr.max():.4f} pp' if derr.size else 'no pairs'))

# ===========================================================================

# ===========================================================================
# 10. Streaming kernel (oma.online.ssiStep) vs. the batch path
# ===========================================================================
def matlab_ssi_step(buf, fs, mLags, order, ref_idx, fmin, fmax, zmin, zmax):
    """Transliteration of oma.online.ssiStep."""
    N, nCh = buf.shape
    nR = len(ref_idx)
    nbc = mLags // 2; nbr = nbc
    y_ = buf - buf.mean(0)
    R = np.zeros((nCh, nR, mLags))
    for lag in range(mLags):
        R[:, :, lag] = (y_[lag:N].T @ y_[0:N-lag][:, ref_idx]) / (N - lag)
    T = matlab_fill_toeplitz(R, nCh, nR, nbr, nbc, 0)
    U, S, _ = np.linalg.svd(T, full_matrices=False)
    S2 = np.sqrt(S[:order])
    O = U[:, :order] * S2[np.newaxis, :]
    A = np.linalg.pinv(O[0:nCh*nbr, :order]) @ O[nCh:nCh*(nbr+1), :order]
    C = O[0:nCh, :order]
    ev, V = np.linalg.eig(A)
    Phi = C @ V
    out = []
    for i in range(order):
        lam = ev[i]
        if abs(lam.imag) < 1e-10 or abs(lam) > 1 or lam.imag < 0:
            continue
        a = abs(np.arctan2(lam.imag, lam.real)); b = np.log(abs(lam))
        den = np.sqrt(a*a + b*b)
        if den <= 0: continue
        fi = den*fs/(2*np.pi); zi = 100*abs(b)/den
        if not (fmin <= fi <= fmax) or not (zmin <= zi <= zmax): continue
        s_ = Phi[:, i] * (-1/(2*np.pi*fi)**2)
        s_ = s_/s_[np.argmax(np.abs(s_))]
        out.append((fi, zi, s_))
    out.sort(key=lambda t: t[0])
    return (np.array([o[0] for o in out]), np.array([o[1] for o in out]),
            np.column_stack([o[2] for o in out]) if out else np.zeros((nCh,0), complex))

f_on, z_on, p_on = matlab_ssi_step(y, fs, 190, 24, ref_channels, 0.1, 45, 0.05, 15)
ia2, ib2, _, _ = pair_modes(sys_['freqs'], f_on, sys_['Phi'].astype(complex), p_on,
                            freq_thresh=0.1, mac_thresh=0.7)
err_on = np.abs(f_on[ib2] - sys_['freqs'][ia2]) / sys_['freqs'][ia2] * 100
print('\nStreaming kernel (ssiStep) on the full record:')
print('  paired', len(ia2), 'of 6; frequencies', np.round(f_on[ib2], 4))
RESULTS.append(('online ssiStep pairs all 6 modes',
                'PASS' if len(ia2) == 6 else 'FAIL', f'{len(ia2)}/6'))
RESULTS.append(('online ssiStep frequency error < 1 %',
                'PASS' if err_on.size and np.all(err_on < 1.0) else 'FAIL',
                f'max = {err_on.max():.4f} %' if err_on.size else 'no pairs'))

# ===========================================================================
print('\n' + '='*78)
nP = sum(1 for r in RESULTS if r[1] == 'PASS')
for name, st, msg in RESULTS:
    print(f'  [{st}] {name:<45s} {msg}')
print('='*78)
print(f'{nP}/{len(RESULTS)} checks passed')
sys.exit(0 if nP == len(RESULTS) else 1)
