"""
Self-contained script to compute key quantities for the comb-state transduction
channel at a single transmissivity value eta = cos^2(theta).

The channel is parametrised by:
  - d       : cat encoding dimension (= d_in, the logical input dimension)
  - m       : number of environmental modes  (d_out = d * m)
  - alpha   : cat-state coherent amplitude
  - beta    : environmental coherent amplitude
  - f_mode  : profile of environmental coefficients f_j
               'sine'    -> eigenvector of max eigenvalue of Toeplitz matrix
               'uniform' -> f_j = 1/sqrt(m)

Computed quantities:

  - I_c_max        -- maximal coherent information of the forward channel,
                       optimised over input states
  - I_c_mixed      -- coherent information of the forward channel with
                       maximally mixed input (rho = I/d)
  - F_opt          -- optimal channel fidelity via the Rains-Winter (RW) algorithm
  - F_Petz           -- channel fidelity using the Petz (transpose-channel) recovery
  - I_c_max_JC_opt -- max coherent information of the composite channel
                       (forward + optimal recovery)
  - I_c_max_JC_Petz -- max coherent information of the composite channel
                       (forward + Petz recovery)

Usage
-----
    python compute_data_single_eta.py                        # defaults
    python compute_data_single_eta.py --eta 0.3
    python compute_data_single_eta.py --alpha 4 --beta 8 --eta 0.2
    python compute_data_single_eta.py --d 2 --m 4 --alpha 6 --beta 12 --eta 0.2 --f_mode sine
"""

import argparse
import sys
import numpy as np
from scipy.linalg import fractional_matrix_power, toeplitz
from scipy.optimize import minimize


# ============================================================================
# Section 1 -- Coherent-state inner products
# ============================================================================

def coherent_state_inner_product(alpha, beta):
    """Inner product <alpha|beta> of two coherent states."""
    return np.exp(-0.5 * (np.abs(alpha) ** 2 + np.abs(beta) ** 2)
                  + np.conj(alpha) * beta)


# ============================================================================
# Section 2 -- Environmental profile coefficients f_j
# ============================================================================

def compute_f_coefficients(m, d=2, f_mode='sine'):
    """
    Compute the environmental state coefficients f_j  (j = 0, ..., m-1).

    Parameters
    ----------
    m : int
        Number of environmental modes.
    d : int
        Cat encoding dimension.
    f_mode : str
        'sine'    : eigenvector of the maximal eigenvalue of the Toeplitz
                    matrix T[i,j] = max(d - |i-j|, 0).
        'uniform' : f_j = 1 / sqrt(m).

    Returns
    -------
    ndarray of shape (m,)
    """
    if f_mode == 'uniform':
        return np.ones(m) * np.sqrt(1.0 / m)
    # default: 'sine'
    first_col = np.array([max(d - k, 0) for k in range(m)])
    T = toeplitz(first_col)
    eigvals, eigvecs = np.linalg.eigh(T)
    v = eigvecs[:, -1]          # eigenvector of largest eigenvalue
    if v[0] < 0:
        v = -v                  # fix sign convention: v[0] > 0
    v = v / np.linalg.norm(v)
    return v


# ============================================================================
# Section 3 -- Beam-splitter amplitudes and Gram matrices
# ============================================================================

def compute_ab_amplitudes(d, m, alpha, beta, theta):
    """
    Coherent-state amplitudes after the beam splitter.

        a_{mu,j} = mu * alpha * cos(theta) - j * beta * sin(theta)
        b_{mu,j} = mu * alpha * sin(theta) + j * beta * cos(theta)

    for mu in 0..d-1, j in 0..m-1.  Returned as flat arrays indexed by
    i = mu*m + j.
    """
    c, s = np.cos(theta), np.sin(theta)
    MU, J = np.meshgrid(np.arange(d), np.arange(m), indexing='ij')
    a = MU * alpha * c - J * beta * s
    b = MU * alpha * s + J * beta * c
    return a.flatten(), b.flatten()


def compute_gram_matrix(amplitudes):
    """Gram matrix G[i,j] = <amp_i | amp_j> for coherent states (vectorised)."""
    ag, bg = np.meshgrid(amplitudes, amplitudes, indexing='ij')
    return coherent_state_inner_product(ag, bg)


def matrix_sqrt_pseudo(M, tol=1e-12):
    """M^{1/2} via eigendecomposition with pseudo-inverse cutoff."""
    eigvals, eigvecs = np.linalg.eigh(M)
    cutoff = tol * np.max(np.abs(eigvals))
    sq = np.where(np.abs(eigvals) > cutoff, np.sqrt(np.abs(eigvals)), 0.0)
    return eigvecs @ np.diag(sq) @ eigvecs.T.conj()


# ============================================================================
# Section 4 -- Choi-matrix block construction and J_tilde assembly
# ============================================================================

def compute_J_block(mu, nu, d, m, f, a_amps, b_amps, G_A, G_B):
    """
    J_{mu,nu} block (dm x dm) in the coherent-state coefficient basis.

    J_{mu,nu} = sum_{j,k} f_j f_k* <b_{mu,j}|b_{nu,k}> |a_{mu,j}><a_{nu,k}|
    """
    N = d * m
    J = np.zeros((N, N), dtype=complex)
    for j in range(m):
        for k in range(m):
            ij = mu * m + j
            ik = nu * m + k
            J[ij, ik] += f[j] * np.conj(f[k]) * G_B[ij, ik]
    return J


def compute_Jtilde(d, m, alpha, beta, theta, f_mode='sine'):
    """
    Build J_tilde (the Choi matrix in the orthonormal basis).

    J_tilde is (d * dm) x (d * dm) = (d^2 m) x (d^2 m),
    assembled from d x d blocks each of size (dm x dm):

        J_tilde_{mu,nu} = G_A^{1/2} @ J_block_{mu,nu} @ G_A^{1/2 dag}

    Returns (J_tilde, G_A, G_B).
    """
    f = compute_f_coefficients(m, d, f_mode)
    a_amps, b_amps = compute_ab_amplitudes(d, m, alpha, beta, theta)
    G_A = compute_gram_matrix(a_amps)
    G_B = compute_gram_matrix(b_amps)

    N = d * m
    G_A_sqrt = matrix_sqrt_pseudo(G_A)

    blocks = np.zeros((d, d, N, N), dtype=complex)
    for mu in range(d):
        for nu in range(d):
            Jb = compute_J_block(mu, nu, d, m, f, a_amps, b_amps, G_A, G_B)
            blocks[mu, nu] = G_A_sqrt @ Jb @ G_A_sqrt.T.conj()

    J_tilde = np.block([[blocks[mu, nu] for nu in range(d)] for mu in range(d)])
    return J_tilde, G_A, G_B


# ============================================================================
# Section 5 -- omega_A, omega_B and coherent information (direct formula)
# ============================================================================

def compute_omega_AB(d, m, alpha, beta, theta, rho=None, f_mode='sine'):
    """
    Compute omega_A and omega_B for I_c = S(omega_A) - S(omega_B).

    omega_A = (1/N_A) sum_{mu,nu} rho_{mu,nu} V_A^dag J_{mu,nu} V_A
    omega_B = (1/N_B) sum_{mu,nu} rho_{mu,nu} V_B^dag J^c_{mu,nu} V_B

    Both are returned normalised (trace 1).
    """
    if rho is None:
        rho = np.eye(d, dtype=complex) / d

    f = compute_f_coefficients(m, d, f_mode)
    a_amps, b_amps = compute_ab_amplitudes(d, m, alpha, beta, theta)
    G_A = compute_gram_matrix(a_amps)
    G_B = compute_gram_matrix(b_amps)
    G_A_sqrt = matrix_sqrt_pseudo(G_A)
    G_B_sqrt = matrix_sqrt_pseudo(G_B)

    N = d * m
    omega_A = np.zeros((N, N), dtype=complex)
    omega_B = np.zeros((N, N), dtype=complex)

    for mu in range(d):
        for nu in range(d):
            rmn = rho[mu, nu]
            for j in range(m):
                for k in range(m):
                    ij = mu * m + j
                    ik = nu * m + k
                    coeff_fk = f[j] * np.conj(f[k])
                    # channel contribution (trace over B)
                    omega_A += rmn * coeff_fk * G_B[ij, ik] * np.outer(
                        G_A_sqrt[:, ij], G_A_sqrt[:, ik].conj())
                    # complement contribution (trace over A)
                    omega_B += rmn * coeff_fk * G_A[ij, ik] * np.outer(
                        G_B_sqrt[:, ij], G_B_sqrt[:, ik].conj())

    trA = np.trace(omega_A).real
    trB = np.trace(omega_B).real
    if trA > 1e-15:
        omega_A /= trA
    if trB > 1e-15:
        omega_B /= trB
    return omega_A, omega_B


def von_neumann_entropy(rho, base=2, threshold=1e-15):
    """S(rho) = -Tr(rho log_b rho), computed from eigenvalues."""
    eigvals = np.linalg.eigvalsh(rho)
    eigvals = eigvals[eigvals > threshold]
    if len(eigvals) == 0:
        return 0.0
    return float(np.real(-np.sum(eigvals * np.log(eigvals) / np.log(base))))


def coherent_information(d, m, alpha, beta, theta, rho=None, f_mode='sine'):
    """
    I_c(rho, Lambda) = S(omega_A) - S(omega_B).

    If rho is None, uses the maximally mixed state I/d.
    """
    omega_A, omega_B = compute_omega_AB(d, m, alpha, beta, theta, rho, f_mode)
    return von_neumann_entropy(omega_A) - von_neumann_entropy(omega_B)


# ============================================================================
# Section 6 -- Input-state optimisation (Cholesky parametrisation, any d)
# ============================================================================

def _params_to_rho_real(params, d):
    """
    Map a real parameter vector to a valid real density matrix via
    Cholesky-like parametrisation:  rho = T^T T / Tr(T^T T).

    T is real lower-triangular with positive diagonal (exp ensures this).
    Number of parameters: d(d+1)/2.
    """
    T = np.zeros((d, d), dtype=float)
    idx = 0
    for i in range(d):
        T[i, i] = np.exp(np.clip(params[idx], -50, 50))
        idx += 1
        for j in range(i):
            T[i, j] = params[idx]
            idx += 1
    rho = T.T @ T
    tr = np.trace(rho)
    if tr < 1e-15 or not np.isfinite(tr):
        return np.eye(d, dtype=float) / d
    return rho / tr


def _rho_to_params_real(rho, d):
    """Approximate inverse of _params_to_rho_real (for initialisation)."""
    rho_real = np.real(rho)
    try:
        T = np.linalg.cholesky(rho_real)
    except np.linalg.LinAlgError:
        eigvals, eigvecs = np.linalg.eigh(rho_real)
        eigvals = np.maximum(eigvals, 1e-10)
        T = eigvecs @ np.diag(np.sqrt(eigvals))
        _, R = np.linalg.qr(T.T)
        T = R.T
    params = []
    for i in range(d):
        params.append(np.log(np.abs(T[i, i]) + 1e-10))
        for j in range(i):
            params.append(T[i, j])
    return np.array(params)


def max_coherent_information(d, m, alpha, beta, theta, f_mode='sine'):
    """
    Maximise I_c over real input density matrices (Cholesky parametrisation).

    Returns (I_c_max, rho_opt).
    """
    n_params = d * (d + 1) // 2

    def objective(params):
        rho = _params_to_rho_real(params, d)
        return -coherent_information(d, m, alpha, beta, theta, rho, f_mode)

    # Multiple starting points
    rho_mm = np.eye(d, dtype=float) / d
    initial_points = [_rho_to_params_real(rho_mm, d)]

    np.random.seed(42)
    for _ in range(5):
        psi = np.random.randn(d)
        psi /= np.linalg.norm(psi)
        initial_points.append(_rho_to_params_real(np.outer(psi, psi), d))

    best_val, best_result = np.inf, None
    for p0 in initial_points:
        try:
            res = minimize(objective, p0, method='BFGS',
                           options={'maxiter': 500, 'gtol': 1e-8})
            if res.fun < best_val:
                best_val = res.fun
                best_result = res
        except Exception:
            continue

    if best_result is None:
        rho_opt = rho_mm
        Ic_max = coherent_information(d, m, alpha, beta, theta, rho_opt, f_mode)
    else:
        rho_opt = _params_to_rho_real(best_result.x, d)
        Ic_max = -best_result.fun
    return Ic_max, rho_opt


# ============================================================================
# Section 7 -- Quantum-information helper utilities
#
# Partial trace, Choi<->Kraus, subsystem permutation, map application.
# ============================================================================

def partial_trace(rho, traced_system, dim):
    """Trace out one or more subsystems from a multipartite operator."""
    dims = [int(d) for d in dim]
    total = int(np.prod(dims))
    arr = np.asarray(rho, dtype=complex)
    if arr.shape != (total, total):
        raise ValueError("rho size incompatible with dim.")
    if isinstance(traced_system, int):
        traced = [traced_system]
    else:
        traced = sorted(set(int(i) for i in traced_system))
    reshaped = arr.reshape(*dims, *dims)
    for idx in sorted(traced, reverse=True):
        reshaped = np.trace(reshaped, axis1=idx, axis2=idx + len(dims))
        dims = [d for k, d in enumerate(dims) if k != idx]
    if not dims:
        return np.array([[reshaped]], dtype=complex)
    n = int(np.prod(dims))
    return reshaped.reshape(n, n).astype(complex)


def permute_subsystems_matrix(order, dim):
    """Unitary permutation matrix that reorders tensor-product subsystems."""
    dims = [int(d) for d in dim]
    total = int(np.prod(dims))
    perm = [int(o) for o in order]
    rows = np.empty(total, dtype=np.int64)
    perm_dims = tuple(dims[p] for p in perm)
    for col in range(total):
        multi = np.unravel_index(col, tuple(dims))
        permuted = tuple(multi[p] for p in perm)
        rows[col] = np.ravel_multi_index(permuted, perm_dims)
    P = np.zeros((total, total), dtype=complex)
    P[rows, np.arange(total)] = 1.0
    return P


def kraus_to_choi(kraus_ops):
    """Choi matrix from Kraus operators (column-stacking convention)."""
    first = kraus_ops[0]
    d_out, d_in = first.shape
    choi = np.zeros((d_out * d_in, d_out * d_in), dtype=complex)
    for K in kraus_ops:
        v = K.reshape(-1, order='F')
        choi += np.outer(v, v.conj())
    return choi


def choi_to_kraus(choi, dim=None):
    """Extract Kraus operators from a CP Choi matrix."""
    arr = np.asarray(choi, dtype=complex)
    total = arr.shape[0]
    if dim is None:
        root = int(round(np.sqrt(total)))
        d_in = d_out = root
    else:
        d_in, d_out = int(dim[0]), int(dim[1])
    sym = 0.5 * (arr + arr.conj().T)
    eigvals, eigvecs = np.linalg.eigh(sym)
    cutoff = 1e-12 * max(1.0, eigvals.max())
    ops = []
    for idx, val in enumerate(eigvals):
        if val <= cutoff:
            continue
        ops.append((np.sqrt(val) * eigvecs[:, idx]).reshape(d_out, d_in, order='F'))
    return ops


def apply_map(choi, operator, d_in, d_out):
    """Apply channel Phi(X) = Tr_1[(X^T x I) J] given its Choi matrix."""
    X_T_I = np.kron(operator.T, np.eye(d_out, dtype=complex))
    return partial_trace(X_T_I @ choi, traced_system=0, dim=[d_in, d_out])


# ============================================================================
# Section 8 -- Petz recovery map and channel composition
# ============================================================================

def _hermitize(M):
    return 0.5 * (M + M.conj().T)


def _psd_pinv_sqrt(M, tol=1e-10):
    """Pseudo-inverse square root of a PSD matrix."""
    H = _hermitize(M)
    eigvals, eigvecs = np.linalg.eigh(H)
    factors = np.zeros_like(eigvals)
    mask = eigvals > tol
    factors[mask] = 1.0 / np.sqrt(eigvals[mask])
    return eigvecs @ (factors[:, None] * eigvecs.conj().T)


def petz_map_choi(choi_forward, sigma, dim):
    """Choi matrix of the Petz recovery map for forward channel and reference state sigma."""
    d_in, d_out = int(dim[0]), int(dim[1])
    kraus_ops = choi_to_kraus(choi_forward, dim=[d_in, d_out])
    kraus_ops = [np.asarray(K, dtype=complex) for K in kraus_ops]

    sigma_sym = _hermitize(np.asarray(sigma, dtype=complex))
    sigma_sqrt = fractional_matrix_power(sigma_sym, 0.5)

    image = sum(K @ sigma_sym @ K.conj().T for K in kraus_ops)
    image = _hermitize(image)
    eigvals, eigvecs = np.linalg.eigh(image)
    scale = max(1.0, float(np.max(np.abs(eigvals)))) if eigvals.size else 1.0
    cutoff = max(1e-12, 1e-9 * scale)
    clamped = np.clip(eigvals, cutoff, None)
    image_inv_sqrt = eigvecs @ np.diag(clamped ** -0.5) @ eigvecs.conj().T

    petz_kraus = [sigma_sqrt @ K.conj().T @ image_inv_sqrt for K in kraus_ops]
    return kraus_to_choi(petz_kraus)


def _choi_to_super(choi, d_in, d_out):
    """Choi -> superoperator (column-stacking convention)."""
    tensor = np.reshape(choi, (d_out, d_in, d_out, d_in), order='F')
    return np.transpose(tensor, (0, 2, 1, 3)).reshape(
        d_out * d_out, d_in * d_in, order='F')


def _super_to_choi(superop, d_in, d_out):
    """Superoperator -> Choi matrix."""
    tensor = np.reshape(superop, (d_out, d_out, d_in, d_in), order='F')
    return np.transpose(tensor, (0, 2, 1, 3)).reshape(
        d_out * d_in, d_out * d_in, order='F')


def composite_map(chois, dims):
    """Choi matrix of composed channel Phi_1 o Phi_2 o ... (left-most acts last)."""
    super_ops, parsed = [], []
    for choi, dp in zip(chois, dims):
        di, do = int(dp[0]), int(dp[1])
        super_ops.append(_choi_to_super(np.asarray(choi, dtype=complex), di, do))
        parsed.append((di, do))
    S = super_ops[0]
    for k in range(1, len(super_ops)):
        S = S @ super_ops[k]
    return _super_to_choi(S, parsed[-1][0], parsed[0][1])


# ============================================================================
# Section 9 -- Optimal channel fidelity (Rains-Winter iteration)
# ============================================================================

def _enforce_tp(J, d_in, d_out):
    """Project a PSD matrix onto the trace-preserving constraint."""
    tau = partial_trace(J, traced_system=0, dim=[d_in, d_out])
    tau = _hermitize(tau)
    tau_inv_sqrt = _psd_pinv_sqrt(tau)
    scale = np.kron(np.eye(d_in, dtype=complex), tau_inv_sqrt)
    projected = scale @ J @ scale.conj().T
    return _hermitize(projected)


def find_optim_channel_fidelity_RW(choi_forward, dim, *,
                                    epsilon=1e-9, max_iter=100,
                                    random_seed=None, n_trials=1):
    """
    Rains-Winter iterative algorithm for the optimal recovery channel fidelity.

    Returns (fidelity, J_opt, J_C).
    """
    d_in, d_out = int(dim[0]), int(dim[1])
    choi = np.asarray(choi_forward, dtype=complex)
    seed_seq = np.random.SeedSequence(random_seed)

    def _random_cptp(rng):
        vec_dim = d_in * d_out
        G = rng.normal(size=(vec_dim, vec_dim)) + 1j * rng.normal(size=(vec_dim, vec_dim))
        return _enforce_tp(_hermitize(G @ G.conj().T), d_in, d_out)

    def _objective(J):
        return float(np.trace(J.T @ choi).real)

    def _run_trial(rng):
        J_curr = _random_cptp(rng)
        f_curr = _objective(J_curr)
        for _ in range(max_iter):
            J_next = _enforce_tp(choi.T @ J_curr @ choi.T, d_in, d_out)
            f_next = _objective(J_next)
            if f_next - f_curr <= epsilon:
                return f_next, J_next
            J_curr, f_curr = J_next, f_next
        return f_curr, J_curr

    best_f, best_J = -np.inf, None
    for child in seed_seq.spawn(n_trials):
        f, J = _run_trial(np.random.default_rng(child))
        if f > best_f:
            best_f, best_J = f, J

    fidelity = best_f / float(d_in) ** 2

    Perm = permute_subsystems_matrix([1, 0], [d_in, d_out])
    J_BA = _hermitize(Perm @ best_J @ Perm.conj().T)
    J_C = composite_map([J_BA, choi], [[d_out, d_in], [d_in, d_out]])
    return fidelity, best_J, J_C


# ============================================================================
# Section 10 -- TC (Petz) channel fidelity
# ============================================================================

def find_TC_channel_fidelity(choi, dim):
    """
    Channel fidelity using the Petz (transpose-channel) recovery map.

    Returns (fidelity, J_R, J_C).
    """
    d_in, d_out = int(dim[0]), int(dim[1])
    sigma = np.eye(d_in, dtype=complex) / d_in
    J_R = petz_map_choi(choi, sigma, dim=[d_in, d_out])
    J_comp = composite_map([J_R, choi], dims=[[d_out, d_in], [d_in, d_out]])
    omega = np.eye(d_in, dtype=complex).reshape(-1, order='F')
    fid = float(np.real(np.vdot(omega, J_comp @ omega))) / d_in ** 2
    return fid, J_R, J_comp


# ============================================================================
# Section 11 -- Coherent information from a generic Choi matrix
# ============================================================================

def coherent_info_from_choi(rho, choi, dim):
    """
    I_c(rho, Phi) from the Choi matrix.

    Uses I_c = S(B) - S(RB) where RB is the reference-output joint state.
    """
    d_in, d_out = int(dim[0]), int(dim[1])

    rho_out = apply_map(choi, rho, d_in, d_out)
    rho_out = rho_out / np.trace(rho_out)

    eigvals, eigvecs = np.linalg.eigh(rho)
    rho_RB = np.zeros((d_in * d_out, d_in * d_out), dtype=complex)
    for i in range(d_in):
        for j in range(d_in):
            if eigvals[i] > 1e-12 and eigvals[j] > 1e-12:
                coeff = np.sqrt(eigvals[i] * eigvals[j])
                psi_ij = eigvecs[:, i:i + 1] @ eigvecs[:, j:j + 1].conj().T
                L_ij = apply_map(choi, psi_ij, d_in, d_out)
                eij = np.zeros((d_in, d_in), dtype=complex)
                eij[i, j] = 1.0
                rho_RB += coeff * np.kron(eij, L_ij)

    tr = np.trace(rho_RB)
    if np.abs(tr) > 1e-12:
        rho_RB /= tr

    return von_neumann_entropy(rho_out) - von_neumann_entropy(rho_RB)


def coherent_info_max_from_choi(choi, dim, n_restarts=3):
    """
    Maximise coherent information over real input states for a channel
    given by its Choi matrix.  Works for any d_in.
    """
    d_in, d_out = int(dim[0]), int(dim[1])
    n_params = d_in * (d_in + 1) // 2

    def obj(params):
        rho = _params_to_rho_real(params, d_in)
        return -coherent_info_from_choi(rho, choi, dim)

    rho_mm = np.eye(d_in, dtype=float) / d_in
    starts = [_rho_to_params_real(rho_mm, d_in)]
    np.random.seed(42)
    for _ in range(n_restarts):
        psi = np.random.randn(d_in)
        psi /= np.linalg.norm(psi)
        starts.append(_rho_to_params_real(np.outer(psi, psi), d_in))

    best_Ic, best_rho = -np.inf, None
    for p0 in starts:
        try:
            res = minimize(obj, p0, method='BFGS',
                           options={'maxiter': 500, 'gtol': 1e-8})
            rho_c = _params_to_rho_real(res.x, d_in)
            Ic = -res.fun
            if Ic > best_Ic:
                best_Ic = Ic
                best_rho = rho_c
        except Exception:
            continue

    if best_rho is None:
        best_rho = rho_mm
        best_Ic = coherent_info_from_choi(best_rho, choi, dim)
    return best_Ic, best_rho


# ============================================================================
# Section 12 -- Main: compute all data at a single eta value
# ============================================================================

def compute_data(d, m, alpha, beta, eta, f_mode='sine', verbose=True):
    """
    Compute all quantities at a given transmissivity eta.

    Parameters
    ----------
    d : int
        Cat encoding dimension (= d_in).
    m : int
        Number of environmental modes.
    alpha, beta : float
        Cat-state and environmental coherent amplitudes.
    eta : float
        Beam-splitter transmissivity in [0, 1].  theta = arccos(sqrt(eta)).
    f_mode : str
        Profile of f_j coefficients ('sine' or 'uniform').

    Returns
    -------
    dict with keys: I_c_max, I_c_mixed, F_opt, F_Petz, I_c_max_JC_opt,
                    I_c_max_JC_Petz, theta
    """
    d_in = d
    d_out = d * m
    theta = np.arccos(np.sqrt(eta))

    if verbose:
        print(f"  d={d}, m={m}, alpha={alpha}, beta={beta}, f_mode='{f_mode}'")
        print(f"  d_in={d_in}, d_out={d_out}")
        print(f"  eta = {eta:.6f},  theta = {theta:.10f}")

    # Choi matrix of the forward channel
    J_tilde, G_A, G_B = compute_Jtilde(d, m, alpha, beta, theta, f_mode)

    # 1. Maximal coherent information (direct formula)
    Ic_max, _ = max_coherent_information(d, m, alpha, beta, theta, f_mode)
    if verbose:
        print(f"  I_c_max         = {Ic_max:.10f}")

    # 2. Coherent information with maximally mixed input (rho = I/d)
    Ic_mixed = coherent_information(d, m, alpha, beta, theta, rho=None, f_mode=f_mode)
    if verbose:
        print(f"  I_c_mixed       = {Ic_mixed:.10f}")

    # 3. Optimal recovery fidelity (RW iteration)
    F_opt, J_opt, J_C_opt = find_optim_channel_fidelity_RW(
        J_tilde, dim=[d_in, d_out], n_trials=5, max_iter=200, random_seed=42)
    if verbose:
        print(f"  F_opt           = {F_opt:.10f}")

    # 4. TC fidelity (Petz recovery)
    F_Petz, J_R, J_C_Petz = find_TC_channel_fidelity(J_tilde, dim=[d_in, d_out])
    if verbose:
        print(f"  F_Petz          = {F_Petz:.10f}")

    # 5. Max coherent info of composite channel (optimal recovery)
    Ic_JC_opt, _ = coherent_info_max_from_choi(J_C_opt, dim=[d_in, d_in],
                                                n_restarts=3)
    if verbose:
        print(f"  I_c_max_JC_opt  = {Ic_JC_opt:.10f}")

    # 6. Max coherent info of composite channel (Petz recovery)
    Ic_JC_Petz, _ = coherent_info_max_from_choi(J_C_Petz, dim=[d_in, d_in],
                                                 n_restarts=3)
    if verbose:
        print(f"  I_c_max_JC_Petz = {Ic_JC_Petz:.10f}")

    return {
        'theta': theta,
        'I_c_max': Ic_max,
        'I_c_mixed': Ic_mixed,
        'F_opt': F_opt,
        'F_Petz': F_Petz,
        'I_c_max_JC_opt': Ic_JC_opt,
        'I_c_max_JC_Petz': Ic_JC_Petz,
    }


# ============================================================================
# CLI entry point
# ============================================================================

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Compute key quantities for the comb-state transduction channel.")
    parser.add_argument('--d', type=int, default=2,
                        help='Cat encoding dimension (default: 2)')
    parser.add_argument('--m', type=int, default=2,
                        help='Number of environmental modes (default: 2)')
    parser.add_argument('--alpha', type=float, default=2.0,
                        help='Cat-state amplitude (default: 2.0)')
    parser.add_argument('--beta', type=float, default=4.0,
                        help='Environmental amplitude (default: 4.0)')
    parser.add_argument('--eta', type=float, default=0.2,
                        help='Transmissivity eta in [0,1] (default: 0.2)')
    parser.add_argument('--f_mode', type=str, default='sine',
                        choices=['sine', 'uniform'],
                        help="Profile of f_j coefficients (default: 'sine')")
    args = parser.parse_args()

    print("Computing data:\n")
    result = compute_data(args.d, args.m, args.alpha, args.beta,
                            args.eta, args.f_mode)
    print("\nDone.")
