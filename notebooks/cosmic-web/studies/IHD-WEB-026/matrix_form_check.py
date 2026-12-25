"""Full matrix covariance and stress-convention checks for WEB-026.

These checks restore the multimode form. They do not change the conditional
source result or select a cosmological state. Diagnostic units: hbar=1.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
import physical_state as state


def complex_transform(omega):
    root = np.diag(np.sqrt(omega))
    inv = np.diag(1 / np.sqrt(omega))
    return np.block([[root, 1j * inv], [root, -1j * inv]]) / np.sqrt(2)


def propagate(N0, M0, U, V):
    """N=< {a,a^dagger} >/2 and M=<a a^T>, with fixed index ordering."""
    N = (U @ N0 @ U.conj().T + V @ N0.T @ V.conj().T
         + U @ M0 @ V.conj().T + V @ M0.conj().T @ U.conj().T)
    M = (U @ M0 @ U.T + V @ M0.conj().T @ V.T
         + U @ N0 @ V.T + V @ N0.T @ U.T)
    return N, M


def run():
    rng = np.random.default_rng(26)
    n = 3
    J = state.Jmat(n)
    wi = np.array([.9, 1.6, 2.2])
    wf = np.array([1.3, .7, 2.4])
    mu = np.array([.62, .91, 1.27])
    thermal = np.diag(np.r_[mu / wi, mu * wi])

    def canonical_map(duration):
        A = rng.normal(size=(2*n, 2*n))
        G = np.eye(2*n) + .12 * A.T @ A
        return expm(duration * J @ G)

    prepare = canonical_map(.31)
    S = canonical_map(.47)
    initial = prepare @ thermal @ prepare.T
    final = S @ initial @ S.T
    N0, M0 = state.prior.to_complex(initial, wi)
    Ndirect, Mdirect = state.prior.to_complex(final, wf)
    transfer = complex_transform(wf) @ S @ np.linalg.inv(complex_transform(wi))
    U, V = transfer[:n, :n], transfer[:n, n:]
    N, M = propagate(N0, M0, U, V)
    norm = lambda A: float(np.max(np.abs(A)))
    errors = {
        'N_vs_independent_real_covariance': norm(N - Ndirect),
        'M_vs_independent_real_covariance': norm(M - Mdirect),
        'N_Hermitian': norm(N - N.conj().T),
        'M_symmetric': norm(M - M.T),
        'Bogoliubov_normal_identity': norm(U @ U.conj().T - V @ V.conj().T - np.eye(n)),
        'Bogoliubov_pair_identity': norm(U @ V.T - V @ U.T),
        'lower_Bogoliubov_blocks': norm(transfer[n:] - np.c_[V.conj(), U.conj()]),
    }

    D = np.diag(mu)
    Nt = U @ D @ U.conj().T + V @ D @ V.conj().T
    Mt = U @ D @ V.T + V @ D @ U.T
    Nr, Mr = state.prior.to_complex(S @ thermal @ S.T, wf)
    errors['thermal_matrix_reduction'] = max(norm(Nt-Nr), norm(Mt-Mr))
    assert norm(U @ D - D @ U) > .01
    assert norm(M0) > .01 and norm(N0 - np.diag(np.diag(N0))) > .01

    r = np.array([.13, .26, .39])
    theta = np.array([.2, 1.1, -.4])
    Ud = np.diag(np.cosh(r))
    Vd = np.diag(-np.exp(1j*theta) * np.sinh(r))
    Ns, Ms = propagate(D, np.zeros((n, n)), Ud, Vd)
    errors['single_mode_N_reduction'] = norm(Ns - np.diag(mu*np.cosh(2*r)))
    errors['single_mode_M_reduction'] = norm(Ms + np.diag(mu*np.exp(1j*theta)*np.sinh(2*r)))

    # The same stress expressed in two fixed orthogonally related canonical bases.
    q = np.exp(state.prior.background(state.prior.NI)['s']) * np.array([.65, 1., 1.5])
    d = state.prior.dispersion(-.3, q)
    F, FH, aFa = [np.diag(d[k]) for k in ['F', 'FH', 'aFa']]
    FHdot = np.diag(d['H'] * (2*d['W1'] + d['W2']*d['Hp']) / d['u'])
    X, C, Z = final[:n, :n], final[:n, n:], final[n:, n:]

    def stress(X, C, Z, F, FH, aFa, FHdot):
        rho = np.trace(Z + (F-d['H']*FH) @ X) / (2*d['a']**3)
        p = np.trace((-aFa+FHdot) @ X + FH @ (C+C.T)) / (6*d['a']**3)
        return np.array([rho, p])

    O, _ = np.linalg.qr(rng.normal(size=(n, n)))
    mats = [X, C, Z, F, FH, aFa, FHdot]
    stress0 = stress(*mats)
    stress1 = stress(*[O @ A @ O.T for A in mats])
    errors['stress_basis_invariance_relative'] = norm(stress0-stress1) / max(1., norm(stress0))
    assert max(errors.values()) < 1e-12, errors

    bg = state.prior.background(0.)
    delta, eh = bg['Delta'], bg['epsilon_H']
    FI = state.BG.F(delta)
    FIp = -delta * (2-delta**2) * eh / state.BG.Llog
    target = dict(F_I=FI, dF_I_dln_a=FIp,
                  pressure_over_epsilon_I=-FI-FIp/3,
                  w_I_required=-1-FIp/(3*FI),
                  assumption='Constant epsilon_I and separate conservation of the adopted dressed background.')
    out = dict(study='IHD-WEB-026 matrix correction', errors=errors,
               noncommutation_norm=norm(U @ D-D @ U),
               initial_pair_covariance_norm=norm(M0), required_background=target,
               conclusion='Full matrix propagation agrees with independent real canonical propagation. '
               'A fixed change of basis preserves stress and cannot repair the failed trial-state source.')
    (Path(__file__).resolve().parent / 'matrix_form_results.json').write_text(json.dumps(out, indent=2)+'\n')
    return out


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
