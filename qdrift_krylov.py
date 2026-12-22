#!/usr/bin/env python3
"""
qDRIFT real-time Krylov -- the correct version of the step the original core got wrong.

Real-time Krylov needs |phi_k> = e^{-i k dt H}|phi_HF>. qDRIFT (Campbell, PRL 123, 070503, 2019)
approximates each e^{-i dt H} by L single-Pauli rotations e^{-i tau sgn(c_j) P_j}, term j drawn
with probability |c_j|/lambda, tau = lambda*dt/L, lambda = sum_j |c_j|. It is a random channel:
one realization is NOT e^{-i dt H}, only the average is. So here one realization supplies a whole
basis {|phi_0>, ..., |phi_{M-1}>} (one random walk, states read off every L rotations), and the
subspace matrices are averaged over R independent realizations:

    S = (1/R) sum_r V_r^dag V_r,   H = (1/R) sum_r V_r^dag H V_r.

WHY THIS IS STILL VARIATIONAL. Stack W = [V_1; ...; V_R]/sqrt(R). Then S = W^dag W and
H = W^dag (I_R (x) H) W -- a genuine Gram/Rayleigh pair in an R-fold direct sum whose spectrum is
H's. Every Ritz value is therefore >= the lowest eigenvalue of H over the space the walk reaches
(exact arithmetic; the thresholded solve keeps it numerically). Averaging the matrix elements of
SEPARATELY drawn walks per (i, j) entry would lose this property; this module does not do that.

THE FINDING (SPEC_qdrift_krylov G4). A single Pauli string does not conserve electron number, so
each realization LEAKS out of the N-electron sector (H2O CAS(4,4): ~11-15% of the norm at L=50,
~0.4-0.6% at L=2000; zero for CAS(2,2) where every rotation happens to stay in-sector). The
guaranteed floor is therefore the FOCK-SPACE minimum of H, which coincides with the N-electron
FCI for the systems gated here but not in general. `postselect=True` projects each state onto the
reference's (N_alpha, N_beta) sector (the classical analogue of a particle-number symmetry check)
and restores the N-electron FCI as a rigorous floor.

HONEST SCOPE: exact statevector simulation of the qDRIFT channel, no shot or device noise;
minimal-basis small active spaces; this reproduces a known method correctly -- it is not new and
shows no quantum advantage. Sample-count bound N = ceil(2 lambda^2 t^2 / eps) is Campbell's
diamond-norm bound for the averaged channel, quoted, not derived here.

See specs/SPEC_qdrift_krylov.md.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from qiskit.quantum_info import SparsePauliOp

from hybrid_quantum_solver.molecular_hamiltonian import MolecularHamiltonian
from hybrid_quantum_solver.quantum_krylov_solver import solve_generalized_eig


@dataclass
class QDriftKrylovResult:
    energy: float          # lowest Ritz value + energy_offset (total energy, Ha)
    rank: int              # Krylov directions kept by the thresholded solve
    H: np.ndarray          # realization-averaged subspace Hamiltonian (electronic, no offset)
    S: np.ndarray          # realization-averaged overlap
    max_leakage: float     # largest out-of-sector norm^2 of any basis state (before postselect)
    dt: float
    tau: float             # rotation angle per qDRIFT sample
    lam: float             # 1-norm of the Pauli coefficients


@dataclass(frozen=True)
class DriftSplitPartition:
    """Bitflip-mask partition H = identity_shift * I + diag(diag_h0) + sum_g weights[g] * H_g.

    Every single-mask generator H_g satisfies H_g |x> = normed_offdiag[g, x] |x ^ masks[g]>
    with real symmetric normed_offdiag[g, x ^ masks[g]] == normed_offdiag[g, x] and ||H_g||_op = 1.
    Because <x ^ m|G_m|x> = <x ^ m|H|x>, every diagonal symmetry of H (such as (N_alpha, N_beta))
    commutes term-by-term with diag(diag_h0) and with every H_g (see SPEC_drift_split_qdrift_krylov
    and Lean 4 module SqDriftFormal.Hybrid.DriftSplit).
    """

    identity_shift: float
    diag_h0: np.ndarray         # shape (2^n,), float
    masks: np.ndarray           # shape (G,), uint32 nonzero bitflip masks
    weights: np.ndarray         # shape (G,), float h_g > 0
    normed_offdiag: np.ndarray  # shape (G, 2^n), float in [-1, 1]
    lam_rem: float              # sum(weights)
    lam_full: float             # full Pauli 1-norm of mh.qubit_hamiltonian


def qdrift_sample_count(lam: float, t: float, eps: float) -> int:
    """Campbell's qDRIFT sample count N = ceil(2 lambda^2 t^2 / eps) for channel error eps.

    Scales as lambda^2 t^2 / eps -- NOT lambda^2 / eps^2 (the error the pasted skill template made).
    """
    return int(np.ceil(2.0 * lam**2 * t**2 / eps))


def sector_mask(mh: MolecularHamiltonian) -> np.ndarray:
    """Boolean mask of computational basis states with the reference's (N_alpha, N_beta).

    Qiskit-Nature's Jordan-Wigner ordering puts alpha spin-orbitals on qubits 0..n_orb-1 (low
    bits) and beta on n_orb..2n_orb-1.
    """
    n_orb = mh.num_spatial_orbitals
    idx = np.arange(2**mh.num_qubits)
    popcount = np.vectorize(lambda x: int(x).bit_count())
    n_alpha = popcount(idx & ((1 << n_orb) - 1))
    n_beta = popcount(idx >> n_orb)
    return (n_alpha == mh.num_particles[0]) & (n_beta == mh.num_particles[1])


def check_reference(mh: MolecularHamiltonian, psi0: np.ndarray, tol: float = 1e-8) -> None:
    """Refuse a reference state outside the N-electron sector (e.g. the |00..0> vacuum)."""
    out = float(np.sum(np.abs(psi0[~sector_mask(mh)]) ** 2))
    if out > tol:
        raise ValueError(
            f"reference has {out:.3g} of its norm outside the (N_alpha, N_beta)="
            f"{mh.num_particles} sector -- time evolution conserves N, so a Krylov space built "
            "from it cannot reach the N-electron ground state (use mh.hf_state())."
        )


def qdrift_krylov(
    mh: MolecularHamiltonian,
    krylov_dim: int = 6,
    samples_per_step: int = 400,
    realizations: int = 20,
    dt: float | None = None,
    threshold: float = 1e-6,
    postselect: bool = False,
    seed: int | None = None,
    psi0: np.ndarray | None = None,
) -> QDriftKrylovResult:
    """qDRIFT real-time Krylov ground-state estimate (see module docstring)."""
    op = mh.qubit_hamiltonian
    H_sparse = op.to_matrix(sparse=True)
    psi0 = mh.hf_state().data if psi0 is None else np.asarray(psi0, dtype=complex)
    check_reference(mh, psi0)

    if dt is None:  # pi / spectral width, as QuantumKrylovSolver does (dense: small spaces only)
        w = np.linalg.eigvalsh(op.to_matrix())
        dt = float(np.pi / (w[-1] - w[0]))
    labels = op.paulis
    coeffs = np.asarray(op.coeffs)
    if np.max(np.abs(coeffs.imag)) > 1e-10:
        raise ValueError("Hamiltonian has complex Pauli coefficients; qDRIFT here needs real ones")
    weights = np.abs(coeffs.real)
    lam = float(weights.sum())
    probs = weights / lam
    signs = np.sign(coeffs.real)
    paulis = [SparsePauliOp(labels[j]).to_matrix(sparse=True) for j in range(len(labels))]
    tau = lam * dt / samples_per_step
    cos_t, sin_t = np.cos(tau), np.sin(tau)
    mask = sector_mask(mh)

    rng = np.random.default_rng(seed)
    M = krylov_dim
    H_acc = np.zeros((M, M), dtype=complex)
    S_acc = np.zeros((M, M), dtype=complex)
    max_leak = 0.0
    for _ in range(realizations):
        states = [psi0]
        x = psi0
        for _k in range(1, M):
            for j in rng.choice(len(labels), size=samples_per_step, p=probs):
                x = cos_t * x - 1j * signs[j] * sin_t * (paulis[j] @ x)  # e^{-i tau sgn P}
            states.append(x)
        V = np.array(states).T
        max_leak = max(max_leak, float(np.max(np.sum(np.abs(V[~mask]) ** 2, axis=0))))
        if postselect:
            V = V * mask[:, None]
        S_acc += V.conj().T @ V
        H_acc += V.conj().T @ (H_sparse @ V)
    S = 0.5 * (S_acc + S_acc.conj().T) / realizations
    H = 0.5 * (H_acc + H_acc.conj().T) / realizations
    e, rank = solve_generalized_eig(H, S, threshold)
    return QDriftKrylovResult(mh.total_energy(e), rank, H, S, max_leak, dt, tau, lam)


def sector_ground_energy(mh: MolecularHamiltonian) -> float:
    """Exact (N_alpha, N_beta)-sector ground energy (dense; reference/validation only)."""
    m = sector_mask(mh)
    Hd = mh.qubit_hamiltonian.to_matrix()
    return mh.total_energy(float(np.linalg.eigvalsh(Hd[np.ix_(m, m)])[0]))


def partition_drift_single_mask(mh: MolecularHamiltonian) -> DriftSplitPartition:
    """Group real Pauli strings by bitflip mask m_X into c_I*I + diag(diag_h0) + sum_g h_g H_g."""
    op = mh.qubit_hamiltonian
    coeffs = np.asarray(op.coeffs)
    if np.max(np.abs(coeffs.imag)) > 1e-10:
        raise ValueError("Hamiltonian has complex Pauli coefficients; real ones required")
    lam_full = float(np.sum(np.abs(coeffs.real)))
    n = mh.num_qubits
    d = 1 << n
    idx = np.arange(d, dtype=np.uint32)
    pop_parity = np.array([1.0 if (i.bit_count() & 1) == 0 else -1.0 for i in range(d)])

    c_id = 0.0
    diag_h0 = np.zeros(d, dtype=float)
    x_buckets: dict[int, np.ndarray] = {}

    for label, coeff in op.to_list():
        c = float(complex(coeff).real)
        if abs(c) < 1e-15:
            continue
        xm = 0
        ym = 0
        zm = 0
        y_count = 0
        for q in range(n):
            ch = label[n - 1 - q]
            if ch == "X":
                xm |= 1 << q
            elif ch == "Y":
                xm |= 1 << q
                ym |= 1 << q
                y_count += 1
            elif ch == "Z":
                zm |= 1 << q
        if y_count % 2 != 0:
            raise ValueError(f"Odd Y-factor count in real Hamiltonian term {label}")
        if xm == 0:
            if zm == 0:
                c_id += c
            else:
                diag_h0 += c * pop_parity[idx & zm]
        else:
            i_phase = -1.0 if (y_count % 4 == 2) else 1.0
            o_vec = c * i_phase * pop_parity[idx & (ym ^ zm)]
            if xm in x_buckets:
                x_buckets[xm] = x_buckets[xm] + o_vec
            else:
                x_buckets[xm] = o_vec

    masks_list: list[int] = []
    weights_list: list[float] = []
    normed_list: list[np.ndarray] = []
    for xm in sorted(x_buckets):
        o_vec = x_buckets[xm]
        w = float(np.max(np.abs(o_vec)))
        if w > 1e-14:
            masks_list.append(xm)
            weights_list.append(w)
            normed_list.append(o_vec / w)

    if not masks_list:
        return DriftSplitPartition(
            identity_shift=c_id,
            diag_h0=diag_h0,
            masks=np.zeros(0, dtype=np.uint32),
            weights=np.zeros(0, dtype=float),
            normed_offdiag=np.zeros((0, d), dtype=float),
            lam_rem=0.0,
            lam_full=lam_full,
        )

    weights_arr = np.asarray(weights_list, dtype=float)
    return DriftSplitPartition(
        identity_shift=c_id,
        diag_h0=diag_h0,
        masks=np.asarray(masks_list, dtype=np.uint32),
        weights=weights_arr,
        normed_offdiag=np.asarray(normed_list, dtype=float),
        lam_rem=float(weights_arr.sum()),
        lam_full=lam_full,
    )


def drift_split_qdrift_krylov(
    mh: MolecularHamiltonian,
    krylov_dim: int = 6,
    samples_per_step: int = 400,
    realizations: int = 20,
    dt: float | None = None,
    threshold: float = 1e-6,
    symmetric: bool = True,
    postselect: bool = False,
    seed: int | None = None,
    psi0: np.ndarray | None = None,
) -> QDriftKrylovResult:
    """Symmetric Strang drift-split single-mask qDRIFT Krylov (see SPEC_drift_split_qdrift_krylov)."""
    op = mh.qubit_hamiltonian
    H_sparse = op.to_matrix(sparse=True)
    psi0 = mh.hf_state().data if psi0 is None else np.asarray(psi0, dtype=complex)
    check_reference(mh, psi0)

    if dt is None:
        w = np.linalg.eigvalsh(op.to_matrix())
        dt = float(np.pi / (w[-1] - w[0]))

    part = partition_drift_single_mask(mh)
    d = 1 << mh.num_qubits
    idx = np.arange(d, dtype=np.uint32)
    mask = sector_mask(mh)
    rng = np.random.default_rng(seed)

    step_dt = dt / samples_per_step
    theta_rem = part.lam_rem * step_dt
    phase_step = complex(np.exp(-1j * part.identity_shift * dt))
    u_half = np.exp(-0.5j * step_dt * part.diag_h0)
    u_full = u_half * u_half

    if part.lam_rem > 0.0:
        probs = part.weights / part.lam_rem
        cos_o = np.cos(theta_rem * part.normed_offdiag)
        sin_o = np.sin(theta_rem * part.normed_offdiag)
    else:
        probs = np.zeros(0, dtype=float)
        cos_o = np.zeros((0, d), dtype=float)
        sin_o = np.zeros((0, d), dtype=float)

    M = krylov_dim
    H_acc = np.zeros((M, M), dtype=complex)
    S_acc = np.zeros((M, M), dtype=complex)
    max_leak = 0.0

    for _ in range(realizations):
        states = [psi0]
        x = psi0.copy()
        for _k in range(1, M):
            if part.lam_rem == 0.0:
                x = (np.exp(-1j * dt * part.diag_h0) * phase_step) * x
            elif symmetric:
                draws = rng.choice(len(part.masks), size=samples_per_step, p=probs)
                x = u_half * x
                for s_idx, g in enumerate(draws):
                    xm = part.masks[g]
                    x = cos_o[g] * x - 1j * sin_o[g] * x[idx ^ xm]
                    if s_idx + 1 < samples_per_step:
                        x = u_full * x
                x = (u_half * phase_step) * x
            else:
                draws = rng.choice(len(part.masks), size=samples_per_step, p=probs)
                for g in draws:
                    xm = part.masks[g]
                    x = cos_o[g] * x - 1j * sin_o[g] * x[idx ^ xm]
                    x = u_full * x
                x = phase_step * x
            states.append(x)
        V = np.array(states).T
        max_leak = max(max_leak, float(np.max(np.sum(np.abs(V[~mask]) ** 2, axis=0))))
        if postselect:
            V = V * mask[:, None]
        S_acc += V.conj().T @ V
        H_acc += V.conj().T @ (H_sparse @ V)

    S = 0.5 * (S_acc + S_acc.conj().T) / realizations
    H = 0.5 * (H_acc + H_acc.conj().T) / realizations
    e, rank = solve_generalized_eig(H, S, threshold)
    return QDriftKrylovResult(mh.total_energy(e), rank, H, S, max_leak, dt, theta_rem, part.lam_rem)


def _trace_norm_hermitian(X: np.ndarray) -> float:
    return float(np.abs(np.linalg.eigvalsh(0.5 * (X + X.conj().T))).sum())


def _liouvillian(A: np.ndarray, X: np.ndarray) -> np.ndarray:
    return -1j * (A @ X - X @ A)


def drift_split_channel_metrics(
    mh: MolecularHamiltonian,
    t: float,
    steps: int,
    psi0: np.ndarray | None = None,
    symmetric: bool = True,
    h0_scale: float = 1.0,
) -> dict:
    """Exact averaged drift-split channel error and Lean-4 SqDriftFormal.Hybrid.DriftSplit bounds."""
    if steps < 1:
        raise ValueError("steps must be >= 1")
    if t < 0.0:
        raise ValueError("t must be >= 0")

    psi0 = mh.hf_state().data if psi0 is None else np.asarray(psi0, dtype=complex)
    psi0 = psi0 / np.linalg.norm(psi0)
    check_reference(mh, psi0)

    part = partition_drift_single_mask(mh)
    d = 1 << mh.num_qubits
    idx = np.arange(d, dtype=np.uint32)
    sec = sector_mask(mh)

    diag_a = h0_scale * part.diag_h0
    A = np.diag(diag_a).astype(complex)
    Hs = []
    for xm, o_n in zip(part.masks, part.normed_offdiag):
        hg = np.zeros((d, d), dtype=complex)
        hg[idx ^ int(xm), idx] = o_n
        Hs.append(hg)
    B = sum((w * hg for w, hg in zip(part.weights, Hs)), np.zeros((d, d), dtype=complex))
    H_eff = A + B

    eig, vecs = np.linalg.eigh(H_eff)
    c0 = vecs.conj().T @ psi0
    tau = float(t) / steps
    lam_rem = part.lam_rem

    c_ab = A @ B - B @ A
    strang_cost = float(
        np.linalg.norm(A @ c_ab - c_ab @ A, ord=2) / 24.0
        + np.linalg.norm(B @ (-c_ab) - (-c_ab) @ B, ord=2) / 12.0
    )

    u_half_vec = np.exp(-0.5j * tau * diag_a)
    u_full_vec = u_half_vec * u_half_vec
    theta = lam_rem * tau
    probs = part.weights / lam_rem if lam_rem > 0.0 else np.zeros(0, dtype=float)
    u_rem = []
    for xm, o_n in zip(part.masks, part.normed_offdiag):
        ug = np.diag(np.cos(theta * o_n)).astype(complex)
        ug[idx ^ int(xm), idx] += -1j * np.sin(theta * o_n)
        u_rem.append(ug)

    rho = np.outer(psi0, psi0.conj())
    v_sum = 0.0
    c3_sum = 0.0
    for r in range(steps):
        xr = vecs @ (c0 * np.exp(-1j * (r * tau) * eig))
        x_mid = u_half_vec * xr
        sigma_r = np.outer(x_mid, x_mid.conj())

        if lam_rem > 0.0:
            lb2 = _liouvillian(B, _liouvillian(B, sigma_r))
            var_r = lb2 - sum(
                p_g * _liouvillian(lam_rem * hg, _liouvillian(lam_rem * hg, sigma_r))
                for p_g, hg in zip(probs, Hs)
            )
            v_sum += _trace_norm_hermitian(var_r)

            lb3 = _liouvillian(B, lb2)
            c3_r = _trace_norm_hermitian(lb3) + sum(
                p_g
                * _trace_norm_hermitian(
                    _liouvillian(
                        lam_rem * hg,
                        _liouvillian(lam_rem * hg, _liouvillian(lam_rem * hg, sigma_r)),
                    )
                )
                for p_g, hg in zip(probs, Hs)
            )
            c3_sum += c3_r

        if lam_rem == 0.0:
            rho = (u_full_vec[:, None] * rho) * u_full_vec.conj()[None, :]
        elif symmetric:
            tmp = (u_half_vec[:, None] * rho) * u_half_vec.conj()[None, :]
            tmp = sum(p_g * (ug @ tmp @ ug.conj().T) for p_g, ug in zip(probs, u_rem))
            rho = (u_half_vec[:, None] * tmp) * u_half_vec.conj()[None, :]
        else:
            tmp = sum(p_g * (ug @ rho @ ug.conj().T) for p_g, ug in zip(probs, u_rem))
            rho = (u_full_vec[:, None] * tmp) * u_full_vec.conj()[None, :]

    xt = vecs @ (c0 * np.exp(-1j * t * eig))
    rho_exact = np.outer(xt, xt.conj())
    distance = 0.5 * _trace_norm_hermitian(rho - rho_exact)
    trace_leakage = float(np.sum(np.diag(rho).real[~sec]))

    b_norm = float(np.linalg.norm(B, ord=2))
    traj_bound = (
        (t**3 / (steps**2)) * strang_cost
        + 0.25 * (tau**2) * v_sum
        + (tau**3 / 12.0) * c3_sum
    )
    asym_cubic_bound = (
        (t**3 / (steps**2)) * strang_cost
        + 0.25 * (tau**2) * v_sum
        + (2.0 / 3.0) * (b_norm**3 + lam_rem**3) * (t**3) / (steps**2)
    )
    campbell_full = (
        2.0 * ((part.lam_full * t) ** 2) * math.exp(2.0 * part.lam_full * t / steps) / steps
    )
    return {
        "t": float(t),
        "steps": int(steps),
        "symmetric": bool(symmetric),
        "lam_full": part.lam_full,
        "lam_rem": lam_rem,
        "strang_cost": strang_cost,
        "distance": distance,
        "trace_leakage": trace_leakage,
        "trajectory_variance_bound": traj_bound,
        "asymmetric_cubic_bound": asym_cubic_bound,
        "campbell_full_bound": campbell_full,
    }
