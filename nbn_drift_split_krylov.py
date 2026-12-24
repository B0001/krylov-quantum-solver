#!/usr/bin/env python3
"""
Certified drift-split single-mask qDRIFT Krylov on NbN CAS(4,4) (chem-wga).

Extends the Strang drift-split single-mask qDRIFT Krylov solver (qdrift_krylov.py,
specs/SPEC_drift_split_qdrift_krylov.md, Lean 4 SqDriftFormal.Hybrid.DriftSplit) to the frozen
vendored transition-metal active space NbN CAS(4,4) (N_alpha, N_beta) = (2, 2) (8 qubits, LANL2DZ
ECP, specs/nbn_scf_reference.chk), and certifies every returned ground-state energy out of process
with certkit's lambda_min_enclosure checker (specs/SPEC_certificate_or_abstention.md).

Two domain findings govern this module (specs/SPEC_nbn_drift_split_krylov.md):
  1. In the 4-orbital active window sliced from specs/nbn_scf_reference.chk, orbital 0 sits ~1.7 Ha
     above orbitals 1..3. Qiskit Nature's default mh.hf_state() fills orbital 0 first, giving zero
     (<1e-12) overlap with the (2,2) ground state. Starting from sector_lowest_determinant(mh)
     recovers ~0.50 open-shell M_s=0 triplet ground-state overlap and sub-0.1 mHa Krylov convergence
     by M = 6.
  2. Realization-averaged qDRIFT Krylov forms (H_sub, S_sub) = (1/R) sum_r (V_r^dag H V_r,
     V_r^dag V_r). For the ground Ritz vector c (c^dag S_sub c = 1, e_ritz = c^dag H_sub c) and
     walk states u_r = V_r c, convexity guarantees min_{||u_r|| > 0} <u_r|H|u_r>/||u_r||^2 <= e_ritz,
     yielding a pure in-sector witness |psi_*> that certifies the solver's returned energy directly
     through hybrid_quantum_solver.certification.certify_energies without postselection.

PySCF + Qiskit + certkit CLI only (no block2 execution).
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

from hybrid_quantum_solver.certification import (
    Verdict,
    certified,
    certify_energies,
    require_verdict,
)
from hybrid_quantum_solver.dmrg_reference import fci_energy
from hybrid_quantum_solver.molecular_hamiltonian import (
    MolecularHamiltonian,
    build_hamiltonian_from_integrals,
)
from hybrid_quantum_solver.quantum_krylov_solver import ritz_pairs
from nbn_dmrg_reference import load_nbn_cas
from qdrift_krylov import check_reference, partition_drift_single_mask, sector_mask

# Preregistered unseen evaluation seeds (exploratory scoping inspected seeds 0, 1, 2 only).
EVAL_SEEDS: tuple[int, ...] = (20261223, 20261224, 20261225, 20261226, 20261227)


@dataclass(frozen=True)
class CertifiedDriftSplitResult:
    """Certificate-or-abstention result for drift_split_qdrift_krylov."""

    dim: int
    rank: int
    unverified_energy: float
    certificate: Verdict
    max_leakage: float
    dt: float
    tau: float
    lam_rem: float
    lam_full: float

    def __post_init__(self) -> None:
        require_verdict(self)

    @property
    def energy(self) -> float:
        """Certified total energy (Ha); raises EnergyAbstained unless certkit VERIFIED it."""
        return float(certified(self.unverified_energy, self.certificate))


def load_nbn_cas44_hamiltonian(
    nelec: tuple[int, int] = (2, 2),
) -> tuple[MolecularHamiltonian, float]:
    """Load frozen vendored NbN CAS(4,4) in sector ``nelec`` (zero SCF) + exact PySCF FCI energy."""
    h1, eri, cas_nelec, e_core = load_nbn_cas(norb=4, nelec=nelec)
    mh = build_hamiltonian_from_integrals(h1, eri, cas_nelec, e_core)
    ref_fci = float(fci_energy(h1, eri, cas_nelec, e_core))
    return mh, ref_fci


def sector_lowest_determinant(mh: MolecularHamiltonian) -> tuple[int, float, np.ndarray]:
    """Return ``(det_index, total_energy, psi0)`` of the lowest-energy determinant in ``mh``'s sector."""
    part = partition_drift_single_mask(mh)
    diag_total = mh.energy_offset + part.identity_shift + part.diag_h0
    in_idx = np.where(sector_mask(mh))[0]
    if in_idx.size == 0:
        raise ValueError(f"empty (N_alpha, N_beta)={mh.num_particles} sector")
    best_pos = int(np.argmin(diag_total[in_idx]))
    det_idx = int(in_idx[best_pos])
    det_energy = float(diag_total[det_idx])
    psi0 = np.zeros(1 << mh.num_qubits, dtype=complex)
    psi0[det_idx] = 1.0
    return det_idx, det_energy, psi0


def with_determinant_reference(mh: MolecularHamiltonian, det_index: int) -> MolecularHamiltonian:
    """Return a copy of ``mh`` whose ``hf_circuit`` prepares computational-basis state ``det_index``."""
    d = 1 << mh.num_qubits
    if not (0 <= det_index < d) or not bool(sector_mask(mh)[det_index]):
        raise ValueError(
            f"determinant {det_index} lies outside (N_alpha, N_beta)={mh.num_particles}"
        )
    qc = QuantumCircuit(mh.num_qubits)
    for q in range(mh.num_qubits):
        if (det_index >> q) & 1:
            qc.x(q)
    e_det = mh.total_energy(
        float(np.real(Statevector(qc).expectation_value(mh.qubit_hamiltonian)))
    )
    return replace(mh, hf_circuit=qc, hf_energy=e_det)


def _best_walk_witness(H_sparse, walks: list[np.ndarray], c0: np.ndarray) -> np.ndarray:
    """Pure walk state u_r / ||u_r|| (u_r = V_r c0) minimizing <u_r|H|u_r>/||u_r||^2 <= e_ritz."""
    best_rq = float("inf")
    best_psi: np.ndarray | None = None
    for V in walks:
        u = V @ c0
        nrm = float(np.linalg.norm(u))
        if nrm <= 1e-14:
            continue
        psi = u / nrm
        rq = float(np.real(np.vdot(psi, H_sparse @ psi)))
        if rq < best_rq:
            best_rq = rq
            best_psi = psi
    if best_psi is None:
        raise RuntimeError("all walk Krylov combinations had zero norm")
    return best_psi


def certified_drift_split_qdrift_krylov(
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
    certificate_dir: str | Path | None = None,
) -> CertifiedDriftSplitResult:
    """Run symmetric Strang drift-split single-mask qDRIFT Krylov and certify via certkit."""
    op = mh.qubit_hamiltonian
    H_sparse = op.to_matrix(sparse=True)
    psi0_arr = mh.hf_state().data if psi0 is None else np.asarray(psi0, dtype=complex)
    check_reference(mh, psi0_arr)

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
    walks: list[np.ndarray] = []

    for _ in range(realizations):
        states = [psi0_arr]
        x = psi0_arr.copy()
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
        walks.append(V)
        S_acc += V.conj().T @ V
        H_acc += V.conj().T @ (H_sparse @ V)

    S = 0.5 * (S_acc + S_acc.conj().T) / realizations
    H = 0.5 * (H_acc + H_acc.conj().T) / realizations
    vals, C, rank = ritz_pairs(H, S, threshold)
    e_elec = float(vals[0])
    c0 = C[:, 0]
    (cert,) = certify_energies(
        mh,
        [(e_elec, lambda: _best_walk_witness(H_sparse, walks, c0))],
        certificate_dir,
    )
    return CertifiedDriftSplitResult(
        dim=M,
        rank=rank,
        unverified_energy=mh.total_energy(e_elec),
        certificate=cert,
        max_leakage=max_leak,
        dt=dt,
        tau=theta_rem,
        lam_rem=part.lam_rem,
        lam_full=part.lam_full,
    )


if __name__ == "__main__":
    from qdrift_krylov import qdrift_krylov

    mh, fci = load_nbn_cas44_hamiltonian((2, 2))
    det_idx, det_e, psi0 = sector_lowest_determinant(mh)
    part = partition_drift_single_mask(mh)
    print(
        f"NbN CAS(4,4) (2,2): E_FCI={fci:.8f} Ha  det_min=0b{det_idx:08b} "
        f"(+{(det_e - fci) * 1e3:.3f} mHa)  E_HF_slot0={mh.hf_energy:.6f} Ha"
    )
    print(
        f"lam_full={part.lam_full:.6f} Ha  lam_rem={part.lam_rem:.6f} Ha  "
        f"(lam_full/lam_rem)^2={(part.lam_full / part.lam_rem) ** 2:.2f}x"
    )
    for seed in EVAL_SEEDS:
        r50 = certified_drift_split_qdrift_krylov(
            mh, krylov_dim=6, samples_per_step=50, realizations=20, seed=seed, psi0=psi0
        )
        r400 = certified_drift_split_qdrift_krylov(
            mh, krylov_dim=6, samples_per_step=400, realizations=20, seed=seed, psi0=psi0
        )
        p400 = qdrift_krylov(
            mh, krylov_dim=6, samples_per_step=400, realizations=20, seed=seed, psi0=psi0
        )
        print(
            f"  seed={seed}: split(L=50)={(r50.energy - fci) * 1e3:+.4f} mHa  "
            f"split(L=400)={(r400.energy - fci) * 1e3:+.4f} mHa (leak={r400.max_leakage:.1e}, "
            f"{r400.certificate.rule} {r400.certificate.line.split()[0]})  "
            f"plain(L=400)={(p400.energy - fci) * 1e3:+.4f} mHa (leak={p400.max_leakage:.4f})"
        )
