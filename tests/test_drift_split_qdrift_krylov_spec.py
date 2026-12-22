"""Gates for specs/SPEC_drift_split_qdrift_krylov.md -- Strang drift-split single-mask qDRIFT Krylov.

Verifies exact single-mask decomposition, zero particle-number sector leakage without postselection,
unconditional N-electron variational floor on H + mu*N, matched-budget accuracy gain over plain
qdrift_krylov, compliance with Lean-4 SqDriftFormal.Hybrid.DriftSplit finite-N trajectory bounds,
and necessity of symmetric Strang half-steps over one-sided Lie splitting.
"""
from __future__ import annotations

import dataclasses
import math
from functools import cache

import numpy as np
import pytest
from qiskit.quantum_info import SparsePauliOp

from hybrid_quantum_solver.molecular_hamiltonian import build_molecular_hamiltonian
from qdrift_krylov import (
    drift_split_channel_metrics,
    drift_split_qdrift_krylov,
    partition_drift_single_mask,
    qdrift_krylov,
    sector_ground_energy,
    sector_mask,
)

H2O_GEO = "O 0 0 0; H 0 0.757 0.586; H 0 -0.757 0.586"
H4_GEO = "H 0 0 0; H 0 0 1.0; H 0 0 2.0; H 0 0 3.0"
SEEDS = (0, 1, 2)
CHEM_ACC = 1.6e-3


@cache
def _h2o(ne: int, no: int, mu: float = 0.0):
    mh = build_molecular_hamiltonian(H2O_GEO, "sto3g", active_electrons=ne, active_orbitals=no)
    if mu:
        n = mh.num_qubits
        n_op = SparsePauliOp.from_sparse_list(
            [("", [], n / 2)] + [("Z", [q], -0.5) for q in range(n)], n
        )
        mh = dataclasses.replace(mh, qubit_hamiltonian=(mh.qubit_hamiltonian + mu * n_op).simplify())
    return mh


@cache
def _h4():
    return build_molecular_hamiltonian(H4_GEO, "sto3g")


def _materialize_generator(d: int, mask: int, o_vec: np.ndarray) -> np.ndarray:
    idx = np.arange(d, dtype=np.uint32)
    mat = np.zeros((d, d), dtype=complex)
    mat[idx ^ mask, idx] = o_vec
    return mat


# G1 -- exact single-mask decomposition, unit-norm generators, diagonal-square law, and lambda^2 cut.
def test_g1_single_mask_partition_and_lambda_compression():
    for label, mh, min_sq_ratio, expect_all_trip in [
        ("h2o_22", _h2o(2, 2), 10.0, True),
        ("h2o_44", _h2o(4, 4), 80.0, False),
        ("h4", _h4(), 10.0, False),
    ]:
        part = partition_drift_single_mask(mh)
        h_dense = mh.qubit_hamiltonian.to_matrix()
        d = h_dense.shape[0]
        h_rec = np.diag(part.identity_shift + part.diag_h0).astype(complex)
        max_trip_defect = 0.0
        for xm, w, o_n in zip(part.masks, part.weights, part.normed_offdiag):
            hg = _materialize_generator(d, int(xm), o_n)
            assert np.max(np.abs(hg - hg.conj().T)) < 1e-12, label
            assert np.max(np.abs(hg @ hg - np.diag(o_n**2))) < 1e-12, label
            assert abs(np.linalg.norm(hg, ord=2) - 1.0) < 1e-12, label
            max_trip_defect = max(max_trip_defect, float(np.max(np.abs(hg @ hg @ hg - hg))))
            h_rec += w * hg
        if expect_all_trip:
            assert max_trip_defect < 1e-12, (label, max_trip_defect)
        else:
            # Spectator-Z merging into pure x_mask blocks creates multi-valued block amplitudes:
            assert max_trip_defect > 0.1, (label, max_trip_defect)
        assert np.max(np.abs(h_dense - h_rec)) < 1e-12, label
        assert abs(part.lam_rem - float(np.sum(part.weights))) < 1e-12
        assert (part.lam_full / part.lam_rem) ** 2 > min_sq_ratio, (label, part.lam_full, part.lam_rem)


# G2 -- exact zero sector leakage without postselection & unconditional N-electron floor on H + mu*N.
def test_g2_zero_sector_leakage_and_unconditional_floor():
    for mh in (_h2o(4, 4), _h4()):
        part = partition_drift_single_mask(mh)
        sec = sector_mask(mh)
        d = 1 << mh.num_qubits
        for xm, o_n in zip(part.masks, part.normed_offdiag):
            hg = _materialize_generator(d, int(xm), o_n)
            assert np.max(np.abs(hg[np.ix_(~sec, sec)])) < 1e-14
        runs = [
            drift_split_qdrift_krylov(mh, krylov_dim=6, samples_per_step=50, realizations=20,
                                      postselect=False, seed=s)
            for s in SEEDS
        ]
        assert max(r.max_leakage for r in runs) < 1e-13

    # Adversarial chemical-potential shift mu = -2.0 Ha from SPEC_qdrift_krylov G4:
    mh_shift = _h2o(4, 4, mu=-2.0)
    ref = sector_ground_energy(mh_shift)
    assert mh_shift.ground_state_energy() < ref - 1.0
    plain_errs = np.array([
        qdrift_krylov(mh_shift, krylov_dim=6, samples_per_step=400, realizations=20,
                      postselect=False, seed=s).energy - ref
        for s in SEEDS
    ])
    assert np.all(plain_errs < -5e-3), plain_errs  # plain Pauli qDRIFT violates sector floor

    split_runs = [
        drift_split_qdrift_krylov(mh_shift, krylov_dim=6, samples_per_step=400, realizations=20,
                                  postselect=False, seed=s)
        for s in SEEDS
    ]
    split_errs = np.array([r.energy - ref for r in split_runs])
    assert max(r.max_leakage for r in split_runs) < 1e-13
    assert np.all(split_errs >= -1e-9), split_errs
    assert float(np.median(split_errs)) < CHEM_ACC, split_errs


# G3 (definition of done) -- matched-budget convergence & chemical accuracy on H2O CAS(4,4) by L=400.
def test_g3_matched_budget_convergence_and_accuracy_gain():
    mh44 = _h2o(4, 4)
    ref44 = sector_ground_energy(mh44)
    err50 = np.array([
        drift_split_qdrift_krylov(mh44, krylov_dim=6, samples_per_step=50, realizations=20, seed=s).energy - ref44
        for s in SEEDS
    ])
    err400 = np.array([
        drift_split_qdrift_krylov(mh44, krylov_dim=6, samples_per_step=400, realizations=20, seed=s).energy - ref44
        for s in SEEDS
    ])
    plain400 = np.array([
        qdrift_krylov(mh44, krylov_dim=6, samples_per_step=400, realizations=20, seed=s).energy - ref44
        for s in SEEDS
    ])
    assert np.all(err50 >= -1e-9) and np.all(err400 >= -1e-9)
    med50, med400, med_plain400 = float(np.median(err50)), float(np.median(err400)), float(np.median(plain400))
    assert med50 > med400, (med50, med400)
    assert med50 < CHEM_ACC, med50
    assert med400 < 5e-4, med400
    assert med400 < 0.15 * med_plain400, (med400, med_plain400)

    mh_h4 = _h4()
    ref_h4 = sector_ground_energy(mh_h4)
    split_h4 = float(np.median([
        drift_split_qdrift_krylov(mh_h4, krylov_dim=6, samples_per_step=400, realizations=20, seed=s).energy - ref_h4
        for s in SEEDS
    ]))
    plain_h4 = float(np.median([
        qdrift_krylov(mh_h4, krylov_dim=6, samples_per_step=400, realizations=20, seed=s).energy - ref_h4
        for s in SEEDS
    ]))
    assert split_h4 >= -1e-9
    assert split_h4 < 0.30 * plain_h4, (split_h4, plain_h4)


# G4 -- compliance with Lean-4 SqDriftFormal.Hybrid.DriftSplit finite-N trajectory bounds.
@pytest.mark.parametrize("ne,no", [(2, 2), (4, 4)])
def test_g4_lean_drift_split_trajectory_bounds(ne: int, no: int):
    mh = _h2o(ne, no)
    sec = sector_mask(mh)
    in_idx = np.where(sec)[0]
    psi0 = np.zeros(1 << mh.num_qubits, dtype=complex)
    psi0[in_idx[0]] = math.sqrt(0.75)
    psi0[in_idx[-1]] = math.sqrt(0.25)

    w = np.linalg.eigvalsh(mh.qubit_hamiltonian.to_matrix())
    dt = float(np.pi / (w[-1] - w[0]))
    for steps in (16, 64):
        m = drift_split_channel_metrics(mh, t=dt, steps=steps, psi0=psi0, symmetric=True)
        assert m["trace_leakage"] < 1e-13
        assert m["distance"] <= m["trajectory_variance_bound"] + 1e-9, m
        assert m["trajectory_variance_bound"] <= m["asymmetric_cubic_bound"] + 1e-9, m
        if (ne, no) == (4, 4) and steps == 64:
            assert m["trajectory_variance_bound"] < 0.05, m
            assert m["trajectory_variance_bound"] < 0.05 * m["campbell_full_bound"], m


# G5 -- symmetric Strang half-steps cancel {L_H0, L_Hrem}; one-sided Lie split does not.
def test_g5_symmetric_strang_beats_onesided_lie_split():
    mh = _h2o(2, 2)
    sec = sector_mask(mh)
    in_idx = np.where(sec)[0]
    psi0 = np.zeros(1 << mh.num_qubits, dtype=complex)
    psi0[in_idx[0]] = math.sqrt(0.7)
    psi0[in_idx[-1]] = math.sqrt(0.3)

    sym = drift_split_channel_metrics(mh, t=0.3, steps=32, psi0=psi0, symmetric=True, h0_scale=8.0)
    lie = drift_split_channel_metrics(mh, t=0.3, steps=32, psi0=psi0, symmetric=False, h0_scale=8.0)
    assert sym["distance"] <= sym["trajectory_variance_bound"] + 1e-9
    assert sym["distance"] < 0.20 * lie["distance"], (sym["distance"], lie["distance"])
