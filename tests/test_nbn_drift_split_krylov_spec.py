"""Gates G1-G4 for specs/SPEC_nbn_drift_split_krylov.md (chem-wga).

Certified drift-split single-mask qDRIFT Krylov on the frozen vendored NbN CAS(4,4) (2,2)
transition-metal active space (specs/nbn_scf_reference.chk), starting from the sector's
lowest-energy computational-basis determinant and evaluated on preregistered unseen seeds
EVAL_SEEDS = (20261223, 20261224, 20261225, 20261226, 20261227).

PySCF + Qiskit + out-of-process certkit checker only (no block2 execution).
"""
from __future__ import annotations

from functools import cache
import json
import math
import subprocess
import sys

from certkit.operators import operator_ref
from certkit.schema import h2f
import numpy as np
import pytest

from hybrid_quantum_solver import QuantumKrylovSolver, certification
from hybrid_quantum_solver.certification import EnergyAbstained, Verdict
from nbn_drift_split_krylov import (
    EVAL_SEEDS,
    CertifiedDriftSplitResult,
    certified_drift_split_qdrift_krylov,
    load_nbn_cas44_hamiltonian,
    sector_lowest_determinant,
    with_determinant_reference,
)
from qdrift_krylov import (
    drift_split_channel_metrics,
    drift_split_qdrift_krylov,
    partition_drift_single_mask,
    qdrift_krylov,
    sector_ground_energy,
    sector_mask,
)

EXPECTED_EVAL_SEEDS = (20261223, 20261224, 20261225, 20261226, 20261227)
PAD_MAX = 1e-7


@cache
def _nbn_22():
    return load_nbn_cas44_hamiltonian((2, 2))


@cache
def _nbn_31():
    return load_nbn_cas44_hamiltonian((3, 1))


def _materialize_generator(d: int, mask: int, o_vec: np.ndarray) -> np.ndarray:
    idx = np.arange(d, dtype=np.uint32)
    mat = np.zeros((d, d), dtype=complex)
    mat[idx ^ mask, idx] = o_vec
    return mat


def _leaks(obj, values, path="", depth=0):
    found = []
    if isinstance(obj, (bool, int, np.integer, str, bytes, type(None))) or depth > 4:
        return found
    if isinstance(obj, (float, np.floating)):
        if "unverified" not in path and any(
            math.isfinite(v) and abs(float(obj) - v) <= PAD_MAX for v in values
        ):
            found.append(path)
        return found
    if isinstance(obj, (list, tuple)):
        for i, item in enumerate(obj):
            found += _leaks(item, values, f"{path}[{i}]", depth + 1)
        return found
    for name in dir(obj):
        if name.startswith("_"):
            continue
        try:
            item = getattr(obj, name)
        except EnergyAbstained:
            continue
        if callable(item):
            continue
        found += _leaks(item, values, f"{path}.{name}", depth + 1)
    return found


# G1 -- single-mask partition, >10,000x lambda^2 compression, & reference-determinant ordering trap.
def test_g1_nbn_partition_lambda_compression_and_reference_determinant():
    assert EVAL_SEEDS == EXPECTED_EVAL_SEEDS
    mh22, fci22 = _nbn_22()
    mh31, fci31 = _nbn_31()

    # (2,2) and (3,1) share the degenerate S=1 triplet ground state, which is the global Fock floor.
    assert abs(fci22 - sector_ground_energy(mh22)) < 1e-11
    assert abs(fci22 - mh22.ground_state_energy()) < 1e-11
    assert abs(fci22 - fci31) < 1e-11

    part = partition_drift_single_mask(mh22)
    h_dense = mh22.qubit_hamiltonian.to_matrix()
    d = h_dense.shape[0]
    h_rec = np.diag(part.identity_shift + part.diag_h0).astype(complex)
    max_trip_defect = 0.0
    for xm, w, o_n in zip(part.masks, part.weights, part.normed_offdiag):
        hg = _materialize_generator(d, int(xm), o_n)
        assert np.max(np.abs(hg - hg.conj().T)) < 1e-12
        assert np.max(np.abs(hg @ hg - np.diag(o_n**2))) < 1e-12
        assert abs(np.linalg.norm(hg, ord=2) - 1.0) < 1e-12
        max_trip_defect = max(max_trip_defect, float(np.max(np.abs(hg @ hg @ hg - hg))))
        h_rec += w * hg
    assert max_trip_defect > 0.1, max_trip_defect
    assert np.max(np.abs(h_dense - h_rec)) < 1e-11
    assert (part.lam_full / part.lam_rem) ** 2 > 10_000.0, (part.lam_full, part.lam_rem)

    # Reference determinant trap: hf_state() fills active orbital 0 (+1.7 Ha) and has zero GS overlap.
    evals, evecs = np.linalg.eigh(h_dense)
    gs_mask = evals - evals[0] < 1e-8
    hf_vec = mh22.hf_state().data
    gs_overlap_hf = float(np.sum(np.abs(evecs[:, gs_mask].conj().T @ hf_vec) ** 2))
    assert gs_overlap_hf < 1e-12, gs_overlap_hf
    assert mh22.hf_energy - fci22 > 1.5, (mh22.hf_energy, fci22)

    det_idx, det_energy, psi0 = sector_lowest_determinant(mh22)
    assert sector_mask(mh22)[det_idx]
    assert 15e-3 < det_energy - fci22 < 30e-3, (det_energy - fci22)
    gs_overlap_det = float(np.sum(np.abs(evecs[:, gs_mask].conj().T @ psi0) ** 2))
    # M_s = 0 open-shell S = 1 triplet (1/sqrt(2))(|up,down> + |down,up>): single-det weight is 1/2.
    assert 0.45 < gs_overlap_det < 0.55, gs_overlap_det

    mh22_ref = with_determinant_reference(mh22, det_idx)
    exact_step = QuantumKrylovSolver(mh22_ref).solve(6)
    assert exact_step.certificate.ok
    assert 0.0 <= exact_step.energy - fci22 < 1e-4, (exact_step.energy - fci22)

    # In (3,1) the lowest determinant is already within 1.74 nHa (< 1e-8 Ha) of exact triplet FCI.
    _, det31_energy, _ = sector_lowest_determinant(mh31)
    assert 0.0 <= det31_energy - fci31 < 1e-8


# G2 -- exact zero particle-number leakage without postselection across unseen seeds.
def test_g2_zero_sector_leakage_vs_plain_qdrift_on_unseen_seeds():
    mh22, fci22 = _nbn_22()
    part = partition_drift_single_mask(mh22)
    sec = sector_mask(mh22)
    d = 1 << mh22.num_qubits
    for xm, o_n in zip(part.masks, part.normed_offdiag):
        hg = _materialize_generator(d, int(xm), o_n)
        assert np.max(np.abs(hg[np.ix_(~sec, sec)])) < 1e-14

    _, _, psi0 = sector_lowest_determinant(mh22)
    split50 = [
        drift_split_qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=50, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        )
        for s in EVAL_SEEDS
    ]
    split400 = [
        drift_split_qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=400, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        )
        for s in EVAL_SEEDS
    ]
    assert max(r.max_leakage for r in split50) < 1e-13
    assert max(r.max_leakage for r in split400) < 1e-13
    assert all(r.energy >= fci22 - 1e-9 for r in split50 + split400)

    plain50 = [
        qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=50, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        )
        for s in EVAL_SEEDS
    ]
    plain400 = [
        qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=400, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        )
        for s in EVAL_SEEDS
    ]
    assert float(np.median([r.max_leakage for r in plain50])) > 0.015
    assert min(r.max_leakage for r in plain400) > 1e-3


# G3 -- matched-budget accuracy on unseen seeds in (2,2) & Lean DriftSplit channel bounds.
def test_g3_unseen_seed_accuracy_gain_and_lean_channel_bounds():
    mh22, fci22 = _nbn_22()
    _, _, psi0 = sector_lowest_determinant(mh22)

    err50 = np.array([
        drift_split_qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=50, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        ).energy - fci22
        for s in EVAL_SEEDS
    ])
    err400 = np.array([
        drift_split_qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=400, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        ).energy - fci22
        for s in EVAL_SEEDS
    ])
    plain400 = np.array([
        qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=400, realizations=20,
            postselect=False, seed=s, psi0=psi0,
        ).energy - fci22
        for s in EVAL_SEEDS
    ])

    med50 = float(np.median(err50))
    med400 = float(np.median(err400))
    med_plain400 = float(np.median(plain400))

    assert np.all(err50 >= -1e-9) and np.all(err400 >= -1e-9)
    assert med50 < 5e-4, err50
    assert med400 < 1.5e-4, err400
    assert float(np.max(err400)) < 2.5e-4, err400
    assert med50 > med400, (med50, med400)
    assert med_plain400 > 10e-3, plain400
    assert med400 < 0.01 * med_plain400, (med400, med_plain400)

    # Lean-4 SqDriftFormal.Hybrid.DriftSplit finite-N trajectory bounds on NbN CAS(4,4) (2,2).
    in_idx = np.where(sector_mask(mh22))[0]
    det_idx = int(np.argmax(np.abs(psi0)))
    other_idx = int(next(i for i in in_idx if int(i) != det_idx))
    psi_sup = np.zeros(1 << mh22.num_qubits, dtype=complex)
    psi_sup[det_idx] = math.sqrt(0.75)
    psi_sup[other_idx] = math.sqrt(0.25)

    w = np.linalg.eigvalsh(mh22.qubit_hamiltonian.to_matrix())
    dt = float(np.pi / (w[-1] - w[0]))
    for steps in (16, 64):
        m = drift_split_channel_metrics(mh22, t=dt, steps=steps, psi0=psi_sup, symmetric=True)
        assert m["trace_leakage"] < 1e-13
        assert m["distance"] <= m["trajectory_variance_bound"] + 1e-9, m
        assert m["trajectory_variance_bound"] <= m["asymmetric_cubic_bound"] + 1e-9, m
        if steps == 64:
            assert m["trajectory_variance_bound"] < 1e-3, m
            assert m["trajectory_variance_bound"] < 1e-4 * m["campbell_full_bound"], m


# G4 (DEFINITION OF DONE) -- out-of-process certkit certification & certificate-or-abstention.
def test_g4_certkit_lambda_min_enclosure_and_abstention(tmp_path, monkeypatch):
    mh22, fci22 = _nbn_22()
    _, _, psi0 = sector_lowest_determinant(mh22)
    want_ref = operator_ref(certification.encode_hamiltonian(mh22))
    lam_min = fci22 - mh22.energy_offset

    for s in EVAL_SEEDS:
        cert_dir = tmp_path / f"seed_{s}"
        res = certified_drift_split_qdrift_krylov(
            mh22, krylov_dim=6, samples_per_step=400, realizations=20,
            postselect=False, seed=s, psi0=psi0, certificate_dir=cert_dir,
        )
        assert isinstance(res, CertifiedDriftSplitResult)
        assert isinstance(res.certificate, Verdict)
        assert res.certificate.ok and res.certificate.line.startswith("VERIFIED"), res.certificate
        assert res.energy == res.unverified_energy
        assert 0.0 <= res.energy - fci22 < 2.5e-4, (s, res.energy - fci22)

        e_elec = res.energy - mh22.energy_offset
        assert 0.0 <= res.certificate.hi - e_elec <= PAD_MAX
        assert res.certificate.lo <= lam_min <= res.certificate.hi

        cert_path = cert_dir / f"{res.certificate.name}.json"
        op_path = cert_dir / "operator.json"
        assert cert_path.is_file() and op_path.is_file()
        enclosure = json.loads(cert_path.read_text())["claim"]["enclosure"]
        assert (h2f(enclosure["lo"]), h2f(enclosure["hi"])) == (
            res.certificate.lo,
            res.certificate.hi,
        )
        proc = subprocess.run(
            [
                sys.executable, "-m", "certkit.cli", "check",
                "--require-kind", "lambda_min_enclosure",
                "--operator-ref", want_ref,
                str(cert_path), str(op_path),
            ],
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0 and proc.stdout.startswith("VERIFIED"), proc.stdout + proc.stderr

    # Certificate-or-abstention discipline: refused certificate raises EnergyAbstained & leaks nothing.
    monkeypatch.setattr(
        certification, "check_certificate",
        lambda *a, **k: (False, "ABSTAIN   refused by G4 test"),
    )
    refused = certified_drift_split_qdrift_krylov(
        mh22, krylov_dim=6, samples_per_step=400, realizations=20,
        postselect=False, seed=EVAL_SEEDS[0], psi0=psi0,
    )
    assert not refused.certificate.ok and refused.certificate.line.startswith("ABSTAIN")
    with pytest.raises(EnergyAbstained):
        _ = refused.energy
    raw = refused.unverified_energy
    leaks = _leaks(refused, [raw, raw - mh22.energy_offset])
    assert not leaks, f"abstained energy leaked via {leaks}"
