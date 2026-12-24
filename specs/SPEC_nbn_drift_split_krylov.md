# SPEC: Certified drift-split single-mask qDRIFT Krylov on NbN CAS(4,4)

**Status:** IMPLEMENTED (`chem-wga`) — all gates G1–G4 green (`tests/test_nbn_drift_split_krylov_spec.py`, ~22 s) on preregistered unseen `EVAL_SEEDS = (20261223, 20261224, 20261225, 20261226, 20261227)`.

---

## 1. Goal

Test whether symmetric diagonal-drift Strang splitting around single-mask grouped qDRIFT
(`SPEC_drift_split_qdrift_krylov.md`, backed by Lean 4 `SqDriftFormal.Hybrid.DriftSplit`) transfers
from main-group STO-3G benchmarks (`H₂O`, `H₄`) to an effective-core-potential transition-metal
active space (**NbN `CAS(4,4)` `(N_α, N_β) = (2, 2)`**, `8` qubits, LANL2DZ ECP, frozen vendored
reference `specs/nbn_scf_reference.chk`), and wrap the realization-averaged qDRIFT Krylov estimate in
an out-of-process **`certkit` `lambda_min_enclosure` certificate** via a pure in-sector walk-ensemble
minimum-Rayleigh witness without modifying `hybrid_quantum_solver`'s pinned public surface.

## 2. Background, scoping pitfalls, and honest framing

Extending `drift_split_qdrift_krylov` to niobium diatomics exposed three concrete electronic-structure
and experimental-design traps during problem scoping that shape this spec:

1. **Active-window orbital ordering trap (`mh.hf_state()` vs `sector_lowest_determinant`).**
   `nbn_dmrg_reference.load_nbn_cas(norb=4, nelec=(2, 2))` extracts a 4-orbital `(2, 2)` active
   window from the frozen spin-scanned `(10, 4)` UHF checkpoint `specs/nbn_scf_reference.chk` with
   zero SCF runtime. In that window, active orbital `0` lies `~1.7 Ha` *above* active orbitals
   `1, 2, 3`. Qiskit Nature's `HartreeFock(4, (2, 2))` (`mh.hf_state()`) occupies orbitals `{0, 1}`
   first, producing a determinant `> 1.9 Ha` above the `(2, 2)` FCI ground state
   (`E_FCI = -109.57211173824825 Ha`) with zero (`< 1e-12`) ground-state overlap, trapping any
   particle-number- and symmetry-conserving Krylov solver `~2.4 Ha` too high. Starting instead from
   `psi0 = sector_lowest_determinant(mh)` (the computational-basis determinant minimizing `⟨x|H|x⟩`
   in `sector_mask(mh)`, `22.05 mHa` above `E_FCI`) gives exact real-time `QuantumKrylovSolver`
   `< 0.1 mHa` error by `M = 6`.
2. **Degenerate `S = 1` triplet Fock-space minimum & moderate plain-qDRIFT leakage.**
   In this 4-orbital NbN window, the `(2, 2)` (`M_s = 0`) and `(3, 1)` (`M_s = +1`) sectors share the
   same `S = 1` triplet ground energy (`-109.57211173824825 Ha`), which is already the global minimum
   of `H` over all `2^8 = 256` Fock states (and in `(3, 1)`, `sector_lowest_determinant` is already
   the exact ground state). Consequently, nothing variational can fall below `E_FCI`, so the
   adversarial floor-violation sub-gate of `SPEC_drift_split_qdrift_krylov` G2 is dropped here.
   Furthermore, on exploratory seeds `(0, 1, 2)`, plain Pauli `qdrift_krylov` exhibits `3.4–6.7%`
   sector leakage at `L = 50` and `0.35–0.63%` at `L = 400` (whereas `drift_split_qdrift_krylov`
   leakage is machine zero), while `> 99%` of the Pauli 1-norm sits on the identity + commuting
   diagonal Z-layer (`λ_full = 7.094 Ha` vs `λ_rem = 0.0662 Ha`, `(λ_full / λ_rem)² = 11,496×`),
   leaving plain `qdrift_krylov` stuck at `18.4–19.8 mHa` error at `L = 400` vs `0.02–0.03 mHa` for
   drift-split.
3. **Why NbO was dropped.** Neutral NbO with the Nb LANL2DZ ECP has `21` electrons, making an
   even-electron `(2, 2)` active space in `4` orbitals impossible (`17` core electrons). An open-shell
   `CAS(3,4)` `(2, 1)` probe exposed two disqualifying artifacts: plain `scf.ROHF` fails to converge
   (`mf.converged == False`, quartet ground state orthogonal to the lowest determinant), while
   `mf.newton()` converges `87 mHa` lower to orbitals where the single starting determinant is already
   `0.51 mHa` from FCI (`< 1.6 mHa` passes trivially at `M = 1`). NbO is therefore excluded rather
   than gated on a trivial or unconverged reference.
4. **Seed preregistration discipline.** Exploratory scoping inspected seeds `(0, 1, 2)`. All gate
   thresholds in §5 and `tests/test_nbn_drift_split_krylov_spec.py` are fixed *before* running the
   fresh unseen evaluation tuple `EVAL_SEEDS = (20261223, 20261224, 20261225, 20261226, 20261227)`.

- **Can claim:** a `> 10,000×` `λ²` compression and `> 100×` stochastic Krylov accuracy gain at
  `L = 400` on the frozen 8-qubit NbN `CAS(4,4)` `(2, 2)` active-space Hamiltonian, zero
  `(N_α, N_β)` leakage without postselection, compliance with Lean-4 `SqDriftFormal.Hybrid.DriftSplit`
  trajectory bounds, and out-of-process `certkit` `lambda_min_enclosure` certification of the
  returned `drift_split_qdrift_krylov` energy on every unseen evaluation seed.
- **Cannot claim:** physical NbN equilibrium-bond thermochemistry (`specs/nbn_scf_reference.chk` is
  the pinned unwrapped-CIF `3.7255 Å` high-spin UHF orbital set documented in `SPEC_nbn_low_spin.md`
  §0); hardware/shot-noise execution; or `O(2^n)` classical statevector scalability beyond small CAS
  benchmarks.

## 3. Approach

1. **Deterministic frozen-checkpoint loader (`load_nbn_cas44_hamiltonian`).** Calls
   `nbn_dmrg_reference.load_nbn_cas(norb=4, nelec=nelec)` and
   `build_hamiltonian_from_integrals(h1, eri, nelec, e_core)` (no SCF run, no `block2` execution).
2. **Sector-minimum computational-basis reference (`sector_lowest_determinant`,
   `with_determinant_reference`).** Computes the exact diagonal `identity_shift + diag_h0` from
   `partition_drift_single_mask(mh)` restricted to `sector_mask(mh)`, selects the lowest-energy
   computational-basis index `idx_min` (tie-broken deterministically by smallest integer index), and
   returns both the normalized statevector `psi0` and (when needed by `QuantumKrylovSolver`) a
   `MolecularHamiltonian` copy whose `hf_circuit` prepares `|idx_min⟩` via `X` gates.
3. **Walk-ensemble witness for `certkit` certification (`certified_drift_split_qdrift_krylov`).**
   In realization-averaged qDRIFT Krylov, `H_sub = (1/R) Σ_r V_r† H_elec V_r` and
   `S_sub = (1/R) Σ_r V_r† V_r`. For the ground Ritz vector `c` (`c† S_sub c = 1`, Ritz value
   `e_ritz = c† H_sub c`), let `u_r = V_r c` be walk `r`'s unnormalized in-sector combination of
   Krylov states. Then `(1/R) Σ_r ‖u_r‖² = 1` and `(1/R) Σ_r ⟨u_r|H_elec|u_r⟩ = e_ritz`. Therefore
   at least one walk `r_*` with `‖u_{r_*}‖ > 0` has normalized pure state
   `ψ_* = u_{r_*} / ‖u_{r_*}‖` satisfying
   `⟨ψ_* | H_elec | ψ_*⟩ = min_{‖u_r‖ > 0} ⟨u_r|H_elec|u_r⟩ / ‖u_r‖² ≤ e_ritz`!
   Because every `V_r` is strictly in-sector (`max_leakage = 0`), `ψ_*` is an exact unit statevector
   in the `(2, 2)` sector whose Rayleigh quotient never exceeds `e_ritz`. Submitting
   `[(e_ritz, lambda: psi_star)]` to `hybrid_quantum_solver.certification.certify_energies` produces
   an out-of-process `certkit` `lambda_min_enclosure` certificate whose ceiling is `e_ritz + pad`
   (directly certifying the solver's returned `unverified_energy` via `gershgorin_rayleigh`, since the
   global Fock ground state is a degenerate triplet with `vals[0] == vals[1]`). The result type
   `CertifiedDriftSplitResult` gates `.energy` through `certification.certified(...)` and
   `certification.require_verdict(...)`, matching `SPEC_certificate_or_abstention.md`.

## 4. Public interface

Top-level module `nbn_drift_split_krylov.py` (leaves `hybrid_quantum_solver/` untouched):

```python
EVAL_SEEDS: tuple[int, ...] = (20261223, 20261224, 20261225, 20261226, 20261227)

@dataclass(frozen=True)
class CertifiedDriftSplitResult:
    dim: int
    rank: int
    unverified_energy: float
    certificate: Verdict
    max_leakage: float
    dt: float
    tau: float
    lam_rem: float
    lam_full: float

    @property
    def energy(self) -> float: ...  # returns certified(self.unverified_energy, self.certificate)

load_nbn_cas44_hamiltonian(nelec: tuple[int, int] = (2, 2)) -> tuple[MolecularHamiltonian, float]
sector_lowest_determinant(mh: MolecularHamiltonian) -> tuple[int, float, np.ndarray]
with_determinant_reference(mh: MolecularHamiltonian, det_index: int) -> MolecularHamiltonian
certified_drift_split_qdrift_krylov(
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
) -> CertifiedDriftSplitResult
```

## 5. Acceptance criteria (validation gates)

Encoded in `tests/test_nbn_drift_split_krylov_spec.py` before running `EVAL_SEEDS`.

- **G1 — Single-mask partition, `> 10,000×` `λ²` compression, & active-orbital ordering witness.**
  On NbN `CAS(4,4)` `(2, 2)`:
  - PySCF `fci_energy`, `sector_ground_energy(mh)`, and full Fock `mh.ground_state_energy()` agree to
    `< 1e-11 Ha` (and match the `(3, 1)` triplet partner `fci_energy` to `< 1e-11 Ha`).
  - `partition_drift_single_mask(mh)` reconstructs `mh.qubit_hamiltonian.to_matrix()` to `< 1e-11 Ha`;
    every `H_g` is Hermitian, obeys `H_g² = diag(o_g²)` to `< 1e-12`, and has `‖H_g‖_op = 1 ± 1e-12`;
    `max_g ‖H_g³ − H_g‖_op > 0.1`; and `(lam_full / lam_rem)² > 10_000`.
  - `mh.hf_state()` has `< 1e-12` ground-space overlap and `mh.hf_energy - E_FCI > 1.5 Ha`, whereas
    `sector_lowest_determinant(mh)` lies `15–30 mHa` above `E_FCI` with open-shell `M_s = 0` triplet
    overlap `0.45 < |⟨Ψ₀|ψ₀⟩|² < 0.55` (`≈ 1/2`), and exact `QuantumKrylovSolver`
    with `with_determinant_reference` at `M = 6` returns a `VERIFIED` energy within `< 1e-4 Ha` of
    `E_FCI` (while in `(3, 1)` `sector_lowest_determinant` is already within `< 1e-8 Ha` of `E_FCI`,
    at `1.735 nHa`).

> Revision note (v1 → v1.1, G1 deterministic reference checks): (a) v1 wrote `|⟨Ψ₀|ψ₀⟩|² > 0.90` in
> `(2, 2)` assuming a single-reference dominant determinant from the small `22.05 mHa` energy offset.
> Running G1 showed `|⟨Ψ₀|ψ₀⟩|² = 0.4999999989` (`1/2`): because the `(2, 2)` (`M_s = 0`) ground state
> is the open-shell `S = 1` triplet `(1/√2)(|1α1β 2α3β⟩ + |1α1β 3α2β⟩)` (`44.10 mHa` below the
> open-shell singlet), each spin-broken computational-basis determinant carries exact weight `1/2` on
> the triplet and `1/2` on the singlet (`0.5 × 44.10 = 22.05 mHa`). (b) In `(3, 1)`, v1 wrote
> `|E_det − E_FCI| < 1e-11 Ha`; residual coupling to high-lying orbital `0` across the `1.7 Ha` gap
> contributes `1.735 × 10⁻⁹ Ha` (`1.735 nHa`), so G1 gates `< 1e-8 Ha`. Unseen-seed gates G2–G4 passed
> v1 unchanged on the first run.
- **G2 — Exact zero particle-number leakage without postselection.** Every `H_g` has cross-sector
  norm `< 1e-14`. Across `EVAL_SEEDS` (`M = 6, R = 20, postselect=False, psi0=psi0_min`),
  `drift_split_qdrift_krylov` achieves `max_leakage < 1e-13` at both `L = 50` and `L = 400` and
  `unverified_energy >= E_FCI - 1e-9` on every seed, whereas plain `qdrift_krylov` has median
  `max_leakage > 0.015` at `L = 50` and `max_leakage > 1e-3` on every seed at `L = 400`.
- **G3 — Unseen-seed convergence in `(2, 2)` & Lean `SqDriftFormal.Hybrid.DriftSplit` bounds.**
  Across `EVAL_SEEDS` (`M = 6, R = 20, postselect=False, psi0=psi0_min`):
  - `drift_split` median error `< 0.5 mHa` at `L = 50` and `< 0.15 mHa` at `L = 400` (with every
    individual seed `< 0.25 mHa` at `L = 400`), and median error strictly decreases `L = 50 → 400`;
  - plain `qdrift_krylov` at `L = 400` has median error `> 10 mHa`, and `drift_split` median error at
    `L = 400` is `< 0.01 ×` plain `qdrift_krylov` (`> 100×` error reduction);
  - `drift_split_channel_metrics` at `t = dt`, `steps ∈ {16, 64}` from an in-sector superposition
    satisfies `trace_leakage < 1e-13`, `distance <= trajectory_variance_bound + 1e-9`,
    `trajectory_variance_bound <= asymmetric_cubic_bound + 1e-9`, and at `steps = 64`
    `trajectory_variance_bound < 1e-3` and `< 1e-4 * campbell_full_bound`.
- **G4 (DEFINITION OF DONE) — Out-of-process `certkit` certification & abstention discipline.**
  Across every seed in `EVAL_SEEDS` at `L = 400` (`M = 6, R = 20`):
  - `certified_drift_split_qdrift_krylov` returns `VERIFIED` (`certificate.ok == True`),
    `0 <= res.energy - E_FCI < 0.25e-3 Ha`, and an independent out-of-process
    `python -m certkit.cli check --require-kind lambda_min_enclosure --operator-ref <ref>` exits `0`
    with `lo + offset <= E_FCI <= hi + offset` and `0 <= (hi + offset) - res.energy <= 1e-7 Ha`;
  - when the checker abstains, `res.certificate.ok` is `False`, reading `res.energy` raises
    `EnergyAbstained`, and no public field without `unverified` in its name leaks the refused energy.

## 6. Implementation plan (test-first)

1. Write `tests/test_nbn_drift_split_krylov_spec.py` with fixed thresholds on `EVAL_SEEDS` and confirm
   RED before implementing `nbn_drift_split_krylov.py`.
2. Implement `nbn_drift_split_krylov.py` and run `EVAL_SEEDS`.
3. Record the observed `EVAL_SEEDS` measurements in §9 / `specs/BACKLOG.md`, run `make gates`,
   `make test`, and `make lint`, and close `chem-wga`.

## 7. Out of scope

- NbO active-space benchmarks (excluded for the 21-electron parity / ROHF convergence & 0.51 mHa
  starting-determinant reasons documented in §2.3).
- Larger NbN active spaces (`CAS(14,14)` = 28 qubits, beyond dense `certkit` / statevector gates) and
  re-running SCF on `specs/nbn_mp-2634.cif`.
- Shot noise, device noise, and multi-qubit circuit compilation of 4-flip mask rotations.

## 8. Caveats and risks

- **R1 — Degenerate Fock-space triplet (`vals[0] == vals[1]`):** Temple's inequality requires a
  strictly positive gap `beta > th` above the ground eigenvalue; because `(2, 2)` and `(3, 1)` are
  degenerate in full Fock space, `certify_ground_state` automatically falls back to
  `gershgorin_rayleigh`, giving a rigorous certified upper bound `hi = E_elec + pad` (`< 0.25 mHa`
  above `E_FCI`) paired with a loose Gershgorin lower bound `lo`.
- **R2 — Metastable unwrapped-CIF orbitals:** `specs/nbn_scf_reference.chk` is a frozen artifact at
  `d(Nb–N) = 3.7255 Å` (`SPEC_nbn_low_spin.md` §0); results benchmark the 8-qubit transition-metal
  CAS Hamiltonian, not bulk or equilibrium diatomic NbN experiments.

## 9. Deliverables

- `specs/SPEC_nbn_drift_split_krylov.md` and `specs/BACKLOG.md` entry.
- `nbn_drift_split_krylov.py`.
- `tests/test_nbn_drift_split_krylov_spec.py` (gates G1–G4).

## 10. Measured results on unseen `EVAL_SEEDS` (2026-12-23, macOS arm64)

- **System:** Frozen vendored NbN `CAS(4,4)` `(2, 2)` (`8` qubits, `36`-determinant sector,
  `specs/nbn_scf_reference.chk`), `E_FCI = -109.57211173824825 Ha` (degenerate `S = 1` triplet with
  `(3, 1)`).
- **Reference determinants:** `mh.hf_state()` (`E = -107.117690 Ha`, `+2.454 Ha` above `E_FCI`,
  ground-space overlap `< 1e-12`) vs `sector_lowest_determinant(mh)` (`det_min = 0b01101100`,
  `E = -109.55006338 Ha`, `+22.048 mHa`, `M_s = 0` triplet overlap `0.50000000`; exact `M = 6`
  `QuantumKrylovSolver` `VERIFIED` at `< 0.1 mHa`).
- **Single-mask compression:** `λ_full = 7.093994 Ha` → `λ_rem = 0.066164 Ha`,
  `(λ_full / λ_rem)² = 11,495.73×`.

| Seed | Drift-split `L = 50` err (mHa) | Drift-split `L = 400` err (mHa) | Drift-split leak | `certkit` verdict (`L = 400`) | Plain `qdrift_krylov` `L = 400` err (mHa) | Plain `L = 400` leak |
|---:|---:|---:|---:|---|---:|---:|
| `20261223` | `+0.1150` | `+0.0219` | `0.0` | `gershgorin_rayleigh VERIFIED` | `+17.8734` | `0.0042` |
| `20261224` | `+0.1194` | `+0.0235` | `0.0` | `gershgorin_rayleigh VERIFIED` | `+18.4482` | `0.0085` |
| `20261225` | `+0.1257` | `+0.0276` | `0.0` | `gershgorin_rayleigh VERIFIED` | `+19.0436` | `0.0036` |
| `20261226` | `+0.0844` | `+0.0230` | `0.0` | `gershgorin_rayleigh VERIFIED` | `+18.8308` | `0.0041` |
| `20261227` | `+0.1912` | `+0.0253` | `0.0` | `gershgorin_rayleigh VERIFIED` | `+19.3680` | `0.0047` |
| **Median** | **`+0.1194`** | **`+0.0235`** | **`0.0`** | **5/5 `VERIFIED`** | **`+18.8308`** | **`0.0042`** |

Median error reduction at `L = 400`: **`801.3×`** (`18.8308 → 0.0235 mHa`).
