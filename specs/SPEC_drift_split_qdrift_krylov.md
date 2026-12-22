# SPEC: Symmetric drift-split single-mask qDRIFT Krylov (Strang–Tripotent qDRIFT)

**Status:** IMPLEMENTED (`chem-hem`) — all gates G1–G5 green (`tests/test_drift_split_qdrift_krylov_spec.py`, ~27 s), paired with Lean 4 formalization `SqDriftFormal.Hybrid.DriftSplit` (`mathgraph-lzhn`, `mathgraph-1l5p`, 229 declarations, standard axioms only).

---

## 1. Goal

Partitioning a real Jordan–Wigner molecular Hamiltonian by computational-basis bitflip mask into
`H = c_I I + H_diag + Σ_g h_g H_g` and evolving each step via the **symmetric Strang drift-split
qDRIFT channel** `S_τ = E_{H_diag, τ/2} ∘ Q_{rem, τ} ∘ E_{H_diag, τ/2}` simultaneously (a) cuts the
stochastic 1-norm square `λ²` by `> 80×` on H₂O CAS(4,4) (`> 10×` on linear H₄), reaching chemical
accuracy (`< 1.6 mHa`) on H₂O CAS(4,4) by `L = 400` (where plain `qdrift_krylov` fails at `3.4 mHa`
in `SPEC_qdrift_krylov` G3), (b) enforces **exact zero `(N_α, N_β)` particle-number leakage** on
every random realization without postselection—unconditionally preserving the N-electron FCI
variational floor even on the adversarial `H + μN̂` (`μ = −2 Ha`) witness of `SPEC_qdrift_krylov` G4,
and (c) satisfies the machine-checked finite-N Peano–Bochner trajectory bound of
`SqDriftFormal.Hybrid.DriftSplit` with zero violations above `1e-9`.

## 2. Background and honest framing

`SPEC_qdrift_krylov.md` exposed two structural bottlenecks of plain Pauli-string qDRIFT Krylov and
explicitly marked *"Trotter–qDRIFT hybrids; partial randomization"* out of scope (§7):

1. **Identity + diagonal Z-norm inflation (G3).** On H₂O/STO-3G CAS(4,4), `λ_full = 11.22 Ha`, of
   which `4.31 Ha` is the identity term (`L_{c_I I} = 0`) and `5.71 Ha` is commuting diagonal
   Pauli-Z strings (`Z_p`, `Z_p Z_q`) whose exact propagator `exp(−i(τ/2) H_diag)` is a single
   commuting phase layer with zero internal Trotter error. Only `λ_rem = 1.202 Ha` sits on
   off-diagonal excitations (`(λ_full / λ_rem)² = 87.1×`).
2. **Particle-number sector leakage (G4).** Individual Pauli strings (`XX…`, `YY…`) do not conserve
   `(N_α, N_β)`, leaking up to 15% of the state norm on H₂O CAS(4,4) and dropping un-postselected
   Ritz energies `10–42 mHa` *below* sector FCI when another sector lies lower (`H + μN̂`). Grouping
   all Pauli strings that share a nonzero bitflip mask `m_X ≠ 0` into `G_{m_X}` gives
   `⟨x ⊕ m_X | G_{m_X} | x⟩ = ⟨x ⊕ m_X | H | x⟩`, so **every** diagonal quantum number conserved by
   `H` is automatically conserved term-by-term by every `H_g = G_{m_X} / ‖G_{m_X}‖_op` (and restores
   exact Brillouin cancellation `⟨F_i^a | G_{m_X} | F⟩ = F_{ai} = 0` across spectator Z-strings).

Prior art: hybrid deterministic–randomized product formulas (Hagan & Wiebe, *Quantum* 7, 1181, 2023;
Campbell, PRL 123, 070503, 2019); Peano-kernel Strang commutator bounds (Childs et al., PRX 11,
011020, 2021); single-mask / tripotent path algebra (`SqDriftFormal.Stochastic.Tripotent` and
`SqDriftFormal.Hybrid.DriftSplit`).

- **Can claim:** a Lean-4-backed (`SqDriftFormal.Hybrid.DriftSplit`) finite-N trajectory error
  bound and exact zero-leakage theorem, paired with a vectorized single-mask `chem` solver that
  eliminates `qdrift_krylov`'s particle-number leakage without postselection and achieves a `> 10×`
  error reduction on H₂O CAS(4,4) at matched stochastic sample count `L = 400`.
- **Cannot claim:** hardware or shot-noise execution (exact statevector simulation of the channel
  and walks); scalability of the `O(2^n)` classical statevector array representation or explicit
  multi-qubit circuit synthesis cost of arbitrary `m_X`-grouped block rotations (on hardware, `H_diag`
  costs `O(n²)` commuting `RZ`/`RZZ` phases per step while `4`-flip masks require fermionic Givens /
  block-rotation decomposition); any quantum advantage at `≤ 8` qubits.

## 3. Approach

1. **Bitflip-mask partition (`partition_drift_single_mask`).** Split `mh.qubit_hamiltonian` (real
   coefficients) by `(x_mask)`:
   - `x_mask == 0, z_mask == 0` → `identity_shift = c_I` (tracked only in `H`, dropped from unitary
     channel steps since global phase cancels in density matrices and shifts all states identically
     if tracked via `H_sparse` Rayleigh projection);
   - `x_mask == 0, z_mask != 0` → `diag_h0` (`H_0 = diag(diag_h0)`, exact commuting Z-layer);
   - `x_mask != 0` → `G_{m_X}|x⟩ = o_{m_X}(x)|x ⊕ m_X⟩` with real symmetric `o_{m_X}(x ⊕ m_X) =
     o_{m_X}(x)`, weight `h_g = max_x |o_{m_X}(x)|`, and normalized `o_g(x) = o_{m_X}(x) / h_g`
     (`‖H_g‖_op = 1`, exact action `(exp(−iθ H_g)ψ)_x = cos(θ o_g(x))ψ_x − i sin(θ o_g(x))ψ_{x⊕m_g}`).
2. **Walk & Rayleigh–Ritz (`drift_split_qdrift_krylov`).** Note that in real-time Krylov
   `⟨φ_j | H | φ_k⟩` depends on the relative phase `exp(−i c_I k Δt)` between different Krylov times
   `k` if `c_I ≠ 0`! Therefore each Krylov block of `L` steps of size `τ = Δt / L` applies the
   exact scalar phase `exp(−i c_I Δt)` alongside `L` Strang-framed steps
   `exp(−i(τ/2)H_0) exp(−i λ_rem τ H_{g_r}) exp(−i(τ/2)H_0)` (merging interior half-steps into
   `exp(−i τ H_0)`), averages `(H_sub, S_sub)` over `R` walks, and solves via `solve_generalized_eig`.
3. **Finite-N channel certificate (`drift_split_channel_metrics`).** Evaluates the exact averaged
   density `S_τ^N(|ψ₀⟩⟨ψ₀|)` against `E_{H, t}(|ψ₀⟩⟨ψ₀|)` and checks the two formalized bounds of
   `SqDriftFormal.Hybrid.DriftSplit`:
   - `driftSplit_trajectory_variance_bound`:
     `D ≤ (t³ / N²) strangCost(H_0, H_rem) + (τ² / 4) Σ_r ‖V_rem(σ_r)‖₁ + (τ³ / 12) Σ_r qdriftCubic_rem(σ_r)`
     where `strangCost(A, B) = ‖[A,[A,B]]‖_op / 24 + ‖[B,[B,A]]‖_op / 12` and
     `σ_r = E_{H_0, τ/2}(E_{H_0 + H_rem, rτ}(|ψ₀⟩⟨ψ₀|))`.
   - `driftSplit_asymmetric_cubic_bound`: replaces the cubic sum by `(2/3)(‖H_rem‖_op³ + λ_rem³) t³ / N²`.

**References:** exact `(N_α, N_β)`-sector FCI (`sector_ground_energy`), dense unitary propagation,
and Lean 4 theorems `SqDriftFormal.Hybrid.{driftSplit_trajectory_variance_bound,
driftSplit_asymmetric_cubic_bound, driftSplit_trace_leakage_eq_zero}`.

## 4. Public interface

Added to `qdrift_krylov.py`:

```python
@dataclass(frozen=True)
class DriftSplitPartition:
    identity_shift: float
    diag_h0: np.ndarray          # shape (2^n,), float
    masks: np.ndarray            # shape (G,), uint32 nonzero bitflip masks
    weights: np.ndarray          # shape (G,), float h_g > 0
    normed_offdiag: np.ndarray   # shape (G, 2^n), float in [-1, 1]
    lam_rem: float               # sum(weights)
    lam_full: float              # full Pauli 1-norm of mh.qubit_hamiltonian

qdrift_krylov.partition_drift_single_mask(mh) -> DriftSplitPartition
qdrift_krylov.drift_split_qdrift_krylov(
    mh, krylov_dim=6, samples_per_step=400, realizations=20, dt=None,
    threshold=1e-6, symmetric=True, postselect=False, seed=None, psi0=None,
) -> QDriftKrylovResult
qdrift_krylov.drift_split_channel_metrics(
    mh, t, steps, psi0=None, symmetric=True, h0_scale=1.0,
) -> dict
```

## 5. Acceptance criteria (validation gates)

Encoded in `tests/test_drift_split_qdrift_krylov_spec.py` (process-isolated via `make gates`).

- **G1 — Exact single-mask decomposition & `λ²` compression.** On H₂O/STO-3G CAS(2,2), H₂O/STO-3G
  CAS(4,4), and linear H₄/STO-3G (`R = 1.0 Å`, 8 qubits): matrix reconstruction error `< 1e-12 Ha`;
  every generator is Hermitian, satisfies the single-mask diagonal-square law `H_g² = diag(o_g²)` to
  `< 1e-12`, and has `‖H_g‖_op == 1` (`±1e-12`); H₂O CAS(2,2) generators are tripotent
  (`‖H_g³ − H_g‖_op < 1e-12`), whereas on H₂O CAS(4,4) and H₄ merging spectator-Z strings into the
  same `m_X` bucket produces multi-valued spectator-dependent amplitudes (`max ‖H_g³ − H_g‖_op > 0.1`,
  the algebraic signature of Brillouin spectator cancellation, while `SqDriftFormal.Hybrid.DriftSplit`
  requires only `‖H_g‖_op ≤ 1`); `(λ_full / λ_rem)² > 80` on H₂O CAS(4,4) and `> 10` on CAS(2,2) and
  H₄ chain.

> Revision note (v1 → v1.1, during G1 run): v1 asserted `H_g³ = H_g` on H₂O CAS(4,4). That holds for
> `(x_mask, z_out_mask)` grouping (24 tripotents), NOT for pure `x_mask` grouping (12 single-mask
> blocks): merging `h_{pq}(a_p†a_q + h.c.)` with spectator `g_{pqrr}(a_p† n_r a_q + h.c.)` makes the
> off-diagonal block amplitude `o_g(x)` depend on spectator occupation `n_r(x)` (`max ‖H_g³−H_g‖ =
> 0.384`), which is precisely how `x_mask` grouping restores Brillouin cancellation `o_g(HF) = F_{ai} = 0`
> and drops `L=50` error from `2.01 mHa` to `0.75 mHa`. `SqDriftFormal.Hybrid.DriftSplit` assumes only
> `IsSelfAdjoint (Hs j)` and `‖Hs j‖ ≤ 1`, so G1 now gates `H_g² = diag(o_g²)`, `‖H_g‖_op = 1`,
> CAS(2,2) tripotency, and CAS(4,4)/H₄ spectator-merged non-tripotency.
- **G2 — Exact zero particle-number leakage & unconditional N-electron floor.** Every `H_g` has zero
  cross-sector matrix elements (`< 1e-14`). Across all runs on H₂O CAS(4,4) and H₄ (`postselect=False`),
  `max_leakage < 1e-13`. On `H + μN̂` (`μ = −2.0 Ha`, Fock minimum `2.4 Ha` below sector FCI) at
  `L = 400`, un-postselected `drift_split_qdrift_krylov` obeys `E ≥ E_sector − 1e-9 Ha` on every
  seed and lands within `< 1.6 mHa` of `E_sector` (whereas un-postselected `qdrift_krylov` drops
  `> 5 mHa` below `E_sector`).
- **G3 — Matched-budget convergence & chemical accuracy at `L = 400` (DEFINITION OF DONE).** On H₂O
  CAS(4,4), `M = 6, R = 20`, seeds `{0, 1, 2}`: median error strictly decreases `L = 50 → 400`;
  `median_err(L=50) < 1.6 mHa`; `median_err(L=400) < 0.5 mHa` and `< 0.15 ×` plain `qdrift_krylov`
  at `L = 400`; on linear H₄ at `L = 400`, median error is `< 0.30 ×` plain `qdrift_krylov`.
- **G4 — Compliance with Lean-4 `SqDriftFormal.Hybrid.DriftSplit` bounds.** On H₂O CAS(2,2) and
  CAS(4,4) at `t = π / spectral_width`, `N ∈ {16, 64}` from an in-sector non-stationary superposition:
  `distance ≤ trajectory_variance_bound + 1e-9`,
  `trajectory_variance_bound ≤ asymmetric_cubic_bound + 1e-9`, `trace_leakage < 1e-13`, and at
  `N = 64` on CAS(4,4) `trajectory_variance_bound < 0.05` and `< 0.05 × campbell_full_bound`.
- **G5 — Symmetric Strang vs. one-sided Lie drift split.** With `h0_scale = 8.0` on H₂O CAS(2,2) at
  `t = 0.3, steps = 32`, symmetric `S_τ` achieves `< 0.2 ×` the half-trace channel error of
  one-sided `E_{H_0, τ} ∘ Q_{rem, τ}`, confirming second-order `{L_{H_0}, L_{H_rem}}` cancellation.

## 6. Implementation plan (test-first)

1. Write `tests/test_drift_split_qdrift_krylov_spec.py` encoding G1–G5 (confirm RED).
2. Add `DriftSplitPartition`, `partition_drift_single_mask`, `drift_split_qdrift_krylov`, and
   `drift_split_channel_metrics` to `qdrift_krylov.py`.
3. Run `uv run pytest tests/test_drift_split_qdrift_krylov_spec.py tests/test_qdrift_krylov_spec.py -v`,
   `make gates`, and `make lint`.

## 7. Out of scope

- Multi-qubit gate synthesis and CNOT costing of 4-flip mask rotations on hardware.
- Hadamard-test shot noise and device noise models on `(H_sub, S_sub)`.
- Systems larger than dense/vectorized statevector tractability (`> 14` qubits).

## 8. Caveats and risks

- **R1 — Scalar identity phase across Krylov steps:** dropping `c_I I` without applying
  `exp(−i c_I Δt)` per Krylov step shifts `H` relative to the time generator by `−c_I`, scrambling
  cross-time overlaps `⟨φ_j | φ_k⟩`! Applying `exp(−i c_I Δt)` once per Krylov step preserves exact
  consistency with `mh.qubit_hamiltonian` while keeping `c_I` completely out of `λ_rem`.
- **R2 — Deterministic `H_diag` circuit cost:** removing `H_diag` from the stochastic lottery trades
  `O(λ_diag² t² / ε)` random single-Pauli rotations for `N + 1` deterministic diagonal layers (each
  having `O(n²)` commuting `Z`/`ZZ` rotations in chemistry). This reduces stochastic sample steps,
  not deterministic two-qubit `ZZ` phase layers per step.

## 9. Deliverables

- `specs/SPEC_drift_split_qdrift_krylov.md` and `specs/BACKLOG.md` entry.
- `qdrift_krylov.py` extensions (`DriftSplitPartition`, `partition_drift_single_mask`,
  `drift_split_qdrift_krylov`, `drift_split_channel_metrics`).
- `tests/test_drift_split_qdrift_krylov_spec.py` (gates G1–G5).
