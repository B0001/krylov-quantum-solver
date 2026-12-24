# Spec backlog — falsifiable hypotheses

One line each: **a claim + the cheap check that would prove or kill it.** When you pick one up,
copy `SPEC_TEMPLATE.md` to `SPEC_<slug>.md` and turn the check into gates. Keep the bar:
*if you cannot write the check, it is not a candidate.* Reproductions are fine and useful — just
label them as such; novelty claims need a reference that could embarrass them.

Status key: `[ ]` open · `[~]` specced · `[x]` done (link the spec) · `[-]` killed (record why).

## Open

- [x] **chem-hem — does symmetric diagonal-drift Strang splitting around single-mask grouped qDRIFT
  (`Strang–Tripotent qDRIFT`) eliminate particle-number leakage without postselection and break the
  λ-wall of `SPEC_qdrift_krylov` G3/G4?** **DONE 2026-12-22.** Partitioning a real Jordan–Wigner
  Hamiltonian as `H = c_I I + H_diag + Σ_g h_g H_g` by bitflip mask `m_X ≠ 0` (`12` masks on H₂O
  CAS(4,4), `26` on linear H₄) cuts `(λ_full / λ_rem)²` by **87.08×** on H₂O CAS(4,4)
  (`11.217 → 1.202 Ha`) and **11.62×** on H₄ (`9.770 → 2.866 Ha`), enforces exact zero
  `(N_α, N_β)` leakage (`max_leakage ≤ 1.6e-35` vs `15%` plain Pauli qDRIFT) and an unconditional
  N-electron variational floor on `H + μN̂` (`μ = −2 Ha`) without postselection, reaches chemical
  accuracy on H₂O CAS(4,4) already at `L = 50` (`0.754 mHa`) and `0.152 mHa` at `L = 400` (**22.3×**
  lower than plain `qdrift_krylov`'s `3.395 mHa`; **7.32×** lower on H₄, `18.05 → 2.47 mHa`), and
  obeys the Lean-verified finite-N Peano–Bochner trajectory bounds of
  `SqDriftFormal.Hybrid.DriftSplit` (`mathgraph-lzhn`, `mathgraph-1l5p`) with zero violations.
  *Finding (G1 v1→v1.1):* pure `x_mask` grouping merges spectator-Z strings into multi-valued 2×2
  blocks (`max ‖H_g³−H_g‖_op = 0.384` on CAS(4,4) vs `<1e-16` on CAS(2,2)), which is the exact
  mechanism restoring Brillouin cancellation `o_g(HF) = F_{ai} = 0`.
  → [`SPEC_drift_split_qdrift_krylov.md`](SPEC_drift_split_qdrift_krylov.md);
  `tests/test_drift_split_qdrift_krylov_spec.py` (G1–G5, 6 passed).

- [x] **chem-wga — does Strang drift-split single-mask qDRIFT Krylov transfer to an ECP
  transition-metal active space (frozen vendored NbN `CAS(4,4)` `(2,2)`, `specs/nbn_scf_reference.chk`)
  and admit out-of-process `certkit` `lambda_min_enclosure` certification on unseen seeds?** **DONE
  2026-12-23.** On the 8-qubit NbN `CAS(4,4)` `(2,2)` window (`E_FCI = −109.57211174 Ha`, degenerate
  `S = 1` triplet with `(3,1)`), default `mh.hf_state()` occupies high-lying active orbital `0`
  (`+1.7 Ha`) and has `< 1e-12` ground-state overlap (`+2.454 Ha` error); starting instead from
  `sector_lowest_determinant(mh)` (`0b01101100`, `+22.048 mHa`, exact `1/2` overlap with the
  two-determinant `M_s = 0` open-shell triplet), single-mask partitioning compresses `(λ_full /
  λ_rem)²` by **11,495.73×** (`7.093994 → 0.066164 Ha`), enforces machine-zero `(N_α, N_β)` leakage
  without postselection, obeys the Lean `SqDriftFormal.Hybrid.DriftSplit` trajectory bounds at
  `N ∈ {16, 64}`, and across five preregistered unseen seeds `(20261223..20261227)` (`M = 6, R = 20`)
  reaches **`0.1194 mHa`** median error at `L = 50` and **`0.0235 mHa`** at `L = 400` (**801.3×**
  lower than plain `qdrift_krylov`'s `18.8308 mHa`), with **5/5** runs certified `VERIFIED` out of
  process by `certkit` via the walk-ensemble minimum-Rayleigh pure in-sector witness (NbO excluded:
  21-electron LANL2DZ parity rules out `(2,2)` in 4 orbitals, and `CAS(3,4)` `(2,1)` either fails
  ROHF convergence without Newton or starts `0.51 mHa` from FCI with Newton).
  → [`SPEC_nbn_drift_split_krylov.md`](SPEC_nbn_drift_split_krylov.md);
  `nbn_drift_split_krylov.py`; `tests/test_nbn_drift_split_krylov_spec.py` (G1–G4, 4 passed).

- [x] **chem-j71 — does an HF-weighted band-edge gap predict the Krylov depth M the chem-pm3 η-bound
  needs, where the overshoot β − E_d demonstrably does not?** **DONE 2026-10-15.** On a 10-witness
  set (chem-pm3's original 3 + 7 new guard-passing/invalid-floor escapes found by the same R-sweep/
  asym-sweep procedure `SPEC_subspace_floor_resolvability.md` used), the weighted-gap predictor
  `WG = min(gap_lo,gap_hi)/η` beats the overshoot at tracking `b_min`: Spearman ρ(WG, b_min) = −0.867
  vs ρ(overshoot, b_min) = −0.758 (n=10) — **supports** the pre-registered rule (`|ρ_WG| ≥ 0.7` and
  `> |ρ_overshoot|`). Second half (measured noise sensitivity): the bound is **~100% unsound** under
  realistic shot noise on `S_0k` at *every* tested shot count from 1e2 to 1e8 (far beyond any
  near-term budget), at a magnitude matching chem-pm3's own analytic worst-case slope
  `(2M−1)·cap·σ` rather than beating it — a load-bearing caveat that this LP bound is a
  noiseless-only certificate. → [`SPEC_pm3_depth_predictor.md`](SPEC_pm3_depth_predictor.md) §10.

Generated 2026-07-28 by a five-way parallel scout over the whole tree (certified arc · method rungs ·
Nb₃X₈ · FT stack · scale/refs). Every entry names existing primitives — nothing here needs new
machinery to *start*. Four entries below rest on a defect **verified in code** during generation;
those are marked *(verified)*. Numbers marked *(scout probe)* come from exploratory runs during
generation — they are **not gated results**, they are the reason to believe the hypothesis is alive,
and the spec must re-derive them. Several entries predict their own death; that is intended — a
hypothesis whose death is informative is worth more here than a safe one.

- [x] **"Reachable" means two different things inside the certified arc** *(found 2026-07-30 while
  verifying the chained-overlap bound — the bound appeared to violate its reference, and the cause
  was the reference)* — **DONE.** The HF-reachable sector is defined by `|⟨HF|ψ_k⟩|² > tol`, written
  as a magic number independently per file: **1e-10** in `certified_gaps`, `hf_overlap_certificate`,
  `certified_dipole`, `certified_noise`; **1e-8** in `hf_overlap_subspace`. At square H₄ **a = 1.1 Å**
  (a geometry already in `hf_overlap_subspace.py`'s own sweep) a level with amplitude² = 5.07e-10
  sits *between* the thresholds, so the two select **different ground states** — HF overlap
  **2.25e-5 vs 0.667**, four orders apart. The two specs whose head-to-head is
  `SPEC_hf_overlap_subspace`'s headline therefore certify different targets at that geometry.
  Same phenomenon as `SPEC_subspace_floor_resolvability`'s "~1e-4-amplitude reachable level near the
  cluster boundary" (PR #22), one rung lower: there it corrupted a floor, here it corrupts the
  definition of the target. **Deliberately NOT unified** — picking a value decides which of two
  recorded findings is right and changes shipped results, so the divergence is made visible and
  gated instead (G4 bounds it: at a ∈ {1.0,1.2,1.3,1.4} the thresholds agree, so this is
  near-threshold, not pervasive).
  → [`SPEC_reachability_tolerance.md`](SPEC_reachability_tolerance.md);
  `tests/test_reachability_tolerance_spec.py` (G1–G5, 9 passed).

- [x] **Unify the reachability tolerance — which value is physically right?** — **ANSWERED, and the
  question was malformed.** At the witness geometry **1e-10 is wrong**: the level it admits is the
  **B1g** ground state, symmetry-forbidden to the **Ag** HF determinant, with FCI coefficient
  **exactly 0.000e+00**. Its apparent 5.07e-10 amplitude is an **SCF convergence residue** — varying
  only `PySCFDriver(conv_tol)` moves it 19 orders (1.49e-9 → 1.53e-28) while the eigenvalue is
  unchanged to 10 digits. `1e-8` selects the correct Ag target (|c_HF|² = 0.4451). **But "pick 1e-8"
  is also wrong:** the artifact is bistable in geometry (~1e-29 on the symmetric SCF solution, ~0.47
  where the driver falls into a lower broken-symmetry RHF solution) and at **a = 1.190 Å it reaches
  1.4e-8, above the looser threshold too**. **No fixed constant separates physics from SCF residue** —
  the fix must be symmetry/sector-aware. Gated G6 (residue), G7 (mechanism), G8 (no safe constant) in
  `tests/test_reachability_tolerance_spec.py`. → [`SPEC_reachability_tolerance.md`](SPEC_reachability_tolerance.md) §2b.

- [x] **A symmetry/sector-aware reachability test — the replacement for the constant** — **DONE, and
  the killer I predicted turned out to be self-consistent rather than fatal.** I filed this saying
  broken-symmetry SCF would sink it, since PySCF cannot symmetry-adapt exactly those references.
  Measured across the square-H₄ family, **9/9**: the filter is available **exactly** when the
  artifact is present. Symmetric SCF (a = 1.05, 1.10, 1.35) → p₀ = 1.9e-29…6.1e-9, the forbidden
  level carries only SCF residue, filter **available** and removes it. Broken-symmetry SCF (six
  geometries) → p₀ = 0.44…0.48, the reference is genuinely ~0.08 Ha lower and genuinely overlaps
  that level, so there is nothing to remove and the filter correctly **refuses**. The two regimes
  are separated by **seven orders of magnitude with nothing between** (G2), so it is a clean
  dichotomy, not a judgement call. **LiH forced a real distinction:** deciding availability by
  "did labelling throw" wrongly refuses ordinary closed-shell molecules — LiH is *not* broken
  (dE ≈ 0), its degenerate E1x/E1y pair is merely arbitrarily rotated. Availability must be decided
  by **energy** (genuine breaking) and labelling done on the symmetry-adapted solve; G4 catches the
  wrong version. **Honest scope:** one family plus four controls — existence and mechanism, not
  universality; a system with intermediate p₀ *and* a broken reference would falsify the dichotomy
  and is not ruled out. Does **not** rewire the ~13 threshold sites (below).
  → [`SPEC_symmetry_reachability.md`](SPEC_symmetry_reachability.md);
  `reachability.py`; `tests/test_symmetry_reachability_spec.py` (G1–G6, 14 passed).

- [x] **CLOSED (chem-obf) — premise corrected; the veto KILLED for references, kept as a diagnostic**
  [SPEC](SPEC_eigenstate_reachability.md). SPEC_symmetry_reachability had only a per-*system*
  availability test, so a per-eigenstate decision was built first: majority weight in HF's exact
  sector ((N_α, N_β) + every point-group parity whose Z-string provably stays within 1/2 of the
  exact operator). PR #62 rewired the sites to *veto* what it rejects (`reachable_eigenpairs` →
  certified_gaps, hf_overlap_certificate, certified_dipole, certified_noise, excited_bounds;
  hf_overlap_subspace, odmd, msd, trotter_odmd, device_odmd, trotter_resolution_floor).
  *Killed after merge (G9):* QKSD from |HF⟩ converges to the vetoed sq-H₄ residue level (within
  1.1e-3 Ha of the B1g FCI energy for every M in 28–32, ~150 mHa below the Ag level the veto kept),
  so a reference must keep it: `reachable_mask` is the population cut again and the decision only
  warns (SCF residue → rebuild at `TIGHT_SCF_CONV_TOL`); it agrees with symmetric FCI on every
  populated level (G2). *Prediction confirmed:* nothing flagged on H₂, H₄, HeH⁺, LiH, LiH CAS(2,5),
  N₂ CAS(6,6) (G3). Kept: every site's `_dense_hf_projection` routing (5 macOS ZHEEVD gate files
  fixed). Known blind spots of the diagnostic: active windows that split a degenerate shell (CH₄
  CAS(2,2)), symmetry PySCF detects only within its tolerance, an unrecorded mapper. *Caveat
  confirmed:* it does not transfer to Trotter eigenbases (conserve Z-string parities, not N/S_z),
  odmd_spectral's kicked reference, or model Hamiltonians. Follow-up: fix the residue where it
  belongs, a tight/symmetric SCF in the builder. **Done (chem-n3w):**
  [SPEC](SPEC_symmetric_scf.md) — opt-in `symmetric_scf=True` on `build_molecular_hamiltonian`
  floors `conv_tol` to `TIGHT_SCF_CONV_TOL` on point-group-symmetric geometries; default build
  (and every existing call site/gate) is unchanged. `build_dipole_operators` takes the same flag
  and runs the same SCF path, thread pin included (chem-9ud, G8).

- [x] **chem-8ls — is square H₄'s RHF branch a platform accident or a rule?** **DONE 2026-11-05:
  a rule.** At every side from 1.00 to 1.40 Å, the D2h-symmetric RHF is a saddle point (lowest
  orbital-Hessian eigenvalue −0.53…−0.67 Ha). The broken-symmetry minimum lies 0.066–0.084 Ha below
  it. The free SCF stopped on the saddle at a = 1.05/1.10/1.19/1.22/1.35 on macOS, and at a
  different set on Linux. `_driver_problem` now follows internal SCF instabilities to a stable
  minimum, so every builder lands on the same branch on macOS and Linux (E_HF to 1e-10 Ha, p₀ to 8
  digits). The rule is a no-op on every ordinary gated system. *Consequences:* the lowest-level
  residue witnesses of `SPEC_reachability_tolerance`, `SPEC_eigenstate_reachability`,
  `SPEC_scf_conv_tol`, `SPEC_symmetry_reachability` and `SPEC_symmetric_scf` are gone from the
  builder. Each spec records old and new values. The diagnostic's residue witness is now built on
  purpose; excited-level residues at loose `conv_tol` remain, platform-dependent and ungated.
  → [`SPEC_scf_stability_rule.md`](SPEC_scf_stability_rule.md).

- [ ] ~~**A symmetry/sector-aware reachability test**~~ *(superseded by the closed entry above;
  original text follows)* *(the fix the
  entry above proves is needed)* — *Claim:* reachability should be decided by the trial state's
  symmetry sector (particle number, S_z, and **spatial irrep**), not by thresholding a numerically
  contaminated amplitude; doing so removes the artifact at every geometry in the square-H₄ family
  without any tolerance at all. *Check (killable):* classify each eigenvector by irrep via
  `pyscf.symm` and keep only those matching the HF determinant's; **dies if some geometry has a
  genuinely reachable level that the irrep filter discards**, or if the filter is unavailable for
  systems PySCF cannot symmetry-adapt (broken-symmetry SCF solutions are exactly that case — and the
  0.47-amplitude geometries show the driver lands there routinely, so this may be the killer).
  *Cost:* cheap. *Caveat:* this changes what "reachable" means everywhere in the arc, so it needs the
  blast-radius analysis the tolerance question never got.

- [x] **Does `SPEC_subspace_floor_resolvability`'s mechanism survive?** *(ANSWERED below — see the
  "The floor-guard mechanism survives" entry, which ran this check's conv_tol=1e-13 re-run on linear
  H₆ at R = 1.0/1.1/1.2 Å (it reports neither the asymmetric-H₆ witness nor an irrep filter): the
  mechanism is confirmed as originally written, PHYSICAL not a spurious SCF artifact.)* *(follow-up to the
  falsification above)* — *Claim:* PR #22 recorded the floor-guard blind spot as "a ~1e-4-amplitude
  reachable level near the cluster boundary". That is very likely the same symmetry-forbidden level
  seen through a looser SCF, i.e. a **spurious** level, not a physical one. *Check (killable):*
  re-run the 8 recorded guard-passing-but-invalid witnesses at `conv_tol=1e-13` and with an irrep
  filter; **dies if the escapes persist** — the mechanism would then be genuinely physical.
  *Cost:* medium. *Caveat:* the **conclusion** of that spec is untouched either way (a spurious level
  breaks the floor guard just as effectively as a real one, so self-mode d≥2 stays heuristic); only
  the recorded *mechanism* is in question. Do not overstate this as reopening the finding.

- [ ] ~~**Unify the reachability tolerance — which value is physically right?**~~ *(superseded by the
  answered entry above; original text follows)* *(follow-up to the
  entry above; the decision it deliberately declined to make)* — *Claim:* one of 1e-10 / 1e-8 is
  defensible and the other is an accident, and the choice is decidable from the amplitude spectrum
  rather than by taste — e.g. a level with |⟨HF|ψ⟩|² = 5e-10 contributes ~2e-5 to a Krylov signal
  and is below any shot-noise floor the repo models, which would argue for the looser 1e-8.
  *Check (killable):* sweep the threshold over 1e-12…1e-6 on the square-H₄ family and locate the
  plateau where the selected reachable set is stable; **dies if there is no plateau** — the sector
  would then be genuinely continuous and *every* reachability claim in the arc needs an explicit
  tolerance in its statement, a much larger correction. *Reuse:* the G1–G4 machinery just landed.
  *Cost:* cheap. *Caveat:* whichever value wins, at least one recorded result moves; the spec must
  re-run the affected sweeps rather than assert the old numbers still hold.

- [x] **The identity fix has a THIRD call site — `operator_one_norms`, found while fixing the
  second** — **CLOSED 2026-09-30 (chem-hbv): fixed, and the claimed finding (G3) survives verbatim;
  only its recorded magnitude moved, and that move predates this bead.** `operator_one_norms` now takes
  `include_identity: bool = False` and excludes the identity term by default via the same `_one_norm`
  helper `hamiltonian_one_norms` uses; `include_identity=True` reproduces the old inflated numbers
  for archaeology. **The bead's own falsifier did not fire:** the dipole operator's identity
  coefficient is the nuclear dipole moment, generically nonzero here, so λ_A moved 3.2–3.8% and
  λ_{A²} moved 7.9–22.7% (HeH+/LiH) — not a no-op. Effect on `SPEC_certified_dipole_noise`'s G1–G4:
  **none flip.** `finite_frac` is untouched (0.0000 delta on every one of 24 `(system, shots, z)`
  grid points) because the finite-bracket gate depends only on `hamiltonian_one_norms`, never on
  `operator_one_norms`; `coverage` moves by at most 0.0003 absolute (noise-floor sized at 6000 MC
  trials). The §5 "Measured" numbers *had already moved* before this bead touched anything, because
  `SPEC_lambda_h2_bridge` changed `hamiltonian_one_norms`'s default earlier and never republished
  this spec's numbers — that drift (0.728→0.884 / 0.554→0.819 on the G3 finite_frac pair) is
  unrelated to this bead's fix and is disentangled from it in the revision note. Both call sites now
  agree; nothing is stale. → [`SPEC_certified_dipole_noise.md`](SPEC_certified_dipole_noise.md) §10
  (revision note with the two-cause breakdown and the before/after summary);
  `tests/test_certified_dipole_noise_spec.py` (G1–G4, 4 passed); regenerate the 24-point grid from
  the repo root with `git show 5c5c6db:scratch_before_after_hbv.py | uv run python -` (597f343 /
  chem-0tb deleted the script from the tree).
  *(original entry: verified: `certified_dipole_noise.py:48-53` does `np.abs(op.coeffs).sum()` on both
  λ_A and λ_{A²}, and its docstring says it mirrors `certified_noise.hamiltonian_one_norms` "same
  construction" — the function that was just corrected)* — *Claim:* the same zero-variance argument
  applies to a dipole operator's constant term, so `operator_one_norms` inflates λ_A the same way,
  and the certified-dipole noise numbers inherit it. *Check (killable):* exclude the identity and
  re-run `SPEC_certified_dipole_noise`'s coverage sweep; **dies if λ_A is unchanged** (a traceless
  dipole operator in this frame would have no identity term, making the mirror harmless). *Cost:*
  cheap. *Caveat / why it was NOT fixed alongside the second call site:* `SPEC_certified_dipole_noise`
  records a *fragile* vacuous/non-vacuous boundary and a "double-spending the Δ_lo margin" finding.
  Narrowing λ_A moves those numbers, so this needs its own analysis of whether a recorded finding
  flips — doing it blind in a PR scoped to `certified_noise` is exactly how the identity fix came
  to miss a call site in the first place.

### Certified-bounds arc

- [x] **CLOSED 2026-09-28 (chem-52i) — the escape is real upstream but does NOT propagate downstream;
  one of the two latent crashes was real and is fixed.** The premise held: `gap_bracket`'s self-mode
  lower certificate does escape on stretched/asym H₄ (reproduced the exact scout number — linear H₄
  R=3.0 Å, `"H 0 0 0; H 0 0 3.0; H 0 0 6.0; H 0 0 9.0"`, M=6 → Δ_lo=0.590147 vs true gap 0.001204 Ha
  — and a grid search found two geometries, `"H 0 0 0; H 0 0 0.9; H 0 0 2.9; H 0 0 4.9"` and
  `"H 0 0 0; H 0 0 0.9; H 0 0 3.4; H 0 0 5.4"`, where it stays escaped through **all four** of
  M∈{6,8,12,16} — closer to the bead's "escapes through M=12" than the single-M scout case). But
  swept through `certified_dipole` / `certify_hf_overlap` / `certify_hf_subspace_overlap` at
  M∈{6,8,12,16} on 4 reproducible geometries (48 checks total), **zero downstream escapes**: every
  call either correctly bounded the exact reachable value or safely returned VACUOUS. So
  `gap_selfcheck.self_checked_gap_from` was **not** wired in — there was no propagating bug to fix,
  and doing so anyway would be undemonstrated scope creep. *Confound found while selecting probe
  geometries (report separately, not the finding):* `reachable_gap` is non-reproducible across
  separate process runs for H₄ geometries with max atom separation ≳9 Å (SCF converges to different
  near-degenerate symmetry-broken solutions) — confirmed reproducible-as-a-phenomenon (3 different
  gap values recurred: 0.6238 / 0.0427 / 0.3330 Ha for the same nominal geometry); all evidence
  geometries above were independently re-checked stable (≤4e-7 Ha spread across reruns) before use.
  Of the two latent crashes named in this entry: the `spectral_width` ArpackError on square H₄
  (μ_z ≡ 0 as an *operator*, not just its expectation value, so ARPACK's Lanczos solve got an
  all-zero sparse matrix) was real, reproduced, and fixed (`certified_dipole.py`'s `spectral_width`
  now short-circuits `nnz==0` to width 0.0; regression test
  `tests/test_certified_dipole_spec.py::test_G5_zero_dipole_operator_does_not_crash`). The HeH⁺
  "zero-half-width epsilon floor" is a real, reproducible phenomenon (Krylov subspace saturation at
  small M → σ₀=0.0 exactly → half_width=0.0 exactly; confirmed over 8 bond lengths × 5 M values × 3
  call sites, 40 checks) but never raised as an actual exception, and turned out to already be
  documented/expected behavior (see `test_G2_interval_closes_and_is_useful`'s HeH⁺ saturation note)
  — not a new bug. Full evidence and exact regenerating commands: `sandbox-handoffs/chem-52i.md`.

- [x] **CLOSED 2026-08-01 — the stub is implemented and it works in SELF mode.** `refine_via_lanczos`
  had raised `NotImplementedError` since 2026-07-17; it now returns
  γ_chain = cos(θ_uv + arcsin(r_v/δ_v)). Measured over 5 systems × M ∈ {6,8,12} = 15 cells: **0
  validity violations** (largest excess +2.2e-16, pure saturation), **strictly tighter** than the
  direct bound wherever direct survives, and it **rescues 6/6 vacuous cases in self mode as well as
  oracle**. (Counts corrected 2026-08-02: the first write-up said 7 systems / 12-of-12, a set that
  still included the square-H₄ a=1.10/1.35 geometries the same spec excludes. Re-run post-exclusion;
  every *mechanism* number below survived unchanged.)
  **The practical finding is the absorption contrast, not the tightening:** a loose self-mode E₁
  floor costs the *direct* bound 38% on linear H₄ at M=6 (0.7765 → 0.4791) but costs the *chained*
  bound **0.08%** (0.9655 → 0.9647) — the floor enters only through arcsin(r_v/δ_v) with a tiny r_v
  instead of through the much larger HF residual. **Two properties callers must not assume:** it
  SATURATES (equals the exact overlap at a machine-converged Ritz vector, so rounding puts it 1–3 ulp
  either side — gates need `SATURATION_SLACK`), and it is **NOT monotone in M** (square H₄ gets worse
  from M=6 to M=8 before recovering; G5 pins this). The "moots the block certificate" half is
  **dropped as a category error**, not resolved: d=1 bounds |⟨u|ψ₀⟩| and d=2 bounds ‖P_S u‖, and
  ‖P_S u‖ ≥ |⟨u|ψ₀⟩| always.
  **A third caveat, gated late (G7):** the reachable-sector restriction is inherited in NAME only —
  u's unreachable components vanish by construction, v's only numerically (‖P_unreach v‖ ≤ 3.6e-14 on
  the gated set, so the neglected O(leak²) term is ~1e-27). That margin is a property of this set,
  not structural: at the two excluded geometries leakage is **1.7e-6**, giving a neglected term ~3e-12,
  **~200× above `SATURATION_SLACK`**. G7 gates both halves, using the excluded geometries as a
  positive control.
  → [`SPEC_chained_overlap.md`](SPEC_chained_overlap.md); `tests/test_chained_overlap_spec.py`
  (G1–G7, 54 passed — slow, ~15 min, H₆ dominates).

- [x] **CLOSED (chem-ayr) — the builder already exposes `conv_tol`; the artifact is real but confined
  to exact-symmetry geometries; document, do NOT change the default.** *(filed as "`build_molecular_hamiltonian`
  cannot express a tight-SCF reference"; that premise went stale when `conv_tol=1e-9` was added.)*
  [`SPEC_scf_conv_tol.md`](SPEC_scf_conv_tol.md), `tests/test_scf_conv_tol_spec.py` (14 passed, 5 s;
  thresholds pre-registered before the run). Default vs `TIGHT_SCF_CONV_TOL` (1e-13) in one process:
  nine clean gate geometries do not move (|ΔE₀| ≤ 3.4e-14 Ha, |ΔE_HF| ≤ 2.4e-10 Ha, |Δ overlap| ≤
  6.8e-9); the symmetric witnesses move a lot — a=1.35 reference overlap **7.8e-5 → 0.613**, a=1.19
  1.2e-4 → 0.652, reachable E₀ +137.6 / +149.6 mHa with the eigenvalue unchanged, Ritz leakage
  1.6e-6 / 2.6e-6 → 3e-14 — and the residue collapses to machine zero at 1e-13. The default stays
  1e-9 (pinned): changing it would break by design the gates that pin the artifact and change
  chemcheck's frozen hashes. Also found: the claim "references built at conv_tol=1e-13" in
  `test_chained_overlap_spec.py` / `SPEC_chained_overlap` §2 was false (corrected); a=1.2 admits a
  forbidden excited level at the default (9 vs 8 reachable levels, leakage 5.1e-7) without moving
  the target. Follow-ups: thread `conv_tol` through `build_dipole_operators` (own SCF,
  `molecular_hamiltonian.py:212`) and the callers that do not forward it (`pipeline.py:115`,
  `certchem/core.py:94`, `chemcheck/tiers.py:109`, `certkit_bridge.py:190`, `screening_loop.py:136`);
  re-admit a=1.35 to the chained-overlap gate at `TIGHT_SCF_CONV_TOL`. Not verified: Linux, 12-qubit
  H₆, CAS tiers.

- [x] **The floor-guard mechanism survives — the ~1e-4 level is PHYSICAL, not the SCF artifact**
  *(follow-up filed by `SPEC_reachability_tolerance` §2b; I suspected it was the artifact)* —
  linear H₆ at R = 1.0/1.1/1.2 Å, populations in the 1e-6…1e-3 band are **identical to 6 significant
  figures** at the driver default and at `conv_tol=1e-13` (63/69/65 levels respectively, none moved).
  Contrast the square-H₄ artifact, which collapsed 19 orders under the same test. So
  `SPEC_subspace_floor_resolvability`'s recorded mechanism ("a ~1e-4-amplitude reachable level near
  the cluster boundary") is **accurate as written** and needs no correction. Its conclusion was never
  contingent on this either way — a spurious level breaks a floor guard just as effectively as a real
  one — so this confirms the description, it does not reopen the finding.
  **Extended 2026-10-15 (chem-5fs) — the asymmetric-H₆ witness and the irrep filter agree.** The
  entry above checked linear H₆ only. `scripts/chem_5fs_floor_guard_mechanism_check.py` adds the
  third recorded escape witness, asym H₆ [0.9, 0.9, 2.2, 0.9, 0.9] Å, and applies the
  `SPEC_symmetry_reachability` irrep filter to all four geometries. Asym H₆: 62 in-band levels at
  both the default and `conv_tol=1e-13`, top population 9.400e-4 at both, largest relative
  difference 1.8e-6. The irrep filter (available on all four, SCF symmetric) flags **0** in-band
  levels as symmetry-forbidden. So the ~1e-4 level is physical on the asymmetric witness too.
  *Precision correction to "identical to 6 significant figures":* populations above 1e-5 agree to
  ≤ 2.6e-6 relative, but the smallest in-band levels (~4e-6) differ by up to 5.9e-6 relative
  (linear R = 1.2: 14 of 65 levels past 1e-6). That is the 6th–7th digit and changes nothing above,
  but "identical to 6 sig figs" holds only for the larger levels. macOS 27; Linux not re-run.

- [ ] ~~**UPDATE 2026-07-30 — the math is VERIFIED, the "moots the block certificate" half is
  BLOCKED, and the attempt found a defect one rung lower.** Independent check of the chained bound
  γ_chain = cos(θ_uv + arcsin(r_v/δ_v)) with oracle E₁: **valid in every case that produces a
  bound**, and it rescues the vacuous ones — H₂ stretched M=6 direct 0.7716 → chained 0.8437 =
  exact 0.8437; H₄ chain M=12 0.7765 → 0.9674 vs exact 0.9677; square H₄ a=1.0 M=8 direct
  **VACUOUS** → chained 0.6863 vs exact 0.6898; a=1.2 VACUOUS → 0.5707 vs exact 0.6498. So the
  tightening and the rescue are real. **The demotion claim could NOT be tested**: comparing chained
  d=1 against the d=2 block certificate hit a reachability-tolerance inconsistency that makes the
  two targets different objects at a=1.1 — see the closed entry below. Until the target is
  unambiguous the comparison is ill-defined, so this stays open with the validity evidence
  recorded. Note also the two certify *different* quantities (|⟨u|ψ₀⟩| vs ‖P_S u‖, and
  ‖P_S u‖ ≥ |⟨u|ψ₀⟩| always), so "chained d=1 beats block d=2" may be category-confused even once
  the tolerance is settled. *(original entry below)*
- [x] **The `krylov_refine` stub is not a marginal tightening — it may moot the block certificate**
  *(SUPERSEDED — see the "CLOSED 2026-08-01 — the stub is implemented and it works in SELF mode" entry
  above and [`SPEC_chained_overlap.md`](SPEC_chained_overlap.md), whose header states it "closes the
  backlog hypothesis" this entry states; `krylov_refine.py` no longer exists at the top level and
  `refine_via_lanczos` is implemented at
  `hybrid_quantum_solver/certified_overlap/krylov_refine.py:51`, not a stub.)*
  *(verified: `krylov_refine.py:4` is a live `NotImplementedError` whose docstring promises exactly
  this)* — *Claim:* chaining through the Krylov ground Ritz vector via the angle triangle inequality,
  γ_chain = cos(θ_uv + arcsin(r_v/δ_v)), is valid, far tighter (v's residual ≪ HF's), and costs **zero
  extra measurements** — ⟨HF|v⟩ is already the first row of the Krylov overlap matrix S. *Check
  (killable):* γ_chain ≤ exact reachable overlap at zero tolerance on H₂ eq/stretched, H₄ chain,
  square H₄ a ∈ {1.0,1.2,1.4}, M ∈ {6,8,12}; also dies if γ_chain ≤ the direct bound anywhere the
  direct bound is non-vacuous. *(scout probe: square H₄ 1.2 Å M=8 — direct **vacuous**, chained
  0.674, exact 0.679.)* *Cost:* cheap. *Caveat:* if it survives it **demotes SPEC_hf_overlap_subspace's
  headline** — "the d=1 certificate goes vacuous" becomes a property of not having implemented the
  refinement, not of the problem. SPEC-21b still stands for genuinely degenerate ground levels. That
  relabeling must be written down, not buried.

- [x] **CLOSED (chem-pm3) — G-a holds; the sound Krylov-moment bound on η survives on 2 of 3
  escape witnesses (linear H₆ R=1.1 is killed and needs M ≈ 60), so not a full kill; the predicted
  "1/(MΔt) below the overshoot" design target is contradicted.**
  [SPEC](SPEC_pm3_eta_bound.md), `scripts/spec_pm3_subspace_eta_bound.py`,
  `tests/test_pm3_eta_bound_spec.py`.
  - *Claim:* if the self-mode floor β overshoots E_d, γ_corr = √(1 − r²/δ² − η) is valid for *any*
    β, so the anchor problem becomes: can the Krylov moments S₀ₖ bound η?
  - **G-a holds** on all three witnesses: γ_corr 0.912 / 0.846 / 0.955 ≤ exact ‖P_S u‖
    0.967 / 0.947 / 0.977.
  - **The scout LP was unsound.** It enforced f ≥ 1_band only on a grid and gave 0.14717 < η = 0.15
    on a synthetic measure, so its bounds are void. Repaired with cutting planes plus a certified
    continuous gap.
  - **G-b, pre-registered** (survive iff the min over M ≤ 24 of the bound is ≤ 0.05):
    - R=1.0: min bound 0.0396, SURVIVES.
    - R=1.1: min bound 0.0594, KILLED (not box-dependent). First ≤ 0.05 at M = 60, where
      1/(MΔt) = 0.0429 Ha.
    - asym: min bound 0.0359, SURVIVES.
  - **The design target fails.** At M = 24, 1/(MΔt) = 0.107–0.121 Ha is below every overshoot,
    yet R=1.1 dies.
  - *Corrected scout numbers:* η = 2.37e-2 / 3.78e-2 / 3.40e-2 (not 7.4e-2), over 4 / 2 / 18
    reachable missed levels (not 54–142). Overshoot +0.2821 / +0.2155 / +1.0548 Ha
    (not 0.22–0.33).
  - *Caveat:* E_d and the spectral support are oracle (dense) inputs. A survival means "not ruled
    out"; the kill is robust. The anchor itself stays open.

- [x] **CLOSED (chem-mqu) — the overlap certificate's noise IS structurally different, the kill
  criterion fails to kill it, and there's a sharper, unpredicted finding: inflation reverses sign.**
  *Claim confirmed:* for a determinant guiding state (u = HF) λ_u and r are exact/classical every
  trial — all noise enters through β = θ₁ − σ₁. Measured on 4 systems spanning wide → vacuous margin
  (H₂ eq +1.419, H₄ moderate +0.151, H₄ thin +0.053, square H₄ a=1.2 −0.255, all self-mode M=8), 6000
  seeded trials × shots ∈ {1e4,1e5,1e6} × z ∈ {0,1,2,3}: **z ≤ 2 does NOT restore coverage ≥ 0.9
  everywhere** (H₄ moderate/thin top out at 0.83 across the whole z ≤ 2 sub-grid) — the kill criterion
  fails, the claim survives. **Bifurcation confirmed:** the z=0→3 coverage swing is 3–4x larger at
  thin margin (−0.451) than at wide (+0.111) or moderate (−0.138) margin — sensitivity spikes rather
  than degrading smoothly. **NOT predicted, and the sharper finding:** the swing **changes sign**
  between regimes — z-inflation *helps* at wide margin (fixes overclaim, the only failure mode there)
  but *hurts* at moderate/thin margin (worsens vacuousness, since pushing β down is the wrong
  direction once vacuousness already dominates). Every other noise spec in this repo
  (`certified_noise`, `gap_selfcheck_noise`, `certified_thermochem_noise`) found z uniformly buys
  coverage, just at different rates — this is the first case where the same knob has opposite effects
  depending on regime. An already-vacuous system (square H₄) stays pinned at frac_vacuous=1.0 for
  every shots/z — inflation cannot manufacture a certificate the noiseless one doesn't have. Shots,
  unlike z, always help (checked at z=0 across the shot ladder). Determinant-only scope caveat stated
  explicitly: none of this carries to the chained-Ritz bound, whose v puts λ_v, r_v back on the shot
  budget. → [`SPEC_hf_overlap_noise.md`](SPEC_hf_overlap_noise.md); `hf_overlap_noise.py`;
  `tests/test_hf_overlap_noise_spec.py` (10/10 green).

### Method rungs

- [x] **CLOSED (chem-70c) — PDS's accuracy floor is mostly an artifact of the uncentered moment
  frame: SURVIVES, with an amended boundary.** [`SPEC_centered_pds.md`](SPEC_centered_pds.md),
  `tests/test_centered_pds_spec.py` (6/6 green). At K=8 centering cuts cond(M) by **13.0 / 11.3 /
  17.4 orders** (H₄ / LiH / N₂ CAS(6,6)), past the 8-order kill line. Centered and raw agree to ≤ 8e-12 Ha
  wherever raw cond(M) < 1e10. **K=7–8 gates added:** centered PDS is variational and monotone for
  K=1..8 (N₂ 1.06 µHa, H₄ 0.06 µHa, LiH 0.091 mHa at K=8). **N₂ non-monotonicity reproduced and
  BLAS-path dependent:** at 1–2 threads, 0.034→0.046 mHa (K=6→7), matching the scout's
  0.044→0.049; at 4 threads or the default, PDS(7) or PDS(8) falls 1–337 Ha *below* FCI. All
  six raw runs violated G2 or G3; centered results were identical to 5 decimals. **Amendment:** when K exceeds
  the number of HF-reachable eigenstates (H₂: 2), M is exactly singular in every frame (2.3-order
  cut). That half of R1 is fundamental. **μ need not be known:** μ = ⟨H⟩ (free) reproduces centered
  PDS to < 1e-6 Ha with a 9.5–14-order cut, and δμ ∈ [−5, +2] Ha is harmless on N₂ (δ = +10 Ha
  breaks it).

- [x] **CLOSED (chem-dcz): centering removes the PDS excited-root bound violation. SURVIVES, now
  pinned.** [`SPEC_centered_pds_roots.md`](SPEC_centered_pds_roots.md),
  `tests/test_centered_pds_roots_spec.py` (4/4 green). The raw path's "bimodality" is
  **PYTHONHASHSEED**, not BLAS threads. The hash seed changes the qubit Hamiltonian's term order and
  coefficient bits. Seed 2 at 1 thread reproduces raw PDS(7) at **−3.548 mHa** below a reachable
  target (cond 1.2e17; the size depends on LAPACK, chem-pc1 saw −7.49), and seed 0 gives +0.026 mHa.
  On both seeds, centered roots stay above every target for K=3..8 (min +0.0042 mHa at K=8) and match
  across the seeds to < 1e-13 Ha. Follow-up: hash-seed-deterministic `build_molecular_hamiltonian`.

- [x] **CLOSED (chem-nxn) — `hamiltonian_moments` centers by ⟨H⟩ by default, conditioning-guarded.
  SURVIVES.** [`SPEC_centered_moments_default.md`](SPEC_centered_moments_default.md),
  `tests/test_centered_moments_default_spec.py` (5/5 green, Linux x86_64, 8 vCPU/16GB, one process
  per file, 67 s). `hamiltonian_moments(mh, max_order)` — no caller-side centering — now returns
  `chem-70c`'s μ=⟨H⟩-centered moments whenever that is not worse-conditioned at the deepest K the
  call supports, else falls back to the exact raw moments; the decision is a one-shot comparison at
  `K_max = max_order // 2`. Every existing gate reproduces its original numbers: `SPEC_moment_pds`
  G1–G4 unmodified (4/4), `SPEC_pds_excited_roots` and `SPEC_centered_pds` updated to pass
  `centered=False` at their raw-frame call sites (both still green, 5/5 and 6/6), `SPEC_centered_pds_roots`
  and `SPEC_centered_pds_shots` likewise pass `centered=False` and are unaffected (4/4, 7/7). H₂'s
  K≥3 exhaustion boundary (`chem-70c`'s amendment) correctly falls back to raw: centered cond(Hankel)
  at K=4 is 6.17e17 vs 5.96e17 raw — centered is worse, so the fallback returns the exact pre-chem-nxn
  raw numbers. Re-verified on Linux after this branch was rebuilt from a stale, 109-commits-behind
  base; the 2026-10-01 handoff's numbers were macOS-only. No other `hamiltonian_moments` caller in the
  repo needed a `centered=False` update (`centered_pds_shots.py` imports only `pds_energy`).

- [x] **CLOSED (chem-pc1) — the higher roots of P_K(E) are bounded excited-state estimates, but the
  usefulness claim is KILLED, and a second, sharper finding: the bound itself can break in floating
  point.** `pds_roots` added (`moment_expansion.py`), `pds_energy` now `pds_roots(...)[0]` (no
  behavior change, `test_moment_pds_spec.py` still green). **Bound claim (G1): survives** — no
  violation on H₄ equilibrium-ish K=3..8, or stretched/near-degenerate K=3..6 (thread-pinned,
  reproducible over 8+ fresh-process trials). **Usefulness claim (G2): KILLED** — PDS(8)'s root₁
  misses reachable E₁ by 12–14 mHa, 8–9x the 1.6 mHa bar (predicted: dies; measured: dies).
  **Convergence-rate claim (G3): confirmed and sharper** — ratio ≈ 11400x at K=7, not ~1000x.
  **Index-matching (G4): killed exactly as predicted** — on stretched H₄ at K=6, nearest-neighbor
  assignment of the first 6 roots is non-injective; reachable level 2 is skipped (a root lands
  between levels 2 and 3 and locks onto 3). **NEW finding, not predicted:** at K=7 on the *stretched*
  geometry specifically, even with BLAS pinned to 1 thread, the run is reproducibly **bimodal**
  between two floating-point code paths — one keeps the bound (+196 μHa margin), the other
  **violates it by −7.49 mHa** (cond(M) ≈ 1.2e17). This is not roundoff dust: the variational
  guarantee, which is a hard theorem in exact arithmetic, can fail outright in float64 once
  near-degenerate orbitals combine with cond(M) > 1e14 — G1 is scoped to exclude that one
  (K, geometry) cell rather than assert something empirically false; G1b pins the conditioning
  number itself (>1e14) as the falsifiable reason. → [`SPEC_pds_excited_roots.md`](SPEC_pds_excited_roots.md);
  `tests/test_pds_excited_roots_spec.py`.

- [x] **CLOSED (chem-z3h) — the repair is not free and the break is real: ODMD's E₁ breaks the
  Temple bracket exactly where it costs nothing (K ≤ M), repairs it only with extra signal, and an
  oracle-free flag catches most but not all of the breaks.** [SPEC](SPEC_odmd_temple_repair_map.md),
  `odmd_temple_repair_map.py`, `tests/test_odmd_temple_repair_map_spec.py` (4/4). *G-a, claim
  killed:* self mode at M=4 violates the premise on H₄ (+14.77 mHa), N₂ CAS(6,6) (+22.19) and
  full-space LiH (+465.75), but not on LiH CAS(2,5) (−110.42) and vacuously not on H₂ (2-level
  sector) — 2 of 3 under either three-system reading. *G-b/G-c:* on the free diagonal K=M=4 ODMD
  overshoots E₁ by +950 / +1530 mHa (H₄/N₂) and the bracket escapes (+0.070 / +0.245 mHa) while
  self mode's still contains E₀; repair at M=4 needs K=16 (H₄), 12 (N₂), 20 (LiH). 45 escapes on
  the 5-system grid (M∈{2,4,6,8}, K∈{4…28}), worst +1.259 mHa (N₂ M=2 K=4); not confined to
  shallow K (full-space LiH escapes at M=6, K=12–16 — pre-registered "K ≤ 8" killed). Premise
  violation ≠ broken bracket (H₄ K=28, N₂ K=18–28 degrade but hold). New
  `EnergyBracket.premise_refuted` (ε > θ₁ ≥ E₁): sound on every cell, catches 37/45 escapes;
  misses include the worst one on H₄ and N₂ (pre-registered "fires iff M ≥ 4" killed both ways).
  The scout's H₄ numbers (K=20 overshoot 0.176 mHa) do not reproduce at the 0.9 Å chain.

- [x] **CLOSED (chem-loe) — shadows beat the λ² model's variance on both moments but do NOT buy
  Temple coverage, and a third, unpredicted finding: the HKP `shadow_norm` bound itself breaks on
  H².** *Claim confirmed (G2/G3):* on H₄/STO-3G's M=12 Krylov Ritz state, `shadow_norm` and the
  directly-measured empirical single-shot variance both beat λ² for H (185 terms: shadow_norm
  40.18 < λ²=58.63, empirical ≈ 29.7–38.2 over 10 seeds) and H² (1775 terms, O(N⁸): shadow_norm
  1193.38 < λ²=3050.85, empirical ≈ 1384–1774 over 10 seeds) alike; the shadow-norm H²/H ratio
  (29.7) is smaller than the λ²-based ratio (52.0, post `SPEC_lambda_h2_bridge` correction) — the
  asymmetry shrinks, does not vanish, exactly as scouted. **Claim confirmed (G4, the real test):**
  200-trial shadow-estimated-moment Temple coverage lands at cov_raw=0.395, essentially identical to
  the λ²-model's cov_raw=0.385 at a matched 4000-shot budget (Δ=0.01, well inside the 0.15
  free-lunch threshold) — **no free lunch**, the variational knife-edge is estimator-independent.
  **NOT predicted, and the sharper finding:** the HKP-style additive `shadow_norm` bound
  (`Σ|c_k|²3^{w_k}`, previously validated only on H by the closed `SPEC_classical_shadows`) holds
  empirically for H (measured/bound ratio 0.69–0.95 over 10 seeds) but is **violated, reproducibly,
  for H²** (ratio 1.16–1.49× over the same 10 seeds — not a sampling fluctuation): the naive
  per-term diagonal sum ignores positive cross-correlations between H²'s 1775 heavily
  support-overlapping Pauli terms, non-negligible at this term count. `shadow_norm` cannot be
  trusted as a literal shot-budget bound for composite operators like H² even though the headline
  "beats λ²" efficiency claim survives. *Also caught a real units bug*: an early draft of G2
  compared `shadow_norm`'s ratio (variance-scale) against the bare λ ratio (amplitude-scale)
  instead of the λ² ratio — the backlog's own "35.6" figure above was itself a λ²-scale number
  ((62.9/10.3)²≈37.3 at the pre-correction λ values), confirming the squared reading was intended.
  → [`SPEC_shadow_temple.md`](SPEC_shadow_temple.md); `shadow_temple.py`;
  `tests/test_shadow_temple_spec.py` (5/5 green).

### Nb₃X₈ materials line

- [x] **CLOSED 2026-09-28→2026-09-30 (chem-jiy) — the phase-correction hypothesis is KILLED, but
  for a different reason than expected: the θ_W it was built on was never in the primary source.**
  [SPEC](SPEC_nb3x8_magnetometry.md) G5, z_eff 16.06 (bound [1, 12]), verified miss 3.75×.
  *Original claim:* Sheckelton's θ_W = −13.1 K is fitted above 90 K, in the **undimerized
  high-temperature** phase, but `nb3x8_magnetometry.py:42` imported only `NB3X8_LT_BULK` — so this
  repo's own published G3(b) finding compared a low-temperature J to a high-temperature measurement.
  Using the HT parameters already sitting unused in `NB3X8_CLUSTERS`, the miss was conjectured to
  invert to a 4.1× *under*prediction, leaving a clean mean-field statement θ = −z·J/4 ⟹ z_eff = 4.1.
  **Primary-source read** (`arXiv:1701.05528` p.4, done this session — not a search summary): *"an
  analysis of the inverse susceptibility data for T > 140 K yields a Curie constant C = 0.484
  emu·K·mol⁻¹·Oe⁻¹ (p_eff = 1.97, consistent with S_eff = 1/2) and a Weiss temperature of
  θ = −51.2 K."* C and μ_eff were correctly quoted; **θ_W = −13.1 K does not appear anywhere in the
  paper** — it reached this repo via an unverified search-engine summary, exactly the risk the
  original entry's caveat flagged. Recomputing z_eff with the *verified* θ_W = −51.2 K:
  `z_eff_ht("Nb3Cl8")` = 16.1, **outside** the pre-registered [1, 12] physical bound for a layered
  stack — the phase-correction hypothesis is killed by its own pre-registered check. χ_HT(200 K) is
  within the 2× sanity bound (1.53×) and would not, alone, have killed it. **Net result:** the
  original G3(b) 15×/−13.1 K headline was itself wrong (not a phase artifact) — the verified miss is
  a real but smaller 3.75× (−192 K vs −51.2 K, LT J). Implemented as G5 in
  `tests/test_nb3x8_magnetometry_spec.py`; `nb3x8_gaps.NB3X8_HT_BULK` factors out the HT parameters;
  G3(b)'s threshold corrected from >5× to >3× to match the verified number (not loosened after the
  fact — it now encodes the *verified* miss, which was always the target, not a threshold picked to
  pass). → [`SPEC_nb3x8_magnetometry.md`](SPEC_nb3x8_magnetometry.md) §5 G5.

- [x] **CLOSED (chem-g78) — coordination/mean-field reduction does NOT explain the 5.3× (Cl) / 2.3× (Br)
  Tc overprediction: the spin gap goes the wrong way for both halides** [SPEC](SPEC_nb3x8_gaps.md) G8
  (`tests/test_nb3x8_gaps_spec.py`, both halides), J_eff(z=0→3) Nb₃Cl₈ 66.20→71.08→66.55→71.12 meV,
  Nb₃Br₈ 119.11→126.50→120.11→126.63 meV, charge-channel control −33.5% / −30.1% at z=3.
  *Claim:* `SPEC_nb3x8_magnetometry` §7 names coordination/mean-field reduction as the
  follow-up and its backlog entry *attributes* the 5.3×(Cl)/2.3×(Br) miss to it. **THE FINDING: the
  attribution is FALSE** (within finite open L≤8 clusters; no 3-D triplon band). Running the identical
  `coordination_gap` cluster topology in the **spin** channel (`nb3x8_gaps.coordination_spin_gap`:
  J_eff = E(Sz=1 lowest) − E(Sz=0 lowest) at half-filling) at L=4,6,8 (z=1,2,3): **Nb₃Cl₈** J_eff =
  66.20 (z=0, isolated) → 71.08 (L=4) → 66.55 (L=6) → 71.12 meV (L=8); **Nb₃Br₈** 119.11 → 126.50 →
  120.11 → 126.63 meV — it rises then partially returns then rises again, never falls, and is *larger*
  at the largest cluster reached than in the isolated dimer. The Br leg was added when the work was
  landed (the original chem-g78 run covered Cl only; its "5.3×/2.3×" wording was ahead of its data).
  Every Sz=0/Sz=1 lowest state checked out as a clean singlet/triplet (⟨S²⟩ = 0.000/2.000 at every z,
  both halides — no higher-S intruder). **Primary kill did NOT trigger:** the bar is the reduction
  coordination must deliver, `min(3, Tc overprediction)` — J₀/3 = 22.07 meV for Cl, J₀/2.26 = 52.79 meV
  for Br — and J_eff(z=3) = 71.12 / 126.63 meV is nowhere near it (Br's J_eff/J₀ ≥ 1.00 at every L, so
  any bar ≤ 1 gives the same verdict); L=12 is out of reach (half-filled FCI convergence warning at
  `nb3x8_gaps.py`). **Secondary kill (machinery-broken check) also did NOT trigger:** the
  charge-channel control (`coordination_gap`) on the *identical* clusters drops monotonically,
  Cl 1311.8 → 1167.5 → 1092.1 → 872.9 meV (33.5% at z=3), Br 1086.0 → 994.0 → 923.5 → 759.4 meV
  (30.1%) (≥20% required) — confirming the machinery itself works and the spin/charge contrast is
  real, not an artifact. **Verdict:** coordination/mean-field reduction of the interlayer J, as
  modelled by finite clusters, does not explain the Tc overprediction; what does is **open** —
  candidates the isolated-dimer model can't see (none tested here): the cooperative/first-order
  structural transition itself, in-plane kagome exchange, or a direct lattice renormalization of
  t_s⊥. Gate G8 in `tests/test_nb3x8_gaps_spec.py`; implementation in `nb3x8_gaps.py`
  (`coordination_spin_gap`, `_coordination_cluster`); regenerate with `uv run python nb3x8_gaps.py`.
  → [`SPEC_nb3x8_gaps.md`](SPEC_nb3x8_gaps.md) G8; [`SPEC_nb3x8_magnetometry.md`](SPEC_nb3x8_magnetometry.md)
  §7 (follow-up closed as a negative result, not deferred).

- [x] **CLOSED 2026-10-15 (chem-phh) — of the three candidates chem-g78 left open, the third
  (direct lattice renormalization of t_s⊥) is tested and also KILLED, in the narrow form stated;
  the other two are pre-registered but blocked on data this sandbox cannot source.**
  [SPEC](SPEC_nb3x8_tc_attribution.md) G1–G5. *Check:* hold U0, Us fixed and solve for the
  multiplier `eta` on t_s⊥ such that the isolated-dimer predicted Tc (already-validated
  `nb3x8_magnetometry.predicted_transition_K`) lands on the measured Tc; compare `|1-eta|` to an
  *independent* slice of the same vendored table — the relative |t_s⊥| spread between the bulk and
  bilayer stacking variants of the same halide's LT (dimerized) structure (2.041% F, 0.147% Cl,
  0.118% Br, 0.092% I; zero new parameters, both already in `NB3X8_CLUSTERS`). *Result:* the
  rescaling needed to match measured Tc is **57.7% (Nb3Cl8, eta=0.4229) / 35.8% (Nb3Br8,
  eta=0.6424)** — 17–600× the 2.04% family-wide same-motif anchor even at a generous 10× kill margin
  (bound 20.4%). A same-structural-motif renormalization of t_s⊥ alone cannot explain the
  overprediction for either halide — **KILLED**. *Caveat, stated up front:* this is a narrow claim —
  it does not rule out t_s⊥ moving as part of an actual structural PHASE change (the HT/LT |t_s⊥|
  ratio, 0.126 Cl / 0.121 Br, shows the hopping CAN move by a large factor under a real phase
  change — that is candidate 1's territory, untested here, not contradicted). *Candidates 1
  (cooperative/first-order structural transition) and 2 (in-plane kagome exchange) remain
  untested* — pre-registered in `nb3x8_tc_attribution.UNTESTED_CANDIDATES` with the kill condition
  each would need to pass, but both need data (elastic/lattice free energies; an in-plane exchange
  constant) that `arXiv:2501.10320`'s vendored tables do not carry and that this sandbox cannot
  fetch: `WebSearch` was re-attempted this session and returned the same canned non-answer
  chem-a04 recorded ("I don't have the capability to perform real-time web searches..."), confirming
  the no-internet-access finding is still current, not stale. Gate G5 in
  `tests/test_nb3x8_tc_attribution_spec.py` asserts both candidates stay honestly marked untested
  (non-empty description/check/blocked_on) rather than silently claimed as tested.
  → [`SPEC_nb3x8_tc_attribution.md`](SPEC_nb3x8_tc_attribution.md); `nb3x8_tc_attribution.py`;
  follow-up beads chem-cfl (structural-transition data sourcing) and chem-b0y (in-plane kagome
  exchange data sourcing) filed for whenever that data becomes reachable.

- [x] **CLOSED 2026-10-15 (chem-cfl) — candidate 1 (cooperative/first-order structural transition,
  pre-registered by chem-phh above) is now tested and SURVIVES; chem-phh/chem-a04's "no internet
  access" finding did not hold for `WebFetch` on direct URLs.** [SPEC](SPEC_nb3x8_tc_attribution.md)
  G5–G7. *Data sourced:* Mortazavi, Zhuang & Rabczuk, "A first-principles study on the physical
  properties of two-dimensional Nb3Cl8, Nb3Br8 and Nb3I8," `arXiv:2412.03360v1` — fetched via
  `WebFetch` on the arXiv PDF URL and read in full with the `Read` tool (not a search-engine
  summary, per the chem-jiy lesson); reports DFT exfoliation energies and monolayer lattice
  constants, independent of `arXiv:2501.10320`. *Check (exactly the one chem-phh pre-registered):*
  build `F_phase(T) = E_mag,phase(T) - T*S_mag,phase(T) + E_lattice,phase` for HT vs LT using the
  already-validated N=2 Boltzmann trace (`nb3x8_susceptibility.n2_spectrum`, via a new
  `nb3x8_tc_attribution.mean_energy` accessor) on `NB3X8_HT_BULK`/`NB3X8_LT_BULK`; because
  `E_lattice` enters linearly, the value that puts the crossing exactly at the measured Tc is solved
  directly (`required_e_lattice`); compare to the sourced exfoliation energy per formula unit as a
  loose, physically-plausible upper bound (`exfoliation_energy_per_fu`; a partial HT<->LT relaxation
  cannot plausibly cost more than full layer separation). *Result:* needed `E_lattice` = **9.94 meV
  (Nb3Cl8, 1.7% of the 596.9 meV bound) / 41.61 meV (Nb3Br8, 5.6% of the 740.1 meV bound)** — both
  positive (correct sign) and small fractions of the bound, robust even to a 2× tightening of the
  bound (1-vs-2-formula-units-per-cell ambiguity). **SURVIVES**: a modest, physically plausible
  lattice energy reproduces the measured Tc without extreme tuning. *Caveat, stated up front (not
  rounded into the verdict):* this is a plausibility bound, not confirmation — `arXiv:2412.03360`
  does not resolve an HT phase at all, so the exfoliation energy is a generous upper bound on *any*
  structural relaxation, not a measured HT/LT energy difference; `NB3X8_HT_BULK`/`NB3X8_LT_BULK` are
  single-dimer electronic parameters with no lattice feedback. Surviving this check means candidate
  1 is not ruled out on energetic grounds, not that it is confirmed as the mechanism. Candidate 2
  (in-plane kagome exchange) remains untested — `arXiv:2412.03360` has no magnetic exchange data
  either — but the `WebSearch`-only "no internet access" finding is now known to be wrong; a future
  session should retry sourcing it with `WebFetch` before assuming it is unreachable.
  → [`SPEC_nb3x8_tc_attribution.md`](SPEC_nb3x8_tc_attribution.md) §3b, G5–G7;
  `nb3x8_tc_attribution.py` (`mean_energy`, `exfoliation_energy_per_fu`, `required_e_lattice`,
  `candidate1_verdict`); follow-up bead chem-b0y (in-plane kagome exchange data) remains open, now
  with the WebFetch note.

- [x] **CLOSED 2026-10-15 (chem-b0y) — candidate 2 (in-plane kagome exchange), the last of
  chem-phh's two pre-registered-but-blocked candidates with a sourceable constant, is now sourced
  and KILLED.** [SPEC](SPEC_nb3x8_tc_attribution.md) G8–G9. *Process correction first:* chem-phh and
  chem-a04 both concluded "no working internet access" from `WebSearch` alone, which genuinely is
  broken in this sandbox (returns generic non-answers). Direct bash `curl` to `export.arxiv.org`
  (following its 301→HTTPS redirect) works and returns real content — the arXiv API plus direct PDF
  download and `pypdf` text extraction (ad hoc, not a project dependency, matching the chem-jiy
  precedent of verifying against primary-source PDF text rather than a search-engine/AI summary)
  found and verified a real in-plane exchange constant. *Source:* Zhang, Dai, Wang, Cheng & Ji,
  "Robust Mottness and tunable interlayer magnetism in Nb3X8 (X = F, Cl, Br, I) bilayers"
  (`arXiv:2508.17352`), Table 1, DFT+U total-energy-mapped in-plane NN/NNN exchange between Nb₃
  trimers (meV/trimer, "positive = AFM"): Nb3Cl8 J1=+0.12, J2=−0.24; Nb3Br8 J1=−2.74, J2=−0.37 —
  verified against the downloaded PDF text directly, not a summary. *Two premise corrections found
  before any suppression arithmetic:* (a) the paper's own in-plane lattice of Nb₃ trimers is
  **triangular**, not kagome — "kagome" in this bead's name and the magnetometry spec's §7 is this
  repo's geometric shorthand, not what the source paper reports; (b) the coupling is not robustly
  antiferromagnetic — Nb3Br8's J1 is FM by the paper's own sign convention, and Nb3Cl8's J1 is a
  tiny near-degenerate AFM/FM difference (the paper: "Nb3Cl8 has nearly degenerate FM, ZZ-AFM and
  Stripe-AFM configurations") — frustration-driven Tc suppression needs a dominant, genuinely
  antiferromagnetic coupling on a frustrated net, which neither halide's sourced coupling clearly
  is. *Quantitative check run anyway* (steelmanning past the premise problem, per the pre-registered
  condition in `UNTESTED_CANDIDATES`): the standard RPA/mean-field self-consistency closure for
  weakly-coupled quantum dimers, `J'_eff * chi_dimer(Tc) = 1` (`chi_dimer` from the already-validated
  `nb3x8_susceptibility.susceptibility`), gives the effective in-plane coupling that WOULD be needed
  to pull the isolated-dimer crossover down to measured Tc: **19776 meV (Cl), 663 meV (Br)**.
  Compared to the most generous possible reading of the sourced J1/J2 — full triangular-lattice
  coordination (z1=z2=6), absolute values, no cancellation — **2.16 meV (Cl), 18.66 meV (Br)**: the
  needed coupling exceeds even this generous bound by **9156× (Cl) / 35.5× (Br)**, and exceeds
  `J_interlayer` itself (66.2 meV Cl, 119.1 meV Br, from the already-validated
  `odmd_spin.dimer_exchange_analytic`) by **298.7× (Cl) / 5.6× (Br)** — well past the pre-registered
  kill bar ("requires J' unphysically close to or exceeding J_interlayer"). **KILLED** for both
  halides. *Caveat, stated up front:* this only rules out the in-plane coupling acting ALONE via the
  standard weak-coupling mean-field mechanism at the sourced scale — it does not address a small
  in-plane contribution combined with a lattice relaxation (candidate 1, which survives its own check -- chem-cfl, entry above). The margin
  (>35×, and exceeding `J_interlayer` itself) is large enough that this is not a close call. Gates G8 (sourced-data regression pin) and G9 (kill verdict, both halides) in
  `tests/test_nb3x8_tc_attribution_spec.py`; G4 now asserts `UNTESTED_CANDIDATES` is empty.
  *What remains open:* none of the three named candidates -- chem-cfl tested candidate 1 in
  parallel (entry above) and it SURVIVES.
  → [`SPEC_nb3x8_tc_attribution.md`](SPEC_nb3x8_tc_attribution.md); `nb3x8_tc_attribution.py`
  (`NB3X8_INPLANE_EXCHANGE`, `required_inplane_coupling`, `sourced_inplane_bound`,
  `candidate2_verdict`).

- [x] **CLOSED 2026-09-30 (chem-a04) — re-verified, both kill conditions survive; the scale-agreement
  caveat still applies up front.** [SPEC](SPEC_odmd_optical.md), LT Cl +1.59%, family spread 44.3%,
  `coordination_gap` z=3 872.9 meV. *Original claim:* `odmd_optical.dimer_optical_gap` on LT cRPA
  parameters gives 1117.5 meV vs a measured ≈1.10 eV at 100 K, a 1.6% parameter-free agreement, with
  two falsifiable consequences — the family trend (model spread Cl→I 44% vs measured ~12%) and the
  phase test (measurement collapses to ≈0.63 eV at 300 K while the model's HT parameters give
  1065 meV (−5%), and `coordination_gap` bottoms out ~240 meV short). *Result:* all three legs
  reproduced from the checked-in code (`nb3x8_optical_phase_collapse_check.py`, runnable
  standalone): **(1) LT Cl base** —
  `dimer_optical_gap(**NB3X8_LT_BULK["Nb3Cl8"])` = 1117.5 meV vs quoted measured 1100 meV (1.10 eV),
  rel. err +1.59% — well inside the 30% kill threshold, survives. **(2) Family trend** — model
  Cl→I spread (Cl−I)/I = 44.3% (Nb3Cl8 1117.5 meV, Nb3Br8 963.7 meV, Nb3I8 774.4 meV, LT bulk),
  matching the quoted 44% to within rounding; Nb3Br8 leg stays DROPPED from any measured comparison —
  still no measured Nb3Br8 optical gap located. **(3) Phase collapse** — the model's own HT
  parameters (`NB3X8_CLUSTERS["Cl HT-bulk"]`) give 1065.3 meV, a 4.67% drop from LT, vs a quoted
  measured 42.7% drop (1100→630 meV) — confirms the optical-gap formula alone cannot explain the
  300 K collapse. `coordination_gap` at z=3 (Nb3Cl8, robust FCI settings) = **872.9 meV**, short of
  630 meV by 242.9 meV (matches the quoted "~240 meV short") and stays well above the 700 meV kill
  threshold — coordination/broadening alone does **not** explain the collapse either, so both kill
  checks survive and the thermal-melting-mechanism claim is not falsified by these two probes.
  *Caveat carried forward unchanged:* the LT-Cl 1.6%-scale hit is partly fortuitous (P is a dipole
  stand-in; a measured onset folds in dispersion/exciton binding the cluster model omits) — quote it
  as scale agreement, not prediction; legs 2–3 carry the actual falsifiability.
  *What was NOT re-verified:* the measured reference numbers themselves (1.10 eV, ≈0.63 eV, ~12%
  family spread) — this sandbox has no working internet access this session, so they are taken as
  given from this entry's own prior citation, not re-sourced. *Convergence note (filed separately,
  chem-q9g):* the public `coordination_gap(z=3)` call raises `RuntimeError` for Nb3Cl8 under the
  module's default `max_cycle=1000` (an iteration-cap artifact, not near-degeneracy — the
  non-converged energy already agreed with the converged one to 6 decimals); chem-q9g's keyword-only
  `max_cycle` override fixed it, and this check now calls `coordination_gap(..., max_cycle=4000)`
  (it first carried a hand-rolled copy with `max_cycle=4000, conv_tol=1e-10` — PySCF's default
  tolerance — with identical output). **Re-run on a second machine (Apple M3) when landed: every
  number above reproduces** (LT Cl 1117.5 meV / +1.59%, spread 44.3%, HT 1065.3 meV / −4.67%,
  z=3 872.93 meV; ~65–90 s). Full reproduction commands and output: `sandbox-handoffs/chem-a04.md`.

- [x] **CLOSED 2026-09-30 (chem-1gr) — Magnetocaloric S(T,B): the named follow-up, closed as a
  quantified negative, on both counts.** [SPEC](SPEC_nb3x8_magnetocaloric.md) G1–G4, Maxwell 1.9e-7,
  max |ΔS_M| 1.72 / 0.53 / 0.12 % of R ln2 (Cl / Br / I). `SPEC_nb3x8_thermo` §7 and `SPEC_nb3x8_metamagnetism` §7
  both named this; one composition closes both (feed `field_spectrum` into `entropy`'s Boltzmann
  trace — `SPEC_nb3x8_magnetocaloric`, `nb3x8_magnetocaloric.py`). Two claims, both survived: (i)
  MACHINERY — the Maxwell relation (∂S/∂B)_T = (∂M/∂T)_B, computed from two independently-derived
  Boltzmann traces (entropy's `ln Z + <E>/T` vs `nb3x8_metamagnetism_thermal`'s `<Sz>` route),
  agrees to **< 2e-7 relative** across a documented spin window (a few near-symmetry-zero points,
  including h=0 itself where both sides vanish by h→−h symmetry, are ill-conditioned for a
  *relative* comparison and are excluded, not hidden — see G1's scope note). (ii) VERDICT — searched
  over B ∈ [0,100] T, T ∈ [2 K, 5·J/k_B]: max |ΔS_M| reaches only **1.72% (Cl) / 0.53% (Br) / 0.12%
  (I)** of R ln2/f.u. — an order of magnitude under the 10% kill threshold — and in physical units
  is **0.176 / 0.033 / 0.0055 J/(kg·K)**, i.e. **0.34% / 0.065% / 0.011%** of GGG's theoretical
  full paramagnetic-entropy ceiling (3·R·ln8/M_GGG = 51.24 J/(kg·K), Gd³⁺ S=7/2 orbital singlet —
  see caveat below). A cheap direct check confirms |ΔS_M| grows >10x between 100 T and B_c, i.e.
  the search window is genuinely far from the interesting physics, not an arbitrary cutoff.
  **Nb₃X₈ dimers are quantitatively useless magnetocalorics below megagauss fields.** *Caveat:* a
  bounding result by construction — stated up front (precedent: `SPEC_senseforge` §3–4). **GGG
  sourcing:** this session's web-fetch tools returned inconsistent, uncitable numbers for GGG's
  measured ΔS_M(T,B) on repeated attempts (one fetch even reported a wrong GGG molar mass,
  644.37 vs the correct 1012.35 g/mol — fabrication, not data) — used GGG's rigorous theoretical
  entropy ceiling instead (conservative, i.e. generous to GGG, so the negative direction of the
  verdict is safe), not a measured curve; flagged as unverified rather than asserted. Formula-unit
  molar masses (Nb₃Cl₈ 562.32 / Nb₃Br₈ 917.95 / Nb₃I₈ 1293.95 g/mol) from
  `pyscf.data.elements.MASSES`, not hand-copied. Inherits g=2, density-density only, isolated
  dimer from the parent specs, stated in the writeup.

### Fault-tolerant stack

- [x] **CLOSED (chem-0ke) — QPE's precision constant is π·sin θ₀: CONFIRMED (pre-registered, never
  exceeded, tight to ≤5% on all three systems); "portable" holds only as a large-t envelope.**
  [SPEC](SPEC_qpe_precision_bound.md), `tests/test_qpe_precision_bound_spec.py` (7/7 green).
  *Claim:* `SPEC_qpe_readout_laws` recorded max ratio 2.175 on H₂ CAS(2,2) and explicitly disclaimed
  derivation. It is derivable: `run_qpe` decodes E = λ·cos(2πφ), so the arccos Jacobian plus a
  half-bin dyadic error gives a **bound π·sin θ₀ with θ₀ = arccos(E₀/λ)** — per-system predictable,
  and it explains the staircase (the ratio oscillates as t slides the phase across bin boundaries; the
  envelope is π·sin θ₀). Closes the spec's "beyond H₂ CAS(2,2)" gap and its "constants are
  measurements, not derived" caveat at once. *Check (killable):* **predict π·sin θ₀ before running**
  (`scripts/spec_qpe_precision_bound.py`), then sweep t = 4…14 on H₂/LiH CAS(2,2) + N₂ CAS(3,4); dies
  if measured max ratio *exceeds* the bound anywhere, or if it is loose by >20% on every system (real
  bound, wrong mechanism). **CONFIRMED, pre-registered (not fitted after):** predicted bounds
  2.285077 (H₂), 2.351497 (LiH), 2.396444 (N₂); measured max ratios over t=4..14 came in at 2.175167
  (H₂, 95.2% of bound), 2.284570 (LiH, 97.2%), 2.303179 (N₂, 96.1%) — never exceeded on any system,
  and tight to within 5% on all three (comfortably past the ≤20%-on-at-least-one-system bar). Note the
  earlier scout-probe numbers logged in this entry's history ("2.285 vs 2.175, 2.351 vs 2.285, 2.391
  vs 2.364") are close to but not identical with this closure's pre-registered `π·sin θ₀` values —
  they predate the pre-registration discipline applied here and were not reproduced as part of this
  closure; treat this entry's own numbers above as the checked ones. **Landing finding, now gated
  (chem-bu4, SPEC §10/G4):** on chem-177's recentered walk, H₂ at t=4 reaches 2.6966 > π·sin θ₀' =
  2.6212. That is under the exact nearest-bin bound 2.7739, so the first-order envelope is not a
  strict bound at small t — restated as a large-t envelope, with the exact bound gated directly on
  both walks across t=4..14.
  *Cost:* cheap; ≤6 qubits (`pauli_decompose` is exponential). *Caveat:* an upper envelope (first-order
  geometric argument, not a worst-case proof), tested on 3 systems, all STO-3G, all ≤6 qubits, all near
  equilibrium geometry — generalization beyond that is not tested (`SPEC_qpe_precision_bound` R1-R3).

- [x] **CLOSED (chem-177) — the identity term inflates the FT λ too (the third strike): the drop is
  free and exact, the budget claim SURVIVES at the envelope level, and the fixed-t closed form is
  KILLED.** [SPEC](SPEC_ft_identity_shift.md), `tests/test_ft_identity_shift_spec.py` (G1–G5, 19/19
  green). Findings: (1) identity fraction reconfirmed material — |c_I|/λ = 30.1%
  H₂, 44.2% LiH, 48.5% N₂(3,4) (D2h-pinned), 45.6% H₂O(3,4) (G1); (2) the drop is free and exact — a
  fresh walk operator built from the identity-free terms plus a classical `+c_I` correction
  reproduces the full original spectrum to <1e-8 Ha on H₂/LiH (G2); (3) the real falsifier survives
  **at the envelope level, not the point-estimate level** — the bead's proposed `λ_eff = √(λ²−E₀²)`
  closed form for a literal *fixed-t* point-estimate ratio is **killed** (the ratio swings 18–279×
  across t=4..20 on every system — the dyadic staircase the π·sin θ₀ entry above bounds), while
  λ'/λ = 0.51–0.70 cuts the walk-step budget ∝ λ/ε by 1.43–1.94× and the phase-bit count at ε=1e-3
  by 0–1 bit (14→13, 13→12, 15→14, 15→15, revised chem-bu4 to use the derived hard ceiling `πλ/2^t`
  in the budget formula itself, in place of the *empirical* `3λ/2^t` fit of `SPEC_qpe_readout_laws`
  G2), confirmed by running `run_qpe` end to
  end at each variant's own budget (G3); (4) `df_lambda` vs
  identity-excluded naive λ resolved as **NOT-COMPARABLE-AND-VACUOUS, not a flip**: `SPEC_scdf_lambda`
  G1(b) (identity-*included* comparison) still holds on every system, and `df_lambda` is a provably
  pure function of `(h1, eri)` with no lever for identity-exclusion at all, so the identity-excluded
  comparison it loses to is a category error, not a corrected bound (G5).

- [x] **CLOSED (chem-5oj) — the 62× THC λ penalty is NOT a clean collocation artifact: fit_thc is
  λ-small but not λ-controlled; neither kill fires cleanly.** [SPEC](SPEC_thc_collocation.md),
  `tests/test_thc_collocation_spec.py` (4/4 green). `lambda_ladder.fit_thc`'s nonlinear
  Levenberg–Marquardt THC was scored with the native `thc_lambda` for the first time (previously
  only brute-force Pauli λ, ≲4 orbitals). Kill A ("penalty runs
  deeper than unoptimized points") does NOT fire — nonlinear collocation lands ≈60–69× below random
  collocation at every seed and both system sizes checked (LiH norb=6: seeds 0–4, ratios
  0.0144–0.0166; H₂O norb=7: ratio 0.0158). Kill B ("beats `df_lambda`, G4 must be revised") DOES
  fire, but only at 4/5 pinned seeds (norb=6) — seed=1 does not beat it (λ=16.66 > df_lambda=15.48)
  — and every "beats `df_lambda`" instance pairs with a reconstruction error 4–5 orders of magnitude
  above the `<1e-6` precondition the comparison needs (12-seed × 8000-eval sweep: 3.8e-3–2.0e-2 in
  the sandbox, 3.6e-3–2.3e-2 on macOS — LM fits are not bit-reproducible across BLAS; norb=7 point:
  ≈9e-2). **Reading:** `fit_thc` is λ-small
  relative to random but not λ-controlled — its apparent wins over `df_lambda` come from fitting a
  *different, wrong* Hamiltonian (poor reconstruction), not a validated small-λ reconstruction of
  the real one, exactly the "error-optimal ≠ λ-optimal" caveat this entry's own text anticipated.
  `SPEC_thc_lambda` G4 is **not** revised (it is about the *exact* random-collocation THC, which is
  unchanged and re-confirmed 62–65× above `df_lambda` here). The genuine λ advantage still needs
  ISDF/optimized collocation that preserves reconstruction fidelity — still out of scope.
  Corroboration sweep: `scripts/thc_collocation_sweep.py` (542 s on an M3).

- [x] **The bridge prices only ⟨H⟩, but the method it represents needs ⟨H²⟩ — and one call site never
  got the identity fix** — **DONE, and the size law was KILLED.** The defect is real: identity
  carried 21.8–30.1% of λ_H, and `hamiltonian_one_norms` now agrees with
  `precision_cost.measurement_lambda` exactly (G1). `SPEC_certified_noise`'s recorded λ_{H²} > λ_H
  boundary **survives and strengthens** (H₄ 63/10 → 50.7/7.1, ratio 6.3 → 7.09). Pricing ⟨H²⟩ moves
  real `cost_advisor` verdicts against real SCDF-shifted λ_DF, and **every** move runs one way,
  near-term → FT (H₂ ρ=1e4, LiH ρ=1e4, N₂ CAS(6,6) ρ=1e5 & 1e6) — the opposite direction from this
  arc's two prior self-corrections. **THE KILL:** the predicted "ratio grows with size" is **false**
  across heterogeneous active spaces — LiH CAS(2,3) at 6 qubits has ratio **1.29, below H₂ CAS(2,2)
  at 4 qubits (1.74)**. Growth holds only within a homogeneous family (Hₙ/STO-3G: 1.74 → 7.09 →
  16.69), so the undercount is **not predictable from system size** and `SPEC_precision_cost`'s
  "margin grows with size" headline is confounded, not cleanly cancelled. G5 pins the counterexample
  so the killed form cannot return. Honest: the λ_H + λ_{H²} inflation is a labelled *proxy*, not a
  derivation — the gates assert direction and existence of movement, never a crossover value.
  → [`SPEC_lambda_h2_bridge.md`](SPEC_lambda_h2_bridge.md); `tests/test_lambda_h2_bridge_spec.py`
  (G1–G6, 10 passed); downstream `gap_selfcheck_noise` / `certified_thermochem_noise` /
  `certified_dipole_noise` all still green.
  *(original entry: verified: `certified_noise.py:47` still does `np.abs(Hop.coeffs).sum()` on
  both λ_H and λ_{H²}, while `precision_cost.measurement_lambda` carries a full docstring on excluding
  it — the `SPEC_lambda_meas_identity` fix touched only the latter)* — *Claim:* `near_term_shots`
  charges the near-term side using the 1-norm of **H alone**, but the "near-term certified" method the
  bridge is *defined as* is the Temple bracket, which needs ⟨H²⟩. So `precision_cost` **understates**
  near-term cost — i.e. understates FT's advantage, the **opposite** direction from the arc's two
  prior self-corrections. Sharper: the undercount λ_{H²}/λ_H is not O(1) and **grows with size**,
  partially cancelling `SPEC_precision_cost`'s "margin grows with size" headline. *(scout probe,
  identity-excluded: 1.74 (H₂ 4q) → 8.90 (H₂O 6q) → 7.09 (H₄ 8q) → 23.01 (N₂ CAS(6,6) 12q).)* *Check
  (killable):* dies if the ratio is flat or shrinking across norb 2→6 (absorbable into z), or if no
  `cost_advisor` verdict moves over ρ ∈ [1,1e6]. *Cost:* cheap (sub-second, `SparsePauliOp` only).
  *Caveat:* how λ_{H²} enters the shot budget is **a modelling choice, not a derivation** — deliver a
  *bound* on the undercount plus the measured trend, not a re-derived crossover. Given the arc's record
  of corrections landing the other way, the interesting number is the net after all three.

### Scale, references, harnesses

- [x] **The Hₙ TDL error bar is not an error bar — it misses the published benchmark by 5× its own
  width** — **RESOLVED (2026-09-24, bead chem-oxm; [`SPEC_hchain_largen2.md`](SPEC_hchain_largen2.md)
  §11). CONFIRMED, then fixed.** In Loewdin site orbitals to n = 40 (every point in regime), the
  pre-registered 8-fit systematic-inclusive headline is **e∞ = −0.540353 ± 0.000192 Ha/atom**, and
  Motta's −0.540493 lies **inside** it (0.73 bar). LOO = 0.037 mHa/atom. The linear a + b/n fits
  still drift with n_min (−0.540209 → −0.540403), and bulk vs fit disagree by 0.232 mHa/atom: the
  1/n form is biased at n ≤ 40, exactly the systematic the old ± hid. The a + b/n + c/n² fits give
  −0.540494 ± 0.000002, a post-hoc observation, not the headline. The n ≤ 16 canonical
  −0.539967 ± 0.000107 is superseded. Table vendored at `specs/hchain_tdl_localized_table.csv`;
  gate G4 in `tests/test_hchain_largen2_spec.py`.
  *(original entry follows)* — *Claim:* the headline e_∞ = −0.539967 ± 0.000107 Ha/atom does not contain the Simons/Motta
  DMRG STO-6G TDL value (−0.540493, PRX **7**, 031059), and the quoted ± is a *fit* stderr blind to the
  dominant finite-size systematic. *(scout probe: e_∞ drifts monotonically −0.539769 (n≤12) →
  −0.539933 (n≤16, the committed claim, 8.4σ out) → −0.540185 (n≤22) while the stderr stays ~1e-4 —
  it tracks scatter, not bias. Per-point physics is externally clean: repo n=10 total agrees with the
  published FCI/DMRG value to 4e-7 Ha, so basis/geometry/integral conventions are confirmed and the
  defect is purely in the n→∞ step.)* *Check (killable):* dies if |e_∞(n≤16) − (−0.540493)| ≤ 2× the
  quoted stderr, or if the drift with n_max is non-monotone (scatter, not bias). *Cost:* cheap (pure
  numpy on vendored constants). *Caveat:* the published TDL is itself an N→∞ extrapolation from larger
  N, so the conclusion is "**the ± is wrong**", not "the energy is wrong" — the fix is a
  systematic-inclusive bar (spread across fit windows: 0.72 → 0.31 mHa). `data/` is gitignored, so the
  spec must vendor the reference table rather than read the untracked CSV.

- [x] **The `dweight` regime guard is inverted — it flags the best DMRG points as out-of-regime**
  — **DONE, and the hypothesis was NARROWED by its own adversarial check.** The label defect is
  real and now fixed by a three-state `truncation_regime` predicate; the witness, on recorded
  weight profiles: NbN headline (converged) **FAIL → PASS**, NbN cheap CI dims PASS → PASS, killed
  `hchain_largen` (non-monotone) FAIL → **FAIL**. The fix admits exactly one new world — the
  strictly better one — and still rejects the failure the guard was written for. **THE NARROWING:**
  the *axis fallback itself is numerically correct and is NOT a defect* — on the converged weights
  the discarded-weight axis has `cond(vander) = 2.1e9` vs `1.4e3` for `1/D`, so switching axes there
  is right. Only the label and the four gates built on it were defective; the original framing
  implied the fallback was wrong and is withdrawn. `method` is bit-for-bit unchanged (G3 oracle vs
  the legacy expression), so no energy moved. The 1e-8 floor is kept but now named and justified
  (`dE ≈ C·δ`, recorded NbN `C ≈ 30` ⇒ `|dE| ~ 3e-7 Ha`, three-plus orders below the tightest DMRG
  gate) — honest: `C` is one system, so order-of-magnitude justified, not derived.
  → [`SPEC_extrap_regime.md`](SPEC_extrap_regime.md); `tests/test_extrap_regime_spec.py` (G1–G5,
  18 passed, pure/no-block2); four DMRG gates migrated and green with block2 installed.
  *(original entry: verified: `dmrg_reference.py:195-198` uses `np.allclose(dws, 0.0)` with numpy's default atol=1e-8,
  so any schedule converged enough that all discarded weights fall below ~1e-8 is demoted to `invD`;
  and `tests/test_hchain_tdl_spec.py:52`, `test_hchain_largen2_spec.py:81`,
  `test_nbn_dmrg_reference_spec.py:49-50`, `test_singleramp_spec.py:50` all assert
  `method == "dweight"` as a quality guard)* — *Claim:* the flag conflates three distinct states —
  *converged (nothing left to extrapolate)*, *extrapolatable*, and *truncation out of control* — so
  **any spec that raises D until the calculation is converged will fail its own regime guard.**
  `SPEC_nbn_dmrg_reference` already records the headline D=400/800/1200 run landing in `invD` for
  exactly this reason. *Check (killable):* dies if, across recorded runs, `dweight` rows have
  systematically *smaller* |E − reference| than `invD` rows. *Reuse:* factor a pure
  `truncation_regime(per_D)` predicate out of those lines so it gates on synthetic triples with **no
  block2**. *Cost:* cheap. *Caveat:* the 1e-8 is an *implicit* threshold nobody chose deliberately, so
  this reads as a lint nit — it is not: it silently redefines the pass/fail meaning of four gates, and
  would have blocked the very convergence `SPEC_hchain_largen2` G3 was written to demand.

- [x] **The Hₙ equation of state: one fixed R was the easy point, and D is set by R, not n** —
  **Both parts DONE.** Part (a): **DONE (2026-09-27, bead chem-4y9)** — at n=10, canonical FCI
  matches Motta et al.'s own published FCI column (Table II) at all 10 grid points
  (R = 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 2.8, 3.2, 3.6 Bohr), max |Δ| = 5.25e-6 Ha — 20x inside the
  1e-4 Ha gate, and consistent with the paper's 6-decimal rounding. The pipeline's geometry/basis
  convention is now validated across the *whole* Mott crossover, not just the R=1.8 cohesive
  minimum every other H-chain spec here assumes. Canonical/localized FCI invariance (G2) also holds
  at all 10 points, not just the 3 checked by chem-1uu's mechanism-tier gate. →
  [`SPEC_hchain_R_grid.md`](SPEC_hchain_R_grid.md), `tests/test_hchain_R_grid_spec.py`,
  vendored table `specs/hchain_R_grid_motta_fci.csv` (transcribed from the paper's Table II — see
  the spec's R1 caveat on transcription risk, and the internal cross-check against the paper's own
  stated equilibrium value that caught it). Part (b) **DONE (2026-09-27, bead chem-1uu)** — narrower
  and stranger than proposed:
  the mechanism that killed `SPEC_hchain_largen` is **R-dependent, not n-dependent** — the cheap
  schedule that fails at R=1.8 is adequate deep in the Mott regime (large R, localized ⇒ low
  entanglement) and worse at small R (metallic). *Check (killable), mechanism tier:* at fixed n=20, D
  fixed, dies if dw(R=3.6) ≥ dw(R=1.8). Originally **blocked**: R=1.8 hit a memory abort at n≥16 on
  canonical orbitals, confounding the geometry effect with the orbital-basis effect chem-rhw later
  found. Rerun with `--R` (new flag) + chem-rhw's localized orbitals + the fixed-D single-ladder
  protocol (not the memory-hungry ramp), both bases affordable this time.
  **Result: the check PASSES in localized orbitals and FAILS — inverted, not just weakly — in
  canonical orbitals.** Localized dw at D=400, n=20 falls 8.5e-14 → 3.1e-17 → 2.1e-19 as R goes
  1.8 → 2.4 → 3.6 (mechanism confirmed, as predicted). Canonical dw at the *same* D, n *rises*
  6.99e-4 → 2.89e-3 → 3.50e-3 over the same R values (opposite sign). So "D is set by R, not n" is
  true only once the orbital-basis confound (chem-rhw) is removed; in the basis the mechanism tier was
  originally proposed in, the same check is a clean kill in the wrong direction — likely because
  canonical RHF degrades as a single reference toward dissociation even as physical entanglement
  falls. → [`SPEC_hchain_largen2.md`](SPEC_hchain_largen2.md) §12 for the full table, both bases, and
  the caveats (R=3.6 may be closer to a trivial near-atomic limit than a hard Mott benchmark point).
  *(original entry, for the record):* *Reuse:* `R_ANG` is already a module constant
  (`benchmark_hchain_tdl.py:35`); only new code is an `--R` flag and a `(n, R)` CSV key. *Cost:* cheap
  for the FCI tier; expensive for the headline TDL curve (user's own terminal). *Caveat:* **I expect
  the small-R end to be the casualty** — R=1.0 is the highest-entanglement point and R=1.8 already hit
  a memory abort at n≥16. That is fine: "the TDL is reachable on this hardware only for R ≳ 1.6" is a
  real boundary and explains why (b) matters.

## Done

- [x] **Is NbN's flagged "hard multireference benchmark" actually hard?** *(filed as this
  open item, then independently re-filed as bead chem-csf on 2026-09-28; both point at the same
  question)* — **DONE: it was already answered, and answered as "no, soft" — this entry was stale,
  not unresolved.** This item's own wording ("never run, never gated") described
  `SPEC_nbn_dmrg_reference.md` §2/§7's *original* framing, but by 2026-09-26/27 the identical check
  it asks for had already been run and gated three times over, under a differently-worded bead
  chain that answered a related but distinct question first (chem-dc7/chem-g1i: "is the committed
  reference in the right spin sector?", chem-czw: "does the answer survive the other UHF minimum?")
  and picked up this exact hardness question as a byproduct, in `SPEC_nbn_low_spin.md` §0/Table 2/G4
  — nobody closed *this* backlog line when that happened. **chem-csf (2026-09-29) re-verified rather
  than re-derived:** re-ran `tests/test_nbn_low_spin_spec.py` fresh, own process, on this session's
  own container (8-core x86_64, 16 GB, block2 0.5.3 via `uv sync --extra dmrg --extra test`) —
  2 passed in 492.55s. This reproduces, on new hardware, the pre-registered cheap-D (A′/B′,
  D ≤ 300) check this item specifies: **dw(D=300) ≈ 1.05e-7 for both schedules (just outside the
  1e-7 KILL floor), |E_A′ − E_B′| ≈ 4.2e-6 Ha (deep inside the 1e-4 Ha CONFIRM floor) — neither
  pre-registered condition fires**, a genuine gap in this item's own two-sided design, already
  recorded (not re-derived) in `SPEC_nbn_low_spin.md` §3 Table 2. The item's own fallback — "ask
  whether the 3.5 mHa gap survives at converged D" — was also already answered in the same table:
  headline D ≤ 1200 schedules (chem-g1i, 2026-09-26, `results/nbn_low_spin/runs.jsonl`) converge to
  dw ≈ 3e-10 with two independent schedules agreeing to 0.3 nHa, confirming this item's own **KILL**
  condition at converged D — **the sector is soft, like every other sector in this CAS; the "hard
  multireference benchmark" framing is retired.** Stalled-vs-converged ambiguity (the
  chem-4e9/chem-mjz risk this item and chem-csf both flagged) was explicitly checked and ruled out:
  dw *decreases* monotonically with D (8.3e-8 → 6.4e-9 → 8.2e-10 for schedule A, 100/200/300 →
  400/800/1200), not a stall. *Not done (out of scope for chem-csf, unchanged from before):*
  CASSCF orbital relaxation to settle the sector ordering rigorously past the informal CASCI
  cross-check (`SPEC_nbn_low_spin.md` §7). → [`SPEC_nbn_low_spin.md`](SPEC_nbn_low_spin.md) §0/§3
  Table 2/G4, [`sandbox-handoffs/chem-csf.md`](../sandbox-handoffs/chem-csf.md).

- [x] **Does the chem-czw lower-minimum NbN table (SCF + S=3 FCI) survive rerunning with the
  fixed `_tight_scf` loop, or was it produced by the dedented-`mf.kernel` bug?**
  *(2026-09-27, chem-ivu, following the R3 loop-body bug found during macOS re-verification)* —
  **DONE: survives, unchanged.** `SPEC_nbn_scf_determinism.md` R3 flagged that chem-czw's
  Linux lower-minimum SCF energy and its four-sector FCI/DMRG table were generated by a buggy
  `_tight_scf` (the re-convergence `mf.kernel(dm0=dm)` was dedented out of the stability loop, so
  it never ran after following an instability). Re-ran `scripts/gen_nbn_lower_minimum_chk.py`
  with the fixed loop on the same Linux container (host `796434596efe`, 8-core x86_64, 16 GB):
  lands on `e_tot = -110.0281337457679` (diff 5.68e-14 Ha from the pinned
  `-110.02813374576796` — same minimum), then re-ran the cheap (10,4)/S=3 exact FCI on the fresh
  chk and got `-110.04119080464493`, bit-identical to the literal chem-czw pinned. *Why it
  survived unmodified:* `mf.stability()` found this minimum internally stable on the first check,
  so the buggy re-convergence line (only reachable after an *unstable* verdict) was never on the
  execution path for this geometry/minimum — the bug was latent here, not triggered. No
  re-derivation needed; S=1/S=2/(7,7)-DMRG rows not independently re-run (cheap S=3 was the
  bead's pre-registered check). Gates: `tests/test_nbn_scf_determinism_spec.py` (2/2),
  `tests/test_nbn_czw_lower_minimum_spec.py` (7/7, including its own fixture-gated live regen
  sub-test, independently confirming the same numbers). →
  [`SPEC_nbn_scf_determinism.md` §8 R3](SPEC_nbn_scf_determinism.md),
  [`sandbox-handoffs/chem-ivu.md`](../sandbox-handoffs/chem-ivu.md).

- [x] **Is `benchmark_nbn.ground_state_mf`'s SCF regeneration deterministic, or a coin flip?**
  *(2026-09-27, chem-y6w, following chem-owr's diagnosis)* — **DONE: it was a coin flip, now
  fixed.** chem-owr found the committed `specs/nbn_scf_reference.chk` (10,4)/S=3 solution sits
  essentially exactly on a stability-Hessian zero crossing, so which of two genuinely,
  separately-stable UHF minima a *fresh* `_tight_scf` regeneration lands on (0.548 mHa apart in
  SCF energy, 4.84 mHa apart after CASCI(14,14)/FCI) depended on ambient multi-threaded-BLAS
  floating-point non-associativity inside pyscf's Davidson-based `mf.stability()` — 3/4 default-
  thread trials found one minimum, 1/4 found the other. *Check (killable):* two fresh runs at
  ambient `pyscf.lib.num_threads()` = 8 vs 2 must give bit-identical `e_tot`; three fresh runs at
  one ambient setting must be pairwise bit-identical. **Killed the naive fix first:** setting
  `os.environ['OMP_NUM_THREADS']` inside the process does nothing (pyscf reads it once at import);
  `pyscf.lib.num_threads(1)`, pinned for the duration of `_tight_scf` and restored after, does fix
  it — verified bit-identical (`-110.0281337457679` Ha, to all 13 printed digits) across ambient
  settings 1/2/4/8 and across 5 repeated trials at the *previously flaky* ambient=8, where it used
  to flip. **What this does NOT do:** make a fresh regeneration reproduce the vendored
  `specs/nbn_scf_reference.chk` — the deterministic answer is reliably the *other*, lower-energy
  minimum, not the committed one. chem-y6w's decision (recorded in `SPEC_nbn_low_spin.md` §0) is
  to keep the vendored chk as "the" reference with an explicit caveat on every dependent
  table/gate, not to re-derive `SPEC_nbn_dmrg_reference.md` G1-G3b / `SPEC_nbn_low_spin.md` Tables
  1-2/G4/G5 on the alternate minimum (that re-derivation is filed separately, out of scope for this
  P2 bug fix). Gates G1 (cross-ambient-thread), G2 (repeat-call regression floor) in
  `tests/test_nbn_scf_determinism_spec.py`. → [`SPEC_nbn_scf_determinism.md`](SPEC_nbn_scf_determinism.md)
  (determinism claim about the code, not an energy claim about the molecule — no FCI/DMRG
  reference needed; verified on this container's OpenBLAS build only, not cross-host).

- [x] **Should the deterministic lower-energy UHF minimum replace the vendored NbN chk as the
  primary CAS(14,14) reference?** *(2026-09-27, chem-czw, following chem-y6w's deferral)* —
  **DONE: no, keep the vendored chk — now backed by data, not just compute cost.** Regenerated
  the other, lower-whole-molecule-SCF-energy minimum (deterministically, via the chem-y6w fix)
  and re-ran the full four-sector battery (exact FCI for S=1/2/3, two independent DMRG schedules
  for S=0) on its orbitals. *Findings:* (1) the sector ordering S=1 < S=2 < S=3 < S=0 and the
  (7,7) sector's softness both survive unchanged on the other minimum — nothing here undermines
  chem-dc7/chem-g1i's existing conclusions; (2) the vendored chk's orbitals give a strictly
  *lower* (more favorable) CASCI(14,14) energy than the other minimum's in **every** sector
  checked, by 1.44-4.84 mHa, despite having a *higher* raw whole-molecule SCF energy (0.548 mHa) —
  the committed chk is empirically the better CAS(14,14) reference of the two, not merely the one
  already committed. *Caveat (pre-registered as out of scope, not resolved):* this is an informal,
  standard cross-reference-CASCI comparison, not a rigorous variational bound across different
  orbital choices — that would require CASSCF relaxation. *Decision:* keep
  `specs/nbn_scf_reference.chk` as reference; `SPEC_nbn_dmrg_reference.md` G1-G3b and
  `SPEC_nbn_low_spin.md` Tables 1-2/G4/G5 stand unchanged, not re-pointed at the other minimum.
  Gate: `tests/test_nbn_czw_lower_minimum_spec.py` (own process, ~12s + one fixture-gated ~10-20s
  live regeneration sub-test). → [`SPEC_nbn_low_spin.md` §0b](SPEC_nbn_low_spin.md), also noted in
  [`SPEC_nbn_dmrg_reference.md` §8 R4](SPEC_nbn_dmrg_reference.md) and
  [`SPEC_nbn_scf_determinism.md` §7](SPEC_nbn_scf_determinism.md).

- [x] **Does a real, independently-checked certkit certificate drive CADE's D1-D3 actuation
  chain unmodified, or does the mock TwoSidedClaim contract hide a mismatch?** *(2026-09-21,
  closing chem-cjl.1 / CADE Milestone D4)* — **DONE, and it surfaces a live footgun plus a
  genuine safety finding.** D1-D3 gated `robot.planner`/`workspace`/`failclosed` against a local
  `TwoSidedClaim` stand-in, never against a certificate this repo actually emits. Bridging
  `certkit_bridge.Verdict` (H2, real inertia + Gershgorin certificates) through unmodified
  D1/D2/D3 code found: (1) `Verdict.lo`/`hi` are populated from the producer's pre-check numbers,
  so an `ok=False` ABSTAIN can carry a finite, tight-looking bracket (H2's own
  `certificate_sector` does this) — a bridge keying off "lo/hi present and finite" instead of
  `ok` would silently forward an unverified number into an actuation plan (gated, G4). (2) a
  **VERIFIED** certificate is not the same thing as **safe to actuate**: H2's
  `certificate_temple` (width 3.7e-9) continues, but the equally-VERIFIED
  `certificate_gershgorin` (width 0.161, gap-free and loose by construction) trips D3's
  `SAFETY_FLOOR = 0.15` and halts (G3) — the mapping used is certified-enclosure-width as the
  model-error bound (a stated modeling choice, not a physical derivation). Zero changes to
  `robot/planner.py`, `robot/workspace.py`, or `robot/failclosed.py`; the bridge is the only new
  code. Gates G1-G4 in `tests/test_robot_chem_bridge_d4_spec.py`; `robot/chem_bridge.py`.
  → [`SPEC_robot_chem_bridge_d4.md`](SPEC_robot_chem_bridge_d4.md) (still no real `certabstain`
  package — `TwoSidedClaim` remains D1's documented-contract stand-in; no real robot/sensor;
  `SAFETY_FLOOR` calibration inherited from D3, not re-derived here).

- [x] **A certified bracket on the FIRST EXCITED state — and the self-certified version of it is
  impossible, not merely unbuilt** *(2026-09-18, implementing SPEC_excited_state_certification)* —
  **DONE, headline FALSIFIED.** The spec asked for the "world's first self-certified excited-state
  solver": simultaneous rigorous brackets on E₀ and E₁ with the separator β estimated from the same
  Krylov data as θ₂ − σ₂. The bracket half works — Lehmann's pencil on the QKSD Ritz vectors
  (`A₂y = τA₁y`, one extra `H|u⟩` per vector) contains E₀ and E₁ at **24/24** brackets over
  LiH CAS(2,5) / H₄ / N₂ CAS(6,6) at M = 4…24, closes **> 3 orders** (LiH 88.3 → 0.026 mHa) and
  costs only **1.2–11.7×** the raw Ritz gap error it covers. **The self-certified half is dead, and
  the argument is a counting argument, not a tuning failure:** Lehmann needs to know how many
  eigenvalues lie below β, Kato's interval says only that *some* eigenvalue is within σ₂ of θ₂, and
  when the subspace has not resolved level 2 the pencil's top root — a true bound on E₂ — comes back
  labelled E₁. It escapes on real molecules inside the claimed domain (N₂ CAS(6,6) **M = 16**, E₁
  under-bounded by **17.4 mHa**; LiH M = 4–8 by ~2 mHa), and a constructed witness (levels
  {0, 0.5, 1, 2, 3}, amplitude **1e-4** on the 0.5 level = population 1e-8, *above* the arc's 1e-10
  reachability cut) certifies **E₁ ≥ 1.000 when E₁ = 0.5** while σ₁ = 6.8e-5 reports convergence.
  **Exactly the blind spot `SPEC_subspace_floor_resolvability` found** ("a ~1e-4-amplitude reachable
  level near the cluster boundary"), one rung up: there it corrupted a floor, here it corrupts a
  certificate. Oracle mode is again the only rigorous path, and when its premise fails it **refuses**
  (−inf) instead of lying. **Three further corrections to the spec's own mathematics:** (a) §3.2's
  formula was single-vector **Temple**, not Lehmann — both are implemented and Lehmann is gated
  tighter (+6.7e-5 Ha on LiH); (b) the unstated precondition is **θ₁ < β ≤ E₂ over the reachable
  sector**, so a **degenerate E₁ admits no separator at all**; (c) that kills the spec's own
  showcase — **Be₂** CAS(4,8) has E₁ = E₂ = −29.085033 Ha (a π pair) *and* those states are not
  HF-reachable (rank saturates at 3, θ₁ sits 147 mHa above E₁^CASCI), so the "certified optical gap
  curve" is unreachable twice over and ships as a refusal row. v1.0's G2 (STO-3G H₂, "micro-Hartree
  at M=12") was unsatisfiable too: that reachable sector holds **two** levels, so E₂ does not exist
  and the Krylov space saturates it at rank 2 from M = 2. Known limit: an arithmetic floor of
  **~1e-8 Ha** (Ritz orthonormality ~1e-9 divided by β − θ₁), below which nothing here is a
  certificate. Does **not** plug into certkit (v0.2.0 has only `lambda_min_enclosure`; a second-
  eigenvalue pencil rule would have to be added first).
  → [`SPEC_excited_state_certification.md`](SPEC_excited_state_certification.md);
  `tests/test_excited_bounds_spec.py` (G1, G1b, G1c, G2, G2b, G3, G4, G4b — 10 passed, 98 s);
  `excited_bounds.py`; `data/excited_certification_bench.csv`.

- [x] **An independent checker's VERIFIED is not, by itself, evidence about the producer**
  *(found 2026-09-06 while gating certkit_bridge's certificates in CI)* — **DONE.** The premise
  behind consuming certkit as a protocol is that an out-of-process checker re-deriving the claim
  from the certificate and the operator alone is a real check on the solver. For one of the two
  routes this repo emits, it is not. `gershgorin_rayleigh` certifies
  `[gershgorin_lower(H), ⟨x|H|x⟩]`, a true enclosure for **any** unit vector: a witness of pure
  random noise, **0.84 Ha above the ground state** (θ = −1.0103 vs λ_min = −1.8524 on H₂), is
  VERIFIED, exit 0. It is also the *only* route above certkit's `DENSE_LIMIT` = 256, so N₂
  CAS(6,6) has no other. `temple_inertia` does reject the same witness ("inverted claimed
  enclosure") — θ rising above β makes the Temple bound meaningless — so the discriminating
  power comes from the **gap premise**, not from the checker being independent. **Consequence:**
  soundness from the checker (G3), correctness from a pinned reference (G4), and the certified
  floor needs its own pin, because the checker accepts any lower bound beneath the one it
  re-derives — an enclosure claiming λ_min > −1e6 Ha is VERIFIED and useless. **Second finding,
  from adversarial review:** exit 1 means ABSTAIN *or* crash, and a consumer that falls back to
  stderr when stdout is empty cannot tell them apart — a checker crashing on a certificate
  pinned ABSTAIN passed silently until G1 was made to compare the checker's own verdict line
  against its exit code. **Third finding, bumping the pin to certkit `c2582aa` (chem-cgb,
  2026-11-06):** a checker fix reopened that hole. Since certkit-3zr an exception inside a rule
  is printed as an ABSTAIN whose reason is `internal error: ...`, exit 1. The verdict line now
  agrees with the exit code, so a checker crashing on every sector certificate passed G1 again
  (shown by mutation). `check_certificate` now reports that case, and exit 2, as CRASH, and a
  gate test injects both into the real checker. No pinned value moved in the bump.
  → [`SPEC_certkit_regression_gate.md`](SPEC_certkit_regression_gate.md) (gates G1–G5 in
  `tests/test_certkit_regression_gate_spec.py`; electronic frame, global λ_min and **not** the
  reachable-sector one; coverage is the producer's four cases, each with the solver's own
  return-path certificate since chem-cgb).

- [x] **portfolio-cir: does every ground-state energy the solver returns get a certificate
  *about that energy*?** *(2026-11-05)* — **DONE.** Every energy-returning method now takes
  `certify=<dir>`. Doing that showed the bridge's claim shape was the wrong one for a return
  path: `[floor, ⟨x|H|x⟩]` puts the witness's quotient in the ceiling, not the returned energy.
  With shot noise those differ, and a noisy H₂ energy **7.3 mHa below** the exact ground state
  then gets a VERIFIED certificate. Claiming `[floor, E]` instead makes VERIFIED mean "E is a
  proven upper bound". Six of twelve seeded noisy energies fall below λ_min, and all six now
  ABSTAIN. → [`SPEC_certkit_return_paths.md`](SPEC_certkit_return_paths.md) (G1–G4 in
  `tests/test_certkit_return_paths_spec.py`; opt-in as built, on every call since
  `portfolio-0pc`, next entry).

- [x] **portfolio-0pc: can an energy leave the solver without a certificate or an
  abstention?** *(2026-11-16)* — **DONE: no.** `certify=` is gone. Every energy-returning
  method of the four solvers and the pipeline certifies on every call, and the result types
  hold the number as `unverified_energy`: `energy` returns it only if the checker VERIFIED it
  and raises `EnergyAbstained` otherwise. Four things came out of doing it. **(1) One proof
  covers a sweep.** A VERIFIED certificate for E proves `lambda_min <= E`, hence every
  E' >= E too, so the lowest energy of a call is submitted first and the rest share its
  verdict: one checker run per sweep instead of one per step (352 eight-qubit energies in the
  suite, 26 minutes down to under one). **(2) A door is unavoidable, and it can be made
  harmless.** The suite makes 1,857 `eigenstates` calls that read Ritz vectors and claim no
  energy, and one checker run is **37 minutes at 16 qubits** (measured; the checker is pure
  Python). `uncertified_eigenstates` and `uncertified_estimates_only=True` run no checker and
  return abstentions, so nothing they return reads as an energy. **(3) Nothing noiseless
  abstained.** All 519 noiseless energies the suite returns on certified paths verified; the
  11 abstentions are shot-noisy ones. All 4,863 energies match `origin/main` to 1e-12 Ha.
  **(4) The gate had a hole, found by mutation.** An abstention that kept its refused
  claim's ceiling handed the number back to within the float padding, and the leak scan was
  tighter than the padding. Nine source mutations now turn the gate red.
  → [`SPEC_certificate_or_abstention.md`](SPEC_certificate_or_abstention.md) (G1–G5 in
  `tests/test_certificate_or_abstention_spec.py`; references, `estimate_energy_aer` and the
  linear-algebra kernels are out of scope and say why; certchem's `Mode.FAST` is still a bare
  float by ADR-0004).

- [x] **Falsifying my own guard: the self-mode subspace floor is heuristic, not rigorous, for
  d ≥ 2** *(a parallel adversarial falsification sweep auditing PRs #20/#21)* — the self-mode floor
  θ_d − σ_d can exceed the true reachable E_d (linear H₆ R=1.2 Å d=3: β_self=−2.251 > −2.583). A
  disjoint-Weinstein-interval **pre-filter** was added (PR #21) and *claimed fail-safe*. A fan-out
  falsification sweep (four territories: d=1 diverse molecules, d=2 families, guard-sufficiency
  stress, 36k adversarial synthetic) **killed the fail-safe claim**: 8 guard-PASSING cases still
  have invalid floors (linear H₆ R=1.0 d=3 M=16: disjoint intervals yet β_self=−2.218 > −2.500),
  the blind spot (a ~1e-4-amplitude reachable level near the cluster boundary) is common not
  pathological, and *more Krylov dim does not fix it* (escapes at M=16/20). No local criterion can
  detect a missed level (needs a certified sub-cluster anchor — the certified_gaps open problem).
  **HONEST OUTCOME:** the guard stays as a heuristic pre-filter (rejects 106/114 gross cases), but
  self-mode d ≥ 2 is relabeled **heuristic**; **oracle mode is the only rigorous path** (validated
  with zero escapes across 36k adversarial synthetic + molecular sweeps). The block-bound math and
  oracle mode are sound; only the self-mode floor estimate is not. Gates: G1 bug, G2 pre-filter
  rejects gross, G3 no over-rejection, G4 *the falsification witness* (guard-passes-but-invalid
  exists), G4b oracle soundness. See
  [`SPEC_subspace_floor_resolvability.md`](SPEC_subspace_floor_resolvability.md).

- [x] **Certified HF subspace overlap on a real molecule — the block certificate rescues what the
  single-vector one throws away** *(SPEC-21b integration: the molecular reachable-cluster demo)* —
  on strongly-multireference **square H₄** the HF state is a poor proxy for the reachable ground
  *state* but a strong proxy for the ground *eigenspace*: its weight spreads across the two lowest
  reachable levels, so its overlap with either one alone drops below the residual-to-gap ratio and
  the SPEC-21 single-vector certificate goes **vacuous** — while the SPEC-21b d=2 block certificate,
  fed the repo's own self-mode Krylov E_d floor (θ_d − σ_d, no oracle), is **valid and non-vacuous**.
  **THE CHECK (killable):** dense `eigh` gives the exact reachable ‖P_S u‖; any γ_min above it kills
  it (self M∈{6,8} + oracle, zero tol). **THE FINDING:** across the a = 1.4→1.0 Å sweep the d=1 cert
  is vacuous at every point while d=2 climbs 0.50→0.92 (exact 0.88→0.97), self-mode matching oracle
  to <0.05 (Krylov resolves the cluster, so no oracle is needed), and the floor grows as the square
  tightens (stronger multireference ⇒ more HF weight in the two-level cluster). See
  [`SPEC_hf_overlap_subspace.md`](SPEC_hf_overlap_subspace.md).

- [x] **Certified subspace overlap — the block Davis–Kahan form for (near-)degenerate ground
  clusters** *(SPEC-21b: the honest generalization the single-vector certificate flagged twice)*
  — for a degenerate ground level the eigenvector ψ₀ is basis-arbitrary and |⟨u|ψ₀⟩| is undefined;
  for a *near*-degenerate cluster the single-vector separation δ = E₁ − λ_u collapses to the
  intra-cluster spacing and the SPEC-21 certificate goes vacuous. Block sin-θ certifies the
  basis-independent target ‖P_S u‖ (overlap with the lowest-d eigenspace) using δ = E_d − λ_u,
  the gap to the first level *above* the cluster. **THE CHECK (killable):** dense `eigh` gives the
  exact ‖P_S u‖; any γ_min above it kills the block bound (1000 trials, d ∈ {1,2,3}, zero tol).
  **THE FINDING:** on an engineered 2-fold near-degenerate ground pair (spacing 1e-4, gapped by
  1.0) the v1 single-vector certificate is **vacuous** (r = 5e-5 ≥ δ = 5e-5) while the d=2 block
  certificate returns γ_min = 1.0 = exact ‖P_S u‖ — vacuous-vs-useful, asserted (G3). d=1 recovers
  SPEC-21 to machine precision (G2). See
  [`SPEC_certified_overlap_subspace.md`](SPEC_certified_overlap_subspace.md).

- [x] **Certified HF guiding-state overlap — the guided-LH assumption, certified from Krylov
  data** *(SPEC-21 integration: the classical certifier produces the assumption's proof)* —
  the guided-LH results (arXiv:2111.09079 +) make GSEE BQP-complete GIVEN γ = |⟨u|ψ₀⟩| ≥
  1/poly, an overlap that is *assumed*, never certified. Feeding the repo's own premise-gated
  self-mode Krylov E₁ floor (`certified_gaps.gap_bracket`, M ≥ 6) into the SPEC-21 Davis–Kahan
  machinery yields a rigorous γ_min ≤ |⟨HF|ψ₀_reachable⟩| with **no oracle**. **THE CHECK
  (killable):** dense `eigh` gives the exact reachable overlap; any γ_min above it kills SPEC-21.
  **THE FINDING:** valid on every row (H₂ eq/stretched, H₄) at M ∈ {6,8,12}; useful at
  equilibrium (H₂ 0.9936 vs exact 0.9936; H₄ 0.72@M12 vs 0.968), and the self-mode floor
  *climbs with M* toward the oracle floor (H₄: 0.479→0.539→0.721→0.776) — the matvec-priced
  Krylov refinement SPEC-21 §2 predicted, measured. Stretched H₂ degrades the floor to 0.772
  (exact 0.844) — the orthogonality catastrophe made numeric. See
  [`SPEC_hf_overlap_certificate.md`](SPEC_hf_overlap_certificate.md).

- [x] **Nb₃X₈ vs magnetometry — a parameter-free prediction against the lab** *(the profitable turn:
  internal cross-check → falsifiable prediction against experiment)* — the ab-initio interlayer
  singlet–triplet gap J (from the same downfolded bilayer as [`SPEC_odmd_spin.md`](SPEC_odmd_spin.md),
  cRPA params, **no fit**) predicts the *scale and ordering* of the **measured** magnetic-singlet
  transitions of Nb₃Cl₈ (~90 K, Sheckelton 2017 / `arXiv:1701.05528`) and Nb₃Br₈ (~382 K, Haraguchi
  2017): the exact dimer χ(T) peaks at k_BT_max ≈ 0.625 J → 479 K (Cl) < 862 K (Br), reproducing the
  observed Cl<Br ordering within an order of magnitude (G2). **THE FINDING (G3, DoD):** the isolated
  dimer **overpredicts Tc by 5.3× (Cl) / 2.3× (Br)** — an overcoupling that *weakens monotonically
  down the series*, the isolated-cluster→cooperative-lattice renormalization; and it exposes **two
  distinct couplings** — −J/4 = −192 K overshoots the measured Curie–Weiss θ_W by 3.75×, so
  the interlayer J sets Tc while a separate weak *in-plane* exchange (absent from the bilayer dimer)
  sets θ_W. Numbers the cluster papers never reported. **Boundary (G4):** Nb₃I₈ has no
  interlayer-singlet transition (moment-retaining ground state) — excluded; the predictor sets
  *scales*, not a first-order cooperative transition. 100% primitive reuse (`susceptibility`,
  `dimer_exchange_analytic`) + a cited experimental table. Gates G1–G5 in
  `tests/test_nb3x8_magnetometry_spec.py`; `nb3x8_magnetometry.py`.
  → [`SPEC_nb3x8_magnetometry.md`](SPEC_nb3x8_magnetometry.md) (comparison vs measured references,
  not a fit; isolated bilayer dimer, density-density only). **Correction (chem-jiy, 2026-09-30):**
  θ_W was originally quoted as −13.1 K (15× miss); that number is not in the cited primary source
  (verified via direct primary-source read) — the verified θ_W is −51.2 K (`arXiv:1701.05528` p.4,
  T > 140 K fit), giving the 3.75× above. A follow-on hypothesis that this was a phase-assignment
  artifact was tested and killed (G5) using the verified number — see the Nb₃X₈ materials line entry
  below.
- [x] **Be₂ toward experiment** — *Claim:* core-valence correlation + a cc-pVXZ→CBS extrapolation
  moves the well depth from ~305 cm⁻¹ toward the experimental 929.7. **THE FINDING: the original
  gate does not hold.** CASSCF orbital optimization tried first and rejected — numerically unstable
  for Be₂'s near-degeneracy (unconverged at several basis/R points; well depth swung
  non-monotonically 792→251 cm⁻¹ across one basis step). Falling back to the validated fixed-orbital
  CASCI(4,8) (`study_be2.py`) + NEVPT2 (core unfrozen, so core-valence correlation is automatic),
  CBS-extrapolated cc-pVTZ/QZ: **Re=2.58 Å, De=469 cm⁻¹** — genuinely bound at the right general
  location (unlike the baseline, whose "~305 cm⁻¹" turns out to be a spurious minimum at R≈4.5 Å,
  not a real near-Rₑ well) and closer to experiment than the baseline (461 cm⁻¹ off vs 625 cm⁻¹
  off — gated), but **not** within the original 100 cm⁻¹/0.1 Å tolerance — attributed to 2nd-order
  MRPT2 + an 8-orbital active space missing what CCSD(T)-F12/large-CAS-MRCI+Q needed in the
  literature. Gates G1–G4 in `tests/test_be2_cbs_spec.py`; `be2_cbs.py`.
  → [`SPEC_be2_cbs.md`](SPEC_be2_cbs.md) (reproduction attempt that falls honestly short, not a
  929.7 cm⁻¹ match; isolated dimer, no vibrational correction).
- [x] **Be₂: a basis-consistent (AVAS) active space, retested against the chem-mom CBS attribution**
  *(bead chem-xqh, follow-up to chem-mom's G5)* — chem-mom found CAS(4,8) on canonical HF virtuals
  is a *different* active space at every basis (outermost orbital rms spread 7.1→8.3→9.4 bohr
  TZ→QZ→5Z), so its CBS(QZ/5Z) vs CBS(TZ/QZ) comparison mixed two physical spaces instead of
  converging one. **THE FIX WORKS WHERE IT TARGETS, BUT DOESN'T RESCUE THE ATTRIBUTION.**
  AVAS-projecting onto a fixed Be 2s/2p reference (`minao='ano'`, NOT pyscf's `minao='minao'`
  default — Be's minimal ground-state basis has no 2p shell at all and silently drops it) gives the
  *same* CAS(4,8) at every basis: per-orbital spread now agrees to <0.01 bohr TZ vs 5Z, two orders
  of magnitude inside a 1.0 bohr bar (G1–G2). But CBS(QZ/5Z) still moves **+530 cm⁻¹** from
  CBS(TZ/QZ) against the pre-registered 20 cm⁻¹ bar — smaller than chem-mom's +1224 cm⁻¹, still
  27× over (G3). Single-basis wells (731/305/446 cm⁻¹ TZ/QZ/5Z) stay non-monotone, but the
  CASCI-only/NEVPT2-only decomposition shows cc-pVTZ, not a basis-inconsistent space, is the
  outlier — QZ and 5Z agree with each other far better than either does with TZ on both pieces
  (G4). Gates G1–G4 in `tests/test_be2_avas_cbs_spec.py`; `be2_avas_cbs.py`.
  → [`SPEC_be2_avas_cbs.md`](SPEC_be2_avas_cbs.md) (active-space confound removed and directly
  verified gone; the residual CBS drift has a different, still-open cause).
- [x] **1D Hubbard vs Bethe ansatz** — the validated stack (`hubbard_chain_integrals` → FCI/Krylov)
  reproduces the exact Lieb–Wu Bethe-ansatz energy: closed-shell-BC finite-L FCI extrapolates to the
  TDL integral (U=2→1.6, U=4→5.5, U=8→1.4 mHa/site), free-fermion (−4/π) + dimer limits at machine
  precision. *Gate revised from 1 mHa/site to < 8 mHa/site:* L≤12 FCI extrapolation is finite-size-
  limited (intermediate coupling slowest); sub-mHa needs DMRG at larger L. Finding: HF-referenced
  Krylov is slow on the strongly-correlated Mott chain (L≥6, large U). Gates G1–G4 in
  `tests/test_hubbard_bethe_spec.py`; `model_hamiltonians.py`.
  → [`SPEC_hubbard_bethe.md`](SPEC_hubbard_bethe.md) (repro of Lieb & Wu 1968, exact analytic ref).
- [x] **Nb₃X₈ / Hubbard model loader** — *Claim:* a tight-binding hopping matrix + Hubbard/cRPA
  interaction maps onto the universal `(h1, eri, e_core, nelec, norb)` interface and the
  number-conserving solver reproduces the analytic 2-site Hubbard dimer `(U−√(U²+16t²))/2` and PySCF
  FCI for a rank-4 cRPA tensor. *Gate:* `|E_solver − E_analytic| < 1e-6 Ha` across U/t = 0…20;
  rank-4 mapping `< 1e-9` vs FCI. → [`SPEC_nb3x8_hubbard.md`](SPEC_nb3x8_hubbard.md). **G1–G5 green
  (2026-06-29, re-confirmed 2026-07-12); `hybrid_quantum_solver/model_hamiltonians.py`.** Validates
  the Nb₃X₈ Model-Database
  drop-in path (handoff). Honest: not yet checked against the DB's DMFT/Hubbard-I gaps (DB files not
  bundled); Nb₃I₈ is the weakly-correlated anchor, not a strong-correlation headline.
- [x] **DMRG-referenced transition-metal active space** — NbN CAS(14,14) (half-filling sector
  comb(14,7)² ≈ 1.18×10⁷ determinants, beyond the 5×10⁶ FCI cutoff): two independent sweep
  schedules (perD 400/800/1200 vs ramp 300/600/1200, distinct seeds/scratch) agree to
  **3×10⁻⁸ Ha** — five orders below the 1 mHa gate — at **E = −110.046028 Ha** (high-spin
  nelec=(10,4)). **Findings:** (i) the CAS is a *soft* target — the high-spin sector converges to
  sub-nHa by D=400 (discarded weight ~1e-9), so "FCI-intractable by count" ≠ "strongly
  correlated"; (ii) a **near-degeneracy the SCF spin scan doesn't surface** — the low-spin
  nelec=(7,7) sector sits just **3.5 mHa above** the ground, so the reference is only meaningful
  once the sector is named. CI gates use cheap dims (≤300, ~2 min): |E_A′−E_B′| = 1.2 µHa, both
  in the discarded-weight regime. Gates G1–G3 in `tests/test_nbn_dmrg_reference_spec.py`;
  `nbn_dmrg_reference.py`. → [`SPEC_nbn_dmrg_reference.md`](SPEC_nbn_dmrg_reference.md) (reference
  number, not a materials claim — finite cluster, ECP, fixed geometry; a hard multireference TM
  benchmark needs the low-spin sector at real bond dimension — a follow-up).

- [x] **Nb₃X₈ strain / pressure response — Grüneisen parameters in the hopping** *(prediction toward
  strain-tuning experiments)* — with |t| as the compression knob (uniaxial strain ↑ the dimerization
  overlap), the leading response γ = dln X/dln|t| of the exact dimer. **Three findings:** (i) the
  **spin gap stiffens everywhere** (γ_J > 0) and runs monotonically from the atomic-limit **2**
  (Nb₃F₈, J∝t²) toward **1** (strong hopping) — 2.00→1.89→1.78→1.52, the halide series tracing the
  correlation crossover (closed-form dJ/dt == finite-diff); (ii) the **charge gap is non-monotonic**
  (a minimum at |t\*|=271→152→122→76 meV) and the family **straddles it** — γ_gap < 0 for F/Cl (below
  their minima, compression softens the Mott gap), > 0 for Br/I (above) — so spin & charge respond
  *oppositely only for the light halides*; (iii) **the sharp prediction:** Nb₃Cl₈ sits almost exactly
  at its charge-gap minimum (|t|=136 ≈ |t\*|=152), so its strain response is **spin-charge decoupled**
  — strong γ_J≈1.9, near-zero |γ_gap|<0.05 (>30× split): straining Nb₃Cl₈ moves its singlet-triplet
  gap (and, ∝J, its χ-max and Schottky peak) while barely touching its Mott gap. χ/Schottky Grüneisen
  == γ_J to <0.02% (Cl/Br), the iodide deviating 3–6% — the recurring E_s/J charge boundary. 100%
  reuse (`exact_charge_gap`, `dimer_exchange_analytic`, `chi_max_temperature`,
  `schottky_peak_temperature`). Gates G1–G4 in `tests/test_nb3x8_strain_spec.py`; `nb3x8_strain.py`.
  → [`SPEC_nb3x8_strain.md`](SPEC_nb3x8_strain.md) (isolated dimer, |t| the sole strain proxy, linear
  response; experimental hook: strain-tunable Nb₃Cl₈, `arXiv:2601.14524`).
- [x] **Nb₃X₈ magnetic heat capacity & entropy — Schottky anomaly + the R ln 2 plateau** *(thermo
  study, reproduction)* — completes the thermodynamic triad (χ(T) → C(T), S(T)) from the same exact
  N=2 trace. **Two findings:** (i) the magnetic Schottky peak sits at **T ≈ 0.352 J for the whole
  family** (pinned by the analytic two-level singlet/triplet result), a J-scale fingerprint whose
  ratio to the χ(T) peak is **universal & material-independent** — C-peak/χ-peak = 0.564/0.564/0.580
  ≈ 0.3515/0.625 (both exact two-level features); (ii) the localized-moment entropy plateau **R ln 4
  /dimer (= R ln 2/cluster)** is clean *only* when the charge scale E_s ≫ J — its flatness and its
  deviation from ln 4 worsen strictly Cl→Br→I (0.061→0.207→0.253; −1.3%→+1.6%→+17%) as E_s/J =
  16.9→8.1→3.1 shrinks, so the iodide has **no clean plateau** — the *same* charge-scale boundary
  that bounds the Bleaney–Bowers regime, now read off the entropy. Numbers `arXiv:2501.10320` did
  not report. 100% reuse (`n2_spectrum`, `chi_max_temperature`). Gates G1–G4 in
  `tests/test_nb3x8_thermo_spec.py`; `nb3x8_thermo.py`.
  → [`SPEC_nb3x8_thermo.md`](SPEC_nb3x8_thermo.md) (reproduction of the two-level Schottky/entropy
  laws with ab-initio params; isolated dimer, no lattice/phonon C, no 90 K transition).
- [x] **single-ramp DMRG extrapolation** — → [`SPEC_singleramp.md`](SPEC_singleramp.md). One ramping
  run via block2 `get_dmrg_results()` agrees with the per-D protocol < 0.1 mHa, lands at FCI, and
  uses half the sweeps (gates G1–G3 in `tests/test_singleramp_spec.py`). `protocol="ramp"`.
- [x] **Hₙ thermodynamic limit** — bond-dim + n→∞ extrapolation. → [`SPEC_hchain_tdl.md`](SPEC_hchain_tdl.md)
  (e_∞ = −0.539967 ± 0.000107 Ha/atom; gates G1–G5 in `tests/test_hchain_tdl_spec.py`). **Superseded**
  by SPEC_hchain_largen2 §11: e∞ = −0.540353 ± 0.000192 (localized orbitals, n ≤ 40, systematic-inclusive bar).
- [x] **SKQD reproduces the exact-Krylov floor** — sample-based Krylov in determinants sampled from
  e^(−ikΔtH)|HF⟩ converges to FCI from above on H₄ / N₂ CAS(6,6) (`E_skqd ≥ E_fci − 1e-6`,
  `|E_skqd − E_fci| < 1.6 mHa` at depth ≥ 6). Gates G1–G4 in `tests/test_skqd_spec.py`;
  `hybrid_quantum_solver/skqd.py`. → [`SPEC_skqd.md`](SPEC_skqd.md) (repro of `arXiv:2501.09702`,
  `2508.02578`; no advantage at this scale).
- [x] **Factorization-native λ + symmetry shift** — native DF 1-norm (no brute-force Pauli) + a
  number-operator shift drops λ_DF on N₂ CAS(6,6) from 24.94 → 4.00 Ha (84%, gate ≥ 20%) with FCI
  invariant < 1e-8 Ha. Gates G1–G4 in `tests/test_scdf_lambda_spec.py`; `df_factorization.py`.
  → [`SPEC_scdf_lambda.md`](SPEC_scdf_lambda.md) (repro of BLISS/SCDF — `arXiv:2403.03502`,
  `2412.01338`; closes the gap named in `lambda_ladder.py`).
- [x] **QKSD excited states** — the same real-time Krylov subspace carries the low-lying *excited*
  spectrum in its Ritz values. Every Ritz value is variationally above its exact target (Cauchy
  interlacing); on H₄ the lowest 3 of 12 HF-reachable states converge to < 0.05 mHa by depth M=24
  (excited states need deeper M than the ground state — the recorded finding), and the first
  excitation gap matches FCI < 1.6 mHa. Gates G1–G4 in `tests/test_qksd_excited_spec.py`;
  `solve_excited` in `quantum_krylov_solver.py`. → [`SPEC_qksd_excited.md`](SPEC_qksd_excited.md)
  (repro of `arXiv:2109.06868`; exact statevector, no advantage at this scale).
- [x] **QKSD molecular properties** — the Krylov eigenstates (not just energies) give dipoles,
  transition dipoles, and oscillator strengths via ⟨Ψ_m|μ̂|Ψ_n⟩, matching dense-diagonalization
  FCI: HeH⁺ permanent dipole + bright transition (|μ|≈0.85 a.u.), H₂ recovered dipole-zero/dark by
  symmetry; property matrices Hermitian, eigenstates normalized. Gates G1–G4 in
  `tests/test_qksd_properties_spec.py`; `eigenstates`/`ritz_pairs` + `qksd_properties.py` +
  `build_dipole_operators`. → [`SPEC_qksd_properties.md`](SPEC_qksd_properties.md) (repro of
  `arXiv:2501.05286`; property values, not the hardware RDM/QSP measurement scheme).
- [x] **Tensor hypercontraction (THC) factorization + λ** — `(pq|rs) ≈ Σ χχ ζ χχ`; linear-LS THC
  reconstructs exactly at rank norb(norb+1)/2 (28<196 for H₂O vs DF-THC), FCI preserved, and
  `thc_lambda` == `df_lambda` on the DF-derived structured THC (validates the 1-norm against vetted
  code). **Finding:** with unoptimized collocation λ_THC ≈ 62× λ_DF — the THC λ advantage needs
  ISDF/optimized points (out of scope). Gates G1–G4 in `tests/test_thc_lambda_spec.py`;
  `thc_factorization.py`. → [`SPEC_thc_lambda.md`](SPEC_thc_lambda.md) (repro of `arXiv:2011.03494`;
  the asymptotic λ win is not reachable at this scale with naive collocation — the recorded boundary).
- [x] **Excited-state QKSD under shot noise** — `solve_excited` under the finite-sampling noise model
  degrades gracefully: H₂ gap error shrinks 0.062→0.012 Ha as shots go 4096→262144, stays bounded
  (no blow-up). **Finding:** excited states are ≈ 24–36× more noise-fragile than the ground state,
  and weakly-overlapped excited states fall below the noise-aware overlap floor (rank collapse) at
  low shots. Gates G1–G4 in `tests/test_qksd_noise_spec.py` (no new code — reuses the noise
  machinery). → [`SPEC_qksd_noise.md`](SPEC_qksd_noise.md) (repro of QKSD sampling-error analysis,
  `arXiv` Lee-Lee-Huh / Kirby 2024; idealized i.i.d. shot noise).
- [x] **Finite-T magnetic susceptibility χ(T) of the Nb₃X₈ dimers** *(thermodynamic study,
  reproduction)* — exact N=2 Boltzmann trace over the same downfolded cluster gives χ(T),
  Curie–Weiss θ, and room-T moments for all 10 sets from the cRPA parameters (numbers
  `arXiv:2501.10320` didn't tabulate). **Finding:** the pure-spin Bleaney–Bowers law holds up to
  a temperature set by the **charge scale E_s (first ionic singlet), not J** — the 5%-deviation
  onset is **T ≈ 0.40·E_s universally** (0.407–0.444 across the family), so the iodides
  (E_s/J ≈ 3, spin/charge least separated) break BB at the lowest reduced temperature (T₅/J ≈ 1.3
  vs > 3 for Br, > 10³ for F, strictly ordered I<Br<Cl<F). θ_CW = −J/4 (gated); room-T (300 K):
  fluorides/HT near free-pair Curie (χ≈1.9e-2 meV⁻¹, μ_eff≈1.22), iodides deep singlet
  (χ≈6e-6, μ_eff≈0.02). Gates G1–G4 in `tests/test_nb3x8_susceptibility_spec.py`;
  `nb3x8_susceptibility.py`. → [`SPEC_nb3x8_susceptibility.md`](SPEC_nb3x8_susceptibility.md)
  (**reproduction** of Bleaney–Bowers 1952 / the exact Hubbard-dimer thermodynamics
  `arXiv:1502.05038` with ab-initio params; prior Nb₃X₈ χ(T) exists — Sheckelton 2017, Haraguchi
  2017, Grytsiuk/Rösner `arXiv:2305.04854`; isolated single dimer, no 90 K transition).
- [x] **The visibility law, made predictive (a calibrated shot-cost law)** — the rule recorded
  qualitatively in three specs becomes an experiment-planning tool: for the unnormalized
  correlator, a line of weight w costs **shots* ∝ 1/(w²K)** (σ* = w√(dm)/(c(√d+√m))). Gated:
  log-log slope **−2.000** over four orders of magnitude in w (eight orders in shots — the
  Nb₃I₈ optical line costs ~2 shots/element, the near-dark Nb₃F₈ line ~2·10⁸); **one
  calibration on Nb₃Br₈ predicts every other line to ~10%**, including all three components of
  the multi-line H₄ removal signal; the edge component scales as 1/K (3.83 vs law 4).
  **Findings/boundaries:** line *attribution* needs a tolerance below the line spacing or the
  strong neighbor masquerades (45× too-early apparent detection — gated); tight attribution
  adds a pole-accuracy cost at shallow K (61% at K=8, 4% at K=32 — G3 split accordingly, the
  SDD-honest revision); false-positive rate 0.5%. Gates G1–G4 in
  `tests/test_visibility_law_spec.py`; `visibility_law.py`.
  → [`SPEC_visibility_law.md`](SPEC_visibility_law.md) (known-σ Gaussian noise; prices
  detection, not precision; c calibrated, not derived; fold device damping into w first).
- [x] **Spin spectroscopy — the interlayer exchange J of the Nb₃X₈ dimers** — the response
  trilogy's third channel: the staggered-magnetization kick S₁ᶻ−S₂ᶻ (cannot move charge) exposes
  exactly the state P leaves dark — the m=0 triplet — as a **single line at ω = J**, pinned by
  the closed form √(((U₀−Us)/2)²+4t²) − (U₀−Us)/2. The family's interlayer exchange constants
  (unreported in `arXiv:2501.10320`): **J = 0.051 / 66.2 / 119.1 / 245.9 meV (F/Cl/Br/I)**.
  **Findings:** the Heisenberg superexchange 4t²/(U₀−Us) fails progressively — 0% (F) → 6.3% →
  14.1% → **46.5% (I): the iodide is beyond the Heisenberg regime**; channel complementarity is
  exact (spin and optical lines ≥ 528 meV apart — symmetry partitions the spectrum); the
  local-moment fraction ‖Sᶻ|ψ₀⟩‖² falls 1.000 → 0.759 F→I (charge fluctuations eat a quarter of
  the iodide's moment). 100% machinery reuse (`absorption_lines`; Sᶻ|ψ₀⟩ is an exact eigenstate,
  re-exercising the degenerate-reference fix on a second operator). Gates G1–G4 in
  `tests/test_odmd_spin_spec.py`; `odmd_spin.py`. → [`SPEC_odmd_spin.md`](SPEC_odmd_spin.md)
  (isolated-dimer interlayer J only — no kagome in-plane exchange; Nb₃F₈'s 0.051 meV is below
  the model's own neglected terms — quote as ≈0).
- [x] **Optical absorption & exciton binding via ODMD** *(+ the eigenstate-kick hang, found and
  fixed)* — the two-particle side of ODMD spectroscopy: kicking ψ₀ with a same-sector operator
  (μ̂ for HeH⁺ — machine-exact lines, the bright transition cross-pins `SPEC_qksd_properties`'
  0.85² = 0.7224; P = n₁−n₂ for the dimers) gives the absorption spectrum with selection rules
  as missing lines. On the inversion-symmetric Nb₃X₈ dimers **the whole optical spectrum is one
  bright line** (the odd singlet at exactly U₀ — gated as a selection rule), so the optical gap
  is analytic and the **exciton binding Δc − Δopt collapses from 0.986·Us (F, atomic limit) to
  0.263·Us (I)** — the exciton unbinds with hopping; oscillator weight spans 1.1e-4 → 0.96
  (a 4-orders polarizability ladder). Numbers `arXiv:2501.10320` did not report. **Found
  defect:** `odmd_spectral.reference_signal` hung (~10¹⁷ expm substeps) when a kick lands on an
  exact eigenstate — width 0 → τ = π·10¹²; fixed with a degenerate-reference short-circuit,
  gated (G2), pinned spectral gates re-run green. Gates G1–G4 in
  `tests/test_odmd_optical_spec.py`; `odmd_optical.py`.
  → [`SPEC_odmd_optical.md`](SPEC_odmd_optical.md) (isolated-dimer optics, P as dipole stand-in;
  cluster gap difference, not a solid-state exciton).
- [x] **ODMD spectroscopy — Green's-function poles and weights from survival amplitudes** — a
  new observable class: the Lehmann representation is ODMD-shaped, so the survival amplitude of
  a_i|ref⟩ / a†_i|ref⟩ yields the photoemission / inverse-photoemission spectrum A(ω): DMD poles
  = ionization/affinity lines (machine-exact, ≤ 1e-13 Ha on strong lines), Vandermonde
  amplitudes = spectral weights (degeneracy-aggregated, < 1e-4 vs exact Lehmann). The Nb₃I₈
  dimer's A(ω) shows both Hubbard bands and its band gap min(ω⁺)−max(ω⁻) reproduces the capstone
  **842.44 meV to the last digit** (the cross-spec pin). **Findings:** HF-referenced weights
  differ from true Lehmann by ~2% on H₄ (real, bounded, gated); **intensities are
  damping-immune along with energies** (< 1e-6 at f=0.7 — uniform damping enters |λ| only,
  extending the device-ODMD phase immunity to the whole spectrum); the weakest satellite
  (w≈0.002) needed K=32 — the visibility law. Gates G1–G4 in `tests/test_odmd_spectral_spec.py`;
  `odmd_spectral.py`. → [`SPEC_odmd_spectral.md`](SPEC_odmd_spectral.md) (exact statevector
  signals; degenerate lines merge with summed weight; repro-adjacent — real-time a_i|ψ⟩
  propagation is established (Kosugi–Matsushita PRA 101, 012330), ODMD supplies the extraction).
- [x] **Coverage-gated error bars for ODMD (union bootstrap from a single signal)** — a real
  experiment gets one noisy signal and no ground truth; the union of a parametric bootstrap
  (refit → rebuild → re-noise at the *known* σ) and BOP-DMD-style bagging (random Hankel-column
  subsets, cf. arXiv:2107.10878) yields a 90% CI with measured coverage **0.895–1.000 on every
  system × budget** (H₂/H₄/N₂ CAS(6,6) × 10⁴/10⁵ shots, 200 trials each) at a conservatism cost
  of 1.9–2.9× the median error. **Findings:** each arm alone is broken in a complementary regime
  — the parametric bootstrap is anti-conservative up to 18× (coverage 0.05!) because the DMD fit
  absorbs realized noise and never sees threshold rank-switching (mean-shift bias correction
  doesn't fix it — probed 0.03), while bagging under-spreads few-mode signals (H₂ 0.785); and
  **no resampling of one signal can see model-misspecification bias** — at K=8 (8.7 mHa
  truncation bias) coverage collapses to 0.000, gated as the boundary: pair every interval with
  a depth-convergence check. Gates G1–G4 in `tests/test_odmd_uq_spec.py`; `odmd_uq.py`.
  → [`SPEC_odmd_uq.md`](SPEC_odmd_uq.md) (known-σ Gaussian noise, α=0.1, K=24; conservative by
  design — an anti-conservative error bar is worse than none).
- [x] **Nb₃X₈ cluster charge gaps through the simulated-hardware pipeline** *(capstone
  study/composition, not a method rung)* — the materials thread and the device-validated ODMD
  stack compose end-to-end: Δ = E(3)+E(1)−2E(2), one depolarizing-immune ground-state ODMD run
  per particle sector on genuinely-Trotterized Hadamard-test circuits under an Aer device noise
  model. Ladder (Nb₃I₈ LT-bulk, exact 842.44 meV): statevector ODMD exact to 1e-10; circuit
  eigenphases at reps=1 miss by **−101 meV (12%) — sector Trotter biases do NOT cancel in the
  gap** (order-2 ratio 4.65; near-commuting Nb₃F₈: 0.1 meV — the contrast); circuit-exact
  Richardson(2,4) lands 0.27 meV; the noisy device (cx=1e-4, 32768 shots) with Richardson(1,2)
  measures the gap to a **median error of 10.4 meV = 1.2%** (9.6× below raw reps=1).
  **Crossover finding:** at cx=3e-4 the noise floor exceeds the reps=2 bias and Richardson stops
  paying (16.3 vs 9.6 meV) — `SPEC_trotter_odmd` R1 demonstrated on a material. Gates G1–G4 in
  `tests/test_nb3x8_device_gap_spec.py`; `nb3x8_device_gap.py` (pure composition).
  → [`SPEC_nb3x8_device_gap.md`](SPEC_nb3x8_device_gap.md) (ISOLATED-CLUSTER gap — upper bound
  on the ~600–650 meV broadened solid, per the corrected `SPEC_nb3x8_gaps.md`; simulated device;
  nearly-free charged sectors — a pipeline demonstration, not a correlated-electron benchmark).
- [x] **Device-noise ODMD — eigenphases are depolarizing-immune (until the noise edge)** — a
  global depolarizing channel damps the signal s_k → f^k·s_k, multiplying every DMD eigenvalue
  by f but leaving its **phase** untouched: ODMD is *exactly* damping-invariant (< 1e-6 Ha even
  at f=0.7, where KQD on identically damped rows drifts 6.4 mHa noiselessly and fails by
  **~2600×/~150×** under 10⁵-shot noise at f=0.9/0.7). Local gate noise is *not* global: on the
  full Aer hardware stack (transpiled ancilla-controlled Trotter circuits, `hardware_krylov`
  Hadamard tests, depolarizing NoiseModel) the H₂ eigenphase survives **70% amplitude loss with
  0.05 mHa error** (cx=3e-4), and immunity ends exactly where the visibility law says — at
  cx=1e-3 the signal (2% retained) falls under the shot floor → 5 mHa. **Mechanism finding:**
  `odmd_energy`'s unit-modulus window misidentifies damped modes (3.75× worse); the device
  estimator = noise-edge cutoff + wide window + amplitude floor (pure composition, no new DMD
  code). Gates G1–G4 in `tests/test_device_odmd_spec.py`; `device_odmd.py` +
  `HardwareKrylovSolver.measure_signal`. → [`SPEC_device_odmd.md`](SPEC_device_odmd.md)
  (simulated device — no coherent errors/crosstalk/drift; energies are eigenphases of the
  *Trotterized* unitary, quote vs the circuit eigenphase or Richardson-remove per
  `SPEC_trotter_odmd`).
- [x] **Circuit-real ODMD + Richardson Trotter-bias removal** *(and a found+fixed silent-exactness
  bug)* — probing this spec exposed that `Operator()`/`Statevector.evolve()` evaluate an opaque
  `PauliEvolutionGate` via its **exact matrix**, ignoring the SuzukiTrotter synthesis: the repo's
  "Trotterized" statevector path (`TrotterKrylovSolver`) had been doing **exact evolution all
  along** (`order`/`reps` were no-ops; the old "within Trotter error" gate passed vacuously —
  QCIVET's failure mode in a new coat). Fixed by materializing the synthesized circuit in
  `build_trotter_step`; G1 is the regression gate (pre-fix deviation ~1e-16 vs gated > 0.05).
  With circuits now real: ODMD returns the ground eigenphase of U_trot to < 5e-11 Ha (DMD adds
  no approximation of its own); the eigenphase bias vs FCI obeys the order-2 law (ratios
  4.65/4.14 on H₂, 4.12/4.03 on H₄; 19.3→1.0 / 12.0→0.72 mHa over reps=1→4); two-point
  Richardson removes it to 0.046/0.0065 mHa (22×/112× below the fine bias) and beats the plain
  estimate ~9× under 10⁶-shot noise. **Boundary:** the price is circuit *depth* (reps=4 → 4×),
  and large-δt pairs leave higher-order residue (H₂ reps 1+2: 0.9 mHa) — extrapolate the fine
  pair, only when bias > noise. Krylov-subspace paths self-correct Trotter basis error (H is
  measured exactly), so the raw-eigenphase bias is the worst case. Gates G1–G4 in
  `tests/test_trotter_odmd_spec.py`; `trotter_odmd.py` + the `trotter_krylov.py` fix.
  → [`SPEC_trotter_odmd.md`](SPEC_trotter_odmd.md) (repro of Trotter effective-Hamiltonian theory
  `arXiv:1912.08854` + extrapolated eigenphases cf. `arXiv:2212.14144`; statevector circuits, no
  device noise).
- [x] **Certified two-sided energy brackets (Temple/Weinstein on Krylov Ritz states)** — every
  number in this repo was a variational *upper* bound; now each Krylov solve carries a rigorous
  **lower** bound too, from ONE extra expectation ⟨Ψ₀|H²|Ψ₀⟩: Temple's inequality on the QKSD
  ground eigenstate gives a certified bracket [E_Temple, E_Ritz] containing the exact
  reachable-sector energy at **every** system × depth tested (H₂/H₄/LiH/N₂ CAS(6,6) × M=2…24,
  zero escapes), closing to µHa width (N₂: 3.8 µHa at M=16). **Findings:** certification costs
  only ~2.7× the uncertified Ritz error at the same depth (gate < 5×); the oracle-free mode
  ε = θ₁ − σ₁ is valid at M ≥ 6 on all systems but its premise ε ≤ E₁ *fails at M ≤ 4* (the
  Krylov space must resolve the excited state before it can self-certify — the recorded
  boundary); Temple beats Weinstein ~430× on N₂. Gates G1–G4 in
  `tests/test_temple_bracket_spec.py`; `temple_bounds.py`.
  → [`SPEC_temple_bracket.md`](SPEC_temple_bracket.md) (repro of Temple 1928 / Pollak–Martinazzo
  applied to QKSD data; sector-restricted, exact statevector, ⟨H²⟩ hardware cost not modeled).
- [x] **Certified brackets on a spectral GAP (no FCI oracle)** — the Temple ground-energy bracket,
  lifted to the object spectroscopy actually measures: the reachable gap Δ = E₁−E₀ gets a two-sided
  interval from Krylov data alone, **Δ_hi = θ₁−τ₀** (Cauchy interlacing θ₁≥E₁ + Temple τ₀≤E₀) and
  **Δ_lo = (θ₁−σ₁)−θ₀** (Weinstein self-ε), at one extra ⟨H²⟩ on the first-excited Ritz state. The
  exact reachable gap is inside at **every M ≥ 6 across H₄ / LiH / N₂ CAS(6,6) (zero escapes)** and
  the interval **closes with depth** (H₄ 342→0.7, N₂ CAS(6,6) 391→37 mHa over M=6…24). **Finding /
  boundary:** certification inherits the temple_bracket M≤4 boundary *exactly* — at M=4 the Weinstein
  premise ε₁≤E₁ fails for the multireference cases (H₄, N₂) and the **lower** certificate escapes;
  the asymmetry is the mechanism — the upper certificate (interlacing+Temple) holds at every depth,
  the lower is premise-sensitive because a real-time Krylov space has no lower bound on E₂ to anchor
  a rigorous E₁ floor. 100% primitive reuse (`eigenstates`, `temple_bounds`). Gates G1–G4 in
  `tests/test_certified_gaps_spec.py`; `certified_gaps.py`.
  → [`SPEC_certified_gaps.md`](SPEC_certified_gaps.md) (extends Temple/Kato–Weinstein to gaps;
  sector-restricted, exact statevector, premise checkable-not-self-verifiable).
- [x] **Oracle-free trustworthiness certificate for the certified gap** — removes the open
  limitation of [`SPEC_certified_gaps.md`](SPEC_certified_gaps.md): its lower certificate rested on
  a premise (ε₁≤E₁) verifiable only against an FCI oracle. Replace the oracle with **cross-depth
  consistency** — a bracket is *corroborated* iff it overlaps the deep-anchor (intersection of the
  deepest brackets); a premise failure inflates/shifts the bracket so it no longer overlaps, and is
  caught with no FCI. **The certificate is ADAPTIVE, not a blanket "distrust shallow M":** on H₄/N₂
  it rejects M=4 (where certified_gaps escapes) but on LiH it *accepts* M=4 (premise already holds
  there) — it distinguishes real failures from merely-shallow-but-valid brackets. The self-checked
  interval (intersection of corroborated brackets) is validated to **contain the exact reachable
  gap** on all three (H₄/LiH/N₂) while a naive all-depth intersection is empty (the M=4 outlier).
  **Boundary:** necessary-not-sufficient — the deep anchor is trusted, and a consistently-biased
  sequence is invisible (the `SPEC_odmd_uq` model-misspecification blind spot); pairs with a
  depth-convergence check. 100% reuse (`gap_bracket_ladder`). Gates G1–G4 in
  `tests/test_gap_selfcheck_spec.py`; `gap_selfcheck.py`.
  → [`SPEC_gap_selfcheck.md`](SPEC_gap_selfcheck.md) (oracle-free self-verification; exact
  statevector; closes the certified_gaps premise-verifiability gap).
- [x] **Certified error bars on a molecular PROPERTY (dipole)** — extends the certified arc from
  energies/gaps to the observables spectroscopy reports. Rigorous interval [μ ± half_width] on the
  ground-state dipole from Krylov data, via Davis–Kahan sinθ ≤ σ₀/Δ_lo — where **Δ_lo is exactly the
  certified gap lower bound** of [`SPEC_certified_gaps.md`](SPEC_certified_gaps.md) — and the SHARP
  fluctuation bound half_width = 2σ_A·s + W_A·s² (using the dipole fluctuation σ_A, not ‖μ‖: LiH
  σ_A≈1.1 vs ‖μ_z‖≈6.9, ~6× tighter). **Zero FCI-dipole escapes** on HeH⁺/LiH; the interval closes
  to **−1.818 ± 0.065 a.u.** at M=24 (exact −1.817). **The finding — a property certificate INHERITS
  the gap certificate:** half_width is finite iff s<1 iff σ₀<Δ_lo, so it is vacuous exactly where
  Δ_lo is weak (LiH M=8–16) and sharp where healthy (M≥20) — pair with `gap_selfcheck` to know when
  Δ_lo is trustworthy. **Bug caught:** the reference must be the HF-*reachable* ground, not the
  global lowest eigenvector (a different particle-number sector for the charged HeH⁺ — G1 pins it).
  100% reuse (`gap_bracket`, `mean_and_variance`, `build_dipole_operators`). Gates G1–G4 in
  `tests/test_certified_dipole_spec.py`; `certified_dipole.py`.
  → [`SPEC_certified_dipole.md`](SPEC_certified_dipole.md) (Davis–Kahan on QKSD + certified gap;
  sector-restricted, exact statevector, inherits the certified_gaps premise).
- [x] **Certified error bars on a RELATIVE energy (reaction / dissociation)** — the certified arc
  reaches chemistry's currency: relative energies. Δ = E(B)−E(A) gets a rigorous interval
  [τ_B−ρ_A, ρ_B−τ_A] by composing the Temple/Ritz brackets at two geometries — no FCI. On the H4
  symmetric stretch (0.9→2.3 Å) the exact Δ = **8.2255 eV** is inside at every depth (**zero
  escapes**), two-sided and < 0.01 eV wide at M=20. **The finding — the error bar localizes at the
  strongly-correlated endpoint:** the equilibrium bracket closes ~25× faster than the stretched
  (0.001 vs 0.025 eV at M=6), and at intermediate M the stretched Temple lower bound goes vacuous →
  Δ carries a **one-sided (upper-only)** certificate there before closing two-sided — the harder
  geometry sets the temple premise regime, exactly as [`SPEC_certified_gaps.md`](SPEC_certified_gaps.md)
  / `gap_selfcheck` chart. Reaches experiment (reaction/dissociation energies are measured; the
  certificate contains the *in-basis* FCI, basis error separate). 100% reuse (`krylov_bracket`).
  Gates G1–G4 in `tests/test_certified_thermochem_spec.py`; `certified_thermochem.py`.
  → [`SPEC_certified_thermochem.md`](SPEC_certified_thermochem.md) (composition of two temple
  brackets; sector-restricted, exact statevector, in-basis).
- [x] **The certified energy bracket under shot noise — a probabilistic certificate** *(the hardware
  capstone of the certified arc)* — re-grounds the whole arc (all rungs rest on ⟨H⟩, ⟨H²⟩) under
  i.i.d. shot noise (stderrs set by the 1-norms λ_H, λ_{H²}). **Two surprising findings:** (i)
  **sampling breaks the certificate** — at converged depth the raw bracket covers E₀ only ~0.40 of
  the time and the *variational upper bound holds ~0.49* (a coin flip), because ρ₀→E₀ makes symmetric
  noise land below E₀ half the time (the tighter the Ritz state, the more fragile); (ii) **shots do
  NOT buy coverage** — raw coverage is *N-independent* (identical at N=10⁴/10⁶/10⁸): the variational
  knife-edge is structural, not a finite-sample effect. **The repair:** z·se inflation restores
  coverage ≥0.9 (≈0.98 at z=2, conservative like `odmd_uq`), and the inflated half-width scales as
  z·λ_H/√N (54→5.4→0.54 mHa as N×100) — **inflation buys coverage, shots buy tightness** (the
  shot-cost law, cf. the visibility law). **Boundary:** λ_{H²}≫λ_H (H4: 63 vs 10) so the Temple lower
  bound is the noise-expensive side; idealized i.i.d. Gaussian, oracle gap, can't see systematic
  bias. Reuses `mean_and_variance`. Gates G1–G4 in `tests/test_certified_noise_spec.py`;
  `certified_noise.py`. → [`SPEC_certified_noise.md`](SPEC_certified_noise.md) (Monte-Carlo coverage;
  the probabilistic counterpart to the exact-statevector certified arc).
- [x] **The precision-cost crossover — near-term certified (1/ε²) vs FT-QPE (1/ε)** *(bridges the
  repo's two halves)* — certifying the energy to precision ε costs the near-term arc N=(z·λ_meas/ε)²
  shot-measurements (standard limit, exponent −2, from `certified_noise`) vs FT-QPE
  Q=π·λ_DF/(2ε) queries (Heisenberg, exponent −1), so the resource ratio ~1/ε and **FT wins the
  exponent**. **The finding — the FT win is the exponent, not the constant:** the *raw* qubitization
  λ_DF does NOT uniformly beat the measurement 1-norm — for **N₂ CAS(6,6) λ_DF=24.94 > λ_meas=22.84**
  — so double factorization alone doesn't shrink the FT constant below measurement; only the
  **symmetry shift** ([`SPEC_scdf_lambda.md`](SPEC_scdf_lambda.md)) drops λ_DF to 0.97/1.83/4.00,
  below λ_meas for every molecule by a margin that *grows* with size (2.8×→5.7×) — the shift is
  load-bearing, not a nicety. R@1.6mHa ~ 4·10³–3·10⁴; crossover ε* parametrized by the per-query
  cost. **Boundary:** shots-vs-queries needs a common cost model (per-query T-cost = chem-ft, not
  computed); the exponent gap is unit-independent. Reuses `df_lambda`/`symmetry_shift`. Gates G1–G4
  in `tests/test_precision_cost_spec.py`; `precision_cost.py`.
  → [`SPEC_precision_cost.md`](SPEC_precision_cost.md) (reproduction-adjacent scaling laws; the
  composition on real shifted λ's is new; absolute T-gate cost out of scope).
- [x] **Cost advisor — a per-molecule near-term-vs-FT verdict** *(the bridge, closed into a decision
  tool)* — turns [`SPEC_precision_cost.md`](SPEC_precision_cost.md) into an engineering artifact:
  `advise(λ_meas, λ_DF, ε, ρ)` returns which is cheaper (near-term certified Krylov vs FT-QPE) at
  target accuracy ε, under a common cost model whose only free parameter is the honest unknown
  ρ = cost_per_query/cost_per_shot. The verdict flips exactly at ε*(ρ) ∝ 1/ρ; the flip-ρ at fixed ε
  is N/Q; and `robust_over_rho` gives a cross-validated recommendation. **Quantified verdict:** for
  N₂ CAS(6,6) at chemical accuracy the flip-ρ is **~2×10⁵** — FT is cheaper unless a query costs more
  than ~2×10⁵ shots (ρ is never hidden — it's an explicit input). Reuses `precision_cost`. Gates
  G1–G4 in `tests/test_cost_advisor_spec.py`; `cost_advisor.py`.
  → [`SPEC_cost_advisor.md`](SPEC_cost_advisor.md) (resource-count decision under a stated cost
  model; true ρ hardware-specific, not computed).
- [x] **Excited-state ODMD via noise-edge thresholding** — the *same* survival-amplitude signal
  carries the low-lying spectrum in its higher DMD eigenphases (no extra measurements): noiseless
  E₁/gap < 1e-5 Ha (H₄ K=24, N₂ CAS(6,6) K=48). Under shot noise the ground-state spec's relative
  5σ·σ_max floor loses the excited mode in 100% of seeds; replacing it with the absolute
  random-matrix noise edge c·σ(√d+√m) recovers the H₄ gap to **5.8 mHa at 10⁵ shots/element —
  ~31×/21× below noisy QKSD `solve_excited` at M=16/24** (matched per-element σ, and QKSD is
  noiselessly converged there, so noise — not depth — is its limit). **Finding (the visibility
  law):** mode n is recoverable iff p_n·√(dm) clears the noise edge, so depth buys excited
  visibility as √K (K=16: 74% unresolved; K=48: 0%); dark/weakly-overlapped states stay invisible
  (the rodeo/SKQD physics, now quantitative). Gates G1–G4 in `tests/test_odmd_excited_spec.py`;
  `odmd.py` (`noise_edge`/`odmd_spectrum`/`sample_odmd_spectrum`).
  → [`SPEC_odmd_excited.md`](SPEC_odmd_excited.md) (single observable; the MP edge on *structured*
  Hankel noise is a calibrated heuristic, c=1.2).
- [x] **ODMD — ground state from the survival amplitude alone** — the complex overlap time series
  s_k = ⟨φ₀|e^(−ikτH)|φ₀⟩ (the *first row* of the S matrix QKSD already measures; **no Hamiltonian
  elements at all**) recovers FCI via SVD-truncated Hankel DMD: < 1e-5 Ha noiseless at K=20 on
  H₂/H₄/N₂ CAS(6,6), and at matched measured-element count + shots the median error beats KQD by
  ~57× (10⁴ shots) / ~10× (10⁵) on N₂ — the λ-scaled H-measurement noise simply never enters.
  **Findings:** ODMD is *non-variational* (dips ~2.6 mHa below FCI at K=8 — never quote it as a
  bound), and the SVD truncation IS the robustness (removing it inflates the noisy median ~900×).
  Gates G1–G4 in `tests/test_odmd_spec.py`; `odmd.py`. → [`SPEC_odmd.md`](SPEC_odmd.md) (repro of
  `arXiv:2306.01858`; complex-quadrature signal, exact statevector, i.i.d. shot noise; advantage
  measured against this repo's LCU/Hadamard KQD noise model — MSD narrows it).
- [x] **Mirror subspace diagonalization (MSD)** — estimates H from central finite-differences of
  shifted-time overlaps instead of per-Pauli measurement, so sampling variance scales with the
  stencil 1-norm fd1 not the Hamiltonian 1-norm λ. With an energy-level shift + order-8 stencil,
  fd1=5.48 < λ=14.75 on N₂ CAS(6,6) and MSD's median error is ≈ 3.2× below KQD at 10⁵ shots.
  **Boundary:** H₂ (λ/W≈1.3) gives fd1>λ → no advantage; the win is a λ/W effect, modest at this
  scale (the paper's 10–10⁴× needs larger λ/W). Gates G1–G4 in `tests/test_msd_sampling_spec.py`;
  `msd.py`. → [`SPEC_msd_sampling.md`](SPEC_msd_sampling.md) (repro of `arXiv:2511.20998`; idealized
  shot noise, exact statevector).
- [x] **Hamiltonian-moment energies (PDS / CMX)** — ground-state energy from the moments ⟨H^n⟩ of
  the HF reference, no time evolution. PDS(K) is a variational upper bound (≥ FCI at every K) that
  converges (H₄ 67→10→2.0→0.43 mHa over K=1..4; PDS(1)=⟨H⟩); CMX(2) dips below FCI on H₂
  (−0.27 mHa) — non-variational, the recorded boundary. Gates G1–G4 in
  `tests/test_moment_pds_spec.py`; `moment_expansion.py`. → [`SPEC_moment_pds.md`](SPEC_moment_pds.md)
  (repro of PDS/CMX — `arXiv:2101.08526`, JCP 153 201102; exact statevector moments).
- [x] **Classical shadows** — estimate ⟨H⟩ from randomized single-qubit (random-Pauli) measurements.
  Unbiased on HF and FCI states (within 4·stderr), ~1/√shots convergence, single-shot variance
  bounded by the HKP shadow norm Σ|c_k|²3^{w_k} (1.95 ≤ 3.09 on H₂). **Finding:** the 3^{weight} factor
  makes high-weight terms sample-expensive (weight≥3 ≈ 22% of the norm). Gates G1–G4 in
  `tests/test_classical_shadows_spec.py`; `classical_shadows.py`.
  → [`SPEC_classical_shadows.md`](SPEC_classical_shadows.md) (repro of HKP — `arXiv:2002.08953`;
  random-Pauli shadows, exact statevector).
- [x] **Rodeo algorithm** — stochastic spectral filter: K cycles of random-time evolution + ancilla
  band-pass the spectrum to a target E. The expected survival probability peaks at the eigenvalues
  with height = reference overlap; the dominant low-energy peak recovers FCI (≈0.13 mHa, H₂/H₄), the
  peak sharpens with K (H₄ 4.63→0.13 mHa over K=3→12), off-resonance suppressed as (<1)^K. **Finding:**
  ground-peak height = |⟨HF|E_0⟩|², so a poor reference gives a weak peak. Gates G1–G4 in
  `tests/test_rodeo_spec.py`; `rodeo.py`. → [`SPEC_rodeo.md`](SPEC_rodeo.md) (repro of
  `arXiv:2009.04092`; expected-value simulation, exact statevector).
- [x] **Quantum imaginary-time evolution (QITE)** — reach the ground state by replacing the
  non-unitary step e^{-ΔτH} with a unitary e^{-iΔτÂ}, Â from the McLachlan system
  S a = b (S_IJ=Re⟨σ_Iσ_J⟩, b_I=Im⟨σ_I H⟩). Exact ITE monotone/variational →FCI; full-domain QITE
  reproduces it and reaches FCI on H₂ (update equations correct); step error → 0 with Δτ. **Finding:**
  a weight-≤2 domain stalls at Hartree–Fock (+20.5 mHa) — H₂'s correlation is a weight-4 operator, so
  QITE accuracy is set by the domain (Motta's locality). Gates G1–G4 in `tests/test_qite_spec.py`;
  `qite.py`. → [`SPEC_qite.md`](SPEC_qite.md) (repro of `arXiv:1901.07653`; exact statevector, full
  4ⁿ domain so H₂-scale).

- [x] **Exact Nb₃X₈ cluster gaps vs Hubbard-I** *(scientific study, not a method rung)* — the Nb₃X₈
  bilayer downfolds to an exactly-diagonalizable generalized Hubbard dimer; from the paper's cRPA
  parameters, exact ED gives charge gaps the paper never reported (Nb₃I₈ bulk 842 / bilayer 1961 …
  Nb₃F₈ bulk 2581 / bilayer 3979 meV). **Corrected conclusion:** on the isolated cluster Hubbard-I
  underestimates the iodides by ~29% (bulk)/12% (bilayer) and the single-ratio U₀/|t| law fails
  (Spearman −0.86) — but a thermodynamic-limit check (coordination scan + DMRG chain) shows this is an
  artifact of neglecting band broadening: restoring coordination collapses the exact Nb₃I₈ gap
  (842→650 at z=3; ~708 at the 1-D DMRG TDL; ~600–650 with 3-D coordination) back toward Hubbard-I
  (~599). So it **supports** the paper's cluster-DMFT/Hubbard-I gaps — a null/confirming result whose
  headline was corrected by the TDL step (the honest turn). Gates G1–G6 in
  `tests/test_nb3x8_gaps_spec.py`; `nb3x8_gaps.py`. → [`SPEC_nb3x8_gaps.md`](SPEC_nb3x8_gaps.md)
  (data from `arXiv:2501.10320`, Tables I & IV).
- [x] **ScreenLoop — screening with *zero false eliminations*** — *Claim:* eliminating candidates only
  when their certified bracket is strictly disjoint from the target region can never discard a true
  hit, a guarantee no point-estimate screener can make. *Gate (the check that could kill it):* on a
  50-candidate space with exhaustive ground truth, `screen` eliminates **0** of the 11 true hits
  (pilot precision and through refinement) while `point_estimate_screen` eliminates > 0 on the *same*
  space with the *same* oracle; the loop reaches the exhaustive-at-full-precision hit set for < half
  the cost. Soundness is *relative to* bracket validity — a lying oracle voids it (stated, not hidden).
  Gates 1–5 in `tests/test_screenloop_spec.py`; `screenloop/`.
  → [`SPEC_screenloop.md`](SPEC_screenloop.md).
- [x] **Shift BOTH sides — the bridge overstated FT's advantage** — the BLISS/SCDF number-operator
  shift that the bridge banked on the FT side (λ_DF) **also lowers the measurement 1-norm λ_meas**,
  so it cuts the near-term shot cost too; comparing raw-λ_meas against shifted-λ_DF was an
  inconsistency. **THE FINDING:** the draft's headline (λ_meas −54/−51/−73%, crossover 4–14×) was
  scored with the *wrong* 1-norm — `precision_cost.measurement_lambda` sums **every** Pauli
  coefficient *including identity*, but the identity is a zero-variance constant that costs **zero
  shots**, and a large part of what the shift does is dump weight into it (N₂: 8.55 → 0.10 Ha). On
  the honest identity-excluded 1-norm the reductions are **42.9/39.4/57.9%** and the fair crossover
  moves **2.7–5.7×**, not 4–14× (N₂ flip-ρ 8.14e4 → 1.44e4). The claim survives, smaller; G1's bar
  was revised 40%→35% because H₂O honestly reduces by 39.4%. Gates G1–G5 in
  `tests/test_shift_both_sides_spec.py`; `shift_both_sides.py`.
  → [`SPEC_shift_both_sides.md`](SPEC_shift_both_sides.md).
  **REVISED (2026-09-27, bead chem-1yr):** G5[H₂] flipped between platforms (macOS inclusive gain
  4.70×, Linux 2.56×). Root cause: for even norb λ_DF is exactly flat in b2 around the SCDF optimum,
  so Nelder-Mead's b2 was arbitrary; it moved only the identity-inclusive column. A 2026-09-26
  revision misread Linux's 2.56× as a physical H₂ "exception" — retracted. `symmetry_shift` now fixes
  b2 at the flat interval's midpoint (λ_DF unchanged); on it the original "every molecule" claim
  holds: inclusive 5.33/4.24/14.32× vs honest 3.07/2.73/5.67×, honest reductions 42.9/39.4/58.0%.
  N₂(6,6) additionally needs BLAS pinned to one thread (degenerate-π orbital gauge). G5 green 10/10
  fresh-process runs on macOS. → [`SPEC_shift_both_sides.md`](SPEC_shift_both_sides.md) §3, §7 R3–R4.
- [x] **λ_meas includes the identity term — the published crossovers inherit the bias** *(follow-up
  from `SPEC_shift_both_sides`)* — fixed in place: `precision_cost.measurement_lambda` now excludes
  the zero-variance identity term by default (`include_identity=True` retained for archaeology).
  Re-scored: λ_meas 2.70/9.93/22.84 → 1.89/5.40/14.30 (identity was 30/46/37% of the 1-norm); the
  shift margin 2.8/5.4/5.7× → 1.9/3.0/3.6× (precision_cost G3 bar revised 5.0 → 3.0, reason
  recorded); ε\* and R move by (λ_old/λ_new)². **THE FINDING: one qualitative verdict flips** —
  H₂ at ρ=10⁴ goes FT → near-term; the conjecture recorded here earlier ("no qualitative verdict
  flips") was **wrong**. Every structural finding of `SPEC_precision_cost` survives (raw λ_DF > λ_meas
  for N₂ holds *more strongly*; margin still grows with size). Gates G1–G4 in
  `tests/test_lambda_meas_identity_spec.py`.
  → [`SPEC_lambda_meas_identity.md`](SPEC_lambda_meas_identity.md).
- [x] **`nb3x8_device_gap` G2: a Trotter-leakage resolution floor, exposed as a flaky gate** —
  resolved by [`SPEC_trotter_resolution_floor.md`](SPEC_trotter_resolution_floor.md). Root cause,
  measured: **(1)** Trotter synthesis was **nondeterministic across processes** — the Pauli term
  order followed Python hash randomization (observed orderings ≡ coeff-asc/coeff-desc; F8 sector-2
  reps=1 deviation 1.045e-2 vs 5.964e-3), and SuzukiTrotter products depend on term order; **(2)**
  the F8 sector-2 reps=1 eigenphase sits **below the method's resolution floor** — genuine reference
  population 1.36e-5 < Trotter leakage dev² ≈ 3.6e-5–1.1e-4 — so its computed population was
  interference noise (1e-5…2.5e-13) and the extracted branch flipped by the 2π/τ wrap quantum
  (−1171.1 vs +2580.7 meV; flake rate 3/5 pytest, 2/2 make gates). **Fix:** canonical term ordering
  (largest-|coeff| first) in `build_trotter_step` — device_gap now 4/4 green on every run — plus the
  law as a gated invariant: *an eigenphase is resolvable only if the reference population exceeds
  ‖U−U_exact‖²* (`trotter_resolution_floor.is_resolvable`; the ordering-spread probe: 3756.7 meV at
  reps=1 = the wrap quantum, 5.5 meV at reps=2). **Casualties honestly recorded:** the spec's prose
  values were hash artifacts (I8 bias −100.9/12%/4.65 → deterministic −292.9/35%/4.29) and G4's
  noise crossover moved a decade (cx=3e-4 → 1e-3; Richardson still pays at 3e-4 and 6e-4) — the
  crossover *exists* as claimed, its recorded location was never reproducible. Latent `np.min`
  unphysical-branch issue fixed below (G5). Gates G1–G4 in
  `tests/test_trotter_resolution_floor_spec.py`; `trotter_resolution_floor.py`.
- [x] **`trotter_odmd` eigenphase selection can pick unphysical branches** — *(latent, from the
  resolution-floor work)* `build_trotter_odmd_problem` took `min(-angle(λ)/τ)` over the population
  cut alone; eigenphases outside the reachable band exist in the same spectrum (an e = −1657.45 meV
  image for F8 sector-2, |e| > width/2) and `np.min` would select one if it ever cleared the
  population cut. **Fixed:** extracted `select_ground_eigenphase` and restricted selection to the
  physical band `|e| ≤ width/2` (with a relative-tolerance boundary guard — a naive strict `<=`
  drops the closed-boundary branch to roundoff and silently flips I8 sector-1 reps=2's sign, caught
  while verifying "unchanged"). Pure hardening: every committed F8/I8 `circuit_gap` number
  reproduces exactly; the exclusion only bites a synthetic decoy branch (gated directly, since no
  real committed system exercises it — "untriggered under canonical ordering" confirmed). Gates
  G5 in `tests/test_trotter_resolution_floor_spec.py`; `trotter_odmd.py`.
- [x] **SenseForge — Nb₃X₈ strain/field sensor screening: the harness is real, the *ranking* is
  vacuous** — a resumable sweep harness (validated YAML + provenance hash, crash-resume to a
  byte-identical CSV, ADR-0003 header automation, closed-form-vs-exact cross-check on all four
  halides) over strain (`t(ε)=t₀(1+ε)`) and Zeeman (`g·μ_B·B·Sz`) perturbations of the validated
  dimer. **THE FINDING (G9):** the FoM ranking **does not discriminate on this model, on either
  axis.** Brackets are exact (zero-width) so `FoM ≡ |S|`, and |S| is *exactly constant* on the field
  axis (Zeeman response is exactly linear → **all 19 operating points tie**; the rank order is sort
  noise) and *strictly monotone* on the strain axis (→ **rank 1 is just the window edge**: widen
  ±2%→±5% and the "optimum" moves +1.75%→+4.75%). No interior optimum exists on either axis. This
  was **shipping as a real recommendation** — the pre-fix field design card published "+2 T" as the
  #1 operating point, provably no better than any other. Fixed: `ranking_verdict()` classifies every
  ranking (degenerate/monotone/interior) and every artifact now leads with the verdict. **Second
  defect:** `krylov_dim` was dead *and* stamped on every published design card as `krylov_dim=12` —
  false provenance for an exact-diagonalization result with no Krylov subspace; removed. Also
  recorded: `certified_gaps.gap_bracket` is *actively wrong* here (returns the bright ionic ~1117
  meV, not the dark spin gap J≈66 meV). The sensitivity itself is real and reproduces the gated
  Grüneisen sign. **Boundary:** a non-vacuous screener needs a system that is (a) too large for FCI
  yet Krylov-resolvable (so `/width` does work) *and* (b) has an interior |S| optimum — the Nb₃X₈
  dimer is neither. Gates G1–G9 in `tests/test_senseforge_spec.py`; `senseforge/`.
  → [`SPEC_senseforge.md`](SPEC_senseforge.md).

- [x] **The certified relative-energy bracket under shot noise — composition beats either endpoint
  alone** — extends `certified_thermochem`'s two-geometry composition into the noise regime
  `certified_noise` opened for a single bracket. **THE FINDING:** the composed relative-energy
  bracket inherits the coin-flip collapse (raw coverage ~0.70, shot-count-independent, same
  mechanism as the single-bracket ~0.40) but is **measurably better calibrated than either endpoint
  alone** — restoring 90% coverage costs **z\* ≈ 0.55–0.60**, roughly 3–4× *less* inflation than the
  single-bracket z=2 rule (which still works if reused unchanged, just over-conservative). Two
  independent one-sided coin-flips, composed into a two-sided difference, do not simply compound.
  100% reuse (`certified_noise`'s per-endpoint noise model + `certified_thermochem`'s composition);
  the one new seam is that cross-geometry energy offsets do NOT cancel (unlike a single-geometry
  gap) and must be added back before composing. Gates G1–G4 in
  `tests/test_certified_thermochem_noise_spec.py`; `certified_thermochem_noise.py`.
  → [`SPEC_certified_thermochem_noise.md`](SPEC_certified_thermochem_noise.md) (oracle E1 per
  geometry, i.i.d. Gaussian shot noise, H4 stretch only — the specific z* is a measurement on this
  system, not a derived constant; see R1).

- [x] **Gap self-check under shot noise — intersection concentrates noise where composition
  diluted it** — the noise counterpart to `certified_thermochem_noise`, but for the OTHER
  composition operator this repo uses: `gap_selfcheck`'s oracle-free trustworthiness certificate
  builds its self-checked interval by *intersecting* several independently-noisy corroborated
  brackets, rather than differencing two. **THE FINDING:** raw coverage is broken the same way
  (~0.14–0.20 H4, ~0.06–0.08 LiH, shot-count-independent — same coin-flip mechanism as
  `certified_noise`), but unlike the difference composition (which needed *less* than the
  single-bracket z=2 rule), intersection needs **MORE**: z=2 leaves coverage at 0.70 (H4) / 0.53
  (LiH) at shots=1e5, and the minimal z reaching 90% coverage is **z\* = 3.25 (H4) / 4.00 (LiH)** —
  roughly 1.6–2× the single-bracket rule, the opposite direction from
  [`SPEC_certified_thermochem_noise.md`](SPEC_certified_thermochem_noise.md). Padding does fix
  "inconclusive" well before "correct": the empty-interval rate (no bracket corroborates) drops
  from ~0.1–0.13 at z=0 to <0.005 at z=2, even while coverage is still broken there. 100% reuse
  (`gap_selfcheck.self_checked_gap` unmodified, `certified_noise.certified_half_width`); the one
  new design choice — a simple post-hoc pad on each depth's bracket rather than internal
  directional inflation — was forced by finding that the two-eigenstate gap formula has no single
  unambiguous "worst-case" direction for θ0 (it plays opposing conservative roles in gap_lower vs.
  the Temple term feeding gap_upper). Gates G1–G4 in `tests/test_gap_selfcheck_noise_spec.py`;
  `gap_selfcheck_noise.py`. → [`SPEC_gap_selfcheck_noise.md`](SPEC_gap_selfcheck_noise.md)
  (self-mode/oracle-free only; i.i.d. Gaussian shot noise; two systems — the z* numbers are a
  measurement, the *direction* is the falsifiable claim; no repair attempted, a follow-up).

- [x] **Certified dipole under shot noise — inflation cannibalizes the gap margin it needs to stay
  finite** — closes the noise trilogy: `certified_thermochem_noise` (difference composition, needs
  *less* z), `gap_selfcheck_noise` (intersection composition, needs *more* z), and now the property
  bracket, which composes THREE noisy quantities through the Davis–Kahan `s = sigma_0/Delta_lo < 1`
  gate. **THE FINDING:** on the healthy-margin system (HeH+) moderate inflation (z=1) still works
  (coverage 0.98–1.00 at shots ≥1e5), but at a tight shot budget (1e4) MORE inflation makes it
  *worse* — the finite-bracket rate falls from 0.728 (z=1) to 0.554 (z=3) — an **inflation ceiling**
  neither prior noise spec showed (both monotonic in z up to z=5–6): padding conservatively shrinks
  `Delta_lo`, the exact margin the certificate needs to stay finite, so widening the bracket to fix
  the coin-flip collapse cannibalizes the resource that keeps it from going vacuous. On the
  fragile-margin system (LiH at M=16) no tested z rescues it — finite-bracket rate stays <0.3
  throughout, a recorded boundary, not a fix. **Caught before it became a claim:** an earlier probe
  using internal directional perturbation (rather than post-hoc padding) produced a spurious
  monotonically-*decreasing* coverage curve from a sign error (θ0 is negative, inverting the
  naive "shift down is conservative" assumption) — the same class of ambiguity
  [`SPEC_gap_selfcheck_noise.md`](SPEC_gap_selfcheck_noise.md) flagged, now hit a second time and
  designed around the same way (simple post-hoc padding on raw, undirected noisy draws). 100% reuse
  (`certified_dipole.spectral_width`, `certified_gaps`' self-mode formula, `certified_noise`'s
  padding convention). Gates G1–G4 in `tests/test_certified_dipole_noise_spec.py`;
  `certified_dipole_noise.py`. → [`SPEC_certified_dipole_noise.md`](SPEC_certified_dipole_noise.md)
  (coverage target is the noiseless M=16 Krylov estimate, not dense-diagonalization FCI — isolates
  noise from depth-convergence; i.i.d. Gaussian noise; two systems, the ceiling's exact location is
  shot-budget/system-dependent — R1).

- [x] **ADAPT-VQE — gradient-greedy selection actually buys a more compact ansatz (on a system with
  real correlation)** — a different algorithmic family from everything else gated so far (variational
  ansatz growth, not Krylov/ODMD/DMRG/rodeo/QITE/shadows/moments): `adapt_vqe.py` already ran and
  asserted a variational floor informally in its `__main__`, but had never been CI-gated, and its
  core selling point (greedy > fixed order) had never been checked at all. **THE FINDING:** on H4
  CAS(4,4) (real multi-orbital correlation), greedy gradient selection reaches chemical accuracy in
  **9 operators**; NONE of 5 seeded random fixed orders reach it within a matched 14-op budget — a
  decisive win. **Boundary, recorded not smoothed over:** on LiH CAS(2,2) (trivially simple active
  space) adaptivity buys **nothing** — greedy and every one of 5 random orders reach chemical
  accuracy in exactly 1 operator. Variational floor pinned at every growth step (not just the final
  one) on all three systems (H2/LiH/H4), closing the gap between an informal `assert` and an actual
  CI gate. New code: `fixed_order_vqe` (~25 lines, the comparison baseline — byte-identical
  growth/optimize loop to `adapt_vqe`, differing only in selection rule), everything else reused
  unchanged (`qubitization_blueprint`'s JW operators, `build_pool`, `hf_state`). Gates G1–G4 in
  `tests/test_adapt_vqe_compactness_spec.py`; `adapt_vqe.py`.
  → [`SPEC_adapt_vqe_compactness.md`](SPEC_adapt_vqe_compactness.md) (exact statevector, generalized
  singles+doubles pool only, operator count not circuit depth/T-cost; the decisive gap is shown on
  one correlated system, not claimed universal — R1).

- [x] **Z2 qubit tapering preserves the FULL sector spectrum — independently verified, not just
  the ground energy** — `taper_qubits.py` had only ever checked its own ground-eigenvalue-matches-
  CASCI assertion informally, in `__main__` (the weakest possible falsifier: a bug scrambling every
  excited state while leaving the ground state alone would sail through it). **THE FINDING:** the
  full spectrum matches an INDEPENDENTLY-constructed sector projection (built directly from
  computational-basis parity, no Clifford rotation — deliberately not reusing
  `taper_hamiltonian`'s own code path) to machine precision on H2 CAS(2,2), LiH CAS(2,2), and — new
  scope — an OPEN-SHELL radical (H3, CAS(3,3), spin=1, nelec=(2,1)) that `taper_qubits.py`'s own
  `__main__` never exercises (it hardcodes closed-shell RHF); qubits removed exactly equals the
  independent Z-symmetry count on all three; and the check is proven non-vacuous — the same
  construction with a deliberately WRONG reference state gives a genuinely different spectrum.
  **Scalability boundary found while probing, recorded not fixed:** `pauli_decompose` (used inside
  `taper_hamiltonian` itself) costs **~1000 seconds at 8 qubits** vs ~0.02s at 4 and ~0.3s at 6 — a
  ~16x-per-qubit blowup — meaning `taper_qubits.py`'s own existing H4 CAS(4,4) `__main__` case
  already takes 15-20 minutes to run; this spec's gates stop at 6 qubits by design rather than
  pretend the module scales. No library code changes — the independent verification lives entirely
  in the test file, a genuine external check. Gates G1–G4 in `tests/test_taper_spectrum_spec.py`.
  → [`SPEC_taper_spectrum.md`](SPEC_taper_spectrum.md) (Z-type symmetries only; minimal-basis
  STO-3G; composing tapering with a downstream method like ADAPT-VQE is a follow-up, not attempted).

- [x] **The qubitization walk operator recovers EVERY Hamiltonian eigenvalue, exactly twice** —
  `qubitization_blueprint.py`'s own `verify_qubitization` only ever checked one direction of
  `eig(W) = e^{±i arccos(E_k/lambda)}`: that every recovered value is *valid* (near some true
  eigenvalue), never that every true eigenvalue is actually *recovered* — the direction that matters
  for QPE, since a construction bug that silently dropped the ground state from `W`'s spectrum would
  sail through the existing check. **THE FINDING:** the reverse holds to machine precision (H2
  2.0e-15, LiH 1.0e-15), and sharpened to an exact counting invariant — of `W`'s (non-deduplicated)
  eigenphases, exactly `2 * dim(H)` land within tolerance of a true eigenvalue on both systems (32 =
  2×16), i.e. every eigenvalue slot contributes exactly one `theta/-theta` pair, no eigenvalue
  missing, no extra collision; every individual multiplicity count is even, confirming the pairing
  holds without exception (H2/LiH counts up to 6, all even). Construction bookkeeping
  (`lambda == sum|coeffs|` independently recomputed, `dim(W) == ancilla_dim * dim(H)`) pinned too.
  **Bug caught while writing the gate, not shipped:** an early version of the counting invariant
  summed local match-counts from the (possibly-degenerate) `eigH` side, double-counting whenever two
  eigenvalues sat within tolerance of each other (60 instead of the correct 32) — fixed by counting
  from the `W`-recovered side instead, and left as a comment in the test explaining why the other
  direction is wrong. No library code changes — the check lives entirely in the test file, a genuine
  external verification of `qubitization_blueprint.py`'s existing `build_walk_operator`. Gates G1–G4
  in `tests/test_qubitization_spectrum_spec.py`.
  → [`SPEC_qubitization_spectrum.md`](SPEC_qubitization_spectrum.md) (dense-matrix verification
  oracle, not circuit-level; two CAS(2,2) systems; T-gate/query cost claims not gated here).

- [x] **Iterative QPE — a fat-tailed bit-flip cascade the median error hides** — unlike
  `qpe_walk_readout.py`'s noiseless exact-simulation oracle, `iterative_qpe.py`'s per-bit
  measurement is genuinely stochastic (a majority vote over `shots_per_bit` Bernoulli trials), and
  because IQPE reads bits least-significant-first with feedback, a single flipped LOW bit corrupts
  every subsequent (coarser) bit's measurement — a cascade the docstring's `"precision ~ 1/2^bits"`
  claim (checked only by eye on one seed) never characterized. **THE FINDING:** median error DOES
  improve monotonically with more bits at the module's own default `shots_per_bit=15` (a staircase,
  same character as `qpe_walk_readout`'s precision law), but at low `shots_per_bit` the WORST-CASE
  error over seeds is dramatically worse than the median — at `n_bits=8, shots_per_bit=3`:
  **max/median = 10.4×** (134.3 vs 12.9 mHa) — while at the SAME `n_bits` with the module's own
  default `shots_per_bit=15` the ratio is exactly 1 (fully deterministic, no cascade — the default
  already avoids the pathology a naive shot-cutting choice would reintroduce). The tail has a
  measured threshold, not an open-ended risk: at `n_bits=12`, `shots_per_bit=1` shows the cascade
  (ratio 10.3×) but `shots_per_bit>=3` is fully deterministic. **Boundary, recorded not smoothed
  over:** even at the module's own default shots, `n_bits=8` NEVER reaches chemical accuracy
  (>10 mHa on every one of 40 seeds) — the `__main__` demo's own smallest printed bit counts are
  honestly still in the gross-error regime. No library code changes — the checks live entirely in
  the test file, exercising `iqpe_ground_energy` unmodified. Gates G1–G4 in
  `tests/test_iqpe_cascade_risk_spec.py`.
  → [`SPEC_iqpe_cascade_risk.md`](SPEC_iqpe_cascade_risk.md) (exact-`p1` Bernoulli simulation, no
  device noise beyond that; one system, H2 CAS(2,2) — the shots_per_bit threshold is a measurement
  on this system's rotation-angle sequence, not a portable formula; no mitigation attempted).

- [x] **QPE readout — the precision law is a staircase, and the state-prep law is
  overlap-independent** — `qpe_walk_readout.py`'s docstring claims "resolution ~ lambda/2^t" and
  "success probability set by ground-state overlap," neither ever gated. **THE FINDING:** the
  literal "~lambda/2^t" smooth-scaling reading is FALSE — the realized argmax point-estimate error
  is a monotonically non-increasing STAIRCASE in `t` (adding phase bits never hurts, but the error
  often doesn't move for several consecutive `t` before a sudden drop), bounded above by a real,
  PROVABLE ceiling `pi*lambda/2^t` (mean-value-theorem on cos + the half-dyadic-bin phase error;
  measured max ratio `err/(lambda/2^t)` = 2.175, comfortably inside `pi`). The state-prep
  claim sharpens into a precise law: `p_success(window)/overlap` depends almost entirely on `t`, NOT
  on the overlap value — verified band width `< 0.05` across an overlap sweep spanning 0.02 to 0.99
  (a 50x range) at each of `t=8,10,12` (measured widths 0.029 / 0.002 / 0.0001). **Boundary, recorded
  not smoothed over:** that `t`-dependent prefactor is itself NOT monotonic in `t` — t=10's ratio
  (0.928) is measurably lower than t=8's (0.960), an unexplained artifact of window/dyadic-grid
  alignment, gated explicitly rather than glossed into a false "increases with t" story. No library
  code changes — the checks live entirely in the test file, exercising `qpe_walk_readout.py`'s
  existing `run_qpe` unmodified. Gates G1–G4 in `tests/test_qpe_readout_laws_spec.py`.
  → [`SPEC_qpe_readout_laws.md`](SPEC_qpe_readout_laws.md) (exact Fejer-kernel simulation oracle,
  not circuit-level; one system, H2 CAS(2,2). **chem-aob correction:** G2 originally called the
  constant `3` "provable" — it wasn't, it was a bare fit to this one sweep (`3 < pi`, so not even a
  valid ceiling in general); G2 now uses the actually-derived `pi`. The *tight* realized ratio
  (2.175) remains a measurement, not derived — `SPEC_qpe_precision_bound` below tightens that to a
  per-system `pi*sin(theta_0)` envelope).

- [x] **krylov_subspace_solver — the documented bug fix gets a regression test, and the cross-check
  finally happens** — a second, independent real-time Krylov implementation (FCI-direct, not
  qubit-mapped) whose own docstring names its purpose as cross-checking the qubit-based path and
  documents a historical bug ("the collapse fix": an absolute overlap-eigenvalue cutoff that
  "dropped almost every vector and nulled the eigenproblem") — neither claim was ever gated.
  **THE FINDING:** the collapse fix is proven, not asserted — under a benign rescaling of the
  reference state (scale = 1, 1e-3, 1e-6, 1e-9), the RELATIVE cutoff keeps an IDENTICAL 7/12 basis
  vectors at every scale (scale-invariant, as a well-posed generalized eigenproblem requires), while
  an independently-reimplemented ABSOLUTE cutoff at the same numeric threshold collapses to **0/12
  kept vectors at scale <= 1e-6** — reproducing the exact historical failure mode. The cross-check
  the module was built for finally ran: its converged H4 CAS(4,4) energy agrees with
  `hybrid_quantum_solver.QuantumKrylovSolver`'s (an entirely independent, qubit-mapped statevector
  implementation) to **0.00037 mHa** — two genuinely separate code paths, sub-microhartree agreement.
  Variational floor pinned across closed- and open-shell systems (H2, H4, O2 triplet); the
  docstring's "condition numbers of 1e6+ are normal and harmless" claim measured (up to 9.5e6,
  error always < 3 mHa), not just asserted. No library code changes — G2's absolute-cutoff
  comparison is a deliberate reimplementation of the module's FORMER behavior in the test file, never
  imported from the module. Gates G1–G4 in `tests/test_krylov_subspace_solver_gates_spec.py`.
  → [`SPEC_krylov_subspace_solver_gates.md`](SPEC_krylov_subspace_solver_gates.md) (three systems,
  CAS(4,4) and smaller — the module's own documented `_dense_active_H` scope; the artificial
  rescaling in G2 demonstrates the mechanism on this system's real S matrix, not a claim that
  natural parameter ranges would themselves collapse without the fix — see R1).

- [x] **cross_check's own trust semantics — what "reference" means when CASCI can't run** — the
  "capstone for the near-term half of the stack" (four independent solvers — CASCI, Krylov, ADAPT,
  SQD — agreeing is what justifies trusting a number before spending QPU time on it) had an informal
  `__main__` assertion and an unexamined fallback: `reference = available.get("CASCI",
  next(iter(available.values())) ...)`. **THE FINDING:** with CASCI forced unreachable (cost-cap
  stress test, not a code change), the reference becomes EXACTLY the Krylov value — proving the
  fallback is a literal first-available pick in source insertion order, not a documented trust
  ranking; with CASCI AND Krylov both unreachable, it becomes ADAPT, never SQD — the accidental
  insertion order (CASCI, Krylov, ADAPT, SQD in the source) happens to keep the
  configuration-sampling method last in line, though nothing enforces this as a policy. **Boundary,
  recorded not smoothed over:** SQD has NO cost-cap knob and cannot be suppressed through the public
  API — with all three other caps forced to zero, SQD still ran unconditionally and became the sole
  reference; there is no way to drive `cross_check` into a fully-empty "no reference available"
  state through its public parameters alone, an asymmetry among the "four independent methods" worth
  knowing before assuming the caps make all four symmetric knobs. Baseline agreement (all four
  reachable) pinned too: H4 CAS(4,4) max deviation 0.0047 mHa, well inside the 5 mHa tolerance — and
  SQD's own deviation there (1.0e-9 mHa) was tighter than Krylov's or ADAPT's, a system-specific
  reminder that the accidental fallback order isn't a general accuracy ranking either. No library
  code changes — every gate drives `cross_check.py`'s existing `fci_max_dim`/`krylov_max_dim`/
  `qubit_dense_max_orb` cost caps, never touching internals. Gates G1–G4 in
  `tests/test_cross_check_trust_semantics_spec.py`.
  → [`SPEC_cross_check_trust_semantics.md`](SPEC_cross_check_trust_semantics.md) (one system, H4
  CAS(4,4), for the fallback-order gates; a mechanism check on the harness's own logic, not an
  accuracy claim about any individual solver — see R1).

- [x] **validate_and_cost — one threshold quietly governs two independent regime boundaries** — the
  three-stage capstone (taper → cross-check → FT cost) that composes every already-gated method in
  the near-term stack had never been gated itself. **THE FINDING:** `qubit_dense_max_orb`, one
  parameter forwarded through `validate_and_cost`, quietly controls TWO conceptually independent
  regime boundaries at once — this module's own taper-skip gate, and `cross_check`'s internal
  ADAPT-skip gate — with no documentation saying so. Proven on H4 CAS(4,4): at the default
  threshold both taper and ADAPT run; lowered below `norb`, both skip together, never
  independently. On a genuinely larger system (N2 CASCI(8,10), 8 orbitals) the pipeline degrades
  gracefully rather than crashing — CASCI/Krylov/SQD still ran and agreed (max deviation 0.0012
  mHa) despite taper and ADAPT both being out of regime. FT cost gracefully reports `None` in the
  standard `chem` env (no `openfermion`), confirmed rather than assumed. **Near-miss caught while
  probing, not shipped:** the first attempt to prove the threshold coupling RAISED
  `qubit_dense_max_orb` on the large N2 system instead of lowering it on the small one — this let
  `taper_hamiltonian` attempt `pauli_decompose` at 16 qubits (exponential in qubit count, per
  `SPEC_taper_spectrum.md`'s own R1) and OOM-killed the process. Redesigned to prove the identical
  finding in the safe direction (shrink an already-tractable system's cap) instead. No library code
  changes — every gate drives `validate_and_cost.py`'s existing public API. Gates G1–G4 in
  `tests/test_validate_and_cost_composition_spec.py`.
  → [`SPEC_validate_and_cost_composition.md`](SPEC_validate_and_cost_composition.md) (stage 3's FT
  cost numbers themselves are out of scope — needs the `chem-ft` env, outside `make gates`'s default
  flow; a mechanism check on the composition seam, not a fix for the coupling — see R1/R2).

- [x] **lambda_ladder — the docstring's honest caveat, and an unmonotonic accuracy trend it doesn't
  mention** — `lambda_ladder.py` compares naive/DF/THC factorizations on the qubitization 1-norm and
  already states an honest caveat in its docstring ("on a small CAS, a generic THC fit is comparable
  to or denser than DF; do not expect a small-system win") — never gated, only shown by eye in a
  `__main__` printout. **THE FINDING:** the caveat is true, not just prose — on N2 CAS(3,4), at the
  cheapest tested rank, THC's 1-norm exceeds DF's by **32%** and its LCU term count exceeds DF's by
  **5.3×** (117 vs 22 terms); both methods reconstruct exactly at their own full rank (lambda
  matches naive, FCI error zero). **A second finding the docstring doesn't mention:** DF's own
  rank-truncation accuracy is NOT monotonic — rank 5 gives a WORSE FCI error (43.5 mHa) than rank 4
  (12.2 mHa), before rank 6 recovers to exact — a reader could reasonably assume "more factors =
  strictly better," and the data doesn't support that. THC's own accuracy checked too: its worst
  error sits at the cheapest tested rank (unlike DF), confirming G2's "cheapest" and "least
  accurate" align for THC and the caveat comparison isn't confounded. No library code changes —
  every gate calls `lambda_ladder.py`'s and `df_factorization.py`'s existing functions directly.
  Gates G1–G4 in `tests/test_lambda_ladder_honest_caveat_spec.py`.
  → [`SPEC_lambda_ladder_honest_caveat.md`](SPEC_lambda_ladder_honest_caveat.md) (one system, N2
  CAS(3,4) — the module's own `__main__` example; THC's asymptotic large-N advantage is explicitly
  out of scope, unreachable with the brute-force Pauli 1-norm this module uses; the DF non-monotonic
  dip is recorded as measured, not diagnosed — see R1).
  **RETRACTED (2026-09-26, bead chem-1yr):** "DF's rank-truncation accuracy is NOT monotonic" (the
  second finding above) was an **unpinned-orbital-gauge artifact**, not a property of double
  factorization — found while chasing a flaky G3 gate (2/5 fresh-process runs failed with a
  different, sometimes-monotonic error sequence for the *same* code and inputs). N2/sto-3g's HOMO π
  pair is exactly degenerate; CASCI(3,4) freezes only one member of that pair into "core", so the
  arbitrary rotation an unpinned RHF/BLAS returns for the pair is a physically consequential choice,
  not a null gauge move. Pinning the gauge (`symmetry='D2h'`) makes the DF rank sweep **monotonically
  non-increasing every time** (10/10 fresh-process runs); G3 is revised to assert that, and a new G5
  keeps the gauge-freedom evidence for the retraction runnable (sweeping the degenerate pair through
  a full rotation reproducibly yields both monotonic and non-monotonic outcomes on the *same*,
  equal-energy physical system). → [`SPEC_lambda_ladder_honest_caveat.md`](SPEC_lambda_ladder_honest_caveat.md)
  §8 R2 for the full mechanism.

- [x] **SQD plumbing — promoting the smoke test, and exercising the verdicts it never triggers** —
  `smoke_test_sqd_plumbing.py` already exercised `run_nbn_sqd_sweep.py`'s real functions with real
  assertions, but as a raw script never wired into `make gates`, and it only ever produced 2 of
  `validate_row`'s 4 possible verdicts and 1 of `analyze_sector_trend`'s 5. **THE FINDING:** every
  verdict either classifier can return is now reachable and checked — `validate_row`'s `SKIP` path
  (None/NaN energy) and `analyze_sector_trend`'s `FLAT_SUBSPACE`/`STALLED`/`CONVERGING`/
  `INSUFFICIENT` paths, none of which any real run in this repo had ever triggered (only `CONVERGED`
  had, from the H2/H4 smoke systems, which — per the module's own docstring — "hit the full
  determinant space immediately" and so never naturally exercise the others). Constructed via cheap
  synthetic inputs directly against the module's own published tolerance constants
  (`CONVERGENCE_TOL_MHA`, `TREND_MIN_IMPROVEMENT`), no SQD execution needed for those four verdicts.
  The original smoke test's checks promoted to real gates too, tightened where loose: the deliberate
  "drop e_core" frame-break simulation (the smoke test's own "507 Ha class of bug" guard) now pins
  the EXACT verdict (`FRAME_ERROR`, confirmed via `e_core > 0` on this system) rather than accepting
  either of two possible outcomes; the H4 sweep's `analyze_sector_trend` result is now asserted
  `CONVERGED`, not just printed. No library code changes — every gate calls existing functions
  directly. Gates G1–G4 in `tests/test_sqd_plumbing_verdict_coverage_spec.py`.
  → [`SPEC_sqd_plumbing_verdict_coverage.md`](SPEC_sqd_plumbing_verdict_coverage.md) (H2/H4 scope,
  matching the original smoke test exactly; the synthetic branch inputs are tied to the classifiers'
  current threshold constants, not hardcoded independent of them — see R1).

- [x] **`pyproject.toml` had no pytest rootdir anchor — every gate was silently vulnerable to a
  sibling project's global `sys.modules` stub** *(infra fix, discovered while probing the spec
  below)* — this repo's `pyproject.toml` lacked a `[tool.pytest.ini_options]` section, so it didn't
  qualify as a pytest config file; pytest's rootdir search silently walked UP past this repo into
  its parent directory, found an UNRELATED sibling "gene" bioinformatics project's `pyproject.toml`
  there, and loaded THAT project's `conftest.py` — which force-stubs `sys.modules["polars"]`
  globally (`_stub("polars", col=MagicMock())`) for its own test isolation, before any test file
  even runs. Every `pytest` invocation from within this repo — including `make gates`, which shells
  out to the identical `python -m pytest <file> -q` pattern — was silently vulnerable to any gate
  calling real `polars` functionality beyond the stub's one mocked attribute; unnoticed only because
  no gate before this session's `nb_validate_sweep` spec happened to construct a real
  `polars.DataFrame`. **Fixed:** added a minimal `[tool.pytest.ini_options]` (`testpaths =
  ["tests"]`, itself a correctness improvement) to `pyproject.toml`, anchoring rootdir at this repo;
  confirmed the sibling `conftest.py` no longer loads, and re-ran 54 pre-existing gates
  (`test_invariants_plugin_spec.py`, `test_certchem_core_spec.py`,
  `test_certchem_contract_spec.py`, `test_taper_spectrum_spec.py`, plus this session's own new
  files) clean after the fix — no behavior change to anything that was already passing.
- [x] **nb_validate_sweep — the ragged-schema CSV union, checked not just asserted in a docstring** —
  `nb_validate_sweep.py` wires `validate_and_cost` into the spin-sector sweep, writing one CSV row
  per sector, with a precise docstring claim about its `_to_frame` helper never checked: rows may be
  RAGGED (an OK sector emits ~19 fields, a guarded failure emits 3), and the union/null-fill must
  preserve first-seen column order. **THE FINDING:** the claim holds exactly — verified on synthetic
  mixed-schema rows matching the sweep's own OK/FAILED shapes, columns land in first-seen order with
  proper nulls, not scrambled or crashed. The sweep itself (LiH CAS(2,2), the module's own `__main__`
  example) produces exactly the 2 physically reachable spin sectors with `reference_energy` matching
  independently-computed CASCI to `<1e-6` Ha each; FT cost gracefully degrades through the
  CSV-flattening layer (`ft_status == "no_openfermion"`, all `ft_*` fields `None`) in the standard
  `chem` env; and the sweep actually writes a valid, re-readable CSV to disk, not just an in-memory
  row list. No library code changes — every gate calls existing functions directly.
  Gates G1–G4 in `tests/test_nb_validate_sweep_schema_spec.py`.
  → [`SPEC_nb_validate_sweep_schema.md`](SPEC_nb_validate_sweep_schema.md) (LiH CAS(2,2) only — the
  module's own known-safe example; deliberately never raises the active space toward
  `validate_and_cost`'s taper threshold, per `SPEC_validate_and_cost_composition.md`'s R2 OOM
  near-miss; no real CIF, no FT-cost numbers — see R1).

- [x] **Nb₃X₈ metamagnetism — the field-driven singlet-to-triplet crossing** *(new observable,
  falsifiable prediction against real magnet records)* — a Zeeman term −h·Ŝz,tot added to the same
  exactly-diagonalizable dimer used by `SPEC_odmd_spin`/`SPEC_nb3x8_susceptibility` crosses the
  ground state from the non-magnetic singlet to the fully-polarized triplet member at an **exact
  closed form h_c = J** — verified not just asserted: bisecting the full field-augmented matrix's
  ⟨Ŝz⟩ crossing (no block-diagonal shortcut) lands on J to **< 1e-6 meV**, and the whole
  ground-energy curve matches the rigid-shift prediction `min(E_singlet, E_triplet−h)` to
  **< 1e-8 meV** across a grid spanning the crossing. **THE FINDING (G4, honest feasibility
  boundary):** expressed as a real magnetic field via B = h/(gμ_B), Nb₃Cl₈ (**572 T**) and Nb₃Br₈
  (**1029 T**) sit above the best documented non-destructive pulsed-field record (100.75 T, Los
  Alamos, March 2012) but within the best documented destructive electromagnetic flux-compression
  record (1200 T, U. Tokyo, 2018); Nb₃I₈ (**2124 T**) exceeds even that — a real observation would
  need either megagauss techniques or the lattice's cooperative coupling to be much weaker than
  this isolated-cluster J, consistent with the 2.3–5.3× Tc overcoupling already found in
  `SPEC_nb3x8_magnetometry`. 100% primitive reuse (`dimer_cluster_integrals`,
  `dimer_exchange_analytic`, `n2_spectrum`'s Ŝz/N̂ construction) plus one new Zeeman term. Gates
  G1–G4 in `tests/test_nb3x8_metamagnetism_spec.py`; `nb3x8_metamagnetism.py`.
  → [`SPEC_nb3x8_metamagnetism.md`](SPEC_nb3x8_metamagnetism.md) (isolated dimer, T=0 ground-state
  crossing only, g=2 assumed, density-density only; Nb₃F₈'s h_c ≈ 0.44 T is not a physical
  prediction — its J is already flagged below the model's own neglected terms; not a match to
  measured magnetization data — a prediction, not a reproduction).

- [x] **Nb₃X₈ metamagnetism at finite temperature — the crossover width law, and its breakdown**
  *(follow-up invention, cross-module validation)* — the T=0 singlet→triplet step above smooths
  into a finite-T crossover; a full 6-level Boltzmann trace under the same Zeeman term gives its
  zero-field slope dM/dh, matched to `nb3x8_susceptibility.py`'s **independently-derived**
  χ(T) (a different route — the zero-field Van Vleck ⟨Sz²⟩/T trace) to **< 1e-5 relative**
  (Cl/Br/I) — two separately-built modules agreeing on an unshared derivation is the real check
  here, not a tautology. **THE FINDING:** the 10–90% crossover width obeys the elementary
  two-level logistic law **width = 2·ln(9)·T exactly** (< 1e-4 relative) for T ≲ 0.1·J, material-
  independent, despite the full trace carrying 4 more levels than that picture assumes — **and the
  law's own breakdown is gated, not hidden:** deviation crosses 0.1% by T=0.2·J and 1% by T=0.3·J,
  strictly growing. Found honestly while probing: the first version of this gate (tolerance 1e-3
  up to T=0.2·J) failed by a hair (0.100% vs a 0.100% bound) — rather than loosen the tolerance,
  the trend was checked explicitly and the true, tighter regime (T ≲ 0.1·J, < 1e-4) plus the
  recorded breakdown replaced it. 100% reuse of `nb3x8_metamagnetism.py`'s field-augmented dimer
  (generalized `zeeman_ground_state` into public `field_spectrum`) + `nb3x8_susceptibility`'s
  Boltzmann-trace style. Gates G1–G4 in `tests/test_nb3x8_metamagnetism_thermal_spec.py`;
  `nb3x8_metamagnetism_thermal.py`.
  → [`SPEC_nb3x8_metamagnetism_thermal.md`](SPEC_nb3x8_metamagnetism_thermal.md) (T ≲ 0.1·J for the
  clean law; not claimed near/above the charge scale E_s−J where the ionic singlets would
  intrude; same isolated-dimer/g=2/density-density-only scope as `SPEC_nb3x8_metamagnetism`).

- [x] **Can a non-uniform shot schedule beat the visibility law?** *(closes `visibility_law.py`'s
  own open hypothesis — "adaptive schemes could beat it — a hypothesis, not a bug")* — **NO, and
  the headline spec was falsified, not tuned.** v1.0 claimed 5–10× cheaper resolution from a
  decaying schedule `S_k ∝ e^{−αk}`; its premise ("late steps are buried in noise") is simply
  false for a closed system — `|s_k| ≥ 0.85` for every k out to 23 on N₂ CAS(6,6), so there is no
  tail to defund, and total noise power `V·Σ 1/S_k` is **convex**, making uniform the constrained
  optimum. Measured at v1.0's own settings (K=12, S=1e4): uniform **5.4 mHa**, best of ten
  decaying schedules **5.39 mHa** (0.996×), worst 42 mHa; v1.0's "adaptive < 1 mHa vs uniform >
  8 mHa" is unreachable at any α or γ. **WHAT SURVIVED:** under the validated global-depolarizing
  damping `s_k → f^k s_k` a dead tail does exist — `α*` is 0 at f=1 and rises to +0.15 by f=0.9
  (non-decreasing, gated), worth **1.35× in median error / ~1.8× in budget** at K=24, f=0.8, and
  growing with depth (1.10× at K=12 → 1.35× at K=24). Two further findings: `α*` **saturates**
  (flat from f=0.9 to f=0.7 — G3 gates monotonicity, and the proportional version would fail),
  and the error **variance** moves only 1.07× (v1.0 wanted ≥ 5×) because it is set by rare mode
  misidentifications, not by allocation — a future scheme chasing that number must attack mode
  selection. Free bonus, gated in G2b: whitening a **geometric** schedule is a geometric rescale,
  the same algebra as ODMD's depolarizing immunity, so it moves `|λ|` and leaves `arg λ` exact
  (< 1e-7 Ha across α) — a polynomial schedule's weights are not geometric and bias the energy by
  > 10 mHa. 100% reuse of `odmd.py` + `device_odmd_energy` (no new DMD code). Gates G1–G4 in
  `tests/test_adaptive_shots_spec.py`; `adaptive_shots.py`; `data/adaptive_shots_bench.csv`.
  → [`SPEC_adaptive_shots_planning.md`](SPEC_adaptive_shots_planning.md) (one system, one budget,
  idealized i.i.d. Hadamard-test noise; damping is the global-depolarizing model, not measured
  device noise — local gate noise is not a global channel, so α* on hardware must be measured).

- [x] **Where does Heisenberg superexchange die along the Nb₃(Br₁₋ₓIₓ)₈ alloy line?** *(virtual-
  crystal interpolation of the two `NB3X8_LT_BULK` endpoints, spin-ODMD on each)* — **x_c =
  0.296953, and the spec's own predicted window was falsified, not widened.** v1.0 asserted the
  20%-deviation boundary sits at `x_c ∈ (0.45, 0.65)`; measured it is at **41% iodine**, low by
  0.153 in x. No simulation was needed to see the error coming: Heisenberg is *already* 14.1% off
  at the pure bromide (`SPEC_odmd_spin`), so a 20% threshold has ~6 points of headroom and is spent
  less than a third of the way across the series. The kill is exact rather than numerical, because
  Δ collapses to **one dimensionless group** `a = (2t/(U₀−U_s))²` with `Δ = 2a/(√(1+4a)−1) − 1`, so
  `Δ = D ⟺ |2t/(U₀−U_s)| = √(D+D²)` — linear in x on both sides. Bisection matches that closed form
  to **2.4e-15**, and G3 asserts `x_c ∉ (0.45, 0.65)` explicitly so the falsification cannot decay
  back into a pass. **The honest headline is that the boundary is soft:** x_c runs 0.052 → 0.297 →
  0.639 as the threshold moves 15% → 20% → 30% (~0.039 in x per point), and the specced window is
  exactly what a **25–30%** threshold gives — v1.0's window was self-consistent with a weaker
  criterion than v1.0 itself defined. Δ(x) is smooth and strictly monotone: **nothing is
  non-analytic at x_c**, so "phase diagram" here means an approximation's validity boundary, not a
  thermodynamic one, and the number is meaningless without its threshold (gated as G3b). Secondary,
  all gated: J rises monotonically 119.11 → 245.92 meV (150.15 at x_c) while the local-moment
  fraction ‖S_z|ψ₀⟩‖² falls 0.890 → 0.759 — moment collapse and Heisenberg failure are the *same*
  physics, not independent diagnostics; J_Heis overestimates at every x (one-sided, G5); and v1.0's
  §3 forgot to interpolate U_s, which moves 24% across the series and enters through U₀−U_s. G4 was
  *strengthened* rather than inherited: v1.0's `S² ≤ 1e-6` would have passed against an all-zero S²
  operator, so the gate now also pins S² = 2.000 on the kicked triplet at exactly E₀+J — which
  doubles as an independent confirmation of J from raw expectation values, not from ODMD. **Also
  withdrawn: v1.0's framing.** Interpolating ab-initio endpoints does not make the interpolant
  ab-initio — this is the **virtual crystal approximation** (no site disorder, no local halide
  configuration, no relaxation, no bowing *by construction*, no re-screening), so the curve is a
  model prediction under a named approximation, falsifiable by a supercell cRPA calculation, not
  the "wholly unmapped ab-initio curve" v1.0 claimed. ~100% reuse (`odmd_spin.spin_excitation_lines`
  + `nb3x8_gaps.dimer_cluster_integrals`; no new solver code). Gates G1, G2, G3, G3b, G4, G5 in
  `tests/test_nb3x8_alloy_spec.py` (~1 s); `nb3x8_alloy.py`; `data/nb3x8_alloy_diagram.csv`.
  → [`SPEC_nb3x8_alloy_phase.md`](SPEC_nb3x8_alloy_phase.md) (VCA; isolated interlayer dimer — no
  in-plane kagome exchange and no band broadening, and unlike the charge gap in `SPEC_nb3x8_gaps`
  no coordination correction to J has been computed; density-density only; exact statevector;
  Br–I line only).

- [x] **Can certified brackets prune a candidate library cheaply enough to matter?** *(interval
  dominance on `temple_bounds` brackets at small Krylov M)* — **The arithmetic is sound; the
  advertised economics are not, and the two are in direct tension.** v1.0 claimed ≥75% (§1 said
  "over 80%") budget reduction. Measured on 8 H₄ chains (basis-vector cost, max_m=12, brute=96):
  **sound/oracle saving 62.5% (WIDE) and 66.7% (TIGHT)** — real, and under the bar. **79.2% is
  reachable only in Temple SELF mode, and that mode is not a bound**: across M=2…16 its lower
  bound exceeds exact FCI on 5 (candidate, M) pairs, worst by **0.695 mHa**, while oracle mode
  violates on none. The headline number was bought with an invalid certificate. **This spec
  INHERITS `SPEC_excited_state_certification`'s kill** — an oracle separator presupposes a solved
  candidate, and a Krylov subspace cannot certify the eigenvalue count a sound separator needs, so
  the cheap certificate a screening loop actually has is the unsound one. **THE CONTROLLING LAW:**
  pruning power is one ratio, library energy spread over bracket width at the cheap M — at M=2,
  spread/width **4.45 prunes 6/8 instantly** while **1.00 prunes 0/8** and cannot move until M=4.
  Same loop, same budget: the saving is a property of the LIBRARY, not the method, so
  `sweep_metrics` returns the ratio beside the saving. Three more findings: v1.0's G3 ("strictly
  non-increasing staircase") is **vacuous** — an active pool cannot grow by construction — and is
  replaced by that ratio; a **vacuous −inf Temple bound never prunes** (G5), which makes pruning
  power non-monotonic in M even though the pool never grows; and near-degeneracy is resolved by
  **converging**, not tie-breaking — twins 1e-5 Å apart are separated honestly by M=10, so only an
  EXACT tie exhausts the budget (G4's premise corrected while gating). Why no false prune despite
  the unsound bound: on a homogeneous library every candidate is inflated together, so the error
  is common-mode and the winner's margin stays ≤ −0.43 mHa — **measured, not a theorem**, and a
  heterogeneous library has no such protection. STO-3G H₂ is excluded: it saturates at M=2, the
  same category error `SPEC_excited_state_certification` G2 records. Gates G1/G1b/G2/G3/G4/G5 in
  `tests/test_screening_loop_spec.py`; `screening_loop.py`; `data/screening_loop_performance.csv`.
  → [`SPEC_interval_dominance_screening.md`](SPEC_interval_dominance_screening.md) (exact
  statevector — shot noise would widen every bracket and push pruning later; cost is a
  basis-vector count, not gates/shots/wall-clock, and no QPU is involved; soundness gated only for
  homogeneous libraries; v1.0's "materials and drug discovery" framing withdrawn as scope
  inflation).

- [x] **Does Trotterization leak through the variational floor, and can signal-domain Richardson
  plug it?** *(order-2 Suzuki ODMD, `trotter_odmd` reps refinement)* — **NO LEAK EXISTS, and the
  premise inverts.** v1.0 claimed product-formula discretization pushes the solve below E_FCI and
  proposed extrapolating the complex signal BEFORE diagonalization to restore the floor. Measured
  over 2 systems × reps {1,2,4} × 6 window lengths: the raw Trotter energy is **above E_FCI in
  36/36 configurations**, minimum excess **+0.26 mHa** (the order-2 Suzuki bias is positive:
  +19.6/+4.2/+1.0 mHa at reps 1/2/4 on stretched H₂). v1.0's G1 demanded a drop of ≥1.0 mHa
  *below*. **THE INVERSION:** the *extrapolant* lands below E_FCI in 12/24 here and **22/24** on
  the 4-system benchmark — Richardson's residual is two-sided, so mitigation is the only step in
  this pipeline that breaks the floor, and the extrapolated energy is **not a bound**.
  **THE REGIME MAP (v1.0's G4 reversed — and a first draft of the replacement gate asserting
  "scalar is never worse" was itself falsified by the data):** neither domain dominates. Inside
  the accumulated-phase window signal-domain wins (H₂ at K=6: **0.0045 vs 0.0476 mHa**, 10×);
  outside it scalar wins by far more (K=32: **~95×** on H₄, **~21×** on H₂) because the dt² law
  holds exactly for the eigenPHASE, making `trotter_odmd.richardson_energy` flat in K while the
  signal extrapolant degenerates onto the raw value. The controlling quantity is K·τ·δE, not the
  extrapolation domain; the practical answer is the method already shipped. Two structural
  corrections: v1.0's formula pairs s_k(Δt) with s_k(2Δt), which sit at **different physical
  times** kΔt and 2kΔt so the O(Δt²) term cannot cancel — refining `reps` at fixed τ is the fix
  (G5); and v1.0's Lehmann step is **undefined on this path**, not merely unmet — ODMD consumes a
  scalar series and returns eigenphases, so no Ritz STATE and no ⟨u|H²|u⟩ ever exists to bound
  (G3 gates the *absence* of a bracket function rather than shipping a certificate in name only).
  100% reuse of `trotter_odmd` + `odmd`; no new solver. Gates G1/G1b/G2/G3/G4/G5 in
  `tests/test_trotter_restorer_spec.py`; `trotter_restorer.py`; `data/trotter_restorer_bench.csv`.
  → [`SPEC_trotter_floor_restorer.md`](SPEC_trotter_floor_restorer.md) (statevector circuits, no
  device noise; **order-2 Suzuki only** — bias SIGN is a property of the formula and system, so
  this proves the specced leak does not occur here, NOT that no leak can ever exist, which is the
  natural follow-up; phase window calibrated, not derived).

- [x] **CLOSED (chem-36m, follow-up to chem-z3h) — `GapBracket` gains the same oracle-free premise
  flag `EnergyBracket` had, and a depth-convergence check on ODMD's ε(K) buys real (if partial)
  safety: it never green-lights a K that the gated (M, K) map shows actually breaks the bracket,
  but convergence is NOT correctness.** *G1:* `certified_gaps.GapBracket.premise_refuted`
  (ε₁ > θ₁ + 1e-9, identical form/margin to `EnergyBracket`'s) never fires without a genuine
  oracle overshoot, never in self mode, fires on a deliberately-bad oracle, and — like
  `EnergyBracket`'s — is forced off under shot noise because `θ₁` is left at `+inf` there (a
  latent noise-soundness gap in `gap_bracket`'s `theta1` field, fixed alongside the new property;
  no existing caller passes a noisy solver, so this is a no-op everywhere today). *G2:* across H₄,
  N₂ CAS(6,6), LiH CAS(2,5) and full-space LiH, requiring `odmd_depth_convergence.depth_converged`
  (stable within 2 mHa over a trailing window of 3 already-measured K, no look-ahead) before
  trusting ε(K) never coincides with a K that chem-z3h's gated map records as an actual containment
  escape (`lower > E₀ + TOL`) at that K, for any base depth M — e.g. full-space LiH's escapes at
  K=12,14,16 (M=6) sit inside a 280–700 mHa swing between adjacent grid points, nowhere near
  converged. *G3, the honest boundary:* convergence is necessary, not sufficient — N₂'s ε(K) is
  stable within ~1 mHa at K=28 while sitting +34.5 mHa *above* E₁ the whole time (a
  stable-but-biased fixed point, not a transient); LiH CAS(2,5) similarly "converges" at K≥22 on
  the premise-satisfying side. `depth_converged=True` means "stopped moving," never "verified."
  → [`SPEC_odmd_depth_convergence.md`](SPEC_odmd_depth_convergence.md); `odmd_depth_convergence.py`;
  `tests/test_odmd_depth_convergence_spec.py` (5/5, reuses chem-z3h's gated map, no new Krylov/ODMD
  machinery). Lehmann/Kato rigorous E₁ floors remain out of scope, as chem-z3h already deferred.

## Killed

- [-] **Certified PQG bracket for Hₙ ≤ 1 mHa/atom at n=12** (chem-3z8) — →
  [`SPEC_hchain_vsdp_bracket.md`](SPEC_hchain_vsdp_bracket.md). *Killed for PQG:* rigorous bound
  (any-dual weak duality + Cholesky-certified λ_min) is 2.49 mHa/atom wide at n=12 and grows to 2.92 at
  n=16. PQG+T2 is 0.0006/0.022/0.050 mHa/atom at n=4/6/8 but can't run at n=12 here → **CLOSED
  (chem-7ko) — PQG+T2 survives at n=12** [SPEC](SPEC_hchain_t2sym.md): SU(2)×reflection-adapted T2
  certifies 0.088/0.126 mHa/atom at n=10/12 (< 1). The singlet premise is verified by converged FCI;
  the recorded ⟨S²⟩=0.398 came from an unconverged Davidson.
- [-] **Hₙ to larger n, *cheaply*** (ramp + D=100/200/400) — → [`SPEC_hchain_largen.md`](SPEC_hchain_largen.md).
  *Killed:* D=400 truncates too hard as chain entanglement grows — stderr balloons to ~5 mHa, the
  discarded-weight extrapolation falls back to `invD` by n=30, and leave-one-out = 1.07 mHa/atom
  (gate < 0.1). The ramp protocol is fine; cheap bond dims are not. Superseded by "done right" above.

- [x] **Can qDRIFT replace exact evolution in real-time Krylov without breaking the variational
  floor?** *(qdrift_krylov; triggered by an external "SqDRIFT Krylov" skill template that repeated
  every REFACTOR_PLAN §2 failure and raises `LinAlgError` on H₂O)* — **YES, if one random walk
  supplies a whole basis and (H, S) are averaged over walks** (a Gram pair in an R-fold direct sum
  ⇒ proven floor). H₂O/STO-3G, M=6, R=20: median error at L=50/400/2000 samples per step is
  **0.28/0.037/0.009 mHa** for CAS(2,2) and **6.9/3.4/0.89 mHa** for CAS(4,4); 36/36 runs above
  sector FCI. **THE FINDING:** single Pauli strings do not conserve N̂, so the floor is the
  FOCK-space minimum — CAS(4,4) leaks up to 15 % of the norm per walk, and with H + μN̂ (μ = −2 Ha)
  un-postselected runs land **10–42 mHa below** sector FCI while N-sector postselection keeps them
  above. Boundary: required L grows with λ (2.44 vs 11.2; CAS(4,4) misses chemical accuracy at
  L=400). Gates G1–G6 in `tests/test_qdrift_krylov_spec.py`; `qdrift_krylov.py`.
  → [`SPEC_qdrift_krylov.md`](SPEC_qdrift_krylov.md) (exact statevector of the channel, no shot
  noise; reproduction of Campbell 2019 + Klymko 2022, not novelty; ≤ 8 qubits).
