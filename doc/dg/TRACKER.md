# dgComp port: task tracker

The plan and design live in [ROADMAP.md](ROADMAP.md). The Fortran-routine-to-nekRS map is in [IMPLEMENTATION.md](IMPLEMENTATION.md). This file tracks the status of the work.

## How to edit

- **Adding a row:** copy an existing row and give it the next free ID in that table. IDs never get reused.
  - `T-nn` work item
  - `C-nn` example or validation case
  - `B-nn` bug, or a build or run failure
- **When something finishes:** move its row from *Pending* to *Implemented*. Keep the ID and fill in the commit. If it ports a Fortran routine, update that routine's row in [IMPLEMENTATION.md](IMPLEMENTATION.md) too.
- **Status values:**
  - `todo`: not started
  - `wip`: in progress
  - `blocked`: waiting on something; say what in Notes
  - `done`: code is written
  - `verified`: done and checked on a machine; say which in *Verified on*
- **Milestones:** `M0` to `M6` are the ROADMAP §4 milestones. Use `-` for items outside them.
- **Machines:** `polaris` (CUDA), `aurora` (DPCPP), `local`.
- **Bug reports:** use the template at the end of this file.

Last updated: 2026-12-01

---

## 1. Implemented

The inviscid solver (T-01 to T-19) builds and runs: the inviscid HLLC compHIT run matches CompNek5000 to 12-13 digits (B-05). With BR1 viscous terms and fit-based transport (T-31, T-50), the viscous HLLC compHIT run matches CompNek5000 to about 1e-7 relative over 4.5 tau0 (C-01).

| ID | Item | M | Status | Verified on | Commit | Notes |
|---|---|---|---|---|---|---|
| T-01 | Porting roadmap (`doc/dg/ROADMAP.md`) | - | done | - | 56afba11 | |
| T-02 | Plugin skeleton: `dgComp.{hpp,cpp}`, `dgComp.okl`, `cmake/nekrs.cmake`, `pluginTable` autoload | M1 | done | - | 7b2cc73d | Including `dgComp.hpp` in a .udf calls `dgComp::buildKernel` |
| T-03 | `[DGCOMP]` options: nspec, npa, flux choices, feature flags, species names | M1 | done | - | 7b2cc73d | Unimplemented features abort at setup |
| T-04 | `[DGCOMP]` userparam01..04: `dtChem`, `avCstar`, `avCmax`, `avP` | M1 | done | - | 3084e452 | Parsed and printed only; used from M3/M4 on |
| T-05 | Thermo input: `aa/h0/s0/mw.dat` reader, `bi` polynomials (`get_bi`) | M1 | done | - | 7b2cc73d | `mw.dat` is temporary until the Cantera bridge |
| T-06 | Primitives kernel (EOS, Newton for T) and conserved-from-primitives kernel | M1 | done | - | 7b2cc73d | |
| T-07 | Trace gather and face exchange (oogs on `globalFaceIds`, gives M+P) | M1 | done | - | 7b2cc73d | Periodic pairing not checked yet (T-13) |
| T-08 | SSPRK3 driver and stage kernel | M1 | done | - | 7b2cc73d | |
| T-09 | Max wave speed reduction | M1 | done | - | 7b2cc73d | Not used for dt yet (T-20) |
| T-10 | Checkpoint fields: named with ADIOS (`density`, `Y_O2`, ...), numbered with .fld | M1 | done | - | 7b2cc73d | |
| T-11 | `dgCompHIT` case: par, udf, Fourier IC kernel, mesh rescale, `input.box`, README | M2 | done | - | 7b2cc73d | |
| T-12 | `dgCompHIT` `[CASEDATA]`: boxLength, T0, p0, Y0 | M2 | done | - | 3084e452 | Read in `UDF_Setup0`. Replaces the constants that were hard-coded in the udf |
| T-45 | Single-component perfect gas as the default: `[DGCOMP] thermo = perfectGas` (gamma, gasConstant) or `nasa`; `p_perfectGas` kernel branch; `dgComp::setup()` with no arguments; Y optional when nspec = 1 | M1 | done | - | 9953dc2a | DG solver first, multi-species second. nspec = 1 skips the Y output |
| T-46 | `dgCompHIT.udf`: direct `par->extract` calls in `UDF_Setup0`, checks in `checkCaseData()`; runs with either thermo | M2 | done | - | 9953dc2a | Same pattern as `mv_cyl` |
| T-47 | `[DGCOMP]` section in `doc/parHelp.txt`; `mw.dat` (O2, N2) shipped with `dgCompHIT` | - | done | - | c336b968 | |
| T-30 | HIT statistics in `dgCompHIT.udf`: `stat.dat` (`calc_stat`), `stat_ref.dat` (`hit_ref_stat`), `cons.dat` (`check_cons`), same columns and formats as `base.usr`; `[CASEDATA]` mu0, statInterval, consInterval | M2 | done | - | fd08f499 | Re_lambda now uses <mu> from the solver when `viscous = yes` (T-51); `mu0` only for inviscid runs |
| T-48 | `doc/dg/IMPLEMENTATION.md`: plugin layout, call flow, every `src/*.f` and `base.usr` routine mapped to its nekRS function or kernel with status | - | done | - | 6eb19e02 | Keep it updated with each port |
| T-18 | KEP flux-differencing volume kernel (`advect_volInt`, `getFlux_KEP`): `dgVolumeRhsHex3D` | M1 | done | - | bd27067e | Shared-memory primitives, one thread per (i,j) column. EC split off to T-49. Matches CompNek5000 (B-05) |
| T-19 | Inviscid surface flux and lift (`advect_interface`, `eval_lmf`, `riemann.f`): `dgSurfaceFluxHex3D` (LLF partial/full, HLL, HLLC, HLLC/HLL blend) and `dgSurfaceLiftHex3D` | M1 | done | - | bd27067e | `[DGCOMP] riemannSolver`, `blendSw0/blendSw1/blendSwRho`. Boundary faces since T-36. HLLC matches CompNek5000 (B-05) |
| T-31 | BR1 viscous terms (`liftGrad`, `divQ_weak`, `viscous.f` `eval_visc_U/EY`): `dgViscGradHex3D` (strong derivative plus central lift), `dgViscFlux` (tau, Fick + correction, u.tau + lambda grad T + sum h_k J_k), `dgViscTraceGather`, normal-flux oogs exchange, `dgViscDivHex3D` (weak divergence, central flux) | M2 | verified | - | fec26b12 | `[DGCOMP] viscous = yes`. Gradients of u, v, w, T and, for nspec > 1, X_k. Uses full metrics, unlike the Fortran `dgGrad_weak` (B-04). Viscous HLLC compHIT, dt = 1e-10, matches CompNek5000 `stat_ref.dat` to about 1e-7 relative (K/K0 3.5e-8, omega2 1.5e-7) over 4.5 tau0; urms ends at 58.74 m/s in both |
| T-50 | Fit-based transport on the GPU: `dgTransport` kernel, Cantera `MixTransport` formulas (Wilke mu, averaged lambda, mixture-averaged D_k) from Cantera's own polynomial fits; `transport = constant` (mu, prandtl, lewis) alternative; `examples/dgCompHIT/exportTransport.py` writes `visc/cond/diff/mw.dat` and checks the formulas against Cantera | M2 | verified | - | fec26b12 | No Cantera at run time. Replaces T-32 and T-41 for transport. Verified through the T-31 compHIT comparison (single-species-pair air only; multi-species D_k not exercised yet) |
| T-51 | `dgComp::computeTransport()` / `dgComp::viscous()`: transport at the end-of-step state (Fortran `eval_dependent_vars` after each step); `dgCompHIT.udf` Re_lambda from <mu>, as `base.usr` (`glsc2(bm1,vis1,n)/volvm1`) | M2 | done | - | 30eacdaa | Fixes the Re_lambda difference in the T-31 comparison (25.13 Fortran vs 26.54 nekRS with constant `mu0`). Compiled with the later commits; the compHIT rerun with it is part of T-35 |
| T-49 | EC volume flux (`getFlux_EC`, `ifVolEC`): `ecFluxAdd` in `dgVolumeRhsHex3D`, Gouasmi et al. (2020) multicomponent flux with the `logMean` series | M1 | done | - | 3ce946f0 | `[DGCOMP] volumeFlux = ec`. Needs npa <= 5 (host check, as `runcomp.f`). Perfect gas uses bi = {0, cv}. Builds and runs in C-04; T-23 tests entropy conservation |
| T-36 | Boundary conditions (`compbc.f`, keyed on EToB): `dgBoundaryState` (ghost state into faceP = faceM + ghost: wall, symmetry, inflow, inflowPInt, outflow, outflowNeumann) and `dgViscBoundary` (BR1 boundary flux: adiabatic, impermeable wall/symmetry); `[DGCOMP] boundaryTypeMap` per boundary id; `dgComp::setBoundaryData(fn(time, o_bcData))` called at every stage time, with `o_faceCoords()`, `faceStride()`, `Ntrace()`, `o_boundaryType()` | M3 | done | - | 3ce946f0 | Removes the periodic-only abort of T-19. bcData: u, v, w, p, T, Y_k (stride `faceStride()`). Builds and runs in C-04 (Mach 2) |
| T-52 | `dgCompDMR3D` case (C-04): par, udf, `dgCompDMR3D.oudf` (`dmrState`: exact moving-shock IC and inflow data), `.usr` boundary ids, `input.box`, README | M3 | done | polaris | 3ce946f0 | Case kernels go in a `.oudf` included under `#ifdef __okl__`. Builds and runs; Mach 10 needs shock capturing (B-09) |
| T-37 | Zhang-Shu positivity limiter (`pp_limiter`, `eval_rU_shift`, `eval_rS_shift`; s0min from `compvar`): `dgPositivityLimiterHex3D` in the new `kernels/dgCompLimiter.okl`, after every SSPRK3 stage; `dgEntropy` gives s0min (global min of s) at the first `setSolution` | M3 | verified | polaris | d21ac716 | `[DGCOMP] positivityLimiter = yes`; nasa needs `s0.dat`. One element per work-group, shared-memory reductions. Element averages, rU and rS of the average are computed once (the rescalings keep them), so it differs from the Fortran only by round-off. C-04 at Mach 10 (96x24, N = 4, no AV) now runs to t = 0.2; shock, Mach stem, triple point and wall jet sit where CompNek5000 dmr2d (400x100, N = 4, AV + limiter) has them, with oscillations behind the shocks that AV should remove |
| T-38 | Entropy viscosity (`entrovisc`, `eval_enmu`, `eval_enhe`): `dgAVRhoS`, `dgAVDeviationHex3D`, `dgAVViscosityHex3D`, `dgAVGradHex3D`, `dgAVBoundary`, `dgAVDivHex3D` in the new `kernels/dgCompAV.okl`, called in `computeRhs` between the interface flux and the viscous terms; enhe on the host at setup | M3 | verified | polaris | 49bd77f2 | `[DGCOMP] artificialViscosity = yes` with avCstar, avCmax, avP; needs N >= 2, nasa needs `s0.dat`. B-08 fixed (6th smoothing neighbour is -z). enmu * BR1 grad U_b on every conserved field, weak divergence with zero AV flux at every boundary (compbc_visc 'AV'). d(rho s)/dt from the start-of-step history (first order on step 1, BDF2 after), full dt at every stage, as the Fortran. `eval_lmf_visc_reg` not ported. C-04 at Mach 10, AV + limiter, HLLC + KEP, same mesh (96x24), N = 3 and dt as CompNek5000 dmr2d: density matches dmr2d at t = 0.04 and t = 0.2 (shocks, triple point, bubble, wall jet roll-up). At N = 4 on the same mesh the bubble shows more post-shock streaks: enhe = edge/(N-1) lowers the AV |
| T-53 | Kernel cleanup, no change in results: `dgComp.okl` split into `dgComp.okl` (EOS, trace gather, SSPRK, wave speed), `dgCompVolume.okl`, `dgCompSurface.okl`, `dgCompBoundary.okl` and `dgCompViscous.okl`, one kernel request each; helpers used by more than one file (`mixtureEntropy`, `br1FaceLift`, `br1DivFace`) moved to `dgCompCommon.okl.hpp`, added to `kernelInfo["includes"]` | - | done | - | 9394dd00 | Needs a cmake configure (new kernel files). The shared helpers keep the operation order of the copies they replace, so compHIT and C-04 should reproduce the previous results; to be checked on Polaris |
| T-21 | Restart from checkpoint: `dgComp::restart()` reads velocity, pressure, temperature, density and Y_k (by name with ADIOS, `scalarNN` with .fld; `iofld` with interpolation, so a different N works), rebuilds U from rho with `dgConservedRho`, and checks p against the rebuilt state (warns at > 1e-10 relative, i.e. FP32 files); `[DGCOMP] s0min` pins the limiter floor; both udfs use `if (!dgComp::restart()) {IC}`; `dgCompHIT` reads its reference scales back from the `stat_ref.dat` and `cons.dat` headers | M1 | done | - | - | Not carried over: the AV rho s history (first step after a restart is first order, as step 1) and s0min unless pinned (otherwise the global min of s at the restart state). Use `checkpointPrecision = 64`: FP32 files restart with ~1e-7 relative errors. To check on Polaris: C-04 to t = 0.02, restart, compare with the continuous run at t = 0.04 |

## 2. Pending (current: M0 and M1)

| ID | Item | M | Status | Notes |
|---|---|---|---|---|
| T-13 | Check that `globalFaceIds` pairs periodic faces | M1 | todo | Needed by the HIT box |
| T-14 | Separate `dg_dev` install on Polaris, run `examples/ethier` | M0 | todo | Prefix `$HOME/.local/nekrs-dg-polaris` |
| T-15 | Separate `dg_dev` install on Aurora, run `examples/ethier` | M0 | todo | Prefix `$HOME/.local/nekrs-dg-aurora` |
| T-16 | Module and env scripts per machine under `doc/dg/` | M0 | todo | |
| T-17 | Compile `dgCompHIT`, run the M0 stub; the field should stay unchanged | M0 | todo | Also needs `hit_modes.dat`, `aa/h0/s0.dat` and the mesh copied in (`mw.dat` is in the example) |
| T-20 | CFL and adaptive dt (`compcfl.f`) | M1 | todo | Deferred 2026-12-01: runs use a fixed dt from the par file; restart (T-21) and chemistry (T-39) come first |
| T-22 | Verification harness: CompNek5000 one-step dump plus compare script | M1 | todo | |
| T-23 | Test: EC flux conserves total entropy to round-off | M1 | todo | |
| T-24 | Test: isentropic vortex convergence (C-03) | M1 | todo | |
| T-25 | Cantera source build on Polaris | M1 | todo | Must be done by the end of M1 |
| T-26 | Cantera source build on Aurora | M1 | todo | Must be done by the end of M1 |

## 3. Future pipeline

| ID | Item | M | Status | Notes |
|---|---|---|---|---|
| T-32 | `dgCantera` host class (mu, lambda, D_k), Phase A | M2 | todo | Optional now: T-50 evaluates transport from Cantera's fits on the GPU. Still the route for chemistry (T-39) |
| T-33 | `ENABLE_CANTERA` / `CANTERA_DIR` in CMake, with stubs when Cantera is absent | M2 | todo | |
| T-34 | Molar masses and thermo fits from Cantera instead of the `.dat` files | M2 | todo | |
| T-35 | Validate compHIT, LLF and HLLC, against `stat_ref.dat` and Bielawski Fig. A.15 | M2 | wip | Viscous HLLC vs CompNek5000 done (T-31). Left: viscous LLF, a run at the production dt = 1.5e-10 to endTime 5e-7, and the Johnson/Bielawski overlay (`plot_hit_comparison.py --case`) |
| T-39 | Strang-split chemistry (`integrate_chem`), host Cantera | M4 | todo | Uses dtChem |
| T-40 | Unsplit chemistry source (`compf.f`) | M4 | todo | |
| T-41 | GPU transport (Phase B) | M5 | done | Done early as T-50 |
| T-42 | GPU kinetics, generated OKL (Phase C) | M5 | todo | Ask the nekRS developers about existing code first |
| T-43 | Performance: shared-memory volume flux, overlapped exchange, fused kernels | M6 | todo | |
| T-44 | Scaling runs on Polaris and Aurora | M6 | todo | |

## 4. Examples and validation cases

| ID | Case | Purpose | Source | Needs | Status |
|---|---|---|---|---|---|
| C-01 | `dgCompHIT` (Re_lambda=100, Mt=0.6) | Main 3D validation | `compHIT_direct_Re_lamda_100/LLF` | M1 (inviscid), M2 (full) | wip |
| C-02 | `tgvComp` | Optional bring-up, analytic IC; `thermo = perfectGas` | CompNek5000 `tgvComp` | M1 | todo |
| C-03 | Isentropic vortex | Convergence order; `thermo = perfectGas` | new | M1 | todo |
| C-04 | `dgCompDMR3D`: `dmr2d` on a slab one element thick | Shocks, BCs, limiter | CompNek5000 `dmr2d` | M3 | done (Mach 10, AV + limiter, HLLC + KEP, 96x24, N = 3: density matches dmr2d to t = 0.2, 2026-12-01 polaris. Restart (T-21) written, restart-vs-continuous check pending) |
| C-05 | `det2d`, extruded (H2, 10 species) | Reacting | CompNek5000 `det2d` | M4 | todo |
| C-06 | HIT at 64^3 and 128^3 | Weak scaling | C-01 | M5 | todo |
| C-07 | 3D detonation | End goal | new | M6 | todo |

## 5. Bugs and build or run failures

Stage is one of `configure`, `build`, `udf-compile`, `kernel-jit` or `run`.

| ID | Date | Machine | Stage | Summary | Status | Fix / commit |
|---|---|---|---|---|---|---|
| B-01 | 2026-11-23 | - | - | Possible bug in the Fortran `fluxLF.f::eval_lmf`: `k` is incremented but never set to 0 first. The port initialises it. If results differ from Nek5000, check this first. | closed | Not a bug: `k = 0` is set at `fluxLF.f:21`. `dgSurfaceFluxHex3D` takes the max of a+\|u.n\| over both sides pointwise |
| B-02 | 2026-11-24 | - | run | No checkpoint written with `checkpointControl = simulationTime`, `checkpointInterval = 5e-8` (not even at the last step). `parseGeneral.hpp` stored the interval with `std::to_string` ("%f"), giving "0.000000", so the driver disabled output. Affects any interval below 1e-6. | done | `to_string_f` in `parseGeneral.hpp`; needs a nekRS rebuild |
| B-03 | 2026-11-25 | - | run | Not a bug. In the compHIT outputs p stays at 1 bar, and u is about 2x the Nek5000 value at late times. Both happen because the volume and surface RHS are stubs (T-18, T-19), so the field stays frozen at the IC: urms stays at 120.5 while Nek5000 decays to 58.7 at 4.5 tau0. The IC matches `base.usr` (`fourierVelocity` = `hit_eval`). | explained | T-18/T-19 are now in (inviscid). Rerun after rebuilding; the viscous decay also needs T-31/T-50 |
| B-04 | 2026-11-25 | - | - | Fortran `dgdiv.f::dgGrad_weak` applies the metrics of node i and the quadrature-weight ratio of the derivative direction only. That is exact on an axis-aligned affine mesh (the HIT box) and inconsistent on curved or skewed meshes. `dgViscGradHex3D` uses the full metrics at every node, so the two agree on compHIT and differ elsewhere. | open | Keep the nekRS form; report upstream if a curved-mesh case disagrees |
| B-05 | 2026-11-25 | - | run | Inviscid HLLC compHIT, dt = 1e-10: nekRS and CompNek5000 `stat_ref.dat` agree to 12-13 digits at every step up to 3.98e-8 s (K/K0 0.955345302345224 vs ...226). CompNek5000 goes NaN at 3.99e-8 s with no growth before it; nekRS continues smoothly to 4.48e-8 s, then omega2 jumps at 4.49e-8 and 4.50e-8 and it goes NaN at 4.51e-8 s. Primitives (clip off in both, Newton from 500 K, tol 1e-8, 1000 iterations) and `flux_hllc` are the same, so the different crash times are round-off reaching an under-resolved node (inviscid KEP is not entropy stable), not a porting difference. | explained | Validates T-18/T-19. A min(rho, p, T) / max Mach diagnostic would show where each code fails |
| B-06 | 2026-11-25 | - | run | With dt = 1e-10 the run stopped one step early: `nrs_t::lastStepLocalSession` used an absolute endTime tolerance of 1e-10, a whole step, so the run ended at endTime - dt with a 2e-10 final step, and the last `stat_ref.dat` row (4.999e-7) was missing. | done | Tolerance is now 1e-4 of the previous dt (`src/app/nrs/nrs.cpp`); needs a nekRS rebuild |
| B-07 | 2026-11-25 | - | run | `nekrs::dt` (`src/lib/nekrs.cpp`) aborts with "Invalid time step size" when dt < 1e-10. dt = 1e-10 is exactly at the floor; a smaller dt (finer mesh, higher N, or CFL control from T-20) would abort. | open | Make the floor relative, or drop it, when needed |
| B-08 | 2026-12-01 | - | - | Likely bug in the Fortran 3D entropy-viscosity smoothing, `entrovisc.f:319` (`eval_enmu`, `if3d` branch): `entp6 = min(enmumax(e), enmutmp(ix,iy,tpz1,e))` reads the `+z` neighbour `tpz1` again, the same as `entp5` on line 318. It should read `tpz2` (the `-z` neighbour), as `entp2` and `entp4` do in x and y. So in 3D the smoothing counts `+z` twice and skips `-z`. 2D (`dmr2d`, `det2d`) is not affected. | fixed in port | `dgAVViscosityHex3D` (T-38) uses the -z neighbour. Results will differ slightly from 3D CompNek5000 runs; still to report upstream |
| B-09 | 2026-11-30 | polaris | run | `dgCompDMR3D` at Mach 10 aborts at step 5 with `Unreasonable FLUID CFL (value: inf)` (`nrs.cpp` L1152). Expected: no shock capturing yet, so rho or p goes negative at the shock. The par file now uses mach = 2 and the udf prints min(rho), min(p). | done | Fixed by the positivity limiter (T-37, d21ac716): Mach 10 runs to t = 0.2 (2026-12-01, polaris). The oscillations at the shocks remain until AV (T-38) |

### Bug report template

Copy this into an issue or under a `### B-nn` heading here, and add a row to the table above.

```
ID:        B-nn
Date:
Machine:   polaris | aurora | local
Stage:     configure | build | udf-compile | kernel-jit | run
Commit:    (git rev-parse --short HEAD)
Modules:   (module list)
Command:
Error (first lines that matter):

Notes / suspected cause:
```
