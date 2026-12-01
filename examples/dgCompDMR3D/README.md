# dgCompDMR3D: double Mach reflection with the dgComp plugin

This is the nekRS port of the CompNek5000 case `dg_examples/dmr2d` (Woodward & Colella 1984), on a slab one element thick:
- A Mach `[CASEDATA] mach` shock hits a reflecting wall at 60 degrees. The wall starts at x = 1/6 on the bottom boundary.
- Single-component perfect gas, nondimensional: pre-shock rho0 = gamma = 1.4, p0 = 1, u = 0, R = 1 (so a0 = 1).
- Domain [0,4] x [0,1] x [0,1/24], 96 x 24 x 1 elements, N = 3 (the dmr2d x-y mesh).
- dt = 5e-5, endTime = 0.2, a checkpoint every 0.02.

It is the first dgComp case with real (non-periodic) boundaries: inflow, outflow and a slip wall.

**Status: builds and runs at Mach 2. Mach 10 failed at step 5 without shock capturing (2026-11-30, Polaris). The positivity limiter is now on in the par file (written 2026-12-01, not compiled yet); artificial viscosity is not ported.**
- Boundary conditions: inflow, symmetry (slip wall) and Neumann outflow, through `[DGCOMP] boundaryTypeMap` (see [Boundaries](#boundaries)).
- The inflow data is the exact moving-shock state at each stage time. It is computed on the GPU by `dmrState` in `dgCompDMR3D.oudf`, which the udf includes inside `#ifdef __okl__`. The same kernel writes the initial condition.
- **Positivity limiter on, no artificial viscosity yet.** dmr2d runs with both. Without either, Mach 10 lost positivity near the shock within a few steps: the first run aborted at step 5 with `Unreasonable FLUID CFL (value: inf)`. `positivityLimiter = yes` (Zhang-Shu, after every SSPRK3 stage) keeps rho, rho e and rho (s - s0min) positive at every node, but it does not damp the oscillations at the shock, so Mach 10 may still need AV. The par file keeps `mach = 2`; raise it step by step.
- No CFL control: dt is fixed. With Ms = 10 the post-shock |u| + a is 8.25 + 4.52 = 12.8, so dt = 5e-5 gives dt (|u| + a) N / h = 0.05 (h = 1/24, N = 3), as in dmr2d. The udf prints max(|u| + a) at startup, and min(rho), min(p) and max(|u| + a) for steps 1-20, every 100 steps, and at any step where min(rho) or min(p) is not positive.
- No restart yet: the udf aborts when a restart file is given.

### Differences from dmr2d

| | dmr2d (CompNek5000) | dgCompDMR3D (this case) |
|---|---|---|
| geometry | 2D | slab one element thick, symmetry on both z faces |
| interface flux | LLF (`userparam05 = 0`) | HLL (`riemannSolver = hll`; set `llf` to match) |
| volume flux | KEP (`ifVolEC = .false.`) | entropy conserving (`volumeFlux = ec`; set `kep` to match) |
| shock capturing | AV + positivity limiter | positivity limiter only (AV not ported yet) |
| Mach number | 10 | `[CASEDATA] mach`, 2 in the par file until AV is ported |

The z direction carries no flow: w = 0 initially and in the inflow data, and the z faces are symmetry faces.

## Parameters

`[DGCOMP]` is read by the plugin. `thermo` must be `perfectGas`; the udf checks this. `gamma` and `gasConstant` are also read by the udf, for the exact state.

`[CASEDATA]` is read by `dgCompDMR3D.udf` in `UDF_Setup0`:

| key | meaning | default |
|---|---|---|
| `mach` | shock Mach number Ms, must be > 1 | 10 |

Post-shock state (normal-shock relations, printed at startup):
- rho1 = rho0 (gamma+1) Ms^2 / ((gamma-1) Ms^2 + 2)
- p1 = 1 + 2 gamma/(gamma+1) (Ms^2 - 1)
- |u1| = Ms (1 - rho0/rho1), directed 30 degrees below the x axis
- Ms = 10: rho1 = 8, p1 = 116.5, |u1| = 8.25. Ms = 2: rho1 = 3.73, p1 = 4.5, |u1| = 1.25.

The gas is post-shock where x < 1/6 + (y + 2 Ms t)/sqrt(3), and T = p/(rho R).

## Boundaries

`genbox` sets the character bcs, and `usrdat2` in `dgCompDMR3D.usr` turns them into boundary ids. The split of the bottom boundary at x = 1/6 is the same as in dmr2d `usrdat2`. x = 1/6 is an element edge (h = 1/24), so every bottom face is either all inflow or all wall.

| boundary | genbox bc | id | `[DGCOMP] boundaryTypeMap` | ghost state |
|---|---|---|---|---|
| left (x = 0), top (y = 1) | `v  ` | 1 | `inflow` | exact state at the stage time (top follows the shock) |
| bottom, x < 1/6 | `SYM` | 1 | `inflow` | exact post-shock state |
| bottom, x > 1/6 (wall) | `SYM` | 2 | `symmetry` | mirrored normal velocity |
| z faces | `SYM` | 2 | `symmetry` | mirrored normal velocity |
| right (x = 4) | `O  ` | 3 | `outflowNeumann` | interior state |

- `[FLUID VELOCITY] boundaryTypeMap = none, none, none` gives nekRS one entry per id. With `solver = none` nekRS does not use these; dgComp reads only `[DGCOMP] boundaryTypeMap`.
- The inflow data goes through `dgComp::setBoundaryData`. Before each RHS evaluation the plugin calls the udf lambda with the stage time and its boundary data array (u, v, w, p, T, then Y_k for mixtures, stride `dgComp::faceStride()`). The lambda runs `dmrState` on the trace node coordinates `dgComp::o_faceCoords()`.

## Mesh

```bash
genbox <<< input.box
```

```bash
gencon dgCompDMR3D.re2    # optional; nekRS can also build connectivity with parRSB
```

`genbox` writes `box.re2`. Rename it to `dgCompDMR3D.re2`.

## Run

Use the separate dg_dev install, not the other project's nekRS:

```bash
export NEKRS_HOME=$HOME/.local/nekrs-dg
```

```bash
nekrs --setup dgCompDMR3D --build-only <nranks>
```

```bash
mpiexec -n <nranks> nekrs --setup dgCompDMR3D
```

96 x 24 = 2304 elements: up to a few GPUs.

## Output

The par file uses the nekRS default `checkpointEngine = nek`, so the run writes `.fld` files with velocity, pressure, temperature and density. Density is `scalar00` (ParaView S01). With `thermo = perfectGas` no mass fraction is written. Set `checkpointEngine = adios` for named fields (see `examples/dgCompHIT/README.md`).

To compare with dmr2d, plot density at t = 0.2 on a z slice, over [0,3] x [0,1] as Woodward & Colella do. The Mach stem, the triple point and the slip line should match the dmr2d run with the same Mach number and fluxes. dmr2d also has AV, so it will be smoother at the shocks.

When the limiter is on, the plugin prints `dgComp: positivity limiter s0min=...` at startup: the minimum entropy of the initial state, which the limiter keeps rho (s - s0min) above.
