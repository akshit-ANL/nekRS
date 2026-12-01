#if !defined(nekrs_dgComp_hpp_)
#define nekrs_dgComp_hpp_

// Compressible DGSEM plugin (port of CompNek5000).
// See doc/dg/ROADMAP.md for the design and milestones.
//
// Two thermodynamic models:
//   thermo = perfectGas (default)  single-component calorically perfect gas,
//                                  constant gamma and R, no species files
//   thermo = nasa                  multi-species mixture, per-species NASA cp
//                                  fits from aa/h0/s0/mw.dat (CompNek5000)
//
// The plugin owns its own state on meshV. The nekRS fluid solver should be
// disabled in the .par file:
//
//   userSections = DGCOMP
//   [FLUID VELOCITY]
//   solver = none
//
//   [DGCOMP]
//   thermo = perfectGas       # perfectGas | nasa
//   gamma = 1.4               # perfectGas only
//   gasConstant = 287.0       # perfectGas only, specific gas constant R [J/(kg K)]
//   nspec = 2                 # nasa only (required): number of species
//   npa = 5                   # nasa only: NASA polynomial coefficients per species
//   riemannSolver = llf       # llf | hll | hllc | hllcBlend  (CompNek5000 userparam05 = 0..3)
//   blendSw0 = 0.01           # hllcBlend: |dp|/(pL+pR) where HLL starts  (userparam06)
//   blendSw1 = 0.1            # hllcBlend: ... where it is pure HLL, <= blendSw0 means 10 blendSw0 (userparam07)
//   blendSwRho = 0.1          # hllcBlend: density-jump damping at subsonic faces (userparam08)
//   volumeFlux = kep          # kep | ec        (ifVolEC; ec needs npa <= 5)
//   viscous = yes             # ifviscous: BR1 viscous terms
//   boundaryTypeMap = inflow, symmetry, outflowNeumann
//                             # one type per boundary id 1..Nbid (see dgComp::bc below);
//                             # not needed on fully periodic meshes
//   transport = fits          # constant | fits; default fits for nasa, constant for perfectGas
//                             #   fits: Cantera mixture-averaged transport evaluated from its
//                             #   polynomial fits in visc.dat, cond.dat, diff.dat
//                             #   (examples/dgCompHIT/exportTransport.py), no Cantera at run time
//   mu = 1.8e-5               # constant only (required): dynamic viscosity [Pa s]
//   prandtl = 0.72            # constant only: lambda = mu cp(T)/prandtl
//   lewis = 1.0               # constant only: rho D_k = mu/(prandtl lewis)
//   reacting = no             # ifforces
//   splitChemistry = no       # ifsplitchem
//   clip = no                 # ifclip
//   positivityLimiter = no    # ifpplim: Zhang-Shu limiter after each SSPRK3 stage
//                             # (rho, rho Y_k, internal energy, entropy >= s0min);
//                             # nasa needs s0.dat
//   s0min = -1.2e3            # optional: entropy bound of the limiter [J/(kg K)]; by default
//                             # the min of s over the first state set (the restart state
//                             # after a restart); pin it to the value the first run printed
//                             # to keep the same bound across restarts
//   artificialViscosity = no  # ifavisc: entropy viscosity (entrovisc.f), BR1 grad U
//                             # times enmu on every conserved field, zero AV flux at
//                             # boundaries; needs N >= 2; nasa needs s0.dat
//   fullInterfaceLLF = no     # ifIntLLFfull
//   species = O2, N2          # nasa only, optional, names the Y_k output fields
//   dtChem = 2e-9             # chemistry sub-step      (userparam01), reacting only
//   avCstar = 1.0             # entropy viscosity c*    (userparam02)
//   avCmax = 0.3              # entropy viscosity cmax  (userparam03)
//   avP = 0.7                 # entropy viscosity P     (userparam04)
//
// Case-specific inputs (box size, initial state, ...) belong in the case's
// own [CASEDATA] section and are read by the .udf, not by the plugin.
//
// The kernels are compiled with the thermo model and species count baked in
// (p_perfectGas, p_Nspec), so buildKernel reads [DGCOMP] before setup().
//
// Conserved-variable layout, field stride = nrs->fieldOffset:
//   0,1,2      rho*u, rho*v, rho*w   (CompNek5000 U_EQ..W_EQ)
//   3          rho*E                 (E_EQ)
//   4 .. 4+ns  rho*Y_k               (E_EQ+k); perfectGas has ns = 1, field 4 = rho
//
// Primitive layout (see dgComp::prim):
//   rho, u, v, w, p, T, gamma, a, h(=(rhoE+p)/rho), W(mean molar mass), Y_k ...

#include <functional>

#include "nrs.hpp"
#include "nekInterfaceAdapter.hpp"

namespace dgComp
{

// Boundary types, port of CompNek5000 compbc.f. [DGCOMP] boundaryTypeMap
// lists one name per boundary id (nek boundaryID, set in usrdat2 or by the
// mesh), in order 1..Nbid; the CompNek5000 cbc name works as an alias.
// The ghost state keeps the interior gamma; rho E = rho h - p.
//   wall            (W  )  no-slip adiabatic wall: u_ghost = -u
//   symmetry        (SYM)  slip wall / symmetry: normal velocity reflected
//                          (alias slipWall)
//   inflow          (v  )  u, v, w, p, T, Y from setBoundaryData, rho from the EOS
//   inflowPInterior (vvv)  as inflow, p from the interior
//   outflow         (O  )  p from setBoundaryData, rho from the EOS with the
//                          interior T and W, h, u, Y from the interior
//   outflowNeumann  (ON )  ghost = interior (zero gradient)
// BR1 viscous terms: the gradient lift uses the ghost primitives; the face
// flux of the momentum rows is the interior one, energy and species rows
// have zero flux at wall/symmetry and the interior flux at inflow/outflow.
namespace bc
{
constexpr int NONE = 0; // interior or periodic face
constexpr int WALL = 1;
constexpr int SYMMETRY = 2;
constexpr int INFLOW = 3;
constexpr int INFLOW_PINT = 4;
constexpr int OUTFLOW = 5;
constexpr int OUTFLOW_NEUMANN = 6;
} // namespace bc

namespace prim
{
constexpr int RHO = 0;
constexpr int U = 1;
constexpr int V = 2;
constexpr int W = 3;
constexpr int P = 4;
constexpr int T = 5;
constexpr int GAMMA = 6;
constexpr int ASPD = 7;
constexpr int H = 8;
constexpr int WMEAN = 9;
constexpr int Y0 = 10; // first species mass fraction
} // namespace prim

// Thermodynamic data per species, same layout as CompNek5000 (COMPRESS):
//   aa[k*npa + c]  cp refit, cp_k(T) = sum_{c=0}^{npa-1} aa[k*npa+c] T^c  [J/(kg K)]
//   h0[k]          enthalpy at 298.15 K                                   [J/kg]
//   s0[k]          entropy at 298.15 K, 101325 Pa                         [J/(kg K)]
//   mw[k]          molar mass                                             [kg/mol]
struct thermo_t {
  int npa = 5;
  std::vector<dfloat> aa;
  std::vector<dfloat> h0;
  std::vector<dfloat> s0;
  std::vector<dfloat> mw;
};

// Read the CompNek5000 case files from caseDir: aa.dat, h0.dat, s0.dat
// (list-directed, same files the Fortran usrdat reads) and mw.dat (one molar
// mass per species in g/mol, as Cantera's getmolecularweights returns).
// TODO(M2): take mw from the Cantera host bridge instead of mw.dat.
thermo_t readThermo(const std::string &caseDir, int nspec, int npa = 5);

void buildKernel(occa::properties kernelInfo);

// perfectGas: builds the thermo data from gamma and gasConstant.
// nasa: reads aa/h0/s0/mw.dat from the case directory (readThermo).
void setup();

// nasa only: thermo data supplied by the caller.
void setup(const thermo_t &thermo);

bool perfectGas();

// Host conserved state, size Neq()*nrs->fieldOffset, layout as above.
void setSolution(const std::vector<dfloat> &U);

// Build conserved variables from host primitives on meshV nodes:
// velocity (3*fieldOffset), p, T (fieldOffset each), Y (nspec*fieldOffset).
// Y may be left empty when nspec = 1 (Y = 1).
std::vector<dfloat> conservedFromPrimitives(const std::vector<dfloat> &vel,
                                            const std::vector<dfloat> &p,
                                            const std::vector<dfloat> &T,
                                            const std::vector<dfloat> &Y = {});

// Advance o_U by one SSPRK3 step of size dt.
void step(double time, dfloat dt);

// Recompute primitives from o_U (closed form for perfectGas, Newton for T with nasa).
void computePrimitives();

// Largest |u| + a on this mesh, reduced over all ranks.
dfloat maxWaveSpeed();

// [DGCOMP] viscous
bool viscous();

// Evaluate transport from the current primitives and return it: mu, lambda,
// rho D_k as (2 + nspec) fields of fieldOffset. Needs viscous = yes. Call
// after step() or setSolution() to get the end-of-step values (CompNek5000
// vis1, cond1, diff1); the buffer is overwritten by the next step.
occa::memory computeTransport();

// Register the primitives as checkpoint fields. velocity, pressure and
// temperature always keep those names. Density and the mass fractions are
// named only with checkpointEngine = adios, because the nek (.fld) writer
// accepts nothing but scalarNN:
//   adios:     density, Y_<species> ...
//   nek .fld:  scalar00 = density, scalar01.. = Y_k (ParaView: S01, S02, ...)
// speciesNames overrides [DGCOMP] species; with neither, Y_00, Y_01, ...
// With nspec = 1 no mass fraction is written (Y = 1).
// The mapping is printed at setup.
void addCheckpointFields(const std::vector<std::string> &speciesNames = {});

// Restart from a checkpoint written with addCheckpointFields. Returns false
// when [GENERAL] startFrom is not set (set the initial condition then);
// otherwise reads the state, calls setSolution and returns true:
//
//   if (!dgComp::restart()) {
//     dgComp::setSolution(dgComp::conservedFromPrimitives(vel, p, T));
//   }
//
// Call after setup(), with the same speciesNames as addCheckpointFields.
// Reads velocity, temperature, density and Y_k (field names as listed for
// addCheckpointFields; adios for a .bp file, else nek .fld) and rebuilds
// rho u, rho E(T, Y, u) and rho Y_k from the stored density; pressure is
// only compared against rho R T / W and the max relative difference printed.
// startFrom = file+step=N picks the step of an adios file; time= and int
// behave as in nekRS, a field selection is ignored. Only the first file of a
// list is read. nekRS has already set the start time from the file.
// Not carried across a restart:
//   - FP32 checkpoints (checkpointPrecision = 32, the nekRS default) lose
//     ~1e-7 of the state; use checkpointPrecision = 64 for restart files.
//     A p difference above 1e-10 is reported as a warning.
//   - The limiter's s0min is recomputed from the restart state unless
//     [DGCOMP] s0min is set.
//   - The entropy-viscosity d(rho s)/dt history starts over (the first step
//     after a restart is treated like the first step of a run).
bool restart(const std::vector<std::string> &speciesNames = {});

// Boundary data for inflow and outflow faces, set once after setup().
// The callback is called before every RHS evaluation (each SSPRK3 stage, at
// the stage time) and fills o_bcData on the trace:
//   o_bcData[sk + c*faceStride()], sk = 0 .. Ntrace()-1, c =
//     0, 1, 2  u, v, w
//     3        p
//     4        T
//     5 + k    Y_k (ignored with nspec = 1, Y = 1)
// Trace node sk = (e*Nfaces + f)*Nfp + n lies at o_faceCoords()
// (x, y, z with the same stride) and has the type o_boundaryType()[sk]
// (dgComp::bc, int). Only inflow nodes (all fields), inflowPInterior nodes
// (all but p) and outflow nodes (p only) are read; filling every node is fine.
// The buffer starts at zero and keeps its values between calls.
using boundaryDataFunc = std::function<void(double time, occa::memory o_bcData)>;
void setBoundaryData(boundaryDataFunc f);
occa::memory o_boundaryType();
occa::memory o_faceCoords();
dlong faceStride();
dlong Ntrace();

int Nspec();
int Neq();
int Nprim();
occa::memory o_U();
occa::memory o_prim();

// [DGCOMP] artificialViscosity
bool artificialViscosity();

// Entropy viscosity enmu (fieldOffset) from the last RHS evaluation, i.e.
// the third SSPRK3 stage of the last step. Needs artificialViscosity = yes.
occa::memory o_avViscosity();

} // namespace dgComp

#endif
