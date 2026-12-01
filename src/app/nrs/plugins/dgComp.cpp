#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>

#include "nrs.hpp"
#include "nekInterfaceAdapter.hpp"
#include "udf.hpp"
#include "linAlg.hpp"

#include "dgComp.hpp"

// Status: primitives (perfect gas, or NASA mixture with Newton for T),
// trace gather and face exchange, KEP or EC flux-differencing volume term,
// LLF / HLL / HLLC / blended interface flux, BR1 viscous terms with constant
// or Cantera-fit (mixture-averaged) transport, SSPRK3 and the wave-speed
// reduction, boundary conditions (compbc.f types, inviscid and BR1), the
// Zhang-Shu positivity limiter after each SSPRK3 stage, and entropy-viscosity
// artificial viscosity, and restart from a checkpoint (dgComp::restart).
// The device code is in kernels/dgComp*.okl, one kernel request per file
// (see buildKernel), with shared helpers in kernels/dgCompCommon.okl.hpp.
// Not yet: chemistry, adaptive dt.
// See doc/dg/ROADMAP.md.

namespace
{

constexpr dfloat Ru = 8.3144598; // J/(mol K), same value as CompNek5000

nrs_t *_nrs = nullptr;
mesh_t *mesh = nullptr;

// [DGCOMP] thermo = perfectGas (single component, default) | nasa (mixture)
bool isPerfectGas = true;
dfloat gammaGas = 1.4; // perfectGas only
dfloat Rgas = 287.0;   // perfectGas only, J/(kg K)

int nspec = 0;
int npa = 5;
int nEq = 0;
int nPrim = 0;
int nTrace = 0;
// BR1: gradient variables u, v, w, T (+ X_k for nspec > 1) and viscous-flux
// rows (3 momentum, energy, + rho Y_k for nspec > 1); same count
int nVisc = 0;

dlong fieldOffset = 0;
dlong faceOffset = 0;

struct options_t {
  // 0 LLF, 1 HLL, 2 HLLC, 3 HLLC blended into HLL (CompNek5000 userparam05)
  int riemannSolver = 0;
  int volumeFlux = 0; // 0 KEP (Pirozzoli), 1 EC (Gouasmi)
  // riemann.f blend switch: alpha ramps 0 -> 1 as |dp|/(pL+pR) goes from
  // blendSw0 to blendSw1, damped by |drho|/(rhoL+rhoR) / blendSwRho at
  // subsonic faces
  dfloat blendSw0 = 0.01;
  dfloat blendSw1 = 0; // <= blendSw0 means 10 blendSw0
  dfloat blendSwRho = 0.1;
  bool viscous = false;
  bool reacting = false;
  bool splitChemistry = false;
  bool clip = false;
  bool positivityLimiter = false;
  bool artificialViscosity = false;
  bool fullInterfaceLLF = false;

  // viscous = yes: transport = constant (mu, prandtl, lewis) or fits
  // (Cantera mixture-averaged fits from visc.dat, cond.dat, diff.dat)
  int transport = 0; // 0 constant, 1 fits
  dfloat mu = 0;
  dfloat prandtl = 0.72;
  dfloat lewis = 1.0;

  // CompNek5000 userparam01..04 (base.par of compHIT)
  dfloat dtChem = 0;    // uparam(1), chemistry sub-step (M4)
  dfloat avCstar = 1.0; // uparam(2), entropy-viscosity c*  (M3)
  dfloat avCmax = 0.3;  // uparam(3), entropy-viscosity cmax (M3)
  dfloat avP = 0.7;     // uparam(4), entropy-viscosity P   (M3)
} opt;

occa::memory o_Ucons; // conserved state
occa::memory o_U0;    // state at the start of the step
occa::memory o_rhs;   // dU/dt
occa::memory o_primv; // primitives
occa::memory o_faceM; // own trace, nTrace fields of faceOffset
occa::memory o_faceP; // M + P after the face exchange
occa::memory o_faceFlux; // lifted interface flux, nEq fields of faceOffset
occa::memory o_lambda;   // |u| + a at every node (maxWaveSpeed)
oogs_t *gshFace = nullptr;

// thermodynamic data, per species
occa::memory o_bi; // internal-energy polynomial, nspec*(npa+1)
occa::memory o_aa; // cp polynomial, nspec*npa
occa::memory o_mw; // molecular weight
occa::memory o_s0; // entropy at 298.15 K, 101325 Pa (limiter and AV)

// positivity limiter: global min of the entropy at the first setSolution
// (compvar.f s0min), or [DGCOMP] s0min when set (keeps the bound of the
// original run across a restart)
dfloat s0min = 0;
bool s0minSet = false;

// boundary conditions (compbc.f), per trace node
dlong nTraceNodes = 0;   // Nelements*Nfaces*Nfp
bool hasBoundary = false; // any boundary face on any rank
occa::memory o_bcType;    // dgComp::bc code, int, nTraceNodes
occa::memory o_xyzFace;   // x, y, z of the trace nodes, 3 fields of faceOffset
occa::memory o_bcData;    // u, v, w, p, T, Y_k from the case, (5 + nspec) fields
dgComp::boundaryDataFunc bcDataFunc;
bool bcChecked = false;

// viscous terms (allocated only with viscous = yes)
occa::memory o_trans;  // mu, lambda, rho D_k: (2 + nspec) fields
occa::memory o_grad;   // BR1 gradients, 3*nVisc fields, row 3g+d
occa::memory o_vflux;  // viscous fluxes, 3*nVisc fields, row 3q+d
occa::memory o_vfaceM; // F_q.n_M on the trace, nVisc fields of faceOffset
occa::memory o_vfaceP; // F_M.n_M + F_P.n_P after the exchange
occa::memory o_viscFit; // transport fits, 5 per species (pair)
occa::memory o_condFit;
occa::memory o_diffFit;
oogs_t *gshVisc = nullptr;

// entropy viscosity (allocated only with artificialViscosity = yes)
occa::memory o_enhe;   // element size h (eval_enhe), Nelements
occa::memory o_rhoS;   // rho*s at the current stage
occa::memory o_rhoS1;  // rho*s at the start of this step (U^n)
occa::memory o_rhoS2;  // rho*s at the start of the previous step
occa::memory o_avDev;  // rho*s minus its element average
occa::memory o_enmu;   // entropy viscosity
occa::memory o_avFlux; // enmu grad U_b, 3*nEq fields, row 3b+d
occa::memory o_avFaceM; // F_b.n_M on the trace, nEq fields of faceOffset
occa::memory o_avFaceP; // F_M.n_M + F_P.n_P after the exchange
oogs_t *gshAV = nullptr;
int avStep = 0;   // steps taken (istep in eval_enmu)
dfloat avDt = 0;  // dt of the current step

// kernels, grouped by .okl file (see buildKernel)
occa::kernel primitivesKernel; // dgComp
occa::kernel conservedKernel;
occa::kernel conservedRhoKernel;
occa::kernel traceGatherKernel;
occa::kernel ssprkStageKernel;
occa::kernel waveSpeedKernel;
occa::kernel volumeRhsKernel; // dgCompVolume
occa::kernel surfaceFluxKernel; // dgCompSurface
occa::kernel surfaceLiftKernel;
occa::kernel boundaryStateKernel; // dgCompBoundary
occa::kernel viscBoundaryKernel;
occa::kernel transportKernel; // dgCompViscous
occa::kernel viscGradKernel;
occa::kernel viscFluxKernel;
occa::kernel viscTraceGatherKernel;
occa::kernel viscDivKernel;
occa::kernel entropyKernel; // dgCompLimiter
occa::kernel limiterKernel;
occa::kernel avRhoSKernel; // dgCompAV
occa::kernel avDeviationKernel;
occa::kernel avViscosityKernel;
occa::kernel avGradKernel;
occa::kernel avBoundaryKernel;
occa::kernel avDivKernel;

bool buildKernelCalled = false;
bool setupCalled = false;

std::string toLower(std::string s)
{
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
  return s;
}

bool parFlag(const std::string &key, bool defaultValue)
{
  std::string val;
  if (!platform->par->extract("dgcomp", key, val)) {
    return defaultValue;
  }
  val = toLower(val);
  return val == "yes" || val == "true" || val == "on" || val == "1";
}

std::string parString(const std::string &key, const std::string &defaultValue)
{
  std::string val;
  if (!platform->par->extract("dgcomp", key, val)) {
    return defaultValue;
  }
  return toLower(val);
}

void readOptions()
{
  const auto riemann = parString("riemannsolver", "llf");
  const std::vector<std::string> riemannNames = {"llf", "hll", "hllc", "hllcblend"};
  const auto it = std::find(riemannNames.begin(), riemannNames.end(), riemann);
  nekrsCheck(it == riemannNames.end(),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "[DGCOMP] riemannSolver = %s is not supported (llf | hll | hllc | hllcBlend)\n",
             riemann.c_str());
  opt.riemannSolver = static_cast<int>(it - riemannNames.begin());

  // CompNek5000 userparam06..08, with the same fallbacks as riemann.f
  opt.blendSw1 = 0;
  platform->par->extract("dgcomp", "blendsw0", opt.blendSw0);
  platform->par->extract("dgcomp", "blendsw1", opt.blendSw1);
  platform->par->extract("dgcomp", "blendswrho", opt.blendSwRho);
  if (!(opt.blendSw0 > 0)) {
    opt.blendSw0 = 0.01;
  }
  if (!(opt.blendSw1 > opt.blendSw0)) {
    opt.blendSw1 = 10 * opt.blendSw0;
  }
  if (!(opt.blendSwRho > 0)) {
    opt.blendSwRho = 0.1;
  }

  const auto vflux = parString("volumeflux", "kep");
  nekrsCheck(vflux != "kep" && vflux != "ec",
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "[DGCOMP] volumeFlux = %s is not supported (kep | ec)\n",
             vflux.c_str());
  opt.volumeFlux = (vflux == "ec") ? 1 : 0;

  opt.viscous = parFlag("viscous", false);
  opt.reacting = parFlag("reacting", false);
  opt.splitChemistry = parFlag("splitchemistry", false);
  opt.clip = parFlag("clip", false);
  opt.positivityLimiter = parFlag("positivitylimiter", false);
  opt.artificialViscosity = parFlag("artificialviscosity", false);
  opt.fullInterfaceLLF = parFlag("fullinterfacellf", false);

  const auto transport = parString("transport", isPerfectGas ? "constant" : "fits");
  nekrsCheck(transport != "constant" && transport != "fits",
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "[DGCOMP] transport = %s is not supported (constant | fits)\n",
             transport.c_str());
  opt.transport = (transport == "fits") ? 1 : 0;
  platform->par->extract("dgcomp", "mu", opt.mu);
  platform->par->extract("dgcomp", "prandtl", opt.prandtl);
  platform->par->extract("dgcomp", "lewis", opt.lewis);
  nekrsCheck(opt.viscous && opt.transport == 0 && !(opt.mu > 0),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "[DGCOMP] viscous = yes with transport = constant needs mu > 0");
  nekrsCheck(opt.viscous && opt.transport == 0 && (!(opt.prandtl > 0) || !(opt.lewis > 0)),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "[DGCOMP] prandtl and lewis must be > 0");

  // keys missing from the par file keep the defaults above
  platform->par->extract("dgcomp", "dtchem", opt.dtChem);
  platform->par->extract("dgcomp", "avcstar", opt.avCstar);
  platform->par->extract("dgcomp", "avcmax", opt.avCmax);
  platform->par->extract("dgcomp", "avp", opt.avP);

  // limiter entropy bound; without it setSolution takes the min over the
  // first state set, which after a restart is the restart state
  if (platform->par->extract("dgcomp", "s0min", s0min)) {
    nekrsCheck(!std::isfinite(s0min),
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "%s\n",
               "[DGCOMP] s0min must be a finite number");
    s0minSet = true;
    if (platform->comm.mpiRank() == 0 && opt.positivityLimiter) {
      printf("dgComp: positivity limiter s0min=%.17g J/(kg K) from [DGCOMP] s0min\n", s0min);
    }
  }

  nekrsCheck(opt.reacting && opt.dtChem <= 0,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "[DGCOMP] reacting = yes needs dtChem > 0 (CompNek5000 userparam01)");
}

// [DGCOMP] species = O2, N2 (comma or space separated). The par reader
// lower-cases values, so the names are upper-cased back (O2, N2, H2O, OH).
std::vector<std::string> speciesNamesFromPar()
{
  std::vector<std::string> names;
  std::string val;
  if (!platform->par->extract("dgcomp", "species", val)) {
    return names;
  }
  std::replace(val.begin(), val.end(), ',', ' ');
  std::istringstream ss(val);
  for (std::string s; ss >> s;) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::toupper(c); });
    names.push_back(s);
  }
  return names;
}

// Checkpoint field names of the scalars, density first, then one mass
// fraction per species (none for nspec = 1, where Y = 1). named = true gives
// the adios names (density, Y_<species>), false the .fld names (scalar00,
// scalar01, ...). Used by addCheckpointFields and restart, so both agree.
// Each entry is {field name, label, prim index}.
struct checkpointScalar {
  std::string field;
  std::string label;
  int prim;
};

std::vector<checkpointScalar> checkpointScalars(const std::vector<std::string> &speciesNames, bool named)
{
  const int nY = (nspec == 1) ? 0 : nspec;

  auto names = speciesNames.empty() ? speciesNamesFromPar() : speciesNames;
  if (names.empty()) {
    for (int k = 0; k < nY; k++) {
      names.push_back(scalarDigitStr(k));
    }
  }
  nekrsCheck(nY > 0 && names.size() != static_cast<size_t>(nspec),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp: %zu species names given, nspec = %d\n",
             names.size(),
             nspec);

  std::vector<checkpointScalar> scalars = {{"", "density", dgComp::prim::RHO}};
  for (int k = 0; k < nY; k++) {
    scalars.push_back({"", "Y_" + names[k], dgComp::prim::Y0 + k});
  }
  for (int i = 0; i < static_cast<int>(scalars.size()); i++) {
    scalars[i].field = named ? scalars[i].label : "scalar" + scalarDigitStr(i);
  }
  return scalars;
}

const char *bcName(int type)
{
  switch (type) {
  case dgComp::bc::WALL:
    return "wall";
  case dgComp::bc::SYMMETRY:
    return "symmetry";
  case dgComp::bc::INFLOW:
    return "inflow";
  case dgComp::bc::INFLOW_PINT:
    return "inflowPInterior";
  case dgComp::bc::OUTFLOW:
    return "outflow";
  case dgComp::bc::OUTFLOW_NEUMANN:
    return "outflowNeumann";
  default:
    return "none";
  }
}

// [DGCOMP] boundaryTypeMap, one entry per boundary id 1..Nbid (comma or space
// separated, already lower-cased by the par reader). CompNek5000 cbc names
// are accepted as aliases.
std::vector<int> boundaryTypeMapFromPar(int Nbid)
{
  std::vector<int> map;
  std::string val;
  if (!platform->par->extract("dgcomp", "boundarytypemap", val)) {
    nekrsCheck(Nbid > 0,
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "dgComp: mesh has %d boundary ids but [DGCOMP] boundaryTypeMap is missing\n",
               Nbid);
    return map;
  }

  const std::vector<std::pair<std::vector<std::string>, int>> names = {
      {{"wall", "w"}, dgComp::bc::WALL},
      {{"symmetry", "slipwall", "sym"}, dgComp::bc::SYMMETRY},
      {{"inflow", "v"}, dgComp::bc::INFLOW},
      {{"inflowpinterior", "vvv"}, dgComp::bc::INFLOW_PINT},
      {{"outflow", "o"}, dgComp::bc::OUTFLOW},
      {{"outflowneumann", "on"}, dgComp::bc::OUTFLOW_NEUMANN},
  };

  std::replace(val.begin(), val.end(), ',', ' ');
  std::istringstream ss(val);
  for (std::string s; ss >> s;) {
    int type = dgComp::bc::NONE;
    for (const auto &[aliases, t] : names) {
      if (std::find(aliases.begin(), aliases.end(), s) != aliases.end()) {
        type = t;
      }
    }
    nekrsCheck(type == dgComp::bc::NONE,
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "[DGCOMP] boundaryTypeMap: unknown type %s (wall | symmetry | inflow | inflowPInterior | "
               "outflow | outflowNeumann)\n",
               s.c_str());
    map.push_back(type);
  }

  nekrsCheck(static_cast<int>(map.size()) != Nbid,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "[DGCOMP] boundaryTypeMap has %zu entries, the mesh has %d boundary ids\n",
             map.size(),
             Nbid);
  return map;
}

std::vector<dfloat> readList(const std::string &fileName, size_t n)
{
  std::ifstream f(fileName);
  nekrsCheck(!f.is_open(), platform->comm.mpiComm(), EXIT_FAILURE, "cannot open %s\n", fileName.c_str());

  // Fortran list-directed files may use D exponents.
  std::string txt((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
  std::replace(txt.begin(), txt.end(), 'D', 'E');
  std::replace(txt.begin(), txt.end(), 'd', 'e');
  std::replace(txt.begin(), txt.end(), ',', ' ');

  std::istringstream is(txt);
  std::vector<dfloat> v;
  double x;
  while (v.size() < n && is >> x) {
    v.push_back(x);
  }
  nekrsCheck(v.size() != n,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s: expected %zu values, found %zu\n",
             fileName.c_str(),
             n,
             v.size());
  return v;
}

// Port of compvar.f::get_bi. Internal energy of species k:
//   u_k(T) = sum_{c=0}^{npa} bi[k*(npa+1)+c] T^c
std::vector<dfloat> computeBi(const dgComp::thermo_t &th)
{
  std::vector<dfloat> bi(nspec * (npa + 1));
  for (int k = 0; k < nspec; k++) {
    const dfloat *a = th.aa.data() + k * npa;
    dfloat sum1 = 0;
    for (int c = 0; c < npa; c++) {
      sum1 += a[c] * std::pow(298.15, c + 1) / (c + 1);
    }
    dfloat *b = bi.data() + k * (npa + 1);
    b[0] = th.h0[k] - sum1;
    b[1] = a[0] - Ru / th.mw[k];
    for (int c = 2; c <= npa; c++) {
      b[c] = a[c - 1] / c;
    }
  }
  return bi;
}

// Single species with constant cp = gamma R/(gamma-1) and W = Ru/R, so the
// shared EOS code gives p = rho R T. bi is set directly in setupImpl.
dgComp::thermo_t perfectGasThermo()
{
  dgComp::thermo_t th;
  th.npa = 1;
  th.aa = {gammaGas * Rgas / (gammaGas - 1)};
  th.h0 = {0};
  th.s0 = {0};
  th.mw = {Ru / Rgas};
  return th;
}

void setupImpl(const dgComp::thermo_t &th); // defined after dgComp::setup

void checkBuilt()
{
  nekrsCheck(!buildKernelCalled,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::buildKernel was not called (include dgComp.hpp in the .udf)");
}

bool checkpointFieldsAdded = false;

bool writeThroughFluid()
{
  return _nrs->fluid && platform->options.compareArgs(upperCase(_nrs->fluid->name) + " CHECKPOINTING", "TRUE");
}

void copyToFluid()
{
  if (!checkpointFieldsAdded || !writeThroughFluid()) {
    return;
  }
  using namespace dgComp;
  auto &fluid = _nrs->fluid;
  for (int d = 0; d < 3; d++) {
    fluid->o_U.copyFrom(o_primv, mesh->Nlocal, d * fluid->fieldOffset, (prim::U + d) * fieldOffset);
  }
  fluid->o_P.copyFrom(o_primv, mesh->Nlocal, 0, prim::P * fieldOffset);
}

void checkReady(const char *caller)
{
  nekrsCheck(!setupCalled || !buildKernelCalled,
             MPI_COMM_SELF,
             EXIT_FAILURE,
             "dgComp::%s called prior to dgComp::setup()!\n",
             caller);
}

// transport properties mu, lambda, rho D_k from o_primv into o_trans
// (compvar.f vis1, cond1, diff1)
void evaluateTransport()
{
  transportKernel(mesh->Nlocal,
                  fieldOffset,
                  opt.transport,
                  opt.mu,
                  opt.prandtl,
                  opt.lewis,
                  o_aa,
                  o_mw,
                  o_viscFit,
                  o_condFit,
                  o_diffFit,
                  o_primv,
                  o_trans);
}

// global trace-node count per dgComp::bc type, filled in setupImpl
hlong bcNodeCount[7] = {0, 0, 0, 0, 0, 0, 0};

// First RHS: inflow/outflow nodes need a setBoundaryData callback.
void checkBoundaryData()
{
  using namespace dgComp;
  const hlong needData = bcNodeCount[bc::INFLOW] + bcNodeCount[bc::INFLOW_PINT] + bcNodeCount[bc::OUTFLOW];
  nekrsCheck(needData > 0 && !bcDataFunc,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp: %lld inflow/outflow trace nodes but no dgComp::setBoundaryData callback\n",
             static_cast<long long>(needData));
  bcChecked = true;
}

// dU/dt = volume + surface terms (advect.f::advect, inviscid part).
// Assumes o_primv is current for o_Ucons.
void computeRhs(double time)
{
  traceGatherKernel(mesh->Nelements, fieldOffset, faceOffset, mesh->o_vmapM, o_Ucons, o_primv, o_faceM);
  o_faceP.copyFrom(o_faceM, nTrace * faceOffset);
  oogs::startFinish(o_faceP, nTrace, faceOffset, ogsDfloat, ogsAdd, gshFace);

  // Boundary faces are not paired by the exchange; give them M + ghost
  // (compbc.f) in every trace field, so the interface flux and the BR1
  // gradient lift below see the ghost as the P state.
  if (hasBoundary) {
    if (!bcChecked) {
      checkBoundaryData();
    }
    if (bcDataFunc) {
      bcDataFunc(time, o_bcData);
    }
    boundaryStateKernel(nTraceNodes, faceOffset, o_bcType, mesh->o_sgeo, o_mw, o_bi, o_bcData, o_faceM, o_faceP);
  }

  // KEP or EC flux differencing (advect_volInt); sets o_rhs
  volumeRhsKernel(mesh->Nelements,
                  fieldOffset,
                  opt.volumeFlux,
                  mesh->o_vgeo,
                  mesh->o_D,
                  o_mw,
                  o_bi,
                  o_primv,
                  o_rhs);

  // interface flux (advect_interface / advect_interface_riemann) on every
  // face, boundary faces against the ghost state, then lift into o_rhs
  surfaceFluxKernel(nTraceNodes,
                    faceOffset,
                    opt.riemannSolver,
                    static_cast<int>(opt.fullInterfaceLLF),
                    opt.blendSw0,
                    opt.blendSw1,
                    opt.blendSwRho,
                    mesh->o_sgeo,
                    o_faceM,
                    o_faceP,
                    o_faceFlux);
  surfaceLiftKernel(mesh->Nelements, fieldOffset, faceOffset, o_faceFlux, o_rhs);

  // entropy viscosity (entrovisc.f::entrovisc), between advect and viscous
  // as in getdgrhs
  if (opt.artificialViscosity) {
    avRhoSKernel(mesh->Nlocal, fieldOffset, o_mw, o_aa, o_s0, o_primv, o_rhoS);
    avDeviationKernel(mesh->Nelements, fieldOffset, mesh->o_vgeo, o_rhoS, o_avDev);
    const dfloat maxSt = platform->linAlg->amax(mesh->Nlocal, o_avDev, platform->comm.mpiComm());

    avViscosityKernel(mesh->Nelements,
                      fieldOffset,
                      faceOffset,
                      static_cast<int>(avStep > 1),
                      avDt,
                      maxSt,
                      opt.avCstar,
                      opt.avCmax,
                      opt.avP,
                      mesh->o_vgeo,
                      mesh->o_sgeo,
                      mesh->o_D,
                      o_enhe,
                      o_rhoS,
                      o_rhoS1,
                      o_rhoS2,
                      o_primv,
                      o_faceM,
                      o_faceP,
                      o_enmu);

    // enmu * BR1 grad(U_b) (liftGrad on the conserved trace exchanged above)
    for (int b = 0; b < nEq; b++) {
      avGradKernel(mesh->Nelements,
                   fieldOffset,
                   faceOffset,
                   b,
                   mesh->o_vgeo,
                   mesh->o_sgeo,
                   mesh->o_D,
                   o_Ucons,
                   o_faceM,
                   o_faceP,
                   o_enmu,
                   o_avFlux,
                   o_avFaceM);
    }
    o_avFaceP.copyFrom(o_avFaceM, nEq * faceOffset);
    oogs::startFinish(o_avFaceP, nEq, faceOffset, ogsDfloat, ogsAdd, gshAV);
    if (hasBoundary) {
      avBoundaryKernel(nTraceNodes, faceOffset, o_bcType, o_avFaceM, o_avFaceP);
    }

    // weak divergence (divQ_weak), added to o_rhs
    for (int b = 0; b < nEq; b++) {
      avDivKernel(mesh->Nelements,
                  fieldOffset,
                  faceOffset,
                  b,
                  mesh->o_vgeo,
                  mesh->o_sgeo,
                  mesh->o_D,
                  o_avFlux,
                  o_avFaceM,
                  o_avFaceP,
                  o_rhs);
    }
  }

  if (opt.viscous) {
    evaluateTransport();

    // BR1 gradients (liftGrad), from the primitive trace exchanged above
    for (int g = 0; g < nVisc; g++) {
      viscGradKernel(mesh->Nelements,
                     fieldOffset,
                     faceOffset,
                     g,
                     mesh->o_vgeo,
                     mesh->o_sgeo,
                     mesh->o_D,
                     o_mw,
                     o_primv,
                     o_faceM,
                     o_faceP,
                     o_grad);
    }

    // viscous fluxes (viscous.f) and their central face average
    viscFluxKernel(mesh->Nlocal, fieldOffset, o_bi, o_mw, o_primv, o_trans, o_grad, o_vflux);
    viscTraceGatherKernel(mesh->Nelements, fieldOffset, faceOffset, mesh->o_vmapM, mesh->o_sgeo, o_vflux, o_vfaceM);
    o_vfaceP.copyFrom(o_vfaceM, nVisc * faceOffset);
    oogs::startFinish(o_vfaceP, nVisc, faceOffset, ogsDfloat, ogsAdd, gshVisc);
    if (hasBoundary) {
      // interior flux for momentum, zero or interior flux for energy/species
      viscBoundaryKernel(nTraceNodes, faceOffset, o_bcType, o_vfaceM, o_vfaceP);
    }

    // weak divergence (divQ_weak), added to o_rhs
    for (int q = 0; q < nVisc; q++) {
      viscDivKernel(mesh->Nelements,
                    fieldOffset,
                    faceOffset,
                    q,
                    mesh->o_vgeo,
                    mesh->o_sgeo,
                    mesh->o_D,
                    o_vflux,
                    o_vfaceM,
                    o_vfaceP,
                    o_rhs);
    }
  }

  // TODO(M4): unsplit chemistry source when reacting && !splitChemistry
}

} // namespace

dgComp::thermo_t dgComp::readThermo(const std::string &caseDir, int ns, int na)
{
  thermo_t th;
  th.npa = na;
  th.aa = readList(caseDir + "/aa.dat", ns * na);
  th.h0 = readList(caseDir + "/h0.dat", ns);
  th.s0 = readList(caseDir + "/s0.dat", ns);
  th.mw = readList(caseDir + "/mw.dat", ns);
  for (auto &w : th.mw) {
    w *= 1e-3; // g/mol -> kg/mol, as CompNek5000 usrdat does
  }
  return th;
}

void dgComp::buildKernel(occa::properties kernelInfo)
{
  const auto thermo = parString("thermo", "perfectgas");
  nekrsCheck(thermo != "perfectgas" && thermo != "nasa",
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "[DGCOMP] thermo = %s is not supported (perfectGas | nasa)\n",
             thermo.c_str());
  isPerfectGas = (thermo == "perfectgas");

  if (isPerfectGas) {
    nspec = 1;
    platform->par->extract("dgcomp", "nspec", nspec);
    nekrsCheck(nspec != 1,
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "%s\n",
               "[DGCOMP] thermo = perfectGas is single-component, nspec must be 1 (use thermo = nasa for "
               "mixtures)");
    npa = 1; // cp constant
    platform->par->extract("dgcomp", "gamma", gammaGas);
    platform->par->extract("dgcomp", "gasconstant", Rgas);
    nekrsCheck(!(gammaGas > 1) || !(Rgas > 0),
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "[DGCOMP] perfectGas needs gamma > 1 and gasConstant > 0 (got %g, %g)\n",
               gammaGas,
               Rgas);
  } else {
    nekrsCheck(!platform->par->extract("dgcomp", "nspec", nspec) || nspec < 1,
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "%s\n",
               "[DGCOMP] thermo = nasa needs nspec (and userSections = DGCOMP in the par file)");
    platform->par->extract("dgcomp", "npa", npa);
  }

  nEq = 4 + nspec;
  nPrim = prim::Y0 + nspec;
  nTrace = nEq + nPrim;
  nVisc = 4 + (nspec > 1 ? nspec : 0);

  kernelInfo["defines/p_Nspec"] = nspec;
  kernelInfo["defines/p_Nvisc"] = nVisc;
  kernelInfo["defines/p_Npa"] = npa;
  kernelInfo["defines/p_Neq"] = nEq;
  kernelInfo["defines/p_Nprim"] = nPrim;
  kernelInfo["defines/p_Ntrace"] = nTrace;
  kernelInfo["defines/p_Ru"] = Ru;
  kernelInfo["defines/p_perfectGas"] = isPerfectGas ? 1 : 0;
  kernelInfo["defines/p_gamma"] = gammaGas;
  kernelInfo["defines/p_cv"] = Rgas / (gammaGas - 1);

  kernelInfo["defines/p_PRHO"] = prim::RHO;
  kernelInfo["defines/p_PU"] = prim::U;
  kernelInfo["defines/p_PV"] = prim::V;
  kernelInfo["defines/p_PW"] = prim::W;
  kernelInfo["defines/p_PP"] = prim::P;
  kernelInfo["defines/p_PT"] = prim::T;
  kernelInfo["defines/p_PGAMMA"] = prim::GAMMA;
  kernelInfo["defines/p_PASPD"] = prim::ASPD;
  kernelInfo["defines/p_PH"] = prim::H;
  kernelInfo["defines/p_PWMEAN"] = prim::WMEAN;
  kernelInfo["defines/p_PY0"] = prim::Y0;

  kernelInfo["defines/p_bcWall"] = bc::WALL;
  kernelInfo["defines/p_bcSymmetry"] = bc::SYMMETRY;
  kernelInfo["defines/p_bcInflow"] = bc::INFLOW;
  kernelInfo["defines/p_bcInflowPInt"] = bc::INFLOW_PINT;
  kernelInfo["defines/p_bcOutflow"] = bc::OUTFLOW;
  kernelInfo["defines/p_bcOutflowNeumann"] = bc::OUTFLOW_NEUMANN;

  const auto path = getenv("NEKRS_KERNEL_DIR") + std::string("/app/nrs/plugins/");

  // device helpers shared by all dgComp*.okl files (included after the defines)
  kernelInfo["includes"].asArray();
  kernelInfo["includes"] += path + "dgCompCommon.okl.hpp";

  // one kernel request per .okl file:
  //   dgComp          EOS (primitives/conserved), trace gather, SSPRK stage, wave speed
  //   dgCompVolume    volume term (KEP / EC flux differencing)
  //   dgCompSurface   interface flux (LLF/HLL/HLLC) and surface lift
  //   dgCompBoundary  inviscid ghost state and BR1 viscous boundary flux
  //   dgCompViscous   transport properties and BR1 gradient, flux, divergence
  //   dgCompLimiter   Zhang-Shu positivity limiter and entropy
  //   dgCompAV        entropy viscosity
  auto buildKernel = [&kernelInfo, &path](const std::string &kernelName, const std::string &file) {
    const auto fileName = path + file + ".okl";
    const auto reqName = file + "::";
    if (platform->options.compareArgs("REGISTER ONLY", "TRUE")) {
      platform->kernelRequests.add(reqName, fileName, kernelInfo);
      return occa::kernel();
    } else {
      buildKernelCalled = true;
      return platform->kernelRequests.load(reqName, kernelName);
    }
  };

  primitivesKernel = buildKernel("dgPrimitives", "dgComp");
  conservedKernel = buildKernel("dgConserved", "dgComp");
  conservedRhoKernel = buildKernel("dgConservedRho", "dgComp");
  traceGatherKernel = buildKernel("dgTraceGather", "dgComp");
  ssprkStageKernel = buildKernel("dgSSPRKStage", "dgComp");
  waveSpeedKernel = buildKernel("dgWaveSpeed", "dgComp");
  volumeRhsKernel = buildKernel("dgVolumeRhsHex3D", "dgCompVolume");
  surfaceFluxKernel = buildKernel("dgSurfaceFluxHex3D", "dgCompSurface");
  surfaceLiftKernel = buildKernel("dgSurfaceLiftHex3D", "dgCompSurface");
  boundaryStateKernel = buildKernel("dgBoundaryState", "dgCompBoundary");
  viscBoundaryKernel = buildKernel("dgViscBoundary", "dgCompBoundary");
  transportKernel = buildKernel("dgTransport", "dgCompViscous");
  viscGradKernel = buildKernel("dgViscGradHex3D", "dgCompViscous");
  viscFluxKernel = buildKernel("dgViscFlux", "dgCompViscous");
  viscTraceGatherKernel = buildKernel("dgViscTraceGather", "dgCompViscous");
  viscDivKernel = buildKernel("dgViscDivHex3D", "dgCompViscous");
  entropyKernel = buildKernel("dgEntropy", "dgCompLimiter");
  limiterKernel = buildKernel("dgPositivityLimiterHex3D", "dgCompLimiter");
  avRhoSKernel = buildKernel("dgAVRhoS", "dgCompAV");
  avDeviationKernel = buildKernel("dgAVDeviationHex3D", "dgCompAV");
  avViscosityKernel = buildKernel("dgAVViscosityHex3D", "dgCompAV");
  avGradKernel = buildKernel("dgAVGradHex3D", "dgCompAV");
  avBoundaryKernel = buildKernel("dgAVBoundary", "dgCompAV");
  avDivKernel = buildKernel("dgAVDivHex3D", "dgCompAV");
}

void dgComp::setup()
{
  if (setupCalled) {
    return;
  }
  checkBuilt();
  setupImpl(isPerfectGas ? perfectGasThermo() : readThermo(".", nspec, npa));
}

void dgComp::setup(const thermo_t &th)
{
  if (setupCalled) {
    return;
  }
  checkBuilt();
  nekrsCheck(isPerfectGas,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::setup(thermo) needs [DGCOMP] thermo = nasa; use dgComp::setup() for a perfect gas");
  setupImpl(th);
}

bool dgComp::perfectGas()
{
  return isPerfectGas;
}

namespace
{
void setupImpl(const dgComp::thermo_t &th)
{
  _nrs = dynamic_cast<nrs_t *>(platform->app);
  mesh = _nrs->meshV;
  fieldOffset = _nrs->fieldOffset;

  nekrsCheck(th.npa != npa || th.aa.size() != static_cast<size_t>(nspec * npa) ||
                 th.h0.size() != static_cast<size_t>(nspec) || th.mw.size() != static_cast<size_t>(nspec),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::setup: thermo data does not match [DGCOMP] nspec/npa");

  readOptions();

  nekrsCheck(opt.reacting,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp: chemistry is not implemented yet; see doc/dg/ROADMAP.md");
  // the limiter's entropy step and the entropy viscosity need s0 (s0.dat for
  // thermo = nasa)
  nekrsCheck((opt.positivityLimiter || opt.artificialViscosity) && th.s0.size() != static_cast<size_t>(nspec),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp: positivityLimiter and artificialViscosity need s0 for every species (%zu values, nspec = %d)\n",
             th.s0.size(),
             nspec);
  // eval_enhe divides the shortest element edge by N - 1
  nekrsCheck(opt.artificialViscosity && mesh->N < 2,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp: artificialViscosity needs polynomialOrder >= 2 (N = %d)\n",
             mesh->N);
  // EC energy flux has T terms up to fjT(4) (runcomp.f: npa <= 5 with ifVolEC)
  nekrsCheck(opt.volumeFlux == 1 && npa > 5,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp: volumeFlux = ec needs npa <= 5 (npa = %d)\n",
             npa);
  // trace layout: e*Nfaces*Nfp + f*Nfp + n, nTrace fields
  const dlong Ntr = mesh->Nelements * mesh->Nfaces * mesh->Nfp;
  nTraceNodes = Ntr;
  faceOffset = alignStride<dfloat>(Ntr);

  // Boundary types per trace node from the boundary id of each face
  // (EToB: -1 interior/periodic, else 1..Nbid) and [DGCOMP] boundaryTypeMap.
  std::vector<int> bcMap = boundaryTypeMapFromPar(mesh->Nbid);
  {
    std::vector<int> bcType(Ntr, dgComp::bc::NONE);
    for (dlong e = 0; e < mesh->Nelements; e++) {
      for (int f = 0; f < mesh->Nfaces; f++) {
        const int bID = mesh->EToB[f + e * mesh->Nfaces];
        if (bID <= 0) {
          continue;
        }
        nekrsCheck(bID > static_cast<int>(bcMap.size()),
                   MPI_COMM_SELF,
                   EXIT_FAILURE,
                   "dgComp: boundary id %d has no entry in [DGCOMP] boundaryTypeMap\n",
                   bID);
        for (int n = 0; n < mesh->Nfp; n++) {
          bcType[(e * mesh->Nfaces + f) * mesh->Nfp + n] = bcMap[bID - 1];
        }
      }
    }
    for (auto &c : bcNodeCount) {
      c = 0;
    }
    for (const auto t : bcType) {
      bcNodeCount[t]++;
    }
    MPI_Allreduce(MPI_IN_PLACE, bcNodeCount, 7, MPI_HLONG, MPI_SUM, platform->comm.mpiComm());
    hlong nBoundaryNodes = 0;
    for (int t = 1; t < 7; t++) {
      nBoundaryNodes += bcNodeCount[t];
    }
    hasBoundary = nBoundaryNodes > 0;

    o_bcType = platform->device.malloc<int>(Ntr);
    o_bcType.copyFrom(bcType.data(), Ntr);

    // trace-node coordinates for the case's setBoundaryData kernel
    auto [x, y, z] = mesh->xyzHost();
    std::vector<dfloat> xyz(3 * faceOffset, 0.0);
    for (dlong sk = 0; sk < Ntr; sk++) {
      const dlong id = mesh->vmapM[sk];
      xyz[sk + 0 * faceOffset] = x[id];
      xyz[sk + 1 * faceOffset] = y[id];
      xyz[sk + 2 * faceOffset] = z[id];
    }
    o_xyzFace = platform->device.malloc<dfloat>(3 * faceOffset);
    o_xyzFace.copyFrom(xyz.data(), 3 * faceOffset);

    o_bcData = platform->device.malloc<dfloat>((5 + nspec) * faceOffset);
    platform->linAlg->fill((5 + nspec) * faceOffset, 0.0, o_bcData);

    // entropy-viscosity element size (entrovisc.f::eval_enhe, 3D): the
    // shortest of the 12 corner-to-corner edges divided by N - 1
    if (opt.artificialViscosity) {
      const int Nq = mesh->Nq;
      auto node = [&](dlong e, int i, int j, int k) { return e * mesh->Np + k * Nq * Nq + j * Nq + i; };
      auto dist = [&](dlong a, dlong b) {
        const dfloat dx = x[a] - x[b];
        const dfloat dy = y[a] - y[b];
        const dfloat dz = z[a] - z[b];
        return std::sqrt(dx * dx + dy * dy + dz * dz);
      };
      const int c[2] = {0, Nq - 1};
      std::vector<dfloat> enhe(mesh->Nelements);
      for (dlong e = 0; e < mesh->Nelements; e++) {
        dfloat h = std::numeric_limits<dfloat>::max();
        for (int p = 0; p < 2; p++) {
          for (int q = 0; q < 2; q++) {
            h = std::min(h, dist(node(e, 0, c[p], c[q]), node(e, Nq - 1, c[p], c[q]))); // r edges
            h = std::min(h, dist(node(e, c[p], 0, c[q]), node(e, c[p], Nq - 1, c[q]))); // s edges
            h = std::min(h, dist(node(e, c[p], c[q], 0), node(e, c[p], c[q], Nq - 1))); // t edges
          }
        }
        enhe[e] = h / (Nq - 2);
      }
      o_enhe = platform->device.malloc<dfloat>(std::max<dlong>(mesh->Nelements, 1));
      if (mesh->Nelements > 0) {
        o_enhe.copyFrom(enhe.data(), mesh->Nelements);
      }
    }
  }

  o_Ucons = platform->device.malloc<dfloat>(nEq * fieldOffset);
  o_U0 = platform->device.malloc<dfloat>(nEq * fieldOffset);
  o_rhs = platform->device.malloc<dfloat>(nEq * fieldOffset);
  o_primv = platform->device.malloc<dfloat>(nPrim * fieldOffset);
  o_faceM = platform->device.malloc<dfloat>(nTrace * faceOffset);
  o_faceP = platform->device.malloc<dfloat>(nTrace * faceOffset);
  o_faceFlux = platform->device.malloc<dfloat>(nEq * faceOffset);
  o_lambda = platform->device.malloc<dfloat>(fieldOffset);

  platform->linAlg->fill(nEq * fieldOffset, 0.0, o_Ucons);
  platform->linAlg->fill(nEq * fieldOffset, 0.0, o_rhs);
  platform->linAlg->fill(nPrim * fieldOffset, 0.0, o_primv); // T = 0 -> Newton starts at 500 K
  platform->linAlg->fill(nTrace * faceOffset, 0.0, o_faceM);

  // perfect gas: u(T) = cv T exactly, matching p_cv in dgPrimitives
  const auto bi = isPerfectGas ? std::vector<dfloat>{0, Rgas / (gammaGas - 1)} : computeBi(th);
  o_bi = platform->device.malloc<dfloat>(bi.size());
  o_bi.copyFrom(bi.data());
  o_aa = platform->device.malloc<dfloat>(th.aa.size());
  o_aa.copyFrom(th.aa.data());
  o_mw = platform->device.malloc<dfloat>(th.mw.size());
  o_mw.copyFrom(th.mw.data());
  {
    // kernel argument even with the limiter off
    std::vector<dfloat> s0(nspec, 0.0);
    std::copy_n(th.s0.begin(), std::min(th.s0.size(), s0.size()), s0.begin());
    o_s0 = platform->device.malloc<dfloat>(nspec);
    o_s0.copyFrom(s0.data());
  }

  // Face exchange: globalFaceIds pairs each face node with its neighbour's
  // (periodicity included), so a gs-add gives M + P.
  gshFace = oogs::setup(Ntr,
                        mesh->globalFaceIds,
                        nTrace,
                        faceOffset,
                        ogsDfloat,
                        platform->comm.mpiComm(),
                        1,
                        platform->device.occaDevice(),
                        NULL,
                        OOGS_AUTO);

  // BR1 viscous terms. The gradient lift reuses the primitive trace in
  // o_faceM/o_faceP; the central viscous flux needs its own exchange of
  // F_q.n, one field per row.
  {
    // fit arrays are kernel arguments in either transport mode
    std::vector<dfloat> viscFit(5 * nspec, 0.0), condFit(5 * nspec, 0.0), diffFit(5 * nspec * nspec, 0.0);
    if (opt.viscous && opt.transport == 1) {
      // exportTransport.py: Cantera MixTransport fits, ascending powers of
      // ln T, species in the same order as mw.dat (diff.dat: full matrix)
      viscFit = readList("./visc.dat", 5 * nspec);
      condFit = readList("./cond.dat", 5 * nspec);
      diffFit = readList("./diff.dat", 5 * nspec * nspec);
    }
    o_viscFit = platform->device.malloc<dfloat>(viscFit.size());
    o_viscFit.copyFrom(viscFit.data());
    o_condFit = platform->device.malloc<dfloat>(condFit.size());
    o_condFit.copyFrom(condFit.data());
    o_diffFit = platform->device.malloc<dfloat>(diffFit.size());
    o_diffFit.copyFrom(diffFit.data());
  }
  if (opt.viscous) {
    o_trans = platform->device.malloc<dfloat>((2 + nspec) * fieldOffset);
    o_grad = platform->device.malloc<dfloat>(3 * nVisc * fieldOffset);
    o_vflux = platform->device.malloc<dfloat>(3 * nVisc * fieldOffset);
    o_vfaceM = platform->device.malloc<dfloat>(nVisc * faceOffset);
    o_vfaceP = platform->device.malloc<dfloat>(nVisc * faceOffset);
    platform->linAlg->fill((2 + nspec) * fieldOffset, 0.0, o_trans);
    platform->linAlg->fill(3 * nVisc * fieldOffset, 0.0, o_grad);
    platform->linAlg->fill(3 * nVisc * fieldOffset, 0.0, o_vflux);
    platform->linAlg->fill(nVisc * faceOffset, 0.0, o_vfaceM);

    gshVisc = oogs::setup(Ntr,
                          mesh->globalFaceIds,
                          nVisc,
                          faceOffset,
                          ogsDfloat,
                          platform->comm.mpiComm(),
                          1,
                          platform->device.occaDevice(),
                          NULL,
                          OOGS_AUTO);
  }

  // Entropy viscosity: the gradient lift reuses the conserved trace in
  // o_faceM/o_faceP; the central AV flux needs its own exchange of F_b.n.
  if (opt.artificialViscosity) {
    o_rhoS = platform->device.malloc<dfloat>(fieldOffset);
    o_rhoS1 = platform->device.malloc<dfloat>(fieldOffset);
    o_rhoS2 = platform->device.malloc<dfloat>(fieldOffset);
    o_avDev = platform->device.malloc<dfloat>(fieldOffset);
    o_enmu = platform->device.malloc<dfloat>(fieldOffset);
    o_avFlux = platform->device.malloc<dfloat>(3 * nEq * fieldOffset);
    o_avFaceM = platform->device.malloc<dfloat>(nEq * faceOffset);
    o_avFaceP = platform->device.malloc<dfloat>(nEq * faceOffset);
    for (auto *o : {&o_rhoS, &o_rhoS1, &o_rhoS2, &o_avDev, &o_enmu}) {
      platform->linAlg->fill(fieldOffset, 0.0, *o);
    }
    platform->linAlg->fill(3 * nEq * fieldOffset, 0.0, o_avFlux);
    platform->linAlg->fill(nEq * faceOffset, 0.0, o_avFaceM);

    gshAV = oogs::setup(Ntr,
                        mesh->globalFaceIds,
                        nEq,
                        faceOffset,
                        ogsDfloat,
                        platform->comm.mpiComm(),
                        1,
                        platform->device.occaDevice(),
                        NULL,
                        OOGS_AUTO);
  }

  if (platform->comm.mpiRank() == 0) {
    if (isPerfectGas) {
      printf("dgComp: thermo=perfectGas gamma=%g R=%g J/(kg K)\n", gammaGas, Rgas);
    } else {
      printf("dgComp: thermo=nasa\n");
    }
    const char *riemannNames[] = {"llf", "hll", "hllc", "hllcBlend"};
    printf("dgComp: nspec=%d npa=%d nEq=%d riemann=%s volumeFlux=%s clip=%d\n",
           nspec,
           npa,
           nEq,
           riemannNames[opt.riemannSolver],
           opt.volumeFlux ? "ec" : "kep",
           opt.clip);
    if (opt.riemannSolver == 0) {
      printf("dgComp: fullInterfaceLLF=%d\n", opt.fullInterfaceLLF);
    } else if (opt.riemannSolver == 3) {
      printf("dgComp: blendSw0=%g blendSw1=%g blendSwRho=%g\n", opt.blendSw0, opt.blendSw1, opt.blendSwRho);
    }
    printf("dgComp: viscous=%d reacting=%d splitChemistry=%d dtChem=%g\n",
           opt.viscous,
           opt.reacting,
           opt.splitChemistry,
           opt.dtChem);
    if (opt.viscous) {
      if (opt.transport == 0) {
        printf("dgComp: BR1 viscous, transport=constant mu=%g prandtl=%g lewis=%g\n",
               opt.mu,
               opt.prandtl,
               opt.lewis);
      } else {
        printf("dgComp: BR1 viscous, transport=fits (Cantera mixture-averaged; visc.dat, cond.dat, "
               "diff.dat)\n");
      }
    }
    printf("dgComp: positivityLimiter=%d artificialViscosity=%d avCstar=%g avCmax=%g avP=%g\n",
           opt.positivityLimiter,
           opt.artificialViscosity,
           opt.avCstar,
           opt.avCmax,
           opt.avP);
    if (bcMap.empty()) {
      printf("dgComp: no boundary ids (fully periodic)\n");
    } else {
      for (int b = 0; b < static_cast<int>(bcMap.size()); b++) {
        printf("dgComp: boundary id %d -> %s\n", b + 1, bcName(bcMap[b]));
      }
      printf("dgComp: boundary trace nodes:");
      for (int t = 1; t < 7; t++) {
        printf(" %s=%lld", bcName(t), static_cast<long long>(bcNodeCount[t]));
      }
      printf("\n");
    }
  }
  for (int b = 0; b < static_cast<int>(bcMap.size()); b++) {
    // an id with no faces usually means a wrong boundaryID in usrdat2
    hlong nb = 0;
    for (dlong f = 0; f < mesh->Nelements * mesh->Nfaces; f++) {
      nb += (mesh->EToB[f] == b + 1);
    }
    MPI_Allreduce(MPI_IN_PLACE, &nb, 1, MPI_HLONG, MPI_SUM, platform->comm.mpiComm());
    if (nb == 0 && platform->comm.mpiRank() == 0) {
      printf("dgComp: warning: boundary id %d (%s) has no faces\n", b + 1, bcName(bcMap[b]));
    }
  }

  setupCalled = true;
}
} // namespace

void dgComp::setSolution(const std::vector<dfloat> &U)
{
  checkReady("setSolution");
  nekrsCheck(U.size() != static_cast<size_t>(nEq * fieldOffset),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::setSolution: size must be nEq*fieldOffset");
  o_Ucons.copyFrom(U.data(), U.size());
  computePrimitives();

  // s0min for the limiter's entropy step: global min of s over the first
  // state set, as compvar.f does on its first call (icalld = 0)
  if (opt.positivityLimiter && !s0minSet) {
    auto o_s = platform->deviceMemoryPool.reserve<dfloat>(fieldOffset);
    entropyKernel(mesh->Nlocal, fieldOffset, o_mw, o_aa, o_s0, o_primv, o_s);
    s0min = platform->linAlg->min(mesh->Nlocal, o_s, platform->comm.mpiComm());
    s0minSet = true;
    nekrsCheck(!std::isfinite(s0min),
               platform->comm.mpiComm(),
               EXIT_FAILURE,
               "dgComp: s0min = %g is not finite (rho, T or Y not positive in the initial state?)\n",
               s0min);
    if (platform->comm.mpiRank() == 0) {
      printf("dgComp: positivity limiter s0min=%.17g J/(kg K)\n", s0min);
    }
  }

  copyToFluid();
}

std::vector<dfloat> dgComp::conservedFromPrimitives(const std::vector<dfloat> &vel,
                                                    const std::vector<dfloat> &p,
                                                    const std::vector<dfloat> &T,
                                                    const std::vector<dfloat> &Y)
{
  checkReady("conservedFromPrimitives");

  nekrsCheck(Y.empty() && nspec != 1,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp::conservedFromPrimitives: Y is required with nspec = %d\n",
             nspec);
  std::vector<dfloat> ones;
  if (Y.empty()) {
    ones.assign(fieldOffset, 1.0);
  }
  const auto &Yk = Y.empty() ? ones : Y;
  nekrsCheck(Yk.size() < static_cast<size_t>(nspec * fieldOffset),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::conservedFromPrimitives: Y must hold nspec*fieldOffset values");

  auto o_vel = platform->deviceMemoryPool.reserve<dfloat>(3 * fieldOffset);
  auto o_p = platform->deviceMemoryPool.reserve<dfloat>(fieldOffset);
  auto o_T = platform->deviceMemoryPool.reserve<dfloat>(fieldOffset);
  auto o_Y = platform->deviceMemoryPool.reserve<dfloat>(nspec * fieldOffset);
  o_vel.copyFrom(vel.data(), 3 * fieldOffset);
  o_p.copyFrom(p.data(), fieldOffset);
  o_T.copyFrom(T.data(), fieldOffset);
  o_Y.copyFrom(Yk.data(), nspec * fieldOffset);

  auto o_Utmp = platform->deviceMemoryPool.reserve<dfloat>(nEq * fieldOffset);
  conservedKernel(mesh->Nlocal, fieldOffset, o_mw, o_bi, o_vel, o_p, o_T, o_Y, o_Utmp);

  std::vector<dfloat> U(nEq * fieldOffset, 0.0);
  o_Utmp.copyTo(U.data(), U.size());
  return U;
}

bool dgComp::restart(const std::vector<std::string> &speciesNames)
{
  checkReady("restart");

  std::vector<std::string> list;
  platform->options.getArgs("RESTART FILE NAME", list, ",");
  if (list.empty() || list[0].empty()) {
    return false;
  }

  const bool rank0 = platform->comm.mpiRank() == 0;
  if (list.size() > 1 && rank0) {
    printf("dgComp::restart: warning: %zu restart files given, the state is read from the first only\n",
           list.size());
  }

  // file+step=N+time=T+int+<fields>, parsed as nrs_t::restartFromFiles does.
  // nekRS has already set the start time from the file (or time=); a field
  // selection is ignored, the whole state is always read.
  auto options = serializeString(list[0], '+');
  const auto fileName = options[0];
  int step = -1;
  bool interpolate = false;
  for (size_t i = 1; i < options.size(); i++) {
    const auto o = lowerCase(options[i]);
    if (o.find("step") != std::string::npos) {
      step = std::stoi(serializeString(o, '=').at(1));
    } else if (o.find("time") != std::string::npos) {
      continue;
    } else if (o.find("int") != std::string::npos) {
      interpolate = true;
    }
  }

  const std::string bp = ".bp";
  const bool endsWithBp =
      fileName.size() >= bp.size() && fileName.compare(fileName.size() - bp.size(), bp.size(), bp) == 0;
  // same engine choice as restartFromFiles; adios files carry the named fields
  const bool named = endsWithBp || platform->options.compareArgs("CHECKPOINT ENGINE", "ADIOS");
  auto io = iofldFactory::create(endsWithBp ? "adios" : "");
  io->open(mesh, iofld::mode::read, fileName, step);

  const auto available = io->availableVariables();
  auto isAvailable = [&](const std::string &name) {
    return std::find(available.begin(), available.end(), name) != available.end();
  };

  const auto scalars = checkpointScalars(speciesNames, named);
  std::string missing;
  for (const std::string name : {"velocity", "pressure", "temperature"}) {
    if (!isAvailable(name)) {
      missing += " " + name;
    }
  }
  for (const auto &s : scalars) {
    if (!isAvailable(s.field)) {
      missing += " " + s.field + (s.field == s.label ? "" : " (" + s.label + ")");
    }
  }
  nekrsCheck(!missing.empty(),
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp::restart: %s lacks%s (write it with dgComp::addCheckpointFields)\n",
             fileName.c_str(),
             missing.c_str());

  const auto Nlocal = mesh->Nlocal;
  auto o_vel = platform->device.malloc<dfloat>(3 * fieldOffset);
  auto o_p = platform->device.malloc<dfloat>(fieldOffset);
  auto o_T = platform->device.malloc<dfloat>(fieldOffset);
  auto o_rho = platform->device.malloc<dfloat>(fieldOffset);
  auto o_Y = platform->device.malloc<dfloat>(nspec * fieldOffset);

  double time = -1;
  io->addVariable("time", time);
  io->addVariable("velocity",
                  std::vector<occa::memory>{o_vel.slice(0 * fieldOffset, Nlocal),
                                            o_vel.slice(1 * fieldOffset, Nlocal),
                                            o_vel.slice(2 * fieldOffset, Nlocal)});
  io->addVariable("pressure", std::vector<occa::memory>{o_p.slice(0, Nlocal)});
  io->addVariable("temperature", std::vector<occa::memory>{o_T.slice(0, Nlocal)});
  for (int i = 0; i < static_cast<int>(scalars.size()); i++) {
    // scalars[0] is density, scalars[1 + k] is Y_k
    auto o_dst = (i == 0) ? o_rho.slice(0, Nlocal) : o_Y.slice((i - 1) * fieldOffset, Nlocal);
    io->addVariable(scalars[i].field, std::vector<occa::memory>{o_dst});
  }
  if (interpolate) {
    io->readAttribute("interpolate", "true");
  }
  io->process();
  io->close();

  if (nspec == 1) {
    platform->linAlg->fill(Nlocal, 1.0, o_Y);
  }

  const auto comm = platform->comm.mpiComm();
  const dfloat rhoMin = platform->linAlg->min(Nlocal, o_rho, comm);
  const dfloat TMin = platform->linAlg->min(Nlocal, o_T, comm);
  nekrsCheck(!(rhoMin > 0) || !(TMin > 0),
             comm,
             EXIT_FAILURE,
             "dgComp::restart: %s has min(density) = %g, min(temperature) = %g\n",
             fileName.c_str(),
             rhoMin,
             TMin);

  // rho u, rho E(T, Y, u), rho Y_k from the stored rho, so mass and momentum
  // come back exactly; p is only checked below
  auto o_Utmp = platform->device.malloc<dfloat>(nEq * fieldOffset);
  conservedRhoKernel(Nlocal, fieldOffset, o_bi, o_rho, o_vel, o_T, o_Y, o_Utmp);
  std::vector<dfloat> U(nEq * fieldOffset, 0.0);
  o_Utmp.copyTo(U.data(), U.size());
  const bool s0minPinned = s0minSet; // [DGCOMP] s0min
  setSolution(U);

  // p was written as rho R T / W from the same primitives, so with an FP64
  // checkpoint and the same thermo it comes back to roundoff. FP32 files
  // (checkpointPrecision = 32, the default) show ~1e-7 and have already lost
  // that much of the state.
  const dfloat pErr = platform->linAlg->maxRelativeError(Nlocal,
                                                         1,
                                                         fieldOffset,
                                                         0.0,
                                                         o_primv.slice(prim::P * fieldOffset, Nlocal),
                                                         o_p,
                                                         comm);
  if (rank0) {
    printf("dgComp::restart: state from %s (t = %.10g), max |p - p_file|/p_file = %.3e\n",
           fileName.c_str(),
           time,
           pErr);
    if (pErr > 1e-10) {
      printf("dgComp::restart: warning: p differs from the file by more than roundoff, so the file is FP32 "
             "or was written with other thermo data; use checkpointPrecision = 64 for restart files\n");
    }
    if (opt.positivityLimiter && !s0minPinned) {
      printf("dgComp::restart: note: s0min was taken from the restart state; set [DGCOMP] s0min to the "
             "value the first run printed to keep its bound\n");
    }
    if (opt.artificialViscosity) {
      printf("dgComp::restart: note: the entropy-viscosity d(rho s)/dt history restarts, as in the first "
             "step of a new run\n");
    }
  }

  return true;
}

void dgComp::computePrimitives()
{
  checkReady("computePrimitives");
  primitivesKernel(mesh->Nlocal, fieldOffset, static_cast<int>(opt.clip), o_mw, o_bi, o_aa, o_Ucons, o_primv);
}

void dgComp::step(double time, dfloat dt)
{
  checkReady("step");
  nekrsCheck(opt.positivityLimiter && !s0minSet,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::step: positivityLimiter needs dgComp::setSolution first (it sets s0min)");

  // SSPRK3 in Shu-Osher form, U <- alpha*U0 + beta*(U + dt*rhs).
  // Same coefficients as CompNek5000 rungeKutta.f; note the Fortran rkRHS is
  // -dU/dt, here o_rhs is +dU/dt.
  constexpr dfloat alpha[3] = {0.0, 0.75, 1.0 / 3.0};
  constexpr dfloat beta[3] = {1.0, 0.25, 2.0 / 3.0};
  constexpr dfloat cstage[3] = {0.0, 1.0, 0.5};

  o_U0.copyFrom(o_Ucons, nEq * fieldOffset);

  if (opt.artificialViscosity) {
    // entropy history for d(rho s)/dt in eval_enmu: rhoS1 = rho s(U^n),
    // rhoS2 = rho s(U^{n-1}); o_primv is current for U^n. Every stage uses
    // its own rho s against this history with the full dt, as the Fortran.
    o_rhoS2.copyFrom(o_rhoS1, fieldOffset);
    avRhoSKernel(mesh->Nlocal, fieldOffset, o_mw, o_aa, o_s0, o_primv, o_rhoS1);
    avStep++;
    avDt = dt;
  }

  for (int s = 0; s < 3; s++) {
    computeRhs(time + cstage[s] * dt);
    ssprkStageKernel(mesh->Nlocal, fieldOffset, alpha[s], beta[s], dt, o_U0, o_rhs, o_Ucons);
    if (opt.positivityLimiter) {
      // rungeKutta.f: pp_limiter after every stage
      limiterKernel(mesh->Nelements, fieldOffset, s0min, mesh->o_vgeo, o_mw, o_bi, o_aa, o_s0, o_Ucons);
    }
    computePrimitives();
  }

  // TODO(M4): Strang-split chemistry when reacting && splitChemistry

  copyToFluid();
}

bool dgComp::viscous()
{
  return opt.viscous;
}

occa::memory dgComp::computeTransport()
{
  checkReady("computeTransport");
  nekrsCheck(!opt.viscous,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::computeTransport needs viscous = yes");
  // Fortran recomputes vis1 from the final state after each step
  // (rungeKutta.f eval_dependent_vars); the RHS only sees stage states.
  evaluateTransport();
  return o_trans;
}

dfloat dgComp::maxWaveSpeed()
{
  checkReady("maxWaveSpeed");
  waveSpeedKernel(mesh->Nlocal, fieldOffset, o_primv, o_lambda);
  return platform->linAlg->max(mesh->Nlocal, o_lambda, platform->comm.mpiComm());
}

void dgComp::addCheckpointFields(const std::vector<std::string> &speciesNames)
{
  checkReady("addCheckpointFields");
  if (checkpointFieldsAdded) {
    return;
  }

  // The nek (.fld) writer only accepts velocity/pressure/temperature and
  // scalarNN, so named fields need checkpointEngine = adios.
  const bool namedFields = platform->options.compareArgs("CHECKPOINT ENGINE", "ADIOS");
  // density, then the mass fractions (none for nspec = 1, Y = 1 everywhere)
  const auto scalars = checkpointScalars(speciesNames, namedFields);
  nekrsCheck(!namedFields && static_cast<int>(scalars.size()) > NSCALAR_MAX,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "dgComp: density + %d mass fractions exceed the %d scalars of the .fld format, use "
             "checkpointEngine = adios\n",
             static_cast<int>(scalars.size()) - 1,
             NSCALAR_MAX);

  auto slice = [](int f) {
    return deviceMemory<dfloat>(o_primv.slice(f * fieldOffset, mesh->Nlocal));
  };

  // With [FLUID VELOCITY] solver = none nekRS still writes fluid->o_U/o_P, so
  // copy into them (copyToFluid) instead of adding a second "velocity" field.
  checkpointFieldsAdded = true;
  if (writeThroughFluid()) {
    copyToFluid();
  } else {
    _nrs->addUserCheckpointField("velocity", {slice(prim::U), slice(prim::V), slice(prim::W)});
    _nrs->addUserCheckpointField("pressure", {slice(prim::P)});
  }
  _nrs->addUserCheckpointField("temperature", {slice(prim::T)});

  std::ostringstream map;
  for (int i = 0; i < static_cast<int>(scalars.size()); i++) {
    const auto &s = scalars[i];
    _nrs->addUserCheckpointField(s.field, {slice(s.prim)});
    // ParaView's Nek5000 reader shows scalarNN as S<NN+1>
    map << "\n  " << (namedFields ? s.label : "S" + scalarDigitStr(i + 1) + " = " + s.label);
  }

  if (platform->comm.mpiRank() == 0) {
    std::cout << "dgComp: checkpoint fields (" << (namedFields ? "adios" : "nek .fld")
              << "): velocity, pressure, temperature" << map.str() << std::endl;
  }
}

void dgComp::setBoundaryData(boundaryDataFunc f)
{
  checkReady("setBoundaryData");
  bcDataFunc = f;
}

occa::memory dgComp::o_boundaryType()
{
  checkReady("o_boundaryType");
  return o_bcType;
}

occa::memory dgComp::o_faceCoords()
{
  checkReady("o_faceCoords");
  return o_xyzFace;
}

dlong dgComp::faceStride()
{
  return faceOffset;
}

dlong dgComp::Ntrace()
{
  return nTraceNodes;
}

int dgComp::Nspec()
{
  return nspec;
}

int dgComp::Neq()
{
  return nEq;
}

int dgComp::Nprim()
{
  return nPrim;
}

occa::memory dgComp::o_U()
{
  return o_Ucons;
}

occa::memory dgComp::o_prim()
{
  return o_primv;
}

bool dgComp::artificialViscosity()
{
  return opt.artificialViscosity;
}

occa::memory dgComp::o_avViscosity()
{
  checkReady("o_avViscosity");
  nekrsCheck(!opt.artificialViscosity,
             platform->comm.mpiComm(),
             EXIT_FAILURE,
             "%s\n",
             "dgComp::o_avViscosity needs [DGCOMP] artificialViscosity = yes");
  return o_enmu;
}
