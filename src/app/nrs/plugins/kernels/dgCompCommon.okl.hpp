// Device helpers shared by the dgComp kernel files (dgComp*.okl).
//
// dgComp::buildKernel adds this file to kernelInfo["includes"], so OCCA
// includes it in every dgComp request after the defines (p_Nspec, p_Npa,
// p_Ru, p_Nsgeo, p_WSJID, ...). Not an .okl file, so it is not built as a
// request of its own; cmake/install_kernels.cmake installs it next to the
// .okl files.

#ifndef DGCOMP_COMMON_OKL_HPP
#define DGCOMP_COMMON_OKL_HPP

#define p_sTref 298.15
#define p_sPref 101325.0
#define p_sYmin 1e-16 // partial-pressure floor in the entropy

// Mixture entropy per unit mass (compvar.f lines 169-181):
//   s = sum_k Y_k s_k,
//   s_k = s0_k + aa_k0 ln(T/298.15) - (Ru/W_k) ln(p_k/101325)
//         + sum_{c=1}^{npa-1} aa_kc (T^c - 298.15^c)/c,
//   p_k = rho max(1e-16, Y_k) Ru T / W_k.
// Perfect gas (aa = {cp}, s0 = {0}, W = Ru/R): s = cv ln(p/rho^gamma) + const.
// Used by the positivity limiter (dgCompLimiter.okl) and the entropy
// viscosity (dgCompAV.okl).
dfloat mixtureEntropy(const dfloat rho,
                      const dfloat *Y,
                      const dfloat T,
                      const dfloat *mw,
                      const dfloat *aa,
                      const dfloat *s0)
{
  const dfloat lnT = log(T / p_sTref);
  dfloat s = 0;
  for (int k = 0; k < p_Nspec; k++) {
    const dfloat Rk = p_Ru / mw[k];
    const dfloat pk = rho * fmax(p_sYmin, Y[k]) * Rk * T;
    dfloat sk = s0[k] + aa[k * p_Npa] * lnT - Rk * log(pk / p_sPref);
    dfloat Tc = 1;
    dfloat Trc = 1;
    for (int c = 1; c < p_Npa; c++) {
      Tc *= T;
      Trc *= p_sTref;
      sk += aa[k * p_Npa + c] * (Tc - Trc) / c;
    }
    s += Y[k] * sk;
  }
  return s;
}

// BR1 lift from trace node sk (entrovisc.f::liftGrad, Zhang & Peet 2023
// eq. 50), given the jump P - M of the lifted variable:
//   gr += n (avg - own) sJ w / (J w) = n (P - M)/2 sJ w / (J w).
// Each caller forms its own jump (br1GradLift in dgCompViscous.okl,
// avGradLift in dgCompAV.okl).
void br1FaceLift(const dlong sk, const dfloat jump, const dfloat *sgeo, dfloat *gr)
{
  const dfloat c = 0.5 * jump * sgeo[sk * p_Nsgeo + p_WSJID] * sgeo[sk * p_Nsgeo + p_IJWID];
  gr[0] += c * sgeo[sk * p_Nsgeo + p_NXID];
  gr[1] += c * sgeo[sk * p_Nsgeo + p_NYID];
  gr[2] += c * sgeo[sk * p_Nsgeo + p_NZID];
}

// Central BR1 face flux of row q at trace node sk (entrovisc.f::divQ_weak,
// Zhang & Peet 2023 eq. 53): (F_M + F_P)/2 . n_M sJ w / (J w). fP holds
// F_M.n_M + F_P.n_P with n_P = -n_M, so (F_M + F_P)/2 . n_M = fM - fP/2.
// Used by dgViscDivHex3D (viscous rows) and dgAVDivHex3D (AV rows); the
// boundary kernels (dgViscBoundary, dgAVBoundary) set fP so that this gives
// the boundary flux.
dfloat br1DivFace(const dlong sk, const int q, const dlong faceOffset, const dfloat *sgeo, const dfloat *fM,
                  const dfloat *fP)
{
  return (fM[sk + q * faceOffset] - 0.5 * fP[sk + q * faceOffset]) * sgeo[sk * p_Nsgeo + p_WSJID] *
         sgeo[sk * p_Nsgeo + p_IJWID];
}

#endif
