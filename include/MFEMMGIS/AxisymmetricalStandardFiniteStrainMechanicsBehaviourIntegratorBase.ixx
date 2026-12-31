/*!
 * \file
 * include/MFEMMGIS/AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase.ixx
 * \brief  This file implements the inline methods of the
 * `AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase` class
 * \date   30/12/2026
 */

#ifndef LIB_MFEMMGIS_AXISYMMETRICALSTANDARDFINITESTRAINMECHANICSBEHAVIOURINTEGRATORBASE_IXX
#define LIB_MFEMMGIS_AXISYMMETRICALSTANDARDFINITESTRAINMECHANICSBEHAVIOURINTEGRATORBASE_IXX

namespace mfem_mgis {

  inline void
  AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase::
      updateGradients(std::span<real>& g,
                      const mfem::Vector& u,
                      const mfem::Vector& N,
                      const mfem::DenseMatrix& dN,
                      const size_type ni,
                      const real r) noexcept {
    const auto dNi_0 = dN(ni, 0);
    const auto dNi_1 = dN(ni, 1);
    const auto Ni = N(ni);
    const auto Ni_thta = Ni / r;
    const auto nnodes = dN.NumRows();
    const auto u_0 = u[ni];
    const auto u_1 = u[ni + nnodes];
    g[0] += dNi_0 * u_0;    // F_rr += du_r/dr
    g[1] += u_1 * dNi_1;    // F_zz += du_z/dz
    g[2] += Ni_thta * u_0;  // F_thta += u_r / r
    g[3] += dNi_1 * u_0;    // F_rz += du_r/dz
    g[4] += u_1 * dNi_0;    // F_zr += du_z/dz
  }  // end of updateGradients

  inline void
  AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase::
      updateInnerForces(mfem::Vector& Fe,
                        const std::span<const real>& s,
                        const mfem::Vector& N,
                        const mfem::DenseMatrix& dN,
                        const real w,
                        const size_type ni,
                        const real r) const noexcept {
    const auto dNi_0 = dN(ni, 0);
    const auto dNi_1 = dN(ni, 1);
    const auto Ni = N(ni);
    const auto Ni_thta = Ni / r;
    const auto nnodes = dN.NumRows();
    const auto ni_0 = ni;
    const auto ni_1 = ni + nnodes;
    Fe[ni_0] += w * (s[0] * dNi_0 + s[3] * dNi_1 + s[2] * Ni_thta);
    Fe[ni_1] += w * (s[1] * dNi_1 + dNi_0 * s[4]);
  }  // end of updateInnerForces

  inline void
  AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase::
      updateStiffnessMatrix(mfem::DenseMatrix& Ke,
                            const std::span<const real>& Kip,
                            const mfem::Vector& N,
                            const mfem::DenseMatrix& dN,
                            const real w,
                            const size_type ni,
                            const real r) const noexcept {
    AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase::
        updateStiffnessMatrix(Ke, Kip, N, dN, N, dN, w, ni, r, r);
  }  // end of updateStiffnessMatrix

  inline void
  AxisymmetricalStandardFiniteStrainMechanicsBehaviourIntegratorBase::
      updateStiffnessMatrix(mfem::DenseMatrix& Ke,
                            const std::span<const real>& Kip,
                            const mfem::Vector& N1,
                            const mfem::DenseMatrix& dN1,
                            const mfem::Vector& N2,
                            const mfem::DenseMatrix& dN2,
                            const real w,
                            const size_type ni,
                            const real r1,
                            const real r2) const noexcept {
    const auto nnodes = dN1.NumRows();
    const auto dNi_0 = dN1(ni, 0);
    const auto dNi_1 = dN1(ni, 1);
    const auto Ni = N1(ni);
    const auto Ni_thta = Ni / r1;
    const auto ni_0 = ni;
    const auto ni_1 = ni + nnodes;
    for (size_type nj = 0; nj != nnodes; ++nj) {
      const auto dNj_0 = dN2(nj, 0);
      const auto dNj_1 = dN2(nj, 1);
      const auto Nj = N2(nj);
      const auto Nj_thta = Nj / r2;
      const auto nj_0 = nj;
      const auto nj_1 = nj + nnodes;
      Ke(ni_0, nj_0) +=
          w * (Ni_thta * dNj_1 * Kip[13] + Nj_thta * Kip[17] * dNi_1 +
               dNj_1 * dNi_1 * Kip[18] + dNj_0 * Kip[0] * dNi_0 +
               Ni_thta * Kip[12] * Nj_thta + Ni_thta * dNj_0 * Kip[10] +
               dNj_0 * Kip[15] * dNi_1 + dNj_1 * Kip[3] * dNi_0 +
               Kip[2] * dNi_0 * Nj_thta);
      Ke(ni_0, nj_1) +=
          w * (dNj_0 * dNi_0 * Kip[4] + Ni_thta * dNj_0 * Kip[14] +
               dNj_0 * Kip[19] * dNi_1 + Ni_thta * dNj_1 * Kip[11] +
               dNj_1 * Kip[16] * dNi_1 + dNj_1 * dNi_0 * Kip[1]);
      Ke(ni_1, nj_0) +=
          w * (dNj_1 * dNi_0 * Kip[23] + dNj_0 * dNi_0 * Kip[20] +
               Kip[22] * dNi_0 * Nj_thta + dNj_1 * dNi_1 * Kip[8] +
               Kip[7] * Nj_thta * dNi_1 + dNj_0 * dNi_1 * Kip[5]);
      Ke(ni_1, nj_1) += w * (dNj_1 * dNi_0 * Kip[21] + dNj_0 * Kip[9] * dNi_1 +
                             dNj_0 * dNi_0 * Kip[24] + Kip[6] * dNj_1 * dNi_1);
    }  // end of for (size_type nj = 0; nj != nnodes; ++nj)
  }  // end of updateStiffnessMatrix

}  // end of namespace mfem_mgis

#endif /* LIB_MFEMMGIS_AXISYMMETRICALSTANDARDFINITESTRAINMECHANICSBEHAVIOURINTEGRATORBASE_IXX \
        */
