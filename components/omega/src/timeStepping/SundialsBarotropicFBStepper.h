#ifndef OMEGA_SUNDIALS_BAROTROPIC_FB_STEPPER_H
#define OMEGA_SUNDIALS_BAROTROPIC_FB_STEPPER_H
//===-- SundialsBarotropicFBStepper.h - FB-PC barotropic -----*- C++ -*-===//
//
/// \file
/// \brief Forward-backward predictor-corrector barotropic stepper integrated
/// with SUNDIALS ERKStep
///
/// This stepper takes the same forward-backward predictor-corrector substeps
/// as SplitExplicitBarotropicPCStepper (the Omega default), with feedback
/// weights Gamma1 = Gamma2 = 0.5333 and Gamma3 = 1, but lets the SUNDIALS
/// ARKODE ERKStep integrator form the stages and take the substeps. One
/// substep of length h from (u^k, B^k) is
///    u*      = u^k + h fu(u^k, B^k)
///    B*      = B^k + h fB(u1, B^k),       u1 = (1-Gamma1) u^k + Gamma1 u*
///    u^{k+1} = u^k + h fu(u*, Bt),        Bt = (1-Gamma2) B^k + Gamma2 B*
///    B^{k+1} = B^k + h fB(u3, Bt),        u3 = (1-Gamma3) u^k + Gamma3 u^{k+1}
/// with fu the velocity tendency (Coriolis, pressure gradient and forcing)
/// and fB the pressure-anomaly tendency (minus the flux divergence). The
/// velocity and the pressure anomaly use different weights, so this is a
/// partitioned Runge-Kutta method. It is written as a four-stage explicit
/// Runge-Kutta method whose stages alternately evaluate only fu (stages 1
/// and 3) or only fB (stages 2 and 4), with the Butcher table
///    A = [ 0      0       0       0 ]     b = (0, 0, 1, 1)
///        [ Gamma1 0       0       0 ]
///        [ 1      Gamma2  0       0 ]
///        [ 0      Gamma2  Gamma3  0 ]
/// so that the stages are (u^k, B^k), (u1, B^k), (u*, Bt) and (u3, Bt). The
/// right-hand side finds the stage with ARKodeGetStageIndex.
///
/// As in the Omega stepper, the velocity and the pressure anomaly halos are
/// exchanged once per substep, at the first stage, and the later stages are
/// evaluated over halo ranges that shrink by one layer when their stencil
/// needs it; this requires a halo width of at least 3. The window-averaged
/// velocity (u^0 + sum of u^k)/(N+1) and flux are accumulated after every
/// substep exactly as in the Omega stepper, so the two steppers agree to
/// round-off.
//
//===----------------------------------------------------------------------===//

#include "BarotropicStepper.h"
#include "SundialsVector.h"

#include <arkode/arkode_butcher.h>
#include <sundials/sundials_context.h>

namespace OMEGA {

class SundialsBarotropicFBStepper : public BarotropicStepper {
 public:
   SundialsBarotropicFBStepper(
       const std::string &InName,        ///< [in] name of the owner
       const AuxiliaryState *InAuxState, ///< [in] provisional aux state
       const HorzMesh *InMesh,           ///< [in] horizontal mesh
       Halo *InMeshHalo,                 ///< [in] mesh halo exchange
       const VertCoord *InVCoord         ///< [in] vertical coordinate
   );

   ~SundialsBarotropicFBStepper() override;

   // The stepper owns SUNDIALS objects, which must not be freed twice
   SundialsBarotropicFBStepper(const SundialsBarotropicFBStepper &) = delete;
   SundialsBarotropicFBStepper &
   operator=(const SundialsBarotropicFBStepper &) = delete;

   /// Takes NSubsteps predictor-corrector substeps over the window of In
   void advance(const BarotropicInput &In,  ///< [in] inputs
                const BarotropicOutput &Out ///< [out] outputs
                ) override;

   /// Right-hand side of one stage, called by ARKODE through a static
   /// wrapper. Public only because of CUDA limitations on lambdas in
   /// non-public member functions.
   void computeRHS(N_Vector Y,   ///< [in] stage state {ubar, B'}
                   N_Vector YDot ///< [out] stage tendencies
   );

   /// Accumulates the window averages after one substep. Public only
   /// because of CUDA limitations.
   void accumulateAverages();

   /// Feedback weights of the predictor-corrector substep
   static constexpr Real Gamma1 = 0.5333_Real;
   static constexpr Real Gamma2 = 0.5333_Real;
   static constexpr Real Gamma3 = 1.0_Real;

 private:
   /// Butcher table of the substep
   ARKodeButcherTable Table = nullptr;

   /// SUNDIALS context and ERKStep memory, created on the first advance
   SUNContext Ctx = nullptr;
   void *ArkMem   = nullptr;

   /// ODE state arrays and the wrapped state vector
   Array1DReal Vel;
   Array1DReal Press;
   std::unique_ptr<SundialsVector> VelVec;
   std::unique_ptr<SundialsVector> PressVec;
   N_Vector StateVec = nullptr;

   /// State at the start of the current substep, for the averages
   Array1DReal VelStepStart;
   Array1DReal PressStepStart;

   /// Inputs held fixed over the window and the averaged outputs being
   /// accumulated
   Array1DReal PressRef; ///< copy of In.PressRef
   Array1DReal Forcing;  ///< In.Forcing
   Array1DReal VelSum;   ///< Out.Vel
   Array1DReal FluxSum;  ///< Out.FluxAvg

   /// Halo ranges of the four stages: edges of the velocity stages and
   /// cells of the pressure stages
   I4 StageRange[4] = {0, 0, 0, 0};

   /// Creates the context, the wrapped state vector and the integrator
   void createIntegrator();
};

} // namespace OMEGA

//===----------------------------------------------------------------------===//
#endif
