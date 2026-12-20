#ifndef OMEGA_SPLIT_EXPLICIT_TYPES_H
#define OMEGA_SPLIT_EXPLICIT_TYPES_H
//===-- SplitExplicitTypes.h - split-explicit shared types -----*- C++ -*-===//
//
/// \file
/// \brief Contains shared configuration, scratch arrays and helpers for SE
/// time stepping.
//
//===----------------------------------------------------------------------===//

#include "DataTypes.h"
#include "MathUtils.h"
#include "TimeMgr.h"

namespace OMEGA {

enum class SplitExplicitBarotropicStepperType {
   PredictorCorrector,
   DissipativeForwardBackward,
   Invalid
};

struct SplitExplicitConfig {
   TimeInterval BtrTimeStep;
   SplitExplicitBarotropicStepperType BtrTimeStepper =
       SplitExplicitBarotropicStepperType::PredictorCorrector;
   I4 BarotropicHaloWidth = 0;
   I4 NBtrSubcycles       = 1;
   // Two iterations are required for the RK2 predictor-corrector structure;
   // a single iteration leaves only the predictor and degrades the scheme to
   // forward Euler.
   I4 NTimeStepIteration    = 2;
   I4 NBclCoriolisIteration = 2;
   bool ReinitSplitVelocity = false;
   // Hand intermediate time-step iterations the barotropic velocity averaged
   // between the current level and the Stage 2 result, which places it at
   // the RK2 midpoint like the rest of their state.
   bool BtrMidpointVelocity = false;
   Real SplitFactor         = 1._Real;
   Real BtrDissipationTheta = 0.14_Real;
};

struct SplitExplicitScratch {
   // The barotropic subcycle keeps three buffers per field:
   //    - the state at the start of the subcycle (Cur)
   //    - the predictor output (Pre)
   //    - the corrector output (Cor).
   // The dissipative forward-backward stepper uses Cur and Cor for the start
   // and end of a substep, Pre and Older for the velocities of the two
   // previous substeps, and BarotropicFluxSubcycle for the flux of a substep.
   Array1DReal NormalBarotropicVelocitySubcycleCur;
   Array1DReal NormalBarotropicVelocitySubcyclePre;
   Array1DReal NormalBarotropicVelocitySubcycleCor;
   Array1DReal NormalBarotropicVelocitySubcycleOlder;
   Array1DReal BarotropicPressureAnomalySubcycleCur;
   Array1DReal BarotropicPressureAnomalySubcyclePre;
   Array1DReal BarotropicPressureAnomalySubcycleCor;
   Array1DReal BarotropicFluxSubcycle;
   Array1DReal BarotropicForcing;
   Array1DReal BarotropicFlux;
   Array1DReal BaroclinicPseudoThicknessEdge;
   Array2DReal IterVelocityTend;
   Array2DReal TransportVelocityAdd;

   // Barotropic time stepper only needs 1D edge mask at the surface
   Array1DReal EdgeMask;
   // Barotropic time stepper needs these HorzMesh/VertCoord/Eos arrays
   // on barotropic decomposition
   Array1DReal DepthMeanSpecificVolume;
   Array1DReal AreaCell;
   Array2DReal EdgeSignOnCell;
   Array1DReal DcEdge;
   Array1DReal DvEdge;
   Array1DReal FEdge;
   Array2DReal WeightsOnEdge;
   Array1DI4 MinLayerEdgeBot;
   Array1DI4 MaxLayerEdgeTop;
};

/// Edge value of the barotropic pressure deviation from the reference column,
/// centered or upwinded to match the flux-thickness choice used elsewhere.
KOKKOS_INLINE_FUNCTION Real deltaBtrPressureEdge(Real Delta0, Real Delta1,
                                                 Real NormalBtrVelEdge,
                                                 bool Upwind) {
   if (!Upwind)
      return 0.5_Real * (Delta0 + Delta1);
   if (NormalBtrVelEdge > 0._Real)
      return Delta0;
   if (NormalBtrVelEdge < 0._Real)
      return Delta1;
   return Math::max(Delta0, Delta1);
}

} // namespace OMEGA

#endif
