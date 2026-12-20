#ifndef OMEGA_SPLIT_EXPLICIT_BAROTROPIC_DFB_STEPPER_H
#define OMEGA_SPLIT_EXPLICIT_BAROTROPIC_DFB_STEPPER_H
//===-- SplitExplicitBarotropicDFBStepper.h - SE stage 2 -----*- C++ -*-===//
//
/// \file
/// \brief Dissipative forward-backward barotropic subcycle, integrated over
/// one baroclinic time step without a time filter.
//
//===----------------------------------------------------------------------===//

#include "Halo.h"
#include "HorzMesh.h"
#include "OceanState.h"
#include "SplitExplicitTypes.h"
#include "TimeMgr.h"

namespace OMEGA {

class AuxiliaryState;

class SplitExplicitBarotropicDFBStepper {
 public:
   void
   init(const AuxiliaryState *InAuxState, ///< [in] provisional auxiliary state
        SplitExplicitScratch *InScratch,  ///< [inout] split-explicit scratch
        const SplitExplicitConfig *InConfig, ///< [in] split-explicit options
        const Decomp *BarotropicDecomp,      ///< [in] barotropic decomp
        Halo *BarotropicHalo                 ///< [in] barotropic halo exchange
   );

   /// Advances the barotropic mode from the current time level over one stage
   /// time step and returns the endpoint barotropic velocity and the mean
   /// barotropic flux of the substeps.
   void doBarotropicVelocityUpdate(
       OceanState *State,                ///< [inout] model state
       I4 CurLevel,                      ///< [in] state time level to update
       I4 NextLevel,                     ///< [in] state time level to update
       const TimeInterval &StageTimeStep ///< [in] current stage time step
   ) const;

 private:
   const AuxiliaryState *AuxState      = nullptr;
   SplitExplicitScratch *Scratch       = nullptr;
   const SplitExplicitConfig *SEConfig = nullptr;
   const Decomp *BarotropicDecomp      = nullptr;
   Halo *BarotropicHalo                = nullptr;
};

} // namespace OMEGA

#endif
