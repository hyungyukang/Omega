#ifndef OMEGA_SUNDIALS_SPLIT_STEPPER_H
#define OMEGA_SUNDIALS_SPLIT_STEPPER_H
//===-- SundialsSplitStepper.h - split RK2 with SUNDIALS ------*- C++ -*-===//
//
/// \file
/// \brief Split time stepper whose baroclinic Runge-Kutta stages are formed
/// by the SUNDIALS ARKODE ERKStep integrator
///
/// SundialsSplitStepper takes the steps of SplitExplicitRK2Stepper with
/// ARKODE. The SplitExplicitRK2 predictor-corrector is the explicit midpoint
/// method (c = (0, 1/2), b = (0, 1)) for the baroclinic state
///    y = { pseudo thickness, baroclinic normal velocity,
///          thickness-weighted tracers },
/// which ARKODE advances by one step of length dt. The barotropic state
/// (barotropic normal velocity and pressure anomaly) is not part of y: the
/// right-hand side of every stage solves it again from the start of the step
/// with the configured BarotropicStepper, over the window [0, 2 dt] in
/// 2 NBtrSubcycles substeps for the explicit steppers, and uses its window
/// average, as Stage 2 of SplitExplicitRK2 does. The right-hand side of stage
/// i, at the stage state Y_i, takes the three stages of SplitExplicitRK2:
///  1. the baroclinic velocity tendency with the Coriolis iteration and the
///     barotropic forcing Gbar, which is removed from it,
///  2. the barotropic advance with that forcing,
///  3. the thickness and tracer tendencies with the corrected transport
///     velocity,
/// and returns them as the tendency of y. ARKODE forms the midpoint stage
/// y_n + dt/2 k_1 and the step y_n + dt k_2; a stage postprocessing
/// function replaces the midpoint tracers with the average of the start and
/// provisional end concentrations and resets the barotropic pressure anomaly
/// from the midpoint thickness, as SplitExplicitRK2 does. The result agrees
/// with SplitExplicitRK2 to round-off.
///
/// \ConfigInput
/// TimeIntegration:
///   TimeStepper: SundialsSplit
///   Sundials:
///     # Baroclinic Runge-Kutta method of SundialsSplit. RK2 (the explicit
///     # midpoint method of SplitExplicitRK2) is the only one so far.
///     SplitMethod: RK2
///   ModeSplitShare:
///     # Barotropic stepper and the other split options, as for
///     # SplitExplicitRK2; NTimeStepIteration is not used
/// \EndConfigInput
//
//===----------------------------------------------------------------------===//

#include "SplitExplicitRK2Stepper.h"
#include "SundialsVector.h"

#include <arkode/arkode_butcher.h>
#include <sundials/sundials_context.h>

#include <array>
#include <map>
#include <utility>

namespace OMEGA {

class SundialsSplitStepper : public SplitExplicitRK2Stepper {
 public:
   SundialsSplitStepper(
       const std::string &InName,              ///< [in] name of time stepper
       const TimeInterval &InTimeStep,         ///< [in] time step
       const TimeStepperStartType InStartType, ///< [in] option for starting
       const TimeInstant &InStartTime,         ///< [in] start time of sim
       const TimeStepperStopType InStopType,   ///< [in] option for stopping
       std::optional<TimeInstant> InStopTime,  ///< [in] stop time if AtTime
       std::optional<TimeInterval> InDuration  ///< [in] duration if AfterDur
   );

   ~SundialsSplitStepper() override;

   // The stepper owns SUNDIALS objects, which must not be freed twice
   SundialsSplitStepper(const SundialsSplitStepper &)            = delete;
   SundialsSplitStepper &operator=(const SundialsSplitStepper &) = delete;

   /// Advances the state by one time step
   void doStep(OceanState *State,   ///< [inout] model state
               TimeInstant &SimTime ///< [inout] current simulation time
   ) const override;

   /// Name of the baroclinic method
   const std::string &getSplitMethod() const { return SplitMethod; }

   // Called by ARKODE through static wrappers; public only because of CUDA
   // limitations on lambdas in non-public member functions

   /// Stage index of the step in progress
   int getStageIndex() const;

   /// Right-hand side of a stage: the three SplitExplicitRK2 stages at the
   /// stage state, returned as the tendency of y
   void computeStageRHS(int Stage,    ///< [in] stage index
                        N_Vector YDot ///< [out] tendency of y
   ) const;

   /// Prepares an intermediate stage that ARKODE has formed in the next time
   /// level
   void prepareStage(int Stage ///< [in] stage index
   ) const;

   /// Copies the thickness, baroclinic velocity and tracer tendencies into
   /// YDot, with zeros outside the active layers
   void packTendencies(N_Vector YDot ///< [out] tendency of y
   ) const;

 protected:
   void finalizeInit() override;

 private:
   /// Baroclinic Runge-Kutta method and its Butcher table
   std::string SplitMethod;
   ARKodeButcherTable Table = nullptr;

   /// SUNDIALS context and ERKStep memory, created on the first step
   mutable SUNContext Ctx = nullptr;
   mutable void *ArkMem   = nullptr;

   /// SUNDIALS vectors wrapping Omega arrays, kept by data pointer because
   /// the time levels swap their arrays every step
   mutable std::map<std::pair<const Real *, size_t>,
                    std::unique_ptr<SundialsVector>>
       ArrayVectors;
   mutable std::map<std::array<const Real *, 3>, N_Vector> StateVectors;

   /// State of the step in progress, for the ARKODE callbacks
   mutable OceanState *StepState = nullptr;
   mutable TimeInstant StepStart;

   /// Tracer concentrations of the midpoint stage
   Array3DReal StageTracers;

   /// Returns the state vector {thickness, baroclinic velocity, weighted
   /// tracers} made of three Omega arrays
   N_Vector getStateVector(const Array2DReal &Thickness,
                           const Array2DReal &BclVelocity,
                           const Array3DReal &WeightedTracers) const;

   /// Creates the ERKStep integrator, with Template giving the vector layout
   void createIntegrator(N_Vector Template) const;
};

} // namespace OMEGA

//===----------------------------------------------------------------------===//
#endif
