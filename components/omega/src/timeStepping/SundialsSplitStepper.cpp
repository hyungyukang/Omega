//===-- SundialsSplitStepper.cpp - split RK2 with SUNDIALS ----*- C++ -*-===//
//
// Split time stepper that takes the SplitExplicitRK2 steps with the SUNDIALS
// ARKODE ERKStep integrator forming the baroclinic Runge-Kutta stages; see
// SundialsSplitStepper.h.
//
//===----------------------------------------------------------------------===//

#include "SundialsSplitStepper.h"
#include "Config.h"
#include "Logging.h"
#include "Pacer.h"

#include <arkode/arkode.h>
#include <arkode/arkode_butcher_erk.h>
#include <arkode/arkode_erkstep.h>
#include <nvector/nvector_mpimanyvector.h>

// SUNDIALS is built once, in the precision of Omega's Real; see
// SundialsStepper.cpp
#if defined(OMEGA_SINGLE_PRECISION) == defined(SUNDIALS_SINGLE_PRECISION)
#define OMEGA_SUNDIALS_MATCHES_REAL
#endif

namespace OMEGA {

namespace {

void checkArkode(int Flag, const std::string &Call) {
   if (Flag < 0)
      ABORT_ERROR("SundialsSplitStepper: {} failed with {}", Call,
                  ARKodeGetReturnFlagName(Flag));
}

#ifdef OMEGA_SUNDIALS_MATCHES_REAL
// Device data of one piece of a state vector
Real *pieceData(N_Vector Vec, int Piece) {
   return N_VGetDeviceArrayPointer(N_VGetSubvector_MPIManyVector(Vec, Piece));
}
#endif

// Right-hand side called by ARKODE
int splitRHS(sunrealtype T, N_Vector Y, N_Vector YDot, void *UserData) {
   const auto *Stepper = static_cast<const SundialsSplitStepper *>(UserData);
   Stepper->computeStageRHS(Stepper->getStageIndex(), YDot);
   return 0;
}

// Called by ARKODE once it has formed an intermediate stage
int splitStage(sunrealtype T, N_Vector Y, void *UserData) {
   const auto *Stepper = static_cast<const SundialsSplitStepper *>(UserData);
   Stepper->prepareStage(Stepper->getStageIndex());
   return 0;
}

} // namespace

//------------------------------------------------------------------------------
SundialsSplitStepper::SundialsSplitStepper(
    const std::string &InName, const TimeInterval &InTimeStep,
    const TimeStepperStartType InStartType, const TimeInstant &InStartTime,
    const TimeStepperStopType InStopType, std::optional<TimeInstant> InStopTime,
    std::optional<TimeInterval> InDuration)
    : SplitExplicitRK2Stepper(InName, TimeStepperType::SundialsSplit,
                              InTimeStep, InStartType, InStartTime, InStopType,
                              InStopTime, InDuration) {

#ifndef OMEGA_SUNDIALS_MATCHES_REAL
   ABORT_ERROR("TimeStepper {}: SundialsSplit needs SUNDIALS built in the "
               "precision of Omega's Real",
               Name);
#endif

   SplitMethod         = "RK2";
   Config *OmegaConfig = Config::getOmegaConfig();
   if (OmegaConfig) {
      Config TimeIntConfig("TimeIntegration");
      Config SundialsConfig("Sundials");
      if (OmegaConfig->get(TimeIntConfig).isSuccess() &&
          TimeIntConfig.get(SundialsConfig).isSuccess())
         SundialsConfig.get("SplitMethod", SplitMethod);
   }

   if (SplitMethod != "RK2")
      ABORT_ERROR("TimeStepper {}: Sundials::SplitMethod should be 'RK2' (the "
                  "explicit midpoint method of SplitExplicitRK2) but got {}",
                  Name, SplitMethod);
   Table = ARKodeButcherTable_LoadERK(ARKODE_EXPLICIT_MIDPOINT_EULER_2_1_2);
   OMEGA_REQUIRE(Table, "TimeStepper {}: loading the midpoint table failed",
                 Name);

   if (SEConfig.NTimeStepIteration != 2)
      LOG_WARN("TimeStepper {}: SundialsSplit RK2 takes the two stages of the "
               "midpoint method and ignores NTimeStepIteration={}",
               Name, SEConfig.NTimeStepIteration);

   LOG_INFO("TimeStepper {}: SundialsSplit with baroclinic method {} "
            "(ARKODE_EXPLICIT_MIDPOINT_EULER_2_1_2)",
            Name, SplitMethod);
}

//------------------------------------------------------------------------------
SundialsSplitStepper::~SundialsSplitStepper() {
   if (ArkMem)
      ARKodeFree(&ArkMem);
   for (auto &Entry : StateVectors)
      N_VDestroy(Entry.second);
   StateVectors.clear();
   ArrayVectors.clear();
   if (Table)
      ARKodeButcherTable_Free(Table);
   if (Ctx)
      SUNContext_Free(&Ctx);
}

//------------------------------------------------------------------------------
void SundialsSplitStepper::finalizeInit() {

   SplitExplicitRK2Stepper::finalizeInit();

   if (SEConfig.SplitFactor == 0._Real)
      ABORT_ERROR("TimeStepper {}: SundialsSplit needs a barotropic split",
                  Name);

   StageTracers = Array3DReal(
       "SundialsSplitStageTracers" + Name, Tend->TracerTend.extent_int(0),
       Tend->TracerTend.extent_int(1), Tend->TracerTend.extent_int(2));
   deepCopy(StageTracers, 0._Real);
}

//------------------------------------------------------------------------------
int SundialsSplitStepper::getStageIndex() const {
   int Stage = 0, MaxStages = 0;
   checkArkode(ARKodeGetStageIndex(ArkMem, &Stage, &MaxStages),
               "ARKodeGetStageIndex");
   return Stage;
}

//------------------------------------------------------------------------------
N_Vector
SundialsSplitStepper::getStateVector(const Array2DReal &Thickness,
                                     const Array2DReal &BclVelocity,
                                     const Array3DReal &WeightedTracers) const {

   const std::array<const Real *, 3> Key = {
       Thickness.data(), BclVelocity.data(), WeightedTracers.data()};
   auto Found = StateVectors.find(Key);
   if (Found != StateVectors.end())
      return Found->second;

#ifdef OMEGA_SUNDIALS_MATCHES_REAL
   // packTendencies relies on the pieces matching the tendency arrays
   OMEGA_REQUIRE(Thickness.size() == Tend->PseudoThicknessTend.size() &&
                     BclVelocity.size() == Tend->NormalVelocityTend.size() &&
                     WeightedTracers.size() == Tend->TracerTend.size(),
                 "TimeStepper {}: state arrays do not match the tendency "
                 "arrays",
                 Name);

   auto arrayVector = [&](const auto &Arr) {
      auto &Vec = ArrayVectors[{Arr.data(), Arr.size()}];
      if (!Vec)
         Vec = wrapArray(Arr, Ctx);
      return Vec->get();
   };
   N_Vector Pieces[3] = {arrayVector(Thickness), arrayVector(BclVelocity),
                         arrayVector(WeightedTracers)};

   N_Vector Vec = N_VMake_MPIManyVector(MeshHalo->getComm(), 3, Pieces, Ctx);
   OMEGA_REQUIRE(Vec, "TimeStepper {}: N_VMake_MPIManyVector failed", Name);
   StateVectors.emplace(Key, Vec);
   return Vec;
#else
   ABORT_ERROR("TimeStepper {}: SUNDIALS precision does not match Real", Name);
   return nullptr;
#endif
}

//------------------------------------------------------------------------------
void SundialsSplitStepper::createIntegrator(N_Vector Template) const {

   ArkMem = ERKStepCreate(splitRHS, 0.0, Template, Ctx);
   OMEGA_REQUIRE(ArkMem, "TimeStepper {}: ERKStepCreate failed", Name);

   checkArkode(ERKStepSetTable(ArkMem, Table), "ERKStepSetTable");
   checkArkode(
       ARKodeSetUserData(ArkMem, const_cast<SundialsSplitStepper *>(this)),
       "ARKodeSetUserData");
   checkArkode(ARKodeSetPostprocessStageFn(ArkMem, splitStage),
               "ARKodeSetPostprocessStageFn");
   // One step per call needs no interpolation
   checkArkode(ARKodeSetInterpolantType(ArkMem, ARK_INTERP_NONE),
               "ARKodeSetInterpolantType");
}

//------------------------------------------------------------------------------
// Right-hand side of a stage. The stage state is in the next time level,
// which equals the current one at the first stage; the tendencies are
// computed as in the iteration of SplitExplicitRK2 with the same index.
void SundialsSplitStepper::computeStageRHS(int Stage, N_Vector YDot) const {

   const I4 CurLevel  = 0;
   const I4 NextLevel = 1;
   OceanState *State  = StepState;

   // Time of the velocity tendencies and the tracers they use: the start of
   // the step at the first stage, the midpoint afterwards
   const TimeInstant VelStageTime =
       Stage == 0 ? StepStart : StepStart + 0.5 * TimeStep;
   const Array3DReal StageTracerArray =
       Stage == 0 ? Tracers::getAll(CurLevel) : StageTracers;

   // Stage 1: baroclinic velocity tendency, Coriolis iteration and the
   // barotropic forcing
   doBaroclinicVelocityUpdate(State, StageTracerArray, CurLevel, NextLevel,
                              VelStageTime, TimeStep, Stage);

   Pacer::start("SundialsSplit:haloStage1", 3);
   Array2DReal NormalBclVelNext = State->getNormalBaroclinicVelocity(NextLevel);
   MeshHalo->exchangeFullArrayHalo(NormalBclVelNext, OnEdge);
   Pacer::stop("SundialsSplit:haloStage1", 3);

   // Stage 2: barotropic advance from the start of the step
   doBarotropicVelocityUpdate(State, CurLevel, NextLevel);

   computeTransportVelocity(State, NextLevel);

   // Stage 3: thickness and tracer tendencies with the corrected transport
   // velocity; frazil totals are counted with the stage weight
   Pacer::start("SundialsSplit:stage3Tend", 2);
   AuxState->computePseudoThicknessTracerAux(State, StageTracerArray, NextLevel,
                                             NextLevel, TimeStep,
                                             SEScratch.TransportVelocityAdd);
   const TimeInstant MidTime = StepStart + 0.5 * TimeStep;
   Tend->computePseudoThicknessTendenciesOnly(State, AuxState, NextLevel,
                                              NextLevel, MidTime);
   Tend->computeTracerTendenciesOnly(State, AuxState, StageTracerArray,
                                     NextLevel, NextLevel, MidTime,
                                     Table->b[Stage]);
   Pacer::stop("SundialsSplit:stage3Tend", 2);

   packTendencies(YDot);
}

//------------------------------------------------------------------------------
// Prepares the midpoint stage, as SplitExplicitRK2 prepares the state for its
// second iteration. ARKODE has formed the midpoint thickness and baroclinic
// velocity; the tracers for the tendencies are the average of the start and
// provisional end concentrations, computed from the first stage's
// tendencies, which are still held, and the barotropic pressure anomaly is
// reset from the midpoint thickness.
void SundialsSplitStepper::prepareStage(int Stage) const {

   const I4 CurLevel  = 0;
   const I4 NextLevel = 1;
   OceanState *State  = StepState;

   updateTracersToMidpoint(StageTracers, Tracers::getAll(CurLevel), State,
                           CurLevel, TimeStep);
   finalizeTimeStepIterationState(State, CurLevel, NextLevel, false);

   const MPI_Comm Comm = MeshHalo->getComm();
   Pacer::timingBarrier("SundialsSplit:haloStageBarrier", 3, Comm);
   Pacer::start("SundialsSplit:haloStage", 3);
   State->exchangeHalo(NextLevel);
   MeshHalo->exchangeFullArrayHalo(StageTracers, OnCell);
   Pacer::stop("SundialsSplit:haloStage", 3);
}

//------------------------------------------------------------------------------
// Copies the tendencies into YDot: the thickness and weighted-tracer
// tendencies and the baroclinic velocity tendency without the barotropic
// forcing, with which the Coriolis iteration updated the baroclinic velocity.
// Inactive layers and padding get zero, so ARKODE leaves them unchanged.
void SundialsSplitStepper::packTendencies(N_Vector YDot) const {

#ifdef OMEGA_SUNDIALS_MATCHES_REAL
   Pacer::start("SundialsSplit:packTendencies", 3);

   const Array2DReal ThickTend  = Tend->PseudoThicknessTend;
   const Array2DReal BclVelTend = SEScratch.IterVelocityTend;
   const Array1DReal BtrForcing = SEScratch.BarotropicForcing;
   const Array3DReal TracerTend = Tend->TracerTend;
   const Array2DReal ThickDot(pieceData(YDot, 0), ThickTend.extent(0),
                              ThickTend.extent(1));
   const Array2DReal VelDot(pieceData(YDot, 1), BclVelTend.extent(0),
                            BclVelTend.extent(1));
   const Array3DReal TracerDot(pieceData(YDot, 2), TracerTend.extent(0),
                               TracerTend.extent(1), TracerTend.extent(2));

   OMEGA_SCOPE(MinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(MaxLayerCell, VCoord->MaxLayerCell);
   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);
   const I4 NCellsAll = Mesh->NCellsAll;
   const I4 NEdgesAll = Mesh->NEdgesAll;

   parallelFor(
       "sundialsSplitPackThickness",
       {ThickTend.extent_int(0), ThickTend.extent_int(1)},
       KOKKOS_LAMBDA(I4 ICell, I4 K) {
          const bool Active = ICell < NCellsAll && K >= MinLayerCell(ICell) &&
                              K <= MaxLayerCell(ICell);
          ThickDot(ICell, K) = Active ? ThickTend(ICell, K) : 0;
       });

   parallelFor(
       "sundialsSplitPackBclVelocity",
       {BclVelTend.extent_int(0), BclVelTend.extent_int(1)},
       KOKKOS_LAMBDA(I4 IEdge, I4 K) {
          const bool Active = IEdge < NEdgesAll &&
                              K >= MinLayerEdgeBot(IEdge) &&
                              K <= MaxLayerEdgeTop(IEdge);
          VelDot(IEdge, K) =
              Active ? BclVelTend(IEdge, K) - BtrForcing(IEdge) : 0;
       });

   parallelFor(
       "sundialsSplitPackTracers",
       {TracerTend.extent_int(0), TracerTend.extent_int(1),
        TracerTend.extent_int(2)},
       KOKKOS_LAMBDA(I4 L, I4 ICell, I4 K) {
          const bool Active = ICell < NCellsAll && K >= MinLayerCell(ICell) &&
                              K <= MaxLayerCell(ICell);
          TracerDot(L, ICell, K) = Active ? TracerTend(L, ICell, K) : 0;
       });

   Pacer::stop("SundialsSplit:packTendencies", 3);
#else
   ABORT_ERROR("TimeStepper {}: SUNDIALS precision does not match Real", Name);
#endif
}

//------------------------------------------------------------------------------
// Advances the state by one SplitExplicitRK2 step with ARKODE forming the
// stages
void SundialsSplitStepper::doStep(OceanState *State,   // model state
                                  TimeInstant &SimTime // current sim time
) const {

   OMEGA_REQUIRE(PrepareFirstStepCalled,
                 "prepareFirstStep was not called before doStep");
   if (!State)
      LOG_CRITICAL("Invalid State");

   const MPI_Comm Comm = MeshHalo->getComm();
   const I4 CurLevel   = 0;
   const I4 NextLevel  = 1;

   Array3DReal CurTracerArray  = Tracers::getAll(CurLevel);
   Array3DReal NextTracerArray = Tracers::getAll(NextLevel);

   resetFrazilFluxes();

   // As SplitExplicitRK2: the next level starts as a copy of the current one,
   // with the baroclinic velocity split off the current velocity. ARKODE
   // advances thickness-weighted tracers, kept in the next tracer level.
   initializeNextState(State, CurLevel, NextLevel, SEConfig.SplitFactor,
                       SEConfig.ReinitSplitVelocity);
   weightTracers(NextTracerArray, CurTracerArray, State, CurLevel);

   if (!Ctx) {
      if (SUNContext_Create(Comm, &Ctx) != SUN_SUCCESS)
         ABORT_ERROR("TimeStepper {}: SUNContext_Create failed", Name);
   }
   N_Vector StartVec = getStateVector(
       State->getPseudoThickness(CurLevel),
       State->getNormalBaroclinicVelocity(CurLevel), NextTracerArray);
   N_Vector EndVec = getStateVector(
       State->getPseudoThickness(NextLevel),
       State->getNormalBaroclinicVelocity(NextLevel), NextTracerArray);
   if (!ArkMem)
      createIntegrator(StartVec);

   R8 TimeStepSeconds;
   TimeStep.get(TimeStepSeconds, TimeUnits::Seconds);

   // ARKODE copies the start state, so the stages can overwrite the weighted
   // tracers it shares with the end state
   StepState = State;
   StepStart = SimTime;
   checkArkode(ARKodeReset(ArkMem, 0.0, StartVec), "ARKodeReset");
   checkArkode(ARKodeSetFixedStep(ArkMem, TimeStepSeconds),
               "ARKodeSetFixedStep");

   Pacer::start("SundialsSplit:arkodeEvolve", 2);
   sunrealtype TReached = 0.0;
   checkArkode(
       ARKodeEvolve(ArkMem, TimeStepSeconds, EndVec, &TReached, ARK_ONE_STEP),
       "ARKodeEvolve");
   Pacer::stop("SundialsSplit:arkodeEvolve", 2);
   StepState = nullptr;

   // The step result: tracer concentrations, the velocity from the
   // baroclinic and the window-averaged barotropic velocities, and the
   // barotropic pressure anomaly reset from the new thickness
   finalizeTracersUpdate(NextTracerArray, State, NextLevel);

   Array2DReal NormalVelNext    = State->getNormalVelocity(NextLevel);
   Array2DReal NormalBclVelNext = State->getNormalBaroclinicVelocity(NextLevel);
   Array1DReal NormalBtrVelNext = State->getNormalBarotropicVelocity(NextLevel);
   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);
   parallelForOuter(
       "sundialsSplitNormalVelocity", {Mesh->NEdgesAll},
       KOKKOS_LAMBDA(I4 IEdge, const TeamMember &Team) {
          const I4 KMin = MinLayerEdgeBot(IEdge);
          const I4 KMax = MaxLayerEdgeTop(IEdge);
          parallelForInner(
              Team, Range{KMin, KMax}, INNER_LAMBDA(I4 K) {
                 NormalVelNext(IEdge, K) =
                     NormalBclVelNext(IEdge, K) + NormalBtrVelNext(IEdge);
              });
       });
   finalizeTimeStepIterationState(State, CurLevel, NextLevel, false);

   // Update time levels (New -> Old) of prognostic variables with halo
   // exchanges
   Pacer::timingBarrier("SundialsSplit:haloExchBarrier", 3, Comm);
   Pacer::start("SundialsSplit:haloExch", 3);
   State->updateTimeLevels();
   Tracers::updateTimeLevels();
   Pacer::stop("SundialsSplit:haloExch", 3);

   applyImplicitVerticalMixing(State, CurLevel, CurLevel, CurLevel,
                               "SundialsSplit");

   // Advance the clock and update the simulation time
   StepClock->advance();
   SimTime = StepClock->getCurrentTime();
   ++StepCount;

   prepareNextStep(State, Tracers::getAll(CurLevel));
}

} // namespace OMEGA
//===----------------------------------------------------------------------===//
