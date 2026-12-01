//===-- SundialsBarotropicFBStepper.cpp - FB-PC barotropic ----*- C++ -*-===//
//
// Forward-backward predictor-corrector barotropic stepper, the Omega default
// scheme, with the substeps taken by the SUNDIALS ARKODE ERKStep integrator.
//
//===----------------------------------------------------------------------===//

#include "SundialsBarotropicFBStepper.h"
#include "AuxiliaryState.h"
#include "Eos.h"
#include "Error.h"
#include "GlobalConstants.h"
#include "Logging.h"
#include "Pacer.h"

#include <arkode/arkode.h>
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
      ABORT_ERROR("SundialsBarotropicFBStepper: {} failed with {}", Call,
                  ARKodeGetReturnFlagName(Flag));
}

// Right-hand side called by ARKODE
int barotropicFBRHS(sunrealtype T, N_Vector Y, N_Vector YDot, void *UserData) {
   static_cast<SundialsBarotropicFBStepper *>(UserData)->computeRHS(Y, YDot);
   return 0;
}

#ifdef OMEGA_SUNDIALS_MATCHES_REAL
// Device data of one piece of a state vector
Real *pieceData(N_Vector Vec, int Piece) {
   return N_VGetDeviceArrayPointer(N_VGetSubvector_MPIManyVector(Vec, Piece));
}
#endif

// Butcher table of one predictor-corrector substep; see the header
ARKodeButcherTable createFBTable() {
   using S              = SundialsBarotropicFBStepper;
   constexpr int NStg   = 4;
   const sunrealtype G1 = S::Gamma1, G2 = S::Gamma2, G3 = S::Gamma3;
   // clang-format off
   sunrealtype A[NStg * NStg] = {
       0,  0,  0,  0,
       G1, 0,  0,  0,
       1,  G2, 0,  0,
       0,  G2, G3, 0};
   // clang-format on
   sunrealtype B[NStg] = {0, 0, 1, 1};
   sunrealtype C[NStg] = {0, G1, 1 + G2, G2 + G3};
   // First order, no embedding: the substeps have a fixed length
   return ARKodeButcherTable_Create(NStg, 1, 0, C, A, B, nullptr);
}

} // namespace

//------------------------------------------------------------------------------
SundialsBarotropicFBStepper::SundialsBarotropicFBStepper(
    const std::string &InName, const AuxiliaryState *InAuxState,
    const HorzMesh *InMesh, Halo *InMeshHalo, const VertCoord *InVCoord)
    : BarotropicStepper(InName, "SundialsForwardBackward", InAuxState, InMesh,
                        InMeshHalo, InVCoord) {

#ifndef OMEGA_SUNDIALS_MATCHES_REAL
   ABORT_ERROR("{}: the SUNDIALS barotropic stepper needs SUNDIALS built in "
               "the precision of Omega's Real",
               Name);
#endif

   Table = createFBTable();
   OMEGA_REQUIRE(Table, "{}: creating the forward-backward table failed", Name);

   // Halo ranges as in SplitExplicitBarotropicPCStepper: every stage fills
   // one halo layer less than its inputs cover when its stencil needs it
   const I4 HaloWidth = static_cast<I4>(Mesh->NCellsHaloH.extent(0));
   if (HaloWidth < 3)
      ABORT_ERROR("{}: the forward-backward barotropic stepper needs a "
                  "Decomp HaloWidth of at least 3, got {}",
                  Name, HaloWidth);
   const I4 HaloAll = HaloWidth - 1;
   StageRange[0]    = Mesh->NEdgesHaloH(HaloAll);     // velocity predictor
   StageRange[1]    = Mesh->NCellsHaloH(HaloAll - 1); // pressure predictor
   StageRange[2]    = Mesh->NEdgesHaloH(HaloAll - 1); // velocity corrector
   StageRange[3]    = Mesh->NCellsHaloH(HaloAll - 2); // pressure corrector

   Vel            = Array1DReal("BtrFBVel" + Name, Mesh->NEdgesSize);
   Press          = Array1DReal("BtrFBPress" + Name, Mesh->NCellsSize);
   VelStepStart   = Array1DReal("BtrFBVelStepStart" + Name, Mesh->NEdgesSize);
   PressStepStart = Array1DReal("BtrFBPressStepStart" + Name, Mesh->NCellsSize);
   PressRef       = Array1DReal("BtrFBPressRef" + Name, Mesh->NCellsSize);
   deepCopy(Vel, 0._Real);
   deepCopy(Press, 0._Real);
   deepCopy(VelStepStart, 0._Real);
   deepCopy(PressStepStart, 0._Real);
   deepCopy(PressRef, 0._Real);

   LOG_INFO("{}: SUNDIALS forward-backward predictor-corrector barotropic "
            "stepper, Gamma1={}, Gamma2={}, Gamma3={}",
            Name, Gamma1, Gamma2, Gamma3);
}

//------------------------------------------------------------------------------
SundialsBarotropicFBStepper::~SundialsBarotropicFBStepper() {
   if (ArkMem)
      ARKodeFree(&ArkMem);
   if (StateVec)
      N_VDestroy(StateVec);
   VelVec.reset();
   PressVec.reset();
   if (Table)
      ARKodeButcherTable_Free(Table);
   if (Ctx)
      SUNContext_Free(&Ctx);
}

//------------------------------------------------------------------------------
void SundialsBarotropicFBStepper::createIntegrator() {

#ifdef OMEGA_SUNDIALS_MATCHES_REAL
   const MPI_Comm Comm = MeshHalo->getComm();
   if (SUNContext_Create(Comm, &Ctx) != SUN_SUCCESS)
      ABORT_ERROR("{}: SUNContext_Create failed", Name);

   VelVec   = wrapArray(Vel, Ctx);
   PressVec = wrapArray(Press, Ctx);

   N_Vector Pieces[2] = {VelVec->get(), PressVec->get()};
   StateVec           = N_VMake_MPIManyVector(Comm, 2, Pieces, Ctx);
   OMEGA_REQUIRE(StateVec, "{}: N_VMake_MPIManyVector failed", Name);

   ArkMem = ERKStepCreate(barotropicFBRHS, 0.0, StateVec, Ctx);
   OMEGA_REQUIRE(ArkMem, "{}: ERKStepCreate failed", Name);
   checkArkode(ERKStepSetTable(ArkMem, Table), "ERKStepSetTable");
   checkArkode(ARKodeSetUserData(ArkMem, this), "ARKodeSetUserData");
   // One step per call needs no interpolation
   checkArkode(ARKodeSetInterpolantType(ArkMem, ARK_INTERP_NONE),
               "ARKodeSetInterpolantType");
#endif
}

//------------------------------------------------------------------------------
// Tendency of one stage: the velocity tendency fu at stages 0 and 2 and the
// pressure-anomaly tendency fB at stages 1 and 3, zero elsewhere. The halos
// of the substep start are exchanged at stage 0, on ARKODE's copy of the
// state; the later stages are formed by ARKODE over whole arrays, so their
// halos are valid over the shrinking ranges.
void SundialsBarotropicFBStepper::computeRHS(N_Vector Y, N_Vector YDot) {

#ifdef OMEGA_SUNDIALS_MATCHES_REAL
   int Stage = 0, NStages = 0;
   checkArkode(ARKodeGetStageIndex(ArkMem, &Stage, &NStages),
               "ARKodeGetStageIndex");
   OMEGA_REQUIRE(Stage >= 0 && Stage < 4, "{}: unexpected stage {}", Name,
                 Stage);

   Pacer::start("BtrFB:rhs", 3);

   const I4 NEdgesSize = Mesh->NEdgesSize;
   const I4 NCellsSize = Mesh->NCellsSize;

   Array1DReal YVel(pieceData(Y, 0), NEdgesSize);
   Array1DReal YPress(pieceData(Y, 1), NCellsSize);
   Array1DReal DVel(pieceData(YDot, 0), NEdgesSize);
   Array1DReal DPress(pieceData(YDot, 1), NCellsSize);

   if (Stage == 0) {
      Pacer::start("BtrFB:halo", 3);
      MeshHalo->exchangeFullArrayHalo(YVel, OnEdge);
      MeshHalo->exchangeFullArrayHalo(YPress, OnCell);
      Pacer::stop("BtrFB:halo", 3);
   }

   Eos *EqState                   = Eos::getInstance();
   const bool UpwindFluxThickness = upwindFluxThickness();
   constexpr Real RhoGravity      = RhoSw * Gravity;
   const I4 Range                 = StageRange[Stage];

   Array1DReal LocForcing     = Forcing;
   Array1DReal LocPressRef    = PressRef;
   Array1DReal LocColumnThick = ColumnFluxThickEdge;

   OMEGA_SCOPE(CellsOnEdge, Mesh->CellsOnEdge);
   OMEGA_SCOPE(NEdgesOnCell, Mesh->NEdgesOnCell);
   OMEGA_SCOPE(EdgesOnCell, Mesh->EdgesOnCell);
   OMEGA_SCOPE(EdgeSignOnCell, Mesh->EdgeSignOnCell);
   OMEGA_SCOPE(NEdgesOnEdge, Mesh->NEdgesOnEdge);
   OMEGA_SCOPE(EdgesOnEdge, Mesh->EdgesOnEdge);
   OMEGA_SCOPE(WeightsOnEdge, Mesh->WeightsOnEdge);
   OMEGA_SCOPE(DcEdge, Mesh->DcEdge);
   OMEGA_SCOPE(DvEdge, Mesh->DvEdge);
   OMEGA_SCOPE(AreaCell, Mesh->AreaCell);
   OMEGA_SCOPE(FEdge, Mesh->FEdge);
   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);
   OMEGA_SCOPE(EdgeMask, VCoord->EdgeMask);
   OMEGA_SCOPE(DepthMeanSpecVol, EqState->DepthMeanSpecificVolume);

   if (Stage == 0 || Stage == 2) {
      // Velocity tendency: Coriolis, pressure gradient and forcing
      deepCopy(DPress, 0._Real);
      parallelFor(
          "btrFBVelTend", {NEdgesSize}, KOKKOS_LAMBDA(I4 IEdge) {
             DVel(IEdge) = 0._Real;
             if (IEdge >= Range)
                return;
             const I4 KMin = MinLayerEdgeBot(IEdge);
             if (MaxLayerEdgeTop(IEdge) < KMin)
                return;
             const I4 Cell0  = CellsOnEdge(IEdge, 0);
             const I4 Cell1  = CellsOnEdge(IEdge, 1);
             const Real Mask = EdgeMask(IEdge, KMin);

             Real CoriolisTend = 0._Real;
             for (I4 J = 0; J < NEdgesOnEdge(IEdge); ++J) {
                const I4 JEdge = EdgesOnEdge(IEdge, J);
                CoriolisTend +=
                    WeightsOnEdge(IEdge, J) * YVel(JEdge) * FEdge(JEdge);
             }
             const Real MeanSpecVolEdge =
                 0.5_Real * (DepthMeanSpecVol(Cell0) + DepthMeanSpecVol(Cell1));
             const Real PressGrad =
                 (YPress(Cell1) - YPress(Cell0)) / DcEdge(IEdge);
             DVel(IEdge) = Mask * (CoriolisTend - MeanSpecVolEdge * PressGrad +
                                   LocForcing(IEdge));
          });
   } else {
      // Pressure-anomaly tendency, minus the divergence of the flux formed
      // with the blended velocity and pressure anomaly of the stage
      deepCopy(DVel, 0._Real);
      parallelFor(
          "btrFBPressTend", {NCellsSize}, KOKKOS_LAMBDA(I4 ICell) {
             DPress(ICell) = 0._Real;
             if (ICell >= Range)
                return;
             Real FluxDivTend = 0._Real;
             for (I4 J = 0; J < NEdgesOnCell(ICell); ++J) {
                const I4 JEdge = EdgesOnCell(ICell, J);
                if (MaxLayerEdgeTop(JEdge) < MinLayerEdgeBot(JEdge))
                   continue;
                const I4 Cell0 = CellsOnEdge(JEdge, 0);
                const I4 Cell1 = CellsOnEdge(JEdge, 1);
                const Real Flux =
                    btrEdgeFlux(RhoGravity, LocColumnThick(JEdge),
                                YPress(Cell0) - LocPressRef(Cell0),
                                YPress(Cell1) - LocPressRef(Cell1), YVel(JEdge),
                                UpwindFluxThickness);
                FluxDivTend += EdgeSignOnCell(ICell, J) * DvEdge(JEdge) * Flux;
             }
             DPress(ICell) = FluxDivTend / AreaCell(ICell);
          });
   }

   Pacer::stop("BtrFB:rhs", 3);
#else
   ABORT_ERROR("{}: SUNDIALS precision does not match Real", Name);
#endif
}

//------------------------------------------------------------------------------
// Adds the substep's end velocity and its flux, formed as in the Omega
// stepper with the pressure anomaly blended between the substep start and
// end, to the window sums on owned edges
void SundialsBarotropicFBStepper::accumulateAverages() {

   const bool UpwindFluxThickness = upwindFluxThickness();
   constexpr Real RhoGravity      = RhoSw * Gravity;
   const Real G2                  = Gamma2;
   const Real G3                  = Gamma3;

   Array1DReal LocVel         = Vel;
   Array1DReal LocPress       = Press;
   Array1DReal LocVelStart    = VelStepStart;
   Array1DReal LocPressStart  = PressStepStart;
   Array1DReal LocPressRef    = PressRef;
   Array1DReal LocColumnThick = ColumnFluxThickEdge;
   Array1DReal LocVelSum      = VelSum;
   Array1DReal LocFluxSum     = FluxSum;

   OMEGA_SCOPE(CellsOnEdge, Mesh->CellsOnEdge);
   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);

   parallelFor(
       "btrFBAccumulate", {Mesh->NEdgesOwned}, KOKKOS_LAMBDA(I4 IEdge) {
          LocVelSum(IEdge) += LocVel(IEdge);
          if (MaxLayerEdgeTop(IEdge) < MinLayerEdgeBot(IEdge))
             return;
          const I4 Cell0 = CellsOnEdge(IEdge, 0);
          const I4 Cell1 = CellsOnEdge(IEdge, 1);
          const Real Press0 =
              btrFeedbackBlend(G2, LocPressStart(Cell0), LocPress(Cell0));
          const Real Press1 =
              btrFeedbackBlend(G2, LocPressStart(Cell1), LocPress(Cell1));
          const Real VelEdge =
              btrFeedbackBlend(G3, LocVelStart(IEdge), LocVel(IEdge));
          LocFluxSum(IEdge) += btrEdgeFlux(
              RhoGravity, LocColumnThick(IEdge), Press0 - LocPressRef(Cell0),
              Press1 - LocPressRef(Cell1), VelEdge, UpwindFluxThickness);
       });
}

//------------------------------------------------------------------------------
void SundialsBarotropicFBStepper::advance(const BarotropicInput &In,
                                          const BarotropicOutput &Out) {

   if (In.NSubsteps < 1 || In.Window <= 0)
      LOG_CRITICAL("{}: invalid barotropic window {} s with {} substeps", Name,
                   In.Window, In.NSubsteps);

   Pacer::start("BtrFB:advance", 2);

   if (!ArkMem)
      createIntegrator();

   // Inputs held fixed over the window. The reference is copied because the
   // pressure output may alias it.
   computeColumnFluxThickness();
   deepCopy(PressRef, In.PressRef);
   Forcing = In.Forcing;
   VelSum  = Out.Vel;
   FluxSum = Out.FluxAvg;

   // Start of the window; the velocity average includes the start value
   deepCopy(Vel, In.VelStart);
   deepCopy(Press, In.PressStart);
   deepCopy(VelSum, In.VelStart);
   deepCopy(FluxSum, 0._Real);

   const Real StepSize = In.Window / In.NSubsteps;
   checkArkode(ARKodeReset(ArkMem, 0.0, StateVec), "ARKodeReset");
   checkArkode(ARKodeSetFixedStep(ArkMem, StepSize), "ARKodeSetFixedStep");

   sunrealtype TReached = 0.0;
   for (I4 Step = 0; Step < In.NSubsteps; ++Step) {
      deepCopy(VelStepStart, Vel);
      deepCopy(PressStepStart, Press);
      checkArkode(ARKodeEvolve(ArkMem, (Step + 1) * StepSize, StateVec,
                               &TReached, ARK_ONE_STEP),
                  "ARKodeEvolve");
      accumulateAverages();
   }

   // Window averages and the pressure anomaly at the end of the window
   const Real InvVelCount  = 1._Real / (In.NSubsteps + 1);
   const Real InvFluxCount = 1._Real / In.NSubsteps;
   Array1DReal OutVel      = Out.Vel;
   Array1DReal OutFlux     = Out.FluxAvg;
   parallelFor(
       "btrFBAverage", {Mesh->NEdgesOwned}, KOKKOS_LAMBDA(I4 IEdge) {
          OutVel(IEdge) *= InvVelCount;
          OutFlux(IEdge) *= InvFluxCount;
       });
   deepCopy(Out.Press, Press);

   MeshHalo->exchangeFullArrayHalo(OutVel, OnEdge);
   MeshHalo->exchangeFullArrayHalo(OutFlux, OnEdge);
   Array1DReal OutPress = Out.Press;
   MeshHalo->exchangeFullArrayHalo(OutPress, OnCell);

   Pacer::stop("BtrFB:advance", 2);
}

} // namespace OMEGA
//===----------------------------------------------------------------------===//
