//===-- SplitExplicitBarotropicDFBStepper.cpp - SE stage 2 ----*- C++ -*-===//
//
// Dissipative forward-backward barotropic subcycle (Demange et al. 2019, as
// used in FESOM2 by Banerjee et al. 2024) for Omega's barotropic pressure
// anomaly. Each outer iteration runs NBtrSubcycles substeps from the current
// time level over one stage time step, with no time filter. The formulation
// is in the dissipative forward-backward design document.
//
//===----------------------------------------------------------------------===//

#include "SplitExplicitBarotropicDFBStepper.h"
#include "AuxiliaryState.h"
#include "GlobalConstants.h"
#include "Logging.h"
#include "OmegaKokkos.h"
#include "Pacer.h"

#include <utility>

namespace OMEGA {

//------------------------------------------------------------------------------
void SplitExplicitBarotropicDFBStepper::init(
    const AuxiliaryState *InAuxState, SplitExplicitScratch *InScratch,
    const SplitExplicitConfig *InConfig, const Decomp *InBarotropicDecomp,
    Halo *InBarotropicHalo) {

   if (!InAuxState)
      LOG_CRITICAL("Invalid auxiliary state");
   if (!InScratch)
      LOG_CRITICAL("Invalid split-explicit scratch data");
   if (!InConfig)
      LOG_CRITICAL("Invalid split-explicit config");
   if (InConfig->NBtrSubcycles < 1)
      LOG_CRITICAL("Invalid split-explicit barotropic subcycle count");
   if (!InBarotropicDecomp)
      LOG_CRITICAL("Invalid barotropic decomp");
   if (!InBarotropicHalo)
      LOG_CRITICAL("Invalid barotropic halo");

   AuxState         = InAuxState;
   Scratch          = InScratch;
   SEConfig         = InConfig;
   BarotropicDecomp = InBarotropicDecomp;
   BarotropicHalo   = InBarotropicHalo;
}

//------------------------------------------------------------------------------
void SplitExplicitBarotropicDFBStepper::doBarotropicVelocityUpdate(
    OceanState *State, I4 CurLevel, I4 NextLevel,
    const TimeInterval &StageTimeStep) const {

   if (!Scratch)
      LOG_CRITICAL("Split-explicit barotropic time stepper not initialized");

   R8 StageTimeStepSeconds;
   StageTimeStep.get(StageTimeStepSeconds, TimeUnits::Seconds);

   const I4 NBtrSubcycles      = SEConfig->NBtrSubcycles;
   const Real BtrDt            = StageTimeStepSeconds / NBtrSubcycles;
   const Real InvNBtrSubcycles = 1._Real / NBtrSubcycles;
   const Real Theta            = SEConfig->BtrDissipationTheta;
   constexpr Real RhoGravity   = RhoSw * Gravity;

   Pacer::start("SE-RK2:stage2BtrDFB", 2);

   Array1DReal NormalBtrVelCur = State->getNormalBarotropicVelocity(CurLevel);
   Array1DReal BtrPressAnomalyCur =
       State->getBarotropicPressureAnomaly(CurLevel);
   Array1DReal NormalBtrVelNext = State->getNormalBarotropicVelocity(NextLevel);
   Array1DReal BtrPressAnomalyNext =
       State->getBarotropicPressureAnomaly(NextLevel);

   // Velocities of substeps m-2, m-1, m and m+1, and pressure anomalies of
   // substeps m and m+1
   Array1DReal NormalBtrVelSubcycleOlder =
       Scratch->NormalBarotropicVelocitySubcycleOlder;
   Array1DReal NormalBtrVelSubcycleOld =
       Scratch->NormalBarotropicVelocitySubcyclePre;
   Array1DReal NormalBtrVelSubcycleCur =
       Scratch->NormalBarotropicVelocitySubcycleCur;
   Array1DReal NormalBtrVelSubcycleNew =
       Scratch->NormalBarotropicVelocitySubcycleCor;
   Array1DReal BtrPressAnomalySubcycleCur =
       Scratch->BarotropicPressureAnomalySubcycleCur;
   Array1DReal BtrPressAnomalySubcycleNew =
       Scratch->BarotropicPressureAnomalySubcycleCor;

   Array1DReal BtrForcing      = Scratch->BarotropicForcing;
   Array1DReal BtrFlux         = Scratch->BarotropicFlux;
   Array1DReal BtrFluxSubcycle = Scratch->BarotropicFluxSubcycle;

   Array1DReal BaroclinicPseudoThicknessEdge =
       Scratch->BaroclinicPseudoThicknessEdge;

   const bool UpwindFluxThickness =
       AuxState->PseudoThicknessAux.FluxThickEdgeChoice ==
       FluxThickEdgeOption::Upwind;

   OMEGA_SCOPE(CellsOnEdge, BarotropicDecomp->CellsOnEdge);
   OMEGA_SCOPE(NEdgesOnCell, BarotropicDecomp->NEdgesOnCell);
   OMEGA_SCOPE(EdgesOnCell, BarotropicDecomp->EdgesOnCell);
   OMEGA_SCOPE(NEdgesOnEdge, BarotropicDecomp->NEdgesOnEdge);
   OMEGA_SCOPE(EdgesOnEdge, BarotropicDecomp->EdgesOnEdge);

   OMEGA_SCOPE(EdgeSignOnCell, Scratch->EdgeSignOnCell);
   OMEGA_SCOPE(AreaCell, Scratch->AreaCell);

   OMEGA_SCOPE(WeightsOnEdge, Scratch->WeightsOnEdge);
   OMEGA_SCOPE(DcEdge, Scratch->DcEdge);
   OMEGA_SCOPE(DvEdge, Scratch->DvEdge);
   OMEGA_SCOPE(FEdge, Scratch->FEdge);
   OMEGA_SCOPE(MinLayerEdgeBot, Scratch->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, Scratch->MaxLayerEdgeTop);
   OMEGA_SCOPE(EdgeMask, Scratch->EdgeMask);
   OMEGA_SCOPE(DepthMeanSpecVol, Scratch->DepthMeanSpecificVolume);

   deepCopy(NormalBtrVelSubcycleCur, NormalBtrVelCur);
   deepCopy(BtrPressAnomalySubcycleCur, BtrPressAnomalyCur);
   deepCopy(BtrFlux, 0._Real);

   // Each substep fills one halo layer less than its inputs cover: an edge
   // reads the pressure anomaly of its cells and the velocities of their
   // edges, and a cell reads the fluxes on its edges. The backward start uses
   // one more layer, so HaloWidth - 1 substeps run between exchanges.
   const I4 HaloWidth =
       static_cast<I4>(BarotropicDecomp->NCellsHaloH.extent(0));
   constexpr I4 MinHaloWidth = 2;

   if (HaloWidth < MinHaloWidth)
      ABORT_ERROR("Dissipative forward-backward barotropic subcycling needs a "
                  "Decomp HaloWidth of at least {}, got {}",
                  MinHaloWidth, HaloWidth);

   I4 CurHalo = HaloWidth - 1;

   // Start the AB3 Coriolis extrapolation with the velocities one and two
   // substeps before the start, from one backward substep. The extrapolated
   // velocity of the first substep is then centered in that substep.
   parallelFor(
       "btrVelocityBackwardStart", {BarotropicDecomp->NEdgesHaloH(CurHalo)},
       KOKKOS_LAMBDA(I4 IEdge) {
          const I4 KMin = MinLayerEdgeBot(IEdge);
          if (MaxLayerEdgeTop(IEdge) < KMin) {
             NormalBtrVelSubcycleOld(IEdge)   = 0._Real;
             NormalBtrVelSubcycleOlder(IEdge) = 0._Real;
             return;
          }

          const I4 Cell0 = CellsOnEdge(IEdge, 0);
          const I4 Cell1 = CellsOnEdge(IEdge, 1);

          Real CoriolisTend = 0._Real;
          for (I4 J = 0; J < NEdgesOnEdge(IEdge); ++J) {
             const I4 JEdge = EdgesOnEdge(IEdge, J);
             CoriolisTend += WeightsOnEdge(IEdge, J) *
                             NormalBtrVelSubcycleCur(JEdge) * FEdge(JEdge);
          }

          const Real MeanSpecVolEdge =
              0.5_Real * (DepthMeanSpecVol(Cell0) + DepthMeanSpecVol(Cell1));

          const Real BtrPressAnomalyGrad = (BtrPressAnomalySubcycleCur(Cell1) -
                                            BtrPressAnomalySubcycleCur(Cell0)) /
                                           DcEdge(IEdge);

          const Real BtrVelTend = CoriolisTend -
                                  MeanSpecVolEdge * BtrPressAnomalyGrad +
                                  BtrForcing(IEdge);

          const Real Mask = EdgeMask(IEdge);
          NormalBtrVelSubcycleOld(IEdge) =
              Mask * (NormalBtrVelSubcycleCur(IEdge) - BtrDt * BtrVelTend);
          NormalBtrVelSubcycleOlder(IEdge) =
              Mask *
              (NormalBtrVelSubcycleCur(IEdge) - 2._Real * BtrDt * BtrVelTend);
       });
   --CurHalo;

   for (I4 Subcycle = 0; Subcycle < NBtrSubcycles; ++Subcycle) {

      if (CurHalo < 1) {
         // Restore buffers. This is the only communication inside the subcycle.
         BarotropicHalo->exchangeFullArrayHalo(NormalBtrVelSubcycleOlder,
                                               OnEdge);
         BarotropicHalo->exchangeFullArrayHalo(NormalBtrVelSubcycleOld, OnEdge);
         BarotropicHalo->exchangeFullArrayHalo(NormalBtrVelSubcycleCur, OnEdge);
         BarotropicHalo->exchangeFullArrayHalo(BtrPressAnomalySubcycleCur,
                                               OnCell);
         CurHalo = HaloWidth - 1;
      }

      // Barotropic velocity update, forward in the pressure anomaly, and the
      // pressure transport of this substep, stored for the pressure update
      // and accumulated for the transport velocity
      parallelFor(
          "btrVelocityFluxUpdate", {BarotropicDecomp->NEdgesHaloH(CurHalo)},
          KOKKOS_LAMBDA(I4 IEdge) {
             const I4 KMin = MinLayerEdgeBot(IEdge);
             if (MaxLayerEdgeTop(IEdge) < KMin) {
                NormalBtrVelSubcycleNew(IEdge) = 0._Real;
                BtrFluxSubcycle(IEdge)         = 0._Real;
                return;
             }

             const I4 Cell0 = CellsOnEdge(IEdge, 0);
             const I4 Cell1 = CellsOnEdge(IEdge, 1);

             // The third-order Adams-Bashforth extrapolation of the velocity
             // keeps the explicit Coriolis term stable
             Real CoriolisTend = 0._Real;
             for (I4 J = 0; J < NEdgesOnEdge(IEdge); ++J) {
                const I4 JEdge = EdgesOnEdge(IEdge, J);
                const Real CoriolisVel =
                    (23._Real * NormalBtrVelSubcycleCur(JEdge) -
                     16._Real * NormalBtrVelSubcycleOld(JEdge) +
                     5._Real * NormalBtrVelSubcycleOlder(JEdge)) /
                    12._Real;
                CoriolisTend +=
                    WeightsOnEdge(IEdge, J) * CoriolisVel * FEdge(JEdge);
             }

             const Real MeanSpecVolEdge =
                 0.5_Real * (DepthMeanSpecVol(Cell0) + DepthMeanSpecVol(Cell1));

             const Real BtrPressAnomalyGrad =
                 (BtrPressAnomalySubcycleCur(Cell1) -
                  BtrPressAnomalySubcycleCur(Cell0)) /
                 DcEdge(IEdge);

             const Real NormalBtrVelEdge =
                 EdgeMask(IEdge) *
                 (NormalBtrVelSubcycleCur(IEdge) +
                  BtrDt *
                      (CoriolisTend - MeanSpecVolEdge * BtrPressAnomalyGrad +
                       BtrForcing(IEdge)));

             // The continuity update uses the new velocity extrapolated by
             // Theta times its increment, which damps gravity waves
             const Real FluxVelEdge =
                 NormalBtrVelEdge +
                 Theta * (NormalBtrVelEdge - NormalBtrVelSubcycleCur(IEdge));

             const Real DeltaBtrPressure0 =
                 BtrPressAnomalySubcycleCur(Cell0) - BtrPressAnomalyNext(Cell0);
             const Real DeltaBtrPressure1 =
                 BtrPressAnomalySubcycleCur(Cell1) - BtrPressAnomalyNext(Cell1);
             const Real DeltaBtrPressureEdge =
                 deltaBtrPressureEdge(DeltaBtrPressure0, DeltaBtrPressure1,
                                      FluxVelEdge, UpwindFluxThickness);

             const Real BtrPressureEdge =
                 RhoGravity * BaroclinicPseudoThicknessEdge(IEdge) +
                 DeltaBtrPressureEdge;
             const Real SubcycleBtrFlux = BtrPressureEdge * FluxVelEdge;

             NormalBtrVelSubcycleNew(IEdge) = NormalBtrVelEdge;
             BtrFluxSubcycle(IEdge)         = SubcycleBtrFlux;
             BtrFlux(IEdge) += SubcycleBtrFlux;
          });

      // Barotropic pressure anomaly update, backward in the velocity
      parallelFor(
          "btrPressureUpdate", {BarotropicDecomp->NCellsHaloH(CurHalo - 1)},
          KOKKOS_LAMBDA(I4 ICell) {
             Real BtrFluxDivTend = 0._Real;
             for (I4 J = 0; J < NEdgesOnCell(ICell); ++J) {
                const I4 JEdge = EdgesOnCell(ICell, J);
                BtrFluxDivTend += EdgeSignOnCell(ICell, J) * DvEdge(JEdge) *
                                  BtrFluxSubcycle(JEdge);
             }

             BtrPressAnomalySubcycleNew(ICell) =
                 BtrPressAnomalySubcycleCur(ICell) +
                 BtrDt * BtrFluxDivTend / AreaCell(ICell);
          });

      // Rotate the subcycle buffers so that each moves back one substep
      std::swap(NormalBtrVelSubcycleOlder, NormalBtrVelSubcycleOld);
      std::swap(NormalBtrVelSubcycleOld, NormalBtrVelSubcycleCur);
      std::swap(NormalBtrVelSubcycleCur, NormalBtrVelSubcycleNew);
      std::swap(BtrPressAnomalySubcycleCur, BtrPressAnomalySubcycleNew);

      --CurHalo;
   } // Subcycle

   parallelFor(
       "btrSubcycleFinalize", {BarotropicDecomp->NEdgesOwned},
       KOKKOS_LAMBDA(I4 IEdge) {
          NormalBtrVelNext(IEdge) = NormalBtrVelSubcycleCur(IEdge);
          BtrFlux(IEdge) *= InvNBtrSubcycles;
       });

   // Keep the endpoint pressure anomaly for diagnostics. The pressure anomaly
   // at the next level is reset from the column mass after Stage 3.
   deepCopy(Scratch->BarotropicPressureAnomalySubcycleCur,
            BtrPressAnomalySubcycleCur);

   BarotropicHalo->exchangeFullArrayHalo(NormalBtrVelNext, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(BtrFlux, OnEdge);

   Pacer::stop("SE-RK2:stage2BtrDFB", 2);
}

} // namespace OMEGA
