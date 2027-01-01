#include <algorithm>
#include <cctype>
#include <limits>
#include <math.h>
#include <optional>
#include <vector>

#include <AMReX_Algorithm.H>
#include <AMReX_CArena.H>
#include <AMReX_FabArrayBase.H>
#include <AMReX_MultiFabUtil.H>

#if defined(__linux__)
#include <malloc.h>
#endif

#include "GridUtility.h"
#include "LinearSolver.h"
#include "ParticleTracker.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;

//==========================================================
void Pic::fill_new_cells() {
  std::string nameFunc = "Pic::fill_new_cells";

  if (is_grid_empty())
    return;

  if (usePIC && !doNeedFillNewCell)
    return;

  timing_func(nameFunc);

  if (usePIC &&
      (pInfo.doPreSplitting || (pInfo.isPPVconstant && !is_fake_2d()))) {
    SetTargetPPC(2);
    isTargetPPCDefined = true;
    for (int i = 0; i < nSpecies; i++) {
      parts[i]->set_is_target_ppc_defined(isTargetPPCDefined);
    }
  }
  fill_new_fields();

  if (usePIC) {
    // Macroparticle seeding (and any per-particle modifications such as the
    // beam bulk override or the hybrid-wave Alfven velocity kick) is routed
    // through the InitialCondition plugin during fill_particles().
    fill_particles();
    // Seed nodeHybridMomentsPrev inside sum_moments before
    // calc_hybrid_dt_and_subcycle evaluates min_positive_stage_rho(), so
    // topology regrids after step 1 do not blend fresh rCur with unseeded zero
    // rPrev (artificially halving rMid and doubling the whistler subcycle
    // estimate).
    sum_moments(true, useHybridPIC);
    if (useHybridPIC) {
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        average_center_to_node(centerB[iLev], nodeB[iLev]);
        nodeB[iLev].FillBoundary(Geom(iLev).periodicity());
        if (iLev == 0) {
          apply_field_bc(node_status(iLev), nodeB[iLev], 0, 3, &Pic::get_node_B,
                         iLev, true, 0.0);
        }
      }
      if (useElectronPressureEq && !peStateInitialized_) {
        init_electron_pressure();
      } else if (useElectronPressureEq && peStateInitialized_) {
        refresh_new_electron_pressure();
      }
      if (useLe2009Pe && le2009B0 <= 0.0) {
        init_le2009_b0();
      }
#ifdef _MI_COUPLING_
      if (is_body_ionosphere()) {
        update_ionosphere(true);
      }
#endif
      compute_ambipolar_E();
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        assemble_ohm_E(centerB[iLev], total_center_B(centerB[iLev], iLev),
                       nodeE[iLev], iLev, 0.0);
        nodeE[iLev].FillBoundary(Geom(iLev).periodicity());
        if (iLev == 0) {
          apply_field_bc(node_status(iLev), nodeE[iLev], 0, nDim3,
                         &Pic::get_node_E, iLev, false, 0.0);
        }
      }
      if (doSmoothE) {
        for (int iLev = 0; iLev < n_lev(); ++iLev) {
          nodeE[iLev].FillBoundary(Geom(iLev).periodicity());
          smooth_E(nodeE[iLev], iLev);
          if (iLev == 0) {
            apply_field_bc(node_status(iLev), nodeE[iLev], 0, nDim3,
                           &Pic::get_node_E, iLev, false, 0.0);
          }
          if (use_body()) {
            apply_body_E_bc(nodeE[iLev], iLev);
          }
        }
      }
    }
    // div(E)-correction fields are full-PIC only.
    if (!useHybridPIC) {
#ifdef _MI_COUPLING_
      if (is_body_ionosphere()) {
        update_ionosphere(true);
        for (int iLev = 0; iLev < n_lev(); ++iLev) {
          apply_body_E_bc(nodeE[iLev], iLev);
        }
      }
#endif
      if (finestLevel() == 0) {
        sum_to_center(false);
        // The first call has no older charge of the particles and only counts
        // half of the present one, but all of the charge of the fluids.
        if (momentFluid)
          sum_to_center(false);
      } else if (use_divE_correction() && useSingleSolveDivE) {
        sum_to_center_single_solve(false);
      } else if (use_divE_correction()) {
        for (int iLev = 0; iLev < n_lev(); iLev++) {
          sum_to_center_amr(false, iLev);
        }
      }
    }

    if (need_divB()) {
      for (int iLev = 0; iLev < n_lev(); iLev++) {
        compute_divB(iLev);
      }
    }
  }

  doNeedFillNewCell = false;
}

//==========================================================
// E and B of the initial condition.
void Pic::fill_new_fields() {
  if (initEM) {
    // Tracker-only runs refresh retained fields at every coupling without
    // changing the shared mesh's new-cell classification.
    // The first PIC fill also initializes retained fluid-restart cells.
    fill_E_B_fields(!usePIC || !particlesInitialized);
  }
  init_regional_fields();

  // Every registered InitialCondition plug-in seeds its fields through the
  // narrow PicICFields facade (LightWave, HybridWave, ConvectionWave, ...). The
  // hybrid-wave velocity kick and all per-particle modifications are applied
  // inside fill_particles() via the plugin.
  if (ic_) {
    PicICFields icf = ic_fields();
    ic_->set_fields(icf);
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      apply_centerB_BC(iLev, centerB[iLev], 0.0, 0.0);
    }
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      average_center_to_node(centerB[iLev], nodeB[iLev]);
      nodeB[iLev].FillBoundary(Geom(iLev).periodicity());
      if (iLev == 0) {
        apply_field_bc(node_status(iLev), nodeB[iLev], 0, 3, &Pic::get_node_B,
                       iLev, true, 0.0, 0.0);
      }
    }
  }
}

//==========================================================
void Pic::distribute_arrays(MeshChangeReason reason) {
  const bool copyMoments = (reason == MeshChangeReason::LoadBalance);
  const bool hasPicSolverEM = usePIC && solveEM;
  const bool hasFullPicMoments = usePIC && !useHybridPIC;
  const bool hasDivESolver =
      usePIC && !useHybridPIC && (solveEM || useExplicitPIC);
  const bool needEth =
      usePIC &&
      (solveEM || ((useHybridPIC || useExplicitPIC) && usePredictorCorrector));
  const bool needCoMovBg =
      usePIC && !useHybridPIC &&
      (solveEM || solveFieldInCoMov || useUpwindB || useUpwindE);

  // The last one is the sum of all species.
  if (usePIC && nodePlasma.empty()) {
    nodePlasma.resize(nSpecies + 1);
  }

  // The relaxation workspace is needed only on coarse levels with an active
  // fine level. The active-level loop below cannot release a workspace on a
  // level that disappeared during coarsening, so clear those slots explicitly.
  if (usePIC && (useHybridPIC || useCurlUpwindB) && !relaxTarget.empty()) {
    for (int iLev = std::max(0, finestLevel()); iLev < n_lev_max(); ++iLev) {
      relaxTarget[iLev].clear();
      relaxResidual[iLev].clear();
      relaxCurl[iLev].clear();
      relaxCurlT[iLev].clear();
      relaxDir[iLev].clear();
    }
  }
  if (use_intrinsic_B()) {
    for (int iLev = n_lev(); iLev < n_lev_max(); ++iLev) {
      if (iLev < static_cast<int>(nodeB0.size()))
        nodeB0[iLev].clear();
      if (iLev < static_cast<int>(centerB0.size()))
        centerB0[iLev].clear();
      if (iLev < static_cast<int>(nodeE0.size()))
        nodeE0[iLev].clear();
      if (iLev < static_cast<int>(centerBtotal.size()))
        centerBtotal[iLev].clear();
      if (iLev < static_cast<int>(nodeEtotalScratch_.size()))
        nodeEtotalScratch_[iLev].clear();
    }
  }

  // Clear persistent AMR scratch buffers so they are rebuilt on the new grids.
  ghostRelaxCache_.clear();
  emfSyncCache_.clear();
  sumToCenterJc.clear();
  sumToCenterJf.clear();
  amrJhc.clear();
  amrJhf.clear();
  amrNmmc.clear();
  amrNmmf.clear();
  amrexESolver.clear();
  amrexDivESolver.clear();
  clear_single_solve_divE_cache();
  uUpwindE.clear();
  aVacUpwindB.clear();
  nodeChiP.clear();
  nodeUpwindFaceJump.clear();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (usePIC && reportParticleQuality) {
      distribute_FabArray(particleQuality[iLev], boxArray(iLev),
                          DistributionMap(iLev), 18, 0);
    } else if (!particleQuality.empty()) {
      particleQuality[iLev].clear();
    }
    if (usePIC) {
      distribute_FabArray(targetPPC[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, get_n_ghost());
    } else {
      targetPPC[iLev].clear();
    }
    distribute_FabArray(centerB[iLev], boxArray(iLev), DistributionMap(iLev), 3,
                        get_n_ghost());
    distribute_FabArray(nodeB[iLev], node_box_array(iLev),
                        DistributionMap(iLev), 3, get_n_ghost());
    if (use_intrinsic_B()) {
      // B0 is analytic: there is nothing to copy on a regrid, the array is
      // simply rebuilt and refilled by fill_intrinsic_B().
      distribute_FabArray(nodeB0[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), false);
      distribute_FabArray(centerB0[iLev], boxArray(iLev), DistributionMap(iLev),
                          3, get_n_ghost(), false);
      if (has_inductive_E0()) {
        distribute_FabArray(nodeE0[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(), false);
      } else {
        nodeE0[iLev].clear();
      }
      // The Ohm's-law / total-E scratches are rebuilt on demand, and must not
      // survive a regrid with a stale BoxArray.
      centerBtotal[iLev].clear();
      nodeEtotalScratch_[iLev].clear();
    }
    distribute_FabArray(nodeE[iLev], node_box_array(iLev),
                        DistributionMap(iLev), 3, get_n_ghost());
    // Keep old theta-field values where grids overlap and initialize nodes
    // introduced by AMR before the next field solve.
    if (needEth) {
      distribute_FabArray(nodeEth[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), true, 0.0);
    } else {
      nodeEth[iLev].clear();
    }
    if (usePIC && useCurlUpwindB && !useHybridPIC) {
      distribute_FabArray(nodeEmf[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), false, 0.0);
    } else {
      nodeEmf[iLev].clear();
    }

    bool doMoveData = false;
    // div(E)/div(B) correction and implicit E-solver arrays (full-PIC only).
    if (hasFullPicMoments) {
      distribute_FabArray(centerNetChargeOld[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, get_n_ghost());
      distribute_FabArray(centerNetChargeN[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, get_n_ghost());
      distribute_FabArray(centerNetChargeNew[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, get_n_ghost());
      distribute_FabArray(centerDivE[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, get_n_ghost());
      distribute_FabArray(centerPhi[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, get_n_ghost());

      // A diagnostic: read as zero, not as uninitialised, when not cleaned.
      distribute_FabArray(divB[iLev], boxArray(iLev), DistributionMap(iLev), 3,
                          get_n_ghost(), doMoveData, 0.0);
      distribute_FabArray(hypPhi[iLev], boxArray(iLev), DistributionMap(iLev),
                          3, get_n_ghost(), doMoveData, 0.0);

      distribute_FabArray(centerDB[iLev], boxArray(iLev), DistributionMap(iLev),
                          nDim3, get_n_ghost(), doMoveData);

      if (!useCurlUpwindB && projectDownEmFields) {
        distribute_FabArray(projectScratchMF[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, 0, doMoveData);
      }

      if (hasPicSolverEM) {
        // The moment fluids compute their response to E without a matrix.
        if (has_particle_species())
          distribute_FabArray(nodeMM[iLev], node_box_array(iLev),
                              DistributionMap(iLev), 1, 1, doMoveData);
        if (nodeMM_comm_data.size() != n_lev()) {
          nodeMM_comm_data.resize(n_lev());
        }
        nodeMM_comm_data[iLev].is_initialized = false;
        distribute_FabArray(solverVecMF[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(solverMatvecMF[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, 1, doMoveData);
        distribute_FabArray(solverTempNode3[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        if (hasConductingBC_)
          distribute_FabArray(solverWallInMF[iLev], node_box_array(iLev),
                              DistributionMap(iLev), 3, 0, doMoveData);
        distribute_FabArray(solverCenterLapMF[iLev], boxArray(iLev),
                            DistributionMap(iLev), 3, 1, doMoveData);
        if (fsolver.coefDiff > 0) {
          distribute_FabArray(solverTempCenter3[iLev], boxArray(iLev),
                              DistributionMap(iLev), 3, get_n_ghost(),
                              doMoveData);
          distribute_FabArray(solverTempCenter1[iLev], boxArray(iLev),
                              DistributionMap(iLev), 1, get_n_ghost(),
                              doMoveData);
        }
        distribute_FabArray(solverRhsNode1[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(solverRhsNode2[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
      }
      if (usePIC && useExplicitPIC) {
        distribute_FabArray(nodeCurlB[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(nodeJ[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(nodeJexpl[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(centerBstar[iLev], boxArray(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(centerBstage[iLev], boxArray(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
      }
    }

    // Workspace for the divergence-free relaxation of the covered coarse B.
    // Allocate it only for coarse levels with an active fine level. Using
    // n_lev_max() here would allocate the AMR-only buffers in single-level
    // runs that merely allow AMR, which needlessly regresses memory use.
    if (usePIC && (useHybridPIC || useCurlUpwindB) && finestLevel() > 0 &&
        iLev < finestLevel()) {
      distribute_FabArray(relaxTarget[iLev], boxArray(iLev),
                          DistributionMap(iLev), nDim3, 0, doMoveData, 0.0);
      distribute_FabArray(relaxResidual[iLev], boxArray(iLev),
                          DistributionMap(iLev), nDim3, 1, doMoveData, 0.0);
      distribute_FabArray(relaxCurl[iLev], boxArray(iLev),
                          DistributionMap(iLev), nDim3, 0, doMoveData, 0.0);
      distribute_FabArray(relaxCurlT[iLev], node_box_array(iLev),
                          DistributionMap(iLev), nDim3, 0, doMoveData, 0.0);
      distribute_FabArray(relaxDir[iLev], node_box_array(iLev),
                          DistributionMap(iLev), nDim3, 0, doMoveData, 0.0);
    }

    if (usePIC && useHybridPIC) {
      // Hyper-resistivity scratch: centerLapB = Laplacian(B); nodeHyperE
      // node-centered.
      distribute_FabArray(centerLapB[iLev], boxArray(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(nodeHyperE[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);

      // RK4 / ssprk3 shared intermediate solver scratch.
      distribute_FabArray(centerBstage[iLev], boxArray(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      for (int kk = 0; kk < 4; ++kk)
        distribute_FabArray(kStage[iLev][kk], boxArray(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);

      // rk3/rk4 persistent scratch: centerBstart = B_n; centerBstar =
      // (trial+B_n)/2.
      distribute_FabArray(centerBstart[iLev], boxArray(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(centerBstar[iLev], boxArray(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);

      // Staggered hybrid solver fields.
      distribute_FabArray(nodeEstage[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(nodeJ[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(nodeBstage[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(centerPe[iLev], boxArray(iLev), DistributionMap(iLev),
                          1, get_n_ghost(), doMoveData);
      distribute_FabArray(nodeEambi[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(nodeRhoTemp[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 1, get_n_ghost(), doMoveData);
      if (useElectronPressureEq) {
        // The evolved field must survive a regrid (doCopy = true); the
        // scratch arrays are rebuilt and recomputed every step.
        distribute_FabArray(centerPeState[iLev], boxArray(iLev),
                            DistributionMap(iLev), nPeComps_, get_n_ghost(),
                            true);
        if (usePredictorCorrector) {
          distribute_FabArray(centerPeStateStar[iLev], boxArray(iLev),
                              DistributionMap(iLev), nPeComps_, get_n_ghost(),
                              doMoveData);
        }
        distribute_FabArray(centerPeRho[iLev], boxArray(iLev),
                            DistributionMap(iLev), 1, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(centerPeTe[iLev], boxArray(iLev),
                            DistributionMap(iLev), 1, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(nodePeVec[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(nodePeRho[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 1, get_n_ghost(),
                            doMoveData);
        distribute_FabArray(nodePeAux[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 4, get_n_ghost(),
                            doMoveData);
      }
      if (useAnisoPe || useLe2009Pe) {
        distribute_FabArray(centerPeTensor[iLev], boxArray(iLev),
                            DistributionMap(iLev), 6, get_n_ghost(),
                            doMoveData);
      }
      if (hasRegionalResistivity_) {
        distribute_FabArray(nodeEtaRegional[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 1, get_n_ghost(), false);
      }
      if (hasRegionalHyper_) {
        distribute_FabArray(nodeEtaHyperRegional[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 1, get_n_ghost(), false);
      }
    }
    if (usePIC && useHybridPIC) {
      // Only allocate dedicated 5-comp (rho_q, J_i, rho_m) buffers when at
      // least one kinetic ion species has q_s/m_s != 1; for pure unit-q/m
      // plasmas (e.g. single-species H+), alias nodePlasma[nSpecies] and keep
      // a slim 4-comp previous-step buffer to avoid extra memory and ghost
      // exchanges.
      useSeparateHybridMoments_ = needs_separate_hybrid_moments();
      const int nHybComp = useSeparateHybridMoments_ ? nHybridMomentsComps
                                                     : nHybridUnitMomentsComps;
      if (useSeparateHybridMoments_) {
        distribute_FabArray(nodeHybridMoments[iLev], node_box_array(iLev),
                            DistributionMap(iLev), nHybridMomentsComps,
                            get_n_ghost(), copyMoments, 0.0);
      } else {
        nodeHybridMoments[iLev].clear();
      }
      distribute_FabArray(nodeHybridMomentsPrev[iLev], node_box_array(iLev),
                          DistributionMap(iLev), nHybComp, get_n_ghost(),
                          copyMoments, 0.0);
    }
    if (hasPicSolverEM) {
      distribute_FabArray(dBdt[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
    }

    // mMach: node grid for both full-PIC and hybrid.
    if (usePIC) {
      distribute_FabArray(mMach[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 1, get_n_ghost(), copyMoments,
                          0.0);
    }

    // Co-moving frame fields (eBg/uBg), div(E) mass matrix (centerMM), implicit
    // E current (jHat), and node-centered moments (nodePlasma): full-PIC only.
    if (needCoMovBg) {
      distribute_FabArray(eBg[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
      distribute_FabArray(uBg[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
    } else {
      eBg[iLev].clear();
      uBg[iLev].clear();
    }
    if (hasFullPicMoments) {
      distribute_FabArray(centerMM[iLev], boxArray(iLev), DistributionMap(iLev),
                          1, get_n_ghost(), doMoveData);

      distribute_FabArray(divEInMF[iLev], boxArray(iLev), DistributionMap(iLev),
                          1, 1, false);

      distribute_FabArray(divEOutMF[iLev], boxArray(iLev),
                          DistributionMap(iLev), 1, 0, false);
    }
    if (hasPicSolverEM) {
      distribute_FabArray(jHat[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), doMoveData);
    }

    if (usePIC) {
      for (auto& pl : nodePlasma) {
        if (pl.empty())
          pl.resize(n_lev_max());
        distribute_FabArray(pl[iLev], node_box_array(iLev),
                            DistributionMap(iLev), nMoments, get_n_ghost(),
                            copyMoments, 0.0);
      }
    }
  }

  if (has_pic_region()) {
    momentFluid->set_region(grid.pic_region());
    balancedLoad_ = 0.0;
    needsLoadBalance_ = false;
  }
  if (momentFluid)
    momentFluid->define(boxArray(0), DistributionMap(0), Geom(0));

  (void)hasDivESolver;
}

//==========================================================
void Pic::pre_regrid() {
  if (!parts.empty()) {
    for (int i = 0; i < parts.size(); ++i) {
      // Release Predictor-Corrector particle backup before regridding so
      // backupContainer_ is rebuilt with the new BoxArray/DistributionMapping
      // and its memory is freed prior to redistributing arrays/particles.
      parts[i]->release_particle_backup();
      // Label the particles outside the OLD PIC region. It should be called
      // before active region is updated.
      parts[i]->label_particles_outside_active_region();
    }
  }
}

void Pic::post_regrid(MeshChangeReason reason) {

  if (reason != MeshChangeReason::LoadBalance) {
    doNeedFillNewCell = true;
    hasWarnedTargetPPCClearance_ = false;
  }
  distribute_arrays(reason);

  // The target particle numbers are copied by distribute_arrays together
  // with their ghost cells, which hold the base target only (SetTargetPPC
  // sets the pre-splitting and constant-PPV values in the valid cells), so a
  // copy can put the base value into a valid cell at a block boundary. A load
  // balance does not call fill_new_cells, so the targets are recomputed here.
  if (reason == MeshChangeReason::LoadBalance && isTargetPPCDefined)
    SetTargetPPC(2);

  // B0 lives on the same grids as B1 and is analytic, so the new boxes are
  // filled by re-evaluating the model rather than by interpolating the old
  // grid. This is the one place a regrid could silently leave B0 at zero.
  fill_intrinsic_B();
  init_regional_fields();

  // Boxes created by the regrid have no electron-pressure history.
  fill_new_electron_pressure();

  {
    iTot = nSpecies;
    if (plasmaEnergy.empty()) {
      plasmaEnergy.resize(nSpecies + 1);
    }
  }
  //===========Move field data around end====================

  //--------------particles-----------------------------------
  if (usePIC) {
    if (parts.empty()) {
      // Let the plugin apply any particle-count override (e.g. LightWave /
      // TopHat force zero macroparticles) after #PARTICLES has been fully
      // parsed so it always wins.
      if (ic_)
        ic_->apply_particle_override(pInfo);

      for (int i = 0; i < nSpecies; ++i) {
        auto ptr = std::make_unique<PicParticles>(
            &grid, fi, tc, i, fi->get_species_charge(i),
            fi->get_species_mass(i), pInfo, pMode, ic_.get());
        ptr->set_target_ppc_source(targetPPC);

        parts.push_back(std::move(ptr));

        auto ptrSource = std::make_unique<PicParticles>(
            &grid, fi, tc, i, fi->get_species_charge(i),
            fi->get_species_mass(i), pInfo, pMode, ic_.get());
        ptrSource->set_target_ppc_source(targetPPC);

        sourceParts.push_back(std::move(ptrSource));
      }

      if (discontinuityBC.active) {
        for (auto& p : parts) {
          p->discontinuityBC = &discontinuityBC;
        }
      }
    } else {
      if (auto* p = dynamic_cast<amrex::CArena*>(amrex::The_Arena())) {
        p->freeUnused();
      }
      if (auto* p = dynamic_cast<amrex::CArena*>(amrex::The_Pinned_Arena())) {
        p->freeUnused();
      }
#if defined(__linux__)
      malloc_trim(0);
#endif
      for (int i = 0; i < nSpecies; ++i) {
        parts[i]->release_particle_backup();
        // Label the particles outside the NEW PIC region.
        parts[i]->label_particles_outside_active_region_general();

        parts[i]->redistribute_particles();
        parts[i]->ShrinkToFit();
        if (i < sourceParts.size() && sourceParts[i]) {
          // sourceParts is emptied after charge exchange. Redistribute also
          // resizes its AMReX level storage; otherwise get_particle_tile() can
          // access a missing level when refinement adds a finer grid.
          sourceParts[i]->redistribute_particles();
          sourceParts[i]->ShrinkToFit();
        }
      }
    }

    if (auto* p = dynamic_cast<amrex::CArena*>(amrex::The_Arena())) {
      p->freeUnused();
    }
    if (auto* p = dynamic_cast<amrex::CArena*>(amrex::The_Pinned_Arena())) {
      p->freeUnused();
    }
    amrex::FabArrayBase::flushTileArrayCache();
#if defined(__linux__)
    malloc_trim(0);
#endif

    // Propagate field wave boundaries to each species to drive wave velocity
    // kicks.
    if (waveBC.active) {
      for (auto& p : parts) {
        p->waveVelocityKick = [this](const Real* pos, Real t, Real& dvx,
                                     Real& dvy, Real& dvz, int waveFaceMask,
                                     int iSpecies, Real charge) {
          wave_velocity_kick(pos, t, dvx, dvy, dvz, waveFaceMask, iSpecies,
                             charge);
        };
      }
    }
    for (int d = 0; d < nDim; ++d) {
      const bool isWaveLo = (bcField.face(d, 0) == FieldBC::wave);
      const bool isWaveHi = (bcField.face(d, 1) == FieldBC::wave);
      for (auto& p : parts) {
        p->set_wave_face(d, 0, isWaveLo);
        p->set_wave_face(d, 1, isWaveHi);
      }
    }
  }
  // Wait for nodeFluid (set in set_ic() or read_restart()) so uninterrupted and
  // restarted runs use the same sampling path.
  ensure_wave_bc_initialized(false);
  //--------------particles-----------------------------------

  // This part does not really work for multi-level.
  const bool hasPicSolverEM = usePIC && solveEM;
  const bool hasDivESolver =
      usePIC && !useHybridPIC && (solveEM || useExplicitPIC);
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (hasPicSolverEM) {
      int n = get_local_node_or_cell_number(nodeE[iLev]);
      eSolver.init(n, nDim3, nDim, matvec_E_solver);
    }

    // divESolver uses the full-PIC-only centerDivE array.
    if (hasDivESolver) {
      int n = get_local_node_or_cell_number(centerDivE[iLev]);
      divESolver.init(n, 1, nDim, matvec_divE_accurate);
    }
  }
}

//==========================================================
void Pic::fill_new_node_E(bool fillAll, const int iLevFill) {
  if (iLevFill == 0) {
    Real xL = 0, xR = 0;
    if (ic_ && ic_->is_tophat()) {
      xL = 0.75 * Geom(0).ProbLo()[ix_] + 0.25 * Geom(0).ProbHi()[ix_];
      xR = 0.75 * Geom(0).ProbHi()[ix_] + 0.25 * Geom(0).ProbLo()[ix_];
    }

    int iLev = 0;
    std::optional<HostStaging<FArrayBox> > fluidStage;
    if (fi && fi->is_node_fluid_ready() && !fi->get_node_fluid(iLev).empty()) {
      fluidStage.emplace(fi->get_node_fluid(iLev), false);
    }
    HostFabCache statusCache;
    for (MFIter mfi(nodeE[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const auto status = statusCache.array(node_status(iLev), mfi);

      host_fill_fab(
          nodeE[iLev], mfi, box,
          [&](MFIter&, int i, int j, int k, const Array4<Real>& arrE) {
            IntVect ijk = { AMREX_D_DECL(i, j, k) };
            if (fillAll || bit::is_new(status(ijk))) {
              if (ic_ && ic_->is_tophat()) {
                const Real x = Geom(iLev).CellCenter(i, ix_) -
                               0.5 * Geom(iLev).CellSize(ix_);
                if (x > xL && x < xR) {
                  arrE(ijk, iy_) = 1;
                }
              } else {
                arrE(ijk, ix_) = fi->get_ex(mfi, ijk, iLev);
                arrE(ijk, iy_) = fi->get_ey(mfi, ijk, iLev);
                arrE(ijk, iz_) = fi->get_ez(mfi, ijk, iLev);
              }
            }
          });
    }
  }
  if (iLevFill > 0) {
    const int iLev = iLevFill;
    fill_fine_lev_new_from_coarse(nodeE[iLev - 1], nodeE[iLev], 0,
                                  nodeE[iLev - 1].nComp(), refRatio(iLev - 1),
                                  Geom(iLev - 1), Geom(iLev), node_status(iLev),
                                  node_bilinear_interp, 1.0, fillAll);
  }

  // The initial/new electric field has to satisfy the inner-body condition
  // (see #BODYBOUNDARY) as well, otherwise the body would start with the
  // ambient field.
  if (use_body()) {
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      apply_body_E_bc(nodeE[iLev], iLev);
    }
  }
}

//==========================================================
void Pic::fill_new_node_B(bool fillAll, const int iLevFill) {
  if (iLevFill == 0) {
    Real xL = 0, xR = 0;
    if (ic_ && ic_->is_tophat()) {
      xL = 0.75 * Geom(0).ProbLo()[ix_] + 0.25 * Geom(0).ProbHi()[ix_];
      xR = 0.75 * Geom(0).ProbHi()[ix_] + 0.25 * Geom(0).ProbLo()[ix_];
    }

    int iLev = 0;
    std::optional<HostStaging<FArrayBox> > fluidStage;
    if (fi && fi->is_node_fluid_ready() && !fi->get_node_fluid(iLev).empty()) {
      fluidStage.emplace(fi->get_node_fluid(iLev), false);
    }
    HostFabCache statusCache;
    for (MFIter mfi(nodeB[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const auto status = statusCache.array(node_status(iLev), mfi);

      host_fill_fab(
          nodeB[iLev], mfi, box,
          [&](MFIter&, int i, int j, int k, const Array4<Real>& arrB) {
            IntVect ijk = { AMREX_D_DECL(i, j, k) };
            if (fillAll || bit::is_new(status(ijk))) {
              if (ic_ && ic_->is_tophat()) {
                const Real x = Geom(iLev).CellCenter(i, ix_) -
                               0.5 * Geom(iLev).CellSize(ix_);
                if (x > xL && x < xR) {
                  arrB(ijk, iz_) = 1;
                }
              } else {
                arrB(ijk, ix_) = fi->get_bx(mfi, ijk, iLev);
                arrB(ijk, iy_) = fi->get_by(mfi, ijk, iLev);
                arrB(ijk, iz_) = fi->get_bz(mfi, ijk, iLev);
              }
            }
          });
    }
  }

  if (iLevFill > 0) {
    const int iLev = iLevFill;
    fill_fine_lev_new_from_coarse(nodeB[iLev - 1], nodeB[iLev], 0,
                                  nodeB[iLev - 1].nComp(), refRatio(iLev - 1),
                                  Geom(iLev - 1), Geom(iLev), node_status(iLev),
                                  node_bilinear_interp, 1.0, fillAll);
  }
}

//==========================================================
void Pic::fill_new_center_B(bool fillAll, const int iLevFill) {
  if (iLevFill == 0) {
    int iLev = 0;
    for (MFIter mfi(centerB[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real>& centerArr = centerB[iLev][mfi].array();
      const auto& nodeArr = nodeB[iLev][mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();

      ParallelFor(box, centerB[iLev].nComp(),
                  [=] AMREX_GPU_DEVICE(int i, int j, int k, int iVar) noexcept {
                    if (fillAll || bit::is_new(status(i, j, k))) {
                      Real sum = 0;
                      const Real coef = (nDim == 2 ? 0.25 : 0.125);
                      for (int kk = k; kk <= k + (nDim > 2 ? 1 : 0); ++kk)
                        for (int jj = j; jj <= j + 1; ++jj)
                          for (int ii = i; ii <= i + 1; ++ii)
                            sum += coef * nodeArr(ii, jj, kk, iVar);
                      centerArr(i, j, k, iVar) = sum;
                    }
                  });
    }
  }
  if (iLevFill > 0) {
    const int iLev = iLevFill;
    fill_fine_lev_new_from_coarse(centerB[iLev - 1], centerB[iLev], 0,
                                  centerB[iLev - 1].nComp(), refRatio(iLev - 1),
                                  Geom(iLev - 1), Geom(iLev), cell_status(iLev),
                                  *get_cell_interp(), 1.0, fillAll);
  }
}

//==========================================================
// Subtract curl((1 - W(r)) A0) from initial B1 in standalone #DIPOLE runs
// with outer inflow/wave boundaries so B_total = B_sw at the inflow face while
// keeping div(B1) = 0 to machine precision and leaving the inner magnetosphere
// (r <= rIn) intact.
void Pic::shield_initial_dipole_B(const int iLev) {
  if (fi->is_init_from_swmf() || !use_intrinsic_B() ||
      !intrinsicB_->use_dipole() ||
      (!bcField.has(FieldBC::inflow) && !bcField.has(FieldBC::wave)))
    return;

  const B0Params b0p = intrinsicB_->get_params();
  const int activeDim = (b0p.isLine2D || nDim == 2) ? 2 : nDim;

  const auto plo = Geom(iLev).ProbLoArray();
  const auto phi = Geom(iLev).ProbHiArray();
  const auto dx = Geom(iLev).CellSizeArray();

  Real dInflow = std::numeric_limits<Real>::max();
  Real dxMax = 0.0;
  bool hasInflowOnActiveDim = false;
  for (int d = 0; d < activeDim; ++d) {
    dxMax = std::max(dxMax, dx[d]);
    if (bcField.face(d, 0) == FieldBC::inflow ||
        bcField.face(d, 0) == FieldBC::wave) {
      hasInflowOnActiveDim = true;
      dInflow = std::min(dInflow, b0p.center[d] - plo[d]);
    }
    if (bcField.face(d, 1) == FieldBC::inflow ||
        bcField.face(d, 1) == FieldBC::wave) {
      hasInflowOnActiveDim = true;
      dInflow = std::min(dInflow, phi[d] - b0p.center[d]);
    }
  }
  if (!hasInflowOnActiveDim || dInflow <= Real(0.0))
    return;

  const Real rBodySafe =
      (use_body() ? get_body_bounding_radius() : Real(0.0)) + Real(2.0) * dxMax;
  const Real rOut = std::min(Real(0.85) * dInflow, dInflow - Real(2.0) * dxMax);
  const Real rIn = std::max(rBodySafe, Real(0.5) * rOut);
  if (rOut <= rIn + dxMax)
    return;

  MultiFab nodeA(node_box_array(iLev), DistributionMap(iLev), nDim3,
                 centerB[iLev].nGrow() + 1);
  MultiFab dB(boxArray(iLev), DistributionMap(iLev), nDim3,
              centerB[iLev].nGrow());

  const Real invSpan = Real(1.0) / (rOut - rIn);
  parallel_for_mf_omp(
      nodeA, [](const MFIter& mfi) { return mfi.fabbox(); },
      [&](const MFIter& mfi) {
        const Array4<Real>& arrA = nodeA[mfi].array();
        return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          const Real x = plo[ix_] + i * dx[ix_];
          const Real y = (activeDim > 1) ? (plo[iy_] + j * dx[iy_]) : Real(0.0);
#if (AMREX_SPACEDIM > 2)
          const Real z =
              (activeDim > 2) ? (plo[iz_] + k * dx[iz_]) : b0p.center[2];
#else
          const Real z = b0p.center[2];
#endif
          const Real xc = x - b0p.center[0];
          const Real yc = (activeDim > 1) ? (y - b0p.center[1]) : Real(0.0);
          const Real zc = (activeDim > 2) ? (z - b0p.center[2]) : Real(0.0);
          const Real r = std::sqrt(xc * xc + yc * yc + zc * zc);

          Real oneMinusW = Real(0.0);
          if (r >= rOut) {
            oneMinusW = Real(1.0);
          } else if (r > rIn) {
            const Real s = (r - rIn) * invSpan;
            oneMinusW =
                s * s * s * (Real(10.0) - s * (Real(15.0) - Real(6.0) * s));
          }

          Real a0[3] = { 0.0, 0.0, 0.0 };
          if (oneMinusW > Real(0.0)) {
            eval_dipole_a_dev(b0p, x, y, z, a0);
          }
          arrA(i, j, k, ix_) = oneMinusW * a0[0];
          arrA(i, j, k, iy_) = oneMinusW * a0[1];
          arrA(i, j, k, iz_) = oneMinusW * a0[2];
        };
      });

  curl_node_to_center(nodeA, dB, Geom(iLev).InvCellSize());
  MultiFab::Saxpy(centerB[iLev], Real(-1.0), dB, 0, 0, nDim3, 0);

  const int ngNode = std::min(nodeB[iLev].nGrow(), std::max(0, dB.nGrow() - 1));
  MultiFab dBNode(node_box_array(iLev), DistributionMap(iLev), nDim3, ngNode);
  average_center_to_node(dB, dBNode);
  MultiFab::Saxpy(nodeB[iLev], Real(-1.0), dBNode, 0, 0, nDim3, 0);

  if (ParallelDescriptor::IOProcessor()) {
    Print() << printPrefix << "shielded initial dipole B0 over r in [" << rIn
            << ", " << rOut << "] (dInflow = " << dInflow << ")\n";
  }
}

//==========================================================
void Pic::fill_E_B_fields(bool fillAll) {
  // The levels are filled one after the other: a refined level is
  // interpolated from the coarser one, and next to a non-periodic boundary
  // this uses the ghost cells of the coarser level outside the domain, so
  // these have to be set first.

  //-----Coarse (iLev=0) grid and its boundary/internal ghost cells----
  fill_new_node_E(fillAll, 0);
  fill_new_node_B(fillAll, 0);
  fill_new_center_B(fillAll, 0);

  fill_intrinsic_B();
  if (fillAll) {
    shield_initial_dipole_B(0);
  }

  nodeE[0].FillBoundary(Geom(0).periodicity());
  nodeB[0].FillBoundary(Geom(0).periodicity());
  centerB[0].FillBoundary(Geom(0).periodicity());
  // NOTE: apply_field_bc() also applies the wave hard source.
  apply_field_bc(node_status(0), nodeB[0], 0, nDim3, &Pic::get_node_B, 0, true,
                 0.0);
  apply_field_bc(node_status(0), nodeE[0], 0, nDim3, &Pic::get_node_E, 0, false,
                 0.0);
  apply_field_bc(cell_status(0), centerB[0], 0, centerB[0].nComp(),
                 &Pic::get_center_B, 0, true, 0.0);

  //-----Fine (iLev>0) grids and their boundary/internal ghost cells----
  auto& cellInterp = *get_cell_interp();
  for (int iLev = 1; iLev <= finestLevel(); iLev++) {
    fill_new_node_E(fillAll, iLev);
    fill_new_node_B(fillAll, iLev);
    fill_new_center_B(fillAll, iLev);

    nodeE[iLev].FillBoundary(Geom(iLev).periodicity());
    nodeB[iLev].FillBoundary(Geom(iLev).periodicity());
    centerB[iLev].FillBoundary(Geom(iLev).periodicity());

    // The ghost cells outside the domain are interpolated from the ghost
    // cells of the coarser level, so they are consistent with its boundary
    // condition.
    fill_fine_lev_bny_from_coarse(nodeE[iLev - 1], nodeE[iLev], 0,
                                  nodeE[iLev - 1].nComp(), refRatio(iLev - 1),
                                  Geom(iLev - 1), Geom(iLev), node_status(iLev),
                                  node_bilinear_interp);

    fill_fine_lev_bny_from_coarse(nodeB[iLev - 1], nodeB[iLev], 0,
                                  nodeB[iLev - 1].nComp(), refRatio(iLev - 1),
                                  Geom(iLev - 1), Geom(iLev), node_status(iLev),
                                  node_bilinear_interp);

    fill_fine_lev_bny_from_coarse(centerB[iLev - 1], centerB[iLev], 0,
                                  centerB[iLev - 1].nComp(), refRatio(iLev - 1),
                                  Geom(iLev - 1), Geom(iLev), cell_status(iLev),
                                  cellInterp);
  }

  // Seed the theta field from E on all levels after newly refined E nodes have
  // been filled, so the first field solve on the new mesh has valid data.
  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    if (!nodeEth[iLev].empty()) {
      MultiFab::Copy(nodeEth[iLev], nodeE[iLev], 0, 0, nodeE[iLev].nComp(),
                     nodeE[iLev].nGrow());
    }
  }

  // In hybrid PIC, sync nodeB from centerB at initialization.
  if (useHybridPIC) {
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      average_center_to_node(centerB[iLev], nodeB[iLev]);
      nodeB[iLev].FillBoundary(Geom(iLev).periodicity());
      if (iLev == 0) {
        apply_field_bc(node_status(iLev), nodeB[iLev], 0, 3, &Pic::get_node_B,
                       iLev, true, 0.0);
      }
    }
  }

  if (is_body_conducting()) {
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      project_body_B(centerB[iLev], iLev);
      project_body_B(nodeB[iLev], iLev);
      // A perfect conductor shields its cavity: the initial uniform B is not
      // tangential and leaks into the surface nodes through the nodal average.
      mask_body_interior(centerB[iLev], cell_status(iLev));
      mask_body_interior(nodeB[iLev], node_status(iLev));
      centerB[iLev].FillBoundary(Geom(iLev).periodicity());
      nodeB[iLev].FillBoundary(Geom(iLev).periodicity());
    }
  }
}

//==========================================================
// Fill the frozen intrinsic field B0 from the analytic model, at
// initialization and after every regrid. Dipole-only evaluations run in
// parallel (ParallelFor), while spherical harmonic evaluations use host
// scratch.
//==========================================================
void Pic::fill_intrinsic_fields_impl(bool fillB, bool fillE) {
  if (!use_intrinsic_B() || (!fillB && !fillE))
    return;

  const IntrinsicBField& field = *intrinsicB_;
  const auto p = field.get_params();
  const int activeDim = get_dim();
  const bool deviceEvalB = !field.use_crustal();
  const bool nonzeroE = field.has_nonzero_inductive_E();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (fillB) {
      if (nodeB0[iLev].empty())
        distribute_FabArray(nodeB0[iLev], node_box_array(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(), false);
      if (centerB0[iLev].empty())
        distribute_FabArray(centerB0[iLev], boxArray(iLev),
                            DistributionMap(iLev), 3, get_n_ghost(), false);
    }
    if (fillE && nodeE0[iLev].empty()) {
      distribute_FabArray(nodeE0[iLev], node_box_array(iLev),
                          DistributionMap(iLev), 3, get_n_ghost(), false);
    }

    const auto plo = Geom(iLev).ProbLoArray();
    const auto dx = Geom(iLev).CellSizeArray();
#if (AMREX_SPACEDIM > 2)
    const Real z2D = 0.5 * (Geom(iLev).ProbLo(iz_) + Geom(iLev).ProbHi(iz_));
#else
    const Real z2D = 0.0;
#endif
    const bool fuseNodalBE = fillB && fillE && deviceEvalB && nonzeroE;

    if (fillB) {
      if (deviceEvalB) {
        if (fuseNodalBE) {
          parallel_for_mf_omp(
              nodeB0[iLev], [](const MFIter& mfi) { return mfi.fabbox(); },
              [&](const MFIter& mfi) {
                const Array4<Real>& arrB = nodeB0[iLev][mfi].array();
                const Array4<Real>& arrE = nodeE0[iLev][mfi].array();
                return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                  Real b[3] = { 0.0, 0.0, 0.0 };
                  Real e[3] = { 0.0, 0.0, 0.0 };
                  const Real x = plo[ix_] + i * dx[ix_];
                  const Real y =
                      (activeDim > 1) ? (plo[iy_] + j * dx[iy_]) : 0.0;
#if (AMREX_SPACEDIM > 2)
                  const Real z =
                      (activeDim > 2) ? (plo[iz_] + k * dx[iz_]) : z2D;
#else
                  const Real z = z2D;
#endif
                  eval_intrinsic_be_dev(p, x, y, z, activeDim, b, e);
                  arrB(i, j, k, ix_) = b[0];
                  arrB(i, j, k, iy_) = b[1];
                  arrB(i, j, k, iz_) = b[2];
                  arrE(i, j, k, ix_) = e[0];
                  arrE(i, j, k, iy_) = e[1];
                  arrE(i, j, k, iz_) = e[2];
                };
              });
        } else {
          parallel_for_mf_omp(
              nodeB0[iLev], [](const MFIter& mfi) { return mfi.fabbox(); },
              [&](const MFIter& mfi) {
                const Array4<Real>& arr = nodeB0[iLev][mfi].array();
                return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                  Real b[3] = { 0.0, 0.0, 0.0 };
                  const Real x = plo[ix_] + i * dx[ix_];
                  const Real y =
                      (activeDim > 1) ? (plo[iy_] + j * dx[iy_]) : 0.0;
#if (AMREX_SPACEDIM > 2)
                  const Real z =
                      (activeDim > 2) ? (plo[iz_] + k * dx[iz_]) : z2D;
#else
                  const Real z = z2D;
#endif
                  eval_intrinsic_b_dev(p, x, y, z, activeDim, b);
                  arr(i, j, k, ix_) = b[0];
                  arr(i, j, k, iy_) = b[1];
                  arr(i, j, k, iz_) = b[2];
                };
              });
        }

        parallel_for_mf_omp(
            centerB0[iLev], [](const MFIter& mfi) { return mfi.fabbox(); },
            [&](const MFIter& mfi) {
              const Array4<Real>& arr = centerB0[iLev][mfi].array();
              return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                Real b[3] = { 0.0, 0.0, 0.0 };
                const Real x = plo[ix_] + (i + 0.5) * dx[ix_];
                const Real y =
                    (activeDim > 1) ? (plo[iy_] + (j + 0.5) * dx[iy_]) : 0.0;
#if (AMREX_SPACEDIM > 2)
                const Real z =
                    (activeDim > 2) ? (plo[iz_] + (k + 0.5) * dx[iz_]) : z2D;
#else
                const Real z = z2D;
#endif
                eval_intrinsic_b_dev(p, x, y, z, activeDim, b);
                arr(i, j, k, ix_) = b[0];
                arr(i, j, k, iy_) = b[1];
                arr(i, j, k, iz_) = b[2];
              };
            });
      } else {
        // Crustal evaluation uses host scratch workspace.
        for (MFIter mfi(nodeB0[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.fabbox();
          const Array4<Real>& arr = nodeB0[iLev][mfi].array();
          // Under a 2D build index 2 of a Box is out of range, so the z loop
          // collapses to a single pass and z uses the 2D midplane.
#if (AMREX_SPACEDIM > 2)
          const int kLo = box.smallEnd(2);
          const int kHi = box.bigEnd(2);
#else
          const int kLo = 0;
          const int kHi = 0;
#endif
          for (int k = kLo; k <= kHi; ++k) {
#if (AMREX_SPACEDIM > 2)
            const Real z = (activeDim > 2) ? (plo[iz_] + k * dx[iz_]) : z2D;
#else
            const Real z = z2D;
#endif
            for (int j = box.smallEnd(1); j <= box.bigEnd(1); ++j) {
              const Real y = (activeDim > 1) ? (plo[iy_] + j * dx[iy_]) : 0.0;
              for (int i = box.smallEnd(0); i <= box.bigEnd(0); ++i) {
                Real b[3] = { 0.0, 0.0, 0.0 };
                field.eval(plo[ix_] + i * dx[ix_], y, z, b);
                arr(i, j, k, ix_) = b[0];
                arr(i, j, k, iy_) = b[1];
                arr(i, j, k, iz_) = b[2];
              }
            }
          }
        }

        for (MFIter mfi(centerB0[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.fabbox();
          const Array4<Real>& arr = centerB0[iLev][mfi].array();
#if (AMREX_SPACEDIM > 2)
          const int kLo = box.smallEnd(2);
          const int kHi = box.bigEnd(2);
#else
          const int kLo = 0;
          const int kHi = 0;
#endif
          for (int k = kLo; k <= kHi; ++k) {
#if (AMREX_SPACEDIM > 2)
            const Real z =
                (activeDim > 2) ? (plo[iz_] + (k + 0.5) * dx[iz_]) : z2D;
#else
            const Real z = z2D;
#endif
            for (int j = box.smallEnd(1); j <= box.bigEnd(1); ++j) {
              const Real y =
                  (activeDim > 1) ? (plo[iy_] + (j + 0.5) * dx[iy_]) : 0.0;
              for (int i = box.smallEnd(0); i <= box.bigEnd(0); ++i) {
                Real b[3] = { 0.0, 0.0, 0.0 };
                field.eval(plo[ix_] + (i + 0.5) * dx[ix_], y, z, b);
                arr(i, j, k, ix_) = b[0];
                arr(i, j, k, iy_) = b[1];
                arr(i, j, k, iz_) = b[2];
              }
            }
          }
        }
      }
    }

    if (fillE) {
      if (!nonzeroE) {
        nodeE0[iLev].setVal(0.0);
      } else {
        if (!fuseNodalBE) {
          parallel_for_mf_omp(
              nodeE0[iLev], [](const MFIter& mfi) { return mfi.fabbox(); },
              [&](const MFIter& mfi) {
                const Array4<Real>& arr = nodeE0[iLev][mfi].array();
                return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                  Real e[3] = { 0.0, 0.0, 0.0 };
                  const Real x = plo[ix_] + i * dx[ix_];
                  const Real y =
                      (activeDim > 1) ? (plo[iy_] + j * dx[iy_]) : 0.0;
#if (AMREX_SPACEDIM > 2)
                  const Real z =
                      (activeDim > 2) ? (plo[iz_] + k * dx[iz_]) : z2D;
#else
                  const Real z = z2D;
#endif
                  eval_inductive_e_dev(p, x, y, z, e);
                  arr(i, j, k, ix_) = e[0];
                  arr(i, j, k, iy_) = e[1];
                  arr(i, j, k, iz_) = e[2];
                };
              });
        }
        if (use_body()) {
          apply_body_E_bc(nodeE0[iLev], iLev);
        }
      }
    }
  }
}

void Pic::fill_intrinsic_B(Real tCode) {
  if (!use_intrinsic_B())
    return;

  const Real tEval = (tCode >= 0.0) ? tCode : (tc ? tc->get_time() : 0.0);
  intrinsicB_->update_time(tEval);
  fill_intrinsic_fields_impl(true, has_inductive_E0());
}

//==========================================================
void Pic::refresh_intrinsic_fields(Real tCode) {
  if (!has_time_dep_B0())
    return;

  const bool forceFillB = nodeB0[0].empty();
  const bool forceFillE = has_inductive_E0() && nodeE0[0].empty();
  const auto status = intrinsicB_->update_time(tCode);
  const bool needB = status.changedB || forceFillB;
  const bool needE = (has_inductive_E0() && status.changedE) || forceFillE;
  if (needB || needE) {
    fill_intrinsic_fields_impl(needB, needE);
  }
}

//==========================================================
amrex::MultiFab& Pic::total_center_B(amrex::MultiFab& src, const int iLev) {
  if (!use_intrinsic_B() || centerB0[iLev].empty())
    return src;

  amrex::MultiFab& dst = centerBtotal[iLev];
  const int nG = std::max(src.nGrow(), get_n_ghost());
  if (dst.empty() || dst.nGrow() < src.nGrow())
    distribute_FabArray(dst, boxArray(iLev), DistributionMap(iLev), nDim3, nG,
                        false);

  const int nGrow = std::min(dst.nGrow(), centerB0[iLev].nGrow());
  amrex::MultiFab::LinComb(dst, 1.0, src, 0, 1.0, centerB0[iLev], 0, 0, nDim3,
                           nGrow);
  return dst;
}

//==========================================================
const amrex::MultiFab& Pic::total_node_E(const amrex::MultiFab& src,
                                         const int iLev) {
  if (useHybridPIC || !has_active_inductive_E0() || nodeE0[iLev].empty())
    return src;

  amrex::MultiFab& dst = nodeEtotalScratch_[iLev];
  const int nG = std::max(src.nGrow(), get_n_ghost());
  if (dst.empty() || dst.nGrow() < src.nGrow())
    distribute_FabArray(dst, src.boxArray(), src.DistributionMap(), nDim3, nG,
                        false);

  const int nGrow = std::min(src.nGrow(), nodeE0[iLev].nGrow());
  amrex::MultiFab::LinComb(dst, 1.0, src, 0, 1.0, nodeE0[iLev], 0, 0, nDim3,
                           nGrow);
  return dst;
}

//==========================================================
const amrex::Vector<amrex::MultiFab>& Pic::total_node_E(
    const amrex::Vector<amrex::MultiFab>& src) {
  if (useHybridPIC || !has_active_inductive_E0())
    return src;

  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    total_node_E(src[iLev], iLev);
  }
  return nodeEtotalScratch_;
}

//==========================================================
void Pic::fill_particles() {
  if (momentFluid) {
    if (!particlesInitialized) {
      momentFluid->init_state(*fi, ic_.get(), centerB[0]);
      momentFluid->clear_particle_cells();
      // Particles have noise, and their charge is corrected.
      if (!has_particle_species())
        check_moment_fluid_charge();
    }
    if (!has_particle_species()) {
      particlesInitialized = true;
      return;
    }
  }
  inject_particles_for_new_cells();
  particlesInitialized = true;
  inject_particles_for_boundary_cells();
}

void Pic::fill_source_particles() {
  if (kineticSource)
    return;

  bool doSelectRegion = false;
#ifdef _PT_COMPONENT_
  doSelectRegion = (nSpecies == 4);
#endif

  if (source) {
    for (int i : kineticSpecies_) {
      parts[i]->add_particles_source(source, stateOH, tc->get_dt(), nSourcePPC,
                                     doSelectRegion, adaptiveSourcePPC,
                                     sourceMinWeightRatio);
    }
  }
}

//==========================================================
void Pic::reset_body_net_charge_inc() {
  if (grid.use_body() && grid.bodyParticleBC == ParticleBC::ambipolar) {
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      if (grid.has_body_net_charge_inc(iLev)) {
        grid.body_net_charge_inc(iLev).setVal(0.0);
      }
    }
  }
}

//==========================================================
void Pic::accumulate_body_net_charge() {
  if (grid.use_body() && grid.bodyParticleBC == ParticleBC::ambipolar) {
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      if (grid.has_body_net_charge(iLev) &&
          grid.has_body_net_charge_inc(iLev)) {
        grid.body_net_charge_inc(iLev).SumBoundary(Geom(iLev).periodicity());
        MultiFab::Add(grid.body_net_charge(iLev),
                      grid.body_net_charge_inc(iLev), 0, 0, 1, 0);
        grid.body_net_charge(iLev).FillBoundary(Geom(iLev).periodicity());
      }
    }
  }
}

//==========================================================
void Pic::fill_plasma_state(FluidInterface& dst) {
  timing_func("Pic::fill_plasma_state");

  if (is_grid_empty() || !usePIC)
    return;

  const int nS = dst.get_nS();
  const int iE = useHybridPIC ? iElectron_ : -1;

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    MultiFab& stateMF = dst.get_node_fluid(iLev);
    AMREX_ALWAYS_ASSERT(stateMF.boxArray() == nodePlasma[0][iLev].boxArray() &&
                        stateMF.DistributionMap() ==
                            nodePlasma[0][iLev].DistributionMap());

    // Hybrid fluid electron: n_e = sum(Z_i n_i) from the ion moments.
    MultiFab nodeNe, nodePe;
    if (iE >= 0) {
      nodeNe.define(nodePlasma[nSpecies][iLev].boxArray(),
                    nodePlasma[nSpecies][iLev].DistributionMap(), 1, 0);
      nodePe.define(nodeNe.boxArray(), nodeNe.DistributionMap(), 1, 0);
      nodeNe.setVal(0.0);
      for (int s : kineticSpecies_) {
        const Real zom = fi->get_QoQi(s) / fi->get_MoMi(s);
        MultiFab::Saxpy(nodeNe, zom, nodePlasma[s][iLev], iRho_, 0, 1, 0);
      }
      // At body nodes, the moments are geometrically diluted by empty body
      // cells. Rescale electron density before evaluating algebraic electron
      // pressure closure so P_e ~ n_e^gamma is computed from the true physical
      // density rather than diluted density, avoiding an f^(gamma-1) error.
      if (use_body()) {
        scale_by_body_outside_fraction(nodeNe, cell_status(iLev),
                                       node_status(iLev), Geom(iLev).Domain(),
                                       nDim, true);
      }
      compute_node_electron_pressure(iLev, nodeNe, nodePe);
      // For evolved electron pressure, nodePe is averaged from centerPeState
      // across all cells (including zero inside body), so it is diluted by
      // the outside fraction and requires rescaling.
      if (use_body() && useElectronPressureEq && peStateInitialized_) {
        scale_by_body_outside_fraction(nodePe, cell_status(iLev),
                                       node_status(iLev), Geom(iLev).Domain(),
                                       nDim, true);
      }
    }

    for (MFIter mfi(stateMF); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real>& state = stateMF[mfi].array();

      for (int s = 0; s < nS && s < nSpecies; s++) {
        const int iRho = dst.get_iRho(s), iUx = dst.get_iUx(s),
                  iUy = dst.get_iUy(s), iUz = dst.get_iUz(s),
                  iP = dst.get_iP(s);

        if (s == iE) {
          const Real massE = fi->get_MoMi(s);
          const Array4<Real const>& ne = nodeNe[mfi].const_array();
          const Array4<Real const>& pe = nodePe[mfi].const_array();
          // Charge-weighted ion velocity, the electron velocity without the
          // Hall current. Accumulated below from the per-species momenta.
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            state(i, j, k, iRho) = massE * ne(i, j, k);
            state(i, j, k, iUx) = 0.0;
            state(i, j, k, iUy) = 0.0;
            state(i, j, k, iUz) = 0.0;
            state(i, j, k, iP) = (ne(i, j, k) > 0.0) ? pe(i, j, k) : 0.0;
          });
          for (int si : kineticSpecies_) {
            const Real zom = fi->get_QoQi(si) / fi->get_MoMi(si);
            const Array4<Real const>& mom = nodePlasma[si][iLev][mfi].array();
            ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
              const Real n = ne(i, j, k);
              if (n > 0.0) {
                state(i, j, k, iUx) += zom * mom(i, j, k, iMx_) / n;
                state(i, j, k, iUy) += zom * mom(i, j, k, iMy_) / n;
                state(i, j, k, iUz) += zom * mom(i, j, k, iMz_) / n;
              }
            });
          }
          continue;
        }

        const Array4<Real const>& mom = nodePlasma[s][iLev][mfi].array();
        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          const Real rho = mom(i, j, k, iRho_);
          if (rho > 0.0) {
            const Real invRho = 1.0 / rho;
            state(i, j, k, iRho) = rho;
            state(i, j, k, iUx) = mom(i, j, k, iMx_) * invRho;
            state(i, j, k, iUy) = mom(i, j, k, iMy_) * invRho;
            state(i, j, k, iUz) = mom(i, j, k, iMz_) * invRho;
            // nodePlasma holds the thermal pressure tensor (see
            // convert_to_fluid_moments); the scalar pressure is its trace/3.
            // With few particles at a node, the second moment minus rho*u^2
            // can come out negative: clamp it.
            state(i, j, k, iP) =
                amrex::max(0.0, (mom(i, j, k, iPxx_) + mom(i, j, k, iPyy_) +
                                 mom(i, j, k, iPzz_)) /
                                    3.0);
          } else {
            state(i, j, k, iRho) = 0.0;
            state(i, j, k, iUx) = 0.0;
            state(i, j, k, iUy) = 0.0;
            state(i, j, k, iUz) = 0.0;
            state(i, j, k, iP) = 0.0;
          }
        });
      }
    }

    stateMF.FillBoundary(Geom(iLev).periodicity());

    // The moments of the body nodes are diluted by the empty body cells (the
    // other surface nodes were rescaled in sum_moments()): rescale them as
    // well, so that the state is the density of the plasma next to the
    // surface. Only the densities and the pressures: the velocities are not
    // diluted.
    if (use_body()) {
      for (int s = 0; s < dst.get_nS() && s < nSpecies; s++) {
        if (s == iE)
          continue;
        for (const int iVar : { dst.get_iRho(s), dst.get_iP(s) }) {
          MultiFab alias(stateMF, amrex::make_alias, iVar, 1);
          scale_by_body_outside_fraction(alias, cell_status(iLev),
                                         node_status(iLev), Geom(iLev).Domain(),
                                         nDim, true);
        }
      }
    }
  }
}

//==========================================================
void Pic::mask_body_source(SourceInterface& src) {
  if (!use_body() || is_grid_empty())
    return;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    // The production of a node is the average over its dual cell outside the
    // body (UserSource), but only the plasma cells around the node receive
    // particles: scale it up by the inverse outside fraction. The loss
    // frequencies are intensive and stay as they are.
    scale_by_body_outside_fraction(src.get_node_fluid(iLev), cell_status(iLev),
                                   node_status(iLev), Geom(iLev).Domain(), nDim,
                                   false);
    if (src.has_electron_pe_src(iLev)) {
      scale_by_body_outside_fraction(src.get_node_electron_pe_src(iLev),
                                     cell_status(iLev), node_status(iLev),
                                     Geom(iLev).Domain(), nDim, false);
    }
  }
}

//==========================================================
bool Pic::shell_weights_up_to_date(const ShellWeights& sw) {
  if ((int)sw.weight.size() != n_lev() || (int)sw.grids.size() != n_lev() ||
      (int)sw.dms.size() != n_lev())
    return false;
  bool upToDate = true;
  for (int iLev = 0; iLev < n_lev(); iLev++)
    upToDate = upToDate && sw.grids[iLev] == cell_status(iLev).boxArray() &&
               sw.dms[iLev] == cell_status(iLev).DistributionMap();
  return upToDate;
}

//==========================================================
void Pic::build_shell_weights(
    ShellWeights& sw, Real radiusSI,
    const std::function<Real(const Real*, Real)>& profile,
    const std::string& name) {
  timing_func("Pic::build_shell_weights");

  sw.weight.clear();
  sw.weight.resize(n_lev());
  sw.grids.resize(n_lev());
  sw.dms.resize(n_lev());

  const Real R = radiusSI * fi->get_Si2NoL();
  const Real* c = get_body_center();
  // Area of the sphere in a cell: the volume of a thin shell |r - R| < h/2
  // inside the cell, divided by h, sampled on a stratified nSub^3 grid.
  constexpr int nSub = 24;
  constexpr Real hRel = 0.2;

  Real total = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const auto& cs = cell_status(iLev);
    sw.grids[iLev] = cs.boxArray();
    sw.dms[iLev] = cs.DistributionMap();
    sw.weight[iLev].define(cs.boxArray(), cs.DistributionMap(), 1, 0);
    sw.weight[iLev].setVal(0.0);

    const auto& dxl = Geom(iLev).CellSize();
    const auto& plol = Geom(iLev).ProbLo();
    const Real dxMax = std::max({ AMREX_D_DECL(dxl[0], dxl[1], dxl[2]) });
    const Real h = hRel * dxMax;
    const Real dV = AMREX_D_TERM(dxl[0], *dxl[1], *dxl[2]) /
                    (nSub * nSub * (nDim > 2 ? nSub : 1));

    for (MFIter mfi(sw.weight[iLev]); mfi.isValid(); ++mfi) {
      const auto& status = cs[mfi].const_array();
      const auto& w = sw.weight[iLev][mfi].array();
      const Box& box = mfi.validbox();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const int st = status(i, j, k);
            if (bit::is_body(st) || bit::is_refined(st))
              continue;
            const int ijk[3] = { i, j, k };
            Real xc[3] = { 0, 0, 0 };
            for (int iDim = 0; iDim < nDim; iDim++)
              xc[iDim] = (ijk[iDim] + 0.5) * dxl[iDim] + plol[iDim] - c[iDim];
            const Real rc =
                std::sqrt(xc[0] * xc[0] + xc[1] * xc[1] + xc[2] * xc[2]);
            if (std::abs(rc - R) > 0.9 * dxMax + h)
              continue;

            int nHit = 0;
            const int nk = nDim > 2 ? nSub : 1;
            for (int kk = 0; kk < nk; kk++)
              for (int jj = 0; jj < nSub; jj++)
                for (int ii = 0; ii < nSub; ii++) {
                  const int sub[3] = { ii, jj, kk };
                  Real x[3] = { 0, 0, 0 };
                  for (int iDim = 0; iDim < nDim; iDim++)
                    x[iDim] =
                        xc[iDim] + ((sub[iDim] + 0.5) / nSub - 0.5) * dxl[iDim];
                  const Real r =
                      std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
                  if (std::abs(r - R) < 0.5 * h)
                    nHit++;
                }
            if (nHit == 0)
              continue;
            const Real area = nHit * dV / h;

            w(i, j, k) = area * profile(xc, rc);
            total += w(i, j, k);
          }
    }
  }

  ParallelDescriptor::ReduceRealSum(total);
  if (total <= 0) {
    Print() << "Warning: " << name
            << ": the sphere crosses no plasma cell; nothing is injected.\n";
    // Keep zero-valued weights for this mesh so shell_weights_up_to_date()
    // remains true and the geometry scan is not repeated every step.
    return;
  }
  for (int iLev = 0; iLev < n_lev(); iLev++)
    sw.weight[iLev].mult(1.0 / total);
  Print() << "  " << name
          << " weights rebuilt, sphere area in plasma cells / 4 pi R^2 "
             "(profile-weighted) = "
          << total / (4 * M_PI * R * R) << "\n";
}

//==========================================================
void Pic::build_emission_weights() {
  auto& ie = ionoEmission;
  if (!ie.use || shell_weights_up_to_date(ie.shell))
    return;
  if (ie.noon == 0.0 && ie.night == 0.0) {
    ie.shell.weight.resize(n_lev());
    ie.shell.grids.resize(n_lev());
    ie.shell.dms.resize(n_lev());
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      const auto& cs = cell_status(iLev);
      ie.shell.grids[iLev] = cs.boxArray();
      ie.shell.dms[iLev] = cs.DistributionMap();
      ie.shell.weight[iLev].define(cs.boxArray(), cs.DistributionMap(), 1, 0);
      ie.shell.weight[iLev].setVal(0.0);
    }
    return;
  }
  const Real* sd = ie.solarDir;
  const Real noon = ie.noon, night = ie.night;
  auto profile_factor = [noon, night, sd](const Real* x, Real rc) {
    const Real cosSza =
        rc > 0 ? (x[0] * sd[0] + x[1] * sd[1] + x[2] * sd[2]) / rc : 1.0;
    return cosSza > 0 ? noon + (night - noon) * (1 - cosSza) : night;
  };
  build_shell_weights(ie.shell, ie.radiusSI, profile_factor,
                      "#IONOSPHEREEMISSION");
}

//==========================================================
void Pic::inject_ionosphere_emission() {
  const auto& ie = ionoEmission;
  if (!ie.use || !usePIC || is_grid_empty())
    return;
  timing_func("Pic::inject_ionosphere_emission");

  build_emission_weights();
  if ((int)ie.shell.weight.size() != n_lev())
    return;

  // Separate kinetic ions and kinetic electrons.
  std::vector<int> iIon, iElec;
  for (int i : kineticSpecies_) {
    if (parts[i]->get_charge() > 0 && ie.rateSI[i] > 0)
      iIon.push_back(i);
    else if (parts[i]->get_charge() < 0)
      iElec.push_back(i);
  }

  if (iIon.empty())
    return;

  // Prepare electron balancing if kinetic electrons exist (full PIC).
  // Distribute the balancing ion charge across electron populations.
  std::vector<PicParticles*> elePtrs;
  std::vector<Real> eleVth;
  std::vector<Real> eleFrac;
  if (!iElec.empty()) {
    Real sumElecRate = 0.0;
    for (int e : iElec) {
      if (ie.rateSI[e] > 0.0)
        sumElecRate += ie.rateSI[e] * std::abs(parts[e]->get_charge());
    }
    elePtrs.resize(iElec.size());
    eleVth.resize(iElec.size());
    eleFrac.resize(iElec.size());
    for (size_t ieIdx = 0; ieIdx < iElec.size(); ++ieIdx) {
      int e = iElec[ieIdx];
      elePtrs[ieIdx] = parts[e].get();
      eleVth[ieIdx] = ie.vth[e];
      if (sumElecRate > 0.0)
        eleFrac[ieIdx] =
            (ie.rateSI[e] * std::abs(parts[e]->get_charge())) / sumElecRate;
      else
        eleFrac[ieIdx] = 1.0 / static_cast<Real>(iElec.size());
    }
  }

  // rate [#/s] * dt [s] * weight / V [m^3] -> n [/m^3] -> code units.
  const Real dtSI = tc->get_dt_si();
  const Real l3 = std::pow(fi->get_No2SiL(), 3);
  const Real nFactor = cProtonMassSI * fi->get_Si2NoRho();

  for (int i : iIon) {
    const Real rate = ie.rateSI[i];
    Vector<MultiFab> nAdd(n_lev());
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      const auto& w = ie.shell.weight[iLev];
      const Real volSI = get_cell_volume(iLev) * l3;
      nAdd[iLev].define(w.boxArray(), w.DistributionMap(), 1, 0);
      MultiFab::Copy(nAdd[iLev], w, 0, 0, 1, 0);
      nAdd[iLev].mult(rate * dtSI / volSI * nFactor);
    }
    parts[i]->inject_emission_shell(nAdd, ie.vth[i], ie.nPPC, get_body_center(),
                                    elePtrs, eleVth, eleFrac);
  }
}

//==========================================================
void Pic::build_reservoir_weights() {
  auto& br = bodyReservoir;
  if (!br.use || shell_weights_up_to_date(br.shell))
    return;

  br.shell.weight.clear();
  br.shell.weight.resize(n_lev());
  br.shell.grids.resize(n_lev());
  br.shell.dms.resize(n_lev());

  const Real rMinEff = effective_reservoir_rmin();
  const Real rMax = br.rMax;
  const Real* c = get_body_center();
  const bool checkArbitraryBody = use_body() && !is_body_sphere();
  Real bodyLo[3] = { 0.0, 0.0, 0.0 };
  Real bodyHi[3] = { 0.0, 0.0, 0.0 };
  if (checkArbitraryBody)
    get_body_bounds(bodyLo, bodyHi);

  const int nSub = (nDim > 2) ? 8 : 16;
  const int nk = (nDim > 2) ? nSub : 1;
  const Real invSubTotal = 1.0 / static_cast<Real>(nSub * nSub * nk);

  Real totalVol = 0.0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const auto& cs = cell_status(iLev);
    br.shell.grids[iLev] = cs.boxArray();
    br.shell.dms[iLev] = cs.DistributionMap();
    br.shell.weight[iLev].define(cs.boxArray(), cs.DistributionMap(), 1, 0);
    br.shell.weight[iLev].setVal(0.0);

    const auto& dxl = Geom(iLev).CellSize();
    const auto& plol = Geom(iLev).ProbLo();
    const Real dxMax = std::max({ AMREX_D_DECL(dxl[0], dxl[1], dxl[2]) });
    const Real cellVol = AMREX_D_TERM(dxl[0], *dxl[1], *dxl[2]);

    for (MFIter mfi(br.shell.weight[iLev]); mfi.isValid(); ++mfi) {
      const auto& status = cs[mfi].const_array();
      const auto& w = br.shell.weight[iLev][mfi].array();
      const Box& box = mfi.validbox();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const int st = status(i, j, k);
            if (bit::is_body(st) || bit::is_refined(st))
              continue;

            const int ijk[3] = { i, j, k };
            Real xCell[3] = { 0.0, 0.0, 0.0 };
            Real xc[3] = { 0.0, 0.0, 0.0 };
            for (int iDim = 0; iDim < nDim; iDim++) {
              xCell[iDim] = (ijk[iDim] + 0.5) * dxl[iDim] + plol[iDim];
              xc[iDim] = xCell[iDim] - c[iDim];
            }
            const Real rc =
                std::sqrt(xc[0] * xc[0] + xc[1] * xc[1] + xc[2] * xc[2]);

            if (rc + 0.9 * dxMax < rMinEff || rc - 0.9 * dxMax > rMax)
              continue;

            bool nearBodyAABB = false;
            if (checkArbitraryBody) {
              nearBodyAABB = true;
              for (int iDim = 0; iDim < get_dim(); iDim++) {
                if (xCell[iDim] + dxl[iDim] < bodyLo[iDim] ||
                    xCell[iDim] - dxl[iDim] > bodyHi[iDim]) {
                  nearBodyAABB = false;
                  break;
                }
              }
            }

            Real fBuf = 0.0;
            if (!nearBodyAABB && rc - 0.9 * dxMax >= rMinEff &&
                rc + 0.9 * dxMax <= rMax) {
              fBuf = 1.0;
            } else {
              int nHit = 0;
              for (int kk = 0; kk < nk; kk++)
                for (int jj = 0; jj < nSub; jj++)
                  for (int ii = 0; ii < nSub; ii++) {
                    const int sub[3] = { ii, jj, kk };
                    Real r2 = 0.0;
                    Real subPos[3] = { 0.0, 0.0, 0.0 };
                    for (int iDim = 0; iDim < nDim; iDim++) {
                      const Real off =
                          ((sub[iDim] + 0.5) / nSub - 0.5) * dxl[iDim];
                      subPos[iDim] = xCell[iDim] + off;
                      const Real xd = xc[iDim] + off;
                      r2 += xd * xd;
                    }
                    const Real r = std::sqrt(r2);
                    if (r >= rMinEff && r <= rMax &&
                        (!nearBodyAABB || !is_inside_body(subPos)))
                      nHit++;
                  }
              fBuf = nHit * invSubTotal;
            }

            if (fBuf < 1.0e-2)
              continue;

            w(i, j, k) = fBuf;
            totalVol += fBuf * cellVol;
          }
    }
  }

  ParallelDescriptor::ReduceRealSum(totalVol);
  if (totalVol <= 0.0) {
    Print() << "Warning: #BODYRESERVOIR: [rMin, rMax] overlaps no plasma cell; "
               "nothing is injected.\n";
  } else {
    Print() << "  #BODYRESERVOIR weights rebuilt: active shell volume = "
            << totalVol << " [code units^" << nDim << "]\n";
  }
}

//==========================================================
void Pic::inject_body_reservoir() {
  const auto& br = bodyReservoir;
  if (!br.use || !usePIC || is_grid_empty())
    return;
  timing_func("Pic::inject_body_reservoir");

  build_reservoir_weights();
  if (static_cast<int>(br.shell.weight.size()) != n_lev())
    return;

  if (useElectronPressureEq) {
    centerResDeltaPe.resize(n_lev());
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      const auto& cs = cell_status(iLev);
      if (centerResDeltaPe[iLev].empty() ||
          centerResDeltaPe[iLev].boxArray() != cs.boxArray() ||
          centerResDeltaPe[iLev].DistributionMap() != cs.DistributionMap()) {
        centerResDeltaPe[iLev].define(cs.boxArray(), cs.DistributionMap(), 1,
                                      0);
      }
      centerResDeltaPe[iLev].setVal(0.0);
    }
  }

  std::vector<int> iIon, iElec;
  Real sumIonCharge = 0.0;
  for (int i : kineticSpecies_) {
    const Real ch = parts[i]->get_charge();
    if (ch > 0.0 && br.nFloor[i] > 0.0) {
      iIon.push_back(i);
      sumIonCharge += ch * br.nFloor[i];
    } else if (ch < 0.0) {
      iElec.push_back(i);
    }
  }

  if (iIon.empty() || sumIonCharge <= 0.0)
    return;

  std::vector<PicParticles*> elePtrs;
  std::vector<Real> eleVth;
  std::vector<Real> eleFrac;
  if (!iElec.empty()) {
    Real sumElecCharge = 0.0;
    for (int e : iElec) {
      if (br.nFloor[e] > 0.0)
        sumElecCharge += br.nFloor[e] * std::abs(parts[e]->get_charge());
    }
    elePtrs.resize(iElec.size());
    eleVth.resize(iElec.size());
    eleFrac.resize(iElec.size());
    for (size_t idx = 0; idx < iElec.size(); ++idx) {
      const int e = iElec[idx];
      elePtrs[idx] = parts[e].get();
      eleVth[idx] = br.vth[e];
      if (sumElecCharge > 0.0) {
        eleFrac[idx] =
            (br.nFloor[e] * std::abs(parts[e]->get_charge())) / sumElecCharge;
      } else {
        eleFrac[idx] = 1.0 / static_cast<Real>(iElec.size());
      }
    }
  }

  const Real dtSI = tc->get_dt_si();
  const Real relax =
      (br.tauSI > 0.0) ? (1.0 - std::exp(-dtSI / br.tauSI)) : 1.0;
  if (relax <= 0.0)
    return;

  const Real rMinEff = effective_reservoir_rmin();
  const Real unormSI = fi->get_unorm_si();
  const Real kToCodeT = cBoltzmannSI / (cProtonMassSI * unormSI * unormSI);
  const bool hasElecTemp =
      (iElectron_ >= 0 && iElectron_ < static_cast<int>(br.tempSI.size()));

  for (int i : iIon) {
    const Real ionChargeFrac =
        (parts[i]->get_charge() * br.nFloor[i]) / sumIonCharge;
    const Real pePerN =
        useElectronPressureEq
            ? (fi->get_QoQi(i) *
               (hasElecTemp ? br.tempSI[iElectron_] : br.tempSI[i]) * kToCodeT)
            : 0.0;
    parts[i]->inject_reservoir_shell(
        br.shell.weight, br.nFloor[i], br.vth[i], relax, br.targetPPC,
        get_body_center(), rMinEff, br.rMax, br.outwardVel, ionChargeFrac,
        elePtrs, eleVth, eleFrac,
        useElectronPressureEq ? &centerResDeltaPe : nullptr, pePerN);
  }
}

//==========================================================
void Pic::update_part_loc_to_half_stage() {
  std::string nameFunc = "Pic::update_part_loc_to_half_stage";

  timing_func(nameFunc);

  reset_body_net_charge_inc();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const MultiFab& nodeEhalf = total_node_E(nodeEth[iLev], iLev);
    for (int i = 0; i < nSpecies; ++i) {
      if (useHybridPIC && parts[i]->get_charge() < 0)
        continue;
      parts[i]->update_position_to_half_stage(nodeEhalf, nodeB[iLev],
                                              tc->get_dt());
    }
  }

  accumulate_body_net_charge();

  inject_particles_for_boundary_cells();
}

//==========================================================
void Pic::re_sampling() {
  std::string nameFunc = "Pic::re_sampling";

  timing_func(nameFunc);

  if (doReSampling) {
    const bool useTarget =
        pInfo.doPreSplitting || (pInfo.isPPVconstant && !is_fake_2d());
    bool splitInVelocity = false;
    for (int i = 0; i < nSpecies; ++i) {
      if (!has_particles(i))
        continue;
      if (splitType == 'F') {
        splitInVelocity = parts[i]->is_neutral();
      } else if (splitType == 'V') {
        splitInVelocity = true;
      } else if (splitType == 'S') {
        splitInVelocity = false;
      }
      if (maxWeightRatio > 1) {
        // With #CONSTANTPPV or pre-splitting the reference weight uses the
        // per-cell level target; otherwise limit_weight() caps the reference
        // count at the level's nominal target PPC for charged species so light
        // source/emission particles cannot drag down the reference weight and
        // trigger a splitting cascade on ordinary particles (neutral OH-PT
        // species keep the cell average).
        parts[i]->limit_weight(maxWeightRatio, splitInVelocity, useTarget);
      }
      parts[i]->split(reSamplingLowLimit, splitInVelocity,
                      pInfo.doPreSplitting);
      // With #CONSTANTPPV the merging goal is the target of every level.
      parts[i]->merge(reSamplingHighLimit, useTarget);
    }
  }
}

//==========================================================
void Pic::particle_mover(int pushStage) {
  std::string nameFunc = "Pic::mover";

  timing_func(nameFunc);

  Real dt = tc->get_dt();
  Real dtnext = tc->get_next_dt();
  if (positionLead_ < 0.0)
    positionLead_ = 0.5 * dt;
  positionLead_ += 0.5 * (dtnext - dt);

  const Vector<MultiFab>& nodeEbase = solveEM ? nodeEth : nodeE;
  const Vector<MultiFab>& nodeEpush = total_node_E(nodeEbase);

  // In single-pass hybrid PIC (!usePredictorCorrector), fields (E^n, B^n) and
  // particle positions x^n live at integer time t^n, while particle velocities
  // v^{n-1/2} are staggered at half-integer time t^{n-1/2}.
  // - Velocity kick (t^{n-1/2} -> t^{n+1/2}) spans dtVel = 0.5*(dtPrev + dt),
  //   with dtPrev = 0 on the initial step (v^0 -> v^{1/2}, half-step kick).
  // - Position drift (t^n -> t^{n+1}) spans a full dt using v^{n+1/2}.
  // Since charged_particle_mover advances v over its `dt` argument and x over
  // `dtLoc = 0.5 * (dt + dtNext)`, passing (dtVel, 2*dt - dtVel) advances v by
  // dtVel and x by dt without modifying the mover signature.
  const bool useStaggeredHybridVel =
      (useHybridPIC && !usePredictorCorrector && pushStage == 0);
  const Real dtPrevEff = (dtPrevHybrid > 0.0) ? dtPrevHybrid : dt;
  const Real dtVel =
      useStaggeredHybridVel
          ? (isFirstHybridStep ? (0.5 * dt) : (0.5 * (dtPrevEff + dt)))
          : dt;
  const Real dtNextVel = useStaggeredHybridVel ? (2.0 * dt - dtVel) : dtnext;

  reset_body_net_charge_inc();

  for (int i : kineticSpecies_) {
    if (!has_particles(i))
      continue;
    const bool isCharged = (parts[i]->get_charge() != 0.0);
    parts[i]->mover(nodeEpush, nodeB, nodeB0, eBg, uBg,
                    (isCharged ? dtVel : dt), (isCharged ? dtNextVel : dtnext),
                    pushStage);
  }

  for (int i : kineticSpecies_) {
    if (has_particles(i))
      parts[i]->redistribute_particles();
  }

  accumulate_body_net_charge();
}

namespace {

template <typename Array4Type>
inline void pack_node_mm_box(const Array4Type& src, const amrex::Box& box,
                             RealMM* __restrict__ buf) {
  const auto lo = amrex::lbound(box);
  const auto hi = amrex::ubound(box);
  const int len_x = hi.x - lo.x + 1;
  const std::size_t row_bytes =
      static_cast<std::size_t>(len_x) * sizeof(RealMM);
  std::size_t p = 0;
  for (int k = lo.z; k <= hi.z; ++k) {
    for (int j = lo.y; j <= hi.y; ++j) {
      std::memcpy(&buf[p], &src(lo.x, j, k), row_bytes);
      p += len_x;
    }
  }
}

inline void accumulate_node_mm_box(const RealMM* __restrict__ buf,
                                   const amrex::Box& box,
                                   const amrex::Array4<RealMM>& dst) {
  const auto lo = amrex::lbound(box);
  const auto hi = amrex::ubound(box);
  const int len_x = hi.x - lo.x + 1;
  const std::size_t n_doubles = static_cast<std::size_t>(len_x) * nMMComponents;
  std::size_t p = 0;
  for (int k = lo.z; k <= hi.z; ++k) {
    for (int j = lo.y; j <= hi.y; ++j) {
      amrex::Real* __restrict__ dst_ptr = dst(lo.x, j, k).data;
      const amrex::Real* __restrict__ src_ptr = buf[p].data;
#pragma omp simd
      for (std::size_t d = 0; d < n_doubles; ++d) {
        dst_ptr[d] += src_ptr[d];
      }
      p += len_x;
    }
  }
}

} // anonymous namespace

//==========================================================
void Pic::init_boundary_node_mm_comm(int iLev) {
  if (nodeMM_comm_data.size() != n_lev()) {
    nodeMM_comm_data.resize(n_lev());
  }

  auto& cd = nodeMM_comm_data[iLev];
  if (cd.is_initialized && cd.bdkey == nodeMM[iLev].getBDKey()) {
    return;
  }

  cd.loc_tags.clear();
  cd.local_buf.clear();
  cd.box_to_loc_tags.clear();
  cd.sends.clear();
  cd.recvs.clear();

  const auto& TheFB =
      nodeMM[iLev].getFB(amrex::IntVect(0), Geom(iLev).periodicity(), false,
                         false, false, nodeMM[iLev].nGrowVect());

  if (TheFB.m_LocTags) {
    const auto& loc_tags = *TheFB.m_LocTags;
    const int n_loc = static_cast<int>(loc_tags.size());
    cd.loc_tags.resize(n_loc);

    std::size_t total_loc_pts = 0;
    for (int i = 0; i < n_loc; ++i) {
      const auto& tag = loc_tags[i];
      cd.loc_tags[i] = { tag.srcIndex, tag.dstIndex, tag.sbox, tag.dbox,
                         total_loc_pts };
      total_loc_pts += tag.sbox.numPts();
    }
    cd.local_buf.resize(total_loc_pts);

    const int nLocalBoxes = nodeMM[iLev].size();
    cd.box_to_loc_tags.resize(nLocalBoxes);
    for (int i = 0; i < n_loc; ++i) {
      int localDst = nodeMM[iLev].localindex(cd.loc_tags[i].dstIndex);
      if (localDst >= 0 && localDst < nLocalBoxes) {
        cd.box_to_loc_tags[localDst].push_back(i);
      }
    }
  }

#ifdef BL_USE_MPI
  if (TheFB.m_SndTags) {
    cd.sends.reserve(TheFB.m_SndTags->size());
    for (const auto& kv : *TheFB.m_SndTags) {
      int dst_rank = kv.first;
      const auto& tags = kv.second;
      if (tags.empty())
        continue;
      NodeMMCommData::PeerComm peer;
      peer.rank = dst_rank;
      peer.tags.reserve(tags.size());
      std::size_t offset = 0;
      for (const auto& tag : tags) {
        peer.tags.push_back({ tag.srcIndex, tag.sbox, offset });
        offset += tag.sbox.numPts();
      }
      peer.totalPts = offset;
      peer.buf.resize(offset);
      cd.sends.push_back(std::move(peer));
    }
  }

  if (TheFB.m_RcvTags) {
    cd.recvs.reserve(TheFB.m_RcvTags->size());
    for (const auto& kv : *TheFB.m_RcvTags) {
      int src_rank = kv.first;
      const auto& tags = kv.second;
      if (tags.empty())
        continue;
      NodeMMCommData::PeerComm peer;
      peer.rank = src_rank;
      peer.tags.reserve(tags.size());
      std::size_t offset = 0;
      for (const auto& tag : tags) {
        peer.tags.push_back({ tag.dstIndex, tag.dbox, offset });
        offset += tag.dbox.numPts();
      }
      peer.totalPts = offset;
      peer.buf.resize(offset);
      cd.recvs.push_back(std::move(peer));
    }
  }

  cd.recv_reqs.assign(cd.recvs.size(), MPI_REQUEST_NULL);
  cd.send_reqs.assign(cd.sends.size(), MPI_REQUEST_NULL);
#endif

  cd.bdkey = nodeMM[iLev].getBDKey();
  cd.is_initialized = true;
}

//==========================================================
void Pic::sum_boundary_node_mm(int iLev) {
  BL_PROFILE("Pic::nodeMM_SumBoundary");

  init_boundary_node_mm_comm(iLev);
  auto& cd = nodeMM_comm_data[iLev];

#ifdef BL_USE_MPI
  const int seq_num = amrex::ParallelDescriptor::SeqNum();
  const MPI_Comm comm = amrex::ParallelDescriptor::Communicator();
  const int n_recvs = static_cast<int>(cd.recvs.size());
  const int n_sends = static_cast<int>(cd.sends.size());

  cd.recv_reqs.assign(n_recvs, MPI_REQUEST_NULL);
  cd.send_reqs.assign(n_sends, MPI_REQUEST_NULL);

  // 1. Post non-blocking receives
  for (int r = 0; r < n_recvs; ++r) {
    auto& peer = cd.recvs[r];
    if (peer.totalPts > 0) {
      MPI_Irecv(reinterpret_cast<void*>(peer.buf.data()),
                peer.totalPts * sizeof(RealMM), MPI_BYTE, peer.rank, seq_num,
                comm, &cd.recv_reqs[r]);
    }
  }

  // 2. Pack and post non-blocking sends
  for (int s = 0; s < n_sends; ++s) {
    auto& peer = cd.sends[s];
    for (const auto& rt : peer.tags) {
      const auto src_arr = nodeMM[iLev].array(rt.boxIndex);
      pack_node_mm_box(src_arr, rt.box, &peer.buf[rt.bufOffset]);
    }
    if (peer.totalPts > 0) {
      MPI_Isend(reinterpret_cast<const void*>(peer.buf.data()),
                peer.totalPts * sizeof(RealMM), MPI_BYTE, peer.rank, seq_num,
                comm, &cd.send_reqs[s]);
    }
  }
#endif

  // 3. Snapshot local tags into local_buf (Phase 1)
  const int n_loc = static_cast<int>(cd.loc_tags.size());
  parallel_for_host_items(
      n_loc,
      [&](int i) {
        const auto& tag = cd.loc_tags[i];
        const auto src_arr = nodeMM[iLev].array(tag.srcIndex);
        pack_node_mm_box(src_arr, tag.sbox, &cd.local_buf[tag.bufOffset]);
      },
      false);

  // 4. Accumulate local tags into destination boxes (Phase 2)
  const int nLocalBoxes = nodeMM[iLev].size();
  parallel_for_host_items(
      nLocalBoxes,
      [&](int localDst) {
        const auto& tag_indices = cd.box_to_loc_tags[localDst];
        if (tag_indices.empty())
          return;

        auto dst_arr = nodeMM[iLev].atLocalIdx(localDst).array();
        for (int tag_idx : tag_indices) {
          const auto& tag = cd.loc_tags[tag_idx];
          accumulate_node_mm_box(&cd.local_buf[tag.bufOffset], tag.dbox,
                                 dst_arr);
        }
      },
      true);

#ifdef BL_USE_MPI
  // 5. Wait for MPI receives and unpack/accumulate
  if (n_recvs > 0) {
    MPI_Waitall(n_recvs, cd.recv_reqs.data(), MPI_STATUSES_IGNORE);
    for (int r = 0; r < n_recvs; ++r) {
      const auto& peer = cd.recvs[r];
      for (const auto& rt : peer.tags) {
        auto dst_arr = nodeMM[iLev].array(rt.boxIndex);
        accumulate_node_mm_box(&peer.buf[rt.bufOffset], rt.box, dst_arr);
      }
    }
  }

  // 6. Wait for MPI sends to finish
  if (n_sends > 0) {
    MPI_Waitall(n_sends, cd.send_reqs.data(), MPI_STATUSES_IGNORE);
  }
#endif
}

//==========================================================
void Pic::calc_mass_matrix() {
  std::string nameFunc = "Pic::calc_mass_matrix";

  if (is_grid_empty())
    return;

  timing_func(nameFunc);

  for (int iLev = 0; iLev < n_lev(); iLev++) {

    jHat[iLev].setVal(0.0);

    if (!useExplicitPIC) {
      const RealMM mm0(0.0);
      nodeMM[iLev].setVal(mm0);
    }

    const MultiFab* nodeB0Lev =
        (use_intrinsic_B() && !nodeB0[iLev].empty()) ? &nodeB0[iLev] : nullptr;

    for (int i = 0; i < nSpecies; ++i) {
      if (!has_particles(i))
        continue;
      if (useExplicitPIC) {
        parts[i]->calc_jhat(jHat[iLev], nodeB[iLev], nodeB0Lev, tc->get_dt());
      } else {
        parts[i]->calc_mass_matrix(nodeMM[iLev], jHat[iLev], nodeB[iLev],
                                   nodeB0Lev, uBg[iLev], tc->get_dt(), iLev,
                                   solveFieldInCoMov);
      }
    }

    if (nSpecies > 0) {
      parts[0]->apply_jhat_mirror(jHat[iLev], iLev);
      // The implicit part of the current, M.E, obeys the same condition.
      if (!useExplicitPIC)
        parts[0]->apply_mass_matrix_mirror(nodeMM[iLev], iLev);
    }

    Real invVol = 1;
    for (int i = 0; i < nDim; ++i) {
      invVol *= Geom(iLev).InvCellSize(i);
    }

    jHat[iLev].mult(invVol, 0, jHat[iLev].nComp(), jHat[iLev].nGrow());
    jHat[iLev].SumBoundary(Geom(iLev).periodicity());
    jHat[iLev].FillBoundary(Geom(iLev).periodicity());

    // Undo the geometric dilution of the current at the staircase surface of
    // the inner body: the cells inside the body are empty, so a CIC node on
    // the surface only collects part of the current of the plasma there.
    if (use_body())
      rescale_body_surface_nodes(jHat[iLev], cell_status(iLev),
                                 node_status(iLev), Geom(iLev).Domain(), nDim);

    // The composite solver smooths the current after folding the level
    // edge nodes (composite_smooth_J).
    if (doSmoothJ && !use_composite_solver()) {
      for (int icount = 0; icount < nSmoothJ; icount++) {
        smooth_multifab(jHat[iLev], iLev, icount % 2 + 1, coefSmoothJ);
      }
    }

    if (!useExplicitPIC) {
      sum_boundary_node_mm(iLev);

      // Same correction as jHat above: the mass matrix of the plasma next to
      // the body surface is diluted by the empty body cells.
      if (use_body())
        rescale_body_surface_nodes(nodeMM[iLev], cell_status(iLev),
                                   node_status(iLev), Geom(iLev).Domain(),
                                   nDim);
    }
  }

  // The composite solver folds the level edge nodes itself.
  if (use_composite_solver())
    return;

  for (int iLev = n_lev() - 2; iLev >= 0; iLev--) {
    sum_two_lev_interface_node(jHat[iLev], jHat[iLev + 1], 0,
                               jHat[iLev].nComp(), refRatio(iLev), Geom(iLev),
                               Geom(iLev + 1), node_status(iLev + 1));
  }

  for (int iLev = n_lev() - 2; iLev >= 0; iLev--) {
    sum_two_lev_interface_node(nodeMM[iLev], nodeMM[iLev + 1], 0,
                               nodeMM[iLev].nComp(), refRatio(iLev), Geom(iLev),
                               Geom(iLev + 1), node_status(iLev + 1));
  }

  // WARNING: interp_from_coarse_to_fine_for_domain_edge might be needed here
}

//==========================================================
void Pic::calc_mass_matrix_amr() {
  std::string nameFunc = "Pic::calc_mass_matrix";

  if (is_grid_empty())
    return;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    nodeMM[iLev].setVal(0.0);
    jHat[iLev].setVal(0.0);
  }
  if (skipMassMatrix)
    return;

  timing_func(nameFunc);
  //////////////////////////////////////////////////////////////////////
  auto& jhc = amrJhc;
  auto& jhf = amrJhf;
  auto& nmmc = amrNmmc;
  auto& nmmf = amrNmmf;
  auto needRebuildScratch = [&]() -> bool {
    if (static_cast<int>(jhc.size()) != n_lev() ||
        static_cast<int>(jhf.size()) != n_lev() ||
        static_cast<int>(nmmc.size()) != n_lev() ||
        static_cast<int>(nmmf.size()) != n_lev()) {
      return true;
    }
    const int nGst = get_n_ghost();
    for (int iLev = 1; iLev < n_lev(); iLev++) {
      if (static_cast<int>(jhc[iLev].size()) != iLev ||
          static_cast<int>(nmmc[iLev].size()) != iLev) {
        return true;
      }
      BoxArray bac = nodeB[iLev].boxArray();
      for (int i = iLev - 1; i >= 0; i--) {
        bac.coarsen(refRatio(i));
        bac.uniqify();
        if (jhc[iLev][i].empty() || jhc[iLev][i].boxArray() != bac ||
            jhc[iLev][i].DistributionMap() != nodeB[iLev].DistributionMap() ||
            jhc[iLev][i].nGrow() != nGst || nmmc[iLev][i].empty() ||
            nmmc[iLev][i].boxArray() != bac ||
            nmmc[iLev][i].DistributionMap() != nodeB[iLev].DistributionMap() ||
            nmmc[iLev][i].nGrow() != nGst) {
          return true;
        }
      }
    }
    for (int iLev = 0; iLev < n_lev() - 1; iLev++) {
      BoxArray baf = nodeB[iLev].boxArray();
      baf.refine(refRatio(iLev));
      if (jhf[iLev].empty() || jhf[iLev].boxArray() != baf ||
          jhf[iLev].DistributionMap() != nodeB[iLev].DistributionMap() ||
          jhf[iLev].nGrow() != nGst || nmmf[iLev].empty() ||
          nmmf[iLev].boxArray() != baf ||
          nmmf[iLev].DistributionMap() != nodeB[iLev].DistributionMap() ||
          nmmf[iLev].nGrow() != nGst) {
        return true;
      }
    }
    return false;
  };

  if (needRebuildScratch()) {
    const int nGst = get_n_ghost();
    jhc.clear();
    jhf.clear();
    nmmc.clear();
    nmmf.clear();
    jhc.resize(n_lev());
    jhf.resize(n_lev());
    nmmc.resize(n_lev());
    nmmf.resize(n_lev());
    for (int iLev = 1; iLev < n_lev(); iLev++) {
      jhc[iLev].resize(iLev);
      nmmc[iLev].resize(iLev);
      BoxArray bac = nodeB[iLev].boxArray();
      for (int i = iLev - 1; i >= 0; i--) {
        bac.coarsen(refRatio(i));
        bac.uniqify();
        jhc[iLev][i].define(bac, nodeB[iLev].DistributionMap(), 3, nGst);
        nmmc[iLev][i].define(bac, nodeB[iLev].DistributionMap(),
                             nodeMM[iLev].nComp(), nGst);
      }
    }
    for (int iLev = 0; iLev < n_lev() - 1; iLev++) {
      BoxArray baf = nodeB[iLev].boxArray();
      baf.refine(refRatio(iLev));
      jhf[iLev].define(baf, nodeB[iLev].DistributionMap(), 3, nGst);
      nmmf[iLev].define(baf, nodeB[iLev].DistributionMap(),
                        nodeMM[iLev].nComp(), nGst);
    }
  }
  for (int iLev = 1; iLev < n_lev(); iLev++) {
    for (int i = iLev - 1; i >= 0; i--) {
      jhc[iLev][i].setVal(0.0);
      nmmc[iLev][i].setVal(0.0);
    }
  }
  for (int iLev = 0; iLev < n_lev() - 1; iLev++) {
    jhf[iLev].setVal(0.0);
    nmmf[iLev].setVal(0.0);
  }
  //////////////////////////////////////////////////////////////////////
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    for (int i = 0; i < nSpecies; ++i) {
      const MultiFab* nodeB0Lev = (use_intrinsic_B() && !nodeB0[iLev].empty())
                                      ? &nodeB0[iLev]
                                      : nullptr;
      parts[i]->calc_mass_matrix_amr(nodeMM[iLev], nmmc, nmmf, jHat[iLev], jhc,
                                     jhf, nodeB[iLev], nodeB0Lev, uBg[iLev],
                                     tc->get_dt(), iLev, solveFieldInCoMov,
                                     cell_status());
    }
  }
  //////////////////////////////////////////////////////////////////////
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (nSpecies > 0) {
      parts[0]->apply_jhat_mirror(jHat[iLev], iLev);
      parts[0]->apply_mass_matrix_mirror(nodeMM[iLev], iLev);
    }
    jHat[iLev].SumBoundary(Geom(iLev).periodicity());
    sum_boundary_node_mm(iLev);
  }
  Vector<Real> invVol(n_lev());
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    invVol[iLev] = 1.0;
    for (int i = 0; i < nDim; ++i) {
      invVol[iLev] *= Geom(iLev).InvCellSize(i);
    }
  }

  for (int iLev = finestLevel() - 1; iLev >= 0; iLev--) {
    for (int i = finestLevel(); i > iLev; i--) {
      jHat[iLev].ParallelAdd(jhc[i][iLev]);
      nmmc[i][iLev] *= (invVol[iLev] / invVol[i]);
      nodeMM[iLev].ParallelAdd(nmmc[i][iLev]);
    }
  }
  for (int iLev = finestLevel(); iLev > 0; iLev--) {
    jHat[iLev].ParallelAdd(jhf[iLev - 1]);
    nmmf[iLev - 1] *= (invVol[iLev] / invVol[iLev - 1]);
    nodeMM[iLev].ParallelAdd(nmmf[iLev - 1]);
  }

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    jHat[iLev].mult(invVol[iLev], 0, jHat[iLev].nComp(), jHat[iLev].nGrow());
    jHat[iLev].FillBoundary(Geom(iLev).periodicity());

    if (use_body()) {
      rescale_body_surface_nodes(jHat[iLev], cell_status(iLev),
                                 node_status(iLev), Geom(iLev).Domain(), nDim);
      if (!useExplicitPIC) {
        rescale_body_surface_nodes(nodeMM[iLev], cell_status(iLev),
                                   node_status(iLev), Geom(iLev).Domain(),
                                   nDim);
      }
    }

    if (doSmoothJ) {
      for (int icount = 0; icount < nSmoothJ; icount++) {
        if (iLev > 0) {
          fill_fine_lev_bny_from_coarse(
              jHat[iLev - 1], jHat[iLev], 0, jHat[iLev].nComp(),
              refRatio(iLev - 1), Geom(iLev - 1), Geom(iLev), node_status(iLev),
              node_bilinear_interp);
          jHat[iLev].FillBoundary(Geom(iLev).periodicity());
        }
        smooth_multifab(jHat[iLev], iLev, icount % 2 + 1, coefSmoothJ);
      }
    }
  }
}

//==========================================================
void Pic::sum_moments(bool updateDt, bool seedHybridPrev, bool fullMoments) {
  std::string nameFunc = "Pic::sum_moments";
  if (is_grid_empty())
    return;

  timing_func(nameFunc);

  // With particles sum_to_center() adds the charge of the fluids.
  if (!has_particle_species())
    update_moment_fluid_charge();

  const bool traceOnly = useHybridPIC && !fullMoments;
  const int nActive = traceOnly ? 5 : nMoments;

  plasmaEnergy[iTot] = 0;
  for (int i = 0; i < nSpecies; ++i) {
    Real energy = momentFluid ? sum_moments_with_fluid(i)
                              : parts[i]->sum_moments(nodePlasma[i], nodeB,
                                                      tc->get_dt(), traceOnly);
    plasmaEnergy[i] = energy;
    plasmaEnergy[iTot] += energy;

    // Undo the geometric dilution of the moments at the staircase surface of
    // the inner body (see #BODY) before they are converted to fluid moments:
    // the raw moments are linear in the particle weight, so rescaling them
    // leaves the bulk velocity and the pressure unchanged while the density
    // becomes the density of the plasma that is really there.
    if (use_body()) {
      for (int iLev = 0; iLev < n_lev(); iLev++) {
        MultiFab momAlias(nodePlasma[i][iLev], make_alias, 0, nActive);
        rescale_body_surface_nodes(momAlias, cell_status(iLev),
                                   node_status(iLev), Geom(iLev).Domain(),
                                   nDim);
      }
    }
  }

  auto convert_and_sum_moments = [&]() {
    const bool buildSepHybrid = useHybridPIC && useSeparateHybridMoments_;
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      nodePlasma[nSpecies][iLev].setVal(0.0);
      if (buildSepHybrid) {
        nodeHybridMoments[iLev].setVal(0.0);
      }
    }

    for (int i = 0; i < nSpecies; ++i) {
      if (has_particles(i))
        parts[i]->convert_to_fluid_moments(nodePlasma[i], traceOnly);
    }

    for (int i : kineticSpecies_) {
      const Real qom = buildSepHybrid ? species_charge_to_mass(i) : 0.0;
      for (int iLev = 0; iLev < n_lev(); iLev++) {
        // nodePlasma[nSpecies] holds the mass-weighted sum of all kinetic
        // species. In semi-implicit full PIC, kineticSpecies_ excludes the
        // (implicit fluid) electron.
        MultiFab::Add(nodePlasma[nSpecies][iLev], nodePlasma[i][iLev], 0, 0,
                      nActive, get_n_ghost());
        if (buildSepHybrid && qom != 0.0) {
          // nodeHybridMoments stores charge-weighted (rho_q, J_i) alongside
          // total charged-ion mass density rho_m for hybrid Ohm's law & CFL.
          MultiFab::Saxpy(nodeHybridMoments[iLev], qom, nodePlasma[i][iLev],
                          iRho_, iRhoQ_, 4, get_n_ghost());
          MultiFab::Add(nodeHybridMoments[iLev], nodePlasma[i][iLev], iRho_,
                        iRhoM_, 1, get_n_ghost());
        }
      }
    }

    for (int iLev = 0; iLev < n_lev(); iLev++) {
      MultiFab momAlias(nodePlasma[nSpecies][iLev], make_alias, 0, nActive);
      momAlias.FillBoundary(Geom(iLev).periodicity());
      if (buildSepHybrid) {
        nodeHybridMoments[iLev].FillBoundary(Geom(iLev).periodicity());
      }
    }

    if (finestLevel() > 0) {
      for (int iLev = 1; iLev < n_lev(); iLev++) {
        fill_fine_lev_bny_from_coarse(
            nodePlasma[nSpecies][iLev - 1], nodePlasma[nSpecies][iLev], 0,
            nActive, refRatio(iLev - 1), Geom(iLev - 1), Geom(iLev),
            node_status(iLev), node_bilinear_interp);

        if (useHybridPIC) {
          if (buildSepHybrid) {
            fill_fine_lev_bny_from_coarse(
                nodeHybridMoments[iLev - 1], nodeHybridMoments[iLev], 0,
                nHybridMomentsComps, refRatio(iLev - 1), Geom(iLev - 1),
                Geom(iLev), node_status(iLev), node_bilinear_interp);
          }
          fill_fine_lev_bny_from_coarse(
              nodeHybridMomentsPrev[iLev - 1], nodeHybridMomentsPrev[iLev], 0,
              nodeHybridMomentsPrev[iLev].nComp(), refRatio(iLev - 1),
              Geom(iLev - 1), Geom(iLev), node_status(iLev),
              node_bilinear_interp);
        }
      }
    }

    calc_mach_number();
  };

  convert_and_sum_moments();
  hasFullMoments_ = !traceOnly;

  if (useHybridPIC) {
    if (updateDt) {
      smooth_moments();
    }
    if (seedHybridPrev) {
      seed_first_hybrid_step();
    }
  }

  if (updateDt) {
    const int nLev = n_lev();
    const bool usePhysicsDt = use_physics_adaptive_dt();
    Vector<Real> uMax(nLev, 0.0);
    Vector<Real> dxMin(nLev);
    Vector<Real> dtMax(nLev, std::numeric_limits<Real>::max());

    // Only compute thermal velocity if legacy CFL is active or if this step
    // reports monitor output (physics adaptive dt computes it in Pass 1).
    const bool needThermalSpeed =
        !usePhysicsDt && ((tc->get_cfl() > 0) || doReport);

    if (needThermalSpeed) {
      if (fixedUMax >= 0) {
        std::fill(uMax.begin(), uMax.end(), fixedUMax);
        if (doReport) {
          maxUthSpecies.clear();
        }
      } else {
        const bool hasBody = use_body();
        const int nPair = nLev * nSpecies;
        // Pack filtered max, fallback max, and any-above-floor flag into a
        // single MPI reduction across all levels and species.
        Vector<Real> redMax(3 * nPair, 0.0);
        for (int iLev = 0; iLev < nLev; ++iLev) {
          const bool hasFiner = (iLev < finestLevel());
          for (int i = 0; i < nSpecies; ++i) {
            const int idx = iLev * nSpecies + i;
            Real uFallback = 0.0;
            bool hasAbove = false;
            const Real uFilt = parts[i]->calc_max_thermal_velocity(
                nodePlasma[i][iLev], true, true, parts[i]->get_vacuum(),
                &cell_status(iLev), &node_status(iLev), hasBody, hasFiner,
                &uFallback, &hasAbove);
            redMax[idx] = uFilt;
            redMax[nPair + idx] = uFallback;
            redMax[2 * nPair + idx] = hasAbove ? Real(1.0) : Real(0.0);
          }
        }
        // Reduce all levels and species in a single MPI collective.
        ParallelDescriptor::ReduceRealMax(redMax.data(), redMax.size());

        Vector<Real> uSelected(nPair, 0.0);
        for (int idx = 0; idx < nPair; ++idx) {
          uSelected[idx] = (redMax[2 * nPair + idx] > 0.0)
                               ? redMax[idx]
                               : redMax[nPair + idx];
        }

        if (doReport) {
          maxUthSpecies = uSelected;
        }

        for (int iLev = 0; iLev < nLev; ++iLev) {
          for (int i = 0; i < nSpecies; ++i) {
            const Real uSp = uSelected[iLev * nSpecies + i];
            if (doReport && !doCompact) {
              Print() << printPrefix << std::setprecision(5) << "lev " << iLev
                      << " Species " << i << ": max(uth) = " << uSp
                      << std::endl;
            }

            if (uSp > uMax[iLev]) {
              uMax[iLev] = uSp;
            }
          }
        }
      }
    }

    for (int iLev = 0; iLev < nLev; ++iLev) {
      const auto& dx = Geom(iLev).CellSize();
      dxMin[iLev] = min(AMREX_D_DECL(dx[ix_], dx[iy_], dx[iz_]));
      if (!usePhysicsDt) {
        dtMax[iLev] = (uMax[iLev] > 0.0) ? dxMin[iLev] / uMax[iLev]
                                         : std::numeric_limits<Real>::max();
      }
    }

    if (useHybridPIC && (tc->get_cfl() > 0 || isAutoSubcycle)) {
      Real dtNext = tc->get_next_dt();
      int nSubNext = nBSubcycle;
      calc_hybrid_dt_and_subcycle(dtNext, nSubNext, doReport);
      if (tc->get_cfl() > 0) {
        tc->set_next_dt(dtNext);
        if (tc->get_dt() < 0 || dtNext < tc->get_dt()) {
          tc->set_dt(dtNext);
        }
      }
      if (isAutoSubcycle) {
        nBSubcycle = nSubNext;
        nSubcycle = nSubNext;
      }
    } else if (usePhysicsDt) {
      Real dtNext = tc->get_next_dt();
      bool doImmediateCut = false;
      calc_fullpic_dt(dtNext, doImmediateCut, doReport);
      tc->set_next_dt(dtNext);
      if (tc->get_dt() < 0 || doImmediateCut) {
        tc->set_dt(dtNext);
      }
    } else if (tc->get_cfl() > 0) {
      Real dt0 = *std::min_element(dtMax.begin(), dtMax.end());
      if (dt0 == std::numeric_limits<Real>::max() && !dxMin.empty()) {
        dt0 = *std::min_element(dxMin.begin(), dxMin.end());
      }
      const Real dtTarget = tc->get_cfl() * dt0;
      const Real dtOld = tc->get_dt();
      constexpr Real dtGrowthMax = 1.10;
      const Real dt =
          (dtOld > 0.0) ? std::min(dtTarget, dtGrowthMax * dtOld) : dtTarget;
      tc->set_next_dt(dt);

      if (dtOld < 0) {
        tc->set_dt(dt);
      }
    }

    limit_fluid_dt();

    if (!usePhysicsDt) {
      maxCFL = 0.0;
      for (int iLev = 0; iLev < n_lev(); iLev++) {
        if (dtMax[iLev] > 0.0 &&
            dtMax[iLev] < std::numeric_limits<Real>::max()) {
          Real cflLev = tc->get_next_dt() / dtMax[iLev];
          if (cflLev > maxCFL)
            maxCFL = cflLev;
        }
      }
    }

    if (doReport && !doCompact) {
      Print() << printPrefix << std::setprecision(5)
              << "dt = " << tc->get_dt_si()
              << " dtNext = " << tc->get_next_dt_si();
      if (usePhysicsDt && !dtLimitingReason.empty()) {
        Print() << " (limited by: " << dtLimitingReason << ")";
      }
      Print() << std::endl;

      if (!usePhysicsDt) {
        for (int iLev = 0; iLev < n_lev(); iLev++) {
          Print() << printPrefix << std::setprecision(5) << "iLev = " << iLev
                  << " : CFL(dtNext) = " << tc->get_next_dt() / dtMax[iLev]
                  << std::endl;
        }
      }
    }
  }

  isMomentsUpdated = true;
}

//==========================================================
// Ma = u/vth
void Pic::calc_mach_number() {
  for (int iLev = 0; iLev < n_lev(); iLev++) {

    const auto& momentsMF = nodePlasma[nSpecies][iLev];
    for (MFIter mfi(momentsMF); mfi.isValid(); ++mfi) {
      const Box& box = mfi.fabbox();
      const Array4<const Real>& moments = momentsMF[mfi].array();
      const Array4<Real>& mach = mMach[iLev][mfi].array();

      const Real gamma0Loc = gamma0;
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        Real rho = moments(i, j, k, iRho_);
        if (rho <= 0) {
          mach(i, j, k) = 0;
          return;
        }

        Real u = moments(i, j, k, iUx_) / rho;
        Real v = moments(i, j, k, iUy_) / rho;
        Real w = moments(i, j, k, iUz_) / rho;
        Real uBulk = sqrt(u * u + v * v + w * w);

        Real p = (moments(i, j, k, iPxx_) + moments(i, j, k, iPyy_) +
                  moments(i, j, k, iPzz_)) /
                 3.0;
        // The density is positive here, but the pressure can be zero up to
        // round-off errors of either sign, for example in a cold plasma.
        Real vth = p > 0 ? sqrt(gamma0Loc * p / rho) : 0;

        mach(i, j, k) = uBulk / max(vth, 1e-99);
      });
    }
  }
}

//==========================================================
void Pic::calc_cost_per_cell(BalanceStrategy balanceStrategy, int cellWeight,
                             ParticleTracker* pt) {
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (balanceStrategy == BalanceStrategy::Cell) {
      grid.cell_cost()[iLev].setVal(1.0);
    } else {
      // The particles of every cell, counted directly. The node number
      // density averaged to the cells was used before; at a level boundary
      // the fine nodes carry the counts of the coarse cells (r^d times more
      // per cell with pre-splitting), so the fine blocks at the edge of a
      // refined region got 2-3 times their cost.
      grid.cell_cost()[iLev].setVal(0.0);
      for (int i = 0; i < parts.size(); i++)
        parts[i]->add_particle_count(grid.cell_cost()[iLev], iLev);
      if (!usePIC && pt)
        pt->add_particle_count(grid.cell_cost()[iLev], iLev);
    }

    for (MFIter mfi(grid.cell_cost()[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();

      const Array4<Real>& cost = grid.cell_cost()[iLev][mfi].array();
      const Array4<int const> status = cell_status(iLev)[mfi].array();

      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        if (bit::is_refined(status(i, j, k))) {
          cost(i, j, k) = 0;
        } else if (bit::is_domain_edge(status(i, j, k))) {
          // When calculating cost for each cell, the ghost cells are
          // excluded. However, ghost cells also take time to update (e.g.
          // fill boundary, launch and update boundary particles...).
          // Therefore, the cost of ghost cells is added to the cost of the
          // corresponding valid cells. The factor of 2 is just a guess.
          cost(i, j, k) *= 2;
        }

        if (balanceStrategy == BalanceStrategy::Particle ||
            balanceStrategy == BalanceStrategy::Hybrid) {
          // 1. The cells have been refined also allocated and use memory.
          // 2. It looks like these cells need calculations when
          // interpolating between levels.
          // 3. The number 10 is chosen by experience.
          cost(i, j, k) += cellWeight;
        }
      });
    }
  }
}

void Pic::advance_particles_and_sources(int pushStage) {
  particle_mover(pushStage);
  finish_particle_push();
}

//==========================================================
void Pic::finish_particle_push() {
  // Calling re_sampling after particle mover so that all the particles
  // outside the domain have been deleted.
  re_sampling();

  charge_exchange();

  // Apply chemical loss (recombination, etc.) by reducing particle
  // weights.  Must come before fill_source_particles() so that loss
  // and source are applied in the correct order within one step.
  if (source && source->use_loss_source()) {
    const bool trackRecombPe =
        useElectronPressureEq && source->use_recombination_loss();
    if (trackRecombPe) {
      centerRecombStats.resize(n_lev());
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        const auto& cs = cell_status(iLev);
        if (centerRecombStats[iLev].empty() ||
            centerRecombStats[iLev].boxArray() != cs.boxArray() ||
            centerRecombStats[iLev].DistributionMap() != cs.DistributionMap()) {
          centerRecombStats[iLev].define(cs.boxArray(), cs.DistributionMap(), 2,
                                         0);
        }
        centerRecombStats[iLev].setVal(0.0);
      }
      amrex::Gpu::streamSynchronize();
    }
    for (int i = 0; i < nSpecies; ++i) {
      parts[i]->apply_loss(source, tc->get_dt(),
                           (trackRecombPe && parts[i]->get_charge() > 0.0)
                               ? &centerRecombStats
                               : nullptr);
    }
  }

  if (source) {
    fill_source_particles();
  }

  inject_particles_for_boundary_cells();

  // Ionospheric emission shell (#IONOSPHEREEMISSION).
  inject_ionosphere_emission();

  // Inner-boundary volume plasma reservoir (#BODYRESERVOIR).
  inject_body_reservoir();

  // Inject incoming flux at physical inflow faces before the moment deposit.
  // Kept outside inject_particles_for_boundary_cells to avoid t=0
  // pre-injection.
  if (usePIC) {
    const Real dt = tc->get_dt();
    for (int i : kineticSpecies_) {
      parts[i]->inject_flux_at_inflow_faces(dt);
      if (!nodePlasma.empty() && i < static_cast<int>(nodePlasma.size()) &&
          !nodePlasma[i].empty()) {
        parts[i]->inject_flux_at_open_faces(dt, nodePlasma[i][0]);
      }
    }
  }
}

//==========================================================
void Pic::update(bool doReportIn) {
  std::string nameFunc = "Pic::update";

  if (is_grid_empty())
    return;

  if (!usePIC) {
    refresh_intrinsic_fields(tc ? tc->get_time() : 0.0);
    if (tc) {
      tc->restore_unconstrained_dt();
      tc->set_dt(tc->get_next_dt());
    }
    return;
  }

  timing_func(nameFunc);

  doReport = doReportIn;

  Real tStart = second();

  if (reportParticleQuality) {
    if (tc->get_cycle() % 20 == 0) {
      WriteParticleQualityToParaView();
    }
  }

  const Real dtFullStep = tc ? tc->get_dt() : 0.0;
  const Real tStepEnd = tc ? tc->get_time() : 0.0;
  const Real tStepStart = std::max(0.0, tStepEnd - dtFullStep);

  // Co-moving frame solver is full-PIC only.
  if (!useHybridPIC &&
      (solveFieldInCoMov || useUpwindB || (useUpwindE && cMaxE <= 0))) {
    refresh_intrinsic_fields(tStepStart);
    update_U0_E0();
  }

  if (momentFluid) {
    update_moment_fluid();
  } else if (solveEM) {
    refresh_intrinsic_fields(tStepStart);
#ifdef _MI_COUPLING_
    if (is_body_ionosphere()) {
      update_ionosphere(false);
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        apply_body_E_bc(nodeE[iLev], iLev);
      }
    }
#endif
    if (finestLevel() == 0 || use_composite_solver()) {
      // Composite solver: every particle deposits on its own level only.
      calc_mass_matrix();
    } else {
      calc_mass_matrix_amr();
    }
    refresh_intrinsic_fields(tStepStart + fsolver.theta * dtFullStep);
    update_E();
  }

  isMomentsUpdated = false;

#ifdef _MI_COUPLING_
  if (is_body_ionosphere() && (useHybridPIC || useExplicitPIC)) {
    update_ionosphere(false);
  }
#endif

  if (momentFluid) {
    // E, B, the fluids and the particles are advanced together above.
  } else if (useExplicitPIC) {
    advance_explicit_full_pic();
  } else if (solveEM) {
    advance_particles_and_sources(0);
    if (!useCurlUpwindB && projectDownEmFields && !use_composite_solver()) {
      project_down_E();
    }
    update_B();
    refresh_intrinsic_fields(tStepEnd);
  } else if (useHybridPIC) {
    if (!usePredictorCorrector) {
      refresh_intrinsic_fields(tStepStart);
      // Standard single-push hybrid path (1st-order coupled).
      if (isFirstHybridStep) {
        seed_first_hybrid_step();
      }

      advance_particles_and_sources(0);

      // Deposit the fresh ion moments (J^{n+1/2}) AFTER the particle push. The
      // previous deposit (J^{n-1/2}) is first saved into nodeHybridMomentsPrev
      // so Ohm's law can time-interpolate between the two (hstep scheme).
      save_current_moments_to_prev();
      sum_moments(false, false, false);
      smooth_moments();
      update_Pe_hybrid();
      update_B_hybrid();
      dtPrevHybrid = tc->get_dt();
      isFirstHybridStep = false;
    } else {
      refresh_intrinsic_fields(tStepStart);
      // 2nd-order Predictor-Corrector path.
      if (isFirstHybridStep) {
        seed_first_hybrid_step();
      }

      // 1. Backup base particle state at t^n
      for (int i : kineticSpecies_) {
        parts[i]->backup_particle_state();
      }

      // 2. Backup base fields B^n, E^n, and Pe^n
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        MultiFab::Copy(centerBstar[iLev], centerB[iLev], 0, 0, nDim3,
                       get_n_ghost());
        MultiFab::Copy(nodeEth[iLev], nodeE[iLev], 0, 0, nDim3, get_n_ghost());
        if (useElectronPressureEq && peStateInitialized_) {
          MultiFab::Copy(centerPeStateStar[iLev], centerPeState[iLev], 0, 0,
                         nPeComps_, get_n_ghost());
        }
      }

      // 3. Predictor push using (E^n, B^n) [pushStage = 1]
      advance_particles_and_sources(1);

      // 4. Deposit trial moments & advance trial field to t^(n+1)
      save_current_moments_to_prev();
      sum_moments(false, false, false);
      smooth_moments();
      update_Pe_hybrid();
      update_B_hybrid();

      // 5. Construct time-centered fields at t^(n+1/2):
      //    nodeE = 0.5 * (E^n + E*^(n+1))
      //    nodeB = 0.5 * (B^n + B*^(n+1))
      refresh_intrinsic_fields(tStepStart + 0.5 * dtFullStep);
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        MultiFab::LinComb(nodeE[iLev], 0.5, nodeE[iLev], 0, 0.5, nodeEth[iLev],
                          0, 0, nDim3, get_n_ghost());
        MultiFab::LinComb(centerBstage[iLev], 0.5, centerB[iLev], 0, 0.5,
                          centerBstar[iLev], 0, 0, nDim3, get_n_ghost());
        average_center_to_node(centerBstage[iLev], nodeB[iLev]);
        nodeB[iLev].FillBoundary(Geom(iLev).periodicity());
        if (iLev == 0) {
          apply_field_bc(node_status(iLev), nodeB[iLev], 0, 3, &Pic::get_node_B,
                         iLev, true, 0.0);
        }
      }

      // 6. Restore base particle state at t^n
      for (int i : kineticSpecies_) {
        parts[i]->restore_particle_state();
      }

      // 7. Corrector push using time-centered fields (nodeE, nodeB) [pushStage
      // = 2]
      advance_particles_and_sources(2);

      // 8. Restore B^n (and Pe^n) and advance to final B^(n+1) using accepted
      // moments
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        MultiFab::Copy(centerB[iLev], centerBstar[iLev], 0, 0, nDim3,
                       get_n_ghost());
        if (useElectronPressureEq && peStateInitialized_) {
          MultiFab::Copy(centerPeState[iLev], centerPeStateStar[iLev], 0, 0,
                         nPeComps_, get_n_ghost());
        }
      }
      sum_moments(false, false, false);
      smooth_moments();
      update_Pe_hybrid();
      update_B_hybrid();
      dtPrevHybrid = tc->get_dt();
      isFirstHybridStep = false;
    }
  } else {
    // Pure particle tracking (PT component or static-field particle runs).
    refresh_intrinsic_fields(tStepStart + 0.5 * dtFullStep);
    advance_particles_and_sources(0);
    refresh_intrinsic_fields(tStepEnd);
  }

  if ((solveEM || useExplicitPIC) && use_divE_correction()) {
    if (finestLevel() == 0) {
      divE_correction();
    } else if (useSingleSolveDivE) {
      single_solve_divE_correction();
    } else {
      amr_divE_correction();
    }
  }

#ifdef _PT_COMPONENT_
  const Real dtStep = tc->get_dt();
#endif
  const Real dtStepSI = tc->get_dt_si();
  lastFullPicStepDt = tc->get_dt();
  wasStepDtTruncated = tc->is_dt_limited() || swmfDtClamped_;
  swmfDtClamped_ = false;
  tc->restore_unconstrained_dt();

#ifdef _PC_COMPONENT_
  if (useHybridPIC) {
    // For hybrid PIC, accepted moments were already deposited and smoothed in
    // advance_hybrid(). We update hybrid dt and subcycle directly without a
    // redundant sum_moments() particle pass that would overwrite smoothed
    // moments.
    if (tc->get_cfl() > 0 || isAutoSubcycle) {
      Real dtNext = tc->get_next_dt();
      int nSubNext = nBSubcycle;
      calc_hybrid_dt_and_subcycle(dtNext, nSubNext, doReport);
      if (tc->get_cfl() > 0) {
        tc->set_next_dt(dtNext);
        tc->set_dt(dtNext);
      }
      if (isAutoSubcycle) {
        nBSubcycle = nSubNext;
        nSubcycle = nSubNext;
      }
    } else if (doReport) {
      if (fixedUMax >= 0) {
        maxUthSpecies.clear();
      } else {
        const int nLev = n_lev();
        const bool hasBody = use_body();
        const int nPair = nLev * nSpecies;
        Vector<Real> redMax(3 * nPair, 0.0);
        for (int iLev = 0; iLev < nLev; ++iLev) {
          const bool hasFiner = (iLev < finestLevel());
          for (int i = 0; i < nSpecies; ++i) {
            const int idx = iLev * nSpecies + i;
            Real uFallback = 0.0;
            bool hasAbove = false;
            const Real uFilt = parts[i]->calc_max_thermal_velocity(
                nodePlasma[i][iLev], true, false, parts[i]->get_vacuum(),
                &cell_status(iLev), &node_status(iLev), hasBody, hasFiner,
                &uFallback, &hasAbove);
            redMax[idx] = uFilt;
            redMax[nPair + idx] = uFallback;
            redMax[2 * nPair + idx] = hasAbove ? Real(1.0) : Real(0.0);
          }
        }
        ParallelDescriptor::ReduceRealMax(redMax.data(), redMax.size());
        maxUthSpecies.assign(nPair, 0.0);
        for (int idx = 0; idx < nPair; ++idx) {
          maxUthSpecies[idx] = (redMax[2 * nPair + idx] > 0.0)
                                   ? redMax[idx]
                                   : redMax[nPair + idx];
        }
        if (!doCompact) {
          for (int iLev = 0; iLev < nLev; ++iLev) {
            for (int i = 0; i < nSpecies; ++i) {
              Print() << printPrefix << std::setprecision(5) << "lev " << iLev
                      << " Species " << i
                      << ": max(uth) = " << maxUthSpecies[iLev * nSpecies + i]
                      << std::endl;
            }
          }
        }
      }
    }
  } else {
    tc->set_dt(tc->get_next_dt());
    //  For PT simulations, moments are only useful for output. So, there is no
    //  need to call sum_moments() for every step.
    sum_moments(true);
  }
#endif

#ifdef _PT_COMPONENT_
  if (maxExchangeRatio > maxExchangeRatioLimit) {
    Real dtNew = dtStep * maxExchangeRatioLimit / maxExchangeRatio;
    tc->set_dt(dtNew);
    tc->set_next_dt(dtNew);
    Print() << printPrefix << " maxExchangeRatio = " << maxExchangeRatio
            << " maxExchangeRatioLimit = " << maxExchangeRatioLimit
            << " dt is reduced to " << tc->get_dt_si() << std::endl;
  } else {
    if (dtStep < tc->get_dt_max()) {
      // Increase dt if allowed.
      Real dtnow = dtStep;
      Real dtNew = min(dtnow * maxExchangeRatioLimit / maxExchangeRatio,
                       tc->get_dt_max());

      if (dtNew > dtnow * (1 + 1e-6)) {
        tc->set_dt(dtNew);
        tc->set_next_dt(dtNew);
        Print() << printPrefix << " maxExchangeRatio = " << maxExchangeRatio
                << " maxExchangeRatioLimit = " << maxExchangeRatioLimit
                << " dt is increased to " << tc->get_dt_si() << std::endl;
      }
    }
  }
#endif

  if (doReport) {
    Real tEnd = second();
    Real nPoint = active_region_ref().d_numPts();
    int nProc = ParallelDescriptor::NProcs();
    // The unit of the speed is (cell per processor per second)
    Real speed = nPoint / nProc / (tEnd - tStart);

    // speedNorm is a value obtained from tests.
    Real speedNorm = 1000;
    Real normSpeed = speed / speedNorm;

    if (doCompact) {
      Print p;
      p << "==== " << printPrefix << "Cycle " << tc->get_cycle()
        << " | t = " << std::setprecision(6) << tc->get_time_si()
        << " (s) | dt = " << std::setprecision(5) << dtStepSI << " (s)";
      if (maxCFL > 0.0) {
        p << " | CFL = " << std::setprecision(4) << maxCFL;
        if (use_physics_adaptive_dt() && !dtLimitingReason.empty()) {
          p << " (" << dtLimitingReason << ")";
        }
      }
      if (!maxUthSpecies.empty() &&
          static_cast<int>(maxUthSpecies.size()) == n_lev() * nSpecies) {
        p << " | max(uth) = " << std::setprecision(5);
        const int nLev = n_lev();
        for (int iLev = 0; iLev < nLev; ++iLev) {
          if (nLev > 1) {
            if (iLev > 0)
              p << " ";
            p << "L" << iLev << ":";
          }
          p << "[";
          for (int i = 0; i < nSpecies; ++i) {
            if (i > 0)
              p << ", ";
            p << maxUthSpecies[iLev * nSpecies + i];
          }
          p << "]";
        }
      }
      p << " | Speed = " << std::setprecision(2) << std::fixed << normSpeed
        << " ====" << std::defaultfloat << std::endl;
    } else {
      Print() << printPrefix
              << "Normalized PIC simulation speed = " << normSpeed
              << " (performance is good if the value >> 1 and bad if <<1 )"
              << std::endl;
    }
  }

  // Periodic load balance report at dnReportLB interval (default: 100 steps)
  bool doReportLB = (dnReportLB > 0 && tc->get_cycle() % dnReportLB == 0);
  if (doReportLB) {
    report_load_balance();
  }

  if (dnMemory > 0 && tc->get_cycle() % dnMemory == 0) {
    Print() << printPrefix << "Load balance before freeing memory:\n";
    report_load_balance();
    Print() << printPrefix << "Freeing memory...\n";
    free_memory();
    Print() << printPrefix << "Load balance after freeing memory:\n";
    report_load_balance();
  }
}

//==========================================================
void Pic::free_memory() {
  std::string nameFunc = "Pic::free_memory";
  timing_func(nameFunc);

  if (auto* p = dynamic_cast<amrex::CArena*>(amrex::The_Arena())) {
    p->freeUnused();
  }
  if (auto* p = dynamic_cast<amrex::CArena*>(amrex::The_Pinned_Arena())) {
    p->freeUnused();
  }

  amrex::FabArrayBase::flushTileArrayCache();

  amrex::Arena::PrintUsage();

  for (int i = 0; i < parts.size(); ++i) {
    parts[i]->release_particle_backup();
    amrex::Print() << "[Particles " << i << " Before ShrinkToFit]: ";
    parts[i]->PrintCapacity();
    parts[i]->ShrinkToFit();
    amrex::Print() << "[Particles " << i << " After ShrinkToFit]: ";
    parts[i]->PrintCapacity();
  }

#if defined(__linux__)
  // Force glibc to return free pages on the heap to the OS.
  // This is necessary because glibc often holds onto freed blocks internally.
  malloc_trim(0);
#endif
}

//==========================================================
void Pic::update_U0_E0() {
  std::string nameFunc = "Pic::update_U0_E0";
  timing_func(nameFunc);

  // Full-PIC only: eBg/uBg and nodePlasma are not allocated for hybrid.
  if (useHybridPIC)
    return;

  auto fill_uBg_domain_bny = [&](int iLev) {
    std::optional<HostStaging<FArrayBox> > fluidStage;
    if (fi && fi->is_node_fluid_ready() && !fi->get_node_fluid(iLev).empty()) {
      fluidStage.emplace(fi->get_node_fluid(iLev), false);
    }
    HostFabCache statusCache;
    for (MFIter mfi(uBg[iLev]); mfi.isValid(); ++mfi) {
      const Array4<const int> status =
          statusCache.array(node_status(iLev), mfi);

      // Fill physical outer-domain boundary ghost nodes after coarse-fine
      // interpolation so shared boundary bits retain the domain BC value.
      host_fill_fab(
          uBg[iLev], mfi, mfi.fabbox(),
          [&](MFIter&, int i, int j, int k, const Array4<Real>& arrU) {
            IntVect ijk = { AMREX_D_DECL(i, j, k) };
            if (bit::is_domain_boundary(status(ijk))) {
              const int iFluid = 0;
              for (int iDir = 0; iDir < nDim3; iDir++) {
                arrU(i, j, k, iDir) =
                    get_node_fluid_u(mfi, ijk, iDir, iLev, iFluid);
              }
            }
          });
    }
    uBg[iLev].FillBoundary(Geom(iLev).periodicity());
  };

  auto fill_uBg_bny = [&](int iLev) {
    if (iLev > 0) {
      fill_fine_lev_bny_from_coarse(
          uBg[iLev - 1], uBg[iLev], 0, nDim3, refRatio(iLev - 1),
          Geom(iLev - 1), Geom(iLev), node_status(iLev), node_bilinear_interp);
      uBg[iLev].FillBoundary(Geom(iLev).periodicity());
    }
    fill_uBg_domain_bny(iLev);
  };

  auto fill_eBg_domain_bny = [&](int iLev) {
    const bool hasB0 = use_intrinsic_B() && !nodeB0[iLev].empty();
    std::optional<HostStaging<FArrayBox> > fluidStage;
    if (fi && fi->is_node_fluid_ready() && !fi->get_node_fluid(iLev).empty()) {
      fluidStage.emplace(fi->get_node_fluid(iLev), false);
    }
    HostFabCache cache;
    for (MFIter mfi(eBg[iLev]); mfi.isValid(); ++mfi) {
      const Array4<const Real> arrU = cache.array(uBg[iLev], mfi);
      const Array4<const Real> arrB0 =
          hasB0 ? cache.array(nodeB0[iLev], mfi) : Array4<const Real>();
      const Array4<const int> status = cache.array(node_status(iLev), mfi);

      // Match -uBg x (B1 + B0) at physical outer-domain ghost nodes.
      host_fill_fab(
          eBg[iLev], mfi, mfi.fabbox(),
          [&](MFIter&, int i, int j, int k, const Array4<Real>& arrE) {
            IntVect ijk = { AMREX_D_DECL(i, j, k) };
            if (bit::is_domain_boundary(status(ijk))) {
              Real ex = get_node_E(mfi, ijk, ix_, iLev);
              Real ey = get_node_E(mfi, ijk, iy_, iLev);
              Real ez = get_node_E(mfi, ijk, iz_, iLev);
              if (hasB0) {
                const Real b0x = arrB0(i, j, k, ix_);
                const Real b0y = arrB0(i, j, k, iy_);
                const Real b0z = arrB0(i, j, k, iz_);
                const Real ux = arrU(i, j, k, ix_);
                const Real uy = arrU(i, j, k, iy_);
                const Real uz = arrU(i, j, k, iz_);
                ex += -uy * b0z + uz * b0y;
                ey += -uz * b0x + ux * b0z;
                ez += -ux * b0y + uy * b0x;
              }
              arrE(i, j, k, ix_) = ex;
              arrE(i, j, k, iy_) = ey;
              arrE(i, j, k, iz_) = ez;
            }
          });
    }
    eBg[iLev].FillBoundary(Geom(iLev).periodicity());
  };

  auto restrict_covered = [&](Vector<MultiFab>& mf,
                              const std::function<void(int)>& fillDomainBny) {
    for (int iLev = finestLevel(); iLev >= 1; --iLev) {
      mf[iLev].OverrideSync(Geom(iLev).periodicity());
      mf[iLev].FillBoundary(Geom(iLev).periodicity());

      MultiFab& crse = mf[iLev - 1];
      MultiFab crseOfFine(
          coarsen_box_array(mf[iLev].boxArray(), refRatio(iLev - 1)),
          mf[iLev].DistributionMap(), nDim3, 0);
      average_down_nodal(mf[iLev], crseOfFine, refRatio(iLev - 1), 0, true);

      MultiFab fromFine(crse.boxArray(), crse.DistributionMap(), nDim3, 0);
      fromFine.setVal(0.0);
      fromFine.ParallelCopy(crseOfFine, 0, 0, nDim3, IntVect(0), IntVect(0),
                            Geom(iLev - 1).periodicity());

      for (MFIter mfi(crse); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const Array4<Real>& cArr = crse[mfi].array();
        const Array4<const Real>& fArr = fromFine[mfi].const_array();
        const Array4<const int>& nStat =
            node_status(iLev - 1)[mfi].const_array();
        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (bit::is_refined(nStat(i, j, k))) {
            for (int c = 0; c < nDim3; ++c) {
              cArr(i, j, k, c) = fArr(i, j, k, c);
            }
          }
        });
      }

      crse.OverrideSync(Geom(iLev - 1).periodicity());
      fillDomainBny(iLev - 1);
    }
  };

  auto sync_fine_from_coarse = [&](Vector<MultiFab>& mf, auto&& fillDomainBny) {
    for (int iLev = 1; iLev <= finestLevel(); ++iLev) {
      fill_fine_lev_edge_from_coarse(
          mf[iLev - 1], mf[iLev], 0, nDim3, refRatio(iLev - 1), Geom(iLev - 1),
          Geom(iLev), node_status(iLev), node_bilinear_interp);
      fill_fine_lev_bny_from_coarse(
          mf[iLev - 1], mf[iLev], 0, nDim3, refRatio(iLev - 1), Geom(iLev - 1),
          Geom(iLev), node_status(iLev), node_bilinear_interp);
      mf[iLev].OverrideSync(Geom(iLev).periodicity());
      fillDomainBny(iLev);
    }
  };

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    uBg[iLev].setVal(0.0);
    eBg[iLev].setVal(0.0);
    for (MFIter mfi(uBg[iLev]); mfi.isValid(); ++mfi) {
      const Array4<Real>& arrU = uBg[iLev][mfi].array();
      const Array4<const Real>& arrMoments =
          nodePlasma[nSpecies][iLev][mfi].array();

      // Fill in the physical nodes
      ParallelFor(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const Real rho = arrMoments(i, j, k, iRho_);
            if (rho > 0) {
              const Real invRho = 1. / rho;
              for (int iu = iUx_; iu <= iUz_; iu++)
                arrU(i, j, k, iu - iUx_) = arrMoments(i, j, k, iu) * invRho;
            }
          });
    }
  }

  // Pre-fill covered coarse nodes before smoothing so multi-pass smoothing
  // never diffuses artificial zeros outward across coarse-fine interfaces.
  if (finestLevel() > 0) {
    restrict_covered(uBg, fill_uBg_domain_bny);
  }

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    fill_uBg_bny(iLev);
    for (int i = 0; i < nSmoothBackGroundU; ++i) {
      if (i > 0) {
        fill_uBg_bny(iLev);
      }
      smooth_multifab(uBg[iLev], iLev, i % 2 + 1);
    }
  }

  if (finestLevel() > 0) {
    restrict_covered(uBg, fill_uBg_domain_bny);
    sync_fine_from_coarse(uBg, fill_uBg_domain_bny);
  } else {
    fill_uBg_domain_bny(0);
  }

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const bool hasB0 = use_intrinsic_B() && !nodeB0[iLev].empty();
    for (MFIter mfi(uBg[iLev]); mfi.isValid(); ++mfi) {
      const Array4<Real>& arrU = uBg[iLev][mfi].array();
      const Array4<Real>& arrE = eBg[iLev][mfi].array();
      const Array4<Real>& arrB = nodeB[iLev][mfi].array();
      const Array4<const Real> arrB0 =
          hasB0 ? nodeB0[iLev][mfi].const_array() : Array4<const Real>();

      // Fill in the physical nodes using total B = B1 + B0 to match
      // ParticlesMassMatrix co-moving frame transformation.
      ParallelFor(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const Real bx =
                arrB(i, j, k, ix_) + (hasB0 ? arrB0(i, j, k, ix_) : 0.0);
            const Real by =
                arrB(i, j, k, iy_) + (hasB0 ? arrB0(i, j, k, iy_) : 0.0);
            const Real bz =
                arrB(i, j, k, iz_) + (hasB0 ? arrB0(i, j, k, iz_) : 0.0);

            const Real& ux = arrU(i, j, k, ix_);
            const Real& uy = arrU(i, j, k, iy_);
            const Real& uz = arrU(i, j, k, iz_);

            arrE(i, j, k, ix_) = -uy * bz + uz * by;
            arrE(i, j, k, iy_) = -uz * bx + ux * bz;
            arrE(i, j, k, iz_) = -ux * by + uy * bx;
          });
    }
  }

  if (finestLevel() > 0) {
    restrict_covered(eBg, fill_eBg_domain_bny);
    // Only fill coarse-fine ghost nodes (not interface midpoints) so fine
    // interface midpoints retain exact -uBg x (B1 + B0).
    for (int iLev = 1; iLev <= finestLevel(); ++iLev) {
      fill_fine_lev_bny_from_coarse(
          eBg[iLev - 1], eBg[iLev], 0, nDim3, refRatio(iLev - 1),
          Geom(iLev - 1), Geom(iLev), node_status(iLev), node_bilinear_interp);
      eBg[iLev].OverrideSync(Geom(iLev).periodicity());
      fill_eBg_domain_bny(iLev);
    }
  } else {
    fill_eBg_domain_bny(0);
  }
}

//==========================================================
void Pic::report_load_balance(bool doReportSummary, bool doReportDetail) {
  // This function report the min, max, and average of the local memory usage,
  // blocks, cells and particles among all the MPIs.
  if (!doReportSummary && !doReportDetail)
    return;

  std::string nameFunc = "Pic::monitor";
  timing_func(nameFunc);

  int iNBlk_ = 0, iNCell_ = 1, iNParts_ = 2, iMem_ = 3 * (n_lev() + 1),
      nLocal = iMem_ + 1;

  Vector<float> localInfo(nLocal, 0);

  int nProc = ParallelDescriptor::NProcs();

  Vector<int> rc(nProc, nLocal), disp(nProc, 0);
  for (int i = 0; i < nProc; ++i) {
    disp[i] = i * nLocal;
  }

  localInfo[iMem_] = (float)read_mem_usage();

  const int iBt = n_lev() * 3 + iNBlk_;
  const int iCt = n_lev() * 3 + iNCell_;
  const int iPt = n_lev() * 3 + iNParts_;
  localInfo[iBt] = 0;
  localInfo[iCt] = 0;
  localInfo[iPt] = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const int iB = iLev * 3 + iNBlk_;
    const int iC = iLev * 3 + iNCell_;
    const int iP = iLev * 3 + iNParts_;

    localInfo[iB] = (float)centerB[iLev].local_size();
    localInfo[iC] = (float)get_local_node_or_cell_number(centerB[iLev]);

    localInfo[iP] = 0;
    for (auto& part : parts) {
      localInfo[iP] += (float)part->NumberOfParticlesAtLevel(iLev, false, true);
    }

    localInfo[iBt] += localInfo[iB];
    localInfo[iCt] += localInfo[iC];
    localInfo[iPt] += localInfo[iP];
  }

  Vector<float> globalInfo;
  if (ParallelDescriptor::IOProcessor()) {
    globalInfo.resize(nLocal * nProc);
  }

  int iop = ParallelDescriptor::IOProcessorNumber();
  ParallelDescriptor::Gatherv(localInfo.dataPtr(), nLocal, globalInfo.data(),
                              rc, disp, iop);

  if (ParallelDescriptor::IOProcessor()) {

    if (doReportSummary) {

      Vector<float> maxVal(nLocal, 0);
      Vector<float> minVal(nLocal, 1e10);
      Vector<float> avgVal(nLocal, 0);
      Vector<int> maxLoc(nLocal, 0);

      for (int iProc = 0; iProc < nProc; iProc++)
        for (int iType = 0; iType < nLocal; iType++) {
          const float val = globalInfo[disp[iProc] + iType];
          if (val > maxVal[iType]) {
            maxVal[iType] = val;
            maxLoc[iType] = iProc;
          }

          if (val < minVal[iType])
            minVal[iType] = val;

          avgVal[iType] += val;
        }

      for (int iType = 0; iType < nLocal; iType++) {
        avgVal[iType] /= nProc;
      }

      printf("\n===============================Load balance "
             "report=============================\n");
      printf("|     Value          |      Min      |     Avg      |      Max "
             "    "
             "|where(max)|\n");

      Vector<std::string> varType = {
        "|Blocks # of",
        "|Cells  # of",
        "|Parts  # of",
        "|Memory(MB)          |",
      };

      for (int iLev = 0; iLev <= n_lev(); iLev++) {
        for (int i = iNBlk_; i <= iNParts_; ++i) {
          int idx = iLev * 3 + i;
          if (iLev < n_lev()) {
            printf("%s lev  %d %s %13.1f |%13.1f |%13.1f | %9d|\n",
                   varType[i].c_str(), iLev, " |", minVal[idx], avgVal[idx],
                   maxVal[idx], maxLoc[idx]);
          } else {
            printf("%s all levs| %13.1f |%13.1f |%13.1f | %9d|\n",
                   varType[i].c_str(), minVal[idx], avgVal[idx], maxVal[idx],
                   maxLoc[idx]);
          }
        }
        printf(
            "----------------------------------------------------------------"
            "---------------\n");
      }
      printf("%s %13.1f |%13.1f |%13.1f | %9d|\n", varType[3].c_str(),
             minVal[iMem_], avgVal[iMem_], maxVal[iMem_], maxLoc[iMem_]);

      printf("================================================================"
             "===============\n\n");
    }

    if (doReportDetail) {
      printf("\n");
      printf("=======================Work load of each MPI "
             "rank====================");
      for (int iLev = 1; iLev <= n_lev(); iLev++) {
        printf("=============================================");
      }
      printf("\n");

      printf("rank    |   Memory(MB) ");
      for (int iLev = 0; iLev < n_lev(); iLev++) {
        printf("| Blocks lev %d |  Cells lev %d |  Parts lev %d ", iLev, iLev,
               iLev);
      }
      printf("| Blocks all   |  Cells all   |  Parts all   |\n");

      for (int rank = 0; rank < nProc; rank++) {
        float* info = globalInfo.data() + rank * nLocal;
        printf("%6d  |%13.1f ", rank, info[iMem_]);
        for (int iLev = 0; iLev <= n_lev(); iLev++) {
          printf("|%13.1f |%13.1f |%13.1f ", info[iLev * 3 + iNBlk_],
                 info[iLev * 3 + iNCell_], info[iLev * 3 + iNParts_]);
        }
        printf("|\n");
      }

      printf("================================================================="
             "====");
      for (int iLev = 1; iLev <= n_lev(); iLev++) {
        printf("=============================================");
      }
      printf("\n\n");
    }
  }
}

void Pic::charge_exchange() {
  timing_func("Pic::charge_exchange");

  if (!stateOH || !sourcePT2OH || !source)
    return;

  if (!kineticSource)
    source->set_node_fluid_to_zero();

  bool doSelectRegion = false;
#ifdef _PT_COMPONENT_
  doSelectRegion = (nSpecies == 4);
#endif

  maxExchangeRatio = 0;
  for (int i = 0; i < nSpecies; ++i) {
    Real rate = 0;
    parts[i]->charge_exchange(tc->get_dt(), stateOH, sourcePT2OH, source,
                              kineticSource, sourceParts, doSelectRegion,
                              product(nSourcePPC), rate);
    if (rate > maxExchangeRatio)
      maxExchangeRatio = rate;
  }

  if (kineticSource) {
    for (int i = 0; i < nSpecies; ++i) {
      parts[i]->add_source_particles(sourceParts[i], nSourcePPC,
                                     adaptiveSourcePPC);
      sourceParts[i]->clearParticles();
    }

  } else {
    // 'source' is applied to generate new particles every step, so
    // sum_boundary() is called here to correct boundary nodes. Boundary nodes
    // of 'sourcePT2OH' should be corrected just before PT->OH coupling,
    // instead of here.
    source->sum_boundary();

#ifdef _PT_COMPONENT_
    bool doRegionSplit = (nSpecies == 4);
    if (doRegionSplit) {
      source->sum_to_single_source();
    }
#endif

    source->convert_moment_to_velocity(true, false);
  }
}

//==========================================================
void Pic::init_regional_fields() {
  if (!useHybridPIC || (!hasRegionalResistivity_ && !hasRegionalHyper_))
    return;
  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    init_regional_fields(iLev);
  }
}

//==========================================================
void Pic::init_regional_fields(int iLev) {
  if (!useHybridPIC || (!hasRegionalResistivity_ && !hasRegionalHyper_))
    return;
  fill_regional_resistivity_field(iLev);
  fill_regional_hyper_field(iLev);
}

//==========================================================
void Pic::fill_regional_resistivity_field(int iLev) {
  if (!hasRegionalResistivity_ || nodeEtaRegional.empty() ||
      !nodeEtaRegional[iLev].isDefined())
    return;

  nodeEtaRegional[iLev].setVal(0.0);
  const auto dx = Geom(iLev).CellSizeArray();
  const auto probLo = Geom(iLev).ProbLoArray();

  for (const auto& cfg : regionalResistivityConfigs) {
    if (cfg.etaCode <= 0.0)
      continue;
    Regions reg(regionShapes, cfg.regionStr);

    for (MFIter mfi(nodeEtaRegional[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.growntilebox();
      host_fill_fab(nodeEtaRegional[iLev], mfi, box,
                    [&](MFIter&, int i, int j, int k, const Array4<Real>& arr) {
                      Real xyz[nDim];
                      xyz[0] = probLo[0] + i * dx[0];
                      xyz[1] = probLo[1] + j * dx[1];
#if (AMREX_SPACEDIM > 2)
                      xyz[2] = probLo[2] + k * dx[2];
#endif
                      if (reg.is_inside(xyz)) {
                        arr(i, j, k) = amrex::max(arr(i, j, k), cfg.etaCode);
                      }
                    });
    }
  }
  nodeEtaRegional[iLev].FillBoundary(Geom(iLev).periodicity());
}

//==========================================================
void Pic::fill_regional_hyper_field(int iLev) {
  if (!hasRegionalHyper_ || nodeEtaHyperRegional.empty() ||
      !nodeEtaHyperRegional[iLev].isDefined())
    return;

  nodeEtaHyperRegional[iLev].setVal(0.0);
  const auto dx = Geom(iLev).CellSizeArray();
  const auto probLo = Geom(iLev).ProbLoArray();

  for (const auto& cfg : regionalHyperResistivityConfigs) {
    const Real etaVal =
        (iLev < static_cast<int>(cfg.etaLev.size())) ? cfg.etaLev[iLev] : 0.0;
    if (etaVal <= 0.0)
      continue;
    Regions reg(regionShapes, cfg.regionStr);

    for (MFIter mfi(nodeEtaHyperRegional[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.growntilebox();
      host_fill_fab(nodeEtaHyperRegional[iLev], mfi, box,
                    [&](MFIter&, int i, int j, int k, const Array4<Real>& arr) {
                      Real xyz[nDim];
                      xyz[0] = probLo[0] + i * dx[0];
                      xyz[1] = probLo[1] + j * dx[1];
#if (AMREX_SPACEDIM > 2)
                      xyz[2] = probLo[2] + k * dx[2];
#endif
                      if (reg.is_inside(xyz)) {
                        arr(i, j, k) = amrex::max(arr(i, j, k), etaVal);
                      }
                    });
    }
  }
  nodeEtaHyperRegional[iLev].FillBoundary(Geom(iLev).periodicity());
}

//==========================================================
void Pic::update_regional_hyper_grid_mode(Real dt) {
  if (!useHybridPIC || !hasRegionalHyper_ || dt <= 0.0)
    return;

  bool changed = false;
  const int iFinest = n_lev() - 1;
  const auto dxFine = Geom(iFinest).CellSizeArray();
  Real dxMinFine = dxFine[0];
  for (int d = 1; d < nDim; ++d)
    dxMinFine = amrex::min(dxMinFine, dxFine[d]);

  for (auto& cfg : regionalHyperResistivityConfigs) {
    if (cfg.mode == "grid" && cfg.ch > 0.0) {
      const Real etaHyper = fourPI * cfg.ch * std::pow(dxMinFine, 4) / dt;
      if (cfg.etaLev.size() != static_cast<amrex::Long>(n_lev_max()) ||
          std::abs(cfg.etaLev[0] - etaHyper) > 1e-14 * etaHyper) {
        cfg.etaLev.assign(n_lev_max(), etaHyper);
        changed = true;
      }
    }
  }

  if (changed) {
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      fill_regional_hyper_field(iLev);
    }
  }
}

//==========================================================
// Warn when #PRESPLITTING refinement leaves too narrow a coarse buffer next
// to a ParticleBC::inflow boundary or between nested AMR levels.
void Pic::warn_target_ppc_clearance(int npresplitcells) {
  if (!ParallelDescriptor::IOProcessor() || !pInfo.doPreSplitting ||
      finestLevel() < 1 || npresplitcells < 0) {
    return;
  }

  // With #DIVE active, div(E) skips one additional boundary/edge layer inside
  // the inflow face beyond the #PRESPLITTING stencil (npresplitcells + 2 L0
  // cells vs. npresplitcells + 1 without #DIVE).
  const int minInflowClearance =
      npresplitcells + (use_divE_correction() ? 2 : 1);
  const BoxArray& ba1 = boxArray(1);
  if (!ba1.empty()) {
    const Box domain0 = Geom(0).Domain();
    BoxArray ba1Coarsened = ba1;
    ba1Coarsened.coarsen(refRatio(0));

    static const char* const dimNames[3] = { "x", "y", "z" };
    const int nSpeciesBC = static_cast<int>(pInfo.pBCs.size());

    for (int d = 0; d < nDim; ++d) {
      for (int side = 0; side < 2; ++side) {
        bool hasInflowFace = false;
        for (int iS = 0; iS < nSpeciesBC; ++iS) {
          const int bc =
              (side == 0) ? pInfo.pBCs[iS].lo[d] : pInfo.pBCs[iS].hi[d];
          if (bc == ParticleBC::inflow) {
            hasInflowFace = true;
            break;
          }
        }
        if (!hasInflowFace)
          continue;

        int minGap = (side == 0)
                         ? (ba1Coarsened[0].smallEnd(d) - domain0.smallEnd(d))
                         : (domain0.bigEnd(d) - ba1Coarsened[0].bigEnd(d));
        for (int i = 1; i < ba1Coarsened.size(); ++i) {
          const int gap =
              (side == 0) ? (ba1Coarsened[i].smallEnd(d) - domain0.smallEnd(d))
                          : (domain0.bigEnd(d) - ba1Coarsened[i].bigEnd(d));
          minGap = amrex::min(minGap, gap);
        }

        if (minGap < minInflowClearance) {
          Print() << printPrefix
                  << " WARNING [Pic::SetTargetPPC]: L1 refinement is only "
                  << minGap << " L0 cell(s) from the inflow face ("
                  << dimNames[d] << (side == 0 ? "-" : "+")
                  << "), below the recommended minimum of "
                  << minInflowClearance << " L0 cells (" << npresplitcells
                  << " presplit"
                  << (use_divE_correction() ? " + 2 div(E)/boundary"
                                            : " + 1 boundary")
                  << ") for #PRESPLITTING.\n";
        }
      }
    }
  }

  for (int iLev = 1; iLev <= finestLevel() - 1; ++iLev) {
    const Box domainLev = Geom(iLev).Domain();
    BoxArray baNextCoarsened = boxArray(iLev + 1);
    if (baNextCoarsened.empty())
      continue;
    baNextCoarsened.coarsen(refRatio(iLev));

    bool missingBuffer = false;
    for (int i = 0; i < baNextCoarsened.size(); ++i) {
      Box grown = baNextCoarsened[i];
      grown.grow(npresplitcells);
      grown &= domainLev;
      if (!boxArray(iLev).contains(grown)) {
        missingBuffer = true;
        break;
      }
    }

    if (missingBuffer) {
      Print() << printPrefix << " WARNING [Pic::SetTargetPPC]: L" << (iLev + 1)
              << " refinement is closer than " << npresplitcells << " L" << iLev
              << " cell(s) to the L" << iLev
              << " boundary; #PRESPLITTING buffer is truncated at the L" << iLev
              << "/L" << (iLev - 1) << " boundary.\n";
    }
  }
}
