#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <AMReX_MultiFabUtil.H>

#include "GridUtility.h"
#include "ParticlePusher.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;

namespace {
// MUSCL limiter name -> the limType of the hybrid reconstructions; -1 if
// unknown.
int limiter_type(const std::string& name) {
  if (name == "upwind1")
    return 0;
  if (name == "minmod")
    return 1;
  if (name == "vanleer")
    return 2;
  if (name == "mc")
    return 3;
  return -1;
}

bool read_optional_real_strict(ReadParam& param, const char* label, Real& var) {
  std::string raw;
  if (!param.read_optional(label, raw))
    return false;
  char* endPtr = nullptr;
  const double parsed = std::strtod(raw.c_str(), &endPtr);
  if (endPtr == raw.c_str() || *endPtr != '\0' || !std::isfinite(parsed)) {
    Abort(std::string("Error: #CRUSTALFIELD invalid real value '") + raw +
          "' for '" + label + "'.");
  }
  var = static_cast<Real>(parsed);
  return true;
}
} // namespace

//==========================================================
void Pic::read_param(const std::string& command, ReadParam& param) {

  if (command == "#PIC") {
    param.read_var("usePIC", usePIC);
  } else if (command == "#PARTMODE") {
    std::string s;
    param.read_var("partMode", s);
    if (s == "SEP")
      pMode = PartMode::SEP;
    else if (s == "PIC")
      pMode = PartMode::PIC;
    else
      Abort("Error: wrong input for partMode.");
  } else if (command == "#PARTICLEPUSHER") {
    std::string sPusher;
    param.read_var("pusherType", sPusher);
    pInfo.pusherType = parse_pusher_type(sPusher);
    param.read_var("isRelativistic", pInfo.isRelativistic);
  } else if (command == "#PARTICLEBOXBOUNDARY") {
    if (pInfo.pBCs.empty()) {
      pInfo.pBCs.resize(1);
      pInfo.pBCsSet.resize(1, 0);
    }

    std::string lo, hi;
    int s = 0;
    while (true) {
      if (s >= static_cast<int>(pInfo.pBCs.size())) {
        pInfo.pBCs.resize(s + 1);
        pInfo.pBCsSet.resize(s + 1, 0);
      }
      pInfo.pBCsSet[s] = 1;

      for (int i = 0; i < nDim; ++i) {
        if (i == 0 && s > 0) {
          // 'lo' was already read in the while condition
        } else {
          param.read_var("particleBoxBoundaryLo", lo);
        }
        param.read_var("particleBoxBoundaryHi", hi);
        pInfo.pBCs[s].set(i, 0, ParticleBC::parse(lo));
        pInfo.pBCs[s].set(i, 1, ParticleBC::parse(hi));
      }
      // In lower-dimensional builds (e.g. nDim == 2), standard six-face decks
      // provide entries for inactive dimensions (e.g. z-face in 2D). Consume
      // them for the current species block so they are not mistaken for a new
      // species block.
      std::string dummyLo, dummyHi;
      for (int i = nDim; i < 3; ++i) {
        if (param.read_optional("particleBoxBoundaryLo", dummyLo)) {
          param.read_var("particleBoxBoundaryHi", dummyHi);
        }
      }
      s++;
      if (!param.read_optional("particleBoxBoundaryLo", lo))
        break;
    }
    if (s == 1) {
      for (int i = 1; i < static_cast<int>(pInfo.pBCs.size()); ++i) {
        pInfo.pBCs[i] = pInfo.pBCs[0];
        pInfo.pBCsSet[i] = 1;
      }
    }
  } else if (command == "#FIELDBOXBOUNDARY" ||
             command == "#BFIELDBOXBOUNDARY") {
    if (command == "#BFIELDBOXBOUNDARY")
      add_bc_warning("#BFIELDBOXBOUNDARY is deprecated; use "
                     "#FIELDBOXBOUNDARY instead.");
    fieldBCSet_ = true;

    std::string lo, hi;
    for (int i = 0; i < nDim; ++i) {
      param.read_var("fieldBoxBoundaryLo", lo);
      param.read_var("fieldBoxBoundaryHi", hi);
      bcField.set(i, 0, FieldBC::parse(lo));
      bcField.set(i, 1, FieldBC::parse(hi));
    }
    update_bc_flags();
  } else if (command == "#ABSORB") {
    param.read_var("charSpeed", absorbCharSpeed);
  } else if (command == "#INFLOW") {
    inflowDefined_ = true;
    inflowRho_I.clear();
    inflowUx_I.clear();
    inflowUy_I.clear();
    inflowUz_I.clear();
    inflowT_I.clear();

    Real rho = 0.0, ux = 0.0, uy = 0.0, uz = 0.0, temp = 0.0;
    param.read_var("rho", rho);
    param.read_var("ux", ux);
    param.read_var("uy", uy);
    param.read_var("uz", uz);
    param.read_var("T", temp);
    inflowRho_I.push_back(rho);
    inflowUx_I.push_back(ux);
    inflowUy_I.push_back(uy);
    inflowUz_I.push_back(uz);
    inflowT_I.push_back(temp);

    while (param.read_optional("rho", rho)) {
      param.read_optional("ux", ux);
      param.read_optional("uy", uy);
      param.read_optional("uz", uz);
      param.read_optional("T", temp);
      inflowRho_I.push_back(rho);
      inflowUx_I.push_back(ux);
      inflowUy_I.push_back(uy);
      inflowUz_I.push_back(uz);
      inflowT_I.push_back(temp);
    }
  } else if (command == "#DIPOLE") {
    // Static dipole of the inner body. Everything is SI; convert_intrinsic_B()
    // turns it into code units once the normalization is known.
    Real bEq = 0.0, theta = 0.0, phi = 0.0, rRef = -1.0;
    std::string dipoleType = "dipole3d";
    param.read_var("strength", bEq);
    param.read_var("theta", theta);
    param.read_var("phi", phi);
    param.read_var("rRef", rRef);
    param.read_optional("dipoleType", dipoleType);

    bool isLine2D = false;
    if (dipoleType == "dipole3d" || dipoleType == "3d") {
      isLine2D = false;
    } else if (dipoleType == "line2d" || dipoleType == "2d") {
      isLine2D = true;
    } else {
      Abort("Error: #DIPOLE dipoleType '" + dipoleType +
            "' is not supported. Accepted values: dipole3d, line2d.");
    }

    if (intrinsicB_ == nullptr)
      intrinsicB_ = std::make_unique<IntrinsicBField>();
    intrinsicB_->read_dipole(bEq, theta, phi, rRef, isLine2D);

    Print() << "  intrinsic field: " << (isLine2D ? "2D line dipole" : "dipole")
            << ", strength = " << bEq << " [nT] at rRef, tilt = (" << theta
            << ", " << phi << ") [deg], "
            << "rRef = " << rRef << " [m, <0 = from #BODY/#PLANETRADIUS]\n";
  } else if (command == "#CRUSTALFIELD") {
    // Static crustal field from a BATSRUS spherical harmonic coefficient file.
    std::string fileName;
    int nMax = 0;
    Real meridianGeo = 0.0, rotAxisTheta = 0.0, rotAxisPhi = 0.0, rRef = -1.0;
    bool hasMeridian = false, hasTheta = false, hasPhi = false, hasRRef = false;
    param.read_var("fileName", fileName);
    param.read_var("nMax", nMax);

    if (nMax < 2)
      Abort("Error: #CRUSTALFIELD nMax must be at least 2 (the number of "
            "harmonic degrees, i.e. the BATSRUS NNm), got " +
            std::to_string(nMax) + ".");

    // Legacy inline optional keyed overrides (prefer #CRUSTALORIENTATION for
    // CheckParam.pl-validated decks).
    bool progress = true;
    while (progress) {
      progress = false;
      if (read_optional_real_strict(param, "meridianGeo", meridianGeo) ||
          read_optional_real_strict(param, "MeridianGeo", meridianGeo)) {
        hasMeridian = true;
        progress = true;
      }
      if (read_optional_real_strict(param, "rotAxisTheta", rotAxisTheta) ||
          read_optional_real_strict(param, "RotAxisTheta", rotAxisTheta)) {
        hasTheta = true;
        progress = true;
      }
      if (read_optional_real_strict(param, "rotAxisPhi", rotAxisPhi) ||
          read_optional_real_strict(param, "RotAxisPhi", rotAxisPhi)) {
        hasPhi = true;
        progress = true;
      }
      if (read_optional_real_strict(param, "rRef", rRef)) {
        hasRRef = true;
        progress = true;
      }
    }

    if (intrinsicB_ == nullptr)
      intrinsicB_ = std::make_unique<IntrinsicBField>();
    intrinsicB_->read_crustal(fileName, nMax);
    if (hasMeridian || hasTheta || hasPhi || hasRRef) {
      intrinsicB_->set_crustal_orientation(meridianGeo, rotAxisTheta,
                                           rotAxisPhi, rRef);
    }

    Print() << "  intrinsic field: crustal, file = " << fileName
            << ", nMax = " << nMax;
    if (hasMeridian || hasTheta || hasPhi || hasRRef) {
      Print() << ", meridianGeo = " << meridianGeo << " [deg], rotAxis = ("
              << rotAxisTheta << ", " << rotAxisPhi
              << ") [deg], rRef = " << rRef << " [m, <0 = from #PLANETRADIUS]";
    }
    Print() << "\n";
  } else if (command == "#CRUSTALORIENTATION") {
    Real meridianGeo = 0.0, rotAxisTheta = 0.0, rotAxisPhi = 0.0, rRef = -1.0;
    param.read_var("meridianGeo", meridianGeo);
    param.read_var("rotAxisTheta", rotAxisTheta);
    param.read_var("rotAxisPhi", rotAxisPhi);
    param.read_var("rRef", rRef);

    if (!std::isfinite(meridianGeo) || !std::isfinite(rotAxisTheta) ||
        !std::isfinite(rotAxisPhi) || !std::isfinite(rRef)) {
      Abort("Error: #CRUSTALORIENTATION parameters must all be finite reals.");
    }

    if (intrinsicB_ == nullptr)
      intrinsicB_ = std::make_unique<IntrinsicBField>();
    intrinsicB_->set_crustal_orientation(meridianGeo, rotAxisTheta, rotAxisPhi,
                                         rRef);

    Print() << "  crustal orientation: meridianGeo = " << meridianGeo
            << " [deg], rotAxis = (" << rotAxisTheta << ", " << rotAxisPhi
            << ") [deg], rRef = " << rRef << " [m, <0 = from #PLANETRADIUS]\n";
  } else if (command == "#COIL") {
    if (intrinsicB_ == nullptr)
      intrinsicB_ = std::make_unique<IntrinsicBField>();
    intrinsicB_->coils().read_coil_param(param);
  } else if (command == "#TOROIDALFIELD") {
    if (intrinsicB_ == nullptr)
      intrinsicB_ = std::make_unique<IntrinsicBField>();
    intrinsicB_->coils().read_toroidal_param(param);
  } else if (command == "#COILWAVEFORM") {
    if (intrinsicB_ == nullptr)
      intrinsicB_ = std::make_unique<IntrinsicBField>();
    intrinsicB_->coils().read_waveform_param(param);
  } else if (command == "#BODY") {
    std::string type;
    param.read_var("type", type);

    // Geometry is in code units (one length unit is lNormSI metres), like
    // #REGION, and unlike #PLANETRADIUS which is in SI.
    if (type == "sphere") {
      Real radius = 0.0;
      param.read_var("radius", radius);
      Real center[nDim];
      for (int i = 0; i < nDim; i++)
        param.read_var("center", center[i]);
      set_body(center, radius);
      Print() << grid.get_body().describe() << "\n";
    } else if (type == "box") {
      Real lo[nDim], hi[nDim];
      for (int i = 0; i < nDim; i++) {
        param.read_var("min", lo[i]);
        param.read_var("max", hi[i]);
        if (hi[i] <= lo[i])
          Abort("Invalid #BODY box: max must exceed min.");
      }
      grid.set_body_box(lo, hi);
      Print() << grid.get_body().describe() << "\n";
    } else if (type == "ellipsoid") {
      Real radii[nDim], center[nDim];
      for (int i = 0; i < nDim; i++) {
        param.read_var("radius", radii[i]);
        if (radii[i] <= 0.0)
          Abort("Invalid #BODY ellipsoid: radii must be positive.");
      }
      for (int i = 0; i < nDim; i++)
        param.read_var("center", center[i]);
      grid.set_body_ellipsoid(center, radii);
      Print() << grid.get_body().describe() << "\n";
    } else if (type == "cylinder") {
      int iAxis = 2;
      Real radius = 0.0, height = 0.0;
      param.read_var("iAxis", iAxis);
      if (iAxis < 0 || iAxis > 2)
        Abort("Invalid #BODY cylinder: iAxis must be 0, 1, or 2.");
      param.read_var("radius", radius);
      if (radius <= 0.0)
        Abort("Invalid #BODY cylinder: radius must be positive.");
      param.read_var("height", height);
      if (nDim > 2 && !grid.is_fake_2d() && height <= 0.0)
        Abort("Invalid #BODY cylinder: height must be positive in 3D.");
      Real center[nDim];
      for (int i = 0; i < nDim; i++)
        param.read_var("center", center[i]);
      grid.set_body_cylinder(center, radius, height, iAxis);
      Print() << grid.get_body().describe() << "\n";
    } else if (type == "region") {
      std::string regionExpr;
      param.read_var("region", regionExpr);
      if (regionExpr.empty())
        Abort("Invalid #BODY region: expression cannot be empty.");
      set_body_region(regionExpr);
    } else if (type == "mesh") {
      std::string fileName;
      Real scale = 1.0;
      param.read_var("fileName", fileName);
      param.read_var("scale", scale);
      if (scale <= 0.0)
        Abort("Invalid #BODY mesh: scale must be positive.");
      Real center[nDim];
      for (int i = 0; i < nDim; i++)
        param.read_var("center", center[i]);
      Real rotDeg[3] = { 0.0, 0.0, 0.0 };
      param.read_optional("rotX", rotDeg[0]);
      param.read_optional("rotY", rotDeg[1]);
      param.read_optional("rotZ", rotDeg[2]);
      grid.set_body_mesh(fileName, scale, center, rotDeg);
      Print() << grid.get_body().describe() << "\n";
    } else {
      Abort("Error: #BODY type '" + type +
            "' is not supported. Accepted values: sphere, box, ellipsoid, "
            "cylinder, region, mesh.");
    }
  } else if (command == "#BODYBOUNDARY" || command == "#INNERBOUNDARY") {
    std::string particle, field;
    param.read_var("particleBoundary", particle);
    param.read_var("fieldBoundary", field);

    body_particle_bc() = ParticleBC::parse(particle);
    if (body_particle_bc() != ParticleBC::absorb &&
        body_particle_bc() != ParticleBC::reflect &&
        body_particle_bc() != ParticleBC::ambipolar)
      Abort("Error: " + command + " particleBoundary '" + particle +
            "' is not supported for the inner body. Accepted values: "
            "absorb, reflect, ambipolar.");

    bodyFieldBC = BodyFieldBC::parse(field);
    bodyBoundarySet_ = true;
#ifndef _MI_COUPLING_
    if (bodyFieldBC == BodyFieldBC::ionosphere) {
      Abort("Error: " + command +
            " fieldBoundary 'ionosphere' requires MI coupling. Reconfigure "
            "with ./Config.pl -mi and rebuild.");
    }
#endif

    // Optional photochemical boundary keyword at the end
    std::string photochemStr;
    bool hasPhotochem = false;
    if (param.read_optional("typePhotochem", photochemStr) ||
        param.read_optional("photochemical", photochemStr) ||
        param.read_optional("photochem", photochemStr) ||
        param.read_optional("typeBoundary", photochemStr)) {
      hasPhotochem =
          (photochemStr == "photochemical" || photochemStr == "photochem" ||
           photochemStr == "T" || photochemStr == "true");
    }
    Real rPhoto = 0.0;
    if (param.read_optional("rPhotochem", rPhoto) ||
        param.read_optional("radius", rPhoto) ||
        param.read_optional("radiusPhotochem", rPhoto) ||
        param.read_optional("photochemRadius", rPhoto)) {
      hasPhotochem = true;
      photochemRadiusSI_ = rPhoto;
    }
    if (hasPhotochem) {
      usePhotochemBoundary_ = true;
      if (photochemRadiusSI_ <= 0.0 && rPhoto > 0.0) {
        photochemRadiusSI_ = rPhoto;
      }
    }

    Print() << "  inner body BC: particles = "
            << ParticleBC::to_string(body_particle_bc())
            << ", fields = " << BodyFieldBC::to_string(bodyFieldBC);
    if (usePhotochemBoundary_) {
      Print() << ", photochemical = " << photochemRadiusSI_ << " [m]";
    }
    Print() << "\n";
  } else if (command == "#IONOSPHERE") {
#ifdef _MI_COUPLING_
    ionoConfigured_ = true;
    param.read_optional("nThetaHem", ionoParams_.nThetaHem);
    param.read_optional("nPhi", ionoParams_.nPhi);
    param.read_optional("rIonoRatio", ionoParams_.rIonoRatio);
    param.read_optional("rFac", ionoParams_.rFacCode);
    param.read_optional("latBoundaryDeg", ionoParams_.latBoundaryDeg);
    param.read_optional("conductanceModel", ionoParams_.conductanceModel);
    param.read_optional("sigmaPedersen", ionoParams_.sigmaPedersen);
    param.read_optional("sigmaHall", ionoParams_.sigmaHall);
    param.read_optional("sigmaParallel", ionoParams_.sigmaParallel);
    param.read_optional("f107", ionoParams_.f107);
    param.read_optional("auroralFacScale", ionoParams_.auroralFacScale);
    param.read_optional("auroralSigmaPMax", ionoParams_.auroralSigmaPMax);
    param.read_optional("auroralHallRatio", ionoParams_.auroralHallRatio);
    param.read_optional("lowLatBC", ionoParams_.lowLatBC);
    param.read_optional("solverTol", ionoParams_.solverTol);
    param.read_optional("solverMaxIter", ionoParams_.solverMaxIter);
    param.read_optional("dnCouple", ionoParams_.dnCouple);
    param.read_optional("dtCoupleSI", ionoParams_.dtCoupleSI);
    param.read_optional("nSmoothFac", ionoParams_.nSmoothFac);
    param.read_optional("relaxAlpha", ionoParams_.relaxAlpha);
    param.read_optional("useCorotation", ionoParams_.useCorotation);
    param.read_optional("omegaPlanetSI", ionoParams_.omegaPlanetSI);
    param.read_optional("dnOutput", ionoParams_.dnOutput);
    Print() << "  #IONOSPHERE: model=" << ionoParams_.conductanceModel
            << ", SigmaP=" << ionoParams_.sigmaPedersen
            << " S, SigmaH=" << ionoParams_.sigmaHall
            << " S, nThetaHem=" << ionoParams_.nThetaHem
            << ", nPhi=" << ionoParams_.nPhi
            << ", lowLatBC=" << ionoParams_.lowLatBC << "\n";
#else
    Abort("Error: #IONOSPHERE requires MI coupling. Reconfigure with "
          "./Config.pl -mi and rebuild.");
#endif
  } else if (command == "#REGIONRESISTIVITY") {
    RegionalResistivityConfig cfg;
    param.read_var("region", cfg.regionStr);
    param.read_var("etaResistivitySI", cfg.etaSI);
    regionalResistivityConfigs.push_back(cfg);
  } else if (command == "#REGIONHYPERRESISTIVITY") {
    RegionalHyperResistivityConfig cfg;
    param.read_var("region", cfg.regionStr);
    param.read_var("etaHyperSI", cfg.etaSI);
    param.read_var("etaHyperMode", cfg.mode);
    param.read_var("etaHyperCh", cfg.ch);
    regionalHyperResistivityConfigs.push_back(cfg);
  } else if (command == "#WAVEBC") {
    waveBC.read_param(param);
  } else if (command == "#WAVEBCWINDOW") {
    waveBC.read_window(param);
  } else if (command == "#TURBULENTINFLOW") {
    waveBC.read_turbulent_inflow(param);
  } else if (command == "#DISCONTINUITY") {
    discontinuityBC.read_param(param);
  } else if (command == "#MEMORY") {
    param.read_var("dnMemory", dnMemory);
  } else if (command == "#RANDOMPARTICLESLOCATION") {
    param.read_var("isParticleLocationRandom", pInfo.isParticleLocationRandom);
  } else if (command == "#CONSTANTPPV") {
    param.read_var("isPPVconstant", pInfo.isPPVconstant);
  } else if (command == "#MINPARTICLESPERCELL") {
    param.read_var("minPPCPerDim", pInfo.minPPCPerDim);
    if (pInfo.minPPCPerDim < 1)
      Abort("Invalid #MINPARTICLESPERCELL: minPPCPerDim must be >= 1.");
  } else if (command == "#PRESPLITTING") {
    param.read_var("doPreSplitting", pInfo.doPreSplitting);
  } else if (command == "#DIVE") {
    param.read_var("doCorrectDivE", doCorrectDivE);
    if (doCorrectDivE) {
      param.read_var("nDivECorrection", nDivECorrection);

      bool progress = true;
      while (progress) {
        progress = false;
        std::string solverStr;
        if (param.read_optional("solverType", solverStr) ||
            param.read_optional("typeSolver", solverStr) ||
            param.read_optional("backend", solverStr)) {
          progress = true;
          std::string lower = solverStr;
          std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
          if (lower == "legacy" || lower == "gmres" || lower == "fleks") {
            fsolver.divESolverBackend = ESolverBackend::LegacyGMRES;
          } else if (lower == "amrex" || lower == "amrex_gmres") {
            fsolver.divESolverBackend = ESolverBackend::AmrexGMRES;
          } else {
            Abort("Invalid #DIVE solverType '" + solverStr +
                  "': expected 'legacy' or 'amrex'.");
          }
        }

        std::string precondStr;
        if (param.read_optional("precondType", precondStr) ||
            param.read_optional("typePrecond", precondStr) ||
            param.read_optional("precond", precondStr)) {
          progress = true;
          std::string lower = precondStr;
          std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
          if (lower == "auto" || lower == "adaptive") {
            fsolver.divEPrecondType = EPrecondType::Auto;
          } else if (lower == "none" || lower == "identity") {
            fsolver.divEPrecondType = EPrecondType::None;
          } else if (lower == "jacobi" || lower == "diag" ||
                     lower == "diagonal") {
            fsolver.divEPrecondType = EPrecondType::Jacobi;
          } else {
            Abort("Invalid #DIVE precondType '" + precondStr +
                  "': expected 'auto', 'none', or 'jacobi'.");
          }
        }

        if (param.read_optional("useSingleSolve", useSingleSolveDivE))
          progress = true;

        int divEIter = 0;
        if (param.read_optional("divEIter", divEIter)) {
          progress = true;
          if (divEIter < 1)
            Abort("Invalid #DIVE divEIter: must be >= 1.");
          divESolver.set_nIter(divEIter);
        }
      }
    }
  } else if (command == "#EFIELDSOLVER") {
    hasEFieldSolver_ = true;
    Real tol;
    int nIter;
    param.read_var("tol", tol);
    param.read_var("nIter", nIter);
    eSolver.set_tol(tol);
    eSolver.set_nIter(nIter);

    bool progress = true;
    while (progress) {
      progress = false;
      std::string solverStr;
      if (param.read_optional("solverType", solverStr) ||
          param.read_optional("typeSolver", solverStr) ||
          param.read_optional("backend", solverStr)) {
        progress = true;
        std::string lower = solverStr;
        std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
        if (lower == "legacy" || lower == "gmres" || lower == "fleks") {
          fsolver.solverBackend = ESolverBackend::LegacyGMRES;
        } else if (lower == "amrex" || lower == "amrex_gmres") {
          fsolver.solverBackend = ESolverBackend::AmrexGMRES;
        } else {
          Abort("Invalid #EFIELDSOLVER solverType '" + solverStr +
                "': expected 'legacy' or 'amrex'.");
        }
      }

      std::string precondStr;
      if (param.read_optional("precondType", precondStr) ||
          param.read_optional("typePrecond", precondStr) ||
          param.read_optional("precond", precondStr)) {
        progress = true;
        std::string lower = precondStr;
        std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
        if (lower == "auto" || lower == "adaptive") {
          fsolver.precondType = EPrecondType::Auto;
        } else if (lower == "none" || lower == "identity") {
          fsolver.precondType = EPrecondType::None;
        } else if (lower == "jacobi" || lower == "diag" ||
                   lower == "diagonal") {
          fsolver.precondType = EPrecondType::Jacobi;
        } else if (lower == "block_jacobi" || lower == "blockjacobi" ||
                   lower == "block") {
          fsolver.precondType = EPrecondType::BlockJacobi;
        } else if (lower == "smoother" || lower == "weighted_jacobi") {
          fsolver.precondType = EPrecondType::Smoother;
        } else {
          Abort("Invalid #EFIELDSOLVER precondType '" + precondStr +
                "': expected 'auto', 'none', 'jacobi', 'block_jacobi', or "
                "'smoother'.");
        }
      }

      if (param.read_optional("nRestart", fsolver.gmresRestartLength) ||
          param.read_optional("restartLength", fsolver.gmresRestartLength)) {
        progress = true;
        if (fsolver.gmresRestartLength < 1) {
          Abort("Invalid #EFIELDSOLVER nRestart: must be >= 1.");
        }
      }

      if (param.read_optional("nPrecondIter", fsolver.precondIters) ||
          param.read_optional("precondIters", fsolver.precondIters)) {
        progress = true;
        if (fsolver.precondIters < 1) {
          Abort("Invalid #EFIELDSOLVER nPrecondIter: must be >= 1.");
        }
      }

      if (param.read_optional("smootherWeight", fsolver.smootherWeight)) {
        progress = true;
        if (fsolver.smootherWeight <= 0.0) {
          Abort("Invalid #EFIELDSOLVER smootherWeight: must be > 0.");
        }
      }
    }
  } else if (command == "#PARTICLES") {
    param.read_var("npcelx", pInfo.nPartPerCell[ix_]);
    param.read_var("npcely", pInfo.nPartPerCell[iy_]);
    if (nDim == 3)
      param.read_var("npcelz", pInfo.nPartPerCell[iz_]);
  } else if (command == "#SOURCEPARTICLES") {
    param.read_var("npcelx", nSourcePPC[ix_]);
    param.read_var("npcely", nSourcePPC[iy_]);
    if (nDim == 3)
      param.read_var("npcelz", nSourcePPC[iz_]);
    Real ratio = sourceMinWeightRatio;
    if (param.read_optional("minWeightRatio", ratio) ||
        param.read_optional("weightFloor", ratio) ||
        param.read_optional("sourceWeightFloor", ratio)) {
      if (ratio < 0.0)
        Abort("Invalid #SOURCEPARTICLES: minWeightRatio must be >= 0.");
      sourceMinWeightRatio = ratio;
    }
  } else if (command == "#KINETICSOURCE") {
    param.read_var("kineticSource", kineticSource);
  } else if (command == "#ELECTRON") {
    param.read_var("qom", qomEl);
  } else if (command == "#DISCRETIZE" || command == "#DISCRETIZATION") {
    hasDiscretization_ = true;
    param.read_var("theta", fsolver.theta);
    param.read_var("coefDiff", fsolver.coefDiff);
  } else if (command == "#MOMENTFLUID") {
    MomentFluidParam& mf = momentFluidParam;
    param.read_var("useMomentFluid", mf.use);
    if (mf.use) {
      param.read_var("nPass", mf.nPass);
      param.read_var("closureK0", mf.closureK0);
      param.read_var("useDissipation", mf.useDissipation);
      // The number of nMoment lines varies. Their names are checked, so that
      // a mistyped line is not skipped silently.
      int nMoment = 5;
      mf.nMoment.clear();
      while (param.read_optional("nMoment", nMoment))
        mf.nMoment.push_back(nMoment);
      if (mf.nMoment.empty() ||
          !param.read_optional("limiterRate", mf.limiterRate))
        Abort("Invalid #MOMENTFLUID: expected one or more lines named nMoment "
              "followed by a line named limiterRate.");
    }
  } else if (command == "#SAVEDFLUID") {
    int n = 0;
    param.read_var("nSpecies", n);
    savedMoment_.resize(n);
    for (int& nMoment : savedMoment_)
      param.read_var("nMoment", nMoment);
    param.read_var("hasPicRegion", savedRegion_);
    hasUsedFluid_ = true;
  } else if (command == "#PICREGION") {
    param.read_var("regionStr", momentFluidParam.picRegion);
    if (momentFluidParam.picRegion != "none" &&
        Regions({}, momentFluidParam.picRegion).empty())
      Abort("Invalid #PICREGION: name at least one region with a + sign, or "
            "\"none\" with #DYNAMICREGION.");
  } else if (command == "#DYNAMICREGION") {
    DynamicRegionParam& dr = momentFluidParam.dynamicRegion;
    param.read_var("useDynamicRegion", dr.use);
    if (dr.use) {
      param.read_var("nCellBlock", dr.nCellBlock);
      param.read_var("dnCheck", dr.dnCheck);
      param.read_var("nBuffer", dr.nBuffer);
      param.read_var("nHold", dr.nHold);
      param.read_var("maxDrift", dr.maxDrift);
      param.read_var("maxAnisotropy", dr.maxAnisotropy);
      param.read_var("maxTe", dr.maxTe);
      param.read_var("uxRegion", dr.velocity[ix_]);
      param.read_var("uyRegion", dr.velocity[iy_]);
      param.read_var("uzRegion", dr.velocity[iz_]);
      if (dr.nCellBlock < 1 || dr.dnCheck < 1)
        Abort("Invalid #DYNAMICREGION: nCellBlock and dnCheck must be at least "
              "1.");
      if (dr.nBuffer < 0 || dr.nHold < 0)
        Abort(
            "Invalid #DYNAMICREGION: nBuffer and nHold must not be negative.");
      if (dr.maxDrift < 0.0 || dr.maxAnisotropy < 0.0 || dr.maxTe < 0.0)
        Abort("Invalid #DYNAMICREGION: maxDrift, maxAnisotropy and maxTe must "
              "not be negative.");
    }
  } else if (command == "#COMOVING") {
    param.read_var("solveFieldInCoMov", solveFieldInCoMov);
    param.read_var("nSmoothBackGroundU", nSmoothBackGroundU);
  } else if (command == "#UPWINDE") {
    param.read_var("useUpwindE", useUpwindE);
    param.read_var("limiterThetaE", limiterThetaE);
  } else if (command == "#LAGGEDLIMITER") {
    param.read_var("useLaggedLimiter", fsolver.useLaggedLimiter);
  } else if (command == "#CMAXE") {
    param.read_var("cMaxE", cMaxE);
  } else if (command == "#SMOOTHE") {
    param.read_var("doSmoothE", doSmoothE);
    if (doSmoothE) {
      param.read_var("nSmoothE", nSmoothE);
    }
  } else if (command == "#SMOOTHJ") {
    param.read_var("doSmoothJ", doSmoothJ);
    if (doSmoothJ) {
      param.read_var("nSmoothJ", nSmoothJ);
      param.read_var("coefSmoothJ", coefSmoothJ);
    }
  } else if (command == "#SMOOTHMOMENTS") {
    param.read_var("doSmoothMoments", doSmoothMoments);
    if (doSmoothMoments) {
      param.read_var("nSmoothMoments", nSmoothMoments);
      param.read_var("coefSmoothMoments", coefSmoothMoments);
    }
  } else if (command == "#UPWINDB") {
    param.read_var("useUpwindB", useUpwindB);
    param.read_var("theta", limiterThetaB);
    param.read_optional("fixedUpwindVel", fixedUpwindVel);
    std::string typeUpwindB;
    if (param.read_optional("typeUpwindB", typeUpwindB)) {
      if (typeUpwindB == "scalar" || typeUpwindB == "SCALAR") {
        useCurlUpwindB = false;
      } else if (typeUpwindB == "curl" || typeUpwindB == "CURL") {
        useCurlUpwindB = true;
      }
    } else {
      useCurlUpwindB = false; // default to original legacy scalar upwind
    }
    if (useUpwindB) {
      // Divergence-free curl upwind does not need hyperbolic cleaning;
      // legacy scalar diffusion requires hyperbolic cleaning.
      useHyperbolicCleaning = !useCurlUpwindB;
      if (useCurlUpwindB)
        alwaysComputeDivB = true;
    }
  } else if (command == "#FIXEDUMAX") {
    param.read_optional("fixedUMax", fixedUMax);
  } else if (command == "#DIVB") {
    param.read_var("useHyperbolicCleaning", useHyperbolicCleaning);
    if (useHyperbolicCleaning) {
      param.read_var("hypDecay", hypDecay);
    }
    // Optional, so existing decks are unaffected: fill divB without cleaning.
    std::string sVal;
    if (param.read_optional("alwaysComputeDivB", sVal)) {
      alwaysComputeDivB = (sVal == "T" || sVal == "t" || sVal == "true" ||
                           sVal == "TRUE" || sVal == "1");
    }
  } else if (command == "#RESAMPLING") {
    param.read_var("doReSampling", doReSampling);
    if (doReSampling) {
      param.read_var("reSamplingLowLimit", reSamplingLowLimit);
      param.read_var("reSamplingHighLimit", reSamplingHighLimit);
      param.read_var("maxWeightRatio", maxWeightRatio);
    }
  } else if (command == "#SPLITTING" || command == "#OVERRIDESPLITTING") {
    // #OVERRIDESPLITTING is the old name of #SPLITTING
    param.read_var("splitType", splitType);
  } else if (command == "#FASTMERGE") {
    param.read_var("fastMerge", pInfo.fastMerge);
    if (pInfo.fastMerge) {
      param.read_var("nMergeOld", pInfo.nPartCombine);
      param.read_var("nMergeNew", pInfo.nPartNew);
      param.read_var("nMergeTry", pInfo.nMergeTry);
      param.read_var("mergeRatioMax", pInfo.mergeRatioMax);
    }
  } else if (command == "#ADAPTIVESOURCEPPC") {
    param.read_var("adaptiveSourcePPC", adaptiveSourcePPC);
  } else if (command == "#IONOSPHEREEMISSION") {
    auto& ie = ionoEmission;
    ie.use = true;
    ie.shell.clear();
    param.read_var("radius", ie.radiusSI);
    param.read_var("solarDirX", ie.solarDir[0]);
    param.read_var("solarDirY", ie.solarDir[1]);
    param.read_var("solarDirZ", ie.solarDir[2]);
    param.read_var("noon", ie.noon);
    param.read_var("night", ie.night);
    param.read_var("particlesPerCell", ie.nPPC);
    const Real norm = std::sqrt(ie.solarDir[0] * ie.solarDir[0] +
                                ie.solarDir[1] * ie.solarDir[1] +
                                ie.solarDir[2] * ie.solarDir[2]);
    if (ie.radiusSI <= 0 || norm <= 0 || ie.nPPC < 1)
      Abort("Invalid #IONOSPHEREEMISSION: radius, the solar direction and "
            "particlesPerCell must be positive.");
    for (auto& d : ie.solarDir)
      d /= norm;
    const int nS = fi->get_nS();
    if (nS <= 0)
      Abort("Error: #IONOSPHEREEMISSION has one block per species and must "
            "come after #PLASMA.");
    ie.rateSI.assign(nS, 0.0);
    ie.tempSI.assign(nS, 0.0);
    for (int iS = 0; iS < nS; iS++) {
      param.read_var("totalRate", ie.rateSI[iS]);
      param.read_var("T", ie.tempSI[iS]);
      if (ie.rateSI[iS] < 0 || ie.tempSI[iS] < 0)
        Abort("Invalid #IONOSPHEREEMISSION: totalRate and T must be >= 0.");
    }
  } else if (command == "#BODYRESERVOIR") {
    auto& br = bodyReservoir;
    br.use = true;
    br.shell.clear();
    br.rMinSI = 0.0;
    br.tauSI = 0.0;
    br.targetPPC = 0;
    br.outwardVel = false;
    param.read_var("outerRadius", br.rMaxSI);
    if (br.rMaxSI <= 0)
      Abort("Invalid #BODYRESERVOIR: outerRadius must be positive.");
    const int nS = fi->get_nS();
    if (nS <= 0)
      Abort("Error: #BODYRESERVOIR has one block per species and must "
            "come after #PLASMA.");
    br.nFloorSI.assign(nS, 0.0);
    br.tempSI.assign(nS, 0.0);
    for (int iS = 0; iS < nS; iS++) {
      param.read_var("nFloor", br.nFloorSI[iS]);
      param.read_var("T", br.tempSI[iS]);
      if (br.nFloorSI[iS] < 0 || br.tempSI[iS] < 0)
        Abort("Invalid #BODYRESERVOIR: nFloor and T must be >= 0.");
    }
    bool progress = true;
    while (progress) {
      progress = false;
      Real rMinIn = 0.0;
      if (param.read_optional("innerRadius", rMinIn)) {
        progress = true;
        if (rMinIn < 0.0)
          Abort("Invalid #BODYRESERVOIR: innerRadius must be >= 0.");
        br.rMinSI = rMinIn;
      }
      Real tauIn = 0.0;
      if (param.read_optional("tau", tauIn)) {
        progress = true;
        if (tauIn < 0.0)
          Abort("Invalid #BODYRESERVOIR: tau must be >= 0.");
        br.tauSI = tauIn;
      }
      int tppcIn = 0;
      if (param.read_optional("targetPPC", tppcIn)) {
        progress = true;
        if (tppcIn < 0)
          Abort("Invalid #BODYRESERVOIR: targetPPC must be >= 0.");
        br.targetPPC = tppcIn;
      }
      std::string modeStr;
      if (param.read_optional("velocityMode", modeStr)) {
        progress = true;
        std::string lower = modeStr;
        std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
        if (lower == "isotropic" || lower == "iso") {
          br.outwardVel = false;
        } else if (lower == "outward" || lower == "half_maxwellian") {
          br.outwardVel = true;
        } else {
          Abort("Invalid #BODYRESERVOIR velocityMode '" + modeStr +
                "': expected 'isotropic' or 'outward'.");
        }
      }
    }
  } else if (command == "#MERGELIGHT") {
    param.read_var("mergeLight", pInfo.mergeLight);
    if (pInfo.mergeLight) {
      param.read_var("mergePartRatioMax", pInfo.mergePartRatioMax);
    }
  } else if (command == "#VACUUM") {
    param.read_var("vacuum", pInfo.vacuumIO);
  } else if (command == "#PARTICLELEVRATIO") {
    param.read_var("particleLevRatio", pInfo.pLevRatio);
  } else if (command == "#OHION") {
    param.read_var("rAnalytic", pInfo.ionOH.rAnalytic);
    param.read_var("doGetFromOH", pInfo.ionOH.doGetFromOH);

    if (!pInfo.ionOH.doGetFromOH) {
      param.read_var("rCutoff", pInfo.ionOH.rCutoff);
      param.read_var("swRho", pInfo.ionOH.swRho);
      param.read_var("swT", pInfo.ionOH.swT);
      param.read_var("swU", pInfo.ionOH.swU);
    }
  } else if (command == "#SUPID") {
    int n = 0;
    param.read_var("nSpecies", n);
    for (int i = 0; i < n; ++i) {
      int supid;
      param.read_var("supid", supid);
      pInfo.supIDs.push_back(supid);
    }
  } else if (command == "#MAXCHARGEEXCHANGERATE") {
    param.read_var("maxChargeExchangeRate", maxExchangeRatioLimit);
  } else if (command == "#TESTCASE") {
    std::string testcase;
    param.read_var("testCase", testcase);

    ic_ = ICRegistry::instance().create(testcase);
    if (!ic_) {
      std::string known;
      for (const auto& n : ICRegistry::instance().names()) {
        if (!known.empty())
          known += ", ";
        known += n;
      }
      Abort("Unknown #TESTCASE name '" + testcase +
            ". Registered names: " + known + ".");
    }
    ic_->read_param(param);
  } else if (command == "#WAVEIC") {
    if (!ic_) {
      Abort("The #WAVEIC block must follow a #TESTCASE that selects a "
            "wave initial condition (waveic / lightwave / hybridwave / "
            "alfvenpulse / convectionwave / ionacousticwave).");
    }
    ic_->read_param(param);
  } else if (command == "#FADEEVIC") {
    if (!ic_ || std::string(ic_->name()) != "fadeev") {
      Abort("The #FADEEVIC block must follow a #TESTCASE that selects "
            "the fadeev (magnetic reconnection) initial condition.");
    }
    ic_->read_param(param);
  } else if (command == "#GEMIC") {
    if (!ic_ || std::string(ic_->name()) != "gem") {
      Abort("The #GEMIC block must follow a #TESTCASE that selects "
            "the gem initial condition.");
    }
    ic_->read_param(param);
  } else if (command == "#FORCEFREEIC") {
    if (!ic_ || std::string(ic_->name()) != "forcefree") {
      Abort("The #FORCEFREEIC block must follow a #TESTCASE that selects "
            "the forcefree (magnetic reconnection) initial condition.");
    }
    ic_->read_param(param);
  } else if (command == "#RESISTIVITY") {
    hasResistivity_ = true;
    param.read_var("etaResistivity", etaResistivitySI);
  } else if (command == "#ELECTRONTEMPERATURE") {
    hasElectronPressure_ = true;
    param.read_var("electronTemperature", electronTemperatureEV);
    param.read_var("electronGamma", electronGamma);
    param.read_var("electronDensity0", electronDensity0In);
  } else if (command == "#FIELDSUBCYCLE") {
    hasFieldSubcycle_ = true;
    param.read_var("nSubcycle", nSubcycle);
    param.read_optional("isAutoSubcycle", isAutoSubcycle);
    if (isAutoSubcycle) {
      param.read_optional("nSubcycleMax", nBSubcycleMax);
    }
    nBSubcycle = nSubcycle;
    nEMSubcycle = nSubcycle;
  } else if (command == "#BSUBCYCLE") {
    hasFieldSubcycle_ = true;
    Print()
        << "  Warning: #BSUBCYCLE is deprecated; use #FIELDSUBCYCLE instead.\n";
    param.read_var("nBSubcycle", nBSubcycle);
    param.read_optional("isAutoSubcycle", isAutoSubcycle);
    if (isAutoSubcycle) {
      param.read_optional("nBSubcycleMax", nBSubcycleMax);
    }
    nSubcycle = nBSubcycle;
    nEMSubcycle = nBSubcycle;
  } else if (command == "#AUTOSUBCYCLE") {
    Print() << "  Warning: #AUTOSUBCYCLE is deprecated; use #FIELDSUBCYCLE "
               "instead.\n";
    param.read_var("isAutoSubcycle", isAutoSubcycle);
    if (isAutoSubcycle) {
      param.read_var("nBSubcycleMax", nBSubcycleMax);
    }
  } else if (command == "#HALLTERM") {
    hasHallTerm_ = true;
    param.read_var("useHallTerm", useHallTerm);
  } else if (command == "#HYPERRESISTIVITY") {
    hasHyperResistivity_ = true;
    param.read_var("etaHyperSI", etaHyperSI);
    param.read_var("etaHyperMode", etaHyperMode);
    param.read_var("etaHyperCh", etaHyperCh);
  } else if (command == "#HYBRIDUPWIND") {
    hasHybridUpwind_ = true;
    param.read_var("useHybridUpwind", useHybridUpwind);
    if (useHybridUpwind) {
      param.read_var("upwindLimiter", upwindLimiter);
      // The rest is optional and may come in any order: read_optional() only
      // consumes the next line when its name matches, so loop until a pass
      // consumes nothing.
      bool progress = true;
      while (progress) {
        progress =
            param.read_optional("upwindCoefWhistler", upwindCoefWhistler);
        progress |= param.read_optional("upwindFixedSpeed", upwindFixedSpeed);
        progress |= param.read_optional("upwindSensorFloor", upwindSensorFloor);
      }
    }
  } else if (command == "#MINIMUMDENSITY") {
    hasMinimumDensity_ = true;
    param.read_var("rhoMinOhm", rhoMinOhm);
  } else if (command == "#ELECTRONPRESSURE") {
    hasElectronPressure_ = true;
    param.read_var("useElectronPressureEq", useElectronPressureEq);
    if (useElectronPressureEq) {
      param.read_var("heatCondKappa0SI", heatCondKappa0SI);
      param.read_var("coulombLog", coulombLog);
      param.read_var("fieldAlignedConduction", fieldAlignedConduction);
      param.read_var("fieldAlignedFraction", fieldAlignedFraction);
      param.read_var("fieldAlignedBMinSI", fieldAlignedBMinSI);
      param.read_var("heatFluxLimiter", heatFluxLimiter);
      param.read_var("peMin", peMin);
      param.read_var("ambipolarInStages", ambipolarInStages);
      param.read_optional("peVacDensityFrac", peVacDensityFrac);
    }
  } else if (command == "#ELECTRONADVECTION") {
    hasElectronPressure_ = true;
    param.read_var("peAdvectionLimiter", peAdvectionLimiter);
    param.read_var("peCompressionScheme", peCompressionScheme);
  } else if (command == "#ELECTRONCONDUCTION") {
    hasElectronPressure_ = true;
    param.read_var("heatCondMethod", heatCondMethod);
    param.read_var("nCondSubcycleMax", nCondSubcycleMax);
  } else if (command == "#ELECTRONCOLLISION") {
    hasElectronPressure_ = true;
    param.read_var("useHeatExchange", useHeatExchange);
    if (useHeatExchange) {
      param.read_var("collisionFactor", collisionFactor);
    }
  } else if (command == "#ELECTRONNEUTRALCOOLING") {
    hasElectronPressure_ = true;
    hasElectronNeutralCooling_ = true;
    param.read_var("useElectronNeutralCooling", useElectronNeutralCooling);
    if (useElectronNeutralCooling) {
      param.read_var("enCoolingFactor", enCoolingFactor);
      param.read_var("includeInelastic", enCoolingIncludeInelastic);
      param.read_var("nCoolingSpecies", nEnCoolingSpecies);
      if (enCoolingFactor < 0.0)
        Abort("Invalid #ELECTRONNEUTRALCOOLING: enCoolingFactor must be "
              "non-negative.");
      if (nEnCoolingSpecies < 0 || nEnCoolingSpecies > kMaxCoolingSpecies)
        Abort("Invalid #ELECTRONNEUTRALCOOLING: nCoolingSpecies must be in "
              "[0, " +
              std::to_string(kMaxCoolingSpecies) + "].");
      enCoolingSpeciesTag_.fill(static_cast<int>(NeutralCoolingSpecies::None));
      for (int i = 0; i < nEnCoolingSpecies; ++i) {
        std::string spStr;
        param.read_var("neutralSpecies", spStr);
        std::string spUp = spStr;
        for (char& ch : spUp)
          ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        if (spUp == "NONE") {
          enCoolingSpeciesTag_[i] =
              static_cast<int>(NeutralCoolingSpecies::None);
        } else if (spUp == "CO2") {
          enCoolingSpeciesTag_[i] =
              static_cast<int>(NeutralCoolingSpecies::CO2);
        } else if (spUp == "O") {
          enCoolingSpeciesTag_[i] = static_cast<int>(NeutralCoolingSpecies::O);
        } else if (spUp == "H") {
          enCoolingSpeciesTag_[i] = static_cast<int>(NeutralCoolingSpecies::H);
        } else if (spUp == "H2O") {
          enCoolingSpeciesTag_[i] =
              static_cast<int>(NeutralCoolingSpecies::H2O);
        } else {
          Abort("Invalid #ELECTRONNEUTRALCOOLING: neutralSpecies '" + spStr +
                "' not recognized. Use 'none', 'CO2', 'O', 'H', or 'H2O'.");
        }
      }
    }
  } else if (command == "#ELECTRONBODY") {
    hasElectronPressure_ = true;
    hasElectronBody_ = true;
    std::string bcStr;
    param.read_var("bodyPeBC", bcStr);
    if (bcStr == "neumann" || bcStr == "zero_gradient") {
      bodyPeBC_ = ElectronBodyBC::Neumann;
    } else if (bcStr == "cold" || bcStr == "dirichlet") {
      bodyPeBC_ = ElectronBodyBC::Cold;
      param.read_var("bodyTeEV", bodyElectronTempEV);
      if (bodyElectronTempEV < 0.0)
        Abort("Invalid #ELECTRONBODY: bodyTeEV must be >= 0.");
      bool progress = true;
      while (progress) {
        progress =
            param.read_optional("applyInPhotochemShell", bodyPeApplyPhotochem);
        progress |=
            param.read_optional("photochemRelaxTimeSI", bodyPePhotochemRelaxSI);
      }
      if (bodyPePhotochemRelaxSI < 0.0)
        Abort("Invalid #ELECTRONBODY: photochemRelaxTimeSI must be >= 0.");
    } else {
      Abort("Invalid #ELECTRONBODY: bodyPeBC '" + bcStr +
            "' not recognized. Use 'neumann' or 'cold'.");
    }
  } else if (command == "#ELECTRONHEATING") {
    hasElectronPressure_ = true;
    param.read_var("useOhmicHeating", useOhmicHeating);
  } else if (command == "#ELECTRONANISO") {
    hasElectronPressure_ = true;
    param.read_var("electronAnisoModel", electronAnisoModel);
    bool progress = true;
    while (progress) {
      progress = param.read_optional("peAnisoRatio0", peAnisoRatio0);
      progress |=
          param.read_optional("usePeInstabilityLimit", usePeInstabilityLimit);
      progress |= param.read_optional("peFirehoseCoef", peFirehoseCoef);
      progress |= param.read_optional("peWhistlerCoef", peWhistlerCoef);
      progress |= param.read_optional("peWhistlerExp", peWhistlerExp);
      progress |= param.read_optional("peAnisoRelaxTimeSI", peAnisoRelaxTimeSI);
      progress |= param.read_optional("peAnisoBaseRateSI", peAnisoBaseRateSI);
      progress |= param.read_optional("le2009B0SI", le2009B0SI);
    }
  } else if (command == "#FIELDINTEGRATOR") {
    hasFieldIntegrator_ = true;
    param.read_var("fieldIntegrator", fieldIntegrator);
  } else if (command == "#SELECTPARTICLE") {
    param.read_var("doSelectParticle", doSelectParticle);
    if (doSelectParticle) {
      param.read_var("selectParticleInputFile", selectParticleInputFile);
    }
  }
}

//==========================================================
// Report de-duplicated boundary-condition warnings and abort.
void Pic::report_bc_warnings(const std::string& context) {
  if (bcWarnings_.empty())
    return;

  std::string msg;
  for (const std::string& w : bcWarnings_)
    msg += "\n  - " + w;
  Abort("Error: " + context + " boundary conditions:" + msg);
}

//==========================================================
// Autofill periodic boundaries from Geometry for field and particle BCs,
// warning on conflicting user configurations.
void Pic::apply_periodicity_autofill(const Geometry& gm) {
  static const char* const dimNames[3] = { "x", "y", "z" };
  const int nSpeciesBC = static_cast<int>(pInfo.pBCs.size());
  const int nBCsSet = static_cast<int>(pInfo.pBCsSet.size());

  for (int d = 0; d < nDim; ++d) {
    if (!gm.isPeriodic(d))
      continue;

    for (int side = 0; side < 2; ++side) {
      if (fieldBCSet_) {
        const int type = bcField.face(d, side);
        if (type != FieldBC::periodic)
          add_bc_warning(
              std::string("dimension ") + dimNames[d] +
              " is periodic (#PERIODICITY), but the field boundary was set "
              "to '" +
              FieldBC::to_string(static_cast<FieldBC::Type>(type)) +
              "'; using 'periodic'.");
      }
      bcField.set(d, side, FieldBC::periodic);

      for (int i = 0; i < nSpeciesBC; ++i) {
        if (i < nBCsSet && pInfo.pBCsSet[i] != 0) {
          const int type = pInfo.pBCs[i].face(d, side);
          if (type != ParticleBC::periodic)
            add_bc_warning(
                std::string("dimension ") + dimNames[d] +
                " is periodic (#PERIODICITY), but the particle boundary of "
                "species " +
                std::to_string(i) + " was set to '" +
                ParticleBC::to_string(static_cast<ParticleBC::Type>(type)) +
                "'; using 'periodic'.");
        }
        pInfo.pBCs[i].set(d, side, ParticleBC::periodic);
      }
    }
  }
}

//==========================================================
// Validate boundary condition consistency across field, particles, and
// geometry. Field vs particle checks are skipped if field BC was not explicitly
// set.
void Pic::validate_bc_pairing(const Geometry& gm, bool isStandalone) {
  static const char* const dimNames[3] = { "x", "y", "z" };
  static const char* const faceNames[3][2] = { { "x-lo", "x-hi" },
                                               { "y-lo", "y-hi" },
                                               { "z-lo", "z-hi" } };

  const bool hasNonPeriodic = !gm.isAllPeriodic();

  if (isStandalone && hasNonPeriodic) {
    if (!fieldBCSet_)
      Abort("Error: #FIELDBOXBOUNDARY command is required when there are "
            "non-periodic boundaries in standalone mode.");
    if (usePIC && (pInfo.pBCsSet.empty() || pInfo.pBCsSet[0] == 0))
      Abort("Error: #PARTICLEBOXBOUNDARY command is required when there are "
            "non-periodic boundaries in standalone mode.");
  }

  const int nSpeciesBC = static_cast<int>(pInfo.pBCs.size());
  const int nBCsSet = static_cast<int>(pInfo.pBCsSet.size());
  const int nCheck = std::min(nSpeciesBC, nBCsSet);

  for (int d = 0; d < nDim; ++d) {
    const bool dimPeriodic = gm.isPeriodic(d);
    const int fLo = bcField.face(d, 0);
    const int fHi = bcField.face(d, 1);

    if (!dimPeriodic) {
      if (fLo == FieldBC::periodic)
        add_bc_warning(std::string("field boundary ") + faceNames[d][0] +
                       " is 'periodic' but #PERIODICITY is F for that "
                       "dimension.");
      if (fHi == FieldBC::periodic)
        add_bc_warning(std::string("field boundary ") + faceNames[d][1] +
                       " is 'periodic' but #PERIODICITY is F for that "
                       "dimension.");
    }
    if ((fLo == FieldBC::periodic) != (fHi == FieldBC::periodic))
      add_bc_warning(std::string("field boundary ") + dimNames[d] +
                     " is periodic on one side only; #PERIODICITY applies to "
                     "a whole dimension.");

    for (int side = 0; side < 2; ++side) {
      const auto fType = static_cast<FieldBC::Type>(bcField.face(d, side));
      const char* face = faceNames[d][side];

      if (fType == FieldBC::inflow && !inflowDefined_)
        add_bc_warning(std::string("field boundary ") + face +
                       " is 'inflow' but no #INFLOW block was given; the face "
                       "falls back to a zero-gradient copy.");

      if (fType == FieldBC::wave && !waveBC.active)
        add_bc_warning(std::string("field boundary ") + face +
                       " is 'wave' but no #WAVEBC or #TURBULENTINFLOW block "
                       "was given; the face carries no wave source.");

      for (int i = 0; i < nCheck; ++i) {
        if (pInfo.pBCsSet[i] == 0)
          continue;

        const auto pType =
            static_cast<ParticleBC::Type>(pInfo.pBCs[i].face(d, side));

        auto what = [&]() {
          return "species " + std::to_string(i) + " particle boundary " + face;
        };

        if (pType == ParticleBC::periodic && !dimPeriodic)
          add_bc_warning(what() + " is 'periodic' but #PERIODICITY is F for "
                                  "that dimension.");

        if (!fieldBCSet_)
          continue; // Field is default coupled: skip field-pairing checks.

        if (pType == ParticleBC::inflow && fType != FieldBC::inflow &&
            fType != FieldBC::fixed && fType != FieldBC::outflow &&
            fType != FieldBC::wave) {
          add_bc_warning(what() + " is 'inflow' but the field boundary is '" +
                         FieldBC::to_string(fType) +
                         "'; the injected flux has no upstream field to "
                         "match.");
        } else if (pType == ParticleBC::inflow && fType == FieldBC::outflow) {
          Print()
              << "  Note: " << what()
              << " is 'inflow' with an 'outflow' field boundary: "
              << "incoming particles will couple against floating/extrapolated "
              << "boundary fields.\n";
        }

        if (fType == FieldBC::conducting &&
            (ParticleBC::is_outflow(pType) || pType == ParticleBC::vacuum ||
             pType == ParticleBC::absorb))
          add_bc_warning(what() + " is '" + ParticleBC::to_string(pType) +
                         "' on a 'conducting' wall: particles leave through "
                         "the wall.");

        if (pType == ParticleBC::absorb && fType != FieldBC::absorb)
          add_bc_warning(what() + " is 'absorb' but the field boundary is '" +
                         FieldBC::to_string(fType) +
                         "'; only the particles are absorbed.");
      }
    }
  }

  // In hybrid PIC, only centerB is evolved; wall BCs constrain B and close
  // the ghost ring for E.
  if (useHybridPIC) {
    bool hasWall = false;
    for (int d = 0; d < nDim && !hasWall; ++d) {
      for (int side = 0; side < 2; ++side) {
        const auto t = static_cast<FieldBC::Type>(bcField.face(d, side));
        if (t == FieldBC::conducting || t == FieldBC::wave) {
          hasWall = true;
          break;
        }
      }
    }
    if (hasWall)
      Print() << "  Note: hybrid solver: only centerB is evolved, so a "
              << "conducting / wave field boundary constrains "
              << "B; for the Ohm's-law E it only closes the ghost ring "
              << "(it is not an independent constraint).\n";
  }

  if (useExplicitPIC && has_particle_face(ParticleBC::open)) {
    Abort("Error: particle boundary 'open' is not supported with explicit full "
          "PIC (#FIELDSOLVER explicit); charge-conserving entry current "
          "deposition is not implemented.");
  }

  if (discontinuityBC.active && !bcField.has(FieldBC::inflow) &&
      !has_particle_face(ParticleBC::inflow)) {
    add_bc_warning("#DISCONTINUITY is active but no field or particle boundary "
                   "face is set to 'inflow'.");
  }

  update_bc_flags();
}

//==========================================================
void Pic::post_process_param() {
  // Validate raw user input before deriving defaults or converting units.
  // These values are used in denominators and dispatch solver branches, so
  // silently correcting them can produce a run with different physics than
  // the input deck describes.
  if (nSubcycle < 1)
    Abort("Invalid #FIELDSUBCYCLE: nSubcycle must be at least 1.");
  if (fleksUseGpu) {
    if (usePIC && !useHybridPIC)
      Abort("GPU builds currently support only the standalone Hybrid PIC "
            "solver (#FIELDSOLVER hybrid). Full PIC and explicit full PIC are "
            "not ported yet.");
    if (is_body_ionosphere())
      Abort("GPU builds do not support #IONOSPHERE MI coupling yet.");
    if (fi && fi->is_init_from_swmf())
      Abort("GPU builds currently support standalone Hybrid PIC runs only "
            "(#INITFROMSWMF F).");
  }
  if (usePIC && pInfo.isRelativistic && solveEM)
    Abort("Error: relativistic #PARTICLEPUSHER is not supported with "
          "#FIELDSOLVER implicit; use explicit, hybrid, none, or "
          "ParticleTracker.");
  if (isAutoSubcycle && !useHybridPIC)
    Abort("Auto-subcycling (#FIELDSUBCYCLE isAutoSubcycle=T) is currently "
          "only supported for the hybrid PIC solver.");
  if (isAutoSubcycle && nBSubcycleMax < nSubcycle)
    Abort("Invalid #FIELDSUBCYCLE: nSubcycleMax must be >= nSubcycle.");
  if (electronGamma <= 0)
    Abort("Invalid #ELECTRONTEMPERATURE: electronGamma must be > 0.");
  if (electronDensity0In <= 0)
    Abort("Invalid #ELECTRONTEMPERATURE: electronDensity0 must be > 0.");
  if (etaHyperSI < 0)
    Abort("Invalid #HYPERRESISTIVITY: etaHyperSI must be non-negative.");
  if (etaHyperCh < 0)
    Abort("Invalid #HYPERRESISTIVITY: etaHyperCh must be non-negative.");
  if (rhoMinOhm < 0)
    Abort("Invalid #MINIMUMDENSITY: rhoMinOhm must be non-negative.");
  if (pInfo.vacuumIO < 0.0)
    Abort("Invalid #VACUUM: vacuum must be non-negative.");
  if (pInfo.mergeRatioMax <= 1.0)
    Abort("Invalid #FASTMERGE: mergeRatioMax must be > 1.0.");
  if (useHybridUpwind) {
    upwindLimiterType = limiter_type(upwindLimiter);
    if (upwindLimiterType < 0)
      Abort("Invalid #HYBRIDUPWIND: upwindLimiter must be 'upwind1', "
            "'minmod', 'vanleer', or 'mc'.");
    if (upwindCoefWhistler < 0)
      Abort("Invalid #HYBRIDUPWIND: upwindCoefWhistler must be "
            "non-negative.");
    if (!(upwindSensorFloor > 0 && upwindSensorFloor <= 1))
      Abort("Invalid #HYBRIDUPWIND: upwindSensorFloor must be in (0, 1].");
  }

  if (useElectronPressureEq) {
    if (!useHybridPIC)
      Abort("Invalid #ELECTRONPRESSURE: the evolved electron pressure "
            "equation is only supported by the hybrid PIC solver "
            "(#HYBRIDPIC T).");
    // gamma_e - 1 multiplies both the pdV term and every source term, so an
    // isothermal index would silently reduce the equation to pure advection.
    if (electronGamma <= 1.0)
      Abort("Invalid #ELECTRONPRESSURE: #ELECTRONTEMPERATURE electronGamma "
            "must be > 1 for the evolved electron pressure equation "
            "(gamma_e = 1 removes the pdV term and the heat-flux source).");
    if (electronTemperatureEV <= 0)
      Abort("Invalid #ELECTRONPRESSURE: #ELECTRONTEMPERATURE "
            "electronTemperature must be > 0 (it sets the initial Pe).");
    if (heatCondKappa0SI < 0)
      Abort("Invalid #ELECTRONPRESSURE: heatCondKappa0SI must be "
            "non-negative.");
    if (coulombLog <= 0)
      Abort("Invalid #ELECTRONPRESSURE: coulombLog must be positive.");
    if (fieldAlignedBMinSI < 0)
      Abort("Invalid #ELECTRONPRESSURE: fieldAlignedBMinSI must be "
            "non-negative.");
    if (fieldAlignedFraction < 0 || fieldAlignedFraction > 1)
      Abort("Invalid #ELECTRONPRESSURE: fieldAlignedFraction must be "
            "between 0 (isotropic) and 1 (field aligned).");
    if (heatFluxLimiter < 0)
      Abort("Invalid #ELECTRONPRESSURE: heatFluxLimiter must be "
            "non-negative.");
    if (peMin < 0)
      Abort("Invalid #ELECTRONPRESSURE: peMin must be non-negative.");
    if (peVacDensityFrac < 0.0)
      Abort("Invalid #ELECTRONPRESSURE: peVacDensityFrac must be "
            "non-negative.");

    peLimiterType = limiter_type(peAdvectionLimiter);
    if (peLimiterType < 0) {
      Abort("Invalid #ELECTRONADVECTION: peAdvectionLimiter must be "
            "'upwind1', 'minmod', 'vanleer', or 'mc'.");
    }

    if (peCompressionScheme == "exponential") {
      peCompressionExp = true;
    } else if (peCompressionScheme == "explicit") {
      peCompressionExp = false;
    } else {
      Abort("Invalid #ELECTRONADVECTION: peCompressionScheme must be "
            "'exponential' or 'explicit'.");
    }

    if (heatCondMethod != "subcycle" && heatCondMethod != "rkl2") {
      Abort("Invalid #ELECTRONCONDUCTION: heatCondMethod must be "
            "'rkl2' or 'subcycle'.");
    }
    if (nCondSubcycleMax < 1)
      Abort(
          "Invalid #ELECTRONCONDUCTION: nCondSubcycleMax must be at least 1.");

    if (collisionFactor < 0)
      Abort(
          "Invalid #ELECTRONCOLLISION: collisionFactor must be non-negative.");

    // Sized here rather than in the constructor: the command has not been
    // read when Pic is constructed.
    centerPeState.resize(n_lev_max());
    centerPeStateStar.resize(n_lev_max());
    centerPeRho.resize(n_lev_max());
    nodePeVec.resize(n_lev_max());
    nodePeRho.resize(n_lev_max());
    maxEvolvedTe_.assign(n_lev_max(), 0.0);
    centerNeutralDens.clear();
    centerNeutralDensGrids.clear();
    centerNeutralDensDMs.clear();
    centerNeutralDensFromSource_.clear();
    if (useElectronNeutralCooling) {
      centerNeutralDens.resize(n_lev_max());
      centerNeutralDensGrids.resize(n_lev_max());
      centerNeutralDensDMs.resize(n_lev_max());
      centerNeutralDensFromSource_.assign(n_lev_max(), 0);
    }
  }

  if (electronAnisoModel != "none" && electronAnisoModel != "cgl" &&
      electronAnisoModel != "le2009") {
    Abort("Invalid #ELECTRONANISO: electronAnisoModel must be "
          "'none', 'cgl', or 'le2009'.");
  }
  if (electronAnisoModel == "cgl") {
    if (!useHybridPIC || !useElectronPressureEq)
      Abort("Invalid #ELECTRONANISO: model 'cgl' requires #HYBRIDPIC T and "
            "#ELECTRONPRESSURE T.");
    if (peAnisoRatio0 <= 0.0)
      Abort("Invalid #ELECTRONANISO: peAnisoRatio0 must be positive.");
    if (peFirehoseCoef <= 0.0)
      Abort("Invalid #ELECTRONANISO: peFirehoseCoef must be positive.");
    if (peWhistlerCoef < 0.0)
      Abort("Invalid #ELECTRONANISO: peWhistlerCoef must be non-negative.");
    if (peAnisoRelaxTimeSI < 0.0 || peAnisoBaseRateSI < 0.0)
      Abort("Invalid #ELECTRONANISO: relaxation time and base rate must be "
            "non-negative.");
    if (std::abs(electronGamma - 5.0 / 3.0) > 1.0e-3) {
      Print() << "  Warning: #ELECTRONANISO 'cgl' assumes 3D gyrotropic "
                 "degrees of freedom (gamma_e = 5/3); electronGamma = "
              << electronGamma << " only scales non-CGL terms.\n";
    }
    useAnisoPe = true;
    nPeComps_ = 2;
  } else if (electronAnisoModel == "le2009") {
    if (!useHybridPIC)
      Abort("Invalid #ELECTRONANISO: model 'le2009' requires #HYBRIDPIC T.");
    if (useElectronPressureEq)
      Abort("Invalid #ELECTRONANISO: model 'le2009' is an algebraic EOS and "
            "cannot be combined with #ELECTRONPRESSURE T.");
    if (electronTemperatureEV <= 0.0)
      Abort("Invalid #ELECTRONANISO: model 'le2009' requires "
            "#ELECTRONTEMPERATURE electronTemperature > 0.");
    if (peFirehoseCoef <= 0.0)
      Abort("Invalid #ELECTRONANISO: peFirehoseCoef must be positive.");
    useLe2009Pe = true;
  }
  if (useAnisoPe || useLe2009Pe) {
    centerPeTensor.resize(n_lev_max());
  }

  if (use_body()) {
    if (is_body_sphere() && get_body_radius() <= 0)
      Abort("Invalid #BODY: radius must be positive.");

    if (grid.get_body().type() == BodyType::Region)
      Print() << grid.get_body().describe() << "\n";

    if (body_particle_bc() == ParticleBC::ambipolar) {
      if (useHybridPIC)
        Abort("Invalid #BODYBOUNDARY: particleBoundary 'ambipolar' requires "
              "kinetic electrons and is not supported with #HYBRIDPIC.");
      bool hasNegativeSpecies = false;
      if (fi) {
        for (int i = 0; i < fi->get_nS(); ++i) {
          if (fi->get_species_charge(i) < 0.0) {
            hasNegativeSpecies = true;
            break;
          }
        }
      }
      if (!hasNegativeSpecies)
        Abort("Invalid #BODYBOUNDARY: particleBoundary 'ambipolar' requires at "
              "least one kinetic species with negative charge (electrons).");
    }

    if (n_lev_max() > 1 && has_refinement_regions())
      Print() << "  Warning: #BODY has not been verified with AMR "
              << "(refinement regions are defined).\n";

    // The body has to be strictly inside the domain: a body crossing a
    // domain face (or a periodic face) would need a mask that is consistent
    // across the periodic images, which is not implemented. The invariant
    // direction of a fake-2D run (one cell) is not checked, because the body
    // necessarily extends beyond it.
    const auto plo = Geom(0).ProbLo();
    const auto phi = Geom(0).ProbHi();
    const auto& dom = Geom(0).Domain();
    Real bodyLo[3], bodyHi[3];
    get_body_bounds(bodyLo, bodyHi);
    for (int i = 0; i < nDim; i++) {
      if (dom.length(i) <= 1)
        continue;
      if (bodyLo[i] <= plo[i] || bodyHi[i] >= phi[i])
        Abort("Invalid #BODY: the body must be strictly inside the "
              "simulation domain.");
    }
  } else if (bodyBoundarySet_) {
    // #BODYBOUNDARY / #INNERBOUNDARY particle and field conditions require
    // #BODY.
    if (!usePhotochemBoundary_) {
      Print() << "  Warning: #INNERBOUNDARY is ignored because no #BODY is "
              << "defined.\n";
    } else {
      Print() << "  Warning: #INNERBOUNDARY particle and field conditions are "
              << "ignored because no #BODY is defined (photochemical boundary "
                 "remains active).\n";
    }
    body_particle_bc() = ParticleBC::absorb;
    bodyFieldBC = BodyFieldBC::linetied;
    bodyBoundarySet_ = false;
  }

  if (hasElectronBody_) {
    if (!useElectronPressureEq) {
      Print() << "  Warning: #ELECTRONBODY is ignored because "
                 "#ELECTRONPRESSURE T is not active.\n";
    }
    if (!use_body()) {
      Print() << "  Warning: #ELECTRONBODY is ignored because no #BODY is "
                 "defined.\n";
    } else if (bodyPeBC_ == ElectronBodyBC::Cold && bodyPeApplyPhotochem &&
               !usePhotochemBoundary_) {
      Print() << "  Warning: #ELECTRONBODY applyInPhotochemShell has no effect "
                 "without #BODYBOUNDARY ... photochemical.\n";
    }
  }

  if (hasElectronNeutralCooling_ && useElectronNeutralCooling &&
      !useElectronPressureEq) {
    Print() << "  Warning: #ELECTRONNEUTRALCOOLING is ignored because "
               "#ELECTRONPRESSURE T is not active.\n";
  }

  // A conducting inner body makes the *total* field tangential (see
  // project_body_B), so an intrinsic field is allowed and the combination is no
  // longer rejected here.
  if (is_body_ionosphere()) {
    if (nDim < 3)
      Abort("Invalid configuration: BodyFieldBC::ionosphere requires a 3D "
            "simulation.");
    if (!is_body_sphere())
      Abort("Invalid configuration: BodyFieldBC::ionosphere requires a "
            "spherical #BODY.");
    if (!intrinsicB_ || !intrinsicB_->use_dipole())
      Abort("Invalid configuration: BodyFieldBC::ionosphere requires #DIPOLE.");
  }

  hasRegionalResistivity_ = !regionalResistivityConfigs.empty();
  hasRegionalHyper_ = !regionalHyperResistivityConfigs.empty();

  if (hasRegionalResistivity_ || hasRegionalHyper_) {
    if (!useHybridPIC) {
      Abort("Invalid configuration: #REGIONRESISTIVITY and "
            "#REGIONHYPERRESISTIVITY "
            "are only supported for the hybrid PIC solver (#HYBRIDPIC T).");
    }
  }

  if (useHybridPIC) {
    if (hasRegionalResistivity_)
      nodeEtaRegional.resize(n_lev_max());
    if (hasRegionalHyper_)
      nodeEtaHyperRegional.resize(n_lev_max());
  }

  for (const auto& cfg : regionalResistivityConfigs) {
    if (cfg.regionStr.empty())
      Abort("Invalid #REGIONRESISTIVITY: region expression cannot be empty.");
    if (cfg.etaSI < 0.0)
      Abort("Invalid #REGIONRESISTIVITY: etaResistivitySI must be >= 0.");
  }

  for (const auto& cfg : regionalHyperResistivityConfigs) {
    if (cfg.regionStr.empty())
      Abort("Invalid #REGIONHYPERRESISTIVITY: region expression cannot be "
            "empty.");
    if (cfg.mode != "si" && cfg.mode != "grid")
      Abort("Invalid #REGIONHYPERRESISTIVITY etaHyperMode '" + cfg.mode +
            "'. Expected 'si' or 'grid'.");
    if (cfg.etaSI < 0.0)
      Abort("Invalid #REGIONHYPERRESISTIVITY: etaHyperSI must be >= 0.");
    if (cfg.ch < 0.0)
      Abort("Invalid #REGIONHYPERRESISTIVITY: etaHyperCh must be >= 0.");
  }

  fi->set_plasma_charge_and_mass(qomEl);
  nSpecies = fi->get_nS();
  // Species without a #PARTICLEBOXBOUNDARY block keep the default (coupled),
  // or inherit from species 0 if species 0 was specified.
  if (static_cast<int>(pInfo.pBCs.size()) < nSpecies) {
    pInfo.pBCs.resize(nSpecies);
    pInfo.pBCsSet.resize(nSpecies, 0);
  }

  const bool hasSpecies0 = (!pInfo.pBCsSet.empty() && pInfo.pBCsSet[0] != 0);
  if (hasSpecies0) {
    for (int i = 1; i < nSpecies; ++i) {
      if (pInfo.pBCsSet[i] == 0) {
        pInfo.pBCs[i] = pInfo.pBCs[0];
        pInfo.pBCsSet[i] = 1;
      }
    }
  }

  // If #INFLOW was omitted when #UNIFORMSTATE is present and an inflow boundary
  // or #DISCONTINUITY is active, automatically populate State 1 inflow
  // parameters from #UNIFORMSTATE so the user does not need to repeat State 1.
  if (!inflowDefined_ && fi && !fi->get_uniform_state().empty() &&
      (discontinuityBC.active || bcField.has(FieldBC::inflow) ||
       has_particle_face(ParticleBC::inflow))) {
    const auto& us = fi->get_uniform_state();
    if (static_cast<int>(us.size()) >= 5 * nSpecies) {
      inflowRho_I.resize(nSpecies);
      inflowUx_I.resize(nSpecies);
      inflowUy_I.resize(nSpecies);
      inflowUz_I.resize(nSpecies);
      inflowT_I.resize(nSpecies);
      for (int iS = 0; iS < nSpecies; ++iS) {
        const Real mass_i = (fi->get_species_mass(iS) > 0.0)
                                ? (fi->get_species_mass(iS) * cProtonMassSI)
                                : cProtonMassSI;
        const Real rhoSI = us[5 * iS + 0];
        const Real nCC = (mass_i > 0.0) ? (rhoSI / (1.0e6 * mass_i)) : 0.0;
        inflowRho_I[iS] = nCC;
        inflowUx_I[iS] =
            (rhoSI > 0.0) ? ((us[5 * iS + 1] / rhoSI) * 1.0e-3) : 0.0;
        inflowUy_I[iS] =
            (rhoSI > 0.0) ? ((us[5 * iS + 2] / rhoSI) * 1.0e-3) : 0.0;
        inflowUz_I[iS] =
            (rhoSI > 0.0) ? ((us[5 * iS + 3] / rhoSI) * 1.0e-3) : 0.0;
        inflowT_I[iS] =
            (nCC > 0.0) ? (us[5 * iS + 4] / (nCC * 1.0e6 * cBoltzmannSI)) : 0.0;
      }
      inflowDefined_ = true;
    }
  }

  fsolver.mode = (useUpwindE && !fsolver.useLaggedLimiter && limiterThetaE != 0)
                     ? FieldSolverMode::NewtonKrylov
                     : FieldSolverMode::GMRES;

  // Classify species: in semi-implicit full PIC, negative charge -> implicit
  // In hybrid PIC, only the ions carry particles. Any remaining
  // negative-charge species is only a fluid-electron slot (e.g. the species 0
  // that the #CHEMISTRY / #RECOMBINATION source terms require): it never gets
  // particles, is never pushed and does not enter the ion charge density.
  // The charge comes from fi because the particle containers do not exist yet
  // when the parameters are post-processed.
  kineticSpecies_.clear();
  iElectron_ = -1;
  for (int i = 0; i < nSpecies; ++i) {
    if (useHybridPIC && fi->get_species_charge(i) < 0) {
      if (iElectron_ < 0)
        iElectron_ = i;
    } else {
      kineticSpecies_.push_back(i);
    }
  }

  // Cross-solver command validation
  if (fieldSolverMode != PicSolverMode::Implicit) {
    if (hasDiscretization_)
      Abort("Invalid command: #DISCRETIZATION is only valid for implicit full "
            "PIC (#FIELDSOLVER implicit).");
    if (hasEFieldSolver_)
      Abort("Invalid command: #EFIELDSOLVER is only valid for implicit full "
            "PIC (#FIELDSOLVER implicit).");
  } else if (fsolver.coefDiff > 0.0 && !momentFluidParam.use && tc &&
             tc->get_dt_mode() == TimeCtr::AdaptiveDtMode::Physics &&
             tc->get_cfl() > 0.0) {
    Print() << "  Warning: physics adaptive dt assumes ratioDivC2C == 0; "
               "nonzero ratioDivC2C ("
            << fsolver.coefDiff
            << ") introduces electrostatic cooling at large c'*dt/dx.\n";
  }

  if (fieldSolverMode != PicSolverMode::Hybrid) {
    if (hasHallTerm_)
      Abort("Invalid command: #HALLTERM is only valid for hybrid PIC "
            "(#FIELDSOLVER hybrid).");
    if (hasResistivity_)
      Abort("Invalid command: #RESISTIVITY is only valid for hybrid PIC "
            "(#FIELDSOLVER hybrid).");
    if (hasHyperResistivity_)
      Abort("Invalid command: #HYPERRESISTIVITY is only valid for hybrid PIC "
            "(#FIELDSOLVER hybrid).");
    if (hasHybridUpwind_)
      Abort("Invalid command: #HYBRIDUPWIND is only valid for hybrid PIC "
            "(#FIELDSOLVER hybrid).");
    if (hasElectronPressure_)
      Abort("Invalid command: electron pressure commands (#ELECTRON*) are only "
            "valid for hybrid PIC (#FIELDSOLVER hybrid).");
    if (hasMinimumDensity_)
      Abort("Invalid command: #MINIMUMDENSITY is only valid for hybrid PIC "
            "(#FIELDSOLVER hybrid).");
  }

  if (fieldSolverMode == PicSolverMode::Implicit ||
      fieldSolverMode == PicSolverMode::None) {
    if (hasFieldIntegrator_)
      Abort("Invalid command: #FIELDINTEGRATOR is only valid for explicit full "
            "PIC or hybrid PIC.");
    if (hasFieldSubcycle_)
      Abort("Invalid command: #FIELDSUBCYCLE is only valid for explicit full "
            "PIC or hybrid PIC.");
  }

  // May change theta, which is printed below.
  init_moment_fluid();

  // Convert input units to normalized code units and configure solver branches.
  if (fieldSolverMode == PicSolverMode::Explicit) {
    if (fieldIntegrator.empty())
      fieldIntegrator = "leapfrog";
    if (fieldIntegrator != "leapfrog" && fieldIntegrator != "pc" &&
        fieldIntegrator != "rk2")
      Abort("Invalid #FIELDINTEGRATOR '" + fieldIntegrator +
            "' for explicit full PIC. Expected 'leapfrog' or 'pc'.");
    usePredictorCorrector =
        (fieldIntegrator == "pc" || fieldIntegrator == "rk2");
    Print() << "  fieldSolverMode: explicit\n"
            << "  fieldIntegrator: " << fieldIntegrator
            << (usePredictorCorrector ? " (2nd-order Predictor-Corrector)"
                                      : " (leapfrog)")
            << "\n"
            << "  fieldSubcycle: " << nSubcycle << "\n";
  } else if (fieldSolverMode == PicSolverMode::Hybrid) {
    if (fieldIntegrator.empty())
      fieldIntegrator = "ssprk3";
    if (fieldIntegrator != "rk4" && fieldIntegrator != "ssprk3" &&
        fieldIntegrator != "rk4-pc" && fieldIntegrator != "pc-rk4" &&
        fieldIntegrator != "ssprk3-pc" && fieldIntegrator != "pc-ssprk3")
      Abort("Invalid #FIELDINTEGRATOR '" + fieldIntegrator +
            "' for hybrid PIC. Expected 'rk4', 'ssprk3', 'rk4-pc', or "
            "'ssprk3-pc'.");
    if (etaHyperMode != "si" && etaHyperMode != "grid")
      Abort("Invalid #HYPERRESISTIVITY etaHyperMode '" + etaHyperMode +
            "'. Expected 'si' or 'grid'.");

    usePredictorCorrector =
        (fieldIntegrator == "rk4-pc" || fieldIntegrator == "pc-rk4" ||
         fieldIntegrator == "ssprk3-pc" || fieldIntegrator == "pc-ssprk3");
    useRK4 = (fieldIntegrator == "rk4" || fieldIntegrator == "rk4-pc" ||
              fieldIntegrator == "pc-rk4");
    Print() << "  fieldSolverMode: hybrid\n"
            << "  fieldIntegrator: " << fieldIntegrator
            << (usePredictorCorrector ? " (2nd-order Predictor-Corrector)" : "")
            << "\n"
            << "  fieldSubcycle: " << nSubcycle << "\n";
    if (electronTemperatureEV > 0) {
      Real unormSI = fi->get_unorm_si();
      electronTemperature = electronTemperatureEV * cUnitChargeSI /
                            (cProtonMassSI * unormSI * unormSI);
      Print() << "  electronTemperature: " << electronTemperatureEV
              << " [eV] -> " << electronTemperature << " [code units]\n";
    }

    if (rhoMinOhm <= 0)
      rhoMinOhm = 0.0; // resolved to 1e-6*electronDensity0 on first advance
  } else if (fieldSolverMode == PicSolverMode::Implicit) {
    Print() << "  fieldSolverMode: "
            << (useCompositeSolver
                    ? "implicit1"
                    : (isCompositeAuto ? "implicit (implicit1 with AMR)"
                                       : "implicit"))
            << " (theta = " << fsolver.theta << ")\n";
  } else {
    Print() << "  fieldSolverMode: none (particle tracer / static field)\n";
  }
  // report_bc_warnings() is called by Domain after BC autofill and validation.
}

//==========================================================
void Pic::finalize_units_conversion() {
  // Convert input units to code units using normalization factors from fi.
  convert_resistivity();
  convert_electron_density0();
  convert_electron_heat_conduction();
  convert_electron_collision();
  convert_electron_aniso();
  convert_electron_body();
  convert_electron_neutral_cooling();
  convert_inflow_state();
  convert_intrinsic_B();
  convert_ionosphere_emission();
  convert_body_reservoir();
  waveBC.convert_units(fi);
  if (!parts.empty()) {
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
    // Wait for nodeFluid (set in set_ic() or read_restart()) so uninterrupted
    // and restarted runs use the same sampling path; still initializes now on
    // multi-session #RUN updates where nodeFluid is already ready.
    ensure_wave_bc_initialized(false);
  }
  discontinuityBC.convert_and_validate(fi, Geom(0), nDim, is_fake_2d(),
                                       useHybridPIC, electronTemperature,
                                       electronDensity0, electronGamma);
}

//==========================================================
void Pic::convert_ionosphere_emission() {
  auto& ie = ionoEmission;
  if (!ie.use)
    return;
  const Real unormSI = fi->get_unorm_si();
  const Real tFactor = cBoltzmannSI / (cProtonMassSI * unormSI * unormSI);
  const int nS = fi->get_nS();
  ie.vth.assign(nS, 0.0);
  Print() << "  #IONOSPHEREEMISSION: r = " << ie.radiusSI / 1e3
          << " km, profile noon/night = " << ie.noon << "/" << ie.night << ", "
          << ie.nPPC << " particles per cell and step\n";
  for (int iS = 0; iS < nS; iS++) {
    const Real mass = fi->get_species_mass(iS);
    ie.vth[iS] = mass > 0 ? std::sqrt(ie.tempSI[iS] * tFactor / mass) : 0.0;
    const bool isElectron = fi->get_species_charge(iS) < 0;
    Print() << "    species " << iS << ": "
            << (isElectron ? std::string("the charge of the injected ions")
                           : std::to_string(ie.rateSI[iS]) + " /s")
            << ", T = " << ie.tempSI[iS] << " K\n";
  }
}

//==========================================================
void Pic::convert_body_reservoir() {
  auto& br = bodyReservoir;
  if (!br.use)
    return;
  const Real si2noL = fi->get_Si2NoL();
  br.rMax = br.rMaxSI * si2noL;
  br.rMin = (br.rMinSI > 0.0) ? (br.rMinSI * si2noL)
                              : (is_body_sphere() ? get_body_radius() : 0.0);
  if (!use_body() && br.rMinSI <= 0.0) {
    Abort("Invalid #BODYRESERVOIR: specify positive innerRadius or #BODY.");
  }
  if (br.rMax <= br.rMin) {
    Abort("Invalid #BODYRESERVOIR: outerRadius must exceed innerRadius / "
          "#BODY radius.");
  }

  const Real nFactor = 1.0e6 * cProtonMassSI * fi->get_Si2NoRho();
  const Real unormSI = fi->get_unorm_si();
  const Real tFactor = cBoltzmannSI / (cProtonMassSI * unormSI * unormSI);
  const int nS = fi->get_nS();
  br.nFloor.assign(nS, 0.0);
  br.vth.assign(nS, 0.0);

  Print() << "  #BODYRESERVOIR: r = [" << br.rMin * fi->get_No2SiL() / 1e3
          << ", " << br.rMaxSI / 1e3 << "] km"
          << ", tau = " << br.tauSI << " s"
          << ", targetPPC = " << br.targetPPC
          << ", velocityMode = " << (br.outwardVel ? "outward" : "isotropic")
          << "\n";
  for (int iS = 0; iS < nS; iS++) {
    br.nFloor[iS] = br.nFloorSI[iS] * nFactor;
    const Real mass = fi->get_species_mass(iS);
    br.vth[iS] = mass > 0 ? std::sqrt(br.tempSI[iS] * tFactor / mass) : 0.0;
    const bool isElectron = fi->get_species_charge(iS) < 0;
    Print() << "    species " << iS << ": "
            << (isElectron ? std::string("the charge of the injected ions")
                           : std::to_string(br.nFloorSI[iS]) + " /cc")
            << ", T = " << br.tempSI[iS] << " K\n";
  }
}

//==========================================================
void Pic::convert_intrinsic_B() {
  if (intrinsicB_ == nullptr)
    return;

  if (!intrinsicB_->is_active()) {
    // Neither model was actually requested; drop the object so that every
    // consumer keeps its fast path.
    intrinsicB_.reset();
    return;
  }

  const Real bodyCenterTmp[3] = { get_body_center()[ix_],
                                  get_body_center()[iy_],
                                  get_body_center()[iz_] };

  intrinsicB_->convert_units(
      fi->get_Si2NoB(), fi->get_Si2NoL(), fi->get_Si2NoV(),
      fi->get_rPlanet_SI(), bodyCenterTmp,
      is_body_sphere() ? get_body_radius() : Real(0.0), use_body(), nDim);

  Print() << intrinsicB_->describe() << "\n";

#ifdef _MI_COUPLING_
  if (is_body_ionosphere()) {
    init_ionosphere();
  }
#endif
}

//==========================================================
void Pic::convert_resistivity() {
  if (!useHybridPIC)
    return;

  const Real Si2NoV = fi->get_Si2NoV();
  const Real Si2NoL = fi->get_Si2NoL();

  // Resistive term eta*J: [eta] = [U]*[L], so
  // eta_code = 4*pi * eta_SI * Si2NoV * Si2NoL.
  if (etaResistivitySI > 0) {
    etaResistivity = fourPI * etaResistivitySI * Si2NoV * Si2NoL;
    Print() << "  etaResistivity: " << etaResistivitySI << " [m^2/s] -> "
            << etaResistivity << " [code units]"
            << "  (Si2NoV = " << Si2NoV << ", Si2NoL = " << Si2NoL << ")\n";
  }

  // Hyper-resistive term eta_h*nabla^2 J: [eta_h] = [U]*[L]^3, so
  // eta_h_code = 4*pi * eta_h_SI * Si2NoV * Si2NoL^3. A single physical value
  // is used on every level (the same choice as grid mode in update_B_hybrid).
  if (etaHyperSI > 0 && etaHyperMode == "si") {
    const Real etaHyper = fourPI * etaHyperSI * Si2NoV * std::pow(Si2NoL, 3);
    for (int iLev = 0; iLev < n_lev_max(); ++iLev)
      etaHyperLev[iLev] = etaHyper;
    Print() << "  etaHyper: " << etaHyperSI << " [m^4/s, si] -> " << etaHyper
            << " [code units]\n";
  }

  // Regional resistivity
  for (auto& cfg : regionalResistivityConfigs) {
    if (cfg.etaSI > 0) {
      cfg.etaCode = fourPI * cfg.etaSI * Si2NoV * Si2NoL;
      Print() << "  regionalResistivity [" << cfg.regionStr
              << "]: " << cfg.etaSI << " [m^2/s] -> " << cfg.etaCode
              << " [code units]\n";
    }
  }

  // Regional hyper-resistivity (si mode)
  for (auto& cfg : regionalHyperResistivityConfigs) {
    cfg.etaLev.resize(n_lev_max(), 0.0);
    if (cfg.etaSI > 0 && cfg.mode == "si") {
      const Real etaHyper = fourPI * cfg.etaSI * Si2NoV * std::pow(Si2NoL, 3);
      for (int iLev = 0; iLev < n_lev_max(); ++iLev)
        cfg.etaLev[iLev] = etaHyper;
      Print() << "  regionalHyper [" << cfg.regionStr << "]: " << cfg.etaSI
              << " [m^4/s, si] -> " << etaHyper << " [code units]\n";
    }
  }

  // Guard against uninitialized normalization producing non-positive
  // coefficients.
  if ((etaResistivitySI > 0 && !(etaResistivity > 0)) ||
      (etaHyperSI > 0 && etaHyperMode == "si" &&
       (etaHyperLev.empty() || !(etaHyperLev[0] > 0)))) {
    Abort("Pic::convert_resistivity: the SI->code conversion produced a "
          "non-positive resistivity. Check the normalization "
          "(#NORMALIZATION lNormSI / uNormSI).");
  }

  for (const auto& cfg : regionalResistivityConfigs) {
    if (cfg.etaSI > 0 && !(cfg.etaCode > 0)) {
      Abort("Pic::convert_resistivity: #REGIONRESISTIVITY produced a "
            "non-positive resistivity. Check the normalization "
            "(#NORMALIZATION).");
    }
  }
  for (const auto& cfg : regionalHyperResistivityConfigs) {
    if (cfg.etaSI > 0 && cfg.mode == "si" &&
        (cfg.etaLev.empty() || !(cfg.etaLev[0] > 0))) {
      Abort("Pic::convert_resistivity: #REGIONHYPERRESISTIVITY produced a "
            "non-positive hyper-resistivity. Check the normalization "
            "(#NORMALIZATION).");
    }
  }
}

//==========================================================
void Pic::convert_electron_density0() {
  // Convert electron density from amu/cc to code units.
  electronDensity0 =
      electronDensity0In * 1.0e6 * cProtonMassSI * fi->get_Si2NoRho();

  // Auto density floor in code units.
  if (rhoMinOhm <= 0)
    rhoMinOhm = 1.0e-6 * electronDensity0;

  Print() << "  electronDensity0: " << electronDensity0In << " [amu/cc] -> "
          << electronDensity0
          << " [code units]  (Si2NoRho = " << fi->get_Si2NoRho() << ")\n";
}

//==========================================================
// SI -> code conversion of the Spitzer electron heat conduction coefficient.
//
// The heat flux is q = -kappa * grad(Te) with kappa = kappa0 * Te^2.5, so
//   [kappa] = [energy flux] / ([T]^3.5 / [L]) = [EnergyDens]*[U]*[L]/[T]^3.5
// (the same expression BATSRUS uses in ModHeatConduction.f90). In FLEKS code
// units the energy density is rho*U^2 and the temperature is carried as
// k_B*T/m_p in units of uNorm^2 (see the electronTemperature conversion
// above), hence
//   Si2No(EnergyDens) = Si2NoRho * Si2NoV^2
//   Si2No(T)          = cBoltzmannSI / (cProtonMassSI * uNormSI^2)
void Pic::convert_electron_heat_conduction() {
  if (!useElectronPressureEq)
    return;

  const Real Si2NoV = fi->get_Si2NoV();
  const Real Si2NoL = fi->get_Si2NoL();
  const Real Si2NoRho = fi->get_Si2NoRho();
  const Real uNormSI = fi->get_unorm_si();

  const Real Si2NoEnergyDens = Si2NoRho * Si2NoV * Si2NoV;
  const Real Si2NoTemperature =
      cBoltzmannSI / (cProtonMassSI * uNormSI * uNormSI);

  const Real kappa0SI = heatCondKappa0SI * (20.0 / coulombLog);
  heatCondKappa0 = kappa0SI * Si2NoEnergyDens * Si2NoV * Si2NoL /
                   std::pow(Si2NoTemperature, 3.5);

  // heatCondKappa0SI = 0 is legitimate: it switches the electron heat flux
  // off and leaves advection + pdV. Only a positive input that converts to a
  // non-positive code value is an error.
  // Minimum field strength for the field-aligned direction to be meaningful.
  // Without it a globally unmagnetized run still carries round-off level B,
  // whose normalised direction is arbitrary and would silently steer the heat
  // flux along a noise direction.
  fieldAlignedBMin = fieldAlignedBMinSI * fi->get_Si2NoB();

  if (heatCondKappa0SI > 0 && !(heatCondKappa0 > 0))
    Abort("Pic::convert_electron_heat_conduction: the SI->code conversion "
          "produced a non-positive heat conduction coefficient. Check the "
          "normalization (#NORMALIZATION lNormSI / uNormSI).");

  Print() << "  electron heat conduction: kappa0 = " << heatCondKappa0SI
          << " [W/(m K^(7/2))] * (20/coulombLog = " << 20.0 / coulombLog
          << ") -> " << heatCondKappa0 << " [code units]\n";
  Print() << "    gamma_e = " << electronGamma
          << (fieldAlignedConduction
                  ? std::string(", field aligned (fraction ") +
                        std::to_string(fieldAlignedFraction) + ")"
                  : std::string(", isotropic"))
          << (heatFluxLimiter > 0 ? ", free-streaming limiter " +
                                        std::to_string(heatFluxLimiter)
                                  : ", no heat-flux limiter")
          << ", peVacDensityFrac = " << peVacDensityFrac << "\n";
}

//==========================================================
// SI -> code conversion of the electron-ion thermal equilibration coefficient
// following the BATSRUS Braginskii formulation.
void Pic::convert_electron_collision() {
  if (!useElectronPressureEq || !useHeatExchange)
    return;

  const Real Si2NoV = fi->get_Si2NoV();
  const Real Si2NoL = fi->get_Si2NoL();
  const Real Si2NoRho = fi->get_Si2NoRho();
  const Real uNormSI = fi->get_unorm_si();

  const Real reducedMassSI =
      (cElectronMassSI * cProtonMassSI) / (cElectronMassSI + cProtonMassSI);
  const Real twoPiKB = 2.0 * dPI * cBoltzmannSI;
  const Real e2OverEps = (cUnitChargeSI * cUnitChargeSI) / cEps0SI;

  const Real coefSI = coulombLog * (std::sqrt(reducedMassSI) / cProtonMassSI) *
                      (e2OverEps * e2OverEps) / (3.0 * std::pow(twoPiKB, 1.5));

  const Real Si2NoT = Si2NoL / Si2NoV;
  const Real No2SiN = 1.0 / (Si2NoRho * cProtonMassSI);
  const Real Si2NoTemperature =
      cBoltzmannSI / (cProtonMassSI * uNormSI * uNormSI);

  collisionCoefEi = 2.0 * collisionFactor * coefSI * No2SiN *
                    std::pow(Si2NoTemperature, 1.5) / Si2NoT;

  Print() << "  electron-ion collision (heat exchange): factor = "
          << collisionFactor << ", coulombLog = " << coulombLog
          << " -> collisionCoefEi = " << collisionCoefEi << " [code units]\n";
}

//==========================================================
// SI -> code conversion for anisotropic electron pressure (#ELECTRONANISO).
void Pic::convert_electron_aniso() {
  if (!useAnisoPe && !useLe2009Pe)
    return;

  fieldAlignedBMin = fieldAlignedBMinSI * fi->get_Si2NoB();
  const Real Si2NoT = fi->get_Si2NoL() / fi->get_Si2NoV();
  peAnisoRelaxTime = peAnisoRelaxTimeSI * Si2NoT;
  peAnisoBaseRate = peAnisoBaseRateSI / Si2NoT;
  le2009B0 = (le2009B0SI > 0.0) ? (le2009B0SI * fi->get_Si2NoB()) : 0.0;

  if (useAnisoPe) {
    Print() << "  electron pressure anisotropy (cgl): Tperp/Tpar0 = "
            << peAnisoRatio0
            << ", instabilityLimit = " << (usePeInstabilityLimit ? "T" : "F")
            << ", firehoseCoef = " << peFirehoseCoef
            << ", whistlerCoef = " << peWhistlerCoef
            << ", relaxTime = " << peAnisoRelaxTimeSI << " [s]"
            << ", baseRate = " << peAnisoBaseRateSI << " [1/s]\n";
  } else if (useLe2009Pe) {
    Print() << "  electron pressure anisotropy (le2009): B0 = "
            << (le2009B0SI > 0.0 ? std::to_string(le2009B0SI) + " [T]"
                                 : std::string("auto (mean |B|)"))
            << ", firehoseLimit = " << (usePeInstabilityLimit ? "T" : "F")
            << "\n";
  }
}

//==========================================================
// SI -> code conversion for inner-body electron pressure BC (#ELECTRONBODY).
void Pic::convert_electron_body() {
  if (!useElectronPressureEq || bodyPeBC_ != ElectronBodyBC::Cold)
    return;

  const Real unormSI = fi->get_unorm_si();
  bodyElectronTemp =
      bodyElectronTempEV * cUnitChargeSI / (cProtonMassSI * unormSI * unormSI);
  const Real Si2NoT = fi->get_Si2NoL() / fi->get_Si2NoV();
  bodyPePhotochemRelax =
      (bodyPePhotochemRelaxSI > 0.0) ? (bodyPePhotochemRelaxSI * Si2NoT) : 0.0;
  Print() << "  #ELECTRONBODY: cold, bodyTeEV = " << bodyElectronTempEV
          << " [eV] -> " << bodyElectronTemp << " [code units]";
  if (bodyPeApplyPhotochem) {
    Print() << ", applyInPhotochemShell = T, photochemRelaxTimeSI = "
            << bodyPePhotochemRelaxSI << " [s]";
  }
  Print() << "\n";
}

//==========================================================
// Validate & convert #ELECTRONNEUTRALCOOLING neutral temperatures to code
// units.
void Pic::convert_electron_neutral_cooling() {
  if (!useElectronPressureEq || !useElectronNeutralCooling)
    return;

  if (!fi || fi->get_n_exo_component() <= 0 ||
      fi->get_exosphere_type() == "None") {
    Abort("Invalid #ELECTRONNEUTRALCOOLING: requires #EXOSPHERE with "
          "nComponent > 0.");
  }
  if (nEnCoolingSpecies != fi->get_n_exo_component()) {
    Abort("Invalid #ELECTRONNEUTRALCOOLING: nCoolingSpecies (" +
          std::to_string(nEnCoolingSpecies) +
          ") does not match #EXOSPHERE nComponent (" +
          std::to_string(fi->get_n_exo_component()) + ").");
  }

  const Real unormSI = fi->get_unorm_si();
  const Real kToCodeT = cBoltzmannSI / (cProtonMassSI * unormSI * unormSI);
  hasActiveEnCoolingSpecies_ = false;
  std::string spSummary = "[";
  for (int iC = 0; iC < nEnCoolingSpecies; ++iC) {
    if (iC > 0)
      spSummary += ", ";
    const auto tag =
        static_cast<NeutralCoolingSpecies>(enCoolingSpeciesTag_[iC]);
    if (tag == NeutralCoolingSpecies::CO2) {
      spSummary += "CO2";
    } else if (tag == NeutralCoolingSpecies::O) {
      spSummary += "O";
    } else if (tag == NeutralCoolingSpecies::H) {
      spSummary += "H";
    } else if (tag == NeutralCoolingSpecies::H2O) {
      spSummary += "H2O";
    } else {
      spSummary += "none";
    }
    if (enCoolingSpeciesTag_[iC] != 0) {
      const Real tK = fi->get_exo_T0(iC);
      if (tK <= 0.0) {
        Abort("Invalid #ELECTRONNEUTRALCOOLING: #EXOSPHERE T0 for component " +
              std::to_string(iC) + " must be positive (got " +
              std::to_string(tK) + " K).");
      }
      enCoolingTnK_[iC] = tK;
      enCoolingTnCode_[iC] = tK * kToCodeT;
      hasActiveEnCoolingSpecies_ = true;
    } else {
      enCoolingTnK_[iC] = 0.0;
      enCoolingTnCode_[iC] = 0.0;
    }
  }
  spSummary += "]";

  // Drop any cached neutral densities from a prior #RUN session so edits to
  // #EXOSPHERE or #ELECTRONNEUTRALCOOLING on an unchanged mesh take effect.
  centerNeutralDens.clear();
  centerNeutralDensGrids.clear();
  centerNeutralDensDMs.clear();
  centerNeutralDensFromSource_.clear();
  centerNeutralDens.resize(n_lev_max());
  centerNeutralDensGrids.resize(n_lev_max());
  centerNeutralDensDMs.resize(n_lev_max());
  centerNeutralDensFromSource_.assign(n_lev_max(), 0);

  Print() << "  #ELECTRONNEUTRALCOOLING: factor = " << enCoolingFactor
          << ", includeInelastic = " << (enCoolingIncludeInelastic ? "T" : "F")
          << ", species = " << spSummary << "\n";
}

//==========================================================
// #INFLOW (rho [1/cc], ux/uy/uz [km/s], T [K]) -> code units.
// See PARAM.XML for the per-species blocks and the inheritance rule.
void Pic::convert_inflow_state() {
  if (!inflowDefined_)
    return;

  const int nBlock = static_cast<int>(inflowRho_I.size());
  if (nBlock == 0)
    return;

  if (nBlock > nSpecies)
    Print() << "  Warning: #INFLOW declares " << nBlock
            << " species blocks but "
            << "#PLASMA only defines " << nSpecies
            << "; the extra blocks are ignored.\n";

  // Conversion factors: rho [amu/cc], u [km/s], T [K] -> code units.
  const Real Si2NoRho = fi->get_Si2NoRho();
  const Real rhoFactor = 1.0e6 * cProtonMassSI * Si2NoRho;
  const Real vFactor = 1.0e3 * fi->get_Si2NoV();
  const Real unormSI = fi->get_unorm_si();
  const Real tFactor = cBoltzmannSI / (cProtonMassSI * unormSI * unormSI);

  Vector<FluidInterfaceParameters::InflowVel> stateVec(nSpecies);

  for (int iS = 0; iS < nSpecies; ++iS) {
    // Species beyond the last declared block reuse that block, so a single
    // block still describes a uniform multi-species upstream plasma.
    const int iB = std::min(iS, nBlock - 1);

    const Real rho = inflowRho_I[iB] * rhoFactor;
    const Real T = inflowT_I[iB] * tFactor;

    stateVec[iS].nDens = rho;
    stateVec[iS].ux = inflowUx_I[iB] * vFactor;
    stateVec[iS].uy = inflowUy_I[iB] * vFactor;
    stateVec[iS].uz = inflowUz_I[iB] * vFactor;
    stateVec[iS].vth = 0.0;

    if (rho <= 0)
      continue; // species is not injected at the inflow face

    // vth is the 1-D thermal std sigma = sqrt(kT/m), with the species mass in
    // proton units from the fluid interface (parts[] is built later).
    const Real mass_i = (iS < fi->get_nS() && fi->get_species_mass(iS) > 0.0)
                            ? fi->get_species_mass(iS)
                            : 1.0;
    if (T > 0)
      stateVec[iS].vth = std::sqrt(T / mass_i);

    Print() << "  #INFLOW species " << iS << " (code units):"
            << " n=" << rho << " u=(" << stateVec[iS].ux << ","
            << stateVec[iS].uy << "," << stateVec[iS].uz << ")"
            << " vth=" << stateVec[iS].vth << "\n";
  }

  fi->set_inflow_state(stateVec);
  fi->set_inflow_defined(true);

  // A non-neutral injected mixture drives a spurious sheath at the inflow
  // face, so warn about it -- but only when the electrons are kinetic.
  bool hasElectronSpecies = false;
  for (int iS = 0; iS < nSpecies; ++iS) {
    if (iS < fi->get_nS() && fi->get_species_charge(iS) < 0.0)
      hasElectronSpecies = true;
  }

  if (nSpecies > 1 && !useHybridPIC && hasElectronSpecies) {
    Real netCharge = 0.0, totalN = 0.0;
    for (int iS = 0; iS < nSpecies && iS < fi->get_nS(); ++iS) {
      const Real ni = stateVec[iS].nDens / rhoFactor; // back to /cc
      if (ni <= 0)
        continue;
      netCharge += fi->get_species_charge(iS) * ni;
      totalN += ni;
    }

    if (totalN > 0 &&
        std::abs(netCharge) > 1e-4 * std::max(totalN, std::abs(netCharge)))
      Print() << "  Warning: the #INFLOW mixture is not charge neutral: "
              << "sum(q_i*n_i) = " << netCharge
              << " e/cc vs sum(n_i) = " << totalN << " /cc.\n";
  }
}
