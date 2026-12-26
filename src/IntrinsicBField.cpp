#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>

#include "Constants.h"
#include "IntrinsicBField.h"

using namespace amrex;

namespace {
constexpr Real cDegToRad = dPI / 180.0;
// Below this sin(theta), switch to the exact phi-independent polar limit in
// Cartesian GEO (close to double-precision rotation roundoff).
constexpr Real cThetaSinMin = 1.0e-12;
// nanotesla -> tesla, the unit of #DIPOLE / #CRUSTALFIELD input.
constexpr Real cNTToT = 1.0e-9;
} // namespace

//==========================================================
void IntrinsicBField::read_dipole(Real bEqNT, Real thetaDeg, Real phiDeg,
                                  Real rRefSI, bool isLine2D) {
  useDipole_ = true;
  isLine2D_ = isLine2D;
  bEqNT_ = bEqNT;
  thetaDeg_ = thetaDeg;
  phiDeg_ = phiDeg;
  rRefSI_ = rRefSI;
}

//==========================================================
void IntrinsicBField::read_crustal(const std::string &fileName, int nMax) {
  fileName_ = fileName;
  nMax_ = nMax;
}

//==========================================================
void IntrinsicBField::set_crustal_orientation(Real meridianGeoDeg,
                                              Real rotAxisThetaDeg,
                                              Real rotAxisPhiDeg, Real rRefSI) {
  meridianGeoDeg_ = meridianGeoDeg;
  rotAxisThetaDeg_ = rotAxisThetaDeg;
  rotAxisPhiDeg_ = rotAxisPhiDeg;
  crustalRRefSI_ = rRefSI;
}

//==========================================================
// Read the spherical harmonic coefficients from the crustal field file,
// matching the latest layout in BATSRUS ModUserMars:
// - 3 header lines (skipped)
// - For each degree i = 1..n:
//     one 'n m value' triple for g(i,0) followed by a g/h pair for each m
//     = 1..i.
//
// Only rank 0 touches the file; the result is broadcast so that every rank
// holds an identical copy.
//==========================================================
void IntrinsicBField::read_coefficients() {
  const int n = nMax_;
  const long nCoef = static_cast<long>(n) * n;

  std::vector<Real> c(nCoef, 0.0), d(nCoef, 0.0);
  int nRead = 0;

  if (ParallelDescriptor::IOProcessor()) {
    std::ifstream inFile(fileName_);
    if (!inFile.is_open()) {
      Abort("IntrinsicBField: cannot open the crustal field file '" +
            fileName_ + "'.");
    }

    std::string line;
    // Skip the three header lines.
    for (int i = 0; i < 3 && std::getline(inFile, line); ++i) {
    }
    // Then, per degree i = 1..n, one 'n m value' triple for g(i,0) followed
    // by a g/h pair for every m = 1..i.
    for (int iRow = 1; iRow <= n; ++iRow) {
      int nn = -1, mm = -1;
      Real val = 0.0;
      if (!(inFile >> nn >> mm >> val))
        break;
      // Degrees 1..n-1 feed the evaluation, which loops n = 0..n-1 exactly
      // like the reference implementation; the last row of the file is
      // therefore skipped, again like the reference.
      if (nn >= 1 && nn < n && mm == 0)
        c[nn * n + 0] = val;
      for (int m = 1; m <= iRow; ++m) {
        if (!(inFile >> nn >> mm >> val))
          break;
        const int absM_c = std::abs(mm);
        if (nn >= 1 && nn < n && absM_c >= 0 && absM_c < n)
          c[nn * n + absM_c] = val;
        if (!(inFile >> nn >> mm >> val))
          break;
        const int absM_d = std::abs(mm);
        if (nn >= 1 && nn < n && absM_d >= 0 && absM_d < n)
          d[nn * n + absM_d] = val;
      }
      ++nRead;
    }
    inFile.close();
  }

  ParallelDescriptor::Bcast(&nRead, 1, ParallelDescriptor::IOProcessorNumber());
  if (nRead == 0) {
    Abort("IntrinsicBField: no coefficient was read from '" + fileName_ +
          "'. Check nMax against the file layout.");
  }

  coefC_.resize(nCoef);
  coefD_.resize(nCoef);
  ParallelDescriptor::Bcast(c.data(), nCoef,
                            ParallelDescriptor::IOProcessorNumber());
  ParallelDescriptor::Bcast(d.data(), nCoef,
                            ParallelDescriptor::IOProcessorNumber());
  for (long i = 0; i < nCoef; ++i) {
    coefC_[i] = c[i];
    coefD_[i] = d[i];
  }
}

//==========================================================
void IntrinsicBField::convert_units(Real si2NoB, Real si2NoL, Real si2NoV,
                                    Real rPlanetSI, const Real *bodyCenterCode,
                                    Real bodyRadiusCode, bool useBody,
                                    int nDim) {
  nDim_ = nDim;
  rPlanetCode_ = rPlanetSI * si2NoL;

  const bool hasBodyRadius = useBody && bodyRadiusCode > 0.0;
  const bool needsPlanetRadius =
      (nMax_ > 0 && crustalRRefSI_ <= 0.0) ||
      (useDipole_ && rRefSI_ <= 0.0 && !hasBodyRadius);
  if (needsPlanetRadius && !(rPlanetCode_ > 0.0)) {
    Abort("IntrinsicBField: the planetary radius is not positive; check "
          "#PLANETRADIUS and #NORMALIZATION.");
  }
  crustalRRefCode_ =
      (crustalRRefSI_ > 0.0) ? crustalRRefSI_ * si2NoL : rPlanetCode_;
  if (nMax_ > 0 && !(crustalRRefCode_ > 0.0)) {
    Abort("IntrinsicBField: crustal reference radius must be positive; check "
          "#CRUSTALFIELD rRef, #PLANETRADIUS, and #NORMALIZATION.");
  }

  for (int i = 0; i < 3; ++i)
    params_.center[i] = useBody ? bodyCenterCode[i] : 0.0;

  // Dipole: the reference radius is #DIPOLE's own radius when given, else the
  // radius of the inner body, else the planetary radius.
  if (rRefSI_ > 0.0)
    rRefCode_ = rRefSI_ * si2NoL;
  else if (hasBodyRadius)
    rRefCode_ = bodyRadiusCode;
  else
    rRefCode_ = rPlanetCode_;

  bEqCode_ = bEqNT_ * cNTToT * si2NoB;
  params_.useDipole = useDipole_;
  params_.isLine2D = isLine2D_;
  if (useDipole_) {
    const Real theta = thetaDeg_ * cDegToRad;
    if (isLine2D_) {
      // 2D line dipole in the x-y plane: theta is the tilt from +y towards -x
      // (2D analogue of the BATSRUS dipole tilt from +z towards -x).
      // |B| = |bEq| * (rRef / r)^2, divergence-free in 2D.
      const Real moment = bEqCode_ * rRefCode_ * rRefCode_;
      params_.moment[0] = -moment * std::sin(theta);
      params_.moment[1] = moment * std::cos(theta);
      params_.moment[2] = 0.0;
    } else {
      // The axis is the spherical direction (theta, phi) measured from +z,
      // tipped towards -x at phi = 0 so that it agrees with the BATSRUS dipole
      // tilt (Dipole_D = Bdp * [-sin(theta), 0, cos(theta)]).
      const Real phi = phiDeg_ * cDegToRad;
      const Real sinTheta = std::sin(theta);
      const Real moment = bEqCode_ * rRefCode_ * rRefCode_ * rRefCode_;

      params_.moment[0] = -moment * sinTheta * std::cos(phi);
      params_.moment[1] = -moment * sinTheta * std::sin(phi);
      params_.moment[2] = moment * std::cos(theta);
    }
  }

  if (nMax_ > 0) {
    // Build GeoGse_DD matching SWMF CON_axes.f90:
    //   GseGei_DD = rot_matrix_z(phi + pi/2) * rot_matrix_x(theta)
    //   GeiGeo_DD = rot_matrix_z(lonSubsolar - meridianGeo)
    //   GseGeo_DD = GseGei_DD * GeiGeo_DD
    //   GeoGse_DD = transpose(GseGeo_DD)
    hasCrustalRotation_ = (meridianGeoDeg_ != 0.0 || rotAxisThetaDeg_ != 0.0 ||
                           rotAxisPhiDeg_ != 0.0);
    if (hasCrustalRotation_) {
      const Real th = rotAxisThetaDeg_ * cDegToRad;
      const Real ph = rotAxisPhiDeg_ * cDegToRad;
      const Real mer = meridianGeoDeg_ * cDegToRad;
      const Real ct = std::cos(th), st = std::sin(th);
      const Real cp = std::cos(ph), sp = std::sin(ph);

      const Real gseGei[3][3] = { { -sp, -cp * ct, cp * st },
                                  { cp, -sp * ct, sp * st },
                                  { 0.0, st, ct } };
      const Real sx = gseGei[0][0];
      const Real sy = gseGei[0][1];
      const Real lonSubsolar =
          (std::abs(sx) < 1.0e-15 && std::abs(sy) < 1.0e-15)
              ? Real(0.0)
              : std::atan2(sy, sx);
      const Real angGeiGeo = lonSubsolar - mer;
      const Real ca = std::cos(angGeiGeo), sa = std::sin(angGeiGeo);
      const Real geiGeo[3][3] = { { ca, -sa, 0.0 },
                                  { sa, ca, 0.0 },
                                  { 0.0, 0.0, 1.0 } };

      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          Real sum = 0.0;
          for (int k = 0; k < 3; ++k)
            sum += gseGei[i][k] * geiGeo[k][j];
          geoFromSim_[j][i] = sum;
        }
      }
    } else {
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          geoFromSim_[i][j] = (i == j) ? Real(1.0) : Real(0.0);
    }

    read_coefficients();
    rescale_coefficients(si2NoB);
    params_.coefC = coefC_.data();
    params_.coefD = coefD_.data();
    params_.nMax = nMax_;
  }

  coils_.convert_units(si2NoB, si2NoL, si2NoV);
  params_.coils = coils_.get_params();
}

//==========================================================
ExternalCoilField::TimeUpdateStatus IntrinsicBField::update_time(Real tCode) {
  const auto status = coils_.update_time(tCode);
  params_.coils = coils_.get_params();
  return status;
}

//==========================================================
void IntrinsicBField::rescale_coefficients(Real si2NoB) {
  const int n = nMax_;
  const Real unit = cNTToT * si2NoB;

  for (long i = 0; i < static_cast<long>(n) * n; ++i) {
    coefC_[i] *= unit;
    coefD_[i] *= unit;
  }
}

//==========================================================
// Schmidt semi-normalized spherical harmonics and the (Br, Btheta, Bphi) of
// the crustal part, for a position given in code units. This is a direct port
// of ModUserMars::set_mars_b0, applying the dimensionless ratio rRef / rEff
// per point (<= 1) to avoid overflow when rRef is large in code units.
//==========================================================
void IntrinsicBField::eval_crustal(Real x, Real y, Real z, Real b[3]) const {
  const int n = nMax_;
  const int NN = n - 1;
  if (NN < 0 || params_.coefC == nullptr || params_.coefD == nullptr)
    return;

  const Real xc = x - params_.center[0];
  const Real yc = y - params_.center[1];
  const Real zc = (nDim_ > 2) ? (z - params_.center[2]) : 0.0;

  Real xg = xc, yg = yc, zg = zc;
  if (hasCrustalRotation_) {
    xg = geoFromSim_[0][0] * xc + geoFromSim_[0][1] * yc +
         geoFromSim_[0][2] * zc;
    yg = geoFromSim_[1][0] * xc + geoFromSim_[1][1] * yc +
         geoFromSim_[1][2] * zc;
    zg = geoFromSim_[2][0] * xc + geoFromSim_[2][1] * yc +
         geoFromSim_[2][2] * zc;
  }

  const Real r = std::sqrt(xg * xg + yg * yg + zg * zg);
  if (r <= 0.0)
    return;

  // Spherical harmonics are only physically valid in the source-free region
  // outside the reference sphere (r >= crustalRRef). Inside (r < crustalRRef),
  // (rRef / r)^(n+2) diverges rapidly (e.g. 10^40 for nMax=60 as r -> 0).
  // Clamp evaluation radius to crustalRRefCode_ to prevent numerical blowup.
  const Real rEff =
      (crustalRRefCode_ > 0.0) ? std::max(r, crustalRRefCode_) : r;

  // Colatitude and longitude of the point in GEO; theta is in [0, pi].
  // Use hypot(xg, yg) / r to avoid cancellation in sqrt(1 - cos^2(theta)).
  const Real xtcos = zg / r;
  const Real xtsin = std::hypot(xg, yg) / r;

  // Scratch, grown once and then reused: the fill loop runs on the host, so a
  // per-point allocation would dominate the cost.
  const int stride = NN + 2;
  const std::size_t nRnm = static_cast<std::size_t>(stride) * stride;
  const std::size_t nAorn = static_cast<std::size_t>(NN) + 3;
  static thread_local std::vector<Real> work;
  const std::size_t need = nRnm + nAorn + 2 * static_cast<std::size_t>(n);
  if (work.size() < need)
    work.resize(need);

  Real *const Rnm = work.data();
  Real *const aorn = Rnm + nRnm;
  Real *const xpcos = aorn + nAorn;
  Real *const xpsin = xpcos + n;

  const Real invR =
      (crustalRRefCode_ > 0.0) ? (crustalRRefCode_ / rEff) : (Real(1.0) / rEff);
  aorn[0] = 1.0;
  for (int k = 1; k <= NN + 2; ++k)
    aorn[k] = invR * aorn[k - 1];

  Real bGeo[3] = { 0.0, 0.0, 0.0 };
  if (xtsin <= cThetaSinMin) {
    // Exact phi-independent limits directly in Cartesian GEO:
    // m = 0 contributes to Bz; m = 1 contributes finite horizontal Bx, By.
    const Real zSign = (xtcos >= 0.0) ? Real(1.0) : Real(-1.0);
    for (int nn = 1; nn <= NN; ++nn) {
      const Real s0 = (zSign > 0.0 || (nn % 2 == 0)) ? Real(1.0) : Real(-1.0);
      bGeo[2] +=
          (nn + 1) * aorn[nn + 2] * s0 * params_.coefC[nn * n + 0] * zSign;
      const Real s1 = (zSign > 0.0 || (nn % 2 == 1)) ? Real(1.0) : Real(-1.0);
      const Real lim1 = s1 * std::sqrt(Real(0.5) * nn * (nn + 1.0));
      bGeo[0] -= aorn[nn + 2] * lim1 * params_.coefC[nn * n + 1];
      bGeo[1] -= aorn[nn + 2] * lim1 * params_.coefD[nn * n + 1];
    }
  } else {
    const Real phi = std::atan2(yg, xg);
    for (int im = 0; im <= NN; ++im) {
      xpcos[im] = std::cos(im * phi);
      xpsin[im] = std::sin(im * phi);
    }

    auto RN = [&](const int i, const int j) -> Real & {
      return Rnm[static_cast<std::size_t>(i) * stride + j];
    };
    for (std::size_t i = 0; i < nRnm; ++i)
      Rnm[i] = 0.0;

    RN(0, 0) = 1.0;
    RN(1, 0) = xtcos;
    for (int nn = 1; nn <= NN; ++nn) {
      if (nn == 1)
        RN(nn, nn) = xtsin * RN(nn - 1, nn - 1);
      else
        RN(nn, nn) = std::sqrt((nn - 0.5) / nn) * xtsin * RN(nn - 1, nn - 1);
      RN(nn + 1, nn) = xtcos * std::sqrt(2.0 * nn + 1.0) * RN(nn, nn);
    }
    for (int m = 0; m <= NN; ++m) {
      for (int l = m + 2; l <= NN; ++l) {
        RN(l, m) = (xtcos * (2.0 * l - 1.0) * RN(l - 1, m) -
                    RN(l - 2, m) * std::sqrt((l + m - 1.0) * (l - m - 1.0))) /
                   std::sqrt(1.0 * l * l - 1.0 * m * m);
      }
    }

    Real bsph[3] = { 0.0, 0.0, 0.0 };
    for (int m = 0; m <= NN; ++m) {
      for (int nn = m; nn <= NN; ++nn) {
        Real dRnm;
        if (m == 0) {
          dRnm = -std::sqrt((nn + 1.0) * nn / 2.0) * RN(nn, m + 1);
        } else {
          dRnm = m * xtcos * RN(nn, m) / xtsin -
                 std::sqrt((nn + m + 1.0) * (nn - m)) * RN(nn, m + 1);
        }

        const Real cc = params_.coefC[nn * n + m];
        const Real dd = params_.coefD[nn * n + m];
        const Real cd = cc * xpcos[m] + dd * xpsin[m];

        bsph[0] += (nn + 1) * aorn[nn + 2] * RN(nn, m) * cd;
        bsph[1] -= aorn[nn + 2] * dRnm * cd;
        bsph[2] -= aorn[nn + 2] * RN(nn, m) * m / xtsin *
                   (-cc * xpsin[m] + dd * xpcos[m]);
      }
    }

    // Spherical -> Cartesian GEO with the rows of the rotation matrix being
    // the unit vectors r^, theta^, phi^ (this is BATSRUS rot_xyz_sph).
    const Real cp = xpcos[1];
    const Real sp = xpsin[1];
    const Real st = xtsin;
    const Real ct = xtcos;

    bGeo[0] = bsph[0] * (st * cp) + bsph[1] * (ct * cp) + bsph[2] * (-sp);
    bGeo[1] = bsph[0] * (st * sp) + bsph[1] * (ct * sp) + bsph[2] * cp;
    bGeo[2] = bsph[0] * ct + bsph[1] * (-st);
  }

  if (hasCrustalRotation_) {
    b[0] += geoFromSim_[0][0] * bGeo[0] + geoFromSim_[1][0] * bGeo[1] +
            geoFromSim_[2][0] * bGeo[2];
    b[1] += geoFromSim_[0][1] * bGeo[0] + geoFromSim_[1][1] * bGeo[1] +
            geoFromSim_[2][1] * bGeo[2];
    b[2] += geoFromSim_[0][2] * bGeo[0] + geoFromSim_[1][2] * bGeo[1] +
            geoFromSim_[2][2] * bGeo[2];
  } else {
    b[0] += bGeo[0];
    b[1] += bGeo[1];
    b[2] += bGeo[2];
  }
}

//==========================================================
void IntrinsicBField::eval(Real x, Real y, Real z, Real b[3]) const {
  eval_intrinsic_b_dev(params_, x, y, z, nDim_, b);

  if (nMax_ <= 0)
    return;

  eval_crustal(x, y, z, b);
}

//==========================================================
std::string IntrinsicBField::describe() const {
  std::ostringstream os;
  os << "  intrinsic / external magnetic field B0 ("
     << (is_time_dependent() ? "time-dependent, E0 = -dA0/dt active" : "static")
     << ", B = B1 + B0):\n";
  if (useDipole_ || nMax_ > 0) {
    os << "    center [code]         = (" << params_.center[0] << ", "
       << params_.center[1] << ", " << params_.center[2] << ")\n";
  }
  if (useDipole_) {
    os << "    dipole type           = "
       << (isLine2D_ ? "line2d (2D, B ~ 1/r^2)" : "dipole3d (3D, B ~ 1/r^3)")
       << "\n";
    os << "    dipole strength       = " << bEqNT_ << " [nT] at rRef\n";
    if (isLine2D_) {
      os << "    dipole tilt (2D)      = theta " << thetaDeg_
         << " [deg from +y towards -x]\n";
    } else {
      os << "    dipole tilt           = theta " << thetaDeg_ << ", phi "
         << phiDeg_ << " [deg]\n";
    }
    os << "    rRef [code]           = " << rRefCode_ << "\n";
    os << "    |B0| at rRef [code]   = " << bEqCode_ << "\n";
    os << "    rPlanet [code]        = " << rPlanetCode_ << "\n";
  } else {
    os << "    dipole                = off\n";
  }
  if (nMax_ > 0) {
    os << "    crustal file          = " << fileName_ << "\n";
    os << "    crustal degrees       = " << nMax_ << " (n = 0.." << nMax_ - 1
       << ")\n";
    os << "    crustal meridianGeo   = " << meridianGeoDeg_ << " [deg E]\n";
    os << "    crustal rotAxis       = theta " << rotAxisThetaDeg_ << ", phi "
       << rotAxisPhiDeg_ << " [deg]\n";
    os << "    crustal rRef [code]   = " << crustalRRefCode_ << "\n";
  } else {
    os << "    crustal field         = off\n";
  }
  coils_.describe(os);
  return os.str();
}
