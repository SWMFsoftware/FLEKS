#include <cmath>

#include <AMReX.H>
#include <AMReX_MultiFab.H>

#include "Particles.h"
#include "ReadParam.h"
#include "WaveIC.h"

// Pure-EM lightwave: zero particles so only the field solver runs.
void WaveIC::apply_particle_override(ParticlesInfo& pInfo) const {
  if (profile_ == LightWave)
    pInfo.nPartPerCell = amrex::IntVect::Zero;
}

using namespace amrex;

namespace {
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void eval_wave_envelope(
    amrex::Real x, amrex::Real gw, amrex::Real xCenter, amrex::Real kx,
    amrex::Real& f, amrex::Real& g) {
  if (gw > 0.0) {
    const amrex::Real xi = (x - xCenter) / gw;
    f = std::exp(-xi * xi);
    g = 0.0; // no circular polarisation for the pulse
  } else {
    f = std::cos(kx * x);
    g = std::sin(kx * x);
  }
}
} // namespace

std::string WaveIC::name() const {
  switch (profile_) {
    case LightWave:
      return "lightwave";
    case HybridWave:
      return "hybridwave";
    case AlfvenPulse:
      return "alfvenpulse";
    case ConvectionWave:
      return "convectionwave";
    case IonAcousticWave:
      return "ionacousticwave";
    case Generic:
      return "waveic";
  }
  return "waveic";
}

// Fill preset defaults for the active profile; #WAVEIC sub-params override.
void WaveIC::apply_preset() {
  rightHand_ = false;
  walenFactor_ = 1.0;
  switch (profile_) {
    case LightWave:
      seedE_ = true;
      seedB_ = true;
      oblique_ = true;
      guideField_ = false;
      velKick_ = false;
      seedWeight_ = false;
      dir_[0] = 0.6;
      dir_[1] = 0.8;
      dir_[2] = 0.0;
      waveLength_ = 48.0;
      frac_ = 0.0; // unused for lightwave
      pert_ = 0.0;
      break;
    case HybridWave:
      seedE_ = false;
      seedB_ = true;
      oblique_ = false;
      guideField_ = true;
      velKick_ = true;
      seedWeight_ = false;
      waveMode_ = 1;
      frac_ = 0.02;
      break;
    case AlfvenPulse:
      // Gaussian-envelope Alfven pulse: By = B1 * exp(-((x-x0)/sigma)^2).
      // No velocity kick (velKick=false) so the pulse naturally decomposes
      // into +x and -x travelling Alfven packets.
      // gaussWidth_ defaults to L/4 (set when Lx is known in set_fields).
      seedE_ = false;
      seedB_ = true;
      oblique_ = false;
      guideField_ = true;
      velKick_ = false;
      seedWeight_ = false;
      waveMode_ = 0; // kx = 0: cos(0) = 1, pure Gaussian envelope
      frac_ = 0.02;
      gaussWidth_ = 0.0; // updated in set_fields to L/4 if still 0
      xCenter_ = 0.0;    // default: center of domain
      break;
    case ConvectionWave:
      seedE_ = false;
      seedB_ = true;
      oblique_ = false;
      guideField_ = true;
      velKick_ = false; // the distinguishing flag vs hybridwave
      seedWeight_ = false;
      waveMode_ = 1;
      frac_ = 0.20;
      break;
    case IonAcousticWave:
      seedE_ = false;
      seedB_ = false;
      oblique_ = false;
      guideField_ = false;
      velKick_ = false;
      seedWeight_ = true;
      waveMode_ = 1;
      pert_ = 0.1;
      break;
    case Generic:
      seedE_ = false;
      seedB_ = false;
      oblique_ = false;
      guideField_ = false;
      velKick_ = false;
      seedWeight_ = false;
      waveMode_ = 1;
      frac_ = 0.0;
      pert_ = 0.0;
      break;
  }
}

void WaveIC::read_param(ReadParam& param) {
  apply_preset();
  // All sub-parameters are optional, and read_optional() only inspects the
  // next line (it rewinds on a name mismatch), so a single pass would require
  // the deck to list them in this exact order.  Loop until a full pass
  // consumes nothing instead, which makes the deck order irrelevant.
  bool progress = true;
  while (progress) {
    progress = false;
    if (param.read_optional("seedE", seedE_))
      progress = true;
    if (param.read_optional("seedB", seedB_))
      progress = true;
    if (param.read_optional("oblique", oblique_))
      progress = true;
    if (param.read_optional("guideField", guideField_))
      progress = true;
    if (param.read_optional("velKick", velKick_))
      progress = true;
    if (param.read_optional("seedWeight", seedWeight_))
      progress = true;
    if (param.read_optional("rightHand", rightHand_))
      progress = true;
    if (param.read_optional("walenFactor", walenFactor_))
      progress = true;
    if (param.read_optional("dir", dir_[0]))
      progress = true;
    if (param.read_optional("dir", dir_[1]))
      progress = true;
    if (param.read_optional("dir", dir_[2]))
      progress = true;
    if (param.read_optional("waveLength", waveLength_))
      progress = true;
    if (param.read_optional("waveMode", waveMode_))
      progress = true;
    if (param.read_optional("frac", frac_))
      progress = true;
    if (param.read_optional("pert", pert_))
      progress = true;
    if (param.read_optional("anisoTPerpOverTPar", anisoTPerpOverTPar_))
      progress = true;
    if (param.read_optional("gaussWidth", gaussWidth_))
      progress = true;
    if (param.read_optional("xCenter", xCenter_))
      progress = true;
  }
}

amrex::Real WaveIC::gaussWidthEffective() const {
  if (gaussWidth_ > 0.0)
    return gaussWidth_;
  // L/4 default, only for the pulse preset (Lx is known only in set_fields).
  return (profile_ == AlfvenPulse && Lx_ > 0.0) ? 0.25 * Lx_ : 0.0;
}

void WaveIC::envelope(amrex::Real x, amrex::Real gw, amrex::Real& f,
                      amrex::Real& g) const {
  eval_wave_envelope(x, gw, xCenter_, kx_, f, g);
}

void WaveIC::set_fields(PicICFields& fields) const {
  const int nLev = fields.n_lev();
  if (nLev == 0)
    return;

  for (int iLev = 0; iLev < nLev; ++iLev) {
    // Guide field Bx0 already deposited by fill_E_B_fields().
    amrex::Real Bx0 = 1.0;
    if (guideField_) {
      HostFabCache bCache;
      MFIter mfi(fields.node_B(iLev));
      if (mfi.isValid()) {
        const auto a = bCache.array(fields.node_B(iLev), mfi);
        const Box& b = mfi.validbox();
        const IntVect mid = (b.smallEnd() + b.bigEnd()) / 2;
        Bx0 = a(mid, ix_);
      }
    }
    const amrex::Real B1 = frac_ * Bx0;
    B1_ = B1;

    const auto& prob_lo = fields.geom(iLev).ProbLo();
    const amrex::Real Lx = (fields.geom(iLev).ProbHi())[0] - prob_lo[0];
    Lx_ = Lx;

    // Phase wavenumber K.
    amrex::Real Kx, Ky, Kz;
    if (oblique_) {
      const amrex::Real kMag = 2.0 * dPI / waveLength_;
      Kx = kMag * dir_[0];
      Ky = kMag * dir_[1];
      Kz = kMag * dir_[2];
      kx_ = kMag;
    } else {
      kx_ = (Lx > 0.0) ? 2.0 * dPI * waveMode_ / Lx : 0.0;
      Kx = kx_;
      Ky = 0.0;
      Kz = 0.0;
    }

    k_[0] = Kx;
    k_[1] = Ky;
    k_[2] = Kz;

    MultiFab& nodeE = fields.node_E(iLev);
    MultiFab& nodeB = fields.node_B(iLev);
    MultiFab& centerB = fields.center_B(iLev);

    const auto plo = fields.geom(iLev).ProbLoArray();
    const auto dxa = fields.geom(iLev).CellSizeArray();
    const bool seedELoc = seedE_;
    const bool seedBLoc = seedB_;
    const amrex::Real xCenterLoc = xCenter_;
    const amrex::Real kxLoc = kx_;

    if (oblique_) {
      if (seedE_)
        nodeE.setVal(0.0);
      if (seedB_) {
        nodeB.setVal(0.0);
        centerB.setVal(0.0);
      }

      const amrex::Real n0 = dir_[0], n1 = dir_[1];

      if (seedE_ || seedB_) {
        for (MFIter mfi(nodeE); mfi.isValid(); ++mfi) {
          FArrayBox& fabE = nodeE[mfi];
          FArrayBox& fabB = nodeB[mfi];
          const Box& box = mfi.fabbox();
          const Array4<Real>& arrE = fabE.array();
          const Array4<Real>& arrB = fabB.array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const amrex::Real x = plo[0] + dxa[0] * i;
            const amrex::Real y = plo[1] + dxa[1] * j;
            const amrex::Real z = (nDim > 2) ? plo[2] + dxa[2] * k : 0.0;
            const amrex::Real phase = Kx * x + Ky * y + Kz * z;
            const amrex::Real cphi = std::cos(phase);
            const amrex::Real sphi = std::sin(phase);
            if (seedELoc) {
              arrE(i, j, k, ix_) = -n1 * sphi;
              arrE(i, j, k, iy_) = n0 * sphi;
              arrE(i, j, k, iz_) = -cphi;
            }
            if (seedBLoc) {
              arrB(i, j, k, ix_) = -n1 * cphi;
              arrB(i, j, k, iy_) = n0 * cphi;
              arrB(i, j, k, iz_) = sphi;
            }
          });
        }
      }
      if (seedB_) {
        for (MFIter mfi(centerB); mfi.isValid(); ++mfi) {
          FArrayBox& fabcB = centerB[mfi];
          const Box& box = mfi.fabbox();
          const Array4<Real>& arrcB = fabcB.array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const amrex::Real x = plo[0] + dxa[0] * (i + 0.5);
            const amrex::Real y = plo[1] + dxa[1] * (j + 0.5);
            const amrex::Real z =
                (nDim > 2) ? plo[2] + dxa[2] * (k + 0.5) : 0.0;
            const amrex::Real phase = Kx * x + Ky * y + Kz * z;
            const amrex::Real cphi = std::cos(phase);
            const amrex::Real sphi = std::sin(phase);
            arrcB(i, j, k, ix_) = -n1 * cphi;
            arrcB(i, j, k, iy_) = n0 * cphi;
            arrcB(i, j, k, iz_) = sphi;
          });
        }
      }
    } else {
      // Transverse circularly-polarized wave or Gaussian pulse:
      //   B = (Bx0, B1 f(x), hand*B1 g(x))
      // where for waveMode > 0:
      //   f(x) = cos(kx*x),  g(x) = sin(kx*x)   [global sinusoidal mode]
      // and when gaussWidth_ > 0 (alfvenpulse):
      //   f(x) = G(x),  g(x) = 0                 [Gaussian pulse, no Bz]
      //   G(x) = exp(-((x - xCenter_) / gaussWidth_)^2)
      // with hand = +1 for the left-hand seed and -1 for the right-hand one.
      //
      // gaussWidth_ defaults to L/4 for the alfvenpulse profile only.
      const amrex::Real hand = helicity();
      const amrex::Real gw = gaussWidthEffective();

      if (seedB_) {
        nodeB.setVal(0.0);
        centerB.setVal(0.0);
        for (MFIter mfi(nodeB); mfi.isValid(); ++mfi) {
          FArrayBox& fab = nodeB[mfi];
          const Box& box = mfi.fabbox();
          const Array4<Real>& arrB = fab.array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const amrex::Real x = plo[0] + dxa[0] * i;
            amrex::Real fy, gz;
            eval_wave_envelope(x, gw, xCenterLoc, kxLoc, fy, gz);
            arrB(i, j, k, ix_) = Bx0;
            arrB(i, j, k, iy_) = B1 * fy;
            arrB(i, j, k, iz_) = hand * B1 * gz;
          });
        }
        for (MFIter mfi(centerB); mfi.isValid(); ++mfi) {
          FArrayBox& fab = centerB[mfi];
          const Box& box = mfi.fabbox();
          const Array4<Real>& arrB = fab.array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const amrex::Real x = plo[0] + dxa[0] * (i + 0.5);
            amrex::Real fy, gz;
            eval_wave_envelope(x, gw, xCenterLoc, kxLoc, fy, gz);
            arrB(i, j, k, ix_) = Bx0;
            arrB(i, j, k, iy_) = B1 * fy;
            arrB(i, j, k, iz_) = hand * B1 * gz;
          });
        }
      }

      // Motional field E = -u x B of the transverse seed, with u the kick of
      // modify_particle_velocity() -- so it needs velKick = T, and without it
      // the E field (e.g. #UNIFORMSTATE) is left untouched.
      if (seedE_) {
        if (!velKick_) {
          if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print()
                << "  [WAVEIC] seedE ignored for the transverse seed: no "
                   "velocity kick (set velKick = T to seed the motional "
                   "E = -u x B).\n";
          }
        } else {
          const amrex::Real amp = walenFactor_ * B1;
          nodeE.setVal(0.0);
          for (MFIter mfi(nodeE); mfi.isValid(); ++mfi) {
            FArrayBox& fab = nodeE[mfi];
            const Box& box = mfi.fabbox();
            const Array4<Real>& arrE = fab.array();
            ParallelFor(box,
                        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                          const amrex::Real x = plo[0] + dxa[0] * i;
                          amrex::Real fy, gz;
                          eval_wave_envelope(x, gw, xCenterLoc, kxLoc, fy, gz);
                          // u = (0, -amp*f, -hand*amp*g), B = (Bx0, B1*f,
                          // hand*B1*g).
                          const amrex::Real ux = 0.0;
                          const amrex::Real uy = -amp * fy;
                          const amrex::Real uz = -hand * amp * gz;
                          const amrex::Real bx = Bx0;
                          const amrex::Real by = B1 * fy;
                          const amrex::Real bz = hand * B1 * gz;
                          arrE(i, j, k, ix_) = uz * by - uy * bz;
                          arrE(i, j, k, iy_) = ux * bz - uz * bx;
                          arrE(i, j, k, iz_) = uy * bx - ux * by;
                        });
          }
        }
      }
    }
  }

  fields.fill_boundary_E_B();
}

void WaveIC::modify_particle_weight(ParticleICState& s) const {
  if (!seedWeight_ || Lx_ <= 0.0)
    return;
  const amrex::Real phase =
      oblique_ ? k_[0] * s.x + k_[1] * s.y + k_[2] * s.z : kx_ * s.x;
  const amrex::Real factor = 1.0 + pert_ * std::sin(phase);
  s.q *= (factor > 0.0) ? factor : 0.0;
}

void WaveIC::modify_particle_velocity(ParticleICState& s) const {
  if (!velKick_)
    return;
  // Transverse velocity kick matching the seeded helicity:
  //   u_perp = -walenFactor * B1 * (f(x), hand*g(x))
  // with the same envelope as the seeded B in set_fields.
  amrex::Real fy, gz;
  envelope(s.x, gaussWidthEffective(), fy, gz);
  const amrex::Real amp = walenFactor_ * B1_;
  s.vBulk -= amp * fy;
  s.wBulk -= helicity() * amp * gz;
}

// Bi-Maxwellian seeding: treat #UNIFORMSTATE T as T_par (parallel draw, x)
// and inflate the two perpendicular draws by sqrt(T_perp/T_par).
void WaveIC::modify_particle_thermal_velocity(ParticleICState& s) const {
  if (anisoTPerpOverTPar_ <= 0.0)
    return;
  const amrex::Real scale = std::sqrt(anisoTPerpOverTPar_);
  s.vThermal *= scale;
  s.wThermal *= scale;
}
