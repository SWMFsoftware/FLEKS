#ifndef _MOMENTFLUID_H_
#define _MOMENTFLUID_H_

#include <algorithm>
#include <string>

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_LayoutData.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include "Constants.h"

class FluidInterface;
class InitialCondition;

// Input of #MOMENTFLUID.
struct MomentFluidParam {
  bool use = false;
  // 5 (scalar pressure), 6 (pressure along and across the magnetic field) or
  // 10 (pressure tensor) for each species. 0 keeps the particles of a species.
  // Species without an entry use the last one.
  amrex::Vector<int> nMoment = { 5 };
  int n_moment(int iSpecies) const {
    const int nInput = static_cast<int>(nMoment.size());
    return use ? nMoment[std::min(iSpecies, nInput - 1)] : 0;
  }
  // Number of transport passes, each with one electric field solve.
  int nPass = 6;
  // Isotropization rate of ten moments: v_th * |k0| with k0 = closureK0 / d_s,
  // where d_s is the local inertial length. 0 switches it off.
  amrex::Real closureK0 = 0.0;
  // Dissipation at steep gradients.
  bool useDissipation = true;
  // Six moments: rate that limits the anisotropy at the firehose and mirror
  // thresholds, in units of the slowest gyrofrequency. 0 switches it off.
  amrex::Real limiterRate = 1.0;
};

// Cell-centered moment fluids that replace the macroparticles of some or all
// species. The other species stay particles in the same field solve. In this
// class a species index counts the fluid species only.
//
// The fluid equations are advanced with an implicit midpoint rule that shares
// the nodal electric field E(n+1/2) with the implicit field solver:
//   * E and B act on a cell through the average over its corner nodes, and the
//     mass flux of a cell is deposited to the same nodes with the same weights.
//     The work on the fluid is then exactly the energy the field loses, and
//     the current satisfies the discrete continuity equation.
//   * One time step makes nPass passes. A pass moves mass, momentum and
//     pressure with the values of the last pass and then solves for E together
//     with the local response of the velocities to E.
// See Section 2 of docs/plans/2026-12-22-pic-multifluid.md. Single level and
// periodic boundaries only.
class MomentFluid {
public:
  MomentFluid(const MomentFluidParam& paramIn, const FluidInterface& fi);

  // (Re)build all arrays. The fluid state is copied where the grids overlap.
  void define(const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
              const amrex::Geometry& geomIn);

  // Parameters of a later session. The arrays and the state keep their layout,
  // so the number of moments and useDissipation cannot change.
  void update_param(const MomentFluidParam& paramIn);

  bool is_initialized() const { return isInitialized; }
  // Sample the same initial state as the macroparticles would.
  void init_state(const FluidInterface& fi, const InitialCondition* ic,
                  const amrex::MultiFab& centerB);

  int n_species() const { return static_cast<int>(species.size()); }
  // Index of a species of the plasma in this class, -1 if it has particles.
  int index_of(int iPlasmaSpecies) const {
    for (int s = 0; s < n_species(); ++s)
      if (species[s].id == iPlasmaSpecies)
        return s;
    return -1;
  }
  int n_moment(int iSpecies) const { return species[iSpecies].nP + 4; }
  // The level vector of one species, for the restart files.
  amrex::Vector<amrex::MultiFab>& get_state(int iSpecies) {
    return state[iSpecies];
  }
  void set_initialized() { isInitialized = true; }

  // Largest rate at which transport crosses a cell. dt * rate <= 1 is needed
  // for the passes to converge.
  amrex::Real max_transport_rate();

  // Step 1: known quantities at the start of the step.
  void begin_step(const amrex::MultiFab& nodeB, amrex::Real dtIn);
  // Dissipation and everything that depends on it. Call again for a retry.
  void prepare();

  // One pass: transport with the last state and the magnetic field change of
  // nodeE, then add the current for E = 0 to nodeJ.
  void transport(const amrex::MultiFab& nodeE, amrex::MultiFab& nodeJ);
  // out = coef * (current caused by the electric field nodeE).
  void apply_response(const amrex::MultiFab& nodeE, amrex::MultiFab& out,
                      amrex::Real coef) const;
  // End of a pass: add the velocity caused by the solved field.
  void add_field_kick(const amrex::MultiFab& nodeE);

  // Conservative update for the solved field, without storing it. Returns the
  // number of cells whose density or internal energy is not positive.
  amrex::Long make_candidate(const amrex::MultiFab& nodeE);
  // Switch the dissipation on in nLayer cells around the bad cells.
  void force_dissipation(int nLayer);
  // Move internal energy into the bad cells from a region around them, which
  // grows until it holds enough. Returns false and the reason if that fails.
  bool borrow_energy(std::string& reason);
  // Store the candidate as the new state.
  void accept();
  // Six moments: remove the anisotropy that the firehose and mirror
  // instabilities do not allow in the new magnetic field.
  void limit_anisotropy(const amrex::MultiFab& centerB);

  // Fill the particle-type moments (mass density, momentum, pressure tensor)
  // of one species on the nodes. Returns the local energy sum.
  amrex::Real fill_node_moments(int iSpecies, const amrex::MultiFab& nodeB,
                                amrex::MultiFab& nodeMoments);
  // Charge density in the cells, ghost cells included. div(E) = 4 pi times this
  // value holds to roundoff if it holds initially.
  void fill_net_charge(amrex::MultiFab& centerCharge);
  // Add it to an array, without ghost cells.
  void add_net_charge(amrex::MultiFab& centerCharge) const;
  // Local mass sum.
  amrex::Real sum_mass(int iSpecies) const;
  // Global mass, momentum (3) and energy.
  amrex::GpuArray<amrex::Real, 5> total_moments(int iSpecies) const;
  // Sum over the cells of the absolute charge density of all species.
  amrex::Real sum_absolute_charge() const;

  // Exchange of a species with particles. The components are the mass density,
  // three of velocity and six of the pressure tensor in get_tensor_state(), and
  // the mass, momentum and momentum flux densities in set_from_moments().
  // Returns the number of cells without a positive density and pressure.
  void get_tensor_state(int iSpecies, const amrex::MultiFab& nodeB,
                        amrex::MultiFab& stateMF);
  amrex::Long set_from_moments(int iSpecies, const amrex::MultiFab& nodeB,
                               const amrex::MultiFab& momentMF);

  // Remember how much the last pass of a step changed the field equation,
  // relative to the largest change in the step.
  void record_pass_change(amrex::Real change) {
    maxPassChange = std::max(maxPassChange, change);
  }

  // One line with the use of dissipation and repairs and the convergence of the
  // passes since the last call.
  void report(const std::string& prefix);

  // The functions below are parts of the steps above. They are public because
  // CUDA does not allow device lambdas in private member functions.
  template <int nP> void prepare_species(int iSpecies);
  template <int nP> void transport_species(int iSpecies);
  template <int nP> void candidate_species(int iSpecies);
  template <int nP> void accept_species(int iSpecies);
  void average_B(const amrex::MultiFab& nodeB);
  void calc_sensor();
  void calc_gyration(int iSpecies);
  void add_transport_diffusion(int iSpecies, const amrex::MFIter& mfi,
                               amrex::FArrayBox& diffFab) const;
  void fill_neutral_density(int iSpecies, const amrex::MFIter& mfi,
                            amrex::FArrayBox& rhoFab) const;

private:
  struct Species {
    // Index of the species in the plasma.
    int id = 0;
    amrex::Real charge = 0.0;
    amrex::Real mass = 1.0;
    amrex::Real qom = 0.0;
    // Stored pressure components: 1, 2 (mean and p_par - p_perp) or 6.
    int nP = 1;
  };

  // Components of a fluid state.
  static constexpr int iR_ = 0, iU_ = 1, iP_ = 4;

  MomentFluidParam param;
  amrex::Vector<Species> species;
  // The species that balances the charge of the neutral mass exchange.
  int iNeutralizer = -1;
  amrex::Real dt = 0.0;
  bool isInitialized = false;
  // True if any cell has dissipation in this step.
  bool isDiffusive = false;
  // The same for the nodes of each box. The other boxes skip the dissipation.
  amrex::LayoutData<int> isBoxDiffusive;
  // True if any species has six moments.
  bool hasGyrotropic = false;

  amrex::Geometry geom;
  amrex::GpuArray<amrex::Real, nDim3> invDx = { 0.0, 0.0, 0.0 };
  // False for a direction with a single cell (fake 2D).
  amrex::GpuArray<bool, nDim3> isActive = { false, false, false };

  // Fluid state (rho, u, pressure components) at t_n: state[iSpecies][iLev =
  // 0].
  amrex::Vector<amrex::Vector<amrex::MultiFab> > state;
  // Midpoint state of the last pass, and the new state.
  amrex::Vector<amrex::MultiFab> midState, newState;
  // Density that linearizes the momentum equation.
  amrex::Vector<amrex::MultiFab> rhoStar;
  // Gradients of u and P at t_n, and div(rhoStar * u).
  amrex::Vector<amrex::MultiFab> gradState;
  // Momentum transport of the last pass.
  amrex::Vector<amrex::MultiFab> slowForce;
  // Nodal diffusivity of momentum and pressure in every direction.
  amrex::Vector<amrex::MultiFab> ownDiff;
  // Six moments: magnetization and relaxation rate, see calc_gyration.
  amrex::Vector<amrex::MultiFab> gyration;

  amrex::MultiFab cellB, cellDB;
  amrex::MultiFab response; // 3x3 current response to E
  amrex::MultiFab faceSwitch;
  amrex::MultiFab nodeMassDiff; // common diffusivity of mass
  amrex::MultiFab forced;       // 1 where a retry forces the dissipation
  amrex::MultiFab cellWork;     // work of E on the diffusive current

  amrex::Long nRetry = 0, nBorrow = 0, nMixed = 0;
  amrex::Real maxSwitch = 0.0;
  amrex::Real maxPassChange = 0.0;
};

#endif
