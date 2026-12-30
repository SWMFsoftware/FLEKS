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
#include "PicRegionMap.h"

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
  // Regions (#PICREGION) where the species are particles. Empty: the fluid
  // species have no particles anywhere.
  std::string picRegion;
  // The region changes during the run (#DYNAMICREGION).
  DynamicRegionParam dynamicRegion;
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
//
// With #PICREGION a cell belongs either to the fluids or to the particles. The
// state of the fluids is zero in the PIC cells, except during a step, when
// these cells hold the moments of the particles for the stencils of the fluid.
class MomentFluid {
public:
  MomentFluid(const MomentFluidParam& paramIn, const FluidInterface& fi);

  // (Re)build all arrays. The fluid state is copied where the grids overlap.
  void define(const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
              const amrex::Geometry& geomIn);

  // With #PICREGION, call this before define().
  void set_region(const PicRegionMap& regionIn) { picRegion = &regionIn; }
  bool has_region() const { return hasRegion; }

  // Parameters of a later session. The arrays and the state keep their layout,
  // so the number of moments and useDissipation cannot change.
  void update_param(const MomentFluidParam& paramIn);

  // Sample the same initial state as the macroparticles would.
  void init_state(const FluidInterface& fi, const InitialCondition* ic,
                  const amrex::MultiFab& centerB);

  int n_species() const { return static_cast<int>(species.size()); }
  // Index of a fluid among the plasma species.
  int species_id(int iSpecies) const { return species[iSpecies].id; }
  // Index of a species of the plasma in this class, -1 if it has particles.
  int index_of(int iPlasmaSpecies) const {
    for (int s = 0; s < n_species(); ++s)
      if (species[s].id == iPlasmaSpecies)
        return s;
    return -1;
  }
  int n_moment(int iSpecies) const { return species[iSpecies].nP + 4; }
  amrex::Real charge_per_mass(int iSpecies) const {
    return species[iSpecies].qom;
  }
  // The species with the largest charge per mass. A change of its density is
  // the cheapest way to change the charge.
  int neutralizer() const { return iNeutralizer; }
  // The level vector of one species, for the restart files.
  amrex::Vector<amrex::MultiFab>& get_state(int iSpecies) {
    return state[iSpecies];
  }

  // Largest rate at which transport crosses a cell.
  struct TransportRate {
    // Flow plus sound speed of a cell. Waves without charge are unstable if
    // dt * actual is too large, see Pic::max_transport_number().
    amrex::Real actual = 0.0;
    // The same with the extreme values of the neighbors. dt * bound <= 1 is
    // sufficient for the passes to converge.
    amrex::Real bound = 0.0;
  };
  // The ghost cells of the state must be filled, as after fill_node_moments().
  TransportRate max_transport_rate();

  // Step 1: known quantities at the start of the step. Returns
  // max_transport_rate().
  TransportRate begin_step(const amrex::MultiFab& nodeB, amrex::Real dtIn);
  // Dissipation and everything that depends on it. Call again for a retry.
  void prepare();

  // One pass: transport with the last state and the magnetic field change of
  // nodeE, then add the current for E = 0 to nodeJ. nodeFlow is the velocity of
  // the comoving frame (#COMOVING). If given, the current is the one in this
  // frame, without the charge density times nodeFlow.
  void transport(const amrex::MultiFab& nodeE, amrex::MultiFab& nodeJ,
                 const amrex::MultiFab* nodeFlow = nullptr);
  // Add coef * (current caused by the electric field nodeE) to outMF.
  void add_response(const amrex::MultiFab& nodeE, amrex::MultiFab& outMF,
                    amrex::Real coef) const;
  // Local sum over cells and species of the squared current that a species
  // carries at its flow plus sound speed, without the cancellation among the
  // species. It sets the roundoff of the total current.
  amrex::Real sum_current2() const;
  // End of a pass: add the velocity caused by the solved field.
  void add_field_kick(const amrex::MultiFab& nodeE);

  // Conservative update for the solved field, without storing it. Returns the
  // number of cells whose density or internal energy is not positive.
  amrex::Long make_candidate(const amrex::MultiFab& nodeE);
  // Switch the dissipation on in nWide cells around the bad cells.
  void force_dissipation(int nWide);
  // Move internal energy into the bad cells from a region around them, which
  // grows until it holds enough. Returns false and the reason if that fails.
  bool borrow_energy(std::string& reason);
  // Store the candidate as the new state.
  void accept();
  // Six moments: remove the anisotropy that the firehose and mirror
  // instabilities do not allow in the new magnetic field.
  void limit_anisotropy(const amrex::MultiFab& centerB);

  // Fill the particle-type moments (mass density, momentum, pressure tensor)
  // of one species on the nodes. addBulk adds rho u u to the pressure tensor.
  // Returns the local energy sum.
  amrex::Real fill_node_moments(int iSpecies, const amrex::MultiFab& nodeB,
                                amrex::MultiFab& nodeMoments,
                                bool addBulk = false);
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

  // ------------------- PIC region (#PICREGION) --------------------
  // Component 0: 1 in the fluid cells and 0 in the PIC cells. Component 1: the
  // distance from the PIC cells, counted in cells up to nLayer + 1. Without a
  // region all cells are fluid cells.
  const amrex::MultiFab& fluid_mask() const { return mask; }
  // Set the state of the PIC cells to the moments of the particles. Same input
  // as set_from_moments().
  void fill_particle_cells(int iSpecies, const amrex::MultiFab& nodeB,
                           const amrex::MultiFab& momentMF);
  void clear_particle_cells();
  // The dynamic region has changed: build everything that depends on it.
  void change_region();
  // Set the state of the cells that have left the region (change < 0) to the
  // moments of their particles.
  void fill_new_fluid_cells(int iSpecies, const amrex::MultiFab& nodeB,
                            const amrex::MultiFab& momentMF,
                            const amrex::iMultiFab& change);
  // Stop if a fluid cell has no density or a PIC cell has one, for example
  // after a restart with another region or without it.
  void check_region() const;
  // Mass flux of the particles on the nodes at the midpoint. The mass flux of
  // the species next to the PIC cells is then the one in Ampere's law.
  void set_particle_flux(int iSpecies, const amrex::MultiFab& nodeFlux);
  // Nodal mass flux of the fluid cells and the particles.
  const amrex::MultiFab& total_node_flux(int iSpecies) const {
    return totalFlux[iSpecies];
  }
  // Density at the start and velocity and pressure tensor at the end of the
  // step in the fluid cells and one layer of ghost cells.
  void get_interface_state(int iSpecies, amrex::MultiFab& stateMF);
  // Momentum (3) and energy density that the cells gain from the particles that
  // cross the interface in this step.
  amrex::MultiFab& interface_gain(int iSpecies) { return gain[iSpecies]; }
  // From now on make_candidate() uses the exchange with the particles instead
  // of the fluid fluxes between fluid and PIC cells. Ends with accept().
  void use_exchange() { isExchanged = true; }
  // For every face of a PIC cell: mass that its particles hold until it enters
  // as a particle, and the number of particles that have entered.
  amrex::Vector<amrex::MultiFab>& exchange_memory(int iSpecies) {
    return memory[iSpecies];
  }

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
  //
  // MomentFluid.cpp
  template <int nP> void predict_density(int iSpecies);
  void calc_B_change(const amrex::MultiFab& nodeE);
  template <int nP> void transport_species(int iSpecies);
  void add_species_current(int iSpecies, amrex::MultiFab& nodeJ,
                           const amrex::MultiFab* nodeFlow) const;
  template <int nP>
  void candidate_velocity(int iSpecies, const amrex::MultiFab& nodeE);
  template <int nP> void accept_species(int iSpecies);
  void average_B(const amrex::MultiFab& nodeB);
  void calc_gyration(int iSpecies);
  void calc_relaxation(int iSpecies);
  void add_species_response(int iSpecies);
  void calc_diffusion_work(const amrex::MultiFab& nodeE);
  void candidate_energy(int iSpecies);
  bool extra_divergence(int iSpecies, const amrex::MFIter& mfi,
                        bool useNewVelocity, amrex::FArrayBox& divFab) const;
  amrex::Long count_bad_cells(int iSpecies) const;
  void pressure_tensor(int iSpecies, const amrex::MFIter& mfi,
                       const amrex::Array4<amrex::Real const>& y, bool useMidB,
                       amrex::FArrayBox& tensorFab) const;
  void update_ghosts_and_gyration(int iSpecies, const amrex::MultiFab& nodeB);
  // MomentFluidDissipation.cpp
  void calc_sensor();
  void raise_switch(int iSpecies);
  void calc_diffusivity(const amrex::MFIter& mfi);
  void limit_diffusion(const amrex::MFIter& mfi);
  void set_viscosity_density();
  void add_transport_diffusion(int iSpecies, const amrex::MFIter& mfi,
                               amrex::FArrayBox& diffFab) const;
  void add_diffusion_divergence(int iSpecies, const amrex::MFIter& mfi,
                                bool useNewVelocity,
                                amrex::FArrayBox& divFab) const;
  void fill_neutral_density(int iSpecies, const amrex::MFIter& mfi,
                            amrex::FArrayBox& rhoFab) const;
  bool borrow_species_energy(int iSpecies);
  // MomentFluidRegion.cpp
  void define_mask(const amrex::BoxArray& ba,
                   const amrex::DistributionMapping& dm);
  void add_interface_diffusion(const amrex::MFIter& mfi);
  void reset_particle_velocity(int iSpecies);
  void add_interface_divergence(int iSpecies, const amrex::MFIter& mfi,
                                bool useNewVelocity,
                                amrex::FArrayBox& divFab) const;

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

  // Width of the dissipation next to the PIC cells, in nodes.
  static constexpr int nLayer = 4;

  MomentFluidParam param;
  amrex::Vector<Species> species;
  // The species that balances the charge of the neutral mass exchange.
  int iNeutralizer = -1;
  amrex::Real dt = 0.0;
  // True if any cell has dissipation in this step.
  bool isDiffusive = false;
  // The same for the nodes of each box. The other boxes skip the dissipation.
  amrex::LayoutData<int> isBoxDiffusive;
  // True if any species has six moments.
  bool hasGyrotropic = false;
  // The smallest |charge/mass| of all charged species, also of those that are
  // particles.
  amrex::Real qomMin = 0.0;

  amrex::Real cell_volume() const {
    amrex::Real volume = 1.0;
    for (int d = 0; d < nDim; ++d)
      volume *= geom.CellSize(d);
    return volume;
  }

  amrex::Geometry geom;
  amrex::GpuArray<amrex::Real, nDim3> invDx = { 0.0, 0.0, 0.0 };
  // False for a direction with a single cell (fake 2D).
  amrex::GpuArray<bool, nDim3> isActive = { false, false, false };

  // Fluid state at t_n, see MomentFluidKernels.h for its components:
  // state[iSpecies][iLev = 0].
  amrex::Vector<amrex::Vector<amrex::MultiFab> > state;
  // Midpoint state of the last pass, and the new state.
  amrex::Vector<amrex::MultiFab> midState, newState;
  // Density that linearizes the momentum equation.
  amrex::Vector<amrex::MultiFab> rhoStar;
  // Gradients of u and P at t_n, and div(rhoStar * u).
  amrex::Vector<amrex::MultiFab> gradState;
  // Momentum transport of the last pass.
  amrex::Vector<amrex::MultiFab> slowForce;
  // rho c^2 of the fastest wave at t_n, from max_transport_rate().
  amrex::Vector<amrex::MultiFab> stiff;
  // Nodal diffusivity of momentum and pressure in every direction, and the
  // density of the viscosity.
  amrex::Vector<amrex::MultiFab> ownDiff;
  // Six moments: how well the gyration ties the pressure to the magnetic field.
  amrex::Vector<amrex::MultiFab> gyration;
  // Six and ten moments: relaxation of the anisotropy, see calc_gyration().
  amrex::Vector<amrex::MultiFab> relaxation;

  amrex::MultiFab cellB, cellDB;
  amrex::MultiFab response; // 3x3 current response to E
  amrex::MultiFab faceSwitch;
  amrex::MultiFab nodeMassDiff; // common diffusivity of mass
  amrex::MultiFab forced;       // 1 where a retry forces the dissipation
  amrex::MultiFab cellWork;     // work of E on the diffusive current

  // Fluid cells and the distance from the PIC cells, see fluid_mask().
  amrex::MultiFab mask;
  // True for the boxes that touch the dissipative layer around the PIC region.
  amrex::LayoutData<int> isBoxNearRegion;

  // PIC region.
  const PicRegionMap* picRegion = nullptr;
  bool hasRegion = false;
  bool isExchanged = false;
  amrex::Vector<amrex::MultiFab> totalFlux, extraFlux, gain;
  amrex::Vector<amrex::Vector<amrex::MultiFab> > memory;

  amrex::Long nRetry = 0, nBorrow = 0, nMixed = 0;
  amrex::Real maxSwitch = 0.0;
  amrex::Real maxPassChange = 0.0;
};

#endif
