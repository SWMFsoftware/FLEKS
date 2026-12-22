#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <AMReX.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include "Domain.h"
#include "SimDomains.h"
#include "show_git_info.h"

// Normal completion clears this registry before Finalize(). Keep the empty
// registry alive on abnormal process termination to avoid static destruction
// after AMReX has finalized its allocators.
Domains& fleksDomains = *new Domains;

extern "C" {
void timing_start_c(size_t* nameLen, char* name) {}
void timing_stop_c(size_t* nameLen, char* name) {}

#ifdef _PT_COMPONENT_
void OH_get_charge_exchange_wrapper(double* /*rhoIon*/, double* /*cs2Ion*/,
                                    double /*uIon_D*/[3], double* /*rhoNeu*/,
                                    double* /*cs2Neu*/, double /*uNeu_D*/[3],
                                    double /*sourceIon_V*/[5],
                                    double /*sourceNeu_V*/[5]) {}

void OH_get_charge_exchange_region(int* iRegion, double* /*r*/,
                                   double* /*rhoDim*/, double* /*u2Dim*/,
                                   double* /*uSW2Dim*/, double* /*tempDim*/,
                                   double* /*tempPu2Dim*/, double* /*mach2*/,
                                   double* /*machPUI2*/, double* /*machSW2*/,
                                   double* /*levHP*/) {
  if (iRegion)
    *iRegion = -1;
}

void OH_get_solar_wind(double* /*x*/, double* /*y*/, double* /*z*/,
                       double* /*numDen*/, double* /*ur*/, double* /*temp*/,
                       double /*b*/[3]) {}
#endif
}

namespace {

void load_param_file(const std::string& filename, std::string& paramString,
                     int depth = 0) {
  if (depth > 10)
    amrex::Abort("Error: #INCLUDE nesting exceeded 10 levels at " + filename);

  std::ifstream infile(filename);
  if (!infile.is_open())
    amrex::Abort("Error: Could not open parameter file " + filename);

  std::string line, token;
  while (std::getline(infile, line)) {
    token.clear();
    std::istringstream(line) >> token;
    if (token == "#INCLUDE" || token == "#INCLUDE_FLEKS1") {
      std::string nextLine, includeFile;
      if (!std::getline(infile, nextLine) ||
          !(std::istringstream(nextLine) >> includeFile)) {
        amrex::Abort("Error: Missing filename after " + token + " in " +
                     filename);
      }
      load_param_file(includeFile, paramString, depth + 1);
    } else {
      paramString += line + "\n";
    }
  }
}

std::string prepare_standalone_run() {
  std::string paramString;

  if (amrex::ParallelDescriptor::MyProc() == 0) {
    load_param_file("PARAM.in", paramString);
  }

  int paramLen = static_cast<int>(paramString.length());
  amrex::ParallelDescriptor::Bcast(&paramLen, 1, 0);
  if (amrex::ParallelDescriptor::MyProc() != 0) {
    paramString.resize(paramLen);
  }
  if (paramLen > 0) {
    amrex::ParallelDescriptor::Bcast(paramString.data(), paramLen, 0);
  }

  if (amrex::ParallelDescriptor::IOProcessor()) {
    std::filesystem::create_directories("PC/plots");
    std::filesystem::create_directories("PC/restartOUT");
  }

  return paramString;
}

std::vector<std::string> split_sessions(const std::string& paramString) {
  // #RUN ends one parameter session. The final commands also form a session
  // when the input has no trailing #RUN.
  std::vector<std::string> lines;
  std::istringstream stream(paramString);
  std::string line;
  while (std::getline(stream, line)) {
    lines.push_back(line + "\n");
  }

  auto has_content = [](const std::string& s) {
    return s.find_first_not_of(" \t\r\n") != std::string::npos;
  };

  std::vector<std::string> sessions;
  std::string currentSession;

  for (size_t i = 0; i < lines.size(); ++i) {
    const std::string& l = lines[i];
    auto pos = l.find_first_not_of(" \t");
    bool isRun =
        (pos != std::string::npos && l.rfind("#RUN", pos) == pos &&
         (pos + 4 >= l.size() || l[pos + 4] == ' ' || l[pos + 4] == '\t' ||
          l[pos + 4] == '\r' || l[pos + 4] == '\n' || l[pos + 4] == '#'));

    currentSession += l;

    if (isRun) {
      if (has_content(currentSession)) {
        sessions.push_back(currentSession);
      }
      currentSession.clear();
    }
  }

  if (has_content(currentSession)) {
    sessions.push_back(currentSession);
  }

  if (sessions.empty()) {
    sessions.push_back(paramString);
  }

  return sessions;
}

void read_stop_criteria(const std::string& paramString, int& maxIter,
                        amrex::Real& timeMax) {
  ReadParam reader;
  reader = paramString;

  reader.set_verbose(false);

  std::string command;
  while (reader.get_next_command(command)) {
    if (command == "#STOP") {
      reader.set_verbose(amrex::ParallelDescriptor::IOProcessor());
      reader.read_var("MaxIter", maxIter);
      reader.read_var("TimeMax", timeMax);
      break;
    }
  }
}

} // namespace

int main(int argc, char* argv[]) {
  using namespace amrex;

#ifdef FPE_TRAP
  // Stop at an invalid operation, a division by zero or an overflow. FPE_TRAP
  // is set by the debug flags of the C++ compiler (Config.pl -debug). In the
  // coupled code the Fortran main program switches on the same traps.
  Initialize(argc, argv, true, MPI_COMM_WORLD, []() {
    ParmParse pp("amrex");
    pp.add("fpe_trap_invalid", 1);
    pp.add("fpe_trap_zero", 1);
    pp.add("fpe_trap_overflow", 1);
  });
#else
  Initialize(argc, argv);
#endif
  {
    if (ParallelDescriptor::MyProc() == 0)
      print_git_info();

    // 1. Read PARAM.in, broadcast it, and create standalone output directories.
    std::string paramString = prepare_standalone_run();
    std::vector<std::string> sessions = split_sessions(paramString);

    // 2. Initialize Domain
    fleksDomains.add_new_domain();
    fleksDomains.select(0);
    Domain& domain = fleksDomains(0);

    domain.init(0.0, 1, sessions[0], {}, {}, {}, /*isStandalone=*/true);

    // Turn on all cells.
    domain.receive_grid_info();

    // Create grids for all components.
    domain.regrid();

    // 3. Set Initial Conditions
    domain.set_ic();

    // #STOP cycle and time limits are absolute endpoints; each later session
    // updates the same Domain before advancing it to its next endpoint.
    for (size_t iSession = 0; iSession < sessions.size(); ++iSession) {
      if (iSession > 0) {
        domain.update_param(sessions[iSession]);
      }

      int maxIter = -1;
      Real timeMax = 0.0;
      read_stop_criteria(sessions[iSession], maxIter, timeMax);

      if (maxIter < 0 && timeMax <= 0.0) {
        continue;
      }

      while ((maxIter < 0 || domain.tc->get_cycle() < maxIter) &&
             (timeMax <= 0.0 || domain.tc->get_time_si() < timeMax - 1e-10)) {
        domain.update(timeMax);
      }
    }

    amrex::Print() << "\nSimulation finished at time = "
                   << domain.tc->get_time_si() << std::endl;
    {
      std::ostringstream oss;
      oss << std::scientific << std::setprecision(17)
          << "FLEKS_FINAL_STATE cycle=" << domain.tc->get_cycle()
          << " time_si=" << domain.tc->get_time_si();
      amrex::Print() << oss.str() << std::endl;
    }

    // 5. Final output
    domain.write_plots(true);
    domain.write_logs(true);
    fleksDomains.clear();
  }

  Finalize();
  return 0;
}
