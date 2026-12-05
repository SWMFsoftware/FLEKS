#ifndef _TIMECTR_H_
#define _TIMECTR_H_

#include <algorithm>
#include <cctype>
#include <math.h>
#include <string>

#include <AMReX.H>
#include <AMReX_Print.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include "PlotWriter.h"

class TimeCtr;

class EventCtr {
private:
  TimeCtr *tc;

  // In SI unit
  amrex::Real dtEvent;
  amrex::Real lastTime;
  amrex::Real nextTime;
  bool useDt;
  int nCount;

  int dnEvent;
  int nLast;
  int nNext;
  bool useDn;
  int multiple;

public:
  EventCtr(TimeCtr *tcIn, const amrex::Real dtIn = -1, const int dnIn = -1,
           const int dnMultipleIn = 1);

  void init(const amrex::Real dtIn, const int dnIn = -1);

  bool is_time_to(bool doForce = false);

  amrex::Real get_next_time(amrex::Real tRef) const;

  void set_multiple(const int in) { multiple = in; }
};

class PlotCtr : public EventCtr {
public:
  PlotWriter writer;

public:
  PlotCtr(const MPI_Comm &ic, TimeCtr *tcIn, const int idIn = 0,
          const amrex::Real dtIn = -1, const int dnIn = -1,
          const std::string plotStringIN = "", const amrex::Real dxIn = 1,
          const std::string plotVarIn = "",
          const amrex::RealVect plotMinIn_D = { AMREX_D_DECL(1, 1, 1) },
          const amrex::RealVect plotMaxIn_D = { AMREX_D_DECL(-1, -1, -1) },
          const int nSpeciesIn = 2)
      : EventCtr(tcIn, dtIn, dnIn),
        writer(ic, idIn, plotStringIN, dxIn, plotVarIn, plotMinIn_D,
               plotMaxIn_D, nSpeciesIn) {}
};

class TimeCtr {
public:
  enum class AdaptiveDtMode { Auto, Physics, Legacy };

private:
  amrex::Real timeNowSI;
  amrex::Real dtSI, dtMaxSI;
  amrex::Real nextDtSI;

  // The time step when the grid is empty.
  amrex::Real dummyDtSI;

  amrex::Real cfl;
  AdaptiveDtMode dtMode = AdaptiveDtMode::Auto;
  amrex::Real cLightMax = 2.0;

  amrex::Real si2no;
  amrex::Real no2si;
  long int cycle;

  // Unconstrained step sizes saved when dt is truncated to hit an event.
  amrex::Real savedDtSI = -1.0;
  amrex::Real savedNextDtSI = -1.0;
  bool isDtLimited = false;

  amrex::Real find_next_event_time(amrex::Real tRef,
                                   amrex::Real timeLimit = -1.0) const;

  // public member variables.
public:
  amrex::Vector<PlotCtr> plots;

  EventCtr restart;

  EventCtr picLog;

  EventCtr ptLog;

  EventCtr loadBalance;

  EventCtr monitor;

  // public methods
public:
  TimeCtr()
      : timeNowSI(0),
        dtSI(-1),
        dtMaxSI(-1),
        nextDtSI(-1),
        dummyDtSI(1),
        cfl(0.2),
        si2no(1),
        no2si(1),
        cycle(0),
        restart(this, -1, -1),
        picLog(this, -1, 10),
        ptLog(this, -1, 10),
        loadBalance(this, -1, -1),
        monitor(this, -1, 10) {}

  void set_si2no(const amrex::Real si2noIn) {
    si2no = si2noIn;
    no2si = 1. / si2no;
  }
  void set_no2si(const amrex::Real no2siIn) {
    no2si = no2siIn;
    si2no = 1. / no2si;
  }

  void set_cycle(long int cycleIn) { cycle = cycleIn; }
  long int get_cycle() const { return cycle; }

  void set_time(const amrex::Real timeIn) { timeNowSI = timeIn * no2si; }
  void set_time_si(const amrex::Real timeIn) { timeNowSI = timeIn; }
  amrex::Real get_time() const { return timeNowSI * si2no; }
  amrex::Real get_time_si() const { return timeNowSI; }

  void set_dt(const amrex::Real dtIn) { dtSI = dtIn * no2si; }
  void set_dt_si(const amrex::Real dtIn) { dtSI = dtIn; }
  amrex::Real get_dt() const { return dtSI * si2no; }
  amrex::Real get_dt_si() const { return dtSI; }

  void set_dt_max(const amrex::Real dtIn) { dtMaxSI = dtIn * no2si; }
  void set_dt_max_si(const amrex::Real dtIn) { dtMaxSI = dtIn; }
  amrex::Real get_dt_max() const { return dtMaxSI * si2no; }
  amrex::Real get_dt_max_si() const { return dtMaxSI; }

  void set_next_dt(amrex::Real in) { nextDtSI = in * no2si; }
  void set_next_dt_si(amrex::Real in) { nextDtSI = in; }
  amrex::Real get_next_dt() { return nextDtSI * si2no; }
  amrex::Real get_next_dt_si() { return nextDtSI; }

  void set_dummy_dt(amrex::Real in) { dummyDtSI = in * no2si; }
  void set_dummy_dt_si(amrex::Real in) { dummyDtSI = in; }
  amrex::Real get_dummy_dt() { return dummyDtSI * si2no; }
  amrex::Real get_dummy_dt_si() { return dummyDtSI; }

  void set_cfl(amrex::Real in) { cfl = in; }
  amrex::Real get_cfl() { return cfl; }

  void set_dt_mode(const std::string &modeIn) {
    std::string mode = modeIn;
    std::transform(mode.begin(), mode.end(), mode.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    if (mode == "auto") {
      dtMode = AdaptiveDtMode::Auto;
    } else if (mode == "physics") {
      dtMode = AdaptiveDtMode::Physics;
    } else if (mode == "legacy") {
      dtMode = AdaptiveDtMode::Legacy;
    } else {
      amrex::Abort("Invalid #TIMESTEPPING dtMode: " + modeIn +
                   " (expected auto, physics, or legacy).");
    }
  }
  AdaptiveDtMode get_dt_mode() const { return dtMode; }

  void set_c_light_max(amrex::Real in) {
    if (in <= 0.0) {
      amrex::Abort("Invalid #TIMESTEPPING cLightMax: must be > 0.");
    }
    cLightMax = in;
  }
  amrex::Real get_c_light_max() const { return cLightMax; }

  bool is_dt_limited() const { return isDtLimited; }

  void update(amrex::Real timeLimit = -1.0);

  void restore_unconstrained_dt() {
    if (isDtLimited) {
      dtSI = savedDtSI;
      nextDtSI = savedNextDtSI;
      isDtLimited = false;
    }
  }
};

#endif
