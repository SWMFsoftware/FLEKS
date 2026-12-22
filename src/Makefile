-include ../Makefile.def
include ../Makefile.conf

SEARCH_C = -I../include -I${SHAREDIR} ${AMREXSEARCH} -I${UTILDIR}/AMREX/Src/LinearSolvers
VERBOSE_GMRES = 
SIMD_FLAGS = -march=native -fopenmp-simd
USE_MI_COUPLING = no
ifeq (${USE_MI_COUPLING},yes)
  MI_FLAGS = -D_MI_COUPLING_
  MI_SRCS = $(wildcard mi/*.cpp)
endif
FLAGC_EXTRA = -D_${COMPONENT}_COMPONENT_ ${VERBOSE_GMRES} ${MI_FLAGS}

FLAGCC += ${SIMD_FLAGS}

-include Makefile.DEPEND

LIBFLEKS = libFLEKS.a

# source files
#
# Everything in this directory and in ic/ belongs to libFLEKS.a, except the two
# translation units that carry their own main() and are linked separately:
# main.cpp into ../bin/FLEKS.exe, Converter.cpp into ../bin/converter.exe.
# $(sort) fixes the archive member order: $(wildcard) returns directory order,
# which is not reproducible across machines.
SRCS := $(sort $(filter-out main.cpp Converter.cpp, \
                 $(wildcard *.cpp) $(wildcard ic/*.cpp) ${MI_SRCS}))

OBJECTS := $(patsubst %, %.o,$(basename $(SRCS)))

# The AMReX/IDL -> VTK/TEC format converter is no longer part of this library;
# it is built from ../Converter with its own Makefile.

default: EXE

EXE:
	$(MAKE) LIB
	$(MAKE) main.o
	mkdir -p ../bin
	${LINK.cpp} -o ../bin/FLEKS.exe main.o \
		-L. -lFLEKS -L${LIBDIR} -lSHARE ${OPENMPFLAG} ${AMREXLIB} ${CPPLIB} ${MPILIB}

DEPEND:
	@perl ${SCRIPTDIR}/depend.pl ${SEARCH_C} ${OBJECTS} main.o

LIB: DEPEND
	$(MAKE) ${LIBFLEKS}
	@echo
	@echo ${LIBFLEKS} has been brought up to date.
	@echo

${LIBFLEKS}:${OBJECTS}	
	${AR} ${LIBFLEKS} ${OBJECTS}

clean:
	-@(rm -f ${OBJECTS} mi/*.o main.o ${LIBFLEKS})
	-@(rm -rf .d)

distclean: clean


#FLAGCC_EXCEPTION =

#ifeq (${C_COMPILER_NAME},icc)
#	FLAGCC_EXCEPTION = -no-ip -no-vec -fno-inline
#endif

# OH-PT simulations may fail with -O2 but without -no-ip -no-vec -fno-inline
# on Pleiades (icc). It seems the failure is caused by the split_particles()
# method. The crash can not be re-produced with -O1 or -O0 or with gcc. It
# can be an icc bug.
#Particles.o: Particles.cpp
#	${COMPILE.mpicxx} ${FLAGCC} ${FLAGCC_EXCEPTION}  Particles.cpp
