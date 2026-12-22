default: EXE

.PHONY: default help GITINFO EXE FLEKS install LIB CONVERTER PIDL PDF rundir \
	clean distclean allclean compile_commands AMREX

-include Makefile.conf
-include Makefile.def

help:
	@echo Makefile targets:
	@echo
	@echo 'make AMREX                  - compile and install configured AMReX library'
	@echo 'make EXE                    - compile standalone executable'
	@echo 'make FLEKS                  - same as make EXE'
	@echo 'make LIB                    - compile libPC.a for SWMF'
	@echo 'make CONVERTER              - compile format converter (converter.exe)'
	@echo 'make PIDL                   - compile PostIDL.exe for post-processing'
	@echo 'make PDF                    - build doc/USERMANUAL.pdf from PARAM.XML'
	@echo 'make clean                  - remove object files'
	@echo 'make distclean              - remove all files not part of CVS'
	@echo

include/show_git_info.h: include/show_git_info.h.orig
	cp -f include/show_git_info.h.orig include/show_git_info.h

include/Constants.h: include/Constants.h.orig
	cp -f include/Constants.h.orig include/Constants.h 

Makefile.def Makefile.conf:
	./Config.pl -install

GITINFO: include/show_git_info.h
	${SCRIPTDIR}/gitall -r=c > include/show_git_info.h

SHARE_LIB = $(LIBDIR)/libSHARE.a

define prepare_exe
	@if [ ! -d $(SHAREDIR) ]; then \
		echo "--- Configuring FLEKS dependencies (missing $(SHAREDIR)) ---"; \
		./Config.pl -install; \
	fi
	@if [ ! -f Makefile.conf ]; then \
		echo "--- Configuring FLEKS ---"; \
		./Config.pl -install; \
	fi
	@if [ ! -f $(SHARE_LIB) ]; then \
		echo "--- Building libSHARE.a ---"; \
		$(MAKE) -C $(SHAREDIR) LIB; \
	fi
endef

AMREX:
	@if [ ! -f Makefile.conf ]; then \
		echo "--- Configuring FLEKS ---"; \
		./Config.pl -install; \
	fi
	+MAKE_CMD="$(MAKE)" AMREX_DIR="$(UTILDIR)/AMREX" \
		FORTRAN_COMPILER="$(FORTRAN_COMPILER_NAME)" \
		C_COMPILER="$(C_COMPILER_NAME)" \
		LINK_F90="$(LINK.f90)" \
		OPENMPFLAG="$(OPENMPFLAG)" \
		AMREX_DEBUG="$(if $(strip $(DEBUG)),yes,no)" \
		CUDA_ARCH="$(CUDA_ARCH)" \
		tools/build_amrex.sh

EXE: include/show_git_info.h compile_commands
	+$(call prepare_exe)
	$(MAKE) AMREX
	$(MAKE) GITINFO
	$(MAKE) -C src EXE

FLEKS: EXE

bin:
	mkdir -p bin

install: bin include/Constants.h

LIB: bin include/Constants.h compile_commands
	@if [ ! -f $(SHARE_LIB) ]; then \
		echo ""; \
		echo "ERROR: Cannot make LIB outside a built SWMF tree."; \
		echo "       Use 'make EXE' for standalone."; \
		echo ""; \
		exit 1; \
	fi
	@if [ ! -f $(INCLDIR)/con_comp_param.mod ]; then \
		echo ""; \
		echo "ERROR: Cannot make LIB outside a built SWMF tree."; \
		echo "       Use 'make EXE' for standalone."; \
		echo ""; \
		exit 1; \
	fi
	$(MAKE) AMREX
	$(MAKE) -C src LIB
	$(MAKE) -C srcInterface LIB

# The format converter is a separate tool with its own main() and its own
# Makefile (see Converter/); it is not part of libFLEKS.a.
CONVERTER: bin
	+$(call prepare_exe)
	$(MAKE) AMREX
	$(MAKE) -C Converter CONVERTER

PIDL:
	cd ${SHAREDIR}; $(MAKE) PIDL
	@echo ' '
	@echo Program PostIDL has been brought up to date.
	@echo ' '

PDF:
	$(MAKE) -C doc/Tex cleanpdf
	$(MAKE) -C doc/Tex PDF

rundir:
	mkdir -p ${RUNDIR}/${COMPONENT}
	(cd ${RUNDIR}/${COMPONENT}; \
		mkdir restartIN restartOUT plots;\
		ln -s ${BINDIR}/PostIDL.exe .; \
		cp    ${SCRIPTDIR}/pIDL .)
	(cd ${RUNDIR}; \
		if [ -f ${BINDIR}/FLEKS.exe ]; then ln -s ${BINDIR}/FLEKS.exe .; fi; \
		cp    ${SCRIPTDIR}/PostProc.pl .)


clean:
	$(MAKE) -C src clean
	$(MAKE) -C srcInterface clean
	$(MAKE) -C Converter clean
	rm -rf bin/*

distclean:
	-@./Config.pl -uninstall

allclean:
	-@(cd src; $(MAKE) distclean)
	-@(cd srcInterface; $(MAKE) distclean)
	-@$(MAKE) -C Converter distclean
	-@$(MAKE) -C doc/Tex cleanpdf
	-@rm -rf *~ ./bin lib ${TESTDIR} include/Constants.h
	-@rm -f test*.diff

compile_commands:
	-rm -f compile_commands.json
	-python3 tools/generate_compile_commands.py
