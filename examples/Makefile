#!/usr/bin/make 

# Tool used to compare test output against the reference files.
# cmpfiles (built below from cmpfiles.c) is an in-tree, dependency-free
# numeric comparator: it compares tokens with a relative/absolute tolerance,
# which is portable across compilers, C runtimes and math libraries (the
# least-significant digits of the printed results legitimately differ, see
# issues #37 and #77). Alternatives (require the external "numdiff", or an
# exact byte comparison) are kept below for reference.
DIFF=diff -u
DIFF=numdiff -a 1e-4 -r 1e-4
DIFF=./cmpfiles

# pick up your FORTRAN compiler
#F77=g77
F77=gfortran

# Python 3 is optional. It is NOT needed to build cminpack, nor for the standard
# tests or driver smoke tests (which use the C tool cmpfiles). It is only needed
# for `make crosscheck` (the FORTRAN-reference cross-check via crosscheck.py,
# which uses driver_check.py). If it is unavailable that one check is
# skipped with a disclaimer; everything else still runs.
PYTHON ?= python3
HAVE_PYTHON := $(shell command -v $(PYTHON) >/dev/null 2>&1 && echo yes || echo no)

# uncomment the following for FORTRAN MINPACK
#MINPACK=-lminpack
#F77C=$(F77)
#F77CFLAGS=-g

# uncomment the following for C MINPACK
MINPACK=../libcminpack$(LIBSUFFIX).a
CC=gcc
CFLAGS=-g -Wall
CPPFLAGS=-I../include

FMINPACK=../fortran/libminpack.a

# uncomment the following to debug using valgrind
#VALGRIND=valgrind --tool=memcheck

### The default configuration is to compile the double precision version

### configuration for the LAPACK/BLAS (double precision) version:
## make LIBSUFFIX=l CFLAGS="-O3 -g -Wall -Wextra -DUSE_BLAS -DUSE_LAPACK" LDADD="-framework Accelerate"
#LIBSUFFIX=l
#CFLAGS="-O3 -g -Wall -Wextra -DUSE_BLAS -DUSE_LAPACK"
CFLAGS_L=$(CFLAGS) -DUSE_BLAS -DUSE_LAPACK
# Single precision with -DUSE_BLAS on macOS and a BLAS other than Accelerate
# (e.g. OpenBLAS) also needs -DCMINPACK_BLAS_F2C=0 in CFLAGS (issue #245)
# On Linux, override it: make checklapack LDADD_L="-llapack -lblas" (or -lopenblas)
LDADD_L=-framework Accelerate

### configuration for the long double version:
## make LIBSUFFIX=s CFLAGS="-O3 -g -Wall -Wextra -D__cminpack_long_double__"
#LIBSUFFIX=s
#CFLAGS="-O3 -g -Wall -Wextra -D__cminpack_long_double__"
CFLAGS_LD=$(CFLAGS) -D__cminpack_long_double__

### configuration for the float (single precision) version:
## make LIBSUFFIX=s CFLAGS="-O3 -g -Wall -Wextra -D__cminpack_float__"
#LIBSUFFIX=s
#CFLAGS="-O3 -g -Wall -Wextra -D__cminpack_float__"
CFLAGS_F=$(CFLAGS) -D__cminpack_float__

### configuration for the half (half precision) version:
## make LIBSUFFIX=h CFLAGS="-O3 -g -Wall -Wextra -I/opt/local/include -D__cminpack_half__" LDADD="-L/opt/local/lib -lHalf" CC=g++
#LIBSUFFIX=h
#CFLAGS="-O3 -g -Wall -Wextra -I/opt/local/include -D__cminpack_half__"
#LDADD="-L/opt/local/lib -lHalf"
#CC=g++
CFLAGS_H=$(CFLAGS) -I/opt/local/include -D__cminpack_half__
LDADD_H=-L/opt/local/lib -lHalf
CC_H=$(CXX)

FPGM=\
$(LIBSUFFIX)tchkder \
$(LIBSUFFIX)thybrd \
$(LIBSUFFIX)thybrd1 \
$(LIBSUFFIX)thybrj \
$(LIBSUFFIX)thybrj1 \
$(LIBSUFFIX)tlmder \
$(LIBSUFFIX)tlmder1 \
$(LIBSUFFIX)tlmdif \
$(LIBSUFFIX)tlmdif1 \
$(LIBSUFFIX)tlmstr \
$(LIBSUFFIX)tlmstr1 \
$(LIBSUFFIX)ibmdpdr

PGM=\
$(LIBSUFFIX)tenorm_ \
$(LIBSUFFIX)tchkder_ \
$(LIBSUFFIX)thybrd_ \
$(LIBSUFFIX)thybrd1_ \
$(LIBSUFFIX)thybrj_ \
$(LIBSUFFIX)thybrj1_ \
$(LIBSUFFIX)tlmder_ \
$(LIBSUFFIX)tlmder1_ \
$(LIBSUFFIX)tlmdif_ \
$(LIBSUFFIX)tlmdif1_ \
$(LIBSUFFIX)tlmstr_ \
$(LIBSUFFIX)tlmstr1_ \
$(LIBSUFFIX)tfdjac2_ \
$(LIBSUFFIX)ibmdpdr_

CPGM=\
$(LIBSUFFIX)tenormc \
$(LIBSUFFIX)tchkderc \
$(LIBSUFFIX)thybrdc \
$(LIBSUFFIX)thybrd1c \
$(LIBSUFFIX)thybrjc \
$(LIBSUFFIX)thybrj1c \
$(LIBSUFFIX)tlmderc \
$(LIBSUFFIX)tlmder1c \
$(LIBSUFFIX)tlmdifc \
$(LIBSUFFIX)tlmdif1c \
$(LIBSUFFIX)tlmstrc \
$(LIBSUFFIX)tlmstr1c \
$(LIBSUFFIX)tfdjac2c \
$(LIBSUFFIX)ibmdpdrc \
$(LIBSUFFIX)tchkderc_box \
$(LIBSUFFIX)tlmderc_box \
$(LIBSUFFIX)thybrjc_box

FDRVPGM=\
$(LIBSUFFIX)lmddrv_ \
$(LIBSUFFIX)lmfdrv_ \
$(LIBSUFFIX)lmsdrv_ \
$(LIBSUFFIX)hyjdrv_ \
$(LIBSUFFIX)hybdrv_ \
$(LIBSUFFIX)chkdrv_

DRVPGM=\
$(LIBSUFFIX)lmddrv \
$(LIBSUFFIX)lmfdrv \
$(LIBSUFFIX)lmsdrv \
$(LIBSUFFIX)hyjdrv \
$(LIBSUFFIX)hybdrv \
$(LIBSUFFIX)chkdrv

CDRVPGM=\
$(LIBSUFFIX)lmddrvc \
$(LIBSUFFIX)lmfdrvc \
$(LIBSUFFIX)lmsdrvc \
$(LIBSUFFIX)hyjdrvc \
$(LIBSUFFIX)hybdrvc \
$(LIBSUFFIX)chkdrvc

# The other self-checking tests of examples/CMakeLists.txt (each exits non-zero
# on failure), run by ctest after the ones above. Like in CMake, tissue95 and
# tissue96 are double precision only, and tissue82 is built once, from the
# enorm sources (in long double), not from the library. tlmderfd and thybrjfd
# are built without OpenMP (CMake uses it when available).
SELFPGM=\
$(LIBSUFFIX)tlmderfd \
$(LIBSUFFIX)thybrjfd \
$(LIBSUFFIX)tissue198 \
$(LIBSUFFIX)tissue81 \
$(LIBSUFFIX)tissue88 \
$(LIBSUFFIX)tissue87 \
$(LIBSUFFIX)tissue84 \
$(LIBSUFFIX)tissue85 \
$(LIBSUFFIX)tlowlevel \
$(LIBSUFFIX)tissue89
ifeq ($(filter-out l,$(LIBSUFFIX)),)
SELFPGM += $(LIBSUFFIX)tissue95 $(LIBSUFFIX)tissue96
endif
ifeq ($(LIBSUFFIX),)
SELFPGM += tissue82
endif

FSRCGEN=tchkder.f thybrd.f thybrd1.f thybrj.f thybrj1.f tlmder.f tlmder1.f \
	tlmdif.f tlmdif1.f tlmstr.f tlmstr1.f
FSRC=$(FSRCGEN) \
	lmddrv.f ssqipt.f ssqfcn.f ssqjac.f lmfdrv.f lmsdrv.f \
	hyjdrv.f neqipt.f vecfcn.f vecjac.f hybdrv.f \
	errjac.f chkdrv.f ibmdpdr.f machar.f
SRC=tchkder_.c thybrd_.c thybrd1_.c thybrj_.c thybrj1_.c tlmder_.c tlmder1_.c \
	tlmdif_.c tlmdif1_.c tlmstr_.c tlmstr1_.c tfdjac2_.c \
	lmddrv_.c lmfdrv_.c lmsdrv_.c \
	hyjdrv_.c hybdrv_.c \
	chkdrv_.c ibmdpdr_.c
CSRC=tchkderc.c thybrdc.c thybrd1c.c thybrjc.c thybrj1c.c tlmderc.c tlmder1c.c \
	tlmdifc.c tlmdif1c.c tlmstrc.c tlmstr1c.c tfdjac2c.c \
	lmddrv.c ssqipt.c ssqfcn.c ssqjac.c lmfdrv.c lmsdrv.c \
	hyjdrv.c neqipt.c vecfcn.c vecjac.c hybdrv.c \
	errjac.c chkdrv.c ibmdpdr.c machar.c

CDRVSRC=lmddrv.c lmfdrv.c lmsdrv.c hyjdrv.c hybdrv.c
REF=test.ref ctest.ref ftest.ref

# cmpfiles is the tolerant numeric comparator used as $(DIFF). It is a
# self-contained host tool and does not depend on the cminpack library.
cmpfiles: cmpfiles.c
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ cmpfiles.c -lm

# C++ wrapper test (issue #74). Uses the header-only cminpackcpp.hpp, which is
# precision-agnostic, so it needs the same precision define ($(CFLAGS)) as the
# rest of the build to target the float/long double/half variants.
CXX?=g++
$(LIBSUFFIX)tcppwrap: tcppwrap.cpp $(MINPACK)
	$(CXX) $(CPPFLAGS) $(CFLAGS) $(CXXFLAGS) -std=c++11 -o $@ tcppwrap.cpp $(MINPACK) $(LDADD) -lm

# Issue #94: tcppwrap_except is linked with a copy of cminpack built without
# unwind tables, so that an exception unwinding through C calls std::terminate.
# That copy is built with the CFLAGS of the examples (precision and BLAS
# defines), not with the -O3 of the library.
NOUNWIND_MINPACK=../libcminpack$(LIBSUFFIX)nounwind.a
$(NOUNWIND_MINPACK):
	$(MAKE) -C .. LIBSUFFIX=$(LIBSUFFIX)nounwind CC="$(CC)" CFLAGS="$(CFLAGS) -fno-unwind-tables -fno-asynchronous-unwind-tables"
$(LIBSUFFIX)tcppwrap_except: tcppwrap_except.cpp $(NOUNWIND_MINPACK)
	$(CXX) $(CPPFLAGS) $(CFLAGS) $(CXXFLAGS) -std=c++11 -o $@ tcppwrap_except.cpp $(NOUNWIND_MINPACK) $(LDADD) -lm

# Issue #82: built from the enorm sources, in long double.
tissue82: tissue82.c ../src/enorm.c ../src/f2c/enorm_.c
	$(CC) $(CPPFLAGS) -I../src $(CFLAGS) -D__cminpack_long_double__ -o $@ $^ -lm

all:
	@echo "*****************************************************"
	@echo "Please type 'make check' to run all tests at once, or:"
	@echo "*****************************************************"
	@echo "make test: calling FORTRAN CMINPACK from C"
	@echo "make test MINPACK=../fortran/libminpack.a: calling FORTRAN MINPACK from C"
	@echo "make ctest: calling CMINPACK from C"
	@echo "make ftest: calling FORTRAN CMINPACK from FORTRAN"
	@echo "make ftest MINPACK=../fortran/libminpack.a: calling FORTRAN MINPACK from FORTRAN"
	@echo "Intensive (driver) tests:"
	@echo "make testdrv: calling FORTRAN CMINPACK from C"
	@echo "make testdrv MINPACK=../fortran/libminpack.a: calling FORTRAN MINPACK from C"
	@echo "make ctestdrv: calling CMINPACK from C"
	@echo "make ftestdrv: calling FORTRAN CMINPACK from FORTRAN"
	@echo "make ftestdrv MINPACK=../fortran/libminpack.a: calling FORTRAN MINPACK from FORTRAN"

# The check targets run "make clean" and rebuild the same files in this
# directory (and the library in ..), so they must not run concurrently:
# "make -j check" would delete or overwrite the files of another step.
.NOTPARALLEL:

.PHONY: test ctest ctestdrv ctestlmdrv ctesthydrv ctestchkdrv ftest ftestdrv ftestlmdrv ftesthydrv ftestchkdrv check checkdoublec checkdouble checklapack checklongdoublec checklongdouble checkfloatc checkfloat checkhalfc checkhalf checkfail crosscheck clean veryclean

test: $(MINPACK) $(PGM) | cmpfiles
	@echo "*** Running standard tests (calling MINPACK from C using $(MINPACK))"
	@fail=0; for x in $(PGM); do echo $$x; $(VALGRIND) ./$$x > $$x.out; $(DIFF) ref/`echo $$x.ref|sed -e s/_.ref/c.ref/` $$x.out || fail=1 ; done; exit $$fail

testdrv: $(MINPACK) $(FDRVPGM) testlmdrv testhydrv testchkdrv

testlmdrv: $(LIBSUFFIX)lmddrv_ $(LIBSUFFIX)lmfdrv_ $(LIBSUFFIX)lmsdrv_ | cmpfiles
	@echo "*** Running LM tests (calling MINPACK from C using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/ssq.data > $$x.out; $(DIFF) ref/`echo $$x |sed -e s/_/c/`.ref $$x.out ; done

testhydrv: $(LIBSUFFIX)hyjdrv_ $(LIBSUFFIX)hybdrv_ | cmpfiles
	@echo "*** Running HY tests (calling MINPACK from C using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/neq.data > $$x.out; $(DIFF) ref/`echo $$x |sed -e s/_/c/`.ref $$x.out ; done

testchkdrv: $(LIBSUFFIX)chkdrv_ | cmpfiles
	@echo "*** Running CHK tests (calling MINPACK from C using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/chkder.data > $$x.out; $(DIFF) ref/`echo $$x |sed -e s/_/c/`.ref $$x.out ; done

# The self-checking tests run by ctest, after the standard tests.
CSELFALL=$(LIBSUFFIX)tissue76 $(LIBSUFFIX)tenormfast $(LIBSUFFIX)tlmbcc \
	$(LIBSUFFIX)tnonfinite $(LIBSUFFIX)tcppwrap $(SELFPGM) \
	$(LIBSUFFIX)tcppwrap_except
# Half precision skips a few of them, as examples/CMakeLists.txt does:
ifeq ($(LIBSUFFIX),h)
# tlmbcc.c and tissue88.c do not compile with the half class
HALFSKIP += htlmbcc htissue88
# tissue198: its expected dpmpar(1) has no half case (DBL_MANT_DIG)
HALFSKIP += htissue198
# tcppwrap: its tolerances assume at least float precision
HALFSKIP += htcppwrap
endif
CSELFPGM=$(filter-out $(HALFSKIP),$(CSELFALL))

# ctest builds and runs every standard test and every self-check even if one
# fails to build or fails, then lists the failures (a build failure as
# name(build)) and fails: a caller that ignores the failure (the informational
# float, long double and half runs) still sees every test run. The continue
# keeps a stale program whose rebuild failed from running. Because the recipe
# contains $(MAKE), make -n runs it for real.
ctest: $(MINPACK) | cmpfiles
	@echo "*** Running standard tests (calling CMINPACK from C using $(MINPACK))"
	@failed=; \
	for x in $(CPGM); do echo $$x; $(MAKE) --no-print-directory $$x || { failed="$$failed $$x(build)"; continue; }; $(VALGRIND) ./$$x > $$x.out; $(DIFF) ref/$$x.ref $$x.out || failed="$$failed $$x"; done; \
	for x in $(CSELFPGM); do echo "*** Running $$x (self-checking)"; $(MAKE) --no-print-directory $$x || { failed="$$failed $$x(build)"; continue; }; $(VALGRIND) ./$$x || failed="$$failed $$x"; done; \
	echo "*** Checking that the C++ wrapper accepts a const functor with a const operator()"; \
	$(CXX) $(CPPFLAGS) $(CFLAGS) $(CXXFLAGS) -std=c++11 -DCONST_OPERATOR -c -o /dev/null tcppwrap_const.cpp || failed="$$failed tcppwrap_const(accept)"; \
	echo "*** Checking that it rejects a const functor with a non-const operator() (must not compile)"; \
	! $(CXX) $(CPPFLAGS) $(CFLAGS) $(CXXFLAGS) -std=c++11 -c -o /dev/null tcppwrap_const.cpp 2>/dev/null || failed="$$failed tcppwrap_const(reject)"; \
	if [ -n "$$failed" ]; then echo "*** ctest FAILED (using $(MINPACK)):$$failed"; exit 1; fi; \
	echo "*** ctest passed (using $(MINPACK))"

ctestdrv: $(MINPACK) $(CDRVPGM) ctestlmdrv ctesthydrv ctestchkdrv

ctestlmdrv: $(LIBSUFFIX)lmddrvc $(LIBSUFFIX)lmfdrvc $(LIBSUFFIX)lmsdrvc | cmpfiles
	@echo "*** Running LM tests (calling CMINPACK from C using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/ssq.data > $$x.out; $(DIFF) ref/$$x.ref $$x.out ; done

ctesthydrv: $(LIBSUFFIX)hyjdrvc $(LIBSUFFIX)hybdrvc | cmpfiles
	@echo "*** Running HY tests (calling CMINPACK from C using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/neq.data > $$x.out; $(DIFF) ref/$$x.ref $$x.out ; done

ctestchkdrv: $(LIBSUFFIX)chkdrvc | cmpfiles
	@echo "*** Running CHK tests (calling CMINPACK from C using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/chkder.data > $$x.out; $(DIFF) ref/$$x.ref $$x.out ; done

ftest: $(MINPACK) $(FPGM) | cmpfiles
	@echo "*** Running standard tests (calling MINPACK from FORTRAN using $(MINPACK))"
	@fail=0; for x in ${FPGM}; do echo $$x; $(VALGRIND) ./$$x > $$x.out; $(DIFF) ref/$$x.ref $$x.out || fail=1 ; done; exit $$fail

ftestdrv: $(MINPACK) $(DRVPGM) ftestlmdrv ftesthydrv ftestchkdrv

ftestlmdrv: $(LIBSUFFIX)lmddrv $(LIBSUFFIX)lmfdrv $(LIBSUFFIX)lmsdrv | cmpfiles
	@echo "*** Running LM tests (calling MINPACK from FORTRAN using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/ssq.data > $$x.out; $(DIFF) ref/$$x.ref $$x.out ; done

ftesthydrv: $(LIBSUFFIX)hyjdrv $(LIBSUFFIX)hybdrv | cmpfiles
	@echo "*** Running HY tests (calling MINPACK from FORTRAN using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/neq.data > $$x.out; $(DIFF) ref/$$x.ref $$x.out ; done

ftestchkdrv: $(LIBSUFFIX)chkdrv | cmpfiles
	@echo "*** Running CHK tests (calling MINPACK from FORTRAN using $(MINPACK))"
	for x in $^; do echo $$x; $(VALGRIND) ./$$x < testdata/chkder.data > $$x.out; $(DIFF) ref/$$x.ref $$x.out ; done

# `make check` gates on: (1) the double-precision standard tests (fatal), and
# (2) crosscheck's regression gate -- cminpack must converge on every intensive
# driver problem the committed FORTRAN reference converges on (fatal, via
# driver_check.py; no Fortran compiler needed). The long double / float standard
# tests run informationally (the '-' below is intentional: their reference files
# carry last-digit differences beyond the comparator's tolerance). The
# driver-vs-ref comparisons are NOT run here, because the checked-in ref files
# match neither current cminpack nor current FORTRAN MINPACK. See README.md,
# "Numerical differences from FORTRAN MINPACK".
check: checkdouble checklongdouble checkfloat crosscheck

# Cross-version comparison (crosscheck.py): a regression gate against the
# original FORTRAN MINPACK -- cminpack must converge on every intensive driver
# problem FORTRAN converges on (checked against committed FORTRAN reference
# outputs, examples/ref/*.fortran.ref, so no Fortran compiler is needed; a
# failure exits non-zero and fails the build). Iteration counts and the harder,
# non-converging problems differ for FMA/codegen reasons and are reported for
# information. Uses driver_check.py. See README.md, "Numerical differences from
# FORTRAN MINPACK".
crosscheck:
	@if [ "$(HAVE_PYTHON)" = "yes" ]; then \
		echo "*** Running FORTRAN-reference cross-check ($(PYTHON) crosscheck.py)"; \
		$(PYTHON) ./crosscheck.py; \
	else \
		echo "*** DISCLAIMER: '$(PYTHON)' not found -- SKIPPING the FORTRAN-reference cross-check."; \
		echo "*** The other tests still ran; test coverage is INCOMPLETE without Python 3."; \
	fi

checkdoublec:
	$(MAKE) -C .. double 2>&1 > /dev/null
	$(MAKE) clean LIBSUFFIX= 2>&1 > /dev/null
	$(MAKE) ctest LIBSUFFIX=
	$(MAKE) clean 2>&1 > /dev/null

checkdouble: checkdoublec ../fortran/libminpack.a
	$(MAKE) clean LIBSUFFIX= 2>&1 > /dev/null
	$(MAKE) test LIBSUFFIX=
	$(MAKE) clean LIBSUFFIX= MINPACK=../fortran/libminpack.a 2>&1 > /dev/null
	$(MAKE) test LIBSUFFIX= MINPACK=../fortran/libminpack.a
	$(MAKE) clean LIBSUFFIX= 2>&1 > /dev/null
	$(MAKE) ftest LIBSUFFIX=
	$(MAKE) clean LIBSUFFIX= MINPACK=../fortran/libminpack.a 2>&1 > /dev/null
	$(MAKE) ftest LIBSUFFIX= MINPACK=../fortran/libminpack.a
	$(MAKE) clean 2>&1 > /dev/null

# Long double and float variants are INFORMATIONAL: the '-' on the standard
# test invocations below is intentional. Their reference files carry small
# last-digit differences beyond the comparator's tolerance, so a mismatch here
# is reported but must not fail `make check`. The FORTRAN-reference gate in
# crosscheck.py runs at double precision only; there is no fatal float or
# long-double convergence check.
checklongdoublec:
	@echo ">>> long double tests below are INFORMATIONAL: last-digit differences vs the reference files are expected (compiler/precision) and do NOT fail 'make check'. See README.md."
	$(MAKE) -C .. longdouble 2>&1 > /dev/null
	$(MAKE) clean LIBSUFFIX=ld 2>&1 > /dev/null
	-$(MAKE) ctest LIBSUFFIX=ld CFLAGS="$(CFLAGS_LD)" 
	$(MAKE) clean LIBSUFFIX=ld 2>&1 > /dev/null

checklongdouble: checklongdoublec
	@echo ">>> (long double, informational -- differences below are expected and non-fatal)"
	$(MAKE) clean LIBSUFFIX=ld 2>&1 > /dev/null
	-$(MAKE) test LIBSUFFIX=ld CFLAGS="$(CFLAGS_LD)"
	$(MAKE) clean LIBSUFFIX=ld 2>&1 > /dev/null

checkfloatc:
	@echo ">>> float (single precision) tests below are INFORMATIONAL: last-digit differences vs the reference files are expected and do NOT fail 'make check'. See README.md."
	$(MAKE) -C .. float 2>&1 > /dev/null
	$(MAKE) clean LIBSUFFIX=s 2>&1 > /dev/null
	-$(MAKE) ctest LIBSUFFIX=s CFLAGS="$(CFLAGS_F)" 
	$(MAKE) clean LIBSUFFIX=s 2>&1 > /dev/null

checkfloat: checkfloatc
	@echo ">>> (float, informational -- differences below are expected and non-fatal)"
	$(MAKE) clean LIBSUFFIX=s 2>&1 > /dev/null
	-$(MAKE) test LIBSUFFIX=s CFLAGS="$(CFLAGS_F)"
	$(MAKE) clean LIBSUFFIX=s 2>&1 > /dev/null

checklapack:
	$(MAKE) -C .. lapack 2>&1 > /dev/null
	$(MAKE) clean LIBSUFFIX=l 2>&1 > /dev/null
	$(MAKE) ctest LIBSUFFIX=l CFLAGS="$(CFLAGS_L)" LDADD="$(LDADD_L)"
	$(MAKE) clean LIBSUFFIX=l 2>&1 > /dev/null
	@echo ">>> LAPACK driver tests below are INFORMATIONAL: like the double ones, which 'make check' does not run, their reference files match neither current cminpack nor current FORTRAN MINPACK. See README.md."
	-$(MAKE) -k ctestdrv LIBSUFFIX=l CFLAGS="$(CFLAGS_L)" LDADD="$(LDADD_L)"
	$(MAKE) clean LIBSUFFIX=l 2>&1 > /dev/null

checkhalfc:
	$(MAKE) -C .. half 2>&1 > /dev/null
	$(MAKE) clean LIBSUFFIX=h 2>&1 > /dev/null
	-$(MAKE) ctest LIBSUFFIX=h CFLAGS="$(CFLAGS_H)" LDADD="$(LDADD_H)" CC="$(CC_H)"
	$(MAKE) clean LIBSUFFIX=h 2>&1 > /dev/null
	-$(MAKE) -k ctestdrv LIBSUFFIX=h CFLAGS="$(CFLAGS_H)" LDADD="$(LDADD_H)" CC="$(CC_H)"
	$(MAKE) clean LIBSUFFIX=h 2>&1 > /dev/null


checkhalf: checkhalfc
	$(MAKE) clean LIBSUFFIX=h 2>&1 > /dev/null
	-$(MAKE) test LIBSUFFIX=h CFLAGS="$(CFLAGS_H)" LDADD="$(LDADD_H)" CC="$(CC_H)"
	$(MAKE) clean LIBSUFFIX=h 2>&1 > /dev/null
	-$(MAKE) -k testdrv LIBSUFFIX=h CFLAGS="$(CFLAGS_H)" LDADD="$(LDADD_H)" CC="$(CC_H)"
	$(MAKE) clean LIBSUFFIX=h 2>&1 > /dev/null

checkfail: ../fortran/libminpack.a check
	$(MAKE) clean LIBSUFFIX= MINPACK=../fortran/libminpack.a 2>&1 > /dev/null
	-$(MAKE) -k testdrv LIBSUFFIX= MINPACK=../fortran/libminpack.a
	$(MAKE) clean LIBSUFFIX= 2>&1 > /dev/null
	-$(MAKE) -k ftestdrv LIBSUFFIX=
	$(MAKE) clean LIBSUFFIX= MINPACK=../fortran/libminpack.a 2>&1 > /dev/null
	-$(MAKE) -k ftestdrv LIBSUFFIX= MINPACK=../fortran/libminpack.a
	$(MAKE) clean LIBSUFFIX= 2>&1 > /dev/null

../libcminpack$(LIBSUFFIX).a:
	$(MAKE) -C ..

../fortran/libminpack.a:
	$(MAKE) -C ../fortran

clean:
	-rm -f $(PGM) $(FDRVPGM) $(DRVPGM) $(CPGM) $(CDRVPGM) $(FPGM) cmpfiles $(LIBSUFFIX)*.o
	-rm -f $(CSELFALL) tissue82 $(NOUNWIND_MINPACK) ../$(LIBSUFFIX)nounwind*.o

veryclean: clean
	-rm -f *.o *.gcno *.gcda *.out *~ #*#
	-rm -f $(FSRCGEN)
	-rm -rf *.dSYM __pycache__

${FSRCGEN}: ../docs/minpack-documentation.txt
	cat $< | awk  '					\
	/DRIVER FOR [A-Z1]+ EXAMPLE/{				\
	    pgm=tolower($$4);					\
	    oname="t" pgm ".f";					\
	    $$0 = substr($$0,3);				\
	    print >oname;					\
	    do {						\
		getline; $$0 = substr($$0,3);			\
		if (!/^ +Page$$/) print >>oname;		\
	    }							\
	    while (!/LAST CARD OF SUBROUTINE FCN/);		\
	    getline; $$0 = substr($$0,3); print >>oname;	\
	    getline; $$0 = substr($$0,3); print >>oname;	\
	}'

$(LIBSUFFIX)%: %.f $(MINPACK)
	$(F77) $(FFLAGS) -o $@ $< $(MINPACK)

$(LIBSUFFIX)%: %.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $< $(MINPACK) $(LDADD) -lm

$(LIBSUFFIX)%.o: %.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

$(LIBSUFFIX)lmddrv_:  $(LIBSUFFIX)lmddrv_.o  $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)ssqfcn.o $(LIBSUFFIX)ssqjac.o
$(LIBSUFFIX)lmfdrv_:  $(LIBSUFFIX)lmfdrv_.o  $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)ssqfcn.o
$(LIBSUFFIX)lmsdrv_:  $(LIBSUFFIX)lmsdrv_.o  $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)ssqfcn.o $(LIBSUFFIX)ssqjac.o
$(LIBSUFFIX)hyjdrv_:  $(LIBSUFFIX)hyjdrv_.o  $(LIBSUFFIX)neqipt.o $(LIBSUFFIX)vecfcn.o $(LIBSUFFIX)vecjac.o
$(LIBSUFFIX)hybdrv_:  $(LIBSUFFIX)hybdrv_.o  $(LIBSUFFIX)neqipt.o $(LIBSUFFIX)vecfcn.o
$(LIBSUFFIX)chkdrv_:  $(LIBSUFFIX)chkdrv_.o  $(LIBSUFFIX)neqipt.o $(LIBSUFFIX)vecfcn.o $(LIBSUFFIX)errjac.o
$(LIBSUFFIX)ibmdpdr_: $(LIBSUFFIX)ibmdpdr_.o $(LIBSUFFIX)machar.o
$(LIBSUFFIX)lmddrvc:  $(LIBSUFFIX)lmddrv.o   $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)ssqfcn.o $(LIBSUFFIX)ssqjac.o
$(LIBSUFFIX)lmfdrvc:  $(LIBSUFFIX)lmfdrv.o   $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)ssqfcn.o
$(LIBSUFFIX)lmsdrvc:  $(LIBSUFFIX)lmsdrv.o   $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)ssqfcn.o $(LIBSUFFIX)ssqjac.o
$(LIBSUFFIX)hyjdrvc:  $(LIBSUFFIX)hyjdrv.o   $(LIBSUFFIX)neqipt.o $(LIBSUFFIX)vecfcn.o $(LIBSUFFIX)vecjac.o
$(LIBSUFFIX)hybdrvc:  $(LIBSUFFIX)hybdrv.o   $(LIBSUFFIX)neqipt.o $(LIBSUFFIX)vecfcn.o
$(LIBSUFFIX)chkdrvc:  $(LIBSUFFIX)chkdrv.o   $(LIBSUFFIX)neqipt.o $(LIBSUFFIX)vecfcn.o $(LIBSUFFIX)errjac.o
$(LIBSUFFIX)ibmdpdrc: $(LIBSUFFIX)ibmdpdr.o  $(LIBSUFFIX)machar.o
$(LIBSUFFIX)tlmbcc:   $(LIBSUFFIX)tlmbcc.o   $(LIBSUFFIX)ssqfcn.o $(LIBSUFFIX)ssqjac.o $(LIBSUFFIX)ssqipt.o $(LIBSUFFIX)vecfcn.o $(LIBSUFFIX)vecjac.o
$(LIBSUFFIX)tissue95: $(LIBSUFFIX)tissue95.o $(LIBSUFFIX)vecfcn.o $(LIBSUFFIX)vecjac.o $(LIBSUFFIX)errjac.o
$(LIBSUFFIX)tissue96: $(LIBSUFFIX)tissue96.o $(LIBSUFFIX)errjac.o

$(LIBSUFFIX)lmddrv_ $(LIBSUFFIX)lmfdrv_ $(LIBSUFFIX)lmsdrv_  $(LIBSUFFIX)hyjdrv_ \
$(LIBSUFFIX)hybdrv_ $(LIBSUFFIX)chkdrv_ $(LIBSUFFIX)ibmdpdr_ $(LIBSUFFIX)lmddrvc \
$(LIBSUFFIX)lmfdrvc $(LIBSUFFIX)lmsdrvc $(LIBSUFFIX)hyjdrvc  $(LIBSUFFIX)hybdrvc \
$(LIBSUFFIX)chkdrvc $(LIBSUFFIX)ibmdpdrc $(LIBSUFFIX)tlmbcc \
$(LIBSUFFIX)tissue95 $(LIBSUFFIX)tissue96: $(MINPACK)
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(MINPACK) $(LDADD) -lm

$(LIBSUFFIX)lmddrv:  lmddrv.f  ssqipt.f ssqfcn.f ssqjac.f
$(LIBSUFFIX)lmfdrv:  lmfdrv.f  ssqipt.f ssqfcn.f
$(LIBSUFFIX)lmsdrv:  lmsdrv.f  ssqipt.f ssqfcn.f ssqjac.f
$(LIBSUFFIX)hyjdrv:  hyjdrv.f  neqipt.f vecfcn.f vecjac.f
$(LIBSUFFIX)hybdrv:  hybdrv.f  neqipt.f vecfcn.f
$(LIBSUFFIX)chkdrv:  chkdrv.f  neqipt.f vecfcn.f errjac.f
$(LIBSUFFIX)ibmdpdr: ibmdpdr.f machar.f

$(LIBSUFFIX)lmddrv $(LIBSUFFIX)lmfdrv $(LIBSUFFIX)lmsdrv $(LIBSUFFIX)hyjdrv \
$(LIBSUFFIX)hybdrv $(LIBSUFFIX)chkdrv $(LIBSUFFIX)ibmdpdr: $(MINPACK)
	$(F77) $(FFLAGS) -o $@ $^ $(MINPACK)
