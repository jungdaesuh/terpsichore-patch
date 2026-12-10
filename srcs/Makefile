# Copyright 2025 SPC-EPFL
# Modified 2026 in terpsichore-patch; changes listed in README_tags.
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
# ----------------------------------------------------------------------

# Suffixes rule
.SUFFIXES :
.SUFFIXES : .o .f

# F90 compiler
#F90 = sxf90
F90 ?= gfortran

# options to invalidate environment variable for F90
#CLEARFLAGS = -clear
CLEARFLAGS =

# F90 user compile options
#FFLOAT = -float0 -ew -sx4
#FFLOAT = -float0 -ew -sx5
#FHOPT = -Chopt
#FBASE = -P stack -f0 -eb \
#        -Wf,-pvctl noassume loopcnt=100000 vr256 vwork=stack vworksz=4M noverrchk novlchk matmul
#FFLAGS = ${FFLOAT} ${FBASE}
#FFLAGS = -w -r8 -i4 -O3 -xT
#FFLAGS = -fdefault-real-8 -O3
#FFLAGS = -fdefault-real-8 -O3 -fallow-argument-mismatch   #For MAC
FFLAGS ?= -fdefault-real-8 -O3 -fbacktrace -fbounds-check

USE_OPENMP ?= 0
USE_BLAS ?= 0
BLAS_LIBS ?= -lopenblas
DEBUG_CHECKS ?= 0

EXTRA_FFLAGS =
ifeq ($(USE_OPENMP),1)
  EXTRA_FFLAGS += -fopenmp
endif
ifeq ($(DEBUG_CHECKS),1)
  EXTRA_FFLAGS += -fcheck=all
endif

COMPILE_FFLAGS = ${FFLAGS} ${EXTRA_FFLAGS}

# linker
LD = ${F90}

# link options
#LDFLAGS = ${FFLOAT}
#LDFLAGS = ${FFLAGS} -Wl,-framework -Wl,accelerate      !For MAC
#LDFLAGS = ${FFLAGS} -Wl,-framework -Wl,vecLib -lSystemStubs
LDFLAGS = ${COMPILE_FFLAGS}

# link library
#LIBRARY = -leispack_64 -lblas_64
##float2 LIBRARY = -leispack -lblas
LIBRARY ?=

ifeq ($(USE_BLAS),1)
  LINALG_SRC = tpr_linalg_blas.f
  LINALG_OBJ = tpr_linalg_blas.o
  ifneq ($(findstring openblas,$(BLAS_LIBS)),)
    BLAS_THREADS_SRC = tpr_blas_threads_openblas.f
    BLAS_THREADS_OBJ = tpr_blas_threads_openblas.o
  else
    BLAS_THREADS_SRC = tpr_blas_threads_stub.f
    BLAS_THREADS_OBJ = tpr_blas_threads_stub.o
  endif
  LIBRARY += $(BLAS_LIBS)
else
  LINALG_SRC = tpr_linalg_native.f
  LINALG_OBJ = tpr_linalg_native.o
  BLAS_THREADS_SRC =
  BLAS_THREADS_OBJ =
endif

EXEC = tpr_ap.x
EQ_CHECK_EXEC = tpr_eq_check.x
EQ_CHECK_OBJ = tpr_eq_check_main.o

# Everything except the main program, for a host that links the solver in
# (STELLOPT, and tests/embedding).  Keep it derived from OBJS so it cannot
# drift from the executable's object list.
LIB = libterpsichore.a
LIBOBJS = $(filter-out materp_ap.o,$(OBJS))

MODULES = tpr_modules_ap.f

FSRCS = materp_ap.f \
	tprgl0_block_ap.f \
	tprgl1_block_ap.f \
	tprgl2_block_ap.f \
	tprgl3_block_ap.f \
	tprgl5_block_ap.f \
	pamera_block_24.f \
	mtasks_ap.f \
	functions90_it.f \
	blas3rf90.f \
	tpr_fourier.f \
	$(LINALG_SRC) \
	$(BLAS_THREADS_SRC)

OBJS = 	tpr_modules_ap.o \
	materp_ap.o \
	tprgl0_block_ap.o \
	tprgl1_block_ap.o \
	tprgl2_block_ap.o \
	tprgl3_block_ap.o \
	tprgl5_block_ap.o \
	pamera_block_24.o \
	mtasks_ap.o \
        functions90_it.o \
	blas3rf90.o \
	tpr_fourier.o \
	$(LINALG_OBJ) \
	$(BLAS_THREADS_OBJ)

all : ${EXEC} ${EQ_CHECK_EXEC}

${EXEC} : ${OBJS}
	${LD} ${CLEARFLAGS} -o ${EXEC} ${LDFLAGS} ${OBJS} ${LIBRARY}

${EQ_CHECK_EXEC} : ${EQ_CHECK_OBJ} ${LIBOBJS}
	${LD} ${CLEARFLAGS} -o ${EQ_CHECK_EXEC} ${LDFLAGS} ${EQ_CHECK_OBJ} ${LIBOBJS} ${LIBRARY}

${LIB} : ${LIBOBJS}
	@rm -f $@
	ar rcs $@ ${LIBOBJS}

lib : ${LIB}

# General rule
.f.o :
	${F90} ${CLEARFLAGS} -c ${FINL} ${COMPILE_FFLAGS} $<

# High optimization
tpr_modules_ap.o : tpr_modules_ap.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

materp_ap.o : materp_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tpr_eq_check_main.o : tpr_eq_check_main.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<
#
tprgl0_block_ap.o: tprgl0_block_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tprgl1_block_ap.o: tprgl1_block_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tprgl2_block_ap.o: tprgl2_block_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tprgl3_block_ap.o: tprgl3_block_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tprgl5_block_ap.o: tprgl5_block_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

pamera_block_24.o: pamera_block_24.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

mtasks_ap.o: mtasks_ap.f tpr_modules_ap.o
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

functions90_it.o: functions90_it.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

blas3rf90.o: blas3rf90.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tpr_fourier.o: tpr_fourier.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tpr_linalg_native.o: tpr_linalg_native.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tpr_linalg_blas.o: tpr_linalg_blas.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tpr_blas_threads_openblas.o: tpr_blas_threads_openblas.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

tpr_blas_threads_stub.o: tpr_blas_threads_stub.f
	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

#gatvac.o: gatvac.f
#	${F90} ${CLEARFLAGS} -c ${FHOPT} ${COMPILE_FFLAGS} $<

.PHONY : all lib newcase clean omp production

omp:
	$(MAKE) clean
	$(MAKE) USE_OPENMP=1 FFLAGS="-fdefault-real-8 -O3 -fbacktrace"

production:
	$(MAKE) clean
	$(MAKE) USE_OPENMP=1 USE_BLAS=1 FFLAGS="-fdefault-real-8 -O3 -fbacktrace"

newcase:
	@rm -f tpr_modules_ap.o tprgl0_block_ap.o blas3rf90.o
	$(MAKE)

clean :
	@rm -f ${EXEC} ${EQ_CHECK_EXEC} ${LIB} ${OBJS} ${EQ_CHECK_OBJ} tpr_linalg_native.o tpr_linalg_blas.o tpr_blas_threads_openblas.o tpr_blas_threads_stub.o *.L *.mod


# Dependencies of FORTRAN source files
#mtasks_ap.f: common_auxint.inc common_compam.inc
#pamera.module.f: common_auxint.inc common_compam.inc
#materp_ap.f: parsol.inc
#tprgl0_block_ap.f: parsol.inc
