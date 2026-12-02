#PATH of the gfortran executable
FC	= gfortran
F77	= gfortran
# compiler options for optimizing
OPT	= -funroll-all-loops -O2 -ffree-line-length-none -DMPI=0
#OPT2	= -funroll-all-loops -O2
# for debugging
#OPT	= -O0 -g -pg -ffree-line-length-none
# for profiling
#OPT	= -funroll-all-loops -O2 -pg
F77OPT	= -ffixed-form -std=legacy -fallow-argument-mismatch $(OPT)
#
#  The archiver and the flag(s) to use when building archive (library)
#  If you system has no ranlib, set RANLIB = echo.
#
ARCH     = ar
ARCHFLAGS= cr
RANLIB   = ranlib

LAPACK_LIB = /opt/homebrew/opt/lapack/lib
LIBS	= -L$(LAPACK_LIB) -Wl,-rpath,$(LAPACK_LIB) -llapack -lblas
#LIBS	= -L$(HOME)/LAPACK/lapack-3.1.1 $(LAPACK) $(BLAS)
#LIBS	= $(LAPACK) $(ATLAS)
MODS	=
