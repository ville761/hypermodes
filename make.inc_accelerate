#PATH of the gfortran executable
FC	= gfortran
# compiler options for optimizing
OPT	= -funroll-all-loops -O2 -ffree-line-length-none -fopenmp -DMPI=0 -ffpe-summary=invalid,zero,overflow
#OPT2	= -funroll-all-loops -O2
# for debugging
#OPT	= -O0 -g -pg -ffree-line-length-none
# for profiling
#OPT	= -funroll-all-loops -O2 -pg
#
#  The archiver and the flag(s) to use when building archive (library)
#  If you system has no ranlib, set RANLIB = echo.
#
ARCH     = ar
ARCHFLAGS= cr
RANLIB   = ranlib

LDFLAGS = -fopenmp

# Apple tuned BLAS/LAPACK (Accelerate framework on macOS)
LIBS	= -framework Accelerate
MODS	=
