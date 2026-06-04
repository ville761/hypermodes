include make.inc

# executable file
TARGET	= hypermodes$(EXEEXT)	# for double precision
#TARGET	= hypermodes_quad	# for quad precision
# double precision version
ifeq ($(OS),Windows_NT)
LINALG_OBJ = linalg_nolapack.o
else
LINALG_OBJ = linalg.o
endif

OBJS	=  params.o util.o basis.o surface.o main.o fermi.o $(LINALG_OBJ) tasks.o
# quad precision version
#OBJS	=  params.o util.o basis.o surface.o main.o fermi.o linalg_nolapack.o tasks.o
OBJT	=  params.o util.o fermi.o $(LINALG_OBJ) test.o

ODEPACK	= ./ODEPACK/odepack.a
ifeq ($(OS),Windows_NT)
ODEPACK_CLEAN = ODEPACK\odepack.a
else
ODEPACK_CLEAN = $(ODEPACK)
endif
TEST_TARGET	= test$(EXEEXT)

all:	$(OBJS) $(ODEPACK)
	$(FC) $(LDFLAGS) -o $(TARGET) $(OBJS) $(ODEPACK) $(LIBS)

test:   $(OBJT) $(ODEPACK)
	$(FC) $(LDFLAGS) -o $(TEST_TARGET) $(OBJT) $(ODEPACK) $(LIBS)

$(ODEPACK):
	$(MAKE) -C ODEPACK/src

%.o:	%.f90
	$(FC) -c $(OPT) $(MODS) $< -o $@

%.o:	%.F90
	$(FC) -c $(OPT) $(MODS) $< -o $@

clean:
	-$(RM) *.o *.mod
	$(MAKE) -C ODEPACK/src clean
	-$(RM) $(ODEPACK_CLEAN)

basis.o: params.o util.o
fermi.o: params.o $(LINALG_OBJ)
main.o: params.o tasks.o
tasks.o: params.o surface.o util.o
surface.o: params.o fermi.o util.o $(LINALG_OBJ) basis.o
#surface.o: params.o fermi.o util.o linalg_nolapack.o basis.o
linalg.o: params.o
linalg_nolapack.o: params.o
util.o: $(LINALG_OBJ) params.o
#util.o: linalg_nolapack.o params.o
test_lin.o: linalg_nolapack.o params.o
powell.o: params.o
