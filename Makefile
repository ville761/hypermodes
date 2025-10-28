include make.inc

# executable file
TARGET	= hypermodes	# for double precision
#TARGET	= hypermodes_quad	# for quad precision
# double precision version
OBJS	=  params.o util.o basis.o surface.o main.o fermi.o linalg.o tasks.o
# quad precision version
#OBJS	=  params.o util.o basis.o surface.o main.o fermi.o linalg_nolapack.o tasks.o
OBJT	=  params.o util.o fermi.o linalg.o test.o

ODEPACK	= ./ODEPACK/odepack.a

all:	$(OBJS) $(ODEPACK)
	$(FC) -o $(TARGET) $(OBJS) $(ODEPACK) $(LIBS)

test:   $(OBJT) $(ODEPACK)
	$(FC) -o test $(OBJT) $(ODEPACK) $(LIBS)

$(ODEPACK):
	cd ODEPACK; cd src; make; cd ../..

%.o:	%.f90
	$(FC) -c $(OPT) $(MODS) $< -o $@

%.o:	%.F90
	$(FC) -c $(OPT) $(MODS) $< -o $@

clean:
	rm *.o *.mod
	cd ODEPACK/src; make clean; cd ../..
	rm $(ODEPACK)

basis.o: params.o util.o
fermi.o: params.o linalg.o
main.o: params.o tasks.o
tasks.o: params.o surface.o util.o
surface.o: params.o fermi.o util.o linalg.o basis.o
#surface.o: params.o fermi.o util.o linalg_nolapack.o basis.o
linalg.o: params.o
linalg_nolapack.o: params.o
util.o: linalg.o params.o
#util.o: linalg_nolapack.o params.o
test_lin.o: linalg_nolapack.o params.o
powell.o: params.o
