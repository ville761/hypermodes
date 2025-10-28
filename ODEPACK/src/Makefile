include ../../make.inc

# this compiles a subset of the ODEPACK sources, which have been split such
# that each subroutine is in a separate file. Some auxiliary routines have been
# omitted since they already included in BLAS. (VU)

# The original object file list

OBJS	= adjlr.o cdrv.o cntnzu.o daigbt.o dainvg.o dainvgs.o datp.o \
	datv.o daxpy.o dbnorm.o dcfode.o dcopy.o ddecbt.o ddot.o dewset.o \
	dfnorm.o dgbfa.o dgbsl.o dgefa.o dgesl.o dhefa.o dhels.o dheqr.o \
	dhesl.o dintdy.o diprep.o diprepi.o dlhin.o dlsoda.o dlsodar.o \
	dlsode.o dlsodes.o dlsodi.o dlsodis.o dlsodkr.o dlsodpk.o dlsoibt.o \
	dmnorm.o dnrm2.o dorthog.o dpcg.o dpcgs.o dpjibt.o dpkset.o dprep.o \
	dprepi.o dprepj.o dprepji.o dprja.o dprjis.o dprjs.o drchek.o droots.o \
	dscal.o dsetpk.o dslsbt.o dsolbt.o dsolpk.o dsolss.o dsolsy.o \
	dspigmr.o dspiom.o dsrcar.o dsrckr.o dsrcma.o dsrcms.o dsrcom.o \
	dsrcpk.o dstoda.o dstode.o dstodi.o dstodpk.o dstoka.o dumach.o \
	dumsum.o dusol.o dvnorm.o idamax.o iumach.o ixsav.o jgroup.o md.o \
	mdi.o mdm.o mdp.o mdu.o nsfc.o nnsc.o nntc.o nroc.o nnfc.o odrv.o \
	sro.o xerrwd.o xsetf.o xsetun.o

# the modified one
# the omitted auxiliary routines are daxpy, dcopy, ddot, dscal, dnrm2, idamax
# otherwise, the subset belonging to the DLSODE and DLSODA solvers are included.

OBJS2 =	dlsode.o dintdy.o dstode.o dcfode.o dprepj.o dsolsy.o dewset.o \
	dvnorm.o dsrcom.o dgefa.o dgesl.o dgbfa.o dgbsl.o dumach.o xerrwd.o \
	xsetun.o xsetf.o ixsav.o iumach.o dumsum.o dlsoda.o dprja.o dmnorm.o \
	dstoda.o dbnorm.o dfnorm.o idamax.o daxpy.o dscal.o ddot.o
#	dstoda.o dbnorm.o dfnorm.o

all:	$(OBJS2)
	$(ARCH) $(ARCHFLAGS) odepack.a $(OBJS2)
	$(RANLIB) odepack.a
	mv odepack.a ..

%.o:	%.f
	$(F77) -c $(F77OPT) $< -o $@

clean:
	rm *.o
