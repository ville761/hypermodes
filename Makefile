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
TEST_TARGET	= test_unit$(EXEEXT)
TEST_OBJS	= params.o util.o basis.o surface.o fermi.o $(LINALG_OBJ) tests/test_harness.o tests/test_unit.o

.PHONY: all test test-unit test-cli test-bolza test-klein test-bring bench clean
PYTHON ?= python3

all:	$(OBJS)
	$(FC) $(LDFLAGS) -o $(TARGET) $(OBJS) $(LIBS)

$(TEST_TARGET): $(TEST_OBJS)
	$(FC) $(LDFLAGS) -o $(TEST_TARGET) $(TEST_OBJS) $(LIBS)

test-unit: $(TEST_TARGET)
	@tmpdir=$$(mktemp -d) && (cd "$$tmpdir" && "$(CURDIR)/$(TEST_TARGET)") ; rc=$$?; rm -rf "$$tmpdir"; exit $$rc

test-cli: $(TARGET)
	python3 -B -m unittest discover -s tests -p "test_*.py" -v

test-bolza: $(TARGET)
	python3 -B -m unittest tests/bolza_reference_check.py -v

test-klein: $(TARGET)
	python3 -B -m unittest tests/klein_reference_check.py -v

test-bring: $(TARGET)
	python3 -B -m unittest tests/bring_reference_check.py -v

test: test-unit test-cli

bench: $(TARGET)
	$(PYTHON) -B scripts/benchmark.py

%.o:	%.f90
	$(FC) -c $(OPT) $(MODS) $< -o $@

%.o:	%.F90
	$(FC) -c $(OPT) $(MODS) $< -o $@

tests/%.o: tests/%.f90
	$(FC) -c $(OPT) $(MODS) $< -o $@

clean:
	-$(RM) *.o *.mod tests/*.o $(TEST_TARGET)
	-$(RM) -r tests/__pycache__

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
tests/test_harness.o: params.o
tests/test_unit.o: params.o util.o fermi.o basis.o surface.o $(LINALG_OBJ) tests/test_harness.o
