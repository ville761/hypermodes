include make.inc

# executable file
SRCDIR	= src
TARGET	= hypermodes$(EXEEXT)	# for double precision
#TARGET	= hypermodes_quad	# for quad precision
# double precision version
ifeq ($(OS),Windows_NT)
LINALG_OBJ = $(SRCDIR)/linalg_nolapack.o
else
LINALG_OBJ = $(SRCDIR)/linalg.o
endif

OBJS	= $(SRCDIR)/params.o $(SRCDIR)/util.o $(SRCDIR)/basis.o $(SRCDIR)/surface.o $(SRCDIR)/main.o $(SRCDIR)/fermi.o $(LINALG_OBJ) $(SRCDIR)/zeta.o $(SRCDIR)/tasks.o
# quad precision version
#OBJS	= $(SRCDIR)/params.o $(SRCDIR)/util.o $(SRCDIR)/basis.o $(SRCDIR)/surface.o $(SRCDIR)/main.o $(SRCDIR)/fermi.o $(SRCDIR)/linalg_nolapack.o $(SRCDIR)/zeta.o $(SRCDIR)/tasks.o
TEST_TARGET	= test_unit$(EXEEXT)
TEST_OBJS	= $(SRCDIR)/params.o $(SRCDIR)/util.o $(SRCDIR)/basis.o $(SRCDIR)/surface.o $(SRCDIR)/fermi.o $(LINALG_OBJ) $(SRCDIR)/zeta.o tests/test_harness.o tests/test_unit.o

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

$(SRCDIR)/%.o: $(SRCDIR)/%.f90
	$(FC) -c $(OPT) $(MODS) $< -o $@

$(SRCDIR)/%.o: $(SRCDIR)/%.F90
	$(FC) -c $(OPT) $(MODS) $< -o $@

tests/%.o: tests/%.f90
	$(FC) -c $(OPT) $(MODS) $< -o $@

clean:
	-$(RM) *.o $(SRCDIR)/*.o *.mod tests/*.o $(TEST_TARGET)
	-$(RM) -r tests/__pycache__ scripts/__pycache__

$(SRCDIR)/basis.o: $(SRCDIR)/params.o $(SRCDIR)/util.o
$(SRCDIR)/fermi.o: $(SRCDIR)/params.o $(SRCDIR)/util.o $(LINALG_OBJ)
$(SRCDIR)/main.o: $(SRCDIR)/params.o $(SRCDIR)/tasks.o
$(SRCDIR)/zeta.o: $(SRCDIR)/params.o $(SRCDIR)/util.o
$(SRCDIR)/tasks.o: $(SRCDIR)/params.o $(SRCDIR)/surface.o $(SRCDIR)/util.o $(SRCDIR)/zeta.o
$(SRCDIR)/surface.o: $(SRCDIR)/params.o $(SRCDIR)/fermi.o $(SRCDIR)/util.o $(LINALG_OBJ) $(SRCDIR)/basis.o
#$(SRCDIR)/surface.o: $(SRCDIR)/params.o $(SRCDIR)/fermi.o $(SRCDIR)/util.o $(SRCDIR)/linalg_nolapack.o $(SRCDIR)/basis.o
$(SRCDIR)/linalg.o: $(SRCDIR)/params.o
$(SRCDIR)/linalg_nolapack.o: $(SRCDIR)/params.o
$(SRCDIR)/util.o: $(LINALG_OBJ) $(SRCDIR)/params.o
#$(SRCDIR)/util.o: $(SRCDIR)/linalg_nolapack.o $(SRCDIR)/params.o
tests/test_harness.o: $(SRCDIR)/params.o
tests/test_unit.o: $(SRCDIR)/params.o $(SRCDIR)/util.o $(SRCDIR)/fermi.o $(SRCDIR)/basis.o $(SRCDIR)/surface.o $(LINALG_OBJ) $(SRCDIR)/zeta.o tests/test_harness.o
