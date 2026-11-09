# ==============================================================================
# Makefile for AXIDIN - Modern Fortran 90 Axisymmetric Viscoelastodynamic BEM
# ==============================================================================

FC      = gfortran
FFLAGS  = -O3 -march=native -funroll-loops -fopenmp -fdefault-real-8 -fdefault-double-8
LDFLAGS = -llapack -lblas
TARGET  = axidin.exe

SRCS    = data_mod.f90 solver_mod.f90 io_mod.f90 assembly_mod.f90 main.f90
OBJS    = $(SRCS:.f90=.o)

all: $(TARGET)

$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $(TARGET) $(OBJS) $(LDFLAGS)

data_mod.o: data_mod.f90
	$(FC) $(FFLAGS) -c data_mod.f90

solver_mod.o: solver_mod.f90 data_mod.o
	$(FC) $(FFLAGS) -c solver_mod.f90

io_mod.o: io_mod.f90 data_mod.o
	$(FC) $(FFLAGS) -c io_mod.f90

assembly_mod.o: assembly_mod.f90 data_mod.o
	$(FC) $(FFLAGS) -c assembly_mod.f90

main.o: main.f90 data_mod.o io_mod.o assembly_mod.o solver_mod.o
	$(FC) $(FFLAGS) -c main.f90

clean:
	rm -f *.o *.mod $(TARGET)
