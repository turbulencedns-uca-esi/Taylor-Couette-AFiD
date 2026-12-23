#=======================================================================
#  Makefile: "make" builds the program boutnp
#=======================================================================
#  h5pfc is the compiler wrapper of parallel HDF5 (it calls mpif90).
#  All reals are explicitly double precision (kind dp in param.F90): no
#  flag such as -r8 or -fdefault-real-8 is needed. All run options are
#  in input.nml.

FC = h5pfc
FFLAGS = -O3 -march=native -cpp -fopenmp -fallow-argument-mismatch
#  gfortran older than version 10 does not know -fallow-argument-mismatch:
#  remove it there. -march=native is for the machine that compiles; remove
#  it if the program runs on a different kind of processor.
#  MPI only: remove -fopenmp (the results are the same).
#  to look for errors:
#FFLAGS = -O0 -g -cpp -fbacktrace -fcheck=all -ffpe-trap=invalid,zero,overflow -fallow-argument-mismatch
#  Intel compiler:
#FFLAGS = -O3 -xHost -fpp -qopenmp

LIBS = -lfftw3 -llapack -lblas
#  Intel MKL (with FFTW):
#LIBS = -lfftw3 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread
#  libraries in another folder: LIBS = -L/path/to/lib ...

PROGRAM = boutnp

MODULES = param.o decomp_2d.o decomp_2d_fft.o

OBJECTS = CalcMaxCFL.o AuxiliaryRoutines.o MpiAuxRoutines.o \
          HdfRoutines.o CalcLocalDivergence.o CheckDivergence.o \
          ReadInputFile.o ExplicitTermsQT.o ExplicitTermsQR.o \
          ExplicitTermsQZ.o ImplicitAndUpdateQT.o ImplicitAndUpdateQR.o \
          ImplicitAndUpdateQZ.o ReadFlowField.o \
          CreateInitialConditions.o DumpThCuts.o InitTimeMarchScheme.o \
          CreateGrid.o OpenLogs.o StatReadReduceWrite.o main.o \
          CorrectPressure.o SolveImpEqnUpdate_QT.o \
          SolveImpEqnUpdate_QR.o SolveImpEqnUpdate_QZ.o StatRoutines.o \
          HdfReadContinua.o DeallocateVariables.o WriteGridInfo.o \
          TimeMarcher.o CorrectVelocity.o CalcVelocityStats.o \
          InitPressureSolver.o SolvePressureCorrection.o \
          CalcDissipation.o interp.o LocateLargeDivergence.o \
          CalcVorticity.o WriteFlowField.o CalcTorque.o QuitRoutine.o \
          DumpFlowField.o DumpRCuts.o SlipBCs.o InnerCylVelocity.o \
          InitVariables.o DumpStreamwiseAvg.o

$(PROGRAM): $(MODULES) $(OBJECTS)
	$(FC) $(FFLAGS) $(MODULES) $(OBJECTS) $(LIBS) -o $@

param.o: param.F90
	$(FC) $(FFLAGS) -c $<

decomp_2d.o: decomp_2d.f90
	$(FC) $(FFLAGS) -c $<

decomp_2d_fft.o: decomp_2d_fft.f90
	$(FC) $(FFLAGS) -c $<

# modules other than those in param.F90
decomp_2d.o decomp_2d_fft.o AuxiliaryRoutines.o: param.o
decomp_2d_fft.o AuxiliaryRoutines.o: decomp_2d.o
InitVariables.o DeallocateVariables.o: AuxiliaryRoutines.o

%.o: %.F90 $(MODULES)
	$(FC) $(FFLAGS) -c $<

%.o: %.f90 $(MODULES)
	$(FC) $(FFLAGS) -c $<

clean:
	rm -f *.o *.mod $(PROGRAM)

.PHONY: clean
