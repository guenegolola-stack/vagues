F90 = gfortran 
FFLAGS = -O0 -g -Wall -fcheck=all -ffpe-trap=invalid,zero,overf
EXE = run 

all : $(EXE)

$(EXE) : donnees.o main.o Sol_numeriques.o Sol_analytiques.o CL.o 
	$(F90) $(FFLAGS) -o $(EXE) donnees.o CL.o Sol_analytiques.o Sol_numeriques.o main.o

donnees.o : donnees.f90 
	$(F90) $(FFLAGS) -c donnees.f90 

CL.o : CL.f90 donnees.o
	$(F90) $(FFLAGS) -c CL.f90

Sol_analytiques.o : Sol_analytiques.f90 donnees.o
	$(F90) $(FFLAGS) -c Sol_analytiques.f90 

Sol_numeriques.o :  Sol_numeriques.f90 donnees.o CL.o
	$(F90) $(FFLAGS) -c Sol_numeriques.f90

main.o : donnees.o Sol_analytiques.o Sol_numeriques.o main.f90 CL.o 
	$(F90) $(FFLAGS) -c main.f90 


clean : 
	rm -f *.mod *.o $(EXE)