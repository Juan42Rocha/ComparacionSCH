#makefile: makes the main program
.DELETE_ON_ERROR:
# Define compiler	
FC = gfortran
OPTFLAGS = -O3  -fopenmp
FFLAGS = $(OPTFLAGS)
#
main : obj/my_prec.o obj/Class_Sparse.o obj/sparseMatrix_Class.o obj/Lib.o obj/main.o
#exec : obj/my_prec.o obj/Lib.o obj/sparseMatrix_Class.o obj/testMatrix.o
	$(FC) $(FFLAGS) -fcheck=all -Wall $? -o $@ 

obj/%.o : source/%.f03
	$(FC) -c $(FFLAGS) -fcheck=all -Wall $< -o $@

.PONY: clean
clean: 
	cd obj; rm *.o
	rm *.mod
