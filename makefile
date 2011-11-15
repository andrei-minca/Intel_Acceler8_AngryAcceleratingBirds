export LD_LIBRARY_PATH =/opt/mpfr/lib:/opt/gmp/lib:/opt/mpc/lib
GCC_VERSION = 4.5.1
PREFIX = /opt/gcc/${GCC_VERSION}/bin
CPP = $(PREFIX)/g++
CFLAGS = -fopenmp
COPTIMIZATION = -O3
LD_LIBRARY_PATH = /opt/mpfr/lib:/opt/gmp/lib:/opt/mpc/lib
RM = rm -f 
PROGRAM_RUN = run
SOURCE = MSP-K-bf.cpp

.PHONY: all clean

all: $(RUN)
	$(CPP) $(CFLAGS) $(COPTIMIZATION) -o $(PROGRAM_RUN) $(SOURCE)
	
clean:
	$(RM) $(PROGRAM_RUN)
	