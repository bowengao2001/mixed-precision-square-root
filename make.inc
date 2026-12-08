MAKEFILE_PATH := $(realpath $(lastword $(MAKEFILE_LIST)))
TOPDIR    = $(dir $(MAKEFILE_PATH))

MKLROOT   = /opt/intel/oneapi/mkl/2024.0
COMPILERROOT = /opt/intel/oneapi/compiler/2023.1.0/linux/compiler

BLASLIB   = -L$(MKLROOT)/lib/intel64 -lmkl_intel_lp64 -lmkl_gnu_thread -lmkl_core
LAPACKLIB = 
SHAREDLIB = -Wl,-rpath,$(MKLROOT)/lib/intel64:$(COMPILERROOT)/lib/intel64_lin

LIBS      = $(OMPLIB) $(BLASLIB) -lgfortran -lpthread -lm -ldl $(SHAREDLIB)

INCLUDE   = $(TOPDIR)/INCLUDE

CC        = gcc
CFLAGS    = -Wall -O3 $(DEFS) -I$(INCLUDE) -I$(MKLROOT)/include -fopenmp

FC        = gfortran
FFLAGS    = -Wall -O3 -fopenmp

LOADER    = $(FC)
LDFLAGS   = -O3 -fopenmp

ARCH      = ar
ARCHFLAGS = cr
RANLIB    = ranlib

RM        = rm -f