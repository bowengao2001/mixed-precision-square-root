include ../make.inc

MYLIBLU = $(TOPDIR)/LIB/libsqrtm.a
OBJS = mpsymsqrtm.o mpsqrtm.o dsymsqrtm.o dsqrtm.o sblock.o dblock.o inner.o my_wtime.o

.PHONY: all clean

all: $(MYLIBLU)

$(MYLIBLU): $(OBJS)
	$(AR) $(ARFLAGS) -o $(MYLIBLU) $^
	$(RANLIB) $(MYLIBLU)

clean:
	$(RM) $(OBJS) $(MYLIBLU) *.o *.exe

.SUFFIXES: .o .c .f
.c.o:
	$(CC) $(CFLAGS) -o $@ -c $<
.f.o:
	$(FC) $(FFLAGS) -o $@ -c $<
