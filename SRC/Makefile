include ../make.inc

MYLIBLU = $(TOPDIR)/LIB/libsqrtm.a
OBJS = mpsymsqrtm.o dsymsqrtm.o mpsqrtm.o dsqrtm.o cmpsqrtm.o zsqrtm.o sblock.o dblock.o cblock.o inner.o my_wtime.o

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
