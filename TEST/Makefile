include ../make.inc

LIBDIR = $(TOPDIR)/LIB
MYLIB = $(wildcard $(LIBDIR)/*.a)
UTILS = testfunc.o

.PHONY: all clean

TEST_SRCS = test_mpsymsqrtm_correctness.c test_mpsqrtm_correctness.c test_cmpsqrtm_correctness.c test_mpsymsqrtm_efficiency.c test_mpsqrtm_efficiency.c test_cmpsqrtm_efficiency.c
TEST_OBJS = $(patsubst %.c, %.o, $(TEST_SRCS))
EXES = $(patsubst %.c, %.exe, $(TEST_SRCS))

all: $(EXES)

testfunc.o: testfunc.c
	$(CC) $(CFLAGS) -c -o $@ $<

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

%.exe: %.o $(UTILS)
	$(LOADER) $(LDFLAGS) -fopenmp -o $@ $^ $(MYLIB) $(LIBS)

clean:
	$(RM) $(TEST_OBJS) $(UTILS) $(EXES)