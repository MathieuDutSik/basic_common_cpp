PROGRAM		= Test_RingDescriptions Test_ImagQuadRing Test_EuclideanRings

OBJECTS		= $(PROGRAM:%=%.o)

CC		= g++ -std=c++20 -Wall -Wextra -O2

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o

CLOCAL          = -I../src_basic -I../src_number -I../src_matrix -I../src_comb -I.
CFLAGS 		= -I$(GMP_INCDIR) -I$(EIGEN_PATH) -I$(BOOST_INCDIR)
# the tests run with the invariant checks of the headers
CDEBUG 		= -DSANITY_CHECK
CTOTAL 		= $(CLOCAL) $(CFLAGS) $(CDEBUG)

LIBS		= -lm $(GMP_CXX_LINK) $(BOOST_LINK)

%.o: %.cpp
	@echo
	@echo compile $<
	$(CC) $(OUTPUTFLAG) $@ $(CTOTAL) $(CDEPS) $(NOLINKFLAG) $<

all:	$(PROGRAM)

$(PROGRAM): %: %.o
		@echo
		@echo link $@
		$(CC) $(DEBUGFLAG) $@.o $(LIBS) -o $@

clean:;
	rm -f *.o
	rm -f *.d
	rm -f $(PROGRAM)

# The header dependencies, written by the compiler as it compiles (-MMD).
-include $(OBJECTS:.o=.d)
