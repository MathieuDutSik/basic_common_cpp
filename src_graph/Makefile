PROGRAM		= GRAPH_EnumerateDistanceSembedding GRAPH_EnumerateShortCycles GRAPH_TestCanonicComputation GRAPH_CanonicComputation GRAPH_ComputeAutGroup GRAPH_TestMinor GRAPH_TestMinorCorrectness GRAPH_BenchMinor GRAPH_TestDomination GRAPH_TestDominationCorrectness GRAPH_TestPlanarity FindPlanarEmbedding GRAPH_TestPfaffianOrientation CountDominoTilings TestPadic
#PROGRAM		= GRAPH_ComputeAutGroup

OBJECTS		= $(PROGRAM:%=%.o)

#CC		= icpc -std=c++20 -Wall -g -O2
#CC		= clang++ -Weverything -std=c++20
#CC		= clang++ -Weverything -fsanitize=thread -fsanitize=undefined -fsanitize=bool -fsanitize=bounds -fsanitize=bounds -fsanitize=return -fsanitize=null -std=c++20
#CC		= g++ -std=c++20 -Wall -g -O2 -ftemplate-backtrace-limit=0 -fsanitize=float-divide-by-zero -fsignaling-nans
#CC		= g++ -std=c++20 -Wall -g -O2 -static-libgcc -static-libstdc++
#CC		= g++ -std=c++20 -Wall -g -O3
#CC		= g++ -std=c++20 -Wall -Wconversion -g -O3
CC		= g++ -std=c++20 -Wall -Wextra -g -O3

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o

CLOCAL          = -I../src_basic -I../src_number -I../src_matrix -I../src_comb -I../src_xml -I.
CADDI           = -DTIMINGS

CFLAGS 		= -I$(GMP_INCDIR) -I$(LIBBLISS_INCDIR) -I$(BOOST_INCDIR) -I$(EIGEN_PATH) $(NAUTY_INCLUDE)

LIBS		= -lm $(GMP_CXX_LINK) -pthread $(LIBBLISS_LINK) $(NAUTY_LINK)


%.o: %.cpp
	@echo
	@echo compile $<
	$(CC) $(OUTPUTFLAG) $@ $(CLOCAL) $(CADDI) $(CFLAGS) $(CDEPS) $(NOLINKFLAG) $<

all:	$(PROGRAM)

$(PROGRAM): %: %.o
		@echo
		@echo link $@
		$(CC) $(DEBUGFLAG) $@.o $(LIBS) -o $@

clean:;
	rm -f *.o
	rm -f *.d
	rm -f $(PROGRAM)

# The header dependencies, written by the compiler as it compiles (-MMD),
# so that a change to a header rebuilds the objects that include it.
-include $(OBJECTS:.o=.d)
