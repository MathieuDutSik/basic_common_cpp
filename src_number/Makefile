PROGRAM		= Test_Format TestOverflowConversion Test_SquareRoot Test_UnorderedMapMpzq Factorize Factorize_help Test_Factorize Test_PracticalInf Test_QuoInt Test_Operations Test_PrintStaticInfo Test_RealCubicField Test_RealRing Test_Frexp Bench_real_ring Test_QuadField Test_Rational Test_TypeBoostGmp Test_GetBit Test_QuadraticResidue Test_PrimeGenerator Test_SequenceApproximant ReadValueString ComputeQuadraticResidue Test_ComputePairGcdDot Test_Conversion Test_AlgebraicConversion Test_UnderlyingTraits Test_ModularRoots Test_ResidueArithmetic Test_MprealConversion Test_ArbReal SequenceApproximant Nearest UniversalConversion TEST_jet_number Bench_fma_strategy Test_RustHash Bench_RustHash Test_Valuation Test_BPSW
#PROGRAM		= test_mpz_givaro
#PROGRAM		= test_unordered_map_mpzq
#PROGRAM		= Factorize
#PROGRAM		= PracticalInf
#PROGRAM		= TestQuoInt
#PROGRAM		= Test_Conversion
#PROGRAM		= Test_SquareRoot
#PROGRAM		= PrintStaticInfo
#PROGRAM		= QuadFieldTest
#PROGRAM		= RealCubicFieldTest
#PROGRAM		= RationalTest
#PROGRAM		= TestTypeBoostGmp
#PROGRAM		= TestQuadraticResidue

OBJECTS		= $(PROGRAM:%=%.o)

#CC		= clang++ -Wall -std=c++20
#CC		= clang++ -g -Wall -std=c++20 -fsanitize=thread -fsanitize=undefined -fsanitize=bool -fsanitize=bounds -fsanitize=bounds -fsanitize=return -fsanitize=null
#CC		= clang++ -g -Wall -std=c++20
#CC		= clang++ -g -Wall -std=c++20 -fsanitize=bounds -fsanitize-memory-use-after-dtor -fsanitize-memory-track-origins
#CC		= clang++ -O2 -Wall -std=c++20 -DDEBUG
#CC              = /usr/share/clang/scan-build-3.8/libexec/c++-analyzer -std=c++20 -O2
#CC              = /home/mathieu/opt/gcc-6.3.0/bin/g++ -std=c++20 -O3
#CC		= g++ -std=c++20 -Wall -Wextra -g -O2 -ftemplate-backtrace-limit=0 -fsanitize=float-divide-by-zero -fsignaling-nans
#CC		= g++ -std=c++20 -Wall -Wextra -O3 -g
CC		= g++ -std=c++20 -Wall -Wextra -O3
#CC		= g++ -std=c++20 -Wall -Wextra -O3 -g -fsanitize=address -fsanitize=pointer-subtract -fsanitize=undefined -fsanitize=null -fsanitize=bounds -fsanitize=alignment
#CC		= g++ -std=c++20 -Wall -Wextra -O2 -g -static-libgcc -static-libstdc++

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o



CLOCAL          = -I../src_basic -I../src_matrix -I.
CFLAGS 		= -I$(GMP_INCDIR) -I$(EIGEN_PATH) -I$(BOOST_INCDIR)
#CDEBUG 		= -DCHECK_REAL_ALG_NUMERIC
CDEBUG 		= -DDEBUG
CTOTAL 		= $(CLOCAL) $(CFLAGS) $(CDEBUG)

LIBS		= -lm $(GMP_CXX_LINK) $(BOOST_LINK)

# MPFR, with the mpfrc++ wrapper of ExternalLib (MprealConversion.h).
MPFR_INCDIR	?= $(GMP_INCDIR)
MPFR_LINK	?= -lmpfr
CFLAGS		+= -I$(MPFR_INCDIR) -I../ExternalLib/mpfrc++-3.7.2
LIBS		+= $(MPFR_LINK)

# Optional flint arithmetic: build with `make ENABLE_FLINT_SUPPORT=1`.
# FLINT_INCDIR / FLINT_LINK can be set in the environment; the defaults
# assume flint is installed next to gmp. The real algebraic fields are then
# built on fmpz_class / fmpq_class instead of mpz_class / mpq_class.
ifeq ($(ENABLE_FLINT_SUPPORT),1)
FLINT_INCDIR	?= $(GMP_INCDIR)
FLINT_LINK	?= -lflint
CFLAGS		+= -DENABLE_FLINT_SUPPORT -I$(FLINT_INCDIR)
LIBS		+= $(FLINT_LINK)
endif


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

# The header dependencies, written by the compiler as it compiles (-MMD),
# so that a change to a header rebuilds the objects that include it.
-include $(OBJECTS:.o=.d)
