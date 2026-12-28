PROGRAM		= AnalysisSingMat Test_MatrixModPrime Test_SparseMatrixMod Bench_SparseKernelMod Test_MatrixModInt64 Test_AdjugateDeterminant Test_RingConsistency Test_HermiteSmith Test_SolutionNullspaceInt Test_ScalingCanonic Test_RankMat Test_SubsetSolver Test_SaturationCompletion NullspaceComputation ZbasisComputation RowHermiteNormalForm SerializeMatrix Test_MatrixInverse Test_PerformanceHNF ColHermiteNormalForm NullspaceIntTrMat NullspaceIntMat SolutionIntMat IntersectionLattice Test_HilbertMatrix Test_ProdMat Matrix_As_Set Test_NullspaceComputation Test_NullspaceTrMat ScalarCanonicalization MatrixSubsetSolver DeterminantMat PfaffianMat DeterminantMatMod DeterminantMatHadamard Inverse ComputePointer NonUniqueScaleToInteger NullspaceComputationExperiment SelectRowColMatModHadamard SmithNormalForm Test_SubspaceCompletion RemoveFractionMatrix SolutionMatRepetitive Test_FindIsotropicMod Test_MatrixMod Test_EquaSpace RankMat Matrix_As_SetPosScal NullspaceMatMod IsotropicMatMod RescaleInverse SmithNormalFormInvariant ComputeChromaticLowerBounds Test_ReadListMat ComputeTranslationClasses Test_eigen_all_types Bench_matrix_arithmetic Test_EigenFlintProduct SmithNormalFormInvariant_sparse ConvertMatrixDenseToSparse

OBJECTS		= $(PROGRAM:%=%.o)

#CC		= icpc -std=c++20 -Wall -g -O2
#CC		= clang++ -Weverything -std=c++20
#CC		= clang++ -g -Weverything -fsanitize=thread -fsanitize=undefined -fsanitize=bool -fsanitize=bounds -fsanitize=bounds -fsanitize=return -fsanitize=null -std=c++20
#CC		= clang++ -g -Weverything -fsanitize=undefined -fsanitize=bool -fsanitize=bounds -fsanitize=bounds -fsanitize=return -fsanitize=null -std=c++20
#CC		= g++ -std=c++20 -Wall -Wextra -O2 -g -ftemplate-backtrace-limit=0 -fsanitize=float-divide-by-zero -fsignaling-nans
CC		= g++ -std=c++20 -Wall -Wextra -O3 -g
#CC		= clang++ -std=c++20 -Weverything -g -O3
#CC		= g++ -std=c++20 -Wall -g -O3 -fsanitize=address -fsanitize=leak -fsanitize=undefined -fbounds-check
#CC		= g++ -std=c++20 -Wall -g -O2 -static-libgcc -static-libstdc++

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o

CLOCAL          = -I../src_basic -I../src_number -I../src_number_param -I../src_comb


CFLAGS 		= -I$(GMP_INCDIR) -I$(BOOST_INCDIR) -I$(EIGEN_PATH) -I.

LIBS		= -lm $(GMP_CXX_LINK) $(BOOST_LINK) -pthread

# Optional flint arithmetic: build with `make ENABLE_FLINT_SUPPORT=1`.
# FLINT_INCDIR / FLINT_LINK can be set in the environment; the defaults
# assume flint is installed next to gmp.
ifeq ($(ENABLE_FLINT_SUPPORT),1)
FLINT_INCDIR	?= $(GMP_INCDIR)
FLINT_LINK	?= -lflint
CFLAGS		+= -DENABLE_FLINT_SUPPORT -I$(FLINT_INCDIR)
LIBS		+= $(FLINT_LINK)
endif

%.o: %.cpp
	@echo
	@echo compile $<
	$(CC) $(OUTPUTFLAG) $@ $(CLOCAL) $(CFLAGS) $(CDEPS) $(NOLINKFLAG) $<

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
