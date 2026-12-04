#ifndef DEBUG_SUN_C
#define DEBUG_SUN_C

#include "../include/macro.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/gparam.h"
#include "../include/random.h"
#include "../include/sun.h"
#include "../include/sun_upd.h"


// reference for LU_SuN: the textbook version (Numerical Recipes in C, pag 46), with the rows exchanged through the
// run-time index imax (LU_SuN keeps every array index a compile-time constant and exchanges the rows with selects)
static void LU_SuN_textbook(SuN const *const restrict A, SuN *restrict res, int *restrict sign)
	{
	int i, j, k;
	double big, temp;
	double complex sum, dum;
	double vv[NCOLOR];

	int imax = 0;
	equal_SuN(res, A);

	*sign = 1;
	for(i = 0; i < NCOLOR; i++)
		{
		big = 0.0;
		for(j = 0; j < NCOLOR; j++)
			{
			temp = cabs(res->comp[m(i, j)]);
			if(temp > big) big = temp;
			}
		vv[i] = 1.0 / big;
		}

	for(j = 0; j < NCOLOR; j++)
		{
		for(i = 0; i < j; i++)
			{
			sum = res->comp[m(i, j)];
			for(k = 0; k < i; k++) sum -= res->comp[m(i, k)] * res->comp[m(k, j)];
			res->comp[m(i, j)] = sum;
			}

		big = 0.0;
		for(i = j; i < NCOLOR; i++)
			{
			sum = res->comp[m(i, j)];
			for(k = 0; k < j; k++) sum -= res->comp[m(i, k)] * res->comp[m(k, j)];
			res->comp[m(i, j)] = sum;

			temp = vv[i] * cabs(sum);
			if(temp >= big)
				{
				big = temp;
				imax = i;
				}
			}

		if(j != imax)
			{
			for(k = 0; k < NCOLOR; k++)
				{
				dum = res->comp[m(imax, k)];
				res->comp[m(imax, k)] = res->comp[m(j, k)];
				res->comp[m(j, k)] = dum;
				}
			*sign *= -1;
			vv[imax] = vv[j];
			}

		if(j != NCOLOR - 1)
			{
			dum = (1.0 + 0.0 * I) / res->comp[m(j, j)];
			for(i = j + 1; i < NCOLOR; i++) res->comp[m(i, j)] *= dum;
			}
		}
	}


// LU_SuN against LU_SuN_textbook on A: 1 if the factors (bit patterns) and the signs are identical
static int same_LU(SuN const *const A)
	{
	SuN lu_new, lu_ref;
	int sign_new, sign_ref;
	LU_SuN(A, &lu_new, &sign_new);
	LU_SuN_textbook(A, &lu_ref, &sign_ref);
	return sign_new == sign_ref && memcmp(lu_new.comp, lu_ref.comp, sizeof(lu_new.comp)) == 0;
	}


// random complex number with real and imaginary parts in [-1, 1)
static double complex rand_complex(void)
	{
	return (2.0 * casuale(rng_host()) - 1.0) + (2.0 * casuale(rng_host()) - 1.0) * I;
	}


// bitwise test of LU_SuN (and so of det_SuN) against the textbook version on n matrices of each kind:
// SU(N), SU(N) + eps * random for eps = 1e-14 and 1e-6 (near-unitary: the links checked by unitarize_SuN), general
// complex matrices, and permutation matrices with phases and with equal moduli (ties in the pivot search)
static void test_LU(long const n)
	{
	char const *const kind[5] = {"SU(N)", "SU(N) + 1e-14 random", "SU(N) + 1e-6 random", "general complex", "permutations, ties"};
	for(int t = 0; t < 5; t++)
		{
		long n_bad = 0, n_swap = 0;
		for(long s = 0; s < n; s++)
			{
			SuN A;
			if(t <= 2)
				{
				rand_matrix_SuN(&A, rng_host());
				double const eps = (t == 0) ? 0.0 : ((t == 1) ? 1.0e-14 : 1.0e-6);
				for(int k = 0; k < NCOLOR * NCOLOR; k++) A.comp[k] += eps * rand_complex();
				}
			else if(t == 3)
				{
				for(int k = 0; k < NCOLOR * NCOLOR; k++) A.comp[k] = rand_complex();
				}
			else
				{
				// a random permutation (Fisher-Yates) with unit-modulus phases, plus with probability 1/2 a row of
				// equal moduli in front: ties in temp >= big
				int perm[NCOLOR];
				for(int i = 0; i < NCOLOR; i++) perm[i] = i;
				for(int i = NCOLOR - 1; i > 0; i--)
					{
					int const j = (int) (casuale(rng_host()) * (i + 1));
					int const tmp = perm[i];
					perm[i] = perm[j];
					perm[j] = tmp;
					}
				zero_SuN(&A);
				for(int i = 0; i < NCOLOR; i++) A.comp[m(i, perm[i])] = cexp(6.283185307179586 * casuale(rng_host()) * I);
				if(casuale(rng_host()) < 0.5)
					for(int k = 0; k < NCOLOR; k++) A.comp[m(0, k)] = 1.0 / sqrt((double) NCOLOR);
				}
			SuN lu;
			int sign;
			LU_SuN_textbook(&A, &lu, &sign);
			if(sign < 0) n_swap++;
			if(!same_LU(&A)) n_bad++;
			}
		printf("    %-22s %ld matrices, %ld with odd permutations: ", kind[t], n, n_swap);
		REQUIRE(n_bad == 0, "TEST FAILED (%ld matrices differ)", n_bad);
		printf("TEST PASSED\n");
		}
	}


int main(void)
	{
	unsigned int const seed = 0;
	GParam param;

	SuN M, N, L, T;

	// initialize random seed
	initrand(seed);

	// fix a value for d_beta
	param.d_beta = 2.3;

	printf("\n***********************************\n");
	printf("PROGRAM FOR THE DEBUGGING OF SU(N)\n");
	printf("***********************************\n\n");

	printf("N = %s", QUOTEME(NCOLOR));

	printf("\n\n");
	printf("VERIFY THAT THE RANDOM MATRIX IS IN SU(N)\n\n");
	printf("    Random matrix: ");
	rand_matrix_SuN(&M, rng_host());
	REQUIRE(scheck_SuN(&M) == 0, "TEST FAILED");
	printf("TEST PASSED\n");

	printf("\n\n");
	printf("VERIFY THAT UPDATE SU(N)->SU(N)\n\n");

	// heatbath
	printf("    Heatbath: ");
	rand_matrix_SuN(&M, rng_host());
	rand_matrix_SuN(&N, rng_host());
	rand_matrix_SuN(&L, rng_host());
	plus_equal_SuN(&N, &L); // N+=L,  M in SU(N), N no   (M=link, N=staple)
	single_heatbath_SuN(&M, &N, &param, rng_host());
	REQUIRE(scheck_SuN(&M) == 0, "TEST FAILED");
	printf("TEST PASSED\n");

	// overrelaxation
	printf("    Overrelaxation: ");
	rand_matrix_SuN(&M, rng_host());
	rand_matrix_SuN(&N, rng_host());
	rand_matrix_SuN(&L, rng_host());
	plus_equal_SuN(&N, &L); // N+=L,  M in SU(N), N no   (M=link, N=staple) */
	single_overrelaxation_SuN(&M, &N, rng_host());
	REQUIRE(scheck_SuN(&M) == 0, "TEST FAILED");
	printf("TEST PASSED\n");


	printf("\n\n");
	printf("VERIFY THAT OVERRELAXATION DOES NOT CHANGE THE ENERGY ...");
	rand_matrix_SuN(&M, rng_host());
	rand_matrix_SuN(&N, rng_host());
	rand_matrix_SuN(&L, rng_host());
	plus_equal_SuN(&N, &L); // N+=L,  M in SU(N), N no   (M=link, N=staple)

	times_SuN(&T, &M, &N);        // T=M*N
	double energy = retr_SuN(&T); // initial energy
	single_overrelaxation_SuN(&M, &N, rng_host());
	times_SuN(&T, &M, &N);  // T=M*N
	energy -= retr_SuN(&T); // -=final energy
	REQUIRE(fabs(energy) < MIN_VALUE, "    TEST FAILED: Delta E = %f", energy);
	printf("    TEST PASSED\n");


	printf("\n\n");
	printf("VERIFY THAT COOLING DECREASES THE ENERGY ...");
	rand_matrix_SuN(&M, rng_host());
	rand_matrix_SuN(&N, rng_host());
	rand_matrix_SuN(&L, rng_host());
	plus_equal_SuN(&N, &L); // N+=L,  M in SU(N), N no   (M=link, N=staple)

	times_SuN(&T, &M, &N); // T=M*N
	energy = retr_SuN(&T); // initial energy

	cool_SuN(&M, &N);

	times_SuN(&T, &M, &N);  // T=M*N
	energy -= retr_SuN(&T); // -=final energy
	REQUIRE(energy < MIN_VALUE, "    TEST FAILED: Delta E = %f", energy);
	printf("    TEST PASSED ;)\n");

	printf("\n\n");
	printf("VERIFY THAT LU_SuN (DETERMINANT) IS BITWISE IDENTICAL TO THE TEXTBOOK VERSION\n\n");
	test_LU(100000);

	printf("\nALL TESTS PASSED\n\n");

	return EXIT_SUCCESS;
	}

#endif
