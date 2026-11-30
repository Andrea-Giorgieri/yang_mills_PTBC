#ifndef SUN_H
#define SUN_H

#include "macro.h"

#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "endianness.h"
#include "random.h"
#include "su2.h"


// the element [i][j] is obtained as matrix.comp[m(i,j)] with m(i,j) defined in macro.h
typedef struct SuN
	{
	double complex comp[NCOLOR * NCOLOR] __attribute__((aligned(DOUBLE_ALIGN)));
	} SuN;


// basic operations

// A=1
ACC_ROUTINE_SEQ
static inline void one_SuN(SuN *restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] = 0.0 + 0.0 * I;
		}

	for(int i = 0; i < NCOLOR; i++)
		{
		A->comp[m(i, i)] = 1.0 + 0.0 * I;
		}
	}


// A=0
ACC_ROUTINE_SEQ
static inline void zero_SuN(SuN *restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] = 0.0 + 0.0 * I;
		}
	}


// A=B
ACC_ROUTINE_SEQ
static inline void equal_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] = B->comp[i];
		}
	}


// A=B^{dag}
// equal_dag_SuN with strided operands: element k of A, B at X[k * sX]
ACC_ROUTINE_SEQ
static inline void equal_dag_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			A[(long) m(i, j) * sa] = conj(B[(long) m(j, i) * sb]);
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void equal_dag_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	equal_dag_SuN_s(A->comp, 1, B->comp, 1);
	}


// additions and subtractions

// A+=B
ACC_ROUTINE_SEQ
static inline void plus_equal_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] += B->comp[i];
		}
	}


// A+=B^{dag}
ACC_ROUTINE_SEQ
static inline void plus_equal_dag_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			A->comp[m(i, j)] += conj(B->comp[m(j, i)]);
			}
		}
	}


// A-=B
// minus_equal_SuN with strided operands: element k of A, B at X[k * sX]
ACC_ROUTINE_SEQ
static inline void minus_equal_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A[(long) i * sa] -= B[(long) i * sb];
		}
	}


ACC_ROUTINE_SEQ
static inline void minus_equal_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	minus_equal_SuN_s(A->comp, 1, B->comp, 1);
	}


// A-=(r*B)
// minus_equal_times_real_SuN with strided operands: element k of A, B at X[k * sX]
ACC_ROUTINE_SEQ
static inline void minus_equal_times_real_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double const r)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A[(long) i * sa] -= r * B[(long) i * sb];
		}
	}


ACC_ROUTINE_SEQ
static inline void minus_equal_times_real_SuN(SuN *restrict A, SuN const *const restrict B, double const r)
	{
	minus_equal_times_real_SuN_s(A->comp, 1, B->comp, 1, r);
	}


// A-=B^{dag}
ACC_ROUTINE_SEQ
static inline void minus_equal_dag_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			A->comp[m(i, j)] -= conj(B->comp[m(j, i)]);
			}
		}
	}


// multiplications

// A*=r
ACC_ROUTINE_SEQ
static inline void times_equal_real_SuN(SuN *restrict A, double const r)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] *= r;
		}
	}


// A*=r
ACC_ROUTINE_SEQ
static inline void times_equal_complex_SuN(SuN *restrict A, double complex const r)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] *= r;
		}
	}


// A*=B
// times_equal_SuN with strided operands: element k of A, B at X[k * sX]
ACC_ROUTINE_SEQ
static inline void times_equal_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	double complex aux[NCOLOR] __attribute__((aligned(DOUBLE_ALIGN)));

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			aux[j] = A[(long) m(i, j) * sa];
			}

		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += aux[k] * B[(long) m(k, j) * sb];
				}
			A[(long) m(i, j) * sa] = sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void times_equal_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	times_equal_SuN_s(A->comp, 1, B->comp, 1);
	}


// A*=B^{dag}
// times_equal_dag_SuN with strided operands: element k of A, B at X[k * sX]
ACC_ROUTINE_SEQ
static inline void times_equal_dag_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	double complex aux[NCOLOR] __attribute__((aligned(DOUBLE_ALIGN)));

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			aux[j] = A[(long) m(i, j) * sa];
			}

		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += aux[k] * conj(B[(long) m(j, k) * sb]);
				}
			A[(long) m(i, j) * sa] = sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void times_equal_dag_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	times_equal_dag_SuN_s(A->comp, 1, B->comp, 1);
	}


// A=B*C
// times_SuN with strided operands: element k of A, B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void times_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double complex const *restrict C, long const sc)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += B[(long) m(i, k) * sb] * C[(long) m(k, j) * sc];
				}
			A[(long) m(i, j) * sa] = sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void times_SuN(SuN *restrict A, SuN const *const restrict B, SuN const *const restrict C)
	{
	times_SuN_s(A->comp, 1, B->comp, 1, C->comp, 1);
	}


// A=B*B (the same products as times_SuN(A, B, B), which is not allowed: the operands of times_SuN must be distinct)
ACC_ROUTINE_SEQ
static inline void square_SuN(SuN *restrict A, SuN const *const restrict B)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += B->comp[m(i, k)] * B->comp[m(k, j)];
				}
			A->comp[m(i, j)] = sum;
			}
		}
	}


// A=B^{dag}*C
// times_dag1_SuN with strided operands: element k of A, B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void times_dag1_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double complex const *restrict C, long const sc)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += conj(B[(long) m(k, i) * sb]) * C[(long) m(k, j) * sc];
				}
			A[(long) m(i, j) * sa] = sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void times_dag1_SuN(SuN *restrict A, SuN const *const restrict B, SuN const *const restrict C)
	{
	times_dag1_SuN_s(A->comp, 1, B->comp, 1, C->comp, 1);
	}


// A=B*C^{dag}
// times_dag2_SuN with strided operands: element k of A, B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void times_dag2_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double complex const *restrict C, long const sc)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += B[(long) m(i, k) * sb] * conj(C[(long) m(j, k) * sc]);
				}
			A[(long) m(i, j) * sa] = sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void times_dag2_SuN(SuN *restrict A, SuN const *const restrict B, SuN const *const restrict C)
	{
	times_dag2_SuN_s(A->comp, 1, B->comp, 1, C->comp, 1);
	}


// A=B^{dag}*C^{dag}
// times_dag12_SuN with strided operands: element k of A, B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void times_dag12_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double complex const *restrict C, long const sc)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += conj(B[(long) m(k, i) * sb]) * conj(C[(long) m(j, k) * sc]);
				}
			A[(long) m(i, j) * sa] = sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void times_dag12_SuN(SuN *restrict A, SuN const *const restrict B, SuN const *const restrict C)
	{
	times_dag12_SuN_s(A->comp, 1, B->comp, 1, C->comp, 1);
	}


// linear combinations

// A=b*B+c*C
ACC_ROUTINE_SEQ
static inline void lin_comb_SuN(SuN *restrict A, double const b, SuN const *const restrict B, double const c, SuN const *const restrict C)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	__assume_aligned(&(C->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] = b * B->comp[i] + c * C->comp[i];
		}
	}


// A=b*B^{dag}+c*C
ACC_ROUTINE_SEQ
static inline void lin_comb_dag1_SuN(SuN *restrict A, double const b, SuN const *const restrict B, double const c, SuN const *const restrict C)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	__assume_aligned(&(C->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			A->comp[m(i, j)] = b * conj(B->comp[m(j, i)]) + c * C->comp[m(i, j)];
			}
		}
	}


// A=b*B+c*C^{dag}
ACC_ROUTINE_SEQ
static inline void lin_comb_dag2_SuN(SuN *restrict A, double const b, SuN const *const restrict B, double const c,
                                     SuN const *const restrict C)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	__assume_aligned(&(C->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			A->comp[m(i, j)] = b * B->comp[m(i, j)] + c * conj(C->comp[m(j, i)]);
			}
		}
	}


// A=b*B^{dag}+c*C^{dag}
ACC_ROUTINE_SEQ
static inline void lin_comb_dag12_SuN(SuN *restrict A, double const b, SuN const *const restrict B, double const c,
                                      SuN const *const restrict C)
	{
	#ifdef DEBUG
	ASSERT_DEV(A != B, "the same pointer is used twice");
	ASSERT_DEV(A != C, "the same pointer is used twice");
	ASSERT_DEV(B != C, "the same pointer is used twice");
	#endif

	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	__assume_aligned(&(C->comp), DOUBLE_ALIGN);
	#endif

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			A->comp[m(i, j)] = b * conj(B->comp[m(j, i)]) + c * conj(C->comp[m(j, i)]);
			}
		}
	}


// random generation

// SU(N) random matrix generated a la Cabibbo Marinari with N(N-1)/2 SU(2) random matrices
ACC_ROUTINE_SEQ
static inline void rand_matrix_SuN(SuN *A, rng_t *rng)
	{
	double p0, p1, p2, p3, r2;

	one_SuN(A);

	for(int i = 0; i < NCOLOR - 1; i++)
		{
		for(int j = i + 1; j < NCOLOR; j++)
			{
			// SU(2) random components
			do
				{
				p0 = 1.0 - 2.0 * casuale(rng);
				p1 = 1.0 - 2.0 * casuale(rng);
				p2 = 1.0 - 2.0 * casuale(rng);
				p3 = 1.0 - 2.0 * casuale(rng);

				r2 = p0 * p0 + p1 * p1 + p2 * p2 + p3 * p3;
				} while(r2 > 1.0);

			double const invr = 1.0 / sqrt(r2);

			p0 *= invr;
			p1 *= invr;
			p2 *= invr;
			p3 *= invr;

			double complex const aux00 = p0 + p3 * I;
			double complex const aux01 = p2 + p1 * I;
			double complex const aux10 = -p2 + p1 * I;
			double complex const aux11 = p0 - p3 * I;

			for(int k = 0; k < NCOLOR; k++)
				{
				double complex *Aki = &A->comp[m(k, i)];
				double complex *Akj = &A->comp[m(k, j)];
				double complex const temp0 = *Aki * aux00 + *Akj * aux10;
				double complex const temp1 = *Aki * aux01 + *Akj * aux11;
				*Aki = temp0;
				*Akj = temp1;
				}
			}
		}
	}


// generate a matrix in the algebra of SU(N) with gaussian
// random components in the base T_i such that Tr(T_iT_j)=delta_{ij}
ACC_ROUTINE_SEQ
static inline void rand_algebra_gauss_matrix_SuN(SuN *A, rng_t *rng)
	{
	#if NCOLOR == 1
	(void) A; // just to avoid warnings
	(void) rng;
	#else
	double d1, d2, dd[NCOLOR - 1];

	zero_SuN(A);

	// out of diagonal elements
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = i + 1; j < NCOLOR; j++)
			{
			gauss2(&d1, &d2, rng);
			A->comp[m(i, j)] = d1 - d2 * I;
			A->comp[m(j, i)] = d1 + d2 * I;
			}
		}

	// random numbers to be used in the diagonal
	for(int i = 0; i < NCOLOR - 1; i++)
		{
		dd[i] = gauss1(rng);
		}

	// diagonal
	#if NCOLOR == 2
	A->comp[m(0, 0)] = dd[0];
	A->comp[m(1, 1)] = -dd[0];
	#else
	double const factor = sqrt(2.0 / (double) (NCOLOR * NCOLOR - NCOLOR));
	for(int i = 0; i < NCOLOR - 2; i++)
		{
		A->comp[m(i, i)] += dd[i];
		A->comp[m(i + 1, i + 1)] -= dd[i];
		}
	for(int i = 0; i < NCOLOR - 1; i++)
		{
		A->comp[m(i, i)] += factor * dd[NCOLOR - 2];
		}
	A->comp[m(NCOLOR - 1, NCOLOR - 1)] = factor * (1.0 - (double) NCOLOR) * dd[NCOLOR - 2];
	#endif

	times_equal_real_SuN(A, 0.7071067811865475244008); // *= 1 / sqrt(2)
	#endif
	}


// norms and traces

// l2 norm
// norm_SuN with strided operands: element k of A at X[k * sX]
ACC_ROUTINE_SEQ
static inline double norm_SuN_s(double complex const *restrict A, long const sa)
	{
	double res = 0.0;
	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		double const aux = cabs(A[(long) i * sa]);
		res += aux * aux;
		}
	return sqrt(res);
	}


ACC_ROUTINE_SEQ
static inline double norm_SuN(SuN const *const restrict A)
	{
	return norm_SuN_s(A->comp, 1);
	}


// ReTr[A]/N
ACC_ROUTINE_SEQ
static inline double retr_SuN(SuN const *const restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	double complex tr = 0.0 + 0.0 * I;
	for(int i = 0; i < NCOLOR; i++)
		{
		tr += A->comp[m(i, i)];
		}
	return creal(tr) / (double) NCOLOR;
	}


// ReTr[A * B]/N without the product matrix: Re sum_ij A_ij B_ji / N (N^2 products instead of N^3; the rounding differs
// from retr_SuN of times_SuN)
ACC_ROUTINE_SEQ
static inline double retr_times_SuN(SuN const *const A, SuN const *const B)
	{
	double res = 0.0;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex const a = A->comp[m(i, j)];
			double complex const b = B->comp[m(j, i)];
			res += creal(a) * creal(b) - cimag(a) * cimag(b);
			}
		}
	return res / (double) NCOLOR;
	}


// ReTr[A * B^dag]/N without the product matrix: Re sum_ij A_ij conj(B_ij) / N
ACC_ROUTINE_SEQ
static inline double retr_times_dag2_SuN(SuN const *const A, SuN const *const B)
	{
	double res = 0.0;
	for(int k = 0; k < NCOLOR * NCOLOR; k++)
		{
		double complex const a = A->comp[k];
		double complex const b = B->comp[k];
		res += creal(a) * creal(b) + cimag(a) * cimag(b);
		}
	return res / (double) NCOLOR;
	}


// ImTr[A]/N
ACC_ROUTINE_SEQ
static inline double imtr_SuN(SuN const *const restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	double complex tr = 0.0 + 0.0 * I;
	for(int i = 0; i < NCOLOR; i++)
		{
		tr += A->comp[m(i, i)];
		}
	return cimag(tr) / (double) NCOLOR;
	}


// ArgTr[A]
ACC_ROUTINE_SEQ
static inline double argtr_SuN(SuN const *const restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	double complex tr = 0.0 + 0.0 * I;
	for(int i = 0; i < NCOLOR; i++)
		{
		tr += A->comp[m(i, i)];
		}
	return atan2(cimag(tr), creal(tr)); // = carg(tr), but carg is not available on GPU
	}


// Tr[A * B^{dag}] / N
ACC_ROUTINE_SEQ
static inline double complex tr_times_dag_SuN(SuN const *const restrict A, SuN const *const restrict B)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	#endif

	double complex tr = 0.0 + 0.0 * I;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			tr += A->comp[m(i, j)] * conj(B->comp[m(i, j)]);
			}
		}
	return tr / (double) NCOLOR;
	}


// norm(A - B) / (1/2 * \sqrt{norm(A - 1)**2 + norm(B - 1)**2})
ACC_ROUTINE_SEQ
static inline double relative_dist_SuN(SuN const *const restrict A, SuN const *const restrict B)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	__assume_aligned(&(B->comp), DOUBLE_ALIGN);
	#endif

	#ifndef DEBUG // use more efficient expression assuming A and B are exactly in SU(N)

	double complex tr_AxB = 0.0 + 0.0 * I;
	double complex tr_ApB = 0.0 + 0.0 * I;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			tr_AxB += (A->comp[m(i, j)]) * conj(B->comp[m(i, j)]);
			}
		tr_ApB += (A->comp[m(i, i)]) + (B->comp[m(i, i)]);
		}
	double const aux_ApB = 2.0 - creal(tr_ApB) / (double) NCOLOR;
	double const aux_AxB = 1.0 - creal(tr_AxB) / (double) NCOLOR;

	#else

	double aux_AxB = 0.0;
	double aux_ApB = 0.0;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double aux2;
			double aux1 = cabs(A->comp[m(i, j)] - B->comp[m(i, j)]);
			aux_AxB += aux1 * aux1;
			if(i == j)
				{
				aux1 = cabs(A->comp[m(i, j)] - 1.0);
				aux2 = cabs(B->comp[m(i, j)] - 1.0);
				}
			else
				{
				aux1 = cabs(A->comp[m(i, j)]);
				aux2 = cabs(B->comp[m(i, j)]);
				}
			aux_ApB += aux1 * aux1 + aux2 * aux2;
			}
		}

	#endif

	double const check = 2 * MIN_VALUE * (double) NCOLOR;
	if(aux_ApB <= check || aux_AxB <= check)
		{
		return 0.0;
		}
	return sqrt(2.0 * aux_AxB / aux_ApB);
	}


// column j of LU_SuN: res, vv and sign as in the textbook version after the columns 0 ... j-1.
// Every loop runs over 0 ... NCOLOR-1 and the triangular ranges are guards, and LU_SuN calls this function with literal
// values of j: once inlined, every array index is a compile-time constant, nvc unrolls the loops and the matrix and vv
// stay in registers on the GPU (with run-time indices, or with triangular loop bounds, nvc keeps them in local memory).
// The exchange of the rows j and imax (imax known only at run time) is done with selects on every row i > j. The
// values and the order of the operations are those of the textbook version (bitwise identical, checked by debug_sun).
ACC_ROUTINE_SEQ
static inline void LU_column_SuN(SuN *restrict res, double *restrict vv, int *restrict sign, int const j)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		if(i < j)
			{
			double complex sum = res->comp[m(i, j)];
			for(int k = 0; k < NCOLOR; k++)
				{
				if(k < i) sum -= res->comp[m(i, k)] * res->comp[m(k, j)];
				}
			res->comp[m(i, j)] = sum;
			}
		}

	// pivot: the row i >= j with the largest scaled modulus (temp >= big keeps the last one of equal values, as in the
	// textbook version). For finite entries the first comparison always succeeds, so imax >= j; only with NaN entries
	// could the textbook version keep the imax of an earlier column, and then the determinant is NaN in both versions
	double big = 0.0;
	int imax = j;
	for(int i = 0; i < NCOLOR; i++)
		{
		if(i >= j)
			{
			double complex sum = res->comp[m(i, j)];
			for(int k = 0; k < NCOLOR; k++)
				{
				if(k < j) sum -= res->comp[m(i, k)] * res->comp[m(k, j)];
				}
			res->comp[m(i, j)] = sum;

			double const temp = vv[i] * cabs(sum);
			if(temp >= big)
				{
				big = temp;
				imax = i;
				}
			}
		}

	// exchange of the rows j and imax, and vv[imax] = vv[j], with selects
	for(int i = 0; i < NCOLOR; i++)
		{
		if(i > j)
			{
			int const sw = (i == imax);
			for(int k = 0; k < NCOLOR; k++)
				{
				double complex const a = res->comp[m(j, k)];
				double complex const b = res->comp[m(i, k)];
				res->comp[m(j, k)] = sw ? b : a;
				res->comp[m(i, k)] = sw ? a : b;
				}
			vv[i] = sw ? vv[j] : vv[i];
			}
		}
	if(j != imax) *sign *= -1;

	if(j != NCOLOR - 1)
		{
		double complex const dum = (1.0 + 0.0 * I) / res->comp[m(j, j)];
		for(int i = 0; i < NCOLOR; i++)
			{
			if(i > j) res->comp[m(i, j)] *= dum;
			}
		}
	}


// LU decomposition with partial (implicit) pivoting, from Numerical Recipes in C, pag 46 (columns in LU_column_SuN)
ACC_ROUTINE_SEQ
static inline void LU_SuN(SuN const *const restrict A, SuN *restrict res, int *restrict sign)
	{
	double vv[NCOLOR];

	equal_SuN(res, A);

	*sign = 1;
	for(int i = 0; i < NCOLOR; i++)
		{
		double big = 0.0;
		for(int j = 0; j < NCOLOR; j++)
			{
			double const temp = cabs(res->comp[m(i, j)]);
			if(temp > big) big = temp;
			}
		vv[i] = 1.0 / big;
		}

	// the columns with literal indices (see LU_column_SuN); a loop for NCOLOR > 8
	#if NCOLOR <= 8
	LU_column_SuN(res, vv, sign, 0);
	LU_column_SuN(res, vv, sign, 1);
	LU_column_SuN(res, vv, sign, 2);
	#if NCOLOR > 3
	LU_column_SuN(res, vv, sign, 3);
	#endif
	#if NCOLOR > 4
	LU_column_SuN(res, vv, sign, 4);
	#endif
	#if NCOLOR > 5
	LU_column_SuN(res, vv, sign, 5);
	#endif
	#if NCOLOR > 6
	LU_column_SuN(res, vv, sign, 6);
	#endif
	#if NCOLOR > 7
	LU_column_SuN(res, vv, sign, 7);
	#endif
	#else
	for(int j = 0; j < NCOLOR; j++)
		{
		LU_column_SuN(res, vv, sign, j);
		}
	#endif
	}


// Det[A]
ACC_ROUTINE_SEQ
static inline complex double det_SuN(SuN const *const restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	#if NCOLOR == 3
	complex double res = 0.0 + 0.0 * I;

	res += A->comp[m(0, 0)] * A->comp[m(1, 1)] * A->comp[m(2, 2)];
	res += A->comp[m(1, 0)] * A->comp[m(2, 1)] * A->comp[m(0, 2)];
	res += A->comp[m(2, 0)] * A->comp[m(0, 1)] * A->comp[m(1, 2)];
	res -= A->comp[m(2, 0)] * A->comp[m(1, 1)] * A->comp[m(0, 2)];
	res -= A->comp[m(1, 0)] * A->comp[m(0, 1)] * A->comp[m(2, 2)];
	res -= A->comp[m(0, 0)] * A->comp[m(2, 1)] * A->comp[m(1, 2)];

	#else

	int i;
	double complex res;
	SuN lu;

	LU_SuN(A, &lu, &i);

	if(i > 0)
		{
		res = 1.0 + 0.0 * I;
		}
	else
		{
		res = -1.0 + 0.0 * I;
		}

	for(i = 0; i < NCOLOR; i++)
		{
		res *= lu.comp[m(i, i)];
		}

	#endif

	return res;
	}


// gives 0 if the matrix is in SU(N) and 1 otherwise
ACC_ROUTINE_SEQ
static inline int scheck_SuN(SuN const *const restrict A)
	{
	int res = 0;

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex aux = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				aux += A->comp[m(i, k)] * conj(A->comp[m(j, k)]);
				}
			if(i == j) aux -= 1.0 + 0.0 * I;
			if(cabs(aux) > MIN_VALUE) res = 1;
			}
		}

	if(res == 0)
		{
		if(cabs(det_SuN(A) - 1) > MIN_VALUE)
			{
			res = 1;
			}
		}

	return res;
	}


// fused products for the staples: no temporary matrix. Every element is computed with the same
// operations, in the same order, as the sequence of the separate functions named in the comment.

// A+=r*(B*C^{dag}) = times_dag2_SuN(aux, B, C); times_equal_complex_SuN(aux, r); plus_equal_SuN(A, aux)
// plus_equal_times_dag2_complex_SuN with strided operands: element k of A, B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void plus_equal_times_dag2_complex_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double complex const *restrict C, long const sc, double complex const r)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += B[(long) m(i, k) * sb] * conj(C[(long) m(j, k) * sc]);
				}
			sum *= r;
			A[(long) m(i, j) * sa] += sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void plus_equal_times_dag2_complex_SuN(SuN *restrict A, SuN const *const restrict B,
                                                     SuN const *const restrict C, double complex const r)
	{
	plus_equal_times_dag2_complex_SuN_s(A->comp, 1, B->comp, 1, C->comp, 1, r);
	}


// A+=r*(B*C) = times_SuN(aux, B, C); times_equal_complex_SuN(aux, r); plus_equal_SuN(A, aux)
// plus_equal_times_complex_SuN with strided operands: element k of A, B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void plus_equal_times_complex_SuN_s(double complex *restrict A, long const sa, double complex const *restrict B, long const sb, double complex const *restrict C, long const sc, double complex const r)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double complex sum = 0.0 + 0.0 * I;
			for(int k = 0; k < NCOLOR; k++)
				{
				sum += B[(long) m(i, k) * sb] * C[(long) m(k, j) * sc];
				}
			sum *= r;
			A[(long) m(i, j) * sa] += sum;
			}
		}
	}


ACC_ROUTINE_SEQ
static inline void plus_equal_times_complex_SuN(SuN *restrict A, SuN const *const restrict B,
                                                SuN const *const restrict C, double complex const r)
	{
	plus_equal_times_complex_SuN_s(A->comp, 1, B->comp, 1, C->comp, 1, r);
	}


// SU(2) subgroups

// given the NxN matrix "in", extracts the i, j lines and column and
// gives the real number "xi" and the SU(2) matrix "u" such that
// 4 xi^2 = redet2[s-s^(dag)+1*tr(s^(dag))]
// u = [s-s^(dag)+1*tr(s^(dag))]/2/xi
// (see Kennedy, Pendleton Phys. Lett. B 156, 393 (1985))
// (the same from the four elements in_ii, in_ij, in_ji, in_jj of "in", used by ennetodue and ennetodue_times)
ACC_ROUTINE_SEQ
static inline void ennetodue_elements(double complex const in_ii, double complex const in_ij, double complex const in_ji,
                                      double complex const in_jj, double *xi, Su2 *u)
	{
	double s[2][2][2], aux_re[2][2], aux_im[2][2];

	s[0][0][0] = creal(in_ii);
	s[0][0][1] = cimag(in_ii);

	s[0][1][0] = creal(in_ij);
	s[0][1][1] = cimag(in_ij);

	s[1][0][0] = creal(in_ji);
	s[1][0][1] = cimag(in_ji);

	s[1][1][0] = creal(in_jj);
	s[1][1][1] = cimag(in_jj);

	aux_re[0][0] = s[0][0][0] + s[1][1][0];
	aux_im[0][0] = s[0][0][1] - s[1][1][1];

	aux_re[0][1] = s[0][1][0] - s[1][0][0];
	aux_im[0][1] = s[0][1][1] + s[1][0][1];

	aux_re[1][0] = s[1][0][0] - s[0][1][0];
	aux_im[1][0] = s[1][0][1] + s[0][1][1];

	aux_re[1][1] = s[0][0][0] + s[1][1][0];
	aux_im[1][1] = s[1][1][1] - s[0][0][1];

	double const p = sqrt(aux_re[0][0] * aux_re[1][1] - aux_im[0][0] * aux_im[1][1] - aux_re[0][1] * aux_re[1][0] + aux_im[0][1] * aux_im[1][0]);

	*xi = p / 2.0;

	if(*xi > MIN_VALUE)
		{
		double const inv_p = 1 / p;
		aux_re[0][0] *= inv_p;
		aux_im[0][1] *= inv_p;
		aux_re[0][1] *= inv_p;
		aux_im[0][0] *= inv_p;
		}

	u->comp[0] = aux_re[0][0];
	u->comp[1] = aux_im[0][1];
	u->comp[2] = aux_re[0][1];
	u->comp[3] = aux_im[0][0];
	}


ACC_ROUTINE_SEQ
static inline void ennetodue(SuN const *const in, int const i, int const j, double *xi, Su2 *u)
	{
	ennetodue_elements(in->comp[m(i, i)], in->comp[m(i, j)], in->comp[m(j, i)], in->comp[m(j, j)], xi, u);
	}


// element (a, b) of B*C
// times_element_SuN with strided operands: element k of B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline double complex times_element_SuN_s(double complex const *restrict B, long const sb, double complex const *restrict C, long const sc, int const a, int const b)
	{
	double complex sum = 0.0 + 0.0 * I;
	for(int k = 0; k < NCOLOR; k++)
		{
		sum += B[(long) m(a, k) * sb] * C[(long) m(k, b) * sc];
		}
	return sum;
	}


ACC_ROUTINE_SEQ
static inline double complex times_element_SuN(SuN const *const B, SuN const *const C, int const a, int const b)
	{
	return times_element_SuN_s(B->comp, 1, C->comp, 1, a, b);
	}


// ennetodue of the product B*C without forming it: only the four elements needed by the (i, j) subgroup are computed
// (4 N complex products instead of N^3; same values as times_equal_SuN followed by ennetodue)
// ennetodue_times with strided operands: element k of B, C at X[k * sX]
ACC_ROUTINE_SEQ
static inline void ennetodue_times_s(double complex const *restrict B, long const sb, double complex const *restrict C, long const sc, int const i, int const j, double *xi, Su2 *u)
	{
	ennetodue_elements(times_element_SuN_s(B, sb, C, sc, i, i), times_element_SuN_s(B, sb, C, sc, i, j),
	                   times_element_SuN_s(B, sb, C, sc, j, i), times_element_SuN_s(B, sb, C, sc, j, j), xi, u);
	}


ACC_ROUTINE_SEQ
static inline void ennetodue_times(SuN const *const B, SuN const *const C, int const i, int const j, double *xi, Su2 *u)
	{
	ennetodue_times_s(B->comp, 1, C->comp, 1, i, j, xi, u);
	}


// given a 2x2 matrix, extend it to an NxN matrix with 1 on the diagonal
ACC_ROUTINE_SEQ
static inline void duetoenne(Su2 const *const in, int const i, int const j, SuN *out)
	{
	one_SuN(out);

	out->comp[m(i, i)] = in->comp[0] + in->comp[3] * I;
	out->comp[m(i, j)] = in->comp[2] + in->comp[1] * I;
	out->comp[m(j, i)] = -in->comp[2] + in->comp[1] * I;
	out->comp[m(j, j)] = in->comp[0] - in->comp[3] * I;
	}


// cooling, unitarization and exponentiation

// cooling
ACC_ROUTINE_SEQ
static inline void cool_SuN(SuN *link, SuN const *const staple)
	{
	SuN prod;
	Su2 u, udag;
	double complex temp0, temp1;
	double aux;

	equal_SuN(&prod, staple);     // prod=staple
	times_equal_SuN(&prod, link); // prod=staple*link

	for(int i = 0; i < NCOLOR - 1; i++)
		{
		for(int j = i + 1; j < NCOLOR; j++)
			{
			ennetodue(&prod, i, j, &aux, &u); // aux=xi unused
			equal_dag_Su2(&udag, &u);

			double complex const fii = udag.comp[0] + udag.comp[3] * I;
			double complex const fij = udag.comp[2] + udag.comp[1] * I;
			double complex const fji = -udag.comp[2] + udag.comp[1] * I;
			double complex const fjj = udag.comp[0] - udag.comp[3] * I;

			// link*=final
			for(int k = 0; k < NCOLOR; k++)
				{
				temp0 = link->comp[m(k, i)] * fii + link->comp[m(k, j)] * fji;
				temp1 = link->comp[m(k, i)] * fij + link->comp[m(k, j)] * fjj;
				link->comp[m(k, i)] = temp0;
				link->comp[m(k, j)] = temp1;
				}

			// prod*=final
			for(int k = 0; k < NCOLOR; k++)
				{
				temp0 = prod.comp[m(k, i)] * fii + prod.comp[m(k, j)] * fji;
				temp1 = prod.comp[m(k, i)] * fij + prod.comp[m(k, j)] * fjj;
				prod.comp[m(k, i)] = temp0;
				prod.comp[m(k, j)] = temp1;
				}
			}
		}

	// Maximize ReTr[staple * C *link] for C \in Z(SU(N)) and update link *= C
	// \phi \equiv carg(Tr[staple * link]) => C = \exp{-i * 2\pi/N * round(\phi / (2*\pi/N))}
	#if NCOLOR > 3
	aux = argtr_SuN(&prod);                        // aux = phi
	aux = round(aux / PI2_N) * PI2_N;              // round aux to nearest center phase (PI2_N = 2*pi/N in marco.h)
	times_equal_complex_SuN(link, cexp(-I * aux)); // link *= exp(-i * aux)
	#endif
	}


// TODO: bugged cooling for testing, remove
ACC_ROUTINE_SEQ
static inline void bad_cool_SuN(SuN *link, SuN const *const staple)
	{
	SuN prod;
	Su2 u, udag;
	double complex temp0, temp1;
	double aux;

	equal_SuN(&prod, staple);     // prod=staple
	times_equal_SuN(&prod, link); // prod=staple*link

	for(int i = 0; i < NCOLOR - 1; i++)
		{
		for(int j = i + 1; j < NCOLOR; j++)
			{
			ennetodue(&prod, i, j, &aux, &u); // aux=xi unused
			equal_dag_Su2(&udag, &u);

			double complex const fii = udag.comp[0] + udag.comp[3] * I;
			double complex const fij = udag.comp[2] + udag.comp[1] * I;
			double complex const fji = -udag.comp[2] + udag.comp[1] * I;
			double complex const fjj = udag.comp[0] - udag.comp[3] * I;

			// link*=final
			for(int k = 0; k < NCOLOR; k++)
				{
				temp0 = link->comp[m(k, i)] * fii + link->comp[m(k, j)] * fji;
				temp1 = link->comp[m(k, i)] * fij + link->comp[m(k, j)] * fjj;
				link->comp[m(k, i)] = temp0;
				link->comp[m(k, j)] = temp1;
				}

			// prod*=final
			for(int k = 0; k < NCOLOR; k++)
				{
				temp0 = prod.comp[m(k, i)] * fii + prod.comp[m(k, j)] * fji;
				temp1 = prod.comp[m(k, i)] * fij + prod.comp[m(k, j)] * fjj;
				prod.comp[m(k, i)] = temp0;
				prod.comp[m(k, j)] = temp1;
				}
			}
		}
	}


// projection of A onto SU(N) by cooling, the iteration of unitarize_SuN (called when scheck_SuN(A) fails)
ACC_ROUTINE_SEQ
static inline void unitarize_project_SuN(SuN *restrict A)
	{
	SuN F;                   // F = A^{dag}, force to unitarize A by cooling
	SuN G, G_old;            // current and previous guess for unitarized A
	SuN H, H_copy, H_square; // helpers to check convergence of unitarization

	// use A^{dag} as force
	equal_dag_SuN(&F, A);

	// guess initialized to identity
	one_SuN(&G);
	double check = 1.0;
	while(check > MIN_VALUE)
		{
		// store old guess
		equal_SuN(&G_old, &G);

		// get new guess by cooling
		cool_SuN(&G, &F);

		// calculate the distance between old guess G_old and new guess G:
		// check = sqrt(|ReTr[(G-G_old)^2]|/N^2)
		equal_SuN(&H, &G);
		minus_equal_SuN(&H, &G_old);
		equal_SuN(&H_copy, &H);
		times_SuN(&H_square, &H, &H_copy);
		check = sqrt(fabs(retr_SuN(&H_square)) / (double) NCOLOR);
		}

	// replace A with G (U if C was applied)
	equal_SuN(A, &G);
	}


// unitarize A
ACC_ROUTINE_SEQ
static inline void unitarize_SuN(SuN *restrict A)
	{
	// check if A needs re-unitarization: check_SuN(A) passes (=0) if
	// |A * A^{dag} - 1| < MIN_VALUE and |det(A) - 1| < MIN_VALUE
	if(scheck_SuN(A) == 1) unitarize_project_SuN(A);
	}


// takes the traceless antihermitian part
ACC_ROUTINE_SEQ
static inline void ta_SuN(SuN *restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	SuN aux, aux1;

	equal_SuN(&aux, A);
	equal_dag_SuN(&aux1, A);
	minus_equal_SuN(&aux, &aux1);
	times_equal_real_SuN(&aux, 0.5); // now aux=(A-A^{dag})/2

	double complex trace = aux.comp[m(0, 0)];
	for(int i = 1; i < NCOLOR; i++)
		{
		trace += aux.comp[m(i, i)];
		}
	trace /= (double) NCOLOR;

	for(int i = 0; i < NCOLOR; i++)
		{
		aux.comp[m(i, i)] -= trace;
		}

	equal_SuN(A, &aux);
	}


// X = traceless antihermitian part of A (the same operations as ta_SuN)
ACC_ROUTINE_SEQ
static inline void ta_part_SuN(SuN *restrict X, SuN const *const restrict A)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			X->comp[m(i, j)] = (A->comp[m(i, j)] - conj(A->comp[m(j, i)])) * 0.5;
			}
		}

	double complex trace = X->comp[m(0, 0)];
	for(int i = 1; i < NCOLOR; i++)
		{
		trace += X->comp[m(i, i)];
		}
	trace /= (double) NCOLOR;

	for(int i = 0; i < NCOLOR; i++)
		{
		X->comp[m(i, i)] -= trace;
		}
	}


// A = exp(X) for X traceless antihermitian (X is overwritten): Taylor polynomial of X / 2^s, squared s times, with the
// smallest s >= 0 such that n = ||X||_F / 2^s <= theta and the smallest order m >= 1 such that n^(m+1) / (m+1)! <= tol.
// The Frobenius norm is submultiplicative, so the truncation error of the polynomial relative to exp(X / 2^s) is below
// tol / (1 - n / (m + 2)) (all the neglected terms); the order is at most the one needed for n = theta.
// Ref: SIAM J. Matrix Anal. Appl. 26(4), 1179-1193, 2005.
ACC_ROUTINE_SEQ
static inline void exp_taylor_scaling_squaring_SuN(SuN *restrict A, SuN *restrict X, double const theta, double const tol)
	{
	SuN tmp;

	// Frobenius norm of X
	double norm = 0.0;
	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		norm += creal(X->comp[i]) * creal(X->comp[i]) + cimag(X->comp[i]) * cimag(X->comp[i]);
		}
	norm = sqrt(norm);

	// Halve until small enough; s = number of squarings needed at the end
	int s = 0;
	double scale = 1.0;
	while(norm > theta)
		{
		norm *= 0.5;
		scale *= 0.5;
		s++;
		}
	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		X->comp[i] *= scale; // exact: power of 2
		}

	// Taylor order: term = n^(order+1) / (order+1)!
	int order = 1;
	double term = norm * norm * 0.5; // n^(order+1) / (order+1)!
	while(term > tol)
		{
		order++;
		term *= norm / (double) (order + 1);
		}

	// Horner scheme: exp(X) ~ 1 + X(1 + X/2(1 + X/3(... (1 + X/order))))
	// Innermost bracket first
	double inv = 1.0 / (double) order;
	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] = X->comp[i] * inv;
		}
	for(int i = 0; i < NCOLOR; i++)
		{
		A->comp[m(i, i)] += 1.0;
		}
	for(int k = order - 1; k >= 1; k--)
		{
		times_SuN(&tmp, X, A);
		inv = 1.0 / (double) k;
		for(int i = 0; i < NCOLOR * NCOLOR; i++)
			{
			A->comp[i] = tmp.comp[i] * inv;
			}
		for(int i = 0; i < NCOLOR; i++)
			{
			A->comp[m(i, i)] += 1.0;
			}
		}

	// Undo the scaling by squaring
	for(int k = 0; k < s; k++)
		{
		square_SuN(&tmp, A);
		equal_SuN(A, &tmp);
		}
	}


#if NCOLOR == 3
// A = exp(X) for X traceless antihermitian 3x3 (X is overwritten), closed form from the Cayley-Hamilton theorem:
// with Q = -iX hermitian traceless, exp(iQ) = f0 + f1 Q + f2 Q^2; c0 = det(Q) = Tr(Q^3)/3, c1 = Tr(Q^2)/2 fix f0, f1, f2
// For c1 < EXP_CH_SMALL_C1 (||Q||_F < 1.5e-3) the coefficients come from the Taylor series, reduced with Q^3 = c1 Q + c0.
// Ref: Phys. Rev. D 69, 054501 (2004), hep-lat/0311018, eqs. 23-34.
#define EXP_CH_SMALL_C1 1.0e-6
#define EXP_CH_SMALL_TERMS 7
ACC_ROUTINE_SEQ
static inline void exp_cayley_hamilton_SuN(SuN *restrict A, SuN *restrict X)
	{
	SuN Q2;

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		X->comp[i] = cimag(X->comp[i]) - creal(X->comp[i]) * I; // Q = -iX
		}
	square_SuN(&Q2, X);

	double const c1 = 0.5 * (creal(Q2.comp[m(0, 0)]) + creal(Q2.comp[m(1, 1)]) + creal(Q2.comp[m(2, 2)]));
	double c0 = 0.0;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			c0 += creal(X->comp[m(i, j)] * Q2.comp[m(j, i)]);
			}
		}
	c0 /= 3.0;

	double complex f0, f1, f2;
	if(c1 < EXP_CH_SMALL_C1)
		{
		// exp(iQ) = sum_n i^n Q^n / n!, Q^n = a_n + b_n Q + d_n Q^2
		double a = 0.0, b = 0.0, d = 1.0; // Q^2
		double fact = 0.5;                // 1 / 2!
		double complex in = -1.0;         // i^2
		f0 = 1.0;
		f1 = I;
		f2 = -0.5;
		for(int n = 3; n <= EXP_CH_SMALL_TERMS; n++)
			{
			double const a_new = c0 * d;
			double const b_new = a + c1 * d;
			d = b;
			a = a_new;
			b = b_new;
			fact /= (double) n;
			in *= I;
			f0 += in * fact * a;
			f1 += in * fact * b;
			f2 += in * fact * d;
			}
		}
	else
		{
		double const c0abs = fabs(c0);
		double const sq = sqrt(c1 / 3.0);
		double ratio = c0abs / (2.0 * sq * sq * sq); // c0 / c0_max
		if(ratio > 1.0) ratio = 1.0;
		double const theta = acos(ratio);
		double const u = sq * cos(theta / 3.0);
		double const w = sqrt(c1) * sin(theta / 3.0);
		double const u2 = u * u;
		double const w2 = w * w;
		double const cw = cos(w);
		double const xi0 = (fabs(w) < 0.05) ? 1.0 - w2 / 6.0 * (1.0 - w2 / 20.0 * (1.0 - w2 / 42.0)) : sin(w) / w;
		double complex const e2iu = cos(2.0 * u) + sin(2.0 * u) * I;
		double complex const emiu = cos(u) - sin(u) * I;
		double const den = 1.0 / (9.0 * u2 - w2);

		f0 = ((u2 - w2) * e2iu + emiu * (8.0 * u2 * cw + 2.0 * u * (3.0 * u2 + w2) * xi0 * I)) * den;
		f1 = (2.0 * u * e2iu - emiu * (2.0 * u * cw - (3.0 * u2 - w2) * xi0 * I)) * den;
		f2 = (e2iu - emiu * (cw + 3.0 * u * xi0 * I)) * den;
		if(c0 < 0.0) // f_j(-c0) = (-1)^j conj(f_j(c0))
			{
			f0 = conj(f0);
			f1 = -conj(f1);
			f2 = conj(f2);
			}
		}

	for(int i = 0; i < NCOLOR * NCOLOR; i++)
		{
		A->comp[i] = f1 * X->comp[i] + f2 * Q2.comp[i];
		}
	for(int i = 0; i < NCOLOR; i++)
		{
		A->comp[m(i, i)] += f0;
		}
	}
#endif


// parameters of the Taylor scaling and squaring exponential (N >= 4): scaling threshold and truncation bound
// 2^-53 ~ 1.1e-16 (order at most 12 for theta = 1/4; no squaring for the ||X||_F <= 0.15 of the gradient flow);
// chosen with src/debug_exponential.c
#define TAEXP_THETA 0.25
#define TAEXP_TOL 0x1p-53


// exponential of the traceless antihermitian part, without iterative unitarization:
// closed form (Cayley-Hamilton) for N = 3, Taylor scaling and squaring for N >= 4
ACC_ROUTINE_SEQ
static inline void taexp_SuN(SuN *restrict A)
	{
	SuN X;

	ta_part_SuN(&X, A);

	#if NCOLOR == 3
	exp_cayley_hamilton_SuN(A, &X);
	#else
	exp_taylor_scaling_squaring_SuN(A, &X, TAEXP_THETA, TAEXP_TOL);
	#endif
	}


// return 0 if matrix is traceless antihermitian, 1 otherwise
ACC_ROUTINE_SEQ
static inline int ta_check_SuN(SuN const *const restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	int res = 0;

	double complex aux = 0.0;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			aux += A->comp[m(i, j)] + conj(A->comp[m(j, i)]);
			}
		}
	if(cabs(aux) > MIN_VALUE) res = 1;

	aux = 0.0;
	for(int i = 0; i < NCOLOR; i++)
		{
		aux += A->comp[m(i, i)];
		}
	if(cabs(aux) > MIN_VALUE) res = 1;

	return res;
	}


// exponential of a TA matrix
ACC_ROUTINE_SEQ
static inline void exp_of_ta_SuN(SuN *restrict A)
	{
	#ifdef __INTEL_COMPILER
	__assume_aligned(&(A->comp), DOUBLE_ALIGN);
	#endif

	// we use
	// exp(x)=1+x(1+x/2(1+x/3*(1+x/4*(1+x/5*....

	#ifdef DEBUG
	ASSERT_DEV(ta_check_SuN(A) == 0, "exponential of a non-TA matrix");
	#endif

	SuN aux, uno;

	one_SuN(&uno);
	equal_SuN(&aux, A); // in aux the initial matrix is stored

	times_equal_real_SuN(A, 1.0 / 5.0);
	plus_equal_SuN(A, &uno);

	times_equal_SuN(A, &aux);
	times_equal_real_SuN(A, 1.0 / 4.0);
	plus_equal_SuN(A, &uno);

	times_equal_SuN(A, &aux);
	times_equal_real_SuN(A, 1.0 / 3.0);
	plus_equal_SuN(A, &uno);

	times_equal_SuN(A, &aux);
	times_equal_real_SuN(A, 1.0 / 2.0);
	plus_equal_SuN(A, &uno);

	times_equal_SuN(A, &aux);
	plus_equal_SuN(A, &uno);

	unitarize_SuN(A);
	}


// I/O operations

// print on screen
static inline void print_on_screen_SuN(SuN const *const A)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			fprintf(stdout, "(% 5.3f % 5.3f) ", creal(A->comp[m(i, j)]), cimag(A->comp[m(i, j)]));
			}
		fprintf(stdout, "\n");
		}
	fprintf(stdout, "\n");
	}


// print on file
static inline void print_on_file_SuN(FILE *fp, SuN const *const A)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			int const err = fprintf(fp, "% 18.12e % 18.12e ", creal(A->comp[m(i, j)]), cimag(A->comp[m(i, j)]));
			REQUIRE(err >= 0, "failed to write an SU(N) matrix on a file");
			}
		}
	fprintf(fp, "\n");
	}


// print on binary file without changing endiannes
static inline void print_on_binary_file_noswap_SuN(FILE *fp, SuN const *const A)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double re = creal(A->comp[m(i, j)]);
			double im = cimag(A->comp[m(i, j)]);

			size_t err = fwrite(&re, sizeof(double), 1, fp);
			REQUIRE(err == 1, "failed to write an SU(N) matrix on a file in binary mode");
			err = fwrite(&im, sizeof(double), 1, fp);
			REQUIRE(err == 1, "failed to write an SU(N) matrix on a file in binary mode");
			}
		}
	}


// print on binary file changing endiannes
static inline void print_on_binary_file_swap_SuN(FILE *fp, SuN const *const A)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double re = creal(A->comp[m(i, j)]);
			double im = cimag(A->comp[m(i, j)]);

			SwapBytesDouble(&re);
			SwapBytesDouble(&im);

			size_t err = fwrite(&re, sizeof(double), 1, fp);
			REQUIRE(err == 1, "failed to write an SU(N) matrix on a file in binary mode");
			err = fwrite(&im, sizeof(double), 1, fp);
			REQUIRE(err == 1, "failed to write an SU(N) matrix on a file in binary mode");
			}
		}
	}


// print on binary file in bigendian
static inline void print_on_binary_file_bigen_SuN(FILE *fp, SuN const *const A)
	{
	if(endian() == 0) // little endian machine
		{
		print_on_binary_file_swap_SuN(fp, A);
		}
	else
		{
		print_on_binary_file_noswap_SuN(fp, A);
		}
	}


// read from file
static inline void read_from_file_SuN(FILE *fp, SuN *A)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			double re, im;
			int const err = fscanf(fp, "%lg %lg", &re, &im);
			REQUIRE(err == 2, "failed to read the (%d, %d) component of an SU(N) matrix from file", i, j);
			A->comp[m(i, j)] = re + im * I;
			}
		}
	}


// read from binary file without changing endiannes
static inline void read_from_binary_file_noswap_SuN(FILE *fp, SuN *A)
	{
	double re, im;
	double aux[2];

	size_t err = 0;
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			err += fread(&re, sizeof(double), 1, fp);
			err += fread(&im, sizeof(double), 1, fp);
			aux[0] = re;
			aux[1] = im;

			memcpy((void *) &A->comp[m(i, j)], (void *) aux, sizeof(aux));
			//equivalent to A->comp[m(i,j)]=re+im*I;
			}
		}
	REQUIRE(err == 2 * NCOLOR * NCOLOR, "failed to read an SU(N) matrix from a file in binary mode");
	}


// read from binary file changing endianness
static inline void read_from_binary_file_swap_SuN(FILE *fp, SuN *A)
	{
	double re, im;
	double aux[2];

	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			size_t err = 0;
			err += fread(&re, sizeof(double), 1, fp);
			err += fread(&im, sizeof(double), 1, fp);
			REQUIRE(err == 2, "failed to read the (%d, %d) component of an SU(N) matrix from a file", i, j);

			SwapBytesDouble(&re);
			SwapBytesDouble(&im);
			aux[0] = re;
			aux[1] = im;

			memcpy((void *) &A->comp[m(i, j)], (void *) aux, sizeof(aux));
			// equivalent to A->comp[m(i,j)]=re+im*I;
			}
		}
	}


// read from binary file written in bigendian
static inline void read_from_binary_file_bigen_SuN(FILE *fp, SuN *A)
	{
	if(endian() == 0) // little endian machine
		{
		read_from_binary_file_swap_SuN(fp, A);
		}
	else
		{
		read_from_binary_file_noswap_SuN(fp, A);
		}
	}


#endif
