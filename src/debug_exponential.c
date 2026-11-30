#ifndef DEBUG_EXPONENTIAL_C
#define DEBUG_EXPONENTIAL_C

#include "../include/macro.h"

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/gauge_group.h"
#include "../include/memalign.h"
#include "../include/random.h"
#include "../include/timing.h"

// Comparison of the exponentials of traceless antihermitian N x N matrices (N >= 3) on reproducible random sets:
// accuracy against a high-precision reference (long double Taylor scaling and squaring, itself checked against
// __float128 where gcc provides it), deviation from unitarity and from det = 1, time per exponential.

#if NCOLOR >= 3

#if defined(__GNUC__) && !defined(__clang__) && !defined(__INTEL_COMPILER) && !defined(__INTEL_LLVM_COMPILER) \
    && !defined(__NVCOMPILER) && !defined(__PGI) && defined(__SIZEOF_FLOAT128__)
#define HAVE_QUAD_REFERENCE
#endif

#define NN (NCOLOR * NCOLOR)
#define TOLERANCE 1.0e-10    // required accuracy
#define TRUNC_TARGET 0x1p-53 // truncation bound used to choose the Taylor order for a given theta
#define REF_THETA 0.03125    // reference: ||X||_F / 2^s <= 1/32 ...
#define REF_ORDER 20         // ... and order 20: truncation < (1/32)^21 / 21! ~ 1e-51
#define NUM_REPEAT 5         // timed passes over each set (the median is reported)
#define NUM_WARMUP 20000     // exponentials of the untimed warm-up pass


// the previous implementation of taexp: Taylor polynomial of order 5 followed by the iterative unitarization
static inline void exp_taylor5_unitarize(SuN *restrict A, SuN const *const restrict X)
	{
	SuN uno, aux;

	one_SuN(&uno);
	equal_SuN(&aux, X);
	equal_SuN(A, X);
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


// smallest order with theta^(order+1) / (order+1)! <= TRUNC_TARGET
static int taylor_order(double const theta)
	{
	double term = theta;
	int order = 0;
	while(term > TRUNC_TARGET)
		{
		order++;
		term *= theta / (double) (order + 1);
		}
	return order;
	}


// Taylor scaling and squaring with a fixed order (for comparison with the adaptive order of the library function)
static inline void exp_taylor_ss_fixed(SuN *restrict A, SuN *restrict X, double const theta, int const order)
	{
	SuN tmp;
	double norm = 0.0;
	for(int i = 0; i < NN; i++) norm += creal(X->comp[i]) * creal(X->comp[i]) + cimag(X->comp[i]) * cimag(X->comp[i]);
	norm = sqrt(norm);
	int s = 0;
	double scale = 1.0;
	while(norm > theta)
		{
		norm *= 0.5;
		scale *= 0.5;
		s++;
		}
	for(int i = 0; i < NN; i++) X->comp[i] *= scale;
	double inv = 1.0 / (double) order;
	for(int i = 0; i < NN; i++) A->comp[i] = X->comp[i] * inv;
	for(int i = 0; i < NCOLOR; i++) A->comp[m(i, i)] += 1.0;
	for(int k = order - 1; k >= 1; k--)
		{
		times_SuN(&tmp, X, A);
		inv = 1.0 / (double) k;
		for(int i = 0; i < NN; i++) A->comp[i] = tmp.comp[i] * inv;
		for(int i = 0; i < NCOLOR; i++) A->comp[m(i, i)] += 1.0;
		}
	for(int k = 0; k < s; k++)
		{
		square_SuN(&tmp, A);
		equal_SuN(A, &tmp);
		}
	}


typedef enum {M_OLD, M_TAEXP, M_SS, M_SSA, M_CH} Method_Kind;

typedef struct Method
	{
	char name[64];
	Method_Kind kind;
	double theta;
	int order;
	} Method;


static inline void apply_method(Method const *const met, SuN *restrict E, SuN const *const restrict X)
	{
	SuN Y;

	switch(met->kind)
		{
		case M_OLD:
			exp_taylor5_unitarize(E, X);
			break;
		case M_TAEXP:
			equal_SuN(E, X);
			taexp_SuN(E);
			break;
		case M_SS:
			equal_SuN(&Y, X);
			exp_taylor_ss_fixed(E, &Y, met->theta, met->order);
			break;
		case M_SSA:
			equal_SuN(&Y, X);
			exp_taylor_scaling_squaring_SuN(E, &Y, met->theta, TRUNC_TARGET);
			break;
		case M_CH:
			#if NCOLOR == 3
			equal_SuN(&Y, X);
			exp_cayley_hamilton_SuN(E, &Y);
			#endif
			break;
		}
	}


// reference in long double: Taylor polynomial of order REF_ORDER of X / 2^s, squared s times
typedef long double complex ldc;

static void ref_times(ldc *restrict A, ldc const *const B, ldc const *const C)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			ldc sum = 0.0L;
			for(int k = 0; k < NCOLOR; k++) sum += B[m(i, k)] * C[m(k, j)];
			A[m(i, j)] = sum;
			}
		}
	}


static void ref_exp(ldc *restrict E, SuN const *const X)
	{
	ldc Xs[NN], tmp[NN];
	long double norm = 0.0L;
	for(int i = 0; i < NN; i++)
		{
		Xs[i] = (ldc) X->comp[i];
		norm += creall(Xs[i]) * creall(Xs[i]) + cimagl(Xs[i]) * cimagl(Xs[i]);
		}
	norm = sqrtl(norm);
	int s = 0;
	while(norm > REF_THETA)
		{
		norm *= 0.5L;
		s++;
		}
	for(int i = 0; i < NN; i++) Xs[i] = ldexpl(creall(Xs[i]), -s) + ldexpl(cimagl(Xs[i]), -s) * I;

	for(int i = 0; i < NN; i++) E[i] = Xs[i] / (long double) REF_ORDER;
	for(int i = 0; i < NCOLOR; i++) E[m(i, i)] += 1.0L;
	for(int k = REF_ORDER - 1; k >= 1; k--)
		{
		ref_times(tmp, Xs, E);
		for(int i = 0; i < NN; i++) E[i] = tmp[i] / (long double) k;
		for(int i = 0; i < NCOLOR; i++) E[m(i, i)] += 1.0L;
		}
	for(int k = 0; k < s; k++)
		{
		ref_times(tmp, E, E);
		for(int i = 0; i < NN; i++) E[i] = tmp[i];
		}
	}


#ifdef HAVE_QUAD_REFERENCE
// the same algorithm in __float128 (real and imaginary parts; only + - * / are needed)
__extension__ typedef __float128 quad;
typedef struct {quad re, im;} qc;

static void quad_times(qc *restrict A, qc const *const B, qc const *const C)
	{
	for(int i = 0; i < NCOLOR; i++)
		{
		for(int j = 0; j < NCOLOR; j++)
			{
			quad re = 0, im = 0;
			for(int k = 0; k < NCOLOR; k++)
				{
				qc const b = B[m(i, k)], c = C[m(k, j)];
				re += b.re * c.re - b.im * c.im;
				im += b.re * c.im + b.im * c.re;
				}
			A[m(i, j)].re = re;
			A[m(i, j)].im = im;
			}
		}
	}


// returns the maximum relative difference (Frobenius) between the long double reference and the quad one
static double quad_check(SuN const *const X, ldc const *const E_ld)
	{
	qc Xs[NN], E[NN], tmp[NN];
	long double norm = 0.0L;
	for(int i = 0; i < NN; i++)
		{
		norm += (long double) (creal(X->comp[i]) * creal(X->comp[i]) + cimag(X->comp[i]) * cimag(X->comp[i]));
		}
	norm = sqrtl(norm);
	int s = 0;
	quad scale = 1;
	while(norm > REF_THETA)
		{
		norm *= 0.5L;
		scale *= 0.5;
		s++;
		}
	for(int i = 0; i < NN; i++)
		{
		Xs[i].re = (quad) creal(X->comp[i]) * scale;
		Xs[i].im = (quad) cimag(X->comp[i]) * scale;
		}
	int const order = 2 * REF_ORDER;
	for(int i = 0; i < NN; i++)
		{
		E[i].re = Xs[i].re / order;
		E[i].im = Xs[i].im / order;
		}
	for(int i = 0; i < NCOLOR; i++) E[m(i, i)].re += 1;
	for(int k = order - 1; k >= 1; k--)
		{
		quad_times(tmp, Xs, E);
		for(int i = 0; i < NN; i++)
			{
			E[i].re = tmp[i].re / k;
			E[i].im = tmp[i].im / k;
			}
		for(int i = 0; i < NCOLOR; i++) E[m(i, i)].re += 1;
		}
	for(int k = 0; k < s; k++)
		{
		quad_times(tmp, E, E);
		for(int i = 0; i < NN; i++) E[i] = tmp[i];
		}
	quad diff = 0, ref = 0;
	for(int i = 0; i < NN; i++)
		{
		quad const dre = (quad) creall(E_ld[i]) - E[i].re;
		quad const dim = (quad) cimagl(E_ld[i]) - E[i].im;
		diff += dre * dre + dim * dim;
		ref += E[i].re * E[i].re + E[i].im * E[i].im;
		}
	return sqrt((double) (diff / ref));
	}
#endif


// test sets
typedef enum {S_LOG, S_UNIFORM, S_DEGENERATE} Set_Kind;

typedef struct Test_Set
	{
	char name[64];
	char descr[128];
	Set_Kind kind;
	double lo, hi;
	} Test_Set;


// X = i H with H hermitian traceless, gaussian components, rescaled to Frobenius norm "norm"
static void rand_ta_with_norm(SuN *X, double const norm)
	{
	SuN H;
	rand_algebra_gauss_matrix_SuN(&H, rng_host());
	double n2 = 0.0;
	for(int i = 0; i < NN; i++) n2 += creal(H.comp[i]) * creal(H.comp[i]) + cimag(H.comp[i]) * cimag(H.comp[i]);
	double const f = norm / sqrt(n2);
	for(int i = 0; i < NN; i++) X->comp[i] = H.comp[i] * f * I;
	}


// X = U i diag(lambda) U^dag with lambda = a * sign * (1, ..., 1, -(N-1)) + O(1e-8 a) perturbations, made traceless
static void rand_ta_degenerate(SuN *X, double const a)
	{
	SuN U, D, T;
	double lambda[NCOLOR];
	double const sign = (casuale(rng_host()) < 0.5) ? 1.0 : -1.0;
	double mean = 0.0;
	for(int i = 0; i < NCOLOR; i++)
		{
		lambda[i] = a * sign * ((i < NCOLOR - 1) ? 1.0 : -(double) (NCOLOR - 1)) + 1.0e-8 * a * gauss1(rng_host());
		mean += lambda[i];
		}
	mean /= (double) NCOLOR;
	zero_SuN(&D);
	for(int i = 0; i < NCOLOR; i++) D.comp[m(i, i)] = (lambda[i] - mean) * I;
	rand_matrix_SuN(&U, rng_host());
	times_SuN(&T, &U, &D);
	times_dag2_SuN(X, &T, &U);
	}


static void generate_set(SuN *X, long const num, Test_Set const *const set)
	{
	for(long n = 0; n < num; n++)
		{
		double const r = casuale(rng_host());
		switch(set->kind)
			{
			case S_LOG:
				rand_ta_with_norm(&X[n], pow(10.0, set->lo + (set->hi - set->lo) * r));
				break;
			case S_UNIFORM:
				rand_ta_with_norm(&X[n], set->lo + (set->hi - set->lo) * r);
				break;
			case S_DEGENERATE:
				rand_ta_degenerate(&X[n], pow(10.0, set->lo + (set->hi - set->lo) * r));
				break;
			}
		}
	}


typedef struct Stats
	{
	double rel_max, rel_mean, unit_max, unit_mean, det_max, det_mean, ns;
	} Stats;


static int cmp_double(void const *a, void const *b);


// Taylor polynomial of order 5 without unitarization (the first half of the old method, for the scan)
static inline void exp_taylor5_raw(SuN *restrict A, SuN const *const restrict X)
	{
	SuN tmp;
	for(int i = 0; i < NN; i++) A->comp[i] = X->comp[i] * 0.2;
	for(int i = 0; i < NCOLOR; i++) A->comp[m(i, i)] += 1.0;
	for(int k = 4; k >= 1; k--)
		{
		times_SuN(&tmp, A, X);
		double const inv = 1.0 / (double) k;
		for(int i = 0; i < NN; i++) A->comp[i] = tmp.comp[i] * inv;
		for(int i = 0; i < NCOLOR; i++) A->comp[m(i, i)] += 1.0;
		}
	}


// spectral norm ||X||_2 (largest |eigenvalue| of the antihermitian X) by power iteration on X^dag X
static double spectral_norm(SuN const *const X)
	{
	double complex v[NCOLOR], w[NCOLOR], u[NCOLOR];
	for(int i = 0; i < NCOLOR; i++) v[i] = 1.0 + 0.1 * (double) i + 0.01 * (double) (i * i) * I;
	double lambda = 0.0;
	for(int it = 0; it < 500; it++)
		{
		for(int i = 0; i < NCOLOR; i++)
			{
			u[i] = 0.0;
			for(int k = 0; k < NCOLOR; k++) u[i] += X->comp[m(i, k)] * v[k];
			}
		for(int i = 0; i < NCOLOR; i++)
			{
			w[i] = 0.0;
			for(int k = 0; k < NCOLOR; k++) w[i] += conj(X->comp[m(k, i)]) * u[k];
			}
		double n = 0.0;
		for(int i = 0; i < NCOLOR; i++) n += creal(w[i] * conj(w[i]));
		n = sqrt(n);
		if(n == 0.0) return 0.0;
		lambda = n; // ||X^dag X v|| with ||v|| = 1 -> largest eigenvalue of X^dag X
		for(int i = 0; i < NCOLOR; i++) v[i] = w[i] / n;
		}
	return sqrt(lambda);
	}


#define SCAN_LO -6.0   // log10 ||X|| of the first bin
#define SCAN_HI 1.0    // log10 ||X|| of the end of the last bin
#define SCAN_NB 56     // bins of 0.125 decades
#define SCAN_NM 3      // methods of the scan: old, taylor5 raw, library

typedef struct Scan_Bin
	{
	long count;
	double rel_max[SCAN_NM], rel_sum[SCAN_NM], unit_max[SCAN_NM], det_max[SCAN_NM];
	} Scan_Bin;


static void scan_add(Scan_Bin *bins, double const x, double const *rel, double const *unit, double const *det)
	{
	if(x <= 0.0) return;
	int const b = (int) floor((log10(x) - SCAN_LO) / ((SCAN_HI - SCAN_LO) / SCAN_NB));
	if(b < 0 || b >= SCAN_NB) return;
	bins[b].count++;
	for(int j = 0; j < SCAN_NM; j++)
		{
		if(rel[j] > bins[b].rel_max[j]) bins[b].rel_max[j] = rel[j];
		if(unit[j] > bins[b].unit_max[j]) bins[b].unit_max[j] = unit[j];
		if(det[j] > bins[b].det_max[j]) bins[b].det_max[j] = det[j];
		bins[b].rel_sum[j] += rel[j];
		}
	}


// accuracy of E against the reference
static void accuracy(SuN const *const E, ldc const *const E_ref, double *rel, double *unit, double *det)
	{
	long double diff = 0.0L, ref = 0.0L;
	for(int i = 0; i < NN; i++)
		{
		ldc const d = (ldc) E->comp[i] - E_ref[i];
		diff += creall(d) * creall(d) + cimagl(d) * cimagl(d);
		ref += creall(E_ref[i]) * creall(E_ref[i]) + cimagl(E_ref[i]) * cimagl(E_ref[i]);
		}
	*rel = (double) sqrtl(diff / ref);
	SuN P, Ec;
	equal_SuN(&Ec, E); // the operands of times_dag2_SuN must be distinct
	times_dag2_SuN(&P, E, &Ec);
	for(int i = 0; i < NCOLOR; i++) P.comp[m(i, i)] -= 1.0;
	*unit = norm_SuN(&P);
	*det = cabs(det_SuN(E) - 1.0);
	}


// Scan for the plots of docs/sun_exponential.md: maximum and mean errors in bins of ||X||_F and of ||X||_2 for the old
// method, its Taylor polynomial alone and the library exponential, generic and degenerate spectra
// (<prefix>_errors_N<N>.csv), and time per exponential for the old and the library method on two sets
// (<prefix>_timing_N<N>.csv).
static void scan_main(char const *const prefix, long const num)
	{
	char const *const method_names[SCAN_NM] = {"old", "taylor5_raw", "library"};
	char const *const spectrum_names[2] = {"generic", "degenerate"};
	char fname[512];

	sprintf(fname, "%s_errors_N%d.csv", prefix, NCOLOR);
	FILE *fp = fopen(fname, "w");
	REQUIRE(fp != NULL, "cannot open %s", fname);
	fprintf(fp, "N,spectrum,axis,method,log10_lo,log10_hi,count,rel_max,rel_mean,unit_max,det_max\n");
	for(int sp = 0; sp < 2; sp++)
		{
		Scan_Bin bins_f[SCAN_NB], bins_s[SCAN_NB];
		memset(bins_f, 0, sizeof(bins_f));
		memset(bins_s, 0, sizeof(bins_s));
		for(long n = 0; n < num; n++)
			{
			SuN X, E;
			ldc E_ref[NN];
			double rel[SCAN_NM], unit[SCAN_NM], det[SCAN_NM];
			double const target = pow(10.0, SCAN_LO + (SCAN_HI - SCAN_LO) * casuale(rng_host()));
			if(sp == 0)
				{
				rand_ta_with_norm(&X, target);
				}
			else
				{
				rand_ta_degenerate(&X, target / sqrt((double) (NCOLOR * (NCOLOR - 1)))); // ||X||_F ~ target
				}
			double const fro = norm_SuN(&X);
			double const spec = spectral_norm(&X);
			ref_exp(E_ref, &X);
			for(int j = 0; j < SCAN_NM; j++)
				{
				if(j == 0) exp_taylor5_unitarize(&E, &X);
				if(j == 1) exp_taylor5_raw(&E, &X);
				if(j == 2)
					{
					equal_SuN(&E, &X);
					taexp_SuN(&E);
					}
				accuracy(&E, E_ref, &rel[j], &unit[j], &det[j]);
				}
			scan_add(bins_f, fro, rel, unit, det);
			scan_add(bins_s, spec, rel, unit, det);
			}
		for(int ax = 0; ax < 2; ax++)
			{
			Scan_Bin const *const bins = (ax == 0) ? bins_f : bins_s;
			for(int b = 0; b < SCAN_NB; b++)
				{
				if(bins[b].count == 0) continue;
				double const lo = SCAN_LO + (SCAN_HI - SCAN_LO) * (double) b / SCAN_NB;
				double const hi = SCAN_LO + (SCAN_HI - SCAN_LO) * (double) (b + 1) / SCAN_NB;
				for(int j = 0; j < SCAN_NM; j++)
					{
					fprintf(fp, "%d,%s,%s,%s,%.4f,%.4f,%ld,%.4e,%.4e,%.4e,%.4e\n", NCOLOR, spectrum_names[sp],
					        (ax == 0) ? "fro" : "spec", method_names[j], lo, hi, bins[b].count, bins[b].rel_max[j],
					        bins[b].rel_sum[j] / (double) bins[b].count, bins[b].unit_max[j], bins[b].det_max[j]);
					}
				}
			}
		}
	fclose(fp);
	printf("written %s\n", fname);

	// timing: old and library method, flow-like and large sets (median of NUM_REPEAT passes after a warm-up)
	Test_Set const tsets[] = {
		{"flow-like", "", S_LOG, -4.0, -0.8239},
		{"large", "", S_UNIFORM, 1.0, 4.0},
	};
	Method const tmet[] = {
		{"old", M_OLD, 0.0, 5},
		{"library", M_TAEXP, 0.0, 0},
	};
	long const nt = (num < 20000) ? num : 20000;
	SuN *X, *E;
	allocate_array_GAUGE_GROUP(&X, nt, __FILE__, __LINE__);
	allocate_array_GAUGE_GROUP(&E, nt, __FILE__, __LINE__);
	sprintf(fname, "%s_timing_N%d.csv", prefix, NCOLOR);
	fp = fopen(fname, "w");
	REQUIRE(fp != NULL, "cannot open %s", fname);
	fprintf(fp, "N,set,method,matrices,ns_median,ns_min\n");
	for(int k = 0; k < 2; k++)
		{
		generate_set(X, nt, &tsets[k]);
		for(int j = 0; j < 2; j++)
			{
			double t[NUM_REPEAT];
			for(long n = 0; n < nt; n++) apply_method(&tmet[j], &E[n], &X[n]);
			for(int rep = 0; rep < NUM_REPEAT; rep++)
				{
				double const t0 = get_wtime();
				for(long n = 0; n < nt; n++) apply_method(&tmet[j], &E[n], &X[n]);
				t[rep] = get_wtime() - t0;
				}
			qsort(t, NUM_REPEAT, sizeof(double), cmp_double);
			fprintf(fp, "%d,%s,%s,%ld,%.1f,%.1f\n", NCOLOR, tsets[k].name, tmet[j].name, nt,
			        1.0e9 * t[NUM_REPEAT / 2] / (double) nt, 1.0e9 * t[0] / (double) nt);
			fflush(fp);
			}
		}
	fclose(fp);
	free(E);
	free(X);
	printf("written %s\n", fname);
	}


static int cmp_double(void const *a, void const *b)
	{
	double const x = *(double const *) a, y = *(double const *) b;
	return (x > y) - (x < y);
	}


static void run_method(Method const *const met, SuN const *const X, ldc const *const E_ref, SuN *E, long const num,
                       Stats *const st)
	{
	// warm-up and timing (median over NUM_REPEAT passes)
	double t[NUM_REPEAT];
	double sink = 0.0;
	long const nw = (num < NUM_WARMUP) ? num : NUM_WARMUP;
	for(long n = 0; n < nw; n++) apply_method(met, &E[n], &X[n]);
	for(int rep = 0; rep < NUM_REPEAT; rep++)
		{
		double const t0 = get_wtime();
		for(long n = 0; n < num; n++) apply_method(met, &E[n], &X[n]);
		t[rep] = get_wtime() - t0;
		sink += creal(E[num - 1].comp[0]);
		}
	qsort(t, NUM_REPEAT, sizeof(double), cmp_double);
	st->ns = 1.0e9 * t[NUM_REPEAT / 2] / (double) num;
	if(sink == 12345.678) printf(" ");

	// accuracy
	st->rel_max = st->rel_mean = st->unit_max = st->unit_mean = st->det_max = st->det_mean = 0.0;
	for(long n = 0; n < num; n++)
		{
		long double diff = 0.0L, ref = 0.0L;
		for(int i = 0; i < NN; i++)
			{
			ldc const d = (ldc) E[n].comp[i] - E_ref[n * NN + i];
			diff += creall(d) * creall(d) + cimagl(d) * cimagl(d);
			ref += creall(E_ref[n * NN + i]) * creall(E_ref[n * NN + i]) + cimagl(E_ref[n * NN + i]) * cimagl(E_ref[n * NN + i]);
			}
		double const rel = (double) sqrtl(diff / ref);

		SuN P, Ec;
		equal_SuN(&Ec, &E[n]); // the operands of times_dag2_SuN must be distinct
		times_dag2_SuN(&P, &E[n], &Ec);
		for(int i = 0; i < NCOLOR; i++) P.comp[m(i, i)] -= 1.0;
		double const unit = norm_SuN(&P);
		double const det = cabs(det_SuN(&E[n]) - 1.0);

		if(rel > st->rel_max) st->rel_max = rel;
		if(unit > st->unit_max) st->unit_max = unit;
		if(det > st->det_max) st->det_max = det;
		st->rel_mean += rel;
		st->unit_mean += unit;
		st->det_mean += det;
		}
	st->rel_mean /= (double) num;
	st->unit_mean /= (double) num;
	st->det_mean /= (double) num;
	}


static void real_main(long const num, unsigned int const seed)
	{
	Test_Set const sets[] = {
		{"tiny", "||X||_F log-uniform in [1e-8, 1e-3]", S_LOG, -8.0, -3.0},
		{"flow-like", "||X||_F log-uniform in [1e-4, 0.15] (range of the flows with agf_delta 1e-5, gfstep 0.01)", S_LOG, -4.0, -0.8239},
		{"flow", "||X||_F log-uniform in [1e-3, 1]", S_LOG, -3.0, 0.0},
		{"large", "||X||_F uniform in [1, 4]", S_UNIFORM, 1.0, 4.0},
		{"degenerate", "N-1 degenerate eigenvalues (+1e-8 noise), scale log-uniform in [1e-3, 1]", S_DEGENERATE, -3.0, 0.0},
	};
	int const num_sets = (int) (sizeof(sets) / sizeof(sets[0]));

	double const thetas[] = {0.0625, 0.125, 0.25, 0.5, 1.0};
	int const num_thetas = (int) (sizeof(thetas) / sizeof(thetas[0]));

	Method methods[16];
	int num_methods = 0;
	methods[num_methods] = (Method) {"old: taylor5+unitarize", M_OLD, 0.0, 5};
	num_methods++;
	#if NCOLOR == 3
	methods[num_methods] = (Method) {"cayley-hamilton", M_CH, 0.0, 0};
	num_methods++;
	#endif
	for(int k = 0; k < num_thetas; k++)
		{
		methods[num_methods].kind = M_SS;
		methods[num_methods].theta = thetas[k];
		methods[num_methods].order = taylor_order(thetas[k]);
		sprintf(methods[num_methods].name, "taylor-ss th=%g m=%d", thetas[k], methods[num_methods].order);
		num_methods++;
		}
	for(int k = 0; k < 3; k++)
		{
		methods[num_methods].kind = M_SSA;
		methods[num_methods].theta = thetas[k];
		methods[num_methods].order = taylor_order(thetas[k]);
		sprintf(methods[num_methods].name, "taylor-ss th=%g m<=%d adapt", thetas[k], methods[num_methods].order);
		num_methods++;
		}
	#if NCOLOR == 3
	methods[num_methods] = (Method) {"taexp (library) = c-h", M_TAEXP, 0.0, 0};
	#else
	methods[num_methods] = (Method) {"", M_TAEXP, TAEXP_THETA, taylor_order(TAEXP_THETA)};
	sprintf(methods[num_methods].name, "taexp (library) = ss %g adapt", TAEXP_THETA);
	#endif
	num_methods++;

	printf("N = %d, %ld matrices per set, seed %u\n", NCOLOR, num, seed);
	printf("Taylor scaling and squaring (ss): s = smallest integer >= 0 with n = ||X||_F / 2^s <= theta; fixed order m =\n");
	printf("smallest with theta^(m+1)/(m+1)! <= 2^-53, adaptive order (adapt) = smallest with n^(m+1)/(m+1)! <= 2^-53;\n");
	printf("library: theta = %g, adaptive order (at most %d)\n", TAEXP_THETA, taylor_order(TAEXP_THETA));
	printf("rel = ||E - E_ref||_F / ||E_ref||_F, unit = ||E E^dag - 1||_F, det = |det E - 1|; ns = median of %d timed passes "
	       "(one thread, after a warm-up pass); ok = all maxima <= %.0e\n", NUM_REPEAT, TOLERANCE);
	#ifdef HAVE_QUAD_REFERENCE
	printf("reference: long double (%d-bit mantissa) Taylor, theta = 1/32, order %d, checked against __float128 (order %d)\n",
	       (int) LDBL_MANT_DIG, REF_ORDER, 2 * REF_ORDER);
	#else
	printf("reference: long double Taylor, theta = 1/32, order %d (no __float128 check with this compiler)\n", REF_ORDER);
	#endif

	SuN *X, *E;
	allocate_array_GAUGE_GROUP(&X, num, __FILE__, __LINE__);
	allocate_array_GAUGE_GROUP(&E, num, __FILE__, __LINE__);
	ldc *E_ref = (ldc *) malloc((size_t) num * NN * sizeof(ldc));
	REQUIRE(E_ref != NULL, "allocation of the reference failed");

	int all_ok_taexp = 1;
	for(int k = 0; k < num_sets; k++)
		{
		generate_set(X, num, &sets[k]);
		for(long n = 0; n < num; n++) ref_exp(&E_ref[n * NN], &X[n]);

		printf("\nset %s: %s\n", sets[k].name, sets[k].descr);
		#ifdef HAVE_QUAD_REFERENCE
		long const num_quad = (num < 500) ? num : 500;
		double quad_max = 0.0;
		for(long n = 0; n < num_quad; n++)
			{
			double const q = quad_check(&X[n], &E_ref[n * NN]);
			if(q > quad_max) quad_max = q;
			}
		printf("reference check: max rel |E_ref(long double) - E_ref(quad)| = %.2e on %ld matrices\n", quad_max, num_quad);
		#endif
		printf("%-30s %9s %9s %9s %9s %9s %9s %8s %3s\n", "method", "rel max", "rel mean", "unit max", "unit mean", "det max",
		       "det mean", "ns/exp", "ok");
		for(int j = 0; j < num_methods; j++)
			{
			Stats st;
			run_method(&methods[j], X, E_ref, E, num, &st);
			int const ok = (st.rel_max <= TOLERANCE && st.unit_max <= TOLERANCE && st.det_max <= TOLERANCE);
			if(methods[j].kind == M_TAEXP && !ok) all_ok_taexp = 0;
			printf("%-30s %9.2e %9.2e %9.2e %9.2e %9.2e %9.2e %8.1f %3s\n", methods[j].name, st.rel_max, st.rel_mean,
			       st.unit_max, st.unit_mean, st.det_max, st.det_mean, st.ns, ok ? "yes" : "NO");
			fflush(stdout);
			}
		}

	free(E_ref);
	free(E);
	free(X);

	REQUIRE(all_ok_taexp == 1, "TEST FAILED: the library exponential does not meet %.0e", TOLERANCE);
	printf("\nTEST PASSED: the library exponential meets %.0e on all sets\n", TOLERANCE);
	}


int main(int argc, char **argv)
	{
	long num = 100000;
	unsigned int const seed = 20261129;

	// scan mode (plots of docs/sun_exponential.md): debug_exponential --scan <output prefix> [samples per spectrum]
	if(argc > 2 && strcmp(argv[1], "--scan") == 0)
		{
		long ns = 40000;
		if(argc > 3)
			{
			char *end;
			ns = strtol(argv[3], &end, 10);
			REQUIRE(*end == '\0' && ns > 0, "usage: %s --scan <prefix> [samples per spectrum]", argv[0]);
			}
		initrand(seed);
		scan_main(argv[2], ns);
		return EXIT_SUCCESS;
		}

	if(argc > 1)
		{
		char *end;
		num = strtol(argv[1], &end, 10);
		REQUIRE(*end == '\0' && num > 0, "usage: %s [matrices per set (default 100000)] | --scan <prefix> [samples]", argv[0]);
		}

	initrand(seed);
	real_main(num, seed);

	return EXIT_SUCCESS;
	}

#else

int main(void)
	{
	printf("debug_exponential: nothing to test for N = %d (exponentials of SU(N) with N >= 3 only)\n", NCOLOR);
	return EXIT_SUCCESS;
	}

#endif

#endif
