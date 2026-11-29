#ifndef FUNCTION_POINTERS_H
#define FUNCTION_POINTERS_H

#include "macro.h"

#include <complex.h>
#include <stdio.h>

#include "gparam.h"
#include "u1.h"
#include "u1_upd.h"
#include "su2.h"
#include "su2_upd.h"
#include "sun.h"
#include "sun_upd.h"


// select GAUGE_GROUP and function implementations according to NCOLOR:
// GAUGE_IMPL(func) becomes func_U1, func_Su2 or func_SuN depending on NCOLOR
// GAUGE_ELEM is the type of the elements of a matrix (the member comp of GAUGE_GROUP) and GAUGE_NE their number
#if NCOLOR == 1
#define GAUGE_GROUP U1
#define GAUGE_IMPL_SUFFIX _U1
typedef double complex GAUGE_ELEM;
#define GAUGE_NE 1
#elif NCOLOR == 2
#define GAUGE_GROUP Su2
#define GAUGE_IMPL_SUFFIX _Su2
typedef double GAUGE_ELEM;
#define GAUGE_NE 4
#else
#define GAUGE_GROUP SuN
#define GAUGE_IMPL_SUFFIX _SuN
typedef double complex GAUGE_ELEM;
#define GAUGE_NE (NCOLOR * NCOLOR)
#endif

#define GAUGE_PASTE_IMPL(name, suffix) name##suffix
#define GAUGE_PASTE(name, suffix) GAUGE_PASTE_IMPL(name, suffix)
#define GAUGE_IMPL(name) GAUGE_PASTE(name, GAUGE_IMPL_SUFFIX)
#define GAUGE_IMPL_S(name) GAUGE_PASTE(GAUGE_IMPL(name), _s)


// basic operations

ACC_ROUTINE_SEQ
static inline void one(GAUGE_GROUP *A)
	{
	GAUGE_IMPL(one)(A);
	}

ACC_ROUTINE_SEQ
static inline void zero(GAUGE_GROUP *A)
	{
	GAUGE_IMPL(zero)(A);
	}

ACC_ROUTINE_SEQ
static inline void equal(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(equal)(A, B);
	}

ACC_ROUTINE_SEQ
static inline void equal_dag(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(equal_dag)(A, B);
	}


// additions and subtractions

ACC_ROUTINE_SEQ
static inline void plus_equal(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(plus_equal)(A, B);
	}

ACC_ROUTINE_SEQ
static inline void plus_equal_dag(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(plus_equal_dag)(A, B);
	}

ACC_ROUTINE_SEQ
static inline void minus_equal(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(minus_equal)(A, B);
	}

ACC_ROUTINE_SEQ
static inline void minus_equal_times_real(GAUGE_GROUP *A, GAUGE_GROUP const *const B, double const r)
	{
	GAUGE_IMPL(minus_equal_times_real)(A, B, r);
	}

ACC_ROUTINE_SEQ
static inline void minus_equal_dag(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(minus_equal_dag)(A, B);
	}


// multiplications

ACC_ROUTINE_SEQ
static inline void times_equal_real(GAUGE_GROUP *A,	double const r)
	{
	GAUGE_IMPL(times_equal_real)(A, r);
	}

ACC_ROUTINE_SEQ
static inline void times_equal_complex(GAUGE_GROUP *A, double complex const r)
	{
	GAUGE_IMPL(times_equal_complex)(A, r);
	}

ACC_ROUTINE_SEQ
static inline void times_equal(GAUGE_GROUP *A, GAUGE_GROUP const *const B)
	{
	GAUGE_IMPL(times_equal)(A, B);
	}

ACC_ROUTINE_SEQ
static inline void times_equal_dag(GAUGE_GROUP *A, GAUGE_GROUP const *B)
	{
	GAUGE_IMPL(times_equal_dag)(A, B);
	}

ACC_ROUTINE_SEQ
static inline void times(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(times)(A, B, C);
	}

ACC_ROUTINE_SEQ
static inline void times_dag1(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(times_dag1)(A, B, C);
	}

ACC_ROUTINE_SEQ
static inline void times_dag2(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(times_dag2)(A, B, C);
	}

ACC_ROUTINE_SEQ
static inline void times_dag12(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(times_dag12)(A, B, C);
	}

ACC_ROUTINE_SEQ
static inline void plus_equal_times_dag2_complex(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C,
                                                 double complex const r)
	{
	GAUGE_IMPL(plus_equal_times_dag2_complex)(A, B, C, r);
	}

ACC_ROUTINE_SEQ
static inline void plus_equal_times_complex(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C,
                                            double complex const r)
	{
	GAUGE_IMPL(plus_equal_times_complex)(A, B, C, r);
	}


// linear combinations

ACC_ROUTINE_SEQ
static inline void lin_comb(GAUGE_GROUP *A, double const b,	GAUGE_GROUP const *const B,	double const c,	GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(lin_comb)(A, b, B, c, C);
	}

ACC_ROUTINE_SEQ
static inline void lin_comb_dag1(GAUGE_GROUP *A, double const b, GAUGE_GROUP const *const B, double const c, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(lin_comb_dag1)(A, b, B, c, C);
	}

ACC_ROUTINE_SEQ
static inline void lin_comb_dag2(GAUGE_GROUP *A, double const b, GAUGE_GROUP const *const B, double const c, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(lin_comb_dag2)(A, b, B, c, C);
	}

ACC_ROUTINE_SEQ
static inline void lin_comb_dag12(GAUGE_GROUP *A, double const b, GAUGE_GROUP const *const B, double const c, GAUGE_GROUP const *const C)
	{
	GAUGE_IMPL(lin_comb_dag12)(A, b, B, c, C);
	}


// random generation

ACC_ROUTINE_SEQ
static inline void rand_matrix(GAUGE_GROUP *A, rng_t *rng)
	{
	GAUGE_IMPL(rand_matrix)(A, rng);
	}


// norms and traces

ACC_ROUTINE_SEQ
static inline double norm(GAUGE_GROUP const *const A)
	{
	return GAUGE_IMPL(norm)(A);
	}

ACC_ROUTINE_SEQ
static inline double relative_dist(GAUGE_GROUP const *const A, GAUGE_GROUP const *const B)
	{
	return GAUGE_IMPL(relative_dist)(A, B);
	}

ACC_ROUTINE_SEQ
static inline double retr(GAUGE_GROUP const *const A)
	{
	return GAUGE_IMPL(retr)(A);
	}

ACC_ROUTINE_SEQ
static inline double imtr(GAUGE_GROUP const *const A)
	{
	return GAUGE_IMPL(imtr)(A);
	}


// unitarization and exponentiation

ACC_ROUTINE_SEQ
static inline void unitarize(GAUGE_GROUP *A)
	{
	GAUGE_IMPL(unitarize)(A);
	}

ACC_ROUTINE_SEQ
static inline void ta(GAUGE_GROUP *A)
	{
	GAUGE_IMPL(ta)(A);
	}

ACC_ROUTINE_SEQ
static inline void taexp(GAUGE_GROUP *A)
	{
	GAUGE_IMPL(taexp)(A);
	}


// I/O operations

static inline void print_on_screen(GAUGE_GROUP const *const A)
	{
	GAUGE_IMPL(print_on_screen)(A);
	}

static inline void print_on_file(FILE *fp, GAUGE_GROUP const *const A)
	{
	GAUGE_IMPL(print_on_file)(fp, A);
	}

static inline void print_on_binary_file_bigen(FILE *fp, GAUGE_GROUP const *const A)
	{
	GAUGE_IMPL(print_on_binary_file_bigen)(fp, A);
	}

static inline void read_from_file(FILE *fp, GAUGE_GROUP *A)
	{
	GAUGE_IMPL(read_from_file)(fp, A);
	}

static inline void read_from_binary_file_bigen(FILE *fp, GAUGE_GROUP *A)
	{
	GAUGE_IMPL(read_from_binary_file_bigen)(fp, A);
	}


// Monte Carlo updates and cooling

ACC_ROUTINE_SEQ
static inline void single_heatbath(GAUGE_GROUP *link, GAUGE_GROUP const *const staple, GParam const *const param, rng_t *rng)
	{
	GAUGE_IMPL(single_heatbath)(link, staple, param, rng);
	}

ACC_ROUTINE_SEQ
static inline void single_overrelaxation(GAUGE_GROUP *link, GAUGE_GROUP const *const staple, rng_t *rng)
	{
	GAUGE_IMPL(single_overrelaxation)(link, staple, rng);
	}

ACC_ROUTINE_SEQ
static inline void cool(GAUGE_GROUP *link, GAUGE_GROUP const *const staple)
	{
	GAUGE_IMPL(cool)(link, staple);
	}


// operations with strided operands: element k of the matrix X is X[k * sX] (sX = 1 for a GAUGE_GROUP, LINK_BLOCK for a
// link of a lattice, include/link_layout.h). The functions above with the same name are these with stride 1: the
// same operations in the same order.

ACC_ROUTINE_SEQ
static inline void equal_dag_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb)
	{
	GAUGE_IMPL_S(equal_dag)(A, sa, B, sb);
	}

ACC_ROUTINE_SEQ
static inline void minus_equal_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb)
	{
	GAUGE_IMPL_S(minus_equal)(A, sa, B, sb);
	}

ACC_ROUTINE_SEQ
static inline void minus_equal_times_real_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb, double const r)
	{
	GAUGE_IMPL_S(minus_equal_times_real)(A, sa, B, sb, r);
	}

ACC_ROUTINE_SEQ
static inline void times_equal_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb)
	{
	GAUGE_IMPL_S(times_equal)(A, sa, B, sb);
	}

ACC_ROUTINE_SEQ
static inline void times_equal_dag_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb)
	{
	GAUGE_IMPL_S(times_equal_dag)(A, sa, B, sb);
	}

ACC_ROUTINE_SEQ
static inline void times_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb, GAUGE_ELEM const *C, long const sc)
	{
	GAUGE_IMPL_S(times)(A, sa, B, sb, C, sc);
	}

ACC_ROUTINE_SEQ
static inline void times_dag1_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb, GAUGE_ELEM const *C, long const sc)
	{
	GAUGE_IMPL_S(times_dag1)(A, sa, B, sb, C, sc);
	}

ACC_ROUTINE_SEQ
static inline void times_dag2_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb, GAUGE_ELEM const *C, long const sc)
	{
	GAUGE_IMPL_S(times_dag2)(A, sa, B, sb, C, sc);
	}

ACC_ROUTINE_SEQ
static inline void times_dag12_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb, GAUGE_ELEM const *C, long const sc)
	{
	GAUGE_IMPL_S(times_dag12)(A, sa, B, sb, C, sc);
	}

ACC_ROUTINE_SEQ
static inline void plus_equal_times_dag2_complex_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb,
                                                   GAUGE_ELEM const *C, long const sc, double complex const r)
	{
	GAUGE_IMPL_S(plus_equal_times_dag2_complex)(A, sa, B, sb, C, sc, r);
	}

ACC_ROUTINE_SEQ
static inline void plus_equal_times_complex_s(GAUGE_ELEM *A, long const sa, GAUGE_ELEM const *B, long const sb,
                                              GAUGE_ELEM const *C, long const sc, double complex const r)
	{
	GAUGE_IMPL_S(plus_equal_times_complex)(A, sa, B, sb, C, sc, r);
	}

ACC_ROUTINE_SEQ
static inline double norm_s(GAUGE_ELEM const *A, long const sa)
	{
	return GAUGE_IMPL_S(norm)(A, sa);
	}

#if NCOLOR > 2
// heatbath and overrelaxation of a strided link (only SU(N), N > 2: the U(1) and SU(2) links, of one and four
// elements, are copied to a local matrix by include/link_layout.h)
ACC_ROUTINE_SEQ
static inline void single_heatbath_s(GAUGE_ELEM *link, long const sl, GAUGE_GROUP const *const staple, GParam const *const param, rng_t *rng)
	{
	GAUGE_IMPL_S(single_heatbath)(link, sl, staple, param, rng);
	}

ACC_ROUTINE_SEQ
static inline void single_overrelaxation_s(GAUGE_ELEM *link, long const sl, GAUGE_GROUP const *const staple, rng_t *rng)
	{
	GAUGE_IMPL_S(single_overrelaxation)(link, sl, staple, rng);
	}
#endif


#undef GAUGE_IMPL_S
#undef GAUGE_IMPL
#undef GAUGE_PASTE
#undef GAUGE_PASTE_IMPL
#undef GAUGE_IMPL_SUFFIX

#endif
