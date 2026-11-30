#ifndef LINK_LAYOUT_H
#define LINK_LAYOUT_H

#include "macro.h"

#include <complex.h>

#include "gauge_group.h"
#include "gparam.h"

// Storage of the gauge links and of the boundary factors Z (docs/link_layout.md).
//
// A lattice of links (GC->lattice, lattice_copy, lattice_cold, lattice_copy_cold, the auxiliary lattices of the
// gradient flow) is one flat array of GAUGE_ELEM: GAUGE_NE elements per link (U(1): one complex number, SU(2): four
// reals, SU(N): N*N complex numbers in row-major order). The sites are grouped in blocks of LINK_BLOCK consecutive
// slots; inside a block the slot is the fastest index, then the element, then the direction:
//
//     element k of link (si, d) = lattice[((slot / LINK_BLOCK) * STDIM + d) * GAUGE_NE * LINK_BLOCK
//                                         + k * LINK_BLOCK + slot % LINK_BLOCK]
//
// with slot = si for the even sites of the lexicographic eo order (si < d_link_even) and si + d_link_pad for the odd
// ones, so that the odd sites start a new block. LINK_BLOCK = 1 is the array of structures without padding.
// Z has the same structure with Z_NE complex numbers per site and no direction index.
//
// LINK(lattice, si, d, param) is the address of element 0 of link (si, d): the elements of a link are LINK_BLOCK
// apart. The kernels operate on the links in place with the operations at the end of this file (suffixes l/f); the
// other routines copy a link into a local matrix (load_link) and back (store_link).
// GAUGE_ELEM and GAUGE_NE are defined in gauge_group.h.

#define Z_NE (STDIM * (STDIM - 1) + 1) // boundary factors per site (d_n_planes + 1)


// storage slot of site si
ACC_ROUTINE_SEQ
static inline unsigned long link_slot(long const si, GParam const *const param)
	{
	#if LINK_BLOCK == 1
	(void) param;
	return (unsigned long) si;
	#else
	return (unsigned long) (si + ((si >= param->d_link_even) ? param->d_link_pad : 0));
	#endif
	}

// site of storage slot s, or -1 for a padding slot
ACC_ROUTINE_SEQ
static inline long link_slot_to_si(unsigned long const s, GParam const *const param)
	{
	long const ls = (long) s;
	if(ls < param->d_link_even) return ls;
	long const si = ls - param->d_link_pad;
	return (si < param->d_link_even || si >= param->d_volume) ? -1 : si;
	}

// offset of element 0 of link (si, d) in a lattice
ACC_ROUTINE_SEQ
static inline long link_offset(long const si, int const d, GParam const *const param)
	{
	unsigned long const s = link_slot(si, param);
	return (long) (((s / LINK_BLOCK) * STDIM + (unsigned long) d) * (GAUGE_NE * LINK_BLOCK) + s % LINK_BLOCK);
	}

// offset of the boundary factor k of site si in Z
ACC_ROUTINE_SEQ
static inline long z_offset(long const si, int const k, GParam const *const param)
	{
	unsigned long const s = link_slot(si, param);
	return (long) (((s / LINK_BLOCK) * Z_NE + (unsigned long) k) * LINK_BLOCK + s % LINK_BLOCK);
	}

// address of element 0 of link (si, d) of lattice (keeps the constness of lattice)
#define LINK(lattice, si, d, param) ((lattice) + link_offset((si), (d), (param)))

// boundary factor k of site si of Z (an lvalue)
#define ZF(Z, si, k, param) ((Z)[z_offset((si), (k), (param))])

// Thread order of the gradient-flow stages and of the clover measurements (docs/flow_thread_order.md, order v2:32):
// the sites are taken in tiles of FLOW_TILE consecutive sites; tile 2g holds the sites g * FLOW_TILE + k of the first
// half (si < d_link_even, the even sites) and tile 2g + 1 the sites d_link_even + g * FLOW_TILE + k of the second half
// (the odd sites at the same lexicographic position, whose links are the neighbours of the first tile), k = 0 ...
// FLOW_TILE - 1. In a loop over the links the STDIM directions of a tile are visited one after the other, inside the
// tile: iteration s -> tile s / (STDIM * FLOW_TILE), direction (s / FLOW_TILE) % STDIM, k = s % FLOW_TILE. Iterations
// past the end of a half are empty (site -1). The links of a tile and their neighbours are reused from L2 instead of
// being read once per direction and once per parity: on the A100 the flow stage kernels move 72 % fewer DRAM bytes in
// SU(3) and 24 % in SU(5) (measurements in docs/flow_thread_order.md). The arithmetic per link does not depend on the order (the flow
// results are bitwise identical to the plain order dir * V + si); sums over the sites change only by rounding.
#ifndef FLOW_TILE
#define FLOW_TILE 32
#endif
#if FLOW_TILE < 1 || (FLOW_TILE & (FLOW_TILE - 1)) != 0
#error "FLOW_TILE must be a power of 2"
#endif

// iterations of a loop over the sites in the flow order (whole tile pairs; STDIM times as many for the links)
static inline long flow_order_sites(GParam const *const param)
	{
	long const pairs = (param->d_link_even + FLOW_TILE - 1) / FLOW_TILE;
	return 2 * FLOW_TILE * pairs;
	}

// site in position k of tile t, or -1
ACC_ROUTINE_SEQ
static inline long flow_order_tile_site(unsigned long const t, unsigned long const k, GParam const *const param)
	{
	long const idx = (long) ((t >> 1) * FLOW_TILE + k);
	if((t & 1UL) == 0) return (idx < param->d_link_even) ? idx : -1;
	long const si = param->d_link_even + idx;
	return (si < param->d_volume) ? si : -1;
	}

// site of iteration s of a loop over the sites, or -1
ACC_ROUTINE_SEQ
static inline long flow_order_site(long const s, GParam const *const param)
	{
	unsigned long const u = (unsigned long) s;
	return flow_order_tile_site(u / FLOW_TILE, u % FLOW_TILE, param);
	}

// site of iteration s of a loop over the links, or -1
ACC_ROUTINE_SEQ
static inline long flow_order_link_site(long const s, GParam const *const param)
	{
	unsigned long const u = (unsigned long) s;
	return flow_order_tile_site(u / FLOW_TILE / STDIM, u % FLOW_TILE, param);
	}

// direction of iteration s of a loop over the links
ACC_ROUTINE_SEQ
static inline int flow_order_link_dir(long const s)
	{
	return (int) (((unsigned long) s / FLOW_TILE) % STDIM);
	}


// number of elements of a lattice and of Z
static inline long lattice_elems(GParam const *const param)
	{
	return param->d_link_slots * STDIM * GAUGE_NE;
	}

static inline long Z_elems(GParam const *const param)
	{
	return param->d_link_slots * Z_NE;
	}


// local matrix A = link at L
ACC_ROUTINE_SEQ
static inline void load_link(GAUGE_GROUP *A, GAUGE_ELEM const *const L)
	{
	GAUGE_ELEM *a = (GAUGE_ELEM *) A; // the elements are the first member of the structure
	for(int k = 0; k < GAUGE_NE; k++)
		{
		a[k] = L[(long) k * LINK_BLOCK];
		}
	}

// link at L = local matrix A
ACC_ROUTINE_SEQ
static inline void store_link(GAUGE_ELEM *L, GAUGE_GROUP const *const A)
	{
	GAUGE_ELEM const *a = (GAUGE_ELEM const *) A;
	for(int k = 0; k < GAUGE_NE; k++)
		{
		L[(long) k * LINK_BLOCK] = a[k];
		}
	}

// link at L1 = link at L2
ACC_ROUTINE_SEQ
static inline void copy_link(GAUGE_ELEM *L1, GAUGE_ELEM const *const L2)
	{
	for(int k = 0; k < GAUGE_NE; k++)
		{
		L1[(long) k * LINK_BLOCK] = L2[(long) k * LINK_BLOCK];
		}
	}


// Group operations with links of a lattice as operands. The suffix lists the matrix operands in the order of the
// arguments, the result first: l = local matrix (GAUGE_GROUP *), f = link of a lattice (GAUGE_ELEM *, from LINK);
// scalar arguments keep their position and are not listed. Each one is the function without suffix (gauge_group.h)
// with strided operands (stride 1 for the local matrices, LINK_BLOCK for the links): the same operations in the same
// order, with the links read and written in place. unitarize_f and cool_fl (and heatbath and overrelaxation in U(1)
// and SU(2)) copy the link to a local matrix and back.

#define LOC(A) ((GAUGE_ELEM *) (A))             // elements of a local matrix (the member comp is the first one)
#define LOC_C(A) ((GAUGE_ELEM const *) (A))

// A = B * C^dag
ACC_ROUTINE_SEQ
static inline void times_dag2_lff(GAUGE_GROUP *A, GAUGE_ELEM const *const B, GAUGE_ELEM const *const C)
	{
	times_dag2_s(LOC(A), 1, B, LINK_BLOCK, C, LINK_BLOCK);
	}

// A = B^dag * C^dag
ACC_ROUTINE_SEQ
static inline void times_dag12_lff(GAUGE_GROUP *A, GAUGE_ELEM const *const B, GAUGE_ELEM const *const C)
	{
	times_dag12_s(LOC(A), 1, B, LINK_BLOCK, C, LINK_BLOCK);
	}

// A += r * B * C^dag
ACC_ROUTINE_SEQ
static inline void plus_equal_times_dag2_complex_llf(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_ELEM const *const C,
                                                     double complex const r)
	{
	plus_equal_times_dag2_complex_s(LOC(A), 1, LOC_C(B), 1, C, LINK_BLOCK, r);
	}

// A += r * B * C
ACC_ROUTINE_SEQ
static inline void plus_equal_times_complex_llf(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_ELEM const *const C,
                                                double complex const r)
	{
	plus_equal_times_complex_s(LOC(A), 1, LOC_C(B), 1, C, LINK_BLOCK, r);
	}

// A *= B
ACC_ROUTINE_SEQ
static inline void times_equal_lf(GAUGE_GROUP *A, GAUGE_ELEM const *const B)
	{
	times_equal_s(LOC(A), 1, B, LINK_BLOCK);
	}

// A *= B^dag
ACC_ROUTINE_SEQ
static inline void times_equal_dag_lf(GAUGE_GROUP *A, GAUGE_ELEM const *const B)
	{
	times_equal_dag_s(LOC(A), 1, B, LINK_BLOCK);
	}

// A = B^dag
ACC_ROUTINE_SEQ
static inline void equal_dag_lf(GAUGE_GROUP *A, GAUGE_ELEM const *const B)
	{
	equal_dag_s(LOC(A), 1, B, LINK_BLOCK);
	}

// A = B * C
ACC_ROUTINE_SEQ
static inline void times_lfl(GAUGE_GROUP *A, GAUGE_ELEM const *const B, GAUGE_GROUP const *const C)
	{
	times_s(LOC(A), 1, B, LINK_BLOCK, LOC_C(C), 1);
	}

// A = B * C
ACC_ROUTINE_SEQ
static inline void times_llf(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_ELEM const *const C)
	{
	times_s(LOC(A), 1, LOC_C(B), 1, C, LINK_BLOCK);
	}

// A = B^dag * C
ACC_ROUTINE_SEQ
static inline void times_dag1_llf(GAUGE_GROUP *A, GAUGE_GROUP const *const B, GAUGE_ELEM const *const C)
	{
	times_dag1_s(LOC(A), 1, LOC_C(B), 1, C, LINK_BLOCK);
	}

// A = B * C
ACC_ROUTINE_SEQ
static inline void times_fll(GAUGE_ELEM *A, GAUGE_GROUP const *const B, GAUGE_GROUP const *const C)
	{
	times_s(A, LINK_BLOCK, LOC_C(B), 1, LOC_C(C), 1);
	}

// A = B * C
ACC_ROUTINE_SEQ
static inline void times_flf(GAUGE_ELEM *A, GAUGE_GROUP const *const B, GAUGE_ELEM const *const C)
	{
	times_s(A, LINK_BLOCK, LOC_C(B), 1, C, LINK_BLOCK);
	}

// A -= B
ACC_ROUTINE_SEQ
static inline void minus_equal_lf(GAUGE_GROUP *A, GAUGE_ELEM const *const B)
	{
	minus_equal_s(LOC(A), 1, B, LINK_BLOCK);
	}

// A -= r * B
ACC_ROUTINE_SEQ
static inline void minus_equal_times_real_lf(GAUGE_GROUP *A, GAUGE_ELEM const *const B, double const r)
	{
	minus_equal_times_real_s(LOC(A), 1, B, LINK_BLOCK, r);
	}

// A -= B
ACC_ROUTINE_SEQ
static inline void minus_equal_ff(GAUGE_ELEM *A, GAUGE_ELEM const *const B)
	{
	minus_equal_s(A, LINK_BLOCK, B, LINK_BLOCK);
	}

// norm of A
ACC_ROUTINE_SEQ
static inline double norm_f(GAUGE_ELEM const *const A)
	{
	return norm_s(A, LINK_BLOCK);
	}

// unitarize A
ACC_ROUTINE_SEQ
static inline void unitarize_f(GAUGE_ELEM *A)
	{
	GAUGE_GROUP a;
	load_link(&a, A);
	unitarize(&a);
	store_link(A, &a);
	}

// cooling of the link A with the staple
ACC_ROUTINE_SEQ
static inline void cool_fl(GAUGE_ELEM *A, GAUGE_GROUP const *const staple)
	{
	GAUGE_GROUP a;
	load_link(&a, A);
	cool(&a, staple);
	store_link(A, &a);
	}

// heatbath of the link A with the staple
ACC_ROUTINE_SEQ
static inline void single_heatbath_fl(GAUGE_ELEM *A, GAUGE_GROUP const *const staple, GParam const *const param, rng_t *rng)
	{
	#if NCOLOR > 2
	single_heatbath_s(A, LINK_BLOCK, staple, param, rng);
	#else
	GAUGE_GROUP a;
	load_link(&a, A);
	single_heatbath(&a, staple, param, rng);
	store_link(A, &a);
	#endif
	}

// overrelaxation of the link A with the staple
ACC_ROUTINE_SEQ
static inline void single_overrelaxation_fl(GAUGE_ELEM *A, GAUGE_GROUP const *const staple, rng_t *rng)
	{
	#if NCOLOR > 2
	single_overrelaxation_s(A, LINK_BLOCK, staple, rng);
	#else
	GAUGE_GROUP a;
	load_link(&a, A);
	single_overrelaxation(&a, staple, rng);
	store_link(A, &a);
	#endif
	}

#undef LOC
#undef LOC_C
#endif
