#ifndef DEBUG_LINK_LAYOUT_C
#define DEBUG_LINK_LAYOUT_C

#include "../include/macro.h"

#include <complex.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../include/gauge_conf.h"
#include "../include/gauge_group.h"
#include "../include/gparam.h"
#include "../include/link_layout.h"
#include "../include/memalign.h"
#include "../include/random.h"

// Test of the blocked storage of links and boundary factors (include/link_layout.h), on the host, for the LINK_BLOCK
// of the build:
// - every element of every link and of Z has its own slot in the storage, inside the allocated size, and the slots
//   not used are exactly the padding slots;
// - link_slot_to_si is the inverse of link_slot;
// - the thread order of the flow and clover kernels (flow_order_*) visits every site and link exactly once;
// - load_link / store_link / copy_link move the right elements;
// - the operations with links of a lattice as operands (suffixes l/f) give bitwise the result of the operation on
//   local matrices.

static int n_fail = 0;
static int n_test = 0;


static void check(int const ok, char const *const what)
	{
	n_test++;
	if(!ok) n_fail++;
	printf("  %-64s %s\n", what, ok ? "OK" : "FAILED");
	}


// sizes of the test lattices (odd sides and volumes whose half is not a multiple of the block included)
#define N_SIZES 6
static int const test_sizes[N_SIZES][4] = {{4, 4, 4, 4}, {6, 6, 6, 10}, {5, 4, 4, 6}, {3, 5, 7, 9}, {16, 8, 8, 16}, {2, 2, 2, 2}};


static void set_sizes(GParam *param, int const *const sizes)
	{
	set_defaults(param);
	param->d_volume = 1;
	for(int i = 0; i < STDIM; i++)
		{
		param->d_size[i] = sizes[i];
		param->d_volume *= sizes[i];
		}
	param->d_n_planes = STDIM * (STDIM - 1);
	init_link_storage_constants(param);
	}


static void test_offsets(GParam const *const param)
	{
	char what[STD_STRING_LENGTH];
	long const n_lat = lattice_elems(param);
	long const n_Z = Z_elems(param);
	char *used = (char *) calloc((size_t) (n_lat > n_Z ? n_lat : n_Z), 1);
	REQUIRE(used != NULL, "allocation failed");

	// links
	int ok = 1;
	for(long si = 0; si < param->d_volume; si++)
		for(int d = 0; d < STDIM; d++)
			for(int k = 0; k < GAUGE_NE; k++)
				{
				long const t = link_offset(si, d, param) + (long) k * LINK_BLOCK;
				if(t < 0 || t >= n_lat || used[t]) ok = 0;
				else used[t] = 1;
				}
	// the unused elements are those of the padding slots: t = ((block * STDIM + d) * NE + k) * B + lane
	for(long t = 0; t < n_lat; t++)
		{
		unsigned long const u = (unsigned long) t;
		unsigned long const slot = (u / ((unsigned long) LINK_BLOCK * GAUGE_NE * STDIM)) * LINK_BLOCK + u % LINK_BLOCK;
		int const padding = (link_slot_to_si(slot, param) < 0);
		if(used[t] == padding) ok = 0;
		}
	sprintf(what, "link offsets: one slot per element, padding unused");
	check(ok, what);

	// Z
	memset(used, 0, (size_t) n_Z);
	ok = 1;
	for(long si = 0; si < param->d_volume; si++)
		for(int k = 0; k < Z_NE; k++)
			{
			long const t = z_offset(si, k, param);
			if(t < 0 || t >= n_Z || used[t]) ok = 0;
			else used[t] = 1;
			}
	for(long t = 0; t < n_Z; t++)
		{
		unsigned long const u = (unsigned long) t;
		unsigned long const slot = (u / ((unsigned long) LINK_BLOCK * Z_NE)) * LINK_BLOCK + u % LINK_BLOCK;
		if(used[t] == (link_slot_to_si(slot, param) < 0)) ok = 0;
		}
	check(ok, "Z offsets: one slot per element, padding unused");

	// inverse of the slot map, number of padding slots
	ok = 1;
	for(long si = 0; si < param->d_volume; si++)
		if(link_slot_to_si(link_slot(si, param), param) != si) ok = 0;
	long n_pad = 0;
	for(long s = 0; s < param->d_link_slots; s++)
		if(link_slot_to_si((unsigned long) s, param) < 0) n_pad++;
	if(n_pad != param->d_link_slots - param->d_volume) ok = 0;
	if(param->d_link_slots % LINK_BLOCK != 0) ok = 0;
	#if LINK_BLOCK > 1
	if(link_slot(param->d_link_even, param) % LINK_BLOCK != 0) ok = 0; // the odd sites start a block
	#endif
	check(ok, "slot <-> site, padding count, odd sites at a block start");

	free(used);
	}


// flow order of the flow and clover kernels (flow_order_* of link_layout.h): every site (link) exactly once, tiles of
// the second half at the same position as those of the first one, directions inside the tile
static void test_flow_order(GParam const *const param)
	{
	long const n_sites = flow_order_sites(param);
	char *seen = (char *) calloc((size_t) (STDIM * param->d_volume), 1);
	REQUIRE(seen != NULL, "allocation failed");

	int ok = (n_sites % (2 * FLOW_TILE) == 0 && n_sites >= param->d_volume);
	long n_empty = 0;
	for(long s = 0; s < n_sites; s++)
		{
		long const r = flow_order_site(s, param);
		if(r < 0)
			{
			n_empty++;
			continue;
			}
		if(r >= param->d_volume || seen[r]) ok = 0;
		else seen[r] = 1;
		// tile 2g + 1 holds the sites of the second half at the position of tile 2g
		long const t = s / FLOW_TILE, k = s % FLOW_TILE;
		long const expect = (t % 2 == 0) ? (t / 2) * FLOW_TILE + k : param->d_link_even + (t / 2) * FLOW_TILE + k;
		if(r != expect) ok = 0;
		}
	if(n_empty != n_sites - param->d_volume) ok = 0;
	check(ok, "flow order of the sites: every site once, paired tiles");

	memset(seen, 0, (size_t) (STDIM * param->d_volume));
	ok = 1;
	for(long s = 0; s < STDIM * n_sites; s++)
		{
		long const r = flow_order_link_site(s, param);
		int const d = flow_order_link_dir(s);
		if(r < 0) continue;
		if(r >= param->d_volume || d < 0 || d >= STDIM || seen[r * STDIM + d]) ok = 0;
		else seen[r * STDIM + d] = 1;
		// same site sequence as the site loop inside every direction of a tile
		long const tile = s / (STDIM * FLOW_TILE), k = s % FLOW_TILE;
		if(r != flow_order_site(tile * FLOW_TILE + k, param) || d != (int) ((s / FLOW_TILE) % STDIM)) ok = 0;
		}
	for(long t = 0; t < STDIM * param->d_volume; t++)
		if(!seen[t]) ok = 0;
	check(ok, "flow order of the links: every link once, directions in the tile");

	free(seen);
	}


static void random_lattice(GAUGE_ELEM *lat, GParam const *const param)
	{
	for(long si = 0; si < param->d_volume; si++)
		for(int d = 0; d < STDIM; d++)
			{
			GAUGE_GROUP A;
			rand_matrix(&A, rng_host());
			store_link(LINK(lat, si, d, param), &A);
			}
	}


static int same_matrix(GAUGE_GROUP const *const A, GAUGE_GROUP const *const B)
	{
	return memcmp(A, B, GAUGE_NE * sizeof(GAUGE_ELEM)) == 0;
	}


static int same_link(GAUGE_ELEM const *const L1, GAUGE_ELEM const *const L2)
	{
	GAUGE_GROUP A, B;
	load_link(&A, L1);
	load_link(&B, L2);
	return same_matrix(&A, &B);
	}


static void test_operations(GParam const *const param)
	{
	GAUGE_ELEM *lat, *lat2;
	allocate_lattice(&lat, param, __FILE__, __LINE__);
	allocate_lattice(&lat2, param, __FILE__, __LINE__);
	random_lattice(lat, param);

	// load / store / copy
	int ok = 1;
	for(long si = 0; si < param->d_volume; si++)
		for(int d = 0; d < STDIM; d++)
			{
			GAUGE_GROUP A;
			load_link(&A, LINK(lat, si, d, param));
			store_link(LINK(lat2, si, d, param), &A);
			GAUGE_ELEM const *L = LINK(lat, si, d, param);
			for(int k = 0; k < GAUGE_NE; k++)
				if(memcmp(&(((GAUGE_ELEM const *) &A)[k]), &(L[(long) k * LINK_BLOCK]), sizeof(GAUGE_ELEM)) != 0) ok = 0;
			}
	ok = ok && (memcmp(lat, lat2, (size_t) lattice_elems(param) * sizeof(GAUGE_ELEM)) == 0);
	check(ok, "load_link / store_link");

	random_lattice(lat2, param);
	for(long si = 0; si < param->d_volume; si++)
		for(int d = 0; d < STDIM; d++)
			copy_link(LINK(lat2, si, d, param), LINK(lat, si, d, param));
	check(memcmp(lat, lat2, (size_t) lattice_elems(param) * sizeof(GAUGE_ELEM)) == 0, "copy_link");

	// operations with lattice operands against the same operations on local copies, on random links
	int ok_op[20];
	for(int n = 0; n < 20; n++) ok_op[n] = 1;
	double complex const z = 0.3 - 0.7 * I;
	for(int rep = 0; rep < 64; rep++)
		{
		long const s1 = (long) (casuale(rng_host()) * (double) param->d_volume);
		long const s2 = (long) (casuale(rng_host()) * (double) param->d_volume);
		int const d1 = (int) (casuale(rng_host()) * STDIM);
		int const d2 = (int) (casuale(rng_host()) * STDIM);
		GAUGE_ELEM *const F1 = LINK(lat, s1, d1, param);
		GAUGE_ELEM *const F2 = LINK(lat, s2, d2, param);
		GAUGE_GROUP f1, f2, X, A, B;
		load_link(&f1, F1);
		load_link(&f2, F2);
		rand_matrix(&X, rng_host());

		times_dag2_lff(&A, F1, F2);
		times_dag2(&B, &f1, &f2);
		ok_op[0] &= same_matrix(&A, &B);
		times_dag12_lff(&A, F1, F2);
		times_dag12(&B, &f1, &f2);
		ok_op[1] &= same_matrix(&A, &B);
		equal(&A, &X);
		equal(&B, &X);
		plus_equal_times_dag2_complex_llf(&A, &f2, F1, z);
		plus_equal_times_dag2_complex(&B, &f2, &f1, z);
		ok_op[2] &= same_matrix(&A, &B);
		plus_equal_times_complex_llf(&A, &f2, F1, z);
		plus_equal_times_complex(&B, &f2, &f1, z);
		ok_op[3] &= same_matrix(&A, &B);
		times_equal_lf(&A, F2);
		times_equal(&B, &f2);
		ok_op[4] &= same_matrix(&A, &B);
		times_equal_dag_lf(&A, F1);
		times_equal_dag(&B, &f1);
		ok_op[5] &= same_matrix(&A, &B);
		equal_dag_lf(&A, F1);
		equal_dag(&B, &f1);
		ok_op[6] &= same_matrix(&A, &B);
		times_lfl(&A, F1, &X);
		times(&B, &f1, &X);
		ok_op[7] &= same_matrix(&A, &B);
		times_llf(&A, &X, F2);
		times(&B, &X, &f2);
		ok_op[8] &= same_matrix(&A, &B);
		times_dag1_llf(&A, &X, F2);
		times_dag1(&B, &X, &f2);
		ok_op[9] &= same_matrix(&A, &B);
		equal(&A, &X);
		equal(&B, &X);
		minus_equal_lf(&A, F1);
		minus_equal(&B, &f1);
		ok_op[10] &= same_matrix(&A, &B);
		minus_equal_times_real_lf(&A, F2, 0.37);
		minus_equal_times_real(&B, &f2, 0.37);
		ok_op[11] &= same_matrix(&A, &B);
		ok_op[12] &= (norm_f(F1) == norm(&f1));

		// operations writing a link of the lattice: on lat2 = lat, against local operation and store on lat
		equal_lattice(lat2, lat, param);
		GAUGE_ELEM *const G1 = LINK(lat2, s1, d1, param);
		GAUGE_ELEM *const G2 = LINK(lat2, s2, d2, param);
		times_fll(G1, &X, &f2);
		times(&A, &X, &f2);
		store_link(F1, &A);
		ok_op[13] &= same_link(F1, G1);
		if(s1 != s2 || d1 != d2) // operations with two links of the lattice: different links (restrict)
			{
			times_flf(G1, &X, G2);
			load_link(&f2, F2);
			times(&A, &X, &f2);
			store_link(F1, &A);
			ok_op[14] &= same_link(F1, G1);
			minus_equal_ff(G1, G2);
			load_link(&A, F1);
			minus_equal(&A, &f2);
			store_link(F1, &A);
			ok_op[15] &= same_link(F1, G1);
			}
		unitarize_f(G1);
		load_link(&A, F1);
		unitarize(&A);
		store_link(F1, &A);
		ok_op[16] &= same_link(F1, G1);
		cool_fl(G2, &X);
		load_link(&A, F2);
		cool(&A, &X);
		store_link(F2, &A);
		ok_op[17] &= same_link(F2, G2);

		GParam p = *param;
		p.d_beta = 5.9;
		rng_t const saved = *rng_host();
		single_heatbath_fl(G1, &X, &p, rng_host());
		*rng_host() = saved;
		load_link(&A, F1);
		single_heatbath(&A, &X, &p, rng_host());
		store_link(F1, &A);
		ok_op[18] &= same_link(F1, G1);
		rng_t const saved2 = *rng_host();
		single_overrelaxation_fl(G2, &X, rng_host());
		*rng_host() = saved2;
		load_link(&A, F2);
		single_overrelaxation(&A, &X, rng_host());
		store_link(F2, &A);
		ok_op[19] &= same_link(F2, G2);
		}
	char const *const names[20] = {"times_dag2_lff", "times_dag12_lff", "plus_equal_times_dag2_complex_llf",
	                               "plus_equal_times_complex_llf", "times_equal_lf", "times_equal_dag_lf", "equal_dag_lf",
	                               "times_lfl", "times_llf", "times_dag1_llf", "minus_equal_lf", "minus_equal_times_real_lf",
	                               "norm_f", "times_fll", "times_flf", "minus_equal_ff", "unitarize_f", "cool_fl",
	                               "single_heatbath_fl", "single_overrelaxation_fl"};
	char what[STD_STRING_LENGTH];
	for(int n = 0; n < 20; n++)
		{
		sprintf(what, "%s (bitwise = local operation)", names[n]);
		check(ok_op[n], what);
		}

	free(lat);
	free(lat2);
	}


int main(void)
	{
	initrand(12345);

	printf("Test of the storage of links and boundary factors: LINK_BLOCK = %d, NCOLOR = %d, STDIM = %d\n",
	       LINK_BLOCK, NCOLOR, STDIM);
	int const n_sizes = (STDIM == 4) ? N_SIZES : 4;
	for(int n = 0; n < n_sizes; n++)
		{
		GParam param;
		set_sizes(&param, test_sizes[n]);
		printf("\nsizes");
		for(int i = 0; i < STDIM; i++) printf(" %d", param.d_size[i]);
		printf(": volume %ld, even sites %ld, padding %ld, slots %ld\n", param.d_volume, param.d_link_even, param.d_link_pad,
		       param.d_link_slots);
		test_offsets(&param);
		test_flow_order(&param);
		test_operations(&param);
		}

	if(n_fail == 0)
		printf("\nALL %d TESTS PASSED\n", n_test);
	else
		printf("\n%d OF %d TESTS FAILED\n", n_fail, n_test);
	return (n_fail == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
	}

#endif
