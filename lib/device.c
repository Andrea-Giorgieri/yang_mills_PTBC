#ifndef DEVICE_C
#define DEVICE_C

#include "../include/macro.h"
#include "../include/device.h"

#include <complex.h>
#include <stdio.h>
#ifdef OPENACC_MODE
#include <openacc.h>
#endif

#include "../include/gauge_group.h"
#include "../include/geometry.h"
#include "../include/gparam.h"
#include "../include/link_layout.h"
#include "../include/random.h"

Device_Utils g_dev; // devices used in this run


// estimated memory of an array [n1][n2] allocated with allocate_array_*_2d: block + table of pointers
static size_t bytes_2d(long const n1, long const n2, size_t const elem_size)
	{
	return (size_t) n1 * (size_t) n2 * elem_size + (size_t) n1 * sizeof(void *);
	}


size_t bytes_per_replica(GParam const *const param)
	{
	size_t bytes = 0;

	size_t const lattice = (size_t) lattice_elems(param) * sizeof(GAUGE_ELEM);
	bytes += 2 * lattice;                                            // lattice, lattice_copy
	bytes += 2 * (size_t) Z_elems(param) * sizeof(double complex);  // Z, Z_copy
	#ifdef MULTICANONICAL_MODE
	bytes += 2 * lattice;  // lattice_cold, lattice_copy_cold
	#endif
	#if defined(THETA_MODE) || defined(RNG_PHILOX_MODE)
	long const V = param->d_volume;
	#endif
	#ifdef THETA_MODE
	bytes += bytes_2d(V * STDIM, STDIM, sizeof(GAUGE_GROUP)) + (size_t) V * sizeof(void *);  // clover_array
	#endif
	#ifdef RNG_PHILOX_MODE
	bytes += (size_t) V * sizeof(rng_t);  // rng_site
	#endif

	return bytes;
	}


size_t bytes_shared(GParam const *const param)
	{
	long const V = param->d_volume;
	size_t bytes = 0;

	// geometry
	bytes += (size_t) V * sizeof(long);                   // d_sip_to_si
	bytes += 2 * bytes_2d(V, STDIM, sizeof(long));        // d_nnp, d_nnm
	bytes += bytes_2d(STDIM, V, sizeof(int));             // d_mucomp
	bytes += bytes_2d(STDIM, V, sizeof(long));            // d_muorth
	bytes += (size_t) STDIM * (size_t) V * sizeof(long);  // d_mutimespace (block)
	bytes += (size_t) V * sizeof(int);                    // d_defect_mask

	// sites of the rectangles (same borders as init_rect_utils)
	long rect_sites = rect_volume(1, 0, param);            // swap_rect
	for(int i = 0; i < param->d_N_hierarc_levels; i++)
		{
		int const L_R = param->d_L_rect[i];
		rect_sites += rect_volume(L_R, 1, param); // update_rect
		#ifdef THETA_MODE
		rect_sites += rect_volume(L_R + 2, 0, param); // clover_rect
		#endif
		#ifdef MULTICANONICAL_MODE
		int const cool = (param->d_topo_cooling == 1) ? param->d_topo_coolsteps : 0;
		rect_sites += rect_volume(L_R + 2 + 4 * cool, 0, param); // topcharge_rect
		if(param->d_topo_cooling == 1)
			for(int j = 0; j < param->d_topo_coolsteps; j++)
				rect_sites += rect_volume(L_R + 2 + 8 * param->d_topo_coolsteps - 4 * (j + 1), 1, param); // cooling_rect
		#endif
		}
	bytes += (size_t) rect_sites * sizeof(long);

	#ifdef MULTICANONICAL_MODE
	bytes += bytes_2d(param->d_N_replica_pt, param->d_n_grid, sizeof(double)); // topological potential d_grid
	#endif

	// auxiliary lattices for smoothing measurements, one set per device (the physical replica can be on any device)
	if(param->d_agf_num_meas > 0 || param->d_gf_num_meas > 0 || param->d_coolrepeat > 0)
		bytes += 4 * (size_t) lattice_elems(param) * sizeof(GAUGE_ELEM);

	// buffers of the densities, slices and charge_prime, one set per device (only those allocated by init_meas_utils)
	bytes += (size_t) (meas_energy_dens_needed(param) + meas_charge_dens_needed(param)) * (size_t) V * sizeof(double);
	bytes += (size_t) meas_sums_size(param) * sizeof(double);
	bytes += 2 * (size_t) meas_poly_density_size(param) * sizeof(double);
	bytes += (size_t) param->d_multipolyakov_order * sizeof(int); // d_multipolyakov_dirs

	return bytes;
	}


size_t bytes_meas_snapshot(GParam const *const param)
	{
	if(!meas_snapshot_needed(param)) return 0;

	size_t const lattice = (size_t) lattice_elems(param) * sizeof(GAUGE_ELEM);
	size_t bytes = 2 * lattice;                                // lattice, lattice_copy
	bytes += (size_t) Z_elems(param) * sizeof(double complex); // Z
	#ifdef THETA_MODE
	long const V = param->d_volume;
	if(param->d_action_meas == 1)
		bytes += bytes_2d(V * STDIM, STDIM, sizeof(GAUGE_GROUP)) + (size_t) V * sizeof(void *); // clover_array
	#endif
	#ifdef MULTICANONICAL_MODE
	bytes += 4 * lattice; // own auxiliary lattices (the update uses those of the device for its charge)
	#endif
	return bytes;
	}


int assign_devices(Device_Utils *const dev, int const n_replica, int const n_available, size_t const *const free_mem,
                   size_t const per_replica, size_t const shared, size_t const meas_extra, int const num_forced)
	{
	dev->n_used = 0;
	dev->n_conf = 0;
	dev->on_host = 0; // real devices by default, set by init_device_utils for the run
	dev->n_available = (n_available < MAX_DEVICES) ? n_available : MAX_DEVICES;
	dev->bytes_per_replica = per_replica;
	dev->bytes_shared = shared;
	dev->bytes_meas = meas_extra;

	if(num_forced < 0 || num_forced > dev->n_available || num_forced > n_replica) return 2;

	// maximum number of replicas that fit in each device, as a measurement device (with the snapshot) or not
	long max_slots[MAX_DEVICES], max_slots_meas[MAX_DEVICES];
	for(int d = 0; d < dev->n_available; d++)
		{
		double const usable = DEVICE_MEMORY_FRACTION * (double) free_mem[d] - (double) DEVICE_MEMORY_OVERHEAD - (double) shared;
		double const usable_meas = usable - (double) meas_extra;
		max_slots[d] = (usable > 0.0) ? (long) (usable / (double) per_replica) : 0;
		max_slots_meas[d] = (usable_meas > 0.0) ? (long) (usable_meas / (double) per_replica) : 0;
		}

	// smallest number of devices (or the forced one) such that the balanced distribution fits
	int const n_min = (num_forced > 0) ? num_forced : 1;
	int const n_max = (num_forced > 0) ? num_forced : dev->n_available;
	for(int n = n_min; n <= n_max && n <= n_replica; n++)
		{
		int fits = 1;
		for(int d = 0; d < n; d++)
			{
			// the remainder of n_replica / n is assigned to the first devices until it is exhausted; the last device
			// (measurement device, device_meas) also holds the snapshot
			long const slots = n_replica / n + ((d < n_replica % n) ? 1 : 0);
			if(slots > ((d == n - 1) ? max_slots_meas[d] : max_slots[d])) fits = 0;
			}
		if(fits)
			{
			dev->n_used = n;
			dev->n_conf = n_replica;
			int first = 0;
			for(int d = 0; d < n; d++)
				{
				dev->id[d] = d;
				dev->first[d] = first;
				dev->n_slots[d] = n_replica / n + ((d < n_replica % n) ? 1 : 0);
				first += dev->n_slots[d];
				}
			return 0;
			}
		}
	return 1;
	}


void init_device_utils(GParam const *const param, int const n_conf)
	{
	size_t free_mem[MAX_DEVICES];
	int n_available = 0;

	int on_host = 1;

	#ifdef OPENACC_MODE
	n_available = acc_get_num_devices(acc_device_nvidia);
	if(n_available > 0)
		{
		on_host = 0;
		if(n_available > MAX_DEVICES) n_available = MAX_DEVICES;
		for(int d = 0; d < n_available; d++)
			free_mem[d] = acc_get_property(d, acc_device_nvidia, acc_property_free_memory);
		}
	else
		{
		// no NVIDIA GPU: only valid if the code was compiled for the host (-acc=multicore)
		acc_device_t const type = acc_get_device_type();
		REQUIRE(type != acc_device_nvidia, "no NVIDIA GPU available (compile with -acc=multicore to run on the CPU)");
		}
	#endif

	if(on_host)
		{
		// CPU: memory is not limited by the devices, num_gpus > 1 only simulates the splitting
		n_available = MAX_DEVICES;
		for(int d = 0; d < n_available; d++)
			free_mem[d] = (size_t) -1;
		}


	size_t const per_replica = bytes_per_replica(param);
	size_t const shared = bytes_shared(param);
	size_t const meas_extra = bytes_meas_snapshot(param);
	int const err = assign_devices(&g_dev, n_conf, n_available, free_mem, per_replica, shared, meas_extra, param->d_num_gpus);
	g_dev.on_host = on_host;
	REQUIRE(err != 2, "invalid num_gpus = %d: must be in [0, %d] and not larger than the number of configurations %d",
	        param->d_num_gpus, (n_available < MAX_DEVICES) ? n_available : MAX_DEVICES, n_conf);
	REQUIRE(err != 1, "the %d configurations (%.3f GB each, plus %.3f GB per device and %.3f GB on the measurement device) "
	        "do not fit in the memory of %d device(s)",
	        n_conf, (double) per_replica / 1e9, (double) shared / 1e9, (double) meas_extra / 1e9, n_available);
	}


void print_device_utils(FILE *fp, Device_Utils const *const dev)
	{
	if(!dev->on_host)
		fprintf(fp, "Devices (GPUs) used: %d of %d available\n", dev->n_used, dev->n_available);
	else
		#ifdef OPENACC_MODE
		fprintf(fp, "Devices (simulated on CPU, OpenACC multicore) used: %d\n", dev->n_used);
		#else
		fprintf(fp, "Devices (simulated on CPU) used: %d\n", dev->n_used);
		#endif
	fprintf(fp, "estimated memory per replica: %.3f GB, per device (shared data): %.3f GB\n",
	        (double) dev->bytes_per_replica / 1e9, (double) dev->bytes_shared / 1e9);
	if(dev->bytes_meas > 0)
		fprintf(fp, "snapshot of the measurements on device %d: %.3f GB\n", dev->id[dev->n_used - 1], (double) dev->bytes_meas / 1e9);
	for(int d = 0; d < dev->n_used; d++)
		{
		fprintf(fp, "  device %d: slots %d - %d (%d replicas)\n",
		        dev->id[d], dev->first[d], dev->first[d] + dev->n_slots[d] - 1, dev->n_slots[d]);
		}
	fprintf(fp, "\n");
	}

#endif
