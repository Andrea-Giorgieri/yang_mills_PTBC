#ifndef MEAS_SNAPSHOT_C
#define MEAS_SNAPSHOT_C

#include "../include/macro.h"
#include "../include/meas_snapshot.h"

#include <stdlib.h>
#include <string.h>

#include "../include/device.h"
#include "../include/device_data.h"
#include "../include/memalign.h"

static Gauge_Conf s_snap;     // snapshot of the physical replica
static Meas_Utils s_snap_aux; // its own auxiliary lattices (multicanonical on the devices)
static int s_active = 0;      // 1 if the snapshot is used
static int s_has_aux = 0;     // 1 if s_snap_aux is allocated


void init_meas_snapshot(GParam const *const param)
	{
	s_active = meas_snapshot_needed(param);
	s_has_aux = 0;
	if(!s_active) return;

	memset(&s_snap, 0, sizeof(Gauge_Conf)); // pointers not used by the measurements: NULL (rng_site, cold lattices, ...)
	s_snap.device = device_meas();
	allocate_lattice_with_copy(&s_snap, param);
	allocate_Z(&(s_snap.Z), param, __FILE__, __LINE__);
	#ifdef THETA_MODE
	if(param->d_action_meas == 1) allocate_clover_array(&s_snap, param); // compute_clovers in action()
	#endif

	// shuffle state of the random-order cooling, as for the configurations (init_gauge_conf)
	for(int i = 0; i < STDIM; i++) s_snap.stdim_shuffle[i] = i;
	s_snap.parity_shuffle[0][0] = 0;
	s_snap.parity_shuffle[0][1] = param->d_n_even;
	s_snap.parity_shuffle[1][0] = param->d_n_even;
	s_snap.parity_shuffle[1][1] = param->d_even_volume;

	// own auxiliary lattices of the flow: needed only when the multicanonical update uses those of the devices (on the
	// host the measurements use the lattices of meas_aux)
	#if defined(OPENACC_MODE) && defined(MULTICANONICAL_MODE)
	memset(&s_snap_aux, 0, sizeof(Meas_Utils));
	for(int k = 0; k < 4; k++) allocate_lattice(&(s_snap_aux.lattice_aux[k]), param, __FILE__, __LINE__);
	s_has_aux = 1;
	#endif

	enter_snapshot_data(&s_snap, s_has_aux ? &s_snap_aux : NULL, param);
	}


void free_meas_snapshot(GParam const *const param)
	{
	if(!s_active) return;

	exit_snapshot_data(&s_snap, s_has_aux ? &s_snap_aux : NULL, param);
	if(s_has_aux)
		for(int k = 0; k < 4; k++) free(s_snap_aux.lattice_aux[k]);
	free(s_snap.lattice);
	free(s_snap.lattice_copy);
	free(s_snap.Z);
	#ifdef THETA_MODE
	if(s_snap.clover_array != NULL) free_array_GAUGE_GROUP_3d(s_snap.clover_array);
	#endif
	s_active = 0;
	s_has_aux = 0;
	}


void measure_physical_replica(Gauge_Conf *GC, Geometry const *const geo, GParam const *const param, Meas_Utils *meas_aux)
	{
	if(!s_active)
		{
		perform_measures_localobs(GC, geo, param, meas_aux);
		return;
		}
	copy_to_snapshot(&s_snap, GC, param);
	perform_measures_localobs(&s_snap, geo, param, meas_aux);
	}

#endif
