#ifndef MEAS_SNAPSHOT_H
#define MEAS_SNAPSHOT_H

#include "macro.h"

#include "gauge_conf.h"
#include "geometry.h"
#include "gparam.h"

// Measurements of the physical replica on a snapshot.
//
// With meas_async 1 and some smoothing (meas_snapshot_needed), the physical replica is copied, at every measurement,
// into a snapshot on the measurement device (device_meas(), the last used device), and the measurements run on the
// snapshot: the smoothing (gradient flow, cooling) changes the snapshot, not the slot of the replica. Otherwise the
// measurements run on the configuration of the replica, as before.
//
// The snapshot holds lattice, lattice_copy, Z (and clover_array with theta and action_meas); with multicanonical on the
// devices it also has its own auxiliary lattices (the multicanonical update uses those of the device for its charge).

// allocate the snapshot if meas_snapshot_needed(param) (after init_device_data)
void init_meas_snapshot(GParam const *const param);

// release the snapshot (before free_device_data)
void free_meas_snapshot(GParam const *const param);

// measurements of the configuration GC of the physical replica (perform_measures_localobs), on the snapshot if it is
// used; GC is not changed in either case
void measure_physical_replica(Gauge_Conf *GC, Geometry const *const geo, GParam const *const param, Meas_Utils *meas_aux);

#endif
