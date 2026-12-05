#ifndef DEVICE_DATA_H
#define DEVICE_DATA_H

#include "macro.h"

#include "device.h"
#include "gauge_conf.h"
#include "geometry.h"
#include "gparam.h"

// Data on the devices (OpenACC): every used device holds a copy of the shared data (param, geo, rect_aux, auxiliary
// lattices of the measurements) and the configurations of its own slots GC[first : first + n_slots].
//
// Pointer tables (contiguous arrays of memalign.h) are copied to the device and translated into device pointers,
// then attached to the member of the structure. Never update a whole structure (GC[g], param, geo, ...) or a pointer
// table: host pointers would overwrite the device ones. Only blocks and scalar members are updated, with the
// functions below.
//
// Without OPENACC_MODE the copy functions do nothing; the views, swap_lattice_cold and alloc_double_on_devices act on
// the host only.

// fields of a configuration to be copied between host and device (bit mask)
enum
	{
	GC_LATTICE = 1 << 0, // lattice
	GC_COPY = 1 << 1,    // lattice_copy, Z_copy
	GC_Z = 1 << 2,       // Z
	GC_COLD = 1 << 3,    // lattice_cold, lattice_copy_cold (multicanonical)
	GC_RNG = 1 << 4,     // rng_site (Philox)
	GC_ALL = GC_LATTICE | GC_COPY | GC_Z | GC_COLD | GC_RNG,
	GC_ALL_BUT_RNG = GC_LATTICE | GC_COPY | GC_Z | GC_COLD // the generators are updated only on the device (heatbath)
	};

// Asynchronous queues of the compute regions, one per host thread.
//
// An OpenACC queue number refers to the same queue in every host thread of the process: if two threads launch kernels
// on queue 1 of a GPU, the kernels run one after the other, and acc_wait(1) in one thread also waits for the kernels of
// the other. So each host thread uses its own queue number:
//   QUEUE_DEVICE  main thread: update, swaps, measurements done in sequence with the update
//   QUEUE_MEAS    measurement thread: measurements done while the main thread goes on with the update
// device_queue() returns the queue of the calling thread. Every compute region is launched with async(device_queue()),
// and the library waits only for that queue: acc_wait_all() would also wait for the kernels of the other thread.
#define QUEUE_DEVICE 1
#define QUEUE_MEAS 2

// queue of the calling host thread (QUEUE_DEVICE unless set_device_queue was called by this thread)
int device_queue(void);

// set the queue of the calling host thread
void set_device_queue(int q);

// make d (index in g_dev) the current device
void select_device(int d);

// 1 if the compute regions acting on GC run on the device holding it (OPENACC_MODE, init_device_data called, GC present
// on its device and the host not forced), and that device becomes the current one; 0 if they run on the host.
// The functions written for both use it in the clause if() of their compute regions.
int gc_on_device(Gauge_Conf const *GC);

// if dev (result of gc_on_device), wait for the queue of the calling thread on the current device (results of
// reductions)
void wait_device_queue(int dev);

// wait for the queue of the calling thread on every device in use (e.g. before stopping a timer); nothing without
// OpenACC
void wait_all_devices(void);

// 1: the compute regions of the functions using gc_on_device run on the host (data of the host), 0: default;
// returns the previous value
int force_host_compute(int on);

// element of meas_aux given to init_device_data (its auxiliary lattices are on every device), NULL before
Meas_Utils *device_meas_aux(void);

// auxiliary lattices of the gradient flow of GC on its device: the own ones of the snapshot of the measurements if it
// has them (enter_snapshot_data with snap_aux != NULL), device_meas_aux() otherwise
Meas_Utils *meas_aux_of(Gauge_Conf const *GC);

// wait for all the queues of all the used devices (initialization and end of the run only: it also waits for the
// queues of other host threads)
void wait_devices(void);

// copy the shared data to every used device and the configurations GC[0 : device_num_slots()] to the device of their
// slot (after init_device_utils, the initialization of the configurations and the other initializations);
// meas_aux[0 : n_meas] share the auxiliary lattices of meas_aux[0] (n_meas = num_meas_utils_replica(param) for the array
// of init_meas_utils_replica); rect_aux = NULL for the programs without parallel tempering; configurations with
// rng_site = NULL (never updated) have no generators on the device
void init_device_data(Gauge_Conf *GC, Geometry *geo, GParam *param, Rect_Utils *rect_aux, Meas_Utils *meas_aux, int n_meas);

// release the device copies (before freeing the host data)
void free_device_data(Gauge_Conf *GC, Geometry *geo, GParam *param, Rect_Utils *rect_aux, Meas_Utils *meas_aux, int n_meas);

// copy the fields of a configuration from/to the device holding it
void copy_gauge_conf_to_host(Gauge_Conf *GC, GParam const *param, int fields);
void copy_gauge_conf_to_device(Gauge_Conf *GC, GParam const *param, int fields);

// the same for all the configurations GC[0 : N_replica_pt]
void copy_gauge_conf_replica_to_host(Gauge_Conf *GC, GParam const *param, int fields);

// snapshot of the measurements (lib/meas_snapshot.c): a configuration that is not a slot, on its device snap->device
// (device_meas()); enter_snapshot_data (after init_device_data) allocates on that device its lattice, lattice_copy, Z,
// clover_array (if allocated on the host), its own auxiliary lattices snap_aux (NULL: none, it uses those of the
// device) and its views; exit_snapshot_data (before free_device_data) releases them
void enter_snapshot_data(Gauge_Conf *snap, Meas_Utils *snap_aux, GParam const *param);
void exit_snapshot_data(Gauge_Conf *snap, Meas_Utils *snap_aux, GParam const *param);

// copy the configuration src (a slot) into the snapshot: update_index, replica_index, stored_topcharge, translation,
// lattice and Z, then lattice_copy = lattice (restored after each smoothing); between devices with acc_memcpy_d2d,
// after waiting for the queue of the calling thread on both devices; on the host with memcpy
void copy_to_snapshot(Gauge_Conf *snap, Gauge_Conf const *src, GParam const *param);

// copy replica_index of all the configurations to their devices (after the swaps), in the queue of the calling thread
// without waiting: the kernels that follow in the queue read the new value
void copy_replica_index_to_device(Gauge_Conf *GC, GParam const *param);

// host array of n doubles, also allocated (not copied) on every used device; free_double_on_devices releases both
// (NULL: nothing to do); without OPENACC_MODE only the host array
double *alloc_double_on_devices(long n);
void free_double_on_devices(double *a, long n);

// copy the topological potential d_grid to every used device (after tune_topo_potential)
void copy_topo_grid_to_device(GParam *param);

// exchange lattice_cold and lattice_copy_cold, on the host and on the device holding GC (if present there)
void swap_lattice_cold(Gauge_Conf *GC);

// views: persistent auxiliary Gauge_Conf structs, one per slot and kind, whose lattice and Z point to other fields of the
// configuration of the slot (allocated by init_device_data in every build, on the devices with OPENACC_MODE)
typedef enum
	{
	VIEW_COLD,      // lattice = lattice_cold, Z = Z, lattice_copy = lattice_copy_cold, Z_copy = Z_copy
	VIEW_COPY,      // lattice = lattice_copy, Z = Z_copy
	VIEW_COLD_COPY, // lattice = lattice_copy_cold, Z = Z_copy
	VIEW_FLOW,      // lattice = meas_aux_of(GC)->lattice_aux[0] (on the device of GC), Z = Z (gradient flow)
	VIEW_FLOW_W0,   // lattice = meas_aux_of(GC)->lattice_aux[3] (on the device of GC), Z = Z (adaptive flow, W_0)
	NUM_VIEWS
	} View_Kind;

// view of the given kind of GC (an element of the array given to init_device_data, or the snapshot of the measurements);
// the pointers are assigned on the host and, in the queue of the calling thread, on the device holding GC: call it again
// after swap_lattice_cold
Gauge_Conf *gauge_conf_view(Gauge_Conf const *GC, View_Kind kind);

#endif
