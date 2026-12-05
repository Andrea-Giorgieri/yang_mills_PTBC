#ifndef GPARAM_H
#define GPARAM_H

#include "macro.h"

#include <stdio.h>
#include <time.h>

#include "timing.h"


// smoothing methods
typedef enum
	{
	HOT,
	GRADIENT_FLOW,
	COOLING,
	} Smoothing_Type;

// cooling implementations
typedef enum
	{
	LEX_SITE_LEX_DIR,
	LEX_DIR_LEX_SITE,
	LEX_DIR_LEXEO_SITE,
	LEXEO_SITE_LEX_DIR,
	RND_DIR_RNDEO_SITE
	} Cooling_Type;


// multilevel observables
typedef enum
	{
	NONE,
	POLYCORR,
	POLYCORR_LONG,
	TUBE_DISC,
	TUBE_CONN,
	TUBE_CONN_LONG,
	} Multilevel_Obs;


// parameter types
typedef enum
	{
	PARAM_INT,
	PARAM_UINT,
	PARAM_DOUBLE,
	PARAM_STRING,
	PARAM_INT_ARRAY,
	PARAM_DOUBLE_ARRAY,
	} ParamType;


// parameter definition structure
typedef struct ParamDef
	{
	char const *name;
	ParamType type;
	void *ptr;
	int count;
	union
		{
		char const *(*ui)(unsigned int);
		char const *(*integer)(int);
		char const *(*dbl)(double);
		char const *(*string)(char const *);
		} condition;
	} ParamDef;


// structure to hold all parameters
typedef struct GParam
	{
	// lattice dimensions
	int d_size[STDIM];

	// simulation parameters
	double d_beta;              // bare inverse coupling
	double d_h[NCOLOR / 2 + 1]; // parameters for the trace deformation (+1 to avoid errors for NCOLOR=1, never used)
	double d_theta;             // theta term

	// parallel tempering parameters
	int d_defect_dir;              // defect boundary
	int d_L_defect[STDIM - 1];     // defect sizes
	int d_N_replica_pt;            // numbers of replica used in parallel tempering
	double *d_pt_bound_cond_coeff; // boundary conditions coefficients
	int d_num_gpus;                // devices used for the replicas: 0 = minimal number, > 0 = this number (on the CPU the splitting is only simulated)

	// twist parameters and open boundary conditions
	int d_k_twist[STDIM * (STDIM - 1) / 2]; // twist parameter for each plane
	int d_obc_dir;                          // direction of obc (-1 if pbc)
	int d_obc_default_pos;                  // default starting position of obc

	// hierarchical update (parallel tempering)
	int d_N_hierarc_levels; // number of hierarchical levels
	int *d_L_rect;          // d_L_rect is a vector of length d_N_hierarc_levels, d_L_rect[i] is the extension of the rectangle at the i-th hierarchical level
	int *d_N_sweep_rect;    // d_N_sweep_rect is vector of length d_N_hierarch_levels, d_N_sweep_rect[i] is the number of sweep of the rectangle at the i-th hierarchical level

	// simulation details
	int d_sample;
	int d_thermal;
	int d_overrelax;
	int d_measevery;

	// random seed and time limit in hours
	unsigned int d_randseed;
	double d_walltime;

	// initialization & saving
	int d_start;
	int d_saveconf_back_every;
	int d_saveconf_analysis_every;

	// for metropolis
	double d_epsilon_metro;

	// for observables to measure
	int d_plaquette_meas;
	int d_clover_energy_meas;
	int d_energy_density_meas;
	int d_charge_meas;
	int d_charge_density_meas;
	int d_polyakov_meas;
	int d_polyakov_powers_meas;
	int d_polyakov_density_meas;
	int d_chi_prime_meas;
	int d_charge_prime_meas;
	int d_action_meas;
	int d_energy_slices_meas;
	int d_charge_slices_meas;
	int d_charge_p_slices_meas;

	int d_multipolyakov_order;
	int *d_multipolyakov_dirs;
	int d_meas_effective_charge;
	int d_meas_async; // 1: measurements with smoothing on a snapshot of the physical replica (meas_snapshot_needed)

	// for cooling in measures
	char d_cooling_type_str[STD_STRING_LENGTH];
	Cooling_Type d_cooling_type;
	int d_coolsteps;
	int d_coolrepeat;

	// for gradient-flow evolution
	double d_gfstep;
	int d_ngfsteps;
	int d_gf_meas_each;
	int d_gf_num_meas;

	// for adaptive-step gradient-flow evolution
	double d_agf_length;
	double d_agf_meas_each;
	double d_agf_step;
	double d_agf_delta;
	double d_agf_time_bin;
	int d_agf_num_meas;

	// for slice-dependent theta term
	char d_theta_profile_file[STD_STRING_LENGTH];
	int d_theta_profile_dir;
	int d_theta_profile_size;
	double *d_theta_profile;

	// for multicanonical potential
	char d_topo_potential_file[STD_STRING_LENGTH];
	double d_grid_step;
	double d_grid_step_coarse;
	double d_grid_max;
	double *d_grid_weight;  // d_grid_weight[a] interpolates V_a(x) between coarse V_0(x) and fine V_{Nr-1}(x) potential
	double **d_grid;        // d_grid[a][x] = V_a(x) is the topo potential for replica a
	int d_topo_cooling;     // cooling strat for topcharge before evaluating V_a: 0 = none, 1 = cooling
	int d_topo_coolsteps;   // cooling steps of the charge before evaluating V_a
	double d_topo_agf_time; // adaptive gradflow time before evaluating V_a. TODO: unused, debug only, remove?
	double d_topo_alpha;    // alpha parameter for alpha-rounding of cooled charge

	// for tuning of multicanonical potential
	int d_topo_tuning_even;            // force V_a(x) to be even during tuning (0 = False, 1 = True)
	int d_topo_tuning_save_every;      // save tuned V_a(x) every this number of steps (0 = Never)
	double d_topo_tuning_thr;          // threshold below which tuning of topo potential is completed
	double d_topo_tuning_stp;          // initial variation of topo potential during tuning
	int d_topo_tuning_weights_every;   // number of proposed swaps between updates of topo potential weights during tuning

	// for multilevel
	char d_ml_obs_str[STD_STRING_LENGTH];
	Multilevel_Obs d_ml_obs;
	int d_multihit;
	int d_ml_step[NLEVELS];
	int d_ml_upd[NLEVELS];
	int d_ml_level0_repeat;
	int d_dist_poly;
	int d_transv_dist;
	int d_plaq_dir[2];
	int d_ml_num_hit;
	int d_ml_num_slices[NLEVELS];

	// output file names
	char d_conf_file[STD_STRING_LENGTH];             // save gauge configuration
	char d_twist_file[STD_STRING_LENGTH];            // save twist configuration
	char d_data_file[STD_STRING_LENGTH];             // print measures of simple observables
	char d_chiprime_file[STD_STRING_LENGTH];         // print chi prime measures
	char d_energy_slices_file[STD_STRING_LENGTH];    // print energy slices measures
	char d_charge_slices_file[STD_STRING_LENGTH];    // print topological charge time correlator measures
	char d_energydensity_file[STD_STRING_LENGTH];    // print energy density measures
	char d_chargedensity_file[STD_STRING_LENGTH];    // print charge density measures
	char d_polyakovdensity_file[STD_STRING_LENGTH];  // print polyakov density measures
	char d_log_file[STD_STRING_LENGTH];              // print program details
	char d_ml_file[STD_STRING_LENGTH];               // save multilevel configuration
	char d_swap_acc_file[STD_STRING_LENGTH];         // print swap Metropolis acceptance
	char d_swap_tracking_file[STD_STRING_LENGTH];    // print swap tracks
	char d_multicanonic_acc_file[STD_STRING_LENGTH]; // print multicanonic Metropolis acceptance

	// derived constants
	int d_max_size;                // max lattice size
	int d_min_size;                // min lattice size
	int d_even_size[STDIM];        // sizes of the largest even sublattice
	long d_volume;                 // total volume
	long d_even_volume;            // total volume of larges even sublattice
	double d_inv_vol;              // 1 / total volume
	long d_space_vol[STDIM];       // volume without given component
	double d_inv_space_vol[STDIM]; // 1 / volume without given component
	long d_volume_defect;          // volume of the defect (only for parallel tempering)
	int d_n_grid;                  // number of grid points for multicanonical potential
	int d_n_planes;                // number of planes (only for twisted boundary conditions)
	long d_n_even;                 // number of even lattice sites in the largest even sublattice
	long d_n_border;               // number of lattice sites outside the largest even sublattice
	long d_link_even;              // number of even sites of the lexicographic eo order (storage of links and Z)
	long d_link_pad;               // padding slots after the even sites (storage of links and Z)
	long d_link_slots;             // number of site slots of the storage of links and Z (multiple of LINK_BLOCK)

	// for debugging and testing
	int d_test_flag;
	} GParam;


// read and write parameters

void set_defaults(GParam *const param);

void remove_white_line_and_comments(FILE *input);

void readinput(char const *const in_file, GParam *const param);

void read_theta_profile(GParam *param);

void write_theta_profile(GParam const *const param, char const *const filename);

void read_topo_potential(GParam *param);

void write_topo_potential(GParam const *const param, char const *const filename);

void init_link_storage_constants(GParam *const param);

void init_derived_constants(GParam *const param);

void edit_params_meas_only(GParam *const param);

void free_gparam(GParam *const param);


// buffers of the measurements (Meas_Utils of gauge_conf.h): these conditions decide their allocation on the host
// (init_meas_utils) and on the devices (init_device_data), their computation (perform_measures_*) and the memory
// estimate of the devices

// 1 if the measurements need the per-site clover energy (energy_density_meas, energy_slices_meas)
int meas_energy_dens_needed(GParam const *const param);

// 1 if the measurements need the per-site topological charge (charge_density_meas, charge_slices_meas,
// charge_p_slices_meas)
int meas_charge_dens_needed(GParam const *const param);

// number of elements of the buffer of the sums of slices (energy/charge slices, charge_p_slices, charge_prime), 0 if
// not needed
long meas_sums_size(GParam const *const param);

// number of elements of each buffer of polyakov_density_meas (max over mu of d_space_vol[mu]), 0 if not needed
long meas_poly_density_size(GParam const *const param);

// 1 if the measurements of the physical replica run on a snapshot (lib/meas_snapshot.c): meas_async 1 and some
// smoothing (adaptive or fixed gradient flow, cooling), without REPLICA_MEAS_MODE; also decides the memory of the
// snapshot in the estimate of the devices
int meas_snapshot_needed(GParam const *const param);

// sites per partial sum of topcharge_prime (one gang of the device per partial sum)
#define PRIME_SUM_CHUNK 128

// number of partial sums of a slice along dir in topcharge_prime
ACC_ROUTINE_SEQ
static inline long prime_chunks(GParam const *const param, int const dir)
	{
	return (param->d_space_vol[dir] + PRIME_SUM_CHUNK - 1) / PRIME_SUM_CHUNK;
	}

// number of partial sums of topcharge_prime (all the directions)
long prime_rows(GParam const *const param);

// print simulation parameters aux
void print_configuration_parameters(FILE *fp);

void print_pt_parameters(FILE *fp, GParam const *const param);

void print_multicanonic_parameters(FILE *fp, GParam const *const param);

void print_multicanonic_tuning_parameters(FILE *fp, GParam const *const param);

void print_simul_parameters(FILE *fp, GParam const *const param);

void print_smoothing_parameters(FILE *fp, GParam const *const param);

void print_multilevel_parameters(FILE *fp, GParam const *const param);

void print_metro_parameters(FILE *fp, GParam const *const param, double acc);

void print_parameters_local_agf(GParam const *const param, Time_Utils const *const timers);

void print_parameters_local_pt_agf(GParam const *const param, Time_Utils const *const timers);

void print_parameters_debug_agf_vs_gf(GParam const *const param, time_t time_start, time_t time_end, time_t agf_time, time_t dagf_time, time_t gf_time);

void print_parameters_debug_agf_vs_delta(GParam const *const param, time_t time_mc, time_t time_agf0, time_t time_agf1, time_t time_agf2, time_t time_agf3);

void print_parameters_local_pt_multicanonic(GParam const *const param, Time_Utils const *const timers);

void print_parameters_conf_analysis(GParam *param, Time_Utils const *const timers);

void print_parameters_tracedef(GParam const *const param, Time_Utils const *const timers, double acc);

void print_parameters_polycorr_long(GParam *param, Time_Utils const *const timers);

void print_parameters_multilevel_long(GParam *param, Time_Utils const *const timers);

void print_parameters_multilevel(GParam *param, Time_Utils const *const timers);

void print_parameters_tuning_pt_mc(GParam const *const param, Time_Utils const *const timers, int count);

// print template input aux
void print_template_volume_parameters(FILE *fp);

void print_template_simul_parameters(FILE *fp);

void print_template_pt_parameters(FILE *fp);

void print_template_twist_parameters(FILE *fp);

void print_template_adaptive_gradflow_parameters(FILE *fp);

void print_template_gradflow_parameters(FILE *fp);

void print_template_cooling_parameters(FILE *fp);

void print_template_metro_parameters(FILE *fp);

void print_template_multicanonic_parameters(FILE *fp);

void print_template_multicanonic_tuning_parameters(FILE *fp);

void print_template_multilevel_parameters(FILE *fp);

void print_template_output_parameters(FILE *fp);

void print_program_details(char const *const purpose, char const *const action, char const *const algorithm,
                           char const *const measurements, char const *const program_name,
                           char const *const arguments);

void print_compilation_details(void);

#endif
