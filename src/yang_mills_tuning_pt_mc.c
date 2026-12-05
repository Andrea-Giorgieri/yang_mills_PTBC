#ifndef YM_TUNING_PT_MC_C
#define YM_TUNING_PT_MC_C

#include "../include/macro.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef OPENMP_MODE
#include <omp.h>
#endif

#include "../include/device.h"
#include "../include/device_data.h"
#include "../include/gauge_conf.h"
#include "../include/geometry.h"
#include "../include/gparam.h"
#include "../include/meas_snapshot.h"
#include "../include/random.h"
#include "../include/timing.h"

void real_main(char const *in_file)
	{
	Gauge_Conf *GC;
	Geometry geo;
	GParam param;
	Rect_Utils rect_aux;
	Acc_Utils acc_counters;
	Meas_Utils *meas_aux;
	Tune_Utils tune_utils;
	Time_Utils timers;

	char name[STD_STRING_LENGTH], aux[STD_STRING_LENGTH];
	int count, tune_check;

	// to disable nested parallelism
	#ifdef OPENMP_MODE
	omp_set_max_active_levels(1);
	#endif

	// check if program was compiled in multicanonical mode
	#ifndef MULTICANONICAL_MODE
	REQUIRE(0, "this program can be used only in MULTICANONICAL_MODE");
	#endif

	// read input file
	readinput(in_file, &param);

	// initialize timers
	init_time_utils(&timers, param.d_walltime);
	start_timer(&(timers.prog_timer));
	start_timer(&(timers.init_timer));

	// initialize random generator
	initrand(param.d_randseed);

	// initialize geometry
	init_geometry(&geo, &param);

	// initialize arrays and flags for tuning of topo_potential
	init_tune_utils(&tune_utils, &param);

	// initialize rectangles for hierarchical update and swap
	init_rect_utils(&rect_aux, &param);

	// initialize swap acceptance and multicanonic Metropolis acceptance arrays, open multicanonic acceptance file
	init_acc_utils(&acc_counters, &param);

	// initialize auxiliary arrays and lattices for measurements, open data files
	init_meas_utils_replica(&meas_aux, &param);

	// choose the devices holding the replicas
	init_device_utils(&param, param.d_N_replica_pt);

	// initialize gauge configuration of all replica and volume defects
	init_gauge_conf_replica(&GC, &geo, &param);

	// copy shared data and configurations to the devices
	init_device_data(GC, &geo, &param, &rect_aux, meas_aux, num_meas_utils_replica(&param));

	// snapshot of the physical replica for the measurements (meas_async)
	init_meas_snapshot(&param);

	stop_timer(&(timers.init_timer));

	// if number of MC updates is set to 0, perform measures on initialized configuration
	if(param.d_sample == 0)
		{
		start_timer(&(timers.step_timer));
		start_timer(&(timers.meas_timer));
		measure_physical_replica(&(GC[acc_counters.replica_to_gc[0]]), &geo, &param, &(meas_aux[0]));
		#ifdef REPLICA_MEAS_MODE
		for(int i = 1; i < param.d_N_replica_pt; i++)
			{
			perform_measures_localobs(&(GC[acc_counters.replica_to_gc[i]]), &geo, &param, &(meas_aux[i]));
			}
		#endif
		stop_timer(&(timers.meas_timer));
		stop_timer(&(timers.step_timer));
		}

	// Monte Carlo begin
	for(count = 0; count < param.d_sample; count++)
		{
		start_timer(&(timers.step_timer));

		// perform a single step of parallel tempering wth hierarchical update and print state of replica swaps
		start_timer(&(timers.update_timer));
		parallel_tempering_with_hierarchical_update(GC, &geo, &param, &rect_aux, &acc_counters);
		wait_all_devices(); // the last kernels of the step (translation) are asynchronous: the timer must include them
		stop_timer(&(timers.update_timer));
		print_conf_labels(GC, &param, &acc_counters);

		// perform measures only on physical replica (replica index 0), unless REPLICA_MEAS_MODE is enabled
		if(GC[0].update_index % param.d_measevery == 0 && GC[0].update_index >= param.d_thermal)
			{
			start_timer(&(timers.meas_timer));
			measure_physical_replica(&(GC[acc_counters.replica_to_gc[0]]), &geo, &param, &(meas_aux[0]));
			#ifdef REPLICA_MEAS_MODE
			for(int i = 1; i < param.d_N_replica_pt; i++)
				{
				perform_measures_localobs(&(GC[acc_counters.replica_to_gc[i]]), &geo, &param, &(meas_aux[i]));
				}
			#endif
			stop_timer(&(timers.meas_timer));
			}

		// save configuration of all replica for backup
		if(param.d_saveconf_back_every != 0)
			{
			if(GC[0].update_index % param.d_saveconf_back_every == 0)
				{
				copy_gauge_conf_replica_to_host(GC, &param, GC_LATTICE | GC_Z);
				// simple
				write_replica_on_file(GC, &param);
				// backup copy
				write_replica_on_file_back(GC, &param);
				}
			}

		// save configuration of physical replica for offline analysis
		if(param.d_saveconf_analysis_every != 0)
			{
			if(GC[0].update_index % param.d_saveconf_analysis_every == 0)
				{
				strcpy(name, param.d_conf_file);
				strcat(name, "_step_");
				sprintf(aux, "%ld", GC[0].update_index);
				strcat(name, aux);
				copy_gauge_conf_to_host(&(GC[acc_counters.replica_to_gc[0]]), &param, GC_LATTICE | GC_Z);
				write_conf_on_file_with_name(&(GC[acc_counters.replica_to_gc[0]]), &param, name);

				strcpy(name, param.d_twist_file);
				strcat(name, "_step_");
				strcat(name, aux);
				write_twist_on_file_with_name(&(GC[acc_counters.replica_to_gc[0]]), &param, name);
				}
			}

		if(GC[0].update_index >= param.d_thermal)
			{
			// tune topo_potential
			tune_topo_potential(GC, &param, &tune_utils, &acc_counters);
			copy_topo_grid_to_device(&param);

			// save current potentials
			if(param.d_topo_tuning_save_every != 0)
				{
				if(GC[0].update_index % param.d_topo_tuning_save_every == 0)
					{
					strcpy(name, param.d_topo_potential_file);
					strcat(name, "_step_");
					sprintf(aux, "%ld", GC[0].update_index);
					strcat(name, aux);
					write_topo_potential(&param, name);
					}
				}
			}

		// update tuning_stp and check if tuning is completed
		tune_check = update_tuning_stp(&tune_utils, &param);

		stop_timer(&(timers.step_timer));
		if(tune_check == 1) print_tuning_stp(GC[0].update_index, &tune_utils, &param);
		if(tune_check == -1) break;
		if(wall_time_check(&timers) == 1) break;
		}

	// Monte Carlo end
	stop_timer(&(timers.prog_timer));

	// save topo potential
	write_topo_potential(&param, param.d_topo_potential_file);

	// save configurations
	if(param.d_saveconf_back_every != 0)
		{
		copy_gauge_conf_replica_to_host(GC, &param, GC_LATTICE | GC_Z);
		write_replica_on_file(GC, &param);
		}

	// print simulation details
	print_parameters_tuning_pt_mc(&param, &timers, count);

	// print acceptances of parallel tempering
	print_acceptances(&acc_counters, &param);

	// free the snapshot of the measurements and the device copies
	free_meas_snapshot(&param);
	free_device_data(GC, &geo, &param, &rect_aux, meas_aux, num_meas_utils_replica(&param));

	// free gauge configurations
	free_gauge_conf_replica(GC, &param);

	// free geometry
	free_geometry(&geo, &param);

	// free tune_utils
	free_tune_utils(&tune_utils);

	// free rectangles for hierarchical update and swap
	free_rect_utils(&rect_aux, &param);

	// free swap acceptance and multicanonic Metropolis acceptance arrays, close multicanonic file
	free_acc_utils(&acc_counters, &param);

	// free auxiliary arrays and lattices for measurements, close data files
	free_meas_utils_replica(meas_aux, &param);

	// free input parameters
	free_gparam(&param);
	}


void print_template_input(void)
	{
	char const *const template_name = "template_input.example";
	FILE *fp = fopen(template_name, "w");
	REQUIRE(fp != NULL, "failed to open %s", template_name);

	print_template_volume_parameters(fp);
	print_template_pt_parameters(fp);
	print_template_twist_parameters(fp);
	print_template_multicanonic_parameters(fp);
	print_template_multicanonic_tuning_parameters(fp);
	print_template_simul_parameters(fp);
	print_template_adaptive_gradflow_parameters(fp);
	print_template_output_parameters(fp);

	fclose(fp);

	printf("Generated template input: %s\n\n", template_name);
	}


int main(int argc, char **argv)
	{
	if(argc != 2)
		{
		print_program_details("tuning of the topological potentials for PTBC simulations of 4D SU(N) Yang-Mills theory",
		              "Wilson action with V_a(Q), periodic/twisted/open BC; option: imaginary theta",
		              "heatbath, overrelaxation, PTBC, Metropolis for V_a(Q)",
		              "plaquette, energy, charge, Polyakov loops; gradient flow, cooling",
		              argv[0], "input_file");

		print_template_input();
		print_compilation_details();

		return EXIT_SUCCESS;
		}

	REQUIRE(strlen(argv[1]) < STD_STRING_LENGTH, "input filename too long, increase STD_STRING_LENGTH in macro.h");
	REQUIRE(STDIM == 4 && NCOLOR > 1, "PTBC not implemented for STDIM != 4 or NCOLOR < 2");

	real_main(argv[1]);

	return EXIT_SUCCESS;
	}

#endif
