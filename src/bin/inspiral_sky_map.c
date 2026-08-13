/*
 * Copyright (C) 2012--2025  Kipp Cannon, Tsutsui Takuya
 *
 * This program is free software; you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the
 * Free Software Foundation; either version 2 of the License, or (at your
 * option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
 * Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
 */


/*
 * ============================================================================
 *
 *                                  Preamble
 *
 * ============================================================================
 */


#include <getopt.h>
#include <math.h>
#include <sphradiometer/inspiral_sky_map.h>
#include <sphradiometer/instrument.h>
#include <sphradiometer/sh_series.h>
#include <sphradiometer/correlator.h>
#include <sphradiometer/diagnostics.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <sys/types.h>

#include <lal/Date.h>
#include <lal/DetResponse.h>
#include <lal/LALCache.h>
#include <lal/LALConstants.h>
#include <lal/LALFrameIO.h>
#include <lal/LALFrStream.h>
#include <lal/LALDatatypes.h>
#include <lal/LALMalloc.h>
#include <lal/LALSimulation.h>
#include <lal/Sequence.h>
#include <lal/TimeSeries.h>
#include <lal/XLALError.h>
#include <lal/Units.h>


/*
 * ============================================================================
 *
 *                                Command Line
 *
 * ============================================================================
 */


struct options {
	struct instrument_array *instruments;
	char *snr_cache;
	char **channels;
	char *precalc_path;
	char *output_name;
};


static struct options *command_line_options_new(void)
{
	struct options *options = malloc(sizeof(*options));


	/*
	 * Defaults.
	 */


	*options = (struct options) {
		.instruments = instrument_array_new(0),
		.snr_cache = NULL,
		.channels = NULL,
		.precalc_path = NULL,
		.output_name = NULL,
	};

	return options;
}


static struct options *command_line_set_instrument(struct options *options, const char *name)
{
	char instrument_name[3] = {name[0], name[1], '\0'};
	struct instrument *instrument = instrument_new_from_name(instrument_name);

	if(!instrument) {
		XLALPrintError("failed to initiaize for instrument \"%s\"", instrument_name);
		return NULL;
	}

	if(!instrument_array_append(options->instruments, instrument)) {
		XLALPrintError("failed to append instrument \"%s\" to list", instrument_name);
		return NULL;
	}

	options->channels = realloc(options->channels,  instrument_array_len(options->instruments) * sizeof(*options->channels));
	if(!options->channels) {
		/* FIXME:  leaks memory */
		XLALPrintError("failed to resize channel list");
		return NULL;
	}
	options->channels[instrument_array_len(options->instruments) - 1] = optarg;

	return options;
}


static int command_line_options_validate(struct options *options)
{
	if(instrument_array_len(options->instruments) < 2) {
		XLALPrintError("at least two --snr-channel arguments are required\n");
		return -1;
	}
	if(!options->snr_cache || !options->precalc_path) {
		XLALPrintError("--snr-cache and --precalc-path are required\n");
		return -1;
	}
	return 0;
}


static void command_line_options_free(struct options *options)
{
	if(options) {
		instrument_array_free(options->instruments);
		/* don't free optarg memory, just the array of pointers to them */
		free(options->channels);
	}
	free(options);
}


static void usage(int argc, char *argv[])
{
	fprintf(stderr, "%s: no help message available at this time ...\n", argv[0]);
}


struct options *command_line_parse(int argc, char *argv[])
{
	int c;
	int option_index;
	struct option long_options[] = {
		{"snr-cache",	required_argument,	NULL,	'A'},
		{"snr-channel",	required_argument,	NULL,	'B'},
		{"precalc-path",	required_argument,	NULL,	'D'},
		{"output",		required_argument,	NULL,	'H'},
		{"help",		no_argument,		NULL,	'h'},
		{NULL,	0,	NULL,	0}
	};
	struct options *options = command_line_options_new();

	if(!options)
		return NULL;

	do switch(c = getopt_long(argc, argv, "", long_options, &option_index)) {
	/* snr-cache */
	case 'A':
		options->snr_cache = optarg;
		break;

	/* snr-channel */
	case 'B':
		command_line_set_instrument(options, optarg);
		break;

	/* precalc-path */
	case 'D':
		options->precalc_path = optarg;
		break;

	/* output */
	case 'H':
		options->output_name = optarg;
		break;

	/* help */
	case 'h':
		usage(argc, argv);
		exit(0);

	/* option sets a flag */
	case 0:
		break;

	/* end of arguments */
	case -1:
		break;

	/* unrecognized option */
	case '?':
		break;

	/* missing argument for an option */
	case ':':
		break;
	} while(c != -1);

	if(command_line_options_validate(options)) {
		command_line_options_free(options);
		return NULL;
	}

	return options;
}


/*
 * ============================================================================
 *
 *                                Entry Point
 *
 * ============================================================================
 */


int main(int argc, char *argv[])
{
	struct options *options;
	struct correlator_network_baselines *baselines = NULL;
	struct correlator_network_plan_fd *fdplansp = NULL, *fdplansn = NULL;
	COMPLEX16TimeSeries **series;
	double **psds = NULL;
	struct sh_series *skyp;
	struct sh_series *skyn;
	struct sh_series *logprior;
	int k;
	struct timeval t_start, t_end;


	/*
	 * Parse command line.
	 */


	options = command_line_parse(argc, argv);


	/*
	 * Load time series data.
	 */


	series = malloc(instrument_array_len(options->instruments) * sizeof(*series));
	if(!series) {
		XLALPrintError("out of memory\n");
		exit(1);
	}
	for(k = 0; k < instrument_array_len(options->instruments); k++) {
		series[k] = get_complex16series_from_cache(options->snr_cache, options->channels[k]);
		if(!series[k]) {
			XLALPrintError("failure loading snr data\n");
			exit(1);
		}
	}
	preprocess_SNRTimeSeries(series, instrument_array_len(options->instruments));


	/*
	 * Generate sky alm
	 */


	struct stat statBuf;
	if(stat(options->precalc_path, &statBuf)) {
			/* Eq. (25) uses the unweighted projection matrix P. */
			double **temp = malloc(instrument_array_len(options->instruments) * sizeof(*temp));
			if(!temp) {
				XLALPrintError("out of memory\n");
				exit(1);
			}
			for(k = 0; k < instrument_array_len(options->instruments); k++) {
				temp[k] = malloc(series[k]->data->length * sizeof(*temp[k]));
				if(!temp[k]) {
					XLALPrintError("failure allocating projection weights\n");
					exit(1);
				}
				for(int i = 0; i < (int) series[k]->data->length; i++)
					temp[k][i] = 1.;
			}
			psds = transpose_matrix(temp, instrument_array_len(options->instruments), series[0]->data->length);
			for(k = 0; k < instrument_array_len(options->instruments); k++) {
				free(temp[k]);
			}
			free(temp);

			/* prepare pre-calculated objects */
			fprintf(stderr, "constructing base correlator\n");
			baselines = correlator_network_baselines_new(options->instruments);

			logprior = sh_series_log_uniformsky_prior(correlator_network_l_max(baselines, series[0]->deltaT));
			if(!logprior) {
				exit(1);
			}


			fdplansp = correlator_network_plan_fd_new(baselines, series[0]->data->length, series[0]->deltaT);
			fdplansn = correlator_network_plan_fd_copy(fdplansp);
			if(!fdplansp || !fdplansn) {
				fprintf(stderr, "memory error\n");
				exit(1);
			}
#if 1
			fprintf(stderr, "applying projection operator\n");
			if(correlator_network_plan_mult_by_projection(fdplansp, +1, 0, psds)) {
				fprintf(stderr, "positive plan is failed\n");
				exit(1);
			}
			if(correlator_network_plan_mult_by_projection(fdplansn, -1, 0, psds)) {
				fprintf(stderr, "negative plan is failed\n");
				exit(1);
			}
#endif
#if 1
			/* make directories to store pre-calculated objects */
			if(make_precalc_directories(options->precalc_path, instrument_array_len(options->instruments))) {
				fprintf(stderr, "can't make precalculated directories\n");
				exit(1);
			}

			/* save pre-calculated objects */
			fprintf(stderr, "make precalculated objects\n");
			if(write_precalc_time_series_length(series[0]->data->length, options->precalc_path)) {
				fprintf(stderr, "can't save time series length\n");
				exit(1);
			}
			if(write_precalc_logprior(logprior, options->precalc_path)) {
				fprintf(stderr, "false write_precalc_logprior()\n");
				exit(1);
			}
			if(write_precalc_correlator_network_plan_fd(fdplansp, fdplansn, options->precalc_path)) {
				fprintf(stderr, "can't save correlator network plan\n");
				exit(1);
			}
#endif
	} else {
			fprintf(stderr, "read precalculated objects\n");
			unsigned int precalc_length;
			if(read_precalc_time_series_length(&precalc_length, options->precalc_path)) {
				fprintf(stderr, "can't read time series length\n");
				exit(1);
			}
			if(series[0]->data->length != precalc_length) {
				/* NOTE: series[0]->data->length in
				 * precalculated objects must be equivalnt to
				 * series[0]->data->length in this code */
				fprintf(stderr, "time series length is inconsistent with that in precalculated objects.\n");
				exit(1);
			}
			logprior = read_precalc_logprior(options->precalc_path);
			baselines = read_precalc_correlator_network_baselines(options->instruments, options->precalc_path);
			fdplansp = malloc(sizeof(*fdplansp));
			fdplansn = malloc(sizeof(*fdplansn));
			read_precalc_correlator_network_plan_fd(fdplansp, fdplansn, baselines, series[0]->data->length, options->precalc_path);
	}
	gettimeofday(&t_start, NULL);
	if(generate_alm_skys(&skyp, &skyn, fdplansp, fdplansn, series, logprior)) {
		fprintf(stderr, "generate_alm_skys error\n");
		exit(1);
	}


	/*
	 * Output.
	 */


	fprintf(stderr, "generate fits file\n");
	if(sh_series_write_healpix_alm(skyp, "coeffp.fits")) {
		fprintf(stderr, "write \"coeffp.fits\" failed\n");
		exit(1);
	}
	if(sh_series_write_healpix_alm(skyn, "coeffn.fits")) {
		fprintf(stderr, "write \"coeffn.fits\" failed\n");
		exit(1);
	}


	gettimeofday(&t_end, NULL);
	fprintf(stderr, "analyzed %g s of data in %g s\n", series[0]->data->length * series[0]->deltaT, (t_end.tv_sec - t_start.tv_sec) + (t_end.tv_usec - t_start.tv_usec) * 1e-6);
	fprintf(stderr, "data sample rate was %g Hz\n", 1.0 / series[0]->deltaT);
	fprintf(stderr, "sky was computed to harmonic order l = %d\n", skyp->l_max);


	/*
	 * Clean up
	 */


	if(psds != NULL) {
		for(k = 0; k < (int) series[0]->data->length; k++) {
			free(psds[k]);
		}
		free(psds);
	}
	for(k = 0; k < instrument_array_len(options->instruments); k++) {
		XLALDestroyCOMPLEX16TimeSeries(series[k]);
	}
	free(series);
	sh_series_free(skyp);
	sh_series_free(skyn);
	sh_series_free(logprior);
	if(fdplansp != NULL) {
		/* if the # of detectors > 1, then the followings are defined
		 * simultaneously */
		correlator_network_plan_fd_free(fdplansp);
		correlator_network_plan_fd_free(fdplansn);
		correlator_network_baselines_free(baselines);
	}
	command_line_options_free(options);

	return 0;
}
