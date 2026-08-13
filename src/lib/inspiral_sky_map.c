/*
 * Copyright (C) 2020  Takuya Tsutsui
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


#include <complex.h>
#include <fftw3.h>
#include <math.h>
#include <sphradiometer/inspiral_sky_map.h>
#include <sphradiometer/instrument.h>
#include <sphradiometer/sh_series.h>
#include <sphradiometer/correlator.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include <lal/Date.h>
#include <lal/DetResponse.h>
#include <lal/LALFrStream.h>
#include <lal/LALDatatypes.h>
#include <lal/LALMalloc.h>
#include <lal/LALSimulation.h>
#include <lal/Sequence.h>
#include <lal/TimeSeries.h>
#include <lal/XLALError.h>
#include <lal/Units.h>
#include <lal/Window.h>


#define FILE_LEN 110
#define PAPER_PROJECTION_L_MAX 8


/*
 * ============================================================================
 *
 *                                 Data Input
 *
 * ============================================================================
 */


COMPLEX16TimeSeries *get_complex16series_from_cache(const char *cache_name, const char *channel_name)
{
	char instrument[] = {channel_name[0], channel_name[1], '\0'};
	LALCache *cache;
	LALFrStream *stream;
	COMPLEX8TimeSeries *data;
	COMPLEX16TimeSeries *result;
	unsigned i;

	/* construct stream */
	cache = XLALCacheImport(cache_name);
	if(!cache)
		XLAL_ERROR_NULL(XLAL_EFUNC);
	XLALCacheSieve(cache, 0, 0, instrument, NULL, NULL);
	if(cache->length != 1) {
		XLALPrintError("error: cache must contain exactly 1 file for instrument %s", instrument);
		XLALDestroyCache(cache);
		XLAL_ERROR_NULL(XLAL_EDATA);
	}
	stream = XLALFrStreamCacheOpen(cache);
	XLALDestroyCache(cache);
	if(!stream)
		XLAL_ERROR_NULL(XLAL_EFUNC);

	/* turn on checking for missing data */
	stream->mode = LAL_FR_STREAM_VERBOSE_MODE;

	/* get data */
	data = XLALFrFileReadCOMPLEX8TimeSeries(stream->file, channel_name, 0);

	/* check for gaps and close */
	XLALFrStreamClose(stream);

	/* error checking */
	if(!data)
		XLAL_ERROR_NULL(XLAL_EFUNC);

	/* convert to double precision */
	result = XLALCreateCOMPLEX16TimeSeries(data->name, &data->epoch, data->f0, data->deltaT, &data->sampleUnits, data->data->length);
	for(i = 0; i < data->data->length; i++)
		result->data->data[i] = data->data->data[i];
	XLALDestroyCOMPLEX8TimeSeries(data);
	/*for(i = 0; i < result->data->length; i++) fprintf(stderr, "%g+I*%g\n", creal(result->data->data[i]), cimag(result->data->data[i]));*/

	/* done */
	{
	char *s = XLALGPSToStr(NULL, &result->epoch);
	fprintf(stderr, "%s: loaded \"%s\" at %s s, duration=%g s (%d samples)\n", instrument, result->name, s, result->data->length * result->deltaT, result->data->length);
	XLALFree(s);
	}
	return result;
}


long precalculated_TimeSeries_length(long length, double deltaT)
{
	return (long) (round(2 * LAL_REARTH_SI / LAL_C_SI / deltaT) + length);
}


/*
 * make the time series span the same intervals
 * FIXME:  this leaves the final GPS times slightly different.  why?
 */


static int time_series_pad(COMPLEX16TimeSeries **series, int n_series)
{
	int i;
	LIGOTimeGPS start;
	LIGOTimeGPS end;

	start = end = series[0]->epoch;
	XLALGPSAdd(&end, series[0]->deltaT * series[0]->data->length);
	for(i = 1; i < n_series; i++) {
		LIGOTimeGPS this_end = series[i]->epoch;
		XLALGPSAdd(&this_end, series[i]->deltaT * series[i]->data->length);
		if(XLALGPSCmp(&start, &series[i]->epoch) > 0)
			start = series[i]->epoch;
		if(XLALGPSCmp(&end, &this_end) < 0)
			end = this_end;
	}

	long data_length = precalculated_TimeSeries_length(series[0]->data->length, series[0]->deltaT);
	for(i = 0; i < n_series; i++) {
		XLALResizeCOMPLEX16TimeSeries(series[i], round(XLALGPSDiff(&start, &series[i]->epoch) / series[i]->deltaT), round(XLALGPSDiff(&end, &start) / series[i]->deltaT));
		XLALResizeCOMPLEX16TimeSeries(series[i], round((series[i]->data->length - data_length) / 2.), data_length);
	}

#if 0
	for(i = 0; i < n_series; i++) {
		char *s = XLALGPSToStr(NULL, &series[i]->epoch);
		fprintf(stderr, "zero-padded interval for \"%s\": %s s, duration=%g s (%d samples)\n", series[i]->name, s, series[i]->data->length * series[i]->deltaT, series[i]->data->length);
		XLALFree(s);
		{
		unsigned j;
		for(j = 0; j < series[i]->data->length; j++) {
			LIGOTimeGPS t = series[i]->epoch;
			XLALGPSAdd(&t, j * series[i]->deltaT);
			s = XLALGPSToStr(NULL, &t);
			fprintf(stderr, "%s: %g+I*%g\n", s, creal(series[i]->data->data[j]), cimag(series[i]->data->data[j]));
			XLALFree(s);
		}
		fprintf(stderr, "\n");
		}
	}
#endif

	return 0;
}


void preprocess_SNRTimeSeries(COMPLEX16TimeSeries **series, int n_series)
{
	int k;

	/* Match the paper-era executable: taper each 0.17 s SNR series before
	 * extending it with the zero padding required by the delay kernel. */
	for(k = 0; k < n_series; k++) {
		unsigned int j;
		REAL8Window *window = XLALCreateTukeyREAL8Window(series[k]->data->length, 0.1);
		if(!window)
			XLAL_ERROR_VOID(XLAL_EFUNC);
		for(j = 0; j < window->data->length; j++)
			series[k]->data->data[j] *= window->data->data[j];
		XLALDestroyREAL8Window(window);
	}

	/* Bring the detector series to a common interval and add the delay
	 * padding.  Do not rescale their amplitudes: that compensation was added
	 * after the paper and changes the coefficient 8 in Equation (25). */
	time_series_pad(series, n_series);
}


double **transpose_matrix(double **mat, int n_det, int length)
{
	/* mat is a (n_det * length)-matrix */
	int i, j;
	double **tmat = malloc(length * sizeof(*tmat));

	if(!tmat)
		return NULL;

	for(i = 0; i < length; i++) {
		tmat[i] = malloc(n_det * sizeof(*tmat[i]));
		if(!tmat[i]) {
			free(tmat);
			return NULL;
		}
	}

	/* tmat is a (length * n_det)-matrix */
	for(i = 0; i < length; i++)
		for(j = 0; j < n_det; j++)
			tmat[i][j] = mat[j][i];

	return tmat;
}


/*
 * ============================================================================
 *
 *                              Time Conversion
 *
 * ============================================================================
 */


static double gmst_from_epoch_and_offset(LIGOTimeGPS epoch, double offset)
{
	return XLALGreenwichSiderealTime(XLALGPSAdd(&epoch, offset), 0.0);
}


/*
 * ============================================================================
 *
 *                             Projection for antenna
 *
 * ============================================================================
 */

#if 0

/*
 * compute normalized F+ and Fx vectors for the direction (theta, phi) for
 * all n detectors in the dominant polarization frame.
 */


static void FDP(double *fplus, double *fcross, const LALDetector **det, int n, double theta, double phi)
{
	double twopsi;
	double normplus2;
	double normcross2;
	double product;
	int i;

	/* compute F+ and Fx.  GSMT is set to 0, the Earth will be rotated
	 * in generate_alm_sky() */
	for(i = 0; i < n; i++)
		XLALComputeDetAMResponse(&fplus[i], &fcross[i], det[i]->response, phi, M_PI_2 - theta, 0.0, 0.0);

	/* dominant polarization angle */
	normplus2 = normcross2 = product = 0.0;
	for(i = 0; i < n; i++) {
		normplus2 += fplus[i] * fplus[i];
		normcross2 += fcross[i] * fcross[i];
		product += fplus[i] * fcross[i];
	}
	twopsi = atan2(2.0 * product, normplus2 - normcross2) / 2.;

	/* rotate (F+, Fx) for each detector by 2psi */
	for(i = 0; i < n; i++) {
		double temp = cos(twopsi) * fplus[i] + sin(twopsi) * fcross[i];
		fcross[i] = -sin(twopsi) * fplus[i] + cos(twopsi) * fcross[i];
		fplus[i] = temp;
	}

	/* normalize the {F+} and {Fx} vectors to be unit vectors */
	normplus2 = normcross2 = 0.0;
	for(i = 0; i < n; i++) {
		normplus2 += fplus[i] * fplus[i];
		normcross2 += fcross[i] * fcross[i];
	}
	for(i = 0; i < n; i++) {
		fplus[i] /= sqrt(normplus2);
		fcross[i] /= sqrt(normcross2);
	}
}


static complex double ExcessProjectionMatrix(double theta, double phi, int i, int j, const LALDetector **det, int n, double *psds)
{
	double fplus[n], fcross[n];

	FDP(fplus, fcross, det, n, theta, phi);

	return fplus[i] * fplus[j] + fcross[i] * fcross[j] - (int)(i == j);
}

#endif


/*
 * psds have a different normalization with the paper.  However, fplus & fcross
 * and those normalization terms weighted with the psds have the same excess
 * factors.  Projection operator is defined like $P \sim fs / |fs|$, and then
 * the operator is convention-free.  Thus you don't have to consider the
 * convention difference.
 */


static complex double CBCProjectionMatrix(double theta, double phi, int i, int j, const LALDetector **det, int n, double beta, double psi, double gmst, double *psds, int subtract_identity)
{
	/* this is CBC parameterized one for arbitrary beta & psi */
	double fplus[n], fcross[n];
	double normplus2;
	double normcross2;

	int k;
	normplus2 = normcross2 = 0.0;
	for(k = 0; k < n; k++){
		/* store fp, fc */
		XLALComputeDetAMResponse(&fplus[k], &fcross[k], det[k]->response, phi, M_PI_2 - theta, psi, gmst);
		fplus[k] /= psds[k];
		fcross[k] /= psds[k];
		/* calculate norms of vector fp & fc */
		normplus2 += fplus[k] * fplus[k];
		normcross2 += fcross[k] * fcross[k];
	}

	return (fplus[i] + I * beta * fcross[i]) * (fplus[j] - I * beta * fcross[j]) / (normplus2 + beta*beta * normcross2) - (subtract_identity && i == j);
}


struct ProjectionMatrixWrapperData {
	int i, j;
	const LALDetector **det;
	int n;
	double beta;
	double psi;
	double gmst;
	double *psds;
	int subtract_identity;
};


static complex double ProjectionMatrixWrapper(double theta, double phi, void *_data)
{
	struct ProjectionMatrixWrapperData *data = _data;

#if 0
	return ExcessProjectionMatrix(theta, phi, data->i, data->j, data->det, data->n);
#else
	return CBCProjectionMatrix(theta, phi, data->i, data->j, data->det, data->n, data->beta, data->psi, data->gmst, data->psds, data->subtract_identity);
#endif
}


static struct correlator_plan_fd *correlator_plan_mult_by_projection(struct correlator_plan_fd *plan, struct sh_series *const *projection)
{
	struct sh_series_array *result;
	struct sh_series_product_plan *product_plan;
	int i;

	result = sh_series_array_new(
		plan->delay_product->n,
		plan->delay_product->l_max + projection[0]->l_max,
		plan->delay_product->series[0].polar && projection[0]->polar
	);
	if(!result)
		return NULL;
	product_plan = sh_series_product_plan_new(&result->series[0], &plan->delay_product->series[0], projection[0]);
	if(!product_plan) {
		XLALPrintError("sh_series_product_plan_new() failed\n");
		sh_series_array_free(result);
		return NULL;
	}

	for(i = 0; i < plan->delay_product->n; i++) {
		fprintf(stderr, "%.3g%%   \r", 100. * (i + 1.) / plan->delay_product->n);
		if(!sh_series_product(&result->series[i], &plan->delay_product->series[i], projection[i], product_plan)) {
			XLALPrintError("sh_series_product() failed\n");
			sh_series_array_free(result);
			return NULL;
		}
	}
	fprintf(stderr, "\n");

	sh_series_product_plan_free(product_plan);
	sh_series_array_free(plan->delay_product);
	plan->delay_product = result;

	return plan;
}


int correlator_network_plan_mult_by_projection(struct correlator_network_plan_fd *plan, double beta, double psi, double **psd)
{
	int i, j;
	struct sh_series **projection = malloc(plan->plans[0]->delay_product->n * sizeof(*projection));
	const struct instrument_array *instruments = plan->baselines->baselines[0]->instruments;
	const LALDetector **det = malloc(instrument_array_len(instruments) * sizeof(*det));

	if(!projection || !instruments || !det) {
		free(projection);
		free(det);
		return -1;
	}

	for(i = 0; i < instrument_array_len(instruments); i++) {
		det[i] = instrument_array_get(instruments, i)->data;
		if(!det[i]) {
			free(projection);
			free(det);
			return -1;
		}
	}


	for(i = 0; i < plan->baselines->n_baselines; i++) {
		/* initialize */
		for(j = 0; j < plan->plans[i]->delay_product->n; j++) {
			projection[j] = sh_series_new(PAPER_PROJECTION_L_MAX, 0);
			if(!projection[j]) {
				goto error;
			}
		}

		fprintf(stderr, "generate Projection distribution from %d and %d\n", plan->baselines->baselines[i]->index_a, plan->baselines->baselines[i]->index_b);
		for(j = 0; j < plan->plans[i]->delay_product->n; j++) {
			struct ProjectionMatrixWrapperData data = {
				.i = plan->baselines->baselines[i]->index_a,
				.j = plan->baselines->baselines[i]->index_b,
				.det = det,
				.n = instrument_array_len(instruments),
				.beta = beta,
				.psi = psi,
				.gmst = 0.0,
				.psds = psd[j],
				.subtract_identity = 1
			};
			if(!sh_series_from_func(projection[j], ProjectionMatrixWrapper, &data)) {
				goto error;
			}

#if 0
			/* plot projection */
			char filename[32] ={"\0"};
			char istr[12];
			snprintf(istr, sizeof(istr), "%d", i);
			strcat(filename, "projection");
			strcat(filename, istr);
			strcat(filename, ".fits");
			if(sh_series_write_healpix_alm(projection[j], filename)) {
				fprintf(stderr, "write \"%s\" failed\n", filename);
				free(det);
				exit(1);
			}
#endif
		}

		/* the delay operator is computed with the baseline rotated
		 * to lie along the z axis to take advantage of the
		 * aziumthal symmetry of that operator, so we need to
		 * rotate the projection function we've just computed the
		 * same way */
			{
				double *R = sh_series_invrot_matrix(plan->baselines->baselines[i]->theta, plan->baselines->baselines[i]->phi);
			struct sh_series_rotation_plan *rot = sh_series_rotation_plan_new(projection[0], R);
			free(R);
			for(j = 0; j < plan->plans[i]->delay_product->n; j++) {
				struct sh_series *cpy = sh_series_copy(projection[j]);
				sh_series_rotate(projection[j], cpy, rot);
				sh_series_free(cpy);
			}
			sh_series_rotation_plan_free(rot);
			}
		/* multiply each frequency bin of the delay operator by the
		 * projection operator */
		if(!correlator_plan_mult_by_projection(plan->plans[i], projection)) {
			goto error;
		}
		/* replace the correlator's intermediate "1D" storage with
		 * one that does not have azimuthal symmetry, increase it
		 * to the correct harmonic order, and compute a new
		 * rotation plan for it.  NOTE:  the two-stage design that
		 * takes advantage of rotational symmetry about the
		 * baseline axis cannot be used here because after
		 * multiplying by the projection operator above we no
		 * longer have that rotational symmetry;  really we should
		 * compute the delay matrix with the correct orientation
		 * with respect to the sky, and not pay the price of the
		 * rotation */
		if(!sh_series_set_polar(plan->plans[i]->power_1d, 0) || !sh_series_resize(plan->plans[i]->power_1d, plan->plans[i]->delay_product->series[0].l_max)) {
			goto error;
			}
			{
			double *R = sh_series_rot_matrix(plan->baselines->baselines[i]->theta, plan->baselines->baselines[i]->phi);
		if(!R) {
			goto error;
		}
		sh_series_rotation_plan_free(plan->plans[i]->rotation_plan);
		plan->plans[i]->rotation_plan = sh_series_rotation_plan_new(plan->plans[i]->power_1d, R);
		free(R);
		if(!plan->plans[i]->rotation_plan) {
			goto error;
		}
		}
		/* free */
		for(j = 0; j < plan->plans[i]->delay_product->n; j++)
			sh_series_free(projection[j]);
	}

	free(projection);
	free(det);

	return 0;

error:
	for(i = 0; i < plan->plans[0]->delay_product->n; i++)
		sh_series_free(projection[i]);
	free(projection);
	free(det);
	return -1;
}


/*
 * ============================================================================
 *
 *                                   prior
 *
 * ============================================================================
 */


static double log_uniformsky_prior(double theta, double phi, void *data)
{
	/* Equation (24), in the paper's (declination, right ascension)
	 * coordinates: p(delta, alpha) = cos(delta) / (4 pi), with
	 * theta = pi / 2 - delta.  Keep this coordinate density exactly as
	 * used by the cited sphradiometer-0.3.0 implementation. */
	return log(0.25 * sin(theta) / M_PI);
}


struct sh_series *sh_series_log_uniformsky_prior(int l_max)
{
	struct sh_series *new = sh_series_new(l_max, 0);
	if(!new)
		return NULL;
	if(!sh_series_from_realfunc(new, log_uniformsky_prior, NULL)) {
		sh_series_free(new);
		return NULL;
	}
	return new;
}


/*
 * ============================================================================
 *
 *                                  alm map
 *
 * ============================================================================
 */



static int generate_alm_sky(struct sh_series *sky, struct correlator_network_plan_fd *fdplans, complex double **fseries, double gmst, struct sh_series *logprior)
{
	/*
	 * Equation (25): integrate only detector cross-power.  The network
	 * correlator averages over baselines, so the regulator restores that
	 * factor and contributes 4.  The additional factor 2 accounts for the
	 * Hermitian half of the projection matrix that is not enumerated.
	 */
	fprintf(stderr, "starting integration\n");
	if(!correlator_network_integrate_power_fd(sky, fseries, fdplans)) {
		fprintf(stderr, "cross-correlator failed\n");
		return -1;
	}
	sh_series_scale(sky, 2.0);
	sh_series_scale(sky, fdplans->baselines->n_baselines * 4.0);
	fprintf(stderr, "finished integration\n");

	/* Add the isotropic sky prior in log space. */
	sh_series_add(sky, 1.0, logprior);

	/* The precomputed kernel is Earth-fixed.  Convert it once to RA/Dec. */
	fprintf(stderr, "gmst = %.16g rad\n", gmst);
	sh_series_rotate_z(sky, sky, gmst);

	return 0;
}


int generate_alm_skys(struct sh_series **skyp, struct sh_series **skyn, struct correlator_network_plan_fd *fdplansp, struct correlator_network_plan_fd *fdplansn, COMPLEX16TimeSeries **series, struct sh_series *logprior)
{
	complex double **fseries;
	fftw_plan *fftplans;
	int n = instrument_array_len(fdplansp->baselines->baselines[0]->instruments);
	int k;

	*skyp = NULL;
	*skyn = NULL;
	fseries = calloc(n, sizeof(*fseries));
	fftplans = calloc(n, sizeof(*fftplans));
	if(!fseries || !fftplans) {
		XLALPrintError("out of memory\n");
		free(fseries);
		free(fftplans);
		return -1;
	}

	for(k = 0; k < n; k++) {
		complex double *save = malloc(series[k]->data->length * sizeof(*save));
		if(!save)
			goto error;
		memcpy(save, series[k]->data->data, series[k]->data->length * sizeof(*save));
		fseries[k] = malloc(series[k]->data->length * sizeof(**fseries));
		if(!fseries[k]) {
			free(save);
			goto error;
		}
		fftplans[k] = correlator_ctseries_to_fseries_plan(series[k]->data->data, fseries[k], series[k]->data->length);
		memcpy(series[k]->data->data, save, series[k]->data->length * sizeof(*save));
		free(save);
		if(!fftplans[k])
			goto error;
		correlator_ctseries_to_fseries(fftplans[k]);
	}

	*skyp = sh_series_new_zero(logprior->l_max, 0);
	if(!*skyp || generate_alm_sky(*skyp, fdplansp, fseries, gmst_from_epoch_and_offset(series[0]->epoch, series[0]->data->length * series[0]->deltaT / 2.0), logprior)) {
		fprintf(stderr, "positive generate_alm_sky error\n");
		goto error;
	}

	*skyn = sh_series_new_zero(logprior->l_max, 0);
	if(!*skyn || generate_alm_sky(*skyn, fdplansn, fseries, gmst_from_epoch_and_offset(series[0]->epoch, series[0]->data->length * series[0]->deltaT / 2.0), logprior)) {
		fprintf(stderr, "negative generate_alm_sky error\n");
		goto error;
	}

	for(k = 0; k < n; k++) {
		free(fseries[k]);
		fftw_destroy_plan(fftplans[k]);
	}
	free(fseries);
	free(fftplans);
	return 0;

error:
	for(k = 0; k < n; k++) {
		free(fseries[k]);
		if(fftplans[k])
			fftw_destroy_plan(fftplans[k]);
	}
	sh_series_free(*skyp);
	sh_series_free(*skyn);
	*skyp = NULL;
	*skyn = NULL;
	free(fseries);
	free(fftplans);
	return -1;
}


/*
 * ============================================================================
 *
 *                                Read precalcs
 *
 * ============================================================================
 */


static struct correlator_baseline *read_precalc_correlator_baseline(const struct instrument_array *instruments, int i, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;
	struct correlator_baseline *new = NULL;
	int index_a, index_b;
	double theta, phi;
	int success = 1;

	/* read no pointer objects */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_network_baselines/baselines/%d/correlator_baseline.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no correlator_baseline.dat in %d\n", i);
		goto done;
	}
	/* following order must be consistent with the one in the writer */
	success &= fread(&index_a, sizeof(index_a), 1, fp) == 1;
	success &= fread(&index_b, sizeof(index_b), 1, fp) == 1;
	success &= fread(&theta, sizeof(theta), 1, fp) == 1;
	success &= fread(&phi, sizeof(phi), 1, fp) == 1;
	fclose(fp);
	if(!success) {
		fprintf(stderr, "failure reading correlator_baseline.dat in %d\n", i);
		goto done;
	}

	new = correlator_baseline_new(instruments, index_a, index_b);
	if(!new) {
		goto done;
	}

	if(new->theta != theta || new->phi != phi) {
		fprintf(stderr, "inconsistent data in correlator_baseline.dat\n");
		correlator_baseline_free(new);
		new = NULL;
		goto done;
	}

#if 0
	/* read d */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_network_baselines/baselines/%d/d.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no d.dat in %d\n", i);
		return NULL;
	}
	new->d = gsl_vector_alloc(3);
	gsl_vector_fread(fp, new->d);
	fclose(fp);

	/* substitute instruments */
	new->instruments = instruments;
#endif

done:
	return new;
}


struct correlator_network_baselines *read_precalc_correlator_network_baselines(const struct instrument_array *instruments, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	struct correlator_network_baselines *new = malloc(sizeof(*new));
	int i;

	/* read n_baselines */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_network_baselines/n_baselines.dat", parent_dir);
	FILE *fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no n_baselines.dat\n");
		return NULL;
	}
	fread(&new->n_baselines, sizeof(new->n_baselines), 1, fp);
	fclose(fp);

	/* read baselines */
	new->baselines = malloc(new->n_baselines * sizeof(*new->baselines));
	for(i = 0; i < new->n_baselines; i++)
		new->baselines[i] = read_precalc_correlator_baseline(instruments, i, parent_dir);

	return new;
}


static struct sh_series_rotation_plan *read_precalc_sh_series_rotation_plan(int i, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;
	struct sh_series_rotation_plan *new = malloc(sizeof(*new));

	/* read l_max */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/rotation_plan/l_max.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no %dth l_max.dat\n", i);
		return NULL;
	}
	fread(&new->l_max, sizeof(new->l_max), 1, fp);
	fclose(fp);

	/* read D */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/rotation_plan/D.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no %dth D.dat\n", i);
		return NULL;
	}
	new->D = malloc(new->l_max * sizeof(*new->D));
	new->D--;
	unsigned int l;
	for(l = 1; l <= new->l_max; l++) {
		new->D[l] = malloc((2 * l + 1) * (2 * l + 1) * sizeof(*new->D[l]));
		fread(new->D[l], sizeof(*new->D[l]), (2 * l + 1) * (2 * l + 1), fp);
		new->D[l] += (2 * l + 1) * l + l;
	}
	fclose(fp);

	return new;
}


static int read_precalc_correlator_plan_fd(struct correlator_plan_fd *fdplanp, struct correlator_plan_fd *fdplann, const struct correlator_network_baselines *baselines, int tseries_length, int i, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;
	int j;

	if(!fdplanp || !fdplann) {
		fprintf(stderr, "memory of correlator_plan_fd must be allocated\n");
		return -1;
	}

	/* read no pointer objects */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/correlator_plan_fd.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no %dth correlator_plan_fd.dat\n", i);
		return -1;
	}
	/* following order must be consistent with the one in the writer */
	fread(&fdplanp->delta_t, sizeof(fdplanp->delta_t), 1, fp);
	fread(&fdplanp->transient, sizeof(fdplanp->transient), 1, fp);
	fclose(fp);
	fdplann->delta_t = fdplanp->delta_t;
	fdplann->transient = fdplanp->transient;

	/* read baseline */
	fdplanp->baseline = baselines->baselines[i];
	fdplann->baseline = baselines->baselines[i];

	/* read rotation_plan */
	fdplanp->rotation_plan = read_precalc_sh_series_rotation_plan(i, parent_dir);
	fdplann->rotation_plan = sh_series_rotation_plan_copy(fdplanp->rotation_plan);

	/* read delay_product */
	/* positive case */
	fdplanp->delay_product = malloc(sizeof(*fdplanp->delay_product));
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/delay_product_p/sh_series_array.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "can't open %dth positive sh_series_array.dat\n", i);
		return -1;
	}
	/* following order must be consistent with the one in the writer */
	fread(&fdplanp->delay_product->l_max, sizeof(fdplanp->delay_product->l_max), 1, fp);
	fread(&fdplanp->delay_product->polar, sizeof(fdplanp->delay_product->polar), 1, fp);
	fread(&fdplanp->delay_product->n, sizeof(fdplanp->delay_product->n), 1, fp);
	fread(&fdplanp->delay_product->stride, sizeof(fdplanp->delay_product->stride), 1, fp);
	fdplanp->delay_product->coeff = malloc(fdplanp->delay_product->n * fdplanp->delay_product->stride * sizeof(*fdplanp->delay_product->coeff));
	fread(fdplanp->delay_product->coeff, sizeof(*fdplanp->delay_product->coeff), fdplanp->delay_product->n * fdplanp->delay_product->stride, fp);
	fclose(fp);

	fdplanp->delay_product->series = malloc(fdplanp->delay_product->n * sizeof(*fdplanp->delay_product->series));
	for(j = 0; j < fdplanp->delay_product->n; j++) {
		fdplanp->delay_product->series[j] = (struct sh_series) {
			.l_max = fdplanp->delay_product->l_max,
			.polar = fdplanp->delay_product->polar,
			.coeff = fdplanp->delay_product->coeff + j * fdplanp->delay_product->stride
		};
	}

	/* negative case */
	fdplann->delay_product = malloc(sizeof(*fdplann->delay_product));
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/delay_product_n/sh_series_array.dat", parent_dir, i);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "can't open %dth negative sh_series_array.dat\n", i);
		return -1;
	}
	/* following order must be consistent with the one in the writer */
	fread(&fdplann->delay_product->l_max, sizeof(fdplann->delay_product->l_max), 1, fp);
	fread(&fdplann->delay_product->polar, sizeof(fdplann->delay_product->polar), 1, fp);
	fread(&fdplann->delay_product->n, sizeof(fdplann->delay_product->n), 1, fp);
	fread(&fdplann->delay_product->stride, sizeof(fdplann->delay_product->stride), 1, fp);
	fdplann->delay_product->coeff = malloc(fdplann->delay_product->n * fdplann->delay_product->stride * sizeof(*fdplann->delay_product->coeff));
	fread(fdplann->delay_product->coeff, sizeof(*fdplann->delay_product->coeff), fdplann->delay_product->n * fdplann->delay_product->stride, fp);
	fclose(fp);

	fdplann->delay_product->series = malloc(fdplann->delay_product->n * sizeof(*fdplann->delay_product->series));
	for(j = 0; j < fdplann->delay_product->n; j++) {
		fdplann->delay_product->series[j] = (struct sh_series) {
			.l_max = fdplann->delay_product->l_max,
			.polar = fdplann->delay_product->polar,
			.coeff = fdplann->delay_product->coeff + j * fdplann->delay_product->stride
		};
	}


	/* read fseries_product */
	/* fseries_product is one of the results.  don't read but initialize. */
	fdplanp->fseries_product = malloc(tseries_length * sizeof(*fdplanp->fseries_product));
	fdplann->fseries_product = malloc(tseries_length * sizeof(*fdplann->fseries_product));

	/* read power_1d */
	/* power_1d is one of the results.  don't read but initialize. */
	fdplanp->power_1d = sh_series_new(fdplanp->rotation_plan->l_max, fdplanp->delay_product->polar);
	fdplann->power_1d = sh_series_new(fdplann->rotation_plan->l_max, fdplann->delay_product->polar);

	return 0;
}


int read_precalc_correlator_network_plan_fd(struct correlator_network_plan_fd *fdplansp, struct correlator_network_plan_fd *fdplansn, const struct correlator_network_baselines *baselines, int tseries_length, char *parent_dir)
{
	if(!fdplansp || !fdplansn) {
		fprintf(stderr, "memory of correlator_network_plan_fd must be allocated\n");
		return -1;
	}

	/* read baselines */
	fdplansp->baselines = baselines;
	fdplansn->baselines = baselines;

	/* read plans */
	fdplansp->plans = malloc(fdplansp->baselines->n_baselines * sizeof(*fdplansp->plans));
	fdplansn->plans = malloc(fdplansn->baselines->n_baselines * sizeof(*fdplansn->plans));
	int i;
	for(i = 0; i < fdplansp->baselines->n_baselines; i++) {
		fdplansp->plans[i] = malloc(sizeof(*fdplansp->plans[i]));
		fdplansn->plans[i] = malloc(sizeof(*fdplansn->plans[i]));
		if(read_precalc_correlator_plan_fd(fdplansp->plans[i], fdplansn->plans[i], baselines, tseries_length, i, parent_dir)) {
			fprintf(stderr, "can't read %dth correlator_plan_fd\n", i);
			return -1;
		}
	}

	return 0;
}


struct sh_series *read_precalc_logprior(char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	struct sh_series *cached;
	struct sh_series *current;
	int l_max;

	sprintf(filename, "%s/sh_series/logprior.fits", parent_dir);
	cached = sh_series_read_healpix_alm(filename);
	if(!cached)
		return NULL;

	/* The detector kernel is expensive and belongs in the precompute, but
	 * the analytic paper prior is cheap and is part of the runtime model.
	 * Use the cached object only to recover the compatible harmonic order so
	 * an older precompute cannot silently select a stale prior definition. */
	l_max = cached->l_max;
	sh_series_free(cached);
	current = sh_series_log_uniformsky_prior(l_max);
	return current;
}


int read_precalc_time_series_length(unsigned int *length, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;

	/* read time series length */
	sprintf(filename, "%s/time_series_length.dat", parent_dir);
	fp = fopen(filename, "rb");
	if(!fp) {
		fprintf(stderr, "no time_series_length.dat\n");
		return -1;
	}
	fread(length, sizeof(*length), 1, fp);
	fclose(fp);
	return 0;
}


/*
 * ============================================================================
 *
 *                                Write precalcs
 *
 * ============================================================================
 */


int make_precalc_directories(char *precalc_path, int n_ifo)
{
	int k;
	int n_baselines = n_ifo * (n_ifo - 1) / 2;

	mode_t mode = S_IRWXU | S_IRWXG | S_IRWXO;
	char dirname[strlen(precalc_path) + FILE_LEN];

	fprintf(stderr, "make precalc directory in %s\n", precalc_path);
	if(mkdir(precalc_path, mode)) {
		fprintf(stderr, "error making %s\n", precalc_path);
		return -1;
	}
	sprintf(dirname, "%s/correlator_network_plan_fd", precalc_path);
	if(mkdir(dirname, mode)) {
		fprintf(stderr, "error making %s\n", dirname);
		return -1;
	}
	sprintf(dirname, "%s/correlator_network_plan_fd/correlator_network_baselines", precalc_path);
	if(mkdir(dirname, mode)) {
		fprintf(stderr, "error making %s\n", dirname);
		return -1;
	}
	sprintf(dirname, "%s/correlator_network_plan_fd/correlator_network_baselines/baselines", precalc_path);
	if(mkdir(dirname, mode)) {
		fprintf(stderr, "error making %s\n", dirname);
		return -1;
	}
	for(k = 0; k < n_baselines; k++){
		sprintf(dirname, "%s/correlator_network_plan_fd/correlator_network_baselines/baselines/%d", precalc_path, k);
		if(mkdir(dirname, mode)) {
			fprintf(stderr, "error making %s\n", dirname);
			return -1;
		}
	}
	sprintf(dirname, "%s/correlator_network_plan_fd/correlator_plan_fd", precalc_path);
	if(mkdir(dirname, mode)) {
		fprintf(stderr, "error making %s\n", dirname);
		return -1;
	}
	for(k = 0; k < n_baselines; k++){
		sprintf(dirname, "%s/correlator_network_plan_fd/correlator_plan_fd/%d", precalc_path, k);
		if(mkdir(dirname, mode)) {
			fprintf(stderr, "error making %s\n", dirname);
			return -1;
		}
		sprintf(dirname, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/delay_product_n", precalc_path, k);
		if(mkdir(dirname, mode)) {
			fprintf(stderr, "error making %s\n", dirname);
			return -1;
		}
		sprintf(dirname, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/delay_product_p", precalc_path, k);
		if(mkdir(dirname, mode)) {
			fprintf(stderr, "error making %s\n", dirname);
			return -1;
		}
		sprintf(dirname, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/rotation_plan", precalc_path, k);
		if(mkdir(dirname, mode)) {
			fprintf(stderr, "error making %s\n", dirname);
			return -1;
		}
	}
	sprintf(dirname, "%s/sh_series", precalc_path);
	if(mkdir(dirname, mode)) {
		fprintf(stderr, "error making %s\n", dirname);
		return -1;
	}

	return 0;
}


static int write_precalc_correlator_baseline(const struct correlator_baseline *baseline, int i, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;

	/* write no pointer objects */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_network_baselines/baselines/%d/correlator_baseline.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open correlator_baseline.dat\n");
		return -1;
	}
	/* following order must be consistent with the one in the reader */
	fwrite(&baseline->index_a, sizeof(baseline->index_a), 1, fp);
	fwrite(&baseline->index_b, sizeof(baseline->index_b), 1, fp);
	fwrite(&baseline->theta, sizeof(baseline->theta), 1, fp);
	fwrite(&baseline->phi, sizeof(baseline->phi), 1, fp);
	fclose(fp);

	/* write d */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_network_baselines/baselines/%d/d.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open d.dat\n");
		return -1;
	}
	gsl_vector_fwrite(fp, baseline->d);
	fclose(fp);

	/* instruments which is a member of correlator_baseline are given by
	 * command line options.  Then, we don't have to store it. */

	return 0;
}


static int write_precalc_correlator_network_baselines(const struct correlator_network_baselines *baselines, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];

	/* write n_baselines */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_network_baselines/n_baselines.dat", parent_dir);
	FILE *fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open n_baselines.dat\n");
		return -1;
	}
	fwrite(&baselines->n_baselines, sizeof(baselines->n_baselines), 1, fp);
	fclose(fp);

	/* write baselines */
	int i;
	for(i = 0; i < baselines->n_baselines; i++) {
		if(write_precalc_correlator_baseline(baselines->baselines[i], i, parent_dir)) {
			fprintf(stderr, "can't save %dth correlator_baseline\n", i);
			return -1;
		}
	}

	return 0;
}


static int write_precalc_sh_series_rotation_plan(const struct sh_series_rotation_plan *plan, int i, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;

	/* write l_max */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/rotation_plan/l_max.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open %dth l_max.dat\n", i);
		return -1;
	}
	fwrite(&plan->l_max, sizeof(plan->l_max), 1, fp);
	fclose(fp);

	/* write D */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/rotation_plan/D.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open %dth D.dat\n", i);
		return -1;
	}
	unsigned int l;
	for(l = 1; l <= plan->l_max; l++) {
		plan->D[l] -= (2 * l + 1) * l + l;
		fwrite(plan->D[l], sizeof(*plan->D[l]), (2 * l + 1) * (2 * l + 1), fp);
		plan->D[l] += (2 * l + 1) * l + l;
	}
	fclose(fp);

	return 0;
}


static int write_precalc_correlator_plan_fd(const struct correlator_plan_fd *planp, const struct correlator_plan_fd *plann, int i, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;

	/* write no pointer objects */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/correlator_plan_fd.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open %dth correlator_plan_fd.dat\n", i);
		return -1;
	}
	/* following order must be consistent with the one in the reader */
	fwrite(&planp->delta_t, sizeof(planp->delta_t), 1, fp);
	fwrite(&planp->transient, sizeof(planp->transient), 1, fp);
	fclose(fp);

	/* write rotation_plan */
	if(write_precalc_sh_series_rotation_plan(planp->rotation_plan, i, parent_dir)) {
		fprintf(stderr, "can't open %dth rotation_plan.dat\n", i);
		return -1;
	}

	/* write delay_product (sh_series_array) */
	/* positive case */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/delay_product_p/sh_series_array.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open %dth positive sh_series_array.dat\n", i);
		return -1;
	}
	/* following order must be consistent with the one in the reader */
	fwrite(&planp->delay_product->l_max, sizeof(planp->delay_product->l_max), 1, fp);
	fwrite(&planp->delay_product->polar, sizeof(planp->delay_product->polar), 1, fp);
	fwrite(&planp->delay_product->n, sizeof(planp->delay_product->n), 1, fp);
	fwrite(&planp->delay_product->stride, sizeof(planp->delay_product->stride), 1, fp);
	fwrite(planp->delay_product->coeff, sizeof(*planp->delay_product->coeff), planp->delay_product->n * planp->delay_product->stride, fp);
	fclose(fp);

	/* negative case */
	sprintf(filename, "%s/correlator_network_plan_fd/correlator_plan_fd/%d/delay_product_n/sh_series_array.dat", parent_dir, i);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open %dth negative sh_series_array.dat\n", i);
		return -1;
	}
	/* following order must be consistent with the one in the reader */
	fwrite(&plann->delay_product->l_max, sizeof(plann->delay_product->l_max), 1, fp);
	fwrite(&plann->delay_product->polar, sizeof(plann->delay_product->polar), 1, fp);
	fwrite(&plann->delay_product->n, sizeof(plann->delay_product->n), 1, fp);
	fwrite(&plann->delay_product->stride, sizeof(plann->delay_product->stride), 1, fp);
	fwrite(plann->delay_product->coeff, sizeof(*plann->delay_product->coeff), plann->delay_product->n * plann->delay_product->stride, fp);
	fclose(fp);

	/* write baseline */
	/* same information as correlator_network_baselines.  Then omit */

	/* write fseries_product */
	/* fseries_product is one of the results.  don't save. */

	/* write power_1d */
	/* power_1d is one of the results.  don't save. */

	return 0;
}


int write_precalc_correlator_network_plan_fd(const struct correlator_network_plan_fd *fdplansp, const struct correlator_network_plan_fd *fdplansn, char* parent_dir)
{
	/* write baselines */
	if(write_precalc_correlator_network_baselines(fdplansp->baselines, parent_dir)) {
		fprintf(stderr, "can't save correlator_network_baselines\n");
		return -1;
	}

	/* write plans */
	int i;
	for(i = 0; i < fdplansp->baselines->n_baselines; i++) {
		if(write_precalc_correlator_plan_fd(fdplansp->plans[i], fdplansn->plans[i], i, parent_dir)) {
			fprintf(stderr, "can't save %dth correlator_plan\n", i);
			return -1;
		}
	}

	return 0;
}


int write_precalc_logprior(const struct sh_series *series, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	sprintf(filename, "%s/sh_series/logprior.fits", parent_dir);
	return sh_series_write_healpix_alm(series, filename);
}


int write_precalc_time_series_length(unsigned int length, char *parent_dir)
{
	char filename[strlen(parent_dir) + FILE_LEN];
	FILE *fp;

	/* write time series length */
	sprintf(filename, "%s/time_series_length.dat", parent_dir);
	fp = fopen(filename, "wb");
	if(!fp) {
		fprintf(stderr, "can't open time_series_length.dat\n");
		return -1;
	}
	fwrite(&length, sizeof(length), 1, fp);
	fclose(fp);

	return 0;
}
