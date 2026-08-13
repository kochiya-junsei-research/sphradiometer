#include <complex.h>
#include <math.h>
#include <stdio.h>

#include <lal/Date.h>
#include <lal/LALDatatypes.h>
#include <lal/Units.h>
#include <sphradiometer/inspiral_sky_map.h>
#include <sphradiometer/sh_series.h>


static int validate_paper_preprocessing(void)
{
	const unsigned int input_length = 20;
	const double delta_t = 1.0 / 2048.0;
	LIGOTimeGPS original_epoch = {1234567890, 0};
	COMPLEX16TimeSeries *series = XLALCreateCOMPLEX16TimeSeries(
		"paper preprocessing test", &original_epoch, 0.0, delta_t,
		&lalDimensionlessUnit, input_length
	);
	COMPLEX16TimeSeries *series_array[] = {series};
	long expected_length;
	long input_offset;
	unsigned int i;
	double maximum = 0.0;

	if(!series) {
		fprintf(stderr, "failed to construct preprocessing test series\n");
		return 1;
	}
	for(i = 0; i < input_length; i++)
		series->data->data[i] = 1.0;

	expected_length = precalculated_TimeSeries_length(input_length, delta_t);
	preprocess_SNRTimeSeries(series_array, 1);
	input_offset = lround(XLALGPSDiff(&original_epoch, &series->epoch) / delta_t);

	if(series->data->length != (unsigned long) expected_length || input_offset < 0 ||
	   input_offset + input_length > series->data->length) {
		fprintf(stderr, "paper preprocessing produced the wrong padded interval\n");
		XLALDestroyCOMPLEX16TimeSeries(series);
		return 1;
	}
	for(i = 0; i < series->data->length; i++)
		if(cabs(series->data->data[i]) > maximum)
			maximum = cabs(series->data->data[i]);

	/* The 10% Tukey window zeros both ends and retains unit amplitude in
	 * its flat interior.  A maximum other than one detects the post-paper
	 * padding-amplitude compensation. */
	if(cabs(series->data->data[input_offset]) > 1e-14 ||
	   cabs(series->data->data[input_offset + input_length - 1]) > 1e-14 ||
	   fabs(maximum - 1.0) > 1e-14) {
		fprintf(stderr, "paper preprocessing taper or normalization is wrong\n");
		XLALDestroyCOMPLEX16TimeSeries(series);
		return 1;
	}

	XLALDestroyCOMPLEX16TimeSeries(series);
	return 0;
}


int main(void)
{
	const double theta[] = {0.1, 0.4, M_PI_2, 2.3, M_PI - 0.1};
	const double phi[] = {0.0, 0.7, 2.0, 4.2, 2.0 * M_PI - 0.1};
	struct sh_series *prior = sh_series_log_uniformsky_prior(32);
	unsigned i;

	if(!prior) {
		fprintf(stderr, "failed to construct isotropic prior\n");
		return 1;
	}
	for(i = 0; i < sizeof(theta) / sizeof(*theta); i++) {
		const double expected = log(0.25 * sin(theta[i]) / M_PI);
		const double value = creal(sh_series_eval(prior, theta[i], phi[i]));
		/* sh_series_from_realfunc() represents the logarithmic prior at
		 * finite l_max, so the sharp polar behaviour has ordinary harmonic
		 * truncation error.  This tolerance still cleanly rejects the
		 * post-paper constant-density replacement. */
		if(!isfinite(value) || fabs(value - expected) > 0.1) {
			fprintf(stderr, "paper prior is wrong at sample %u: %.17g != %.17g\n", i, value, expected);
			sh_series_free(prior);
			return 1;
		}
	}
	sh_series_free(prior);
	return validate_paper_preprocessing();
}
