#ifndef DSP_H
#define DSP_H

#include "skimmer.h"

void fft_radix2(double *real, double *imag, int n);
double estimate_band_noise(const double *mags, double *out_p75);
double bin_to_hz(int rel_bin);
int hz_to_bin(double hz);
double interpolate_subbin_hz(const double *mags, int peak_bin);

double eval_station_correlator_snr(const DecoderState *state, StationTracker *st, double dt_s);

void kalman_update_freq(StationTracker *st, double z_hz, double dt_s);
void init_tracker(StationTracker *st, int track_id, int initial_bin, const double *mags);
void update_station_frequency(StationTracker *st, const double *masked_mags, double noise_floor, double dt_s, double *out_eff_snr);
int bayesian_tone_detect(StationTracker *st, double snr, double squelch_snr);
void mask_guard_band(double *mags, int center_bin);
void process_fft_frame(DecoderState *state, double step_ms);

#endif // DSP_H
