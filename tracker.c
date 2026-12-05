#include "dsp.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

void kalman_update_freq(StationTracker *st, double z_hz, double dt_s) {
    double f_pred = st->kf_freq_hz + st->kf_drift_hz_s * dt_s;
    double d_pred = st->kf_drift_hz_s;

    const double q_freq  = 0.35;
    const double q_drift = 0.01;

    double p00 = st->kf_p00 + dt_s * (st->kf_p10 + st->kf_p01 + dt_s * st->kf_p11) + q_freq * dt_s;
    double p01 = st->kf_p01 + dt_s * st->kf_p11;
    double p10 = st->kf_p10 + dt_s * st->kf_p11;
    double p11 = st->kf_p11 + q_drift * dt_s;

    const double r_meas = st->verified ? 35.0 : 7.0;
    double y = z_hz - f_pred;
    double s = p00 + r_meas;
    double k0 = p00 / s;
    double k1 = p10 / s;

    st->kf_freq_hz    = f_pred + k0 * y;
    st->kf_drift_hz_s = d_pred + k1 * y;

    if (st->kf_drift_hz_s > 6.0)  st->kf_drift_hz_s = 6.0;
    if (st->kf_drift_hz_s < -6.0) st->kf_drift_hz_s = -6.0;

    st->kf_p00 = (1.0 - k0) * p00;
    st->kf_p01 = (1.0 - k0) * p01;
    st->kf_p10 = p10 - k1 * p00;
    st->kf_p11 = p11 - k1 * p01;
}

void init_tracker(StationTracker *st, int track_id, int initial_bin, const double *mags) {
    memset(st, 0, sizeof(StationTracker));
    st->active = 1;
    st->verified = 0;
    st->track_id = track_id;
    st->anchor_bin = initial_bin;
    st->tracked_bin = initial_bin;
    st->env_high = mags[initial_bin];
    st->env_hold_frames = 20;

    double init_hz = interpolate_subbin_hz(mags, initial_bin);
    st->kf_freq_hz = init_hz;
    st->kf_drift_hz_s = 0.0;
    st->kf_p00 = 6.0;
    st->kf_p11 = 0.5;

    st->p_tone = 0.96;
    for (int h = 0; h < 5; h++) st->tone_hist[h] = 1;
    st->est_dot_ms = 65.0;
    st->est_char_gap_ms = 195.0;

    double sum = 0.0;
    for (int b = 0; b < NUM_BINS; b++) {
        double dist = abs(b - initial_bin);
        st->freq_belief[b] = (dist <= 6.0) ? exp(-0.5 * (dist / 1.5) * (dist / 1.5)) : 0.0;
        sum += st->freq_belief[b];
    }
    if (sum > 0.0) {
        for (int b = 0; b < NUM_BINS; b++) st->freq_belief[b] /= sum;
    }
}

void update_station_frequency(StationTracker *st, const double *masked_mags, const double *local_noise, double dt_s, double *out_eff_snr) {
    int center_bin = st->verified ? st->tracked_bin : st->anchor_bin;
    int win_lo = center_bin - 6;
    int win_hi = center_bin + 6;
    if (win_lo < 0) win_lo = 0;
    if (win_hi >= NUM_BINS) win_hi = NUM_BINS - 1;

    double prior[NUM_BINS];
    memset(prior, 0, sizeof(prior));
    double sum_prior = 0.0;

    for (int b = win_lo; b <= win_hi; b++) {
        double p = st->freq_belief[b] * 0.84;
        if (b > win_lo) p += st->freq_belief[b - 1] * 0.08;
        if (b < win_hi) p += st->freq_belief[b + 1] * 0.08;
        prior[b] = p + 1e-8;
        sum_prior += prior[b];
    }
    for (int b = win_lo; b <= win_hi; b++) prior[b] /= sum_prior;

    double sum_post = 0.0;
    int best_bin = st->tracked_bin;
    double best_belief = -1.0;

    for (int b = win_lo; b <= win_hi; b++) {
        double nf = local_noise[b];
        double snr = masked_mags[b] / nf;
        double likelihood = (masked_mags[b] > MIN_ABS_MAG && snr > 3.3) ? exp((snr - 3.3) * 0.55) : 1.0;
        st->freq_belief[b] = prior[b] * likelihood;
        sum_post += st->freq_belief[b];
    }
    for (int b = win_lo; b <= win_hi; b++) {
        st->freq_belief[b] /= sum_post;
        if (st->freq_belief[b] > best_belief) {
            best_belief = st->freq_belief[b];
            best_bin = b;
        }
    }

    st->tracked_bin = best_bin;

    int local_peak_bin = best_bin;
    double peak_energy = masked_mags[best_bin];
    if (best_bin > win_lo && masked_mags[best_bin - 1] > peak_energy) {
        peak_energy = masked_mags[best_bin - 1];
        local_peak_bin = best_bin - 1;
    }
    if (best_bin < win_hi && masked_mags[best_bin + 1] > peak_energy) {
        peak_energy = masked_mags[best_bin + 1];
        local_peak_bin = best_bin + 1;
    }

    st->qrm_collision = 0;
    for (int offset = 5; offset <= 12; offset++) {
        int b_lo = best_bin - offset;
        int b_hi = best_bin + offset;
        if (b_lo >= 0 && masked_mags[b_lo] > local_noise[b_lo] * 4.0 && masked_mags[b_lo] > peak_energy * 0.45) {
            st->qrm_collision = 1;
        }
        if (b_hi < NUM_BINS && masked_mags[b_hi] > local_noise[b_hi] * 4.0 && masked_mags[b_hi] > peak_energy * 0.45) {
            st->qrm_collision = 1;
        }
    }
    double raw_snr = (peak_energy > MIN_ABS_MAG) ? (peak_energy / local_noise[local_peak_bin]) : 0.0;
    *out_eff_snr = raw_snr;

    if (raw_snr > (st->verified ? 5.2 : 4.5)) {
        double z_hz = interpolate_subbin_hz(masked_mags, local_peak_bin);
        if (fabs(z_hz - st->kf_freq_hz) < 75.0) {
            kalman_update_freq(st, z_hz, dt_s);
        }
    } else {
        st->kf_freq_hz += st->kf_drift_hz_s * dt_s;
    }
}
