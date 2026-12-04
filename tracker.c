#include "dsp.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

double eval_station_correlator_snr(const DecoderState *state, StationTracker *st, double dt_s) {
    double dphi = (2.0 * M_PI * st->kf_freq_hz) / SAMPLE_RATE;

    st->iq_phase += dphi * HOP_SIZE;
    st->iq_phase = fmod(st->iq_phase, 2.0 * M_PI);
    if (st->iq_phase < 0.0) st->iq_phase += 2.0 * M_PI;

    double w_step_r = cos(dphi);
    double w_step_i = -sin(dphi);

    double w_r = cos(st->iq_phase);
    double w_i = -sin(st->iq_phase);
    double sum_i = 0.0;
    double sum_q = 0.0;

    double pre_contrast = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
    int use_long_win = st->verified && st->early_redecoded &&
                       (st->est_dot_ms >= 80.0 || (st->est_dot_ms >= 54.0 && pre_contrast < 6.5));
    if (use_long_win) {
        for (int n = 0; n < CORR_WIN_SIZE; n++) {
            double x = state->corr_ring[n] * state->corr_hann_window[n];
            sum_i += x * w_r;
            sum_q += x * w_i;

            double next_w_r = w_r * w_step_r - w_i * w_step_i;
            w_i = w_r * w_step_i + w_i * w_step_r;
            w_r = next_w_r;
        }
        sum_i /= 1.41421356237;
        sum_q /= 1.41421356237;
    } else {
        for (int n = 0; n < WIN_SIZE; n++) {
            double x = state->sample_ring[n] * state->hann_window[n];
            sum_i += x * w_r;
            sum_q += x * w_i;

            double next_w_r = w_r * w_step_r - w_i * w_step_i;
            w_i = w_r * w_step_i + w_i * w_step_r;
            w_r = next_w_r;
        }
    }

    double mag = sqrt(sum_i * sum_i + sum_q * sum_q);
    double band_noise_floor = state->avg_noise_floor;

    if (st->env_low <= 1e-6) {
        st->env_low = band_noise_floor;
    }

    if (!st->is_tone_active && mag < band_noise_floor * 1.6) {
        st->env_low = 0.92 * st->env_low + 0.08 * mag;
    }
    if (st->env_low < band_noise_floor * 0.90) {
        st->env_low = band_noise_floor * 0.90;
    }

    int hold_target = (int)(st->est_dot_ms * 4.0 / (dt_s * 1000.0));
    if (hold_target < 12) hold_target = 12;

    if (mag > st->env_high) {
        st->env_high = 0.55 * st->env_high + 0.45 * mag;
        st->env_hold_frames = hold_target;
    } else if (st->is_tone_active && mag > st->env_low * 2.2) {
        st->env_high = 0.92 * st->env_high + 0.08 * mag;
        st->env_hold_frames = hold_target;
    } else if (st->env_hold_frames > 0) {
        st->env_hold_frames--;
    } else {
        st->env_high *= 0.992;
    }
    if (st->env_high < st->env_low * 3.0) {
        st->env_high = st->env_low * 3.0;
    }

    double local_snr = (mag > 0.2) ? (mag / st->env_low) : 0.0;

    if (st->verified && local_snr > 4.3) {
        if (st->has_prev_iq) {
            double dot_iq   = (sum_i * st->prev_iq_i) + (sum_q * st->prev_iq_q);
            double cross_iq = (sum_q * st->prev_iq_i) - (sum_i * st->prev_iq_q);
            double err_rad  = atan2(cross_iq, dot_iq);
            double freq_err_hz = err_rad / (2.0 * M_PI * dt_s);

            if (fabs(freq_err_hz) < 12.0) {
                double target_hz = st->kf_freq_hz + freq_err_hz;
                double anchor_hz = bin_to_hz(st->anchor_bin);
                if (fabs(target_hz - anchor_hz) <= 45.0) {
                    kalman_update_freq(st, target_hz, dt_s);
                }
            }
        }
        st->prev_iq_i = sum_i;
        st->prev_iq_q = sum_q;
        st->has_prev_iq = 1;
    } else {
        st->has_prev_iq = 0;
    }

    double contrast = st->env_high / st->env_low;
    if (contrast > 5.5 && mag > st->env_low * 2.2 && mag > 0.25) {
        double exp_hi = (contrast > 8.5) ? 0.35 : 0.46;
        double slicer = pow(st->env_high, exp_hi) * pow(st->env_low, 1.0 - exp_hi);
        double qsb_snr = (mag / slicer) * state->squelch_snr;
        return (local_snr > qsb_snr) ? local_snr : qsb_snr;
    }

    return local_snr;
}

void kalman_update_freq(StationTracker *st, double z_hz, double dt_s) {
    double f_pred = st->kf_freq_hz + st->kf_drift_hz_s * dt_s;
    double d_pred = st->kf_drift_hz_s;

    const double q_freq  = 0.25;
    const double q_drift = 0.02;

    double p00 = st->kf_p00 + dt_s * (st->kf_p10 + st->kf_p01 + dt_s * st->kf_p11) + q_freq * dt_s;
    double p01 = st->kf_p01 + dt_s * st->kf_p11;
    double p10 = st->kf_p10 + dt_s * st->kf_p11;
    double p11 = st->kf_p11 + q_drift * dt_s;

    const double r_meas = 3.2;
    double y = z_hz - f_pred;
    double s = p00 + r_meas;
    double k0 = p00 / s;
    double k1 = p10 / s;

    st->kf_freq_hz    = f_pred + k0 * y;
    st->kf_drift_hz_s = d_pred + k1 * y;

    if (st->kf_drift_hz_s > 15.0)  st->kf_drift_hz_s = 15.0;
    if (st->kf_drift_hz_s < -15.0) st->kf_drift_hz_s = -15.0;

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
    st->kf_p00 = 4.0;
    st->kf_p11 = 1.0;

    st->p_tone = 0.72;
    st->est_dot_ms = 65.0;
    st->est_char_gap_ms = 195.0;

    double sum = 0.0;
    for (int b = 0; b < NUM_BINS; b++) {
        double dist = abs(b - initial_bin);
        st->freq_belief[b] = (dist <= 4.0) ? exp(-0.5 * (dist / 1.2) * (dist / 1.2)) : 0.0;
        sum += st->freq_belief[b];
    }
    if (sum > 0.0) {
        for (int b = 0; b < NUM_BINS; b++) st->freq_belief[b] /= sum;
    }
}

void update_station_frequency(StationTracker *st, const double *masked_mags, double noise_floor, double dt_s, double *out_eff_snr) {
    int win_lo = st->anchor_bin - 4;
    int win_hi = st->anchor_bin + 4;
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
        double snr = masked_mags[b] / noise_floor;
        double likelihood = (masked_mags[b] > MIN_ABS_MAG && snr > 3.0) ? exp((snr - 3.0) * 0.55) : 1.0;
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
        int b_lo = st->anchor_bin - offset;
        int b_hi = st->anchor_bin + offset;
        if (b_lo >= 0 && masked_mags[b_lo] > noise_floor * 4.0 && masked_mags[b_lo] > peak_energy * 0.45) {
            st->qrm_collision = 1;
        }
        if (b_hi < NUM_BINS && masked_mags[b_hi] > noise_floor * 4.0 && masked_mags[b_hi] > peak_energy * 0.45) {
            st->qrm_collision = 1;
        }
    }
    double raw_snr = (peak_energy > MIN_ABS_MAG) ? (peak_energy / noise_floor) : 0.0;
    *out_eff_snr = raw_snr;
    if (!st->verified && raw_snr > 4.2) {
        double z_hz = interpolate_subbin_hz(masked_mags, local_peak_bin);
        kalman_update_freq(st, z_hz, dt_s);
    } else {
        st->kf_freq_hz += st->kf_drift_hz_s * dt_s;
    }
}

int bayesian_tone_detect(StationTracker *st, double snr, double squelch_snr) {
    const double p_stay_on = 0.81;
    const double p_turn_on = 0.19;

    double eff_squelch = st->qrm_collision ? (squelch_snr * 1.32) : squelch_snr;
    double prior_on = (st->p_tone * p_stay_on) + ((1.0 - st->p_tone) * p_turn_on);
    double contrast = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
    double off_factor = (contrast > 6.0) ? 0.65 : 0.78;
    double thresh = st->is_tone_active ? (eff_squelch * off_factor) : eff_squelch;

    double likelihood_on  = 1.0 / (1.0 + exp(-(snr - thresh) * 1.6));
    double likelihood_off = 1.0 / (1.0 + exp((snr - (thresh - 0.5)) * 1.6));

    double num = likelihood_on * prior_on;
    double den = num + (likelihood_off * (1.0 - prior_on));
    st->p_tone = num / den;

    int raw_decision = st->is_tone_active ? (st->p_tone > 0.45) : (st->p_tone > 0.72);

    for (int h = 0; h < 4; h++) {
        st->tone_hist[h] = st->tone_hist[h + 1];
    }
    st->tone_hist[4] = raw_decision;

    if (st->early_redecoded && st->est_dot_ms >= 52.0) {
        int sum5 = st->tone_hist[0] + st->tone_hist[1] + st->tone_hist[2] +
                   st->tone_hist[3] + st->tone_hist[4];
        return sum5 >= 3;
    } else {
        int sum3 = st->tone_hist[2] + st->tone_hist[3] + st->tone_hist[4];
        return sum3 >= 2;
    }
}
