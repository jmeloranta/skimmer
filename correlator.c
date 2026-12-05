#include "dsp.h"
#include <math.h>

double eval_station_correlator_snr(const DecoderState *state, StationTracker *st, double dt_s) {
    double dphi = (2.0 * M_PI * st->kf_freq_hz) / SAMPLE_RATE;

    st->iq_phase += dphi * HOP_SIZE;
    st->iq_phase = fmod(st->iq_phase, 2.0 * M_PI);
    if (st->iq_phase < 0.0) st->iq_phase += 2.0 * M_PI;

    double w_step_r = cos(dphi);
    double w_step_i = -sin(dphi);

    int use_long_win = (st->verified && st->early_redecoded && st->est_dot_ms >= 75.0);

    if (use_long_win != st->prev_long_win) {
        st->has_prev_iq = 0;
        st->prev_long_win = use_long_win;
    }

    double sum_i = 0.0;
    double sum_q = 0.0;

    if (use_long_win) {
        double start_phase = st->iq_phase - dphi * (CORR_WIN_SIZE - WIN_SIZE);
        double w_r = cos(start_phase);
        double w_i = -sin(start_phase);

        int idx = state->corr_head;
        for (int n = 0; n < CORR_WIN_SIZE; n++) {
            double x = state->corr_ring[idx] * state->corr_hann_window[n];
            sum_i += x * w_r;
            sum_q += x * w_i;

            double next_w_r = w_r * w_step_r - w_i * w_step_i;
            w_i = w_r * w_step_i + w_i * w_step_r;
            w_r = next_w_r;

            idx++;
            if (idx >= CORR_WIN_SIZE) idx = 0;
        }
        double scale = (double)WIN_SIZE / (double)CORR_WIN_SIZE;
        sum_i *= scale;
        sum_q *= scale;
    } else {
        double w_r = cos(st->iq_phase);
        double w_i = -sin(st->iq_phase);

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
    int b_idx = st->tracked_bin;
    if (b_idx < 0) b_idx = 0;
    if (b_idx >= NUM_BINS) b_idx = NUM_BINS - 1;
    double band_noise_floor = state->local_noise_floor[b_idx];
    if (band_noise_floor < 1e-4) band_noise_floor = state->avg_noise_floor;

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

    if (st->env_high <= 1e-6) {
        st->env_high = mag;
        st->env_hold_frames = hold_target;
    } else if (mag > st->env_high) {
        st->env_high = 0.55 * st->env_high + 0.45 * mag;
        st->env_hold_frames = hold_target;
    } else if (st->is_tone_active && mag > st->env_low * 2.2) {
        st->env_high = 0.90 * st->env_high + 0.10 * mag;
        st->env_hold_frames = hold_target;
    } else if (st->env_hold_frames > 0) {
        st->env_hold_frames--;
    } else {
        st->env_high *= 0.975;
    }
    if (st->env_high < st->env_low * 3.0) {
        st->env_high = st->env_low * 3.0;
    }

    double min_mag_gate = band_noise_floor * 0.5;
    double local_snr = (mag > min_mag_gate) ? (mag / st->env_low) : 0.0;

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
    if (contrast > 5.5 && mag > st->env_low * 2.2 && mag > min_mag_gate) {
        double slicer = sqrt(st->env_high * st->env_low);
        double qsb_snr = (mag / slicer) * 3.8;
        return (local_snr > qsb_snr) ? local_snr : qsb_snr;
    }

    return local_snr;
}

int bayesian_tone_detect(StationTracker *st, double snr, double squelch_snr) {
    double contrast = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
    int is_fast = (st->early_redecoded && st->est_dot_ms < 46.0);

    const double p_stay_on = is_fast ? 0.76 : 0.81;
    const double p_turn_on = is_fast ? 0.24 : 0.19;

    double eff_squelch = st->qrm_collision ? (squelch_snr * 1.32) : squelch_snr;
    if (!st->qrm_collision && st->verified && st->early_redecoded) {
        if (st->est_dot_ms >= 75.0) {
            eff_squelch *= 0.78;
        } else if (st->est_dot_ms >= 52.0 && contrast < 5.5) {
            eff_squelch *= 0.86;
        }
    }
    double prior_on = (st->p_tone * p_stay_on) + ((1.0 - st->p_tone) * p_turn_on);
    double off_factor = st->qrm_collision ? 0.88 : ((contrast > 6.0) ? 0.65 : 0.78);
    double thresh = st->is_tone_active ? (eff_squelch * off_factor) : eff_squelch;

    double likelihood_on  = 1.0 / (1.0 + exp(-(snr - thresh) * 1.6));
    double likelihood_off = 1.0 / (1.0 + exp((snr - (thresh - 0.5)) * 1.6));

    double num = likelihood_on * prior_on;
    double den = num + (likelihood_off * (1.0 - prior_on));
    st->p_tone = num / den;

    double on_thresh  = is_fast ? 0.62 : 0.72;
    double off_thresh = is_fast ? 0.48 : 0.45;
    int raw_decision = st->is_tone_active ? (st->p_tone > off_thresh) : (st->p_tone > on_thresh);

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
