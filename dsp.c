#include "dsp.h"
#include "morse.h"
#include <string.h>
#include <math.h>

void mask_guard_band(double *mags, int center_bin) {
    for (int g = -GUARD_BINS; g <= GUARD_BINS; g++) {
        int idx = center_bin + g;
        if (idx >= 0 && idx < NUM_BINS) {
            mags[idx] = 0.0;
        }
    }
}

static int detect_adjacent_station_qrm(const DecoderState *state, int idx) {
    const StationTracker *st = &state->stations[idx];
    for (int j = 0; j < MAX_STATIONS; j++) {
        if (j != idx && state->stations[j].active && state->stations[j].verified &&
            fabs(state->stations[j].kf_freq_hz - st->kf_freq_hz) < 200.0) {
            return 1;
        }
    }
    return 0;
}

void process_fft_frame(DecoderState *state, double step_ms) {
    double real[FFT_SIZE];
    double imag[FFT_SIZE];
    memset(real, 0, sizeof(real));
    memset(imag, 0, sizeof(imag));

    for (int i = 0; i < WIN_SIZE; i++) {
        real[i] = state->sample_ring[i] * state->hann_window[i];
    }

    fft_radix2(real, imag, FFT_SIZE);

    double mags[NUM_BINS];
    double band_max_mag = 0.0;
    for (int b = 0; b < NUM_BINS; b++) {
        int fft_idx = MIN_BIN + b;
        mags[b] = sqrt(real[fft_idx] * real[fft_idx] + imag[fft_idx] * imag[fft_idx]);
        if (mags[b] > band_max_mag) band_max_mag = mags[b];

        if (mags[b] > state->display_spectrum[b]) {
            state->display_spectrum[b] = mags[b];
        } else {
            state->display_spectrum[b] = (0.72 * state->display_spectrum[b]) + (0.28 * mags[b]);
        }
    }

    double instant_noise = estimate_band_noise(mags);
    if (state->avg_noise_floor == 0.0) {
        state->avg_noise_floor = instant_noise;
    }

    double dt_s = step_ms / 1000.0;

    int hot_bins = 0;
    for (int b = 0; b < NUM_BINS; b++) {
        if (mags[b] > state->avg_noise_floor * 3.5) hot_bins++;
    }
    if (hot_bins > (NUM_BINS * 3) / 4 && state->avg_noise_floor > 0.1 && state->consecutive_blanked < 20) {
        state->nb_blanked_frames++;
        state->consecutive_blanked++;
        for (int i = 0; i < MAX_STATIONS; i++) {
            if (state->stations[i].active) {
                process_station_morse(state, &state->stations[i], state->stations[i].is_tone_active, step_ms);
            }
        }
        return;
    }
    state->consecutive_blanked = 0;

    state->avg_noise_floor = (0.92 * state->avg_noise_floor) + (0.08 * instant_noise);

    double residual_mags[NUM_BINS];
    memcpy(residual_mags, mags, sizeof(mags));

    for (int i = 0; i < MAX_STATIONS; i++) {
        StationTracker *st = &state->stations[i];
        if (!st->active || !st->verified) continue;

        double fft_snr = 0.0;
        update_station_frequency(st, residual_mags, state->avg_noise_floor, dt_s, &fft_snr);
        if (detect_adjacent_station_qrm(state, i)) {
            st->qrm_collision = 1;
        }
        double corr_snr = eval_station_correlator_snr(state, st, dt_s);
        st->last_frame_snr = corr_snr;
        int tone_detected = bayesian_tone_detect(st, corr_snr, state->squelch_snr);
        process_station_morse(state, st, tone_detected, step_ms);

        mask_guard_band(residual_mags, st->anchor_bin);
        mask_guard_band(residual_mags, st->tracked_bin);
    }

    for (int i = 0; i < MAX_STATIONS; i++) {
        StationTracker *st = &state->stations[i];
        if (!st->active || st->verified) continue;

        double fft_snr = 0.0;
        update_station_frequency(st, residual_mags, state->avg_noise_floor, dt_s, &fft_snr);
        if (detect_adjacent_station_qrm(state, i)) {
            st->qrm_collision = 1;
        }
        double corr_snr = eval_station_correlator_snr(state, st, dt_s);
        st->last_frame_snr = corr_snr;
        int tone_detected = bayesian_tone_detect(st, corr_snr, state->squelch_snr);
        process_station_morse(state, st, tone_detected, step_ms);

        if (st->active) {
            mask_guard_band(residual_mags, st->anchor_bin);
            mask_guard_band(residual_mags, st->tracked_bin);
        }
    }

    for (int b = 0; b < NUM_BINS; b++) {
        double inst_snr = mags[b] / state->avg_noise_floor;
        if (inst_snr > 12.0) inst_snr = 12.0;
        state->acq_accum[b] = (0.85 * state->acq_accum[b]) + (0.15 * inst_snr);
    }

    double rel_floor = band_max_mag * 0.05;
    for (int i = 0; i < MAX_STATIONS; i++) {
        if (state->stations[i].active) continue;

        int peak_bin = -1;
        double best_score = 0.0;
        for (int b = 3; b < NUM_BINS - 3; b++) {
            double inst_snr = residual_mags[b] / state->avg_noise_floor;
	    int strong_onset = (inst_snr >= 4.35 && state->acq_accum[b] >= 2.10);
	    int weak_sustained = (inst_snr >= 3.40 && state->acq_accum[b] >= 2.35);

            if (!strong_onset && !weak_sustained) continue;

            if (residual_mags[b] < residual_mags[b - 1] ||
                residual_mags[b] < residual_mags[b + 1]) continue;

            double score = inst_snr;
            if (residual_mags[b] > rel_floor && score > best_score) {
                if (residual_mags[b] > residual_mags[b - 3] * 1.35 &&
                    residual_mags[b] > residual_mags[b + 3] * 1.35) {
                    best_score = score;
                    peak_bin = b;
                }
            }
        }

        if (peak_bin >= 0 && residual_mags[peak_bin] > (MIN_ABS_MAG * 0.45)) {
            double cand_hz = bin_to_hz(peak_bin);
            int too_close = 0;
            for (int j = 0; j < MAX_STATIONS; j++) {
                if (state->stations[j].active && fabs(cand_hz - state->stations[j].kf_freq_hz) < 135.0) {
                    too_close = 1;
                    break;
                }
            }

            if (!too_close) {
                init_tracker(&state->stations[i], state->next_track_id++, peak_bin, residual_mags);
                state->stations[i].tone_hist[0] = 0;
                state->stations[i].tone_hist[1] = 0;
                state->stations[i].tone_hist[2] = 1;
                state->stations[i].tone_hist[3] = 1;
                state->stations[i].tone_hist[4] = 1;
                state->stations[i].last_frame_snr = best_score;
                double lead_in_ms = (WIN_SIZE * 250.0) / SAMPLE_RATE;
                process_station_morse(state, &state->stations[i], 1, step_ms + lead_in_ms);
            }
            mask_guard_band(residual_mags, peak_bin);
        } else {
            break;
        }
    }
}
