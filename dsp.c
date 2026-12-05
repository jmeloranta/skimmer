#include "dsp.h"
#include "morse.h"
#include <string.h>
#include <math.h>

void mask_guard_band(double *mags, int center_bin) {
    int g_bins = GUARD_BINS; // +/- 9 bins (+/- 105.5 Hz) Hann main-lobe zone; 165 Hz check blocks sidelobes
    for (int g = -g_bins; g <= g_bins; g++) {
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

    double instant_noise = estimate_band_noise(mags, NULL);
    double instant_local[NUM_BINS];
    estimate_local_band_noise(mags, instant_local, instant_noise);

    if (state->avg_noise_floor == 0.0) {
        state->avg_noise_floor = instant_noise;
        memcpy(state->local_noise_floor, instant_local, sizeof(state->local_noise_floor));
    }

    double effective_sql = state->squelch_snr + (state->auto_squelch ? state->dyn_squelch_offset : 0.0);
    if (effective_sql > 15.0) effective_sql = 15.0;

    double dt_s = step_ms / 1000.0;

    int hot_bins = 0;
    for (int b = 0; b < NUM_BINS; b++) {
        if (mags[b] > state->local_noise_floor[b] * 3.5) hot_bins++;
    }
    if (hot_bins > (NUM_BINS * 3) / 4 && state->avg_noise_floor > 0.1 && state->consecutive_blanked < 2) {
        state->nb_blanked_frames++;
        state->consecutive_blanked++;
        state->avg_noise_floor = (0.85 * state->avg_noise_floor) + (0.15 * instant_noise);
        for (int b = 0; b < NUM_BINS; b++) {
            state->local_noise_floor[b] = (0.85 * state->local_noise_floor[b]) + (0.15 * instant_local[b]);
        }
        for (int i = 0; i < MAX_STATIONS; i++) {
            if (state->stations[i].active) {
                process_station_morse(state, &state->stations[i], state->stations[i].is_tone_active, step_ms);
            }
        }
        return;
    }
    state->consecutive_blanked = 0;

    state->avg_noise_floor = (0.92 * state->avg_noise_floor) + (0.08 * instant_noise);
    for (int b = 0; b < NUM_BINS; b++) {
        state->local_noise_floor[b] = (0.92 * state->local_noise_floor[b]) + (0.08 * instant_local[b]);
    }

    // Merge/prune duplicate trackers that have drifted within 125 Hz of an older tracker
    for (int i = 0; i < MAX_STATIONS; i++) {
        if (!state->stations[i].active) continue;
        for (int j = i + 1; j < MAX_STATIONS; j++) {
            if (!state->stations[j].active) continue;
            if (fabs(state->stations[i].kf_freq_hz - state->stations[j].kf_freq_hz) < 125.0) {
                if (state->stations[i].verified && !state->stations[j].verified) {
                    state->stations[j].active = 0;
                } else if (!state->stations[i].verified && state->stations[j].verified) {
                    state->stations[i].active = 0;
                } else if (state->stations[i].track_id < state->stations[j].track_id) {
                    flush_station_log(state, &state->stations[j]);
                    state->stations[j].active = 0;
                } else {
                    flush_station_log(state, &state->stations[i]);
                    state->stations[i].active = 0;
                }
            }
        }
    }

    double residual_mags[NUM_BINS];
    memcpy(residual_mags, mags, sizeof(mags));

    for (int i = 0; i < MAX_STATIONS; i++) {
        StationTracker *st = &state->stations[i];
        if (!st->active || !st->verified) continue;

        double fft_snr = 0.0;
        update_station_frequency(st, residual_mags, state->local_noise_floor, dt_s, &fft_snr);
        if (detect_adjacent_station_qrm(state, i)) {
            st->qrm_collision = 1;
        }
        double corr_snr = eval_station_correlator_snr(state, st, dt_s);
        int tone_detected = bayesian_tone_detect(st, corr_snr, effective_sql);
        if (tone_detected || st->last_frame_snr == 0.0) {
            st->last_frame_snr = corr_snr;
        }
        process_station_morse(state, st, tone_detected, step_ms);

        mask_guard_band(residual_mags, st->tracked_bin);
    }

    for (int i = 0; i < MAX_STATIONS; i++) {
        StationTracker *st = &state->stations[i];
        if (!st->active || st->verified) continue;

        double fft_snr = 0.0;
        update_station_frequency(st, residual_mags, state->local_noise_floor, dt_s, &fft_snr);
        if (detect_adjacent_station_qrm(state, i)) {
            st->qrm_collision = 1;
        }
        double corr_snr = eval_station_correlator_snr(state, st, dt_s);
        int tone_detected = bayesian_tone_detect(st, corr_snr, effective_sql);
        if (tone_detected || st->last_frame_snr == 0.0) {
            st->last_frame_snr = corr_snr;
        }
        process_station_morse(state, st, tone_detected, step_ms);

        if (st->active) {
            mask_guard_band(residual_mags, st->tracked_bin);
        }
    }

    double res_p75 = 0.0;
    double res_noise = estimate_band_noise(residual_mags, &res_p75);
    double roughness = res_p75 / res_noise;
    double target_offset = (roughness - 1.75) * 1.4;
    if (target_offset < 0.0) target_offset = 0.0;
    if (target_offset > 3.5) target_offset = 3.5;
    state->dyn_squelch_offset = (0.998 * state->dyn_squelch_offset) + (0.002 * target_offset);

    for (int b = 0; b < NUM_BINS; b++) {
        double inst_snr = mags[b] / state->local_noise_floor[b];
        if (inst_snr > 12.0) inst_snr = 12.0;
        state->acq_accum[b] = (0.55 * state->acq_accum[b]) + (0.45 * inst_snr);
    }

    double rel_floor = band_max_mag * 0.05;
    double sql_scale = effective_sql / 3.8;
    for (int attempt = 0; attempt < MAX_STATIONS; attempt++) {
        int peak_bin = -1;
        double best_score = 0.0;
        for (int b = 5; b < NUM_BINS - 5; b++) {
            double inst_snr = residual_mags[b] / state->local_noise_floor[b];
            int strong_onset = (inst_snr >= (4.40 * sql_scale) && state->acq_accum[b] >= (2.20 * sql_scale));
            int weak_sustained = (inst_snr >= (3.85 * sql_scale) && state->acq_accum[b] >= (3.10 * sql_scale));

            if (!strong_onset && !weak_sustained) continue;

            if (residual_mags[b] < residual_mags[b - 1] ||
                residual_mags[b] < residual_mags[b + 1]) continue;

            double score = inst_snr;
            if (residual_mags[b] > rel_floor && score > best_score) {
                if (residual_mags[b] > residual_mags[b - 5] * 1.45 &&
                    residual_mags[b] > residual_mags[b + 5] * 1.45) {
                    best_score = score;
                    peak_bin = b;
                }
            }
        }

        if (peak_bin < 0 || residual_mags[peak_bin] <= (MIN_ABS_MAG * 0.45)) {
            break;
        }

        double cand_hz = bin_to_hz(peak_bin);
        int too_close = 0;
        for (int j = 0; j < MAX_STATIONS; j++) {
            if (!state->stations[j].active) continue;
            if (fabs(cand_hz - state->stations[j].kf_freq_hz) < 165.0) {
                if (!state->stations[j].verified && state->stations[j].early_buf_len == 0 &&
                    !state->stations[j].is_tone_active &&
                    best_score > state->stations[j].last_frame_snr * 1.5) {
                    state->stations[j].active = 0;
                } else {
                    too_close = 1;
                    break;
                }
            }
        }

        if (!too_close) {
            int slot = -1;
            for (int s = 0; s < MAX_STATIONS; s++) {
                if (!state->stations[s].active) {
                    slot = s;
                    break;
                }
            }
            if (slot < 0) {
                double worst_snr = best_score * 0.85;
                for (int s = 0; s < MAX_STATIONS; s++) {
                    if (!state->stations[s].verified && !state->stations[s].is_tone_active &&
                        state->stations[s].last_frame_snr < worst_snr) {
                        worst_snr = state->stations[s].last_frame_snr;
                        slot = s;
                    }
                }
            }

            if (slot >= 0) {
                init_tracker(&state->stations[slot], state->next_track_id++, peak_bin, residual_mags);
                if (state->debug_elements) {
                    fprintf(stderr, "[ACQ TRK %02d] bin=%d (%.1f Hz) inst_snr=%.2f acq=%.2f local_nf=%.2f\n",
                            state->stations[slot].track_id, peak_bin, state->stations[slot].kf_freq_hz,
                            best_score, state->acq_accum[peak_bin], state->local_noise_floor[peak_bin]);
                }
                state->stations[slot].last_frame_snr = best_score;
                double lead_in_ms = (WIN_SIZE * 500.0) / SAMPLE_RATE;
                process_station_morse(state, &state->stations[slot], 1, step_ms + lead_in_ms);
}
}
mask_guard_band(residual_mags, peak_bin);
}
}
