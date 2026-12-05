#include "morse_internal.h"
#include <stdlib.h>

#define HANN_STRETCH_SHORT_MS 11.5
#define HANN_STRETCH_LONG_MS  15.5

static double interpolate_edge_fraction(double p0, double p1, int rising) {
    double mid = 0.55;
    double denom = rising ? (p1 - p0) : (p0 - p1);
    double frac = 0.5;
    if (denom > 1e-4) {
        frac = rising ? ((p1 - mid) / denom) : ((p0 - mid) / denom);
    }
    if (frac < 0.15) frac = 0.15;
    if (frac > 0.85) frac = 0.85;
    return frac;
}

static void update_farnsworth_char_gap(StationTracker *st, double gap_ms) {
    if (!st || st->est_dot_ms <= 1.0) return;
    double min_cgap = st->est_dot_ms * 2.2;
    double max_cgap = st->est_dot_ms * 5.2;
    if (gap_ms < min_cgap || gap_ms > max_cgap) return;

    st->gap_hist[st->gap_hist_idx] = gap_ms;
    st->gap_hist_idx = (st->gap_hist_idx + 1) % ELEM_HIST_LEN;
    if (st->gap_hist_count < ELEM_HIST_LEN) st->gap_hist_count++;

    if (st->gap_hist_count >= 3) {
        double sorted[ELEM_HIST_LEN];
        for (int k = 0; k < st->gap_hist_count; k++) sorted[k] = st->gap_hist[k];
        qsort(sorted, st->gap_hist_count, sizeof(double), compare_doubles);
        double med = sorted[st->gap_hist_count / 2];
        if (med < st->est_dot_ms * 3.0) med = st->est_dot_ms * 3.0;
        if (med > st->est_dot_ms * 4.5) med = st->est_dot_ms * 4.5;
        st->est_char_gap_ms = 0.75 * st->est_char_gap_ms + 0.25 * med;
    }
}

static double get_word_gap_threshold(const StationTracker *st) {
    double std_thresh = st->est_dot_ms * 4.50;
    double farn_thresh = st->est_char_gap_ms * 1.45;
    return (farn_thresh > std_thresh) ? farn_thresh : std_thresh;
}

void process_station_morse(DecoderState *state, StationTracker *st, int tone_detected, double step_ms) {
    if (!st || !st->active) return;

    if (tone_detected) {
        if (!st->is_tone_active) {
            double on_frac = interpolate_edge_fraction(st->prev_p_tone, st->p_tone, 1);
            double on_ms = step_ms * on_frac;
            double off_ms = step_ms - on_ms;

            st->is_tone_active = 1;
            st->pending_gap_ms = st->silence_ms + off_ms;
            st->silence_ms = 0.0;
            st->active_ms = on_ms;

            if (st->verified && st->pending_gap_ms >= 1100.0) {
                st->env_high = 0.0;
                st->env_hold_frames = 0;
            }

            if (st->verified && st->early_redecoded && st->pending_gap_ms >= 1400.0) {
                if (st->viterbi_len > 0) {
                    flush_viterbi_window(state, st, 1);
                }
                st->last_callsign[0] = '\0';
                if (st->pending_gap_ms >= 3200.0) {
                    st->early_redecoded = 0;
                    st->early_buf_len = 0;
                    st->locked_dot_ms = 0.0;
                    st->dot_hist_count = 0;
                    st->dot_hist_idx = 0;
                    st->gap_hist_count = 0;
                    st->gap_hist_idx = 0;
                }
            }

            if (st->pending_gap_ms >= st->est_dot_ms * 2.0) {
                st->sym_idx = 0;
                st->current_symbol[0] = '\0';
            }
        } else {
            st->active_ms += step_ms;
        }
        st->time_since_last_tone = 0.0;
    } else {
        if (st->is_tone_active) {
            double active_frac = interpolate_edge_fraction(st->prev_p_tone, st->p_tone, 0);
            double on_ms = step_ms * active_frac;
            double off_ms = step_ms - on_ms;

            st->is_tone_active = 0;
            double raw_dur = st->active_ms + on_ms;
            double gap = st->pending_gap_ms;
            st->active_ms = 0.0;
            st->silence_ms = off_ms;

            double min_valid_dur = st->early_redecoded ? (st->est_dot_ms * 0.48) : 20.0;
            if (min_valid_dur < 20.0) min_valid_dur = 20.0;

            if (raw_dur >= min_valid_dur) {
                int use_long_win = (st->verified && st->early_redecoded &&
                                    (st->est_dot_ms >= 75.0 || (st->qrm_collision && st->est_dot_ms >= 38.0)));
                double base_stretch = use_long_win ? HANN_STRETCH_LONG_MS : HANN_STRETCH_SHORT_MS;
                double max_prop = st->est_dot_ms * 0.17;
                double stretch = (base_stretch < max_prop) ? base_stretch : max_prop;

                double contrast = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
                double snr_scale = (contrast - 2.8) / 3.5;
                if (snr_scale < 0.0) snr_scale = 0.0;
                if (snr_scale > 1.0) snr_scale = 1.0;
                stretch *= snr_scale;

                double dur = raw_dur - stretch;
                if (st->verified && gap >= 380.0) {
                    double tx_boost = (st->est_dot_ms * 0.14 < 4.5) ? (st->est_dot_ms * 0.14) : 4.5;
                    dur += tx_boost;
                }
                if (dur < 14.0) dur = 14.0;

                if (st->sym_idx < (int)sizeof(st->current_symbol) - 1) {
                    st->current_symbol[st->sym_idx++] = bayesian_classify_element(st, dur);
                    st->current_symbol[st->sym_idx] = '\0';
                }

                if (st->early_buf_len < 32) {
                    st->early_elem_durs[st->early_buf_len] = dur;
                    st->early_elem_gaps[st->early_buf_len] = gap;
                    st->early_buf_len++;
                }

                int just_redecoded = 0;
                if (!st->early_redecoded) {
                    if ((st->early_buf_len >= 6 && gap >= st->est_dot_ms * 3.1) ||
                        st->early_buf_len >= 12) {
                        redecode_early_characters(state, st);
                        just_redecoded = 1;
                    }
                } else {
                    double dah_ref = (st->est_dah_ms > st->est_dot_ms * 2.0) ? st->est_dah_ms : (st->est_dot_ms * 3.0);
                    if (dur >= st->est_dot_ms * 0.68 && dur <= st->est_dot_ms * 1.40) {
                        update_median_speed(st, dur);
                    } else if (dur >= dah_ref * 0.82 && dur <= dah_ref * 1.25) {
                        update_median_speed(st, dur * (st->est_dot_ms / dah_ref));
                    }
                    update_farnsworth_char_gap(st, gap);
                }

                if (!just_redecoded) {
                    double word_gap_thresh = get_word_gap_threshold(st);
                    if (st->viterbi_len > 0 && gap >= word_gap_thresh) {
                        flush_viterbi_window(state, st, 1);
                    } else if (st->viterbi_len >= 28 && gap >= st->est_dot_ms * 2.25) {
                        flush_viterbi_window(state, st, 0);
                    } else if (st->viterbi_len >= 31) {
                        flush_viterbi_window(state, st, 0);
                    }

                    if (st->viterbi_len == 0) {
                        st->viterbi_lead_gap_ms = gap;
                    }
                    if (st->viterbi_len < 32) {
                        st->viterbi_durs[st->viterbi_len] = dur;
                        st->viterbi_gaps[st->viterbi_len] = gap;
                        st->viterbi_len++;
                    }
                }
            }
        } else {
            st->silence_ms += step_ms;
            st->time_since_last_tone += step_ms;

            if (st->sym_idx > 0 && st->silence_ms >= st->est_dot_ms * 2.3) {
                st->sym_idx = 0;
                st->current_symbol[0] = '\0';
            }

            if (!st->early_redecoded && st->early_buf_len >= 6 &&
                st->silence_ms >= st->est_dot_ms * 3.1) {
                redecode_early_characters(state, st);
            }

            double silence_flush_thresh = get_word_gap_threshold(st) + (st->est_dot_ms * 0.25);
            if (st->viterbi_len > 0 && st->silence_ms >= silence_flush_thresh) {
                int is_isolated_blip = (st->viterbi_len == 1 &&
                                        st->viterbi_lead_gap_ms > 1500.0 &&
                                        st->viterbi_durs[0] < st->est_dot_ms * 1.75);
                if (!is_isolated_blip) {
                    flush_viterbi_window(state, st, 1);
                } else {
                    st->viterbi_len = 0;
                }
            }
        }

        double timeout_ms = st->verified ? TRACKER_TIMEOUT_MS
                          : ((st->early_buf_len == 0) ? 220.0 : CANDIDATE_TIMEOUT_MS);
        if (st->time_since_last_tone >= timeout_ms) {
            flush_station_log(state, st);
            st->active = 0;
        }
    }
}
