#include "morse_internal.h"
#include <stdlib.h>
#include <string.h>

static double find_bimodal_timing(const double *durs, int count, double min_dot, double max_dot,
                                  double fallback_dot, double *out_dah) {
    double sorted[32];
    int n = 0;
    for (int i = 0; i < count && n < 32; i++) {
        if (durs[i] >= 20.0) sorted[n++] = durs[i];
    }
    if (n < 4) {
        if (out_dah) *out_dah = fallback_dot * 3.0;
        return fallback_dot;
    }
    qsort(sorted, n, sizeof(double), compare_doubles);

    double best_score = 1e18;
    double best_dot = fallback_dot;
    double best_dah = fallback_dot * 3.0;

    for (int split = 2; split <= n - 2; split++) {
        double sum_d = 0.0, sum_a = 0.0;
        for (int i = 0; i < split; i++) sum_d += sorted[i];
        for (int i = split; i < n; i++) sum_a += sorted[i];
        double mean_d = sum_d / split;
        double mean_a = sum_a / (n - split);

        if (mean_d < min_dot || mean_d > max_dot) continue;
        double ratio = mean_a / mean_d;
        if (ratio < 2.05 || ratio > 4.6) continue;

        double var = 0.0;
        for (int i = 0; i < split; i++) {
            double e = (sorted[i] - mean_d) / mean_d;
            var += e * e;
        }
        for (int i = split; i < n; i++) {
            double e = (sorted[i] - mean_a) / mean_a;
            var += e * e;
        }
        double score = (var / n) + (ratio - 3.0) * (ratio - 3.0) * 0.35;
        if (score < best_score) {
            best_score = score;
            best_dot = mean_d;
            double clamped_ratio = (ratio < 2.40) ? 2.40 : ((ratio > 3.60) ? 3.60 : ratio);
            best_dah = mean_d * clamped_ratio;
        }
    }
    if (out_dah) *out_dah = best_dah;
    return best_dot;
}

static void estimate_bimodal_dot_speed(StationTracker *st, const double *durs, int count) {
    if (count >= 6) {
        durs++;
        count--;
    }
    if (count < 4) return;

    double dah_est = 0.0;
    double best = find_bimodal_timing(durs, count, 24.0, 130.0, -1.0, &dah_est);
    if (best > 0.0) {
        st->est_dot_ms = best;
        st->est_dah_ms = dah_est;
        st->est_char_gap_ms = best * 3.0;
    } else {
        double sorted[32];
        int n = 0;
        for (int i = 0; i < count && n < 32; i++) if (durs[i] >= 20.0) sorted[n++] = durs[i];
        if (n >= 4) {
            qsort(sorted, n, sizeof(double), compare_doubles);
            double q25 = sorted[n / 4];
            if (q25 >= 24.0 && q25 <= 125.0) {
                st->est_dot_ms = q25;
                st->est_dah_ms = q25 * 3.0;
                st->est_char_gap_ms = q25 * 3.0;
            }
        }
    }
}

static void estimate_early_char_gap(StationTracker *st) {
    double cgaps[32];
    int ccount = 0;
    double min_cg = st->est_dot_ms * 2.2;
    double max_cg = st->est_dot_ms * 5.4;

    for (int i = 1; i < st->early_buf_len; i++) {
        double g = st->early_elem_gaps[i];
        if (g >= min_cg && g <= max_cg) {
            cgaps[ccount++] = g;
            if (st->gap_hist_count < ELEM_HIST_LEN) {
                st->gap_hist[st->gap_hist_idx] = g;
                st->gap_hist_idx = (st->gap_hist_idx + 1) % ELEM_HIST_LEN;
                st->gap_hist_count++;
            }
        }
    }
    if (ccount >= 1) {
        qsort(cgaps, ccount, sizeof(double), compare_doubles);
        double med = cgaps[ccount / 2];
        if (med > st->est_dot_ms * 4.8) med = st->est_dot_ms * 4.8;
        if (med > st->est_char_gap_ms) {
            st->est_char_gap_ms = med;
        }
    }
}

void redecode_early_characters(DecoderState *state, StationTracker *st) {
    if (!st || st->early_redecoded || st->early_buf_len < 6) return;

    estimate_bimodal_dot_speed(st, st->early_elem_durs, st->early_buf_len);
    estimate_early_char_gap(st);
    st->locked_dot_ms = st->est_dot_ms;

    if (!st->verified) {
        st->text_len = 0;
        st->rolling_text[0] = '\0';
        st->log_idx = 0;
        st->log_buf[0] = '\0';
        st->valid_elements = 0;
    }

    double word_durs[32], word_gaps[32];
    int wlen = 0;
    double lead_gap = st->early_elem_gaps[0];
    double word_gap_thresh = (st->est_char_gap_ms * 1.45 > st->est_dot_ms * 4.50)
                             ? (st->est_char_gap_ms * 1.45) : (st->est_dot_ms * 4.50);

    for (int i = 0; i < st->early_buf_len; i++) {
        if (i > 0 && st->early_elem_gaps[i] >= word_gap_thresh && wlen > 0) {
            char decoded_word[64];
            double local_dah = st->est_dah_ms;
            double local_dot = (wlen >= 7)
                ? find_bimodal_timing(word_durs, wlen, st->est_dot_ms * 0.62, st->est_dot_ms * 1.45, st->est_dot_ms, &local_dah)
                : st->est_dot_ms;
            double local_cgap = (local_dot == st->est_dot_ms) ? st->est_char_gap_ms : (local_dot * 3.0);
            if (local_dot == st->est_dot_ms) local_dah = st->est_dah_ms;
            viterbi_segment_elements(word_durs, word_gaps, wlen, local_dot, local_dah,
                                     local_cgap, lead_gap, decoded_word, sizeof(decoded_word));
            if (!(st->log_idx == 0 && wlen == 1 &&
                  (decoded_word[0] == 'E' || decoded_word[0] == 'T' || decoded_word[0] == '?'))) {
                emit_word_and_space(state, st, decoded_word, 1);
            }
            wlen = 0;
            lead_gap = st->early_elem_gaps[i];
        }
        if (wlen < 32) {
            word_durs[wlen] = st->early_elem_durs[i];
            word_gaps[wlen] = st->early_elem_gaps[i];
            wlen++;
        }
    }

    st->viterbi_len = 0;
    for (int i = 0; i < wlen && i < 32; i++) {
        st->viterbi_durs[i] = word_durs[i];
        st->viterbi_gaps[i] = word_gaps[i];
        st->viterbi_len++;
    }
    st->viterbi_lead_gap_ms = lead_gap;
    st->early_redecoded = 1;
}

void flush_viterbi_window(DecoderState *state, StationTracker *st, int add_word_space) {
    if (st->viterbi_len <= 0) {
        if (add_word_space && st->verified) {
            append_char_display(st, ' ');
            append_char_log(st, ' ');
        }
        return;
    }

    if (st->verified && st->viterbi_len == 1 &&
        st->viterbi_lead_gap_ms > st->est_dot_ms * 5.0 &&
        st->viterbi_durs[0] < st->est_dot_ms * 1.75) {
        st->viterbi_len = 0;
        return;
    }

    double word_dot = st->est_dot_ms;
    double word_dah = (st->est_dah_ms > st->est_dot_ms * 2.0) ? st->est_dah_ms : (st->est_dot_ms * 3.0);
    double word_cgap = st->est_char_gap_ms;
    if (st->viterbi_len >= 7) {
        double cand_dah = word_dah;
        double cand = find_bimodal_timing(st->viterbi_durs, st->viterbi_len,
                                          st->est_dot_ms * 0.62, st->est_dot_ms * 1.45, st->est_dot_ms, &cand_dah);
        if (cand != st->est_dot_ms) {
            word_dot = cand;
            word_dah = cand_dah;
            word_cgap = cand * 3.0;
            st->est_dot_ms = 0.70 * st->est_dot_ms + 0.30 * cand;
            st->est_dah_ms = 0.70 * st->est_dah_ms + 0.30 * cand_dah;
        }
    }

    char decoded_word[64];
    if (state->debug_elements && st->verified) {
        fprintf(stderr, "[DBG TRK %02d dot=%.1f dah=%.1f cgap=%.1f lead=%.1f n=%d]: ",
                st->track_id, word_dot, word_dah, word_cgap, st->viterbi_lead_gap_ms, st->viterbi_len);
        for (int k = 0; k < st->viterbi_len; k++) fprintf(stderr, "%.0f(g%.0f) ", st->viterbi_durs[k], st->viterbi_gaps[k]);
        fprintf(stderr, "\n");
    }

    viterbi_segment_elements(st->viterbi_durs, st->viterbi_gaps, st->viterbi_len,
                             word_dot, word_dah, word_cgap, st->viterbi_lead_gap_ms,
                             decoded_word, sizeof(decoded_word));
    if (st->log_idx == 0 && st->viterbi_len == 1 &&
        (decoded_word[0] == 'E' || decoded_word[0] == 'T' || decoded_word[0] == '?')) {
        st->viterbi_len = 0;
        return;
    }
    emit_word_and_space(state, st, decoded_word, add_word_space);
    st->viterbi_len = 0;
}
