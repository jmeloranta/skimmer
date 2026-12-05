#include "morse_internal.h"
#include <stdlib.h>
#include <string.h>

static void estimate_bimodal_dot_speed(StationTracker *st, const double *durs, int count) {
    if (count >= 6) {
        durs++;
        count--;
    }
    if (count < 4) return;

    double sorted[32];
    int n = 0;
    for (int i = 0; i < count && n < 32; i++) {
        if (durs[i] >= 25.0) {
            sorted[n++] = durs[i];
        }
    }
    if (n < 4) return;
    qsort(sorted, n, sizeof(double), compare_doubles);

    double best_score = 1e18;
    double best_dot = st->est_dot_ms;

    for (int split = 1; split < n; split++) {
        double sum_d = 0.0, sum_a = 0.0;
        for (int i = 0; i < split; i++) sum_d += sorted[i];
        for (int i = split; i < n; i++) sum_a += sorted[i];
        double mean_d = sum_d / split;
        double mean_a = sum_a / (n - split);

        if (mean_d < 31.5 || mean_d > 130.0) continue;
        double ratio = mean_a / mean_d;
        if (ratio < 1.85 || ratio > 5.2) continue;

        double var = 0.0;
        for (int i = 0; i < split; i++) {
            double e = (sorted[i] - mean_d) / mean_d;
            var += e * e;
        }
        for (int i = split; i < n; i++) {
            double e = (sorted[i] - mean_a) / mean_a;
            var += e * e;
        }
        double ratio_pen = (ratio - 3.0) * (ratio - 3.0) * 0.35;
        double score = (var / n) + ratio_pen;
        if (score < best_score) {
            best_score = score;
            best_dot = mean_d;
        }
    }

    if (best_score < 1e17) {
        st->est_dot_ms = best_dot;
        st->est_char_gap_ms = best_dot * 3.0;
    } else {
        double q25 = sorted[n / 4];
        if (q25 >= 31.5 && q25 <= 125.0) {
            st->est_dot_ms = q25;
            st->est_char_gap_ms = q25 * 3.0;
        }
    }
}

static void estimate_early_char_gap(StationTracker *st) {
    double cgaps[32];
    int ccount = 0;
    double min_cg = st->est_dot_ms * 2.2;
    double max_cg = st->est_dot_ms * 4.5;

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
        if (med > st->est_dot_ms * 3.8) med = st->est_dot_ms * 3.8;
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

    if (state->debug_elements) {
        fprintf(stderr, "[DBG TRK %02d @ %6.1f Hz | dot=%.1fms]: ",
                st->track_id, st->kf_freq_hz, st->est_dot_ms);
        for (int i = 0; i < st->early_buf_len; i++) {
            fprintf(stderr, "(g=%.0f,d=%.0f) ", st->early_elem_gaps[i], st->early_elem_durs[i]);
        }
        fprintf(stderr, "\n");
    }

    if (!st->verified) {
        st->text_len = 0;
        st->rolling_text[0] = '\0';
        st->log_idx = 0;
        st->log_buf[0] = '\0';
        st->valid_elements = 0;
    }

    double word_durs[32];
    double word_gaps[32];
    int wlen = 0;
    double lead_gap = st->early_elem_gaps[0];
    double word_gap_thresh = (st->est_char_gap_ms * 1.45 > st->est_dot_ms * 3.85)
                             ? (st->est_char_gap_ms * 1.45)
                             : (st->est_dot_ms * 3.85);

    for (int i = 0; i < st->early_buf_len; i++) {
        if (i > 0 && st->early_elem_gaps[i] >= word_gap_thresh && wlen > 0) {
            char decoded_word[64];
            viterbi_segment_elements(word_durs, word_gaps, wlen, st->est_dot_ms,
                                     lead_gap, decoded_word, sizeof(decoded_word));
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

    char decoded_word[64];
    viterbi_segment_elements(st->viterbi_durs, st->viterbi_gaps, st->viterbi_len,
                             st->est_dot_ms, st->viterbi_lead_gap_ms,
                             decoded_word, sizeof(decoded_word));
    if (st->log_idx == 0 && st->viterbi_len == 1 &&
        (decoded_word[0] == 'E' || decoded_word[0] == 'T' || decoded_word[0] == '?')) {
        st->viterbi_len = 0;
        return;
    }
    emit_word_and_space(state, st, decoded_word, add_word_space);
    st->viterbi_len = 0;
}
