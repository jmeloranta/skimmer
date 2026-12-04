#include "morse_internal.h"
#include "spotter.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <ctype.h>
#include <time.h>

typedef struct {
    char ch;
    const char *pattern;
} MorseEntry;

static const MorseEntry MORSE_TABLE[] = {
    {'A', ".-"},     {'B', "-..."},   {'C', "-.-."},   {'D', "-.."},
    {'E', "."},      {'F', "..-."},   {'G', "--."},    {'H', "...."},
    {'I', ".."},     {'J', ".---"},   {'K', "-.-"},    {'L', ".-.."},
    {'M', "--"},     {'N', "-."},     {'O', "---"},    {'P', ".--."},
    {'Q', "--.-"},   {'R', ".-."},    {'S', "..."},    {'T', "-"},
    {'U', "..-"},    {'V', "...-"},   {'W', ".--"},    {'X', "-..-"},
    {'Y', "-.--"},   {'Z', "--.."},
    {'0', "-----"},  {'1', ".----"},  {'2', "..---"},  {'3', "...--"},
    {'4', "....-"},  {'5', "....."},  {'6', "-...."},  {'7', "--..."},
    {'8', "---.."},  {'9', "----."},
    {'/', "-..-."},  {'=', "-...-"},  {'?', "..--.."}, {',', "--..--"},
    {'.', ".-.-.-"}, {'+', ".-.-."},  {'@', ".--.-."}
};

static const int MORSE_TABLE_LEN = (int)(sizeof(MORSE_TABLE) / sizeof(MORSE_TABLE[0]));

char decode_symbol(const char *code) {
    if (!code) return '\0';
    for (int i = 0; i < MORSE_TABLE_LEN; i++) {
        if (strcmp(code, MORSE_TABLE[i].pattern) == 0) {
            return MORSE_TABLE[i].ch;
        }
    }
    return '\0';
}

char decode_symbol_fuzzy_split(const StationTracker *st, char *out_second_char) {
    if (out_second_char) *out_second_char = '\0';
    if (!st || st->sym_idx <= 0) return '\0';
    return decode_symbol(st->current_symbol);
}

void update_median_speed(StationTracker *st, double implied_dot) {
    if (!st || implied_dot < 24.0 || implied_dot > 130.0) return;
    st->dot_hist[st->dot_hist_idx] = implied_dot;
    st->dot_hist_idx = (st->dot_hist_idx + 1) % ELEM_HIST_LEN;
    if (st->dot_hist_count < ELEM_HIST_LEN) st->dot_hist_count++;

    if (st->dot_hist_count >= 4) {
        double sorted[ELEM_HIST_LEN];
        for (int k = 0; k < st->dot_hist_count; k++) sorted[k] = st->dot_hist[k];
        qsort(sorted, st->dot_hist_count, sizeof(double), compare_doubles);
        double med = sorted[st->dot_hist_count / 2];
        if (med >= 24.0 && med <= 130.0) {
            st->est_dot_ms = 0.85 * st->est_dot_ms + 0.15 * med;
            if (st->est_char_gap_ms < st->est_dot_ms * 3.0) {
                st->est_char_gap_ms = st->est_dot_ms * 3.0;
            }
        }
    }
}

char bayesian_classify_element(StationTracker *st, double duration_ms) {
    double dot = (st && st->est_dot_ms > 1.0) ? st->est_dot_ms : 60.0;
    return (duration_ms < dot * 2.05) ? '.' : '-';
}

void append_char_display(StationTracker *st, char c) {
    if (c == ' ' && (st->text_len == 0 || st->rolling_text[st->text_len - 1] == ' ')) {
        return;
    }
    if (st->text_len < TEXT_VIEW_LEN) {
        st->rolling_text[st->text_len++] = c;
        st->rolling_text[st->text_len] = '\0';
    } else {
        memmove(st->rolling_text, st->rolling_text + 1, TEXT_VIEW_LEN - 1);
        st->rolling_text[TEXT_VIEW_LEN - 1] = c;
        st->rolling_text[TEXT_VIEW_LEN] = '\0';
    }
}

void append_char_log(StationTracker *st, char c) {
    if (c == ' ' && (st->log_idx == 0 || st->log_buf[st->log_idx - 1] == ' ')) {
        return;
    }
    if (st->log_idx < (int)sizeof(st->log_buf) - 1) {
        st->log_buf[st->log_idx++] = c;
        st->log_buf[st->log_idx] = '\0';
    }
}

void append_decoded_char(DecoderState *state, StationTracker *st, char c) {
    if (!st || c == '\0') return;
    append_char_display(st, c);
    append_char_log(st, c);
    if (isalnum((unsigned char)c)) {
        st->valid_elements++;
        if (st->valid_elements >= 3) st->verified = 1;
    }
    if (c == ' ') {
        spotter_process_station_text(state, st);
    }
}

void emit_word_and_space(DecoderState *state, StationTracker *st, const char *raw_word, int add_space) {
    if (raw_word && raw_word[0] != '\0') {
        for (size_t i = 0; raw_word[i] != '\0'; i++) {
            append_char_display(st, raw_word[i]);
            append_char_log(st, raw_word[i]);
            if (isalnum((unsigned char)raw_word[i])) {
                st->valid_elements++;
            }
        }
        if (st->valid_elements >= 3) {
            st->verified = 1;
        }
    }
    if (add_space) {
        append_char_display(st, ' ');
        append_char_log(st, ' ');
        spotter_process_station_text(state, st);
    }
}

void flush_station_log(DecoderState *state, StationTracker *st) {
    if (!state || !st) return;

    if (st->active && st->viterbi_len > 0) {
        flush_viterbi_window(state, st, 1);
    }

    if (st->verified && st->log_idx > 0 && state->log_file != NULL) {
        time_t now = time(NULL);
        struct tm *tm_info = localtime(&now);
        char time_str[32] = "00:00:00";
        if (tm_info) {
            strftime(time_str, sizeof(time_str), "%H:%M:%S", tm_info);
        }
        int wpm = (st->est_dot_ms > 1.0) ? (int)(1200.0 / st->est_dot_ms + 0.5) : 20;
        if (state->dial_khz > 0.0) {
            double rf_khz = state->dial_khz + (st->kf_freq_hz / 1000.0);
            fprintf(state->log_file, "[%s] [TRK %02d @ %8.1f kHz | %2d WPM]: %s\n",
                    time_str, st->track_id, rf_khz, wpm, st->log_buf);
        } else {
            fprintf(state->log_file, "[%s] [TRK %02d @ %6.1f Hz | %2d WPM]: %s\n",
                    time_str, st->track_id, st->kf_freq_hz, wpm, st->log_buf);
        }
        fflush(state->log_file);
    }

    st->log_idx = 0;
    st->log_buf[0] = '\0';
}
