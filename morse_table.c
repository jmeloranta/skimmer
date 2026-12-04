#include "morse_internal.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

void spotter_process_station_text(DecoderState *state, StationTracker *st);

typedef struct {
    const char *pattern;
    char character;
} MorseMap;

static const MorseMap MORSE_TABLE[] = {
    {".-", 'A'},    {"-...", 'B'},  {"-.-.", 'C'},  {"-..", 'D'},
    {".", 'E'},     {"..-.", 'F'},  {"--.", 'G'},   {"....", 'H'},
    {"..", 'I'},    {".---", 'J'},  {"-.-", 'K'},   {".-..", 'L'},
    {"--", 'M'},    {"-.", 'N'},    {"---", 'O'},   {".--.", 'P'},
    {"--.-", 'Q'},  {".-.", 'R'},   {"...", 'S'},   {"-", 'T'},
    {"..-", 'U'},   {"...-", 'V'},  {".--", 'W'},   {"-..-", 'X'},
    {"-.--", 'Y'},  {"--..", 'Z'},
    {"-----", '0'}, {".----", '1'}, {"..---", '2'}, {"...--", '3'},
    {"....-", '4'}, {".....", '5'}, {"-....", '6'}, {"--...", '7'},
    {"---..", '8'}, {"----.", '9'},
    {".-.-.-", '.'}, {"--..--", ','}, {"..--..", '?'}, {"-..-.", '/'},
    {"-...-", '='},  {".-.-.", '+'},  {"-...-", '@'}
};

#define MORSE_TABLE_SIZE (sizeof(MORSE_TABLE) / sizeof(MORSE_TABLE[0]))

char decode_symbol(const char *pattern) {
    if (!pattern || pattern[0] == '\0') return '\0';
    for (size_t i = 0; i < MORSE_TABLE_SIZE; i++) {
        if (strcmp(MORSE_TABLE[i].pattern, pattern) == 0) {
            return MORSE_TABLE[i].character;
        }
    }
    return '\0';
}

char bayesian_classify_element(StationTracker *st, double dur_ms) {
    double dot = st->est_dot_ms;
    double dah = dot * 3.0;
    double sigma_dot = dot * 0.35;
    double sigma_dah = dot * 0.70;

    double z_dot = (dur_ms - dot) / sigma_dot;
    double z_dah = (dur_ms - dah) / sigma_dah;

    double p_dot = (0.55 / sigma_dot) * exp(-0.5 * z_dot * z_dot);
    double p_dah = (0.45 / sigma_dah) * exp(-0.5 * z_dah * z_dah);

    return (p_dah > p_dot) ? '-' : '.';
}

void update_median_speed(StationTracker *st, double dot_sample_ms) {
    if (!st || dot_sample_ms < 22.0 || dot_sample_ms > 150.0) return;

    st->dot_hist[st->dot_hist_idx] = dot_sample_ms;
    st->dot_hist_idx = (st->dot_hist_idx + 1) % ELEM_HIST_LEN;
    if (st->dot_hist_count < ELEM_HIST_LEN) st->dot_hist_count++;

    double sorted[ELEM_HIST_LEN];
    for (int i = 0; i < st->dot_hist_count; i++) sorted[i] = st->dot_hist[i];
    qsort(sorted, st->dot_hist_count, sizeof(double), compare_doubles);

    double med = sorted[st->dot_hist_count / 2];
    st->est_dot_ms = 0.75 * st->est_dot_ms + 0.25 * med;
    if (st->est_char_gap_ms < st->est_dot_ms * 2.8) {
        st->est_char_gap_ms = st->est_dot_ms * 3.0;
    }
}

void append_char_display(StationTracker *st, char c) {
    if (!st) return;
    if (st->text_len > 0 && c == ' ' && st->rolling_text[st->text_len - 1] == ' ') return;
    if (st->text_len == 0 && c == ' ') return;

    if (st->text_len >= TEXT_VIEW_LEN) {
        memmove(st->rolling_text, st->rolling_text + 1, TEXT_VIEW_LEN - 1);
        st->text_len = TEXT_VIEW_LEN - 1;
    }
    st->rolling_text[st->text_len++] = c;
    st->rolling_text[st->text_len] = '\0';
}

void append_char_log(StationTracker *st, char c) {
    if (!st) return;
    if (st->log_idx > 0 && c == ' ' && st->log_buf[st->log_idx - 1] == ' ') return;
    if (st->log_idx == 0 && c == ' ') return;

    if (st->log_idx < (int)sizeof(st->log_buf) - 1) {
        st->log_buf[st->log_idx++] = c;
        st->log_buf[st->log_idx] = '\0';
    }
}

void flush_station_log(DecoderState *state, StationTracker *st) {
    if (!st || !st->verified || st->log_idx <= 0) return;

    spotter_process_station_text(state, st);

    time_t now = time(NULL);
    struct tm *t = localtime(&now);
    char ts[16];
    strftime(ts, sizeof(ts), "%H:%M:%S", t);
    int wpm = (int)(1200.0 / st->est_dot_ms + 0.5);

    if (state->quiet_mode) {
        if (state->dial_khz > 0.0) {
            double rf_khz = state->dial_khz + (st->kf_freq_hz / 1000.0);
            printf("[%s] [TRK %02d @ %8.2f kHz | %2d WPM]: %s\n",
                   ts, st->track_id, rf_khz, wpm, st->log_buf);
        } else {
            printf("[%s] [TRK %02d @ %6.1f Hz | %2d WPM]: %s\n",
                   ts, st->track_id, st->kf_freq_hz, wpm, st->log_buf);
        }
        fflush(stdout);
    }

    if (state->log_file) {
        if (state->dial_khz > 0.0) {
            double rf_khz = state->dial_khz + (st->kf_freq_hz / 1000.0);
            fprintf(state->log_file, "[%s] [TRK %02d @ %8.2f kHz | %2d WPM]: %s\n",
                    ts, st->track_id, rf_khz, wpm, st->log_buf);
        } else {
            fprintf(state->log_file, "[%s] [TRK %02d @ %6.1f Hz | %2d WPM]: %s\n",
                    ts, st->track_id, st->kf_freq_hz, wpm, st->log_buf);
        }
        fflush(state->log_file);
    }

    st->log_idx = 0;
    st->log_buf[0] = '\0';
}

void emit_word_and_space(DecoderState *state, StationTracker *st, const char *word, int add_space) {
    if (!st || !word) return;

    for (size_t i = 0; word[i] != '\0'; i++) {
        char c = word[i];
        st->valid_elements++;
        if (!st->verified && st->valid_elements >= 3) {
            st->verified = 1;
        }
        append_char_display(st, c);
        append_char_log(st, c);
        if (st->verified && st->log_idx >= (int)sizeof(st->log_buf) - 16) {
            flush_station_log(state, st);
        }
    }

    if (st->verified && st->log_idx > 0) {
        spotter_process_station_text(state, st);
    }

    if (add_space) {
        append_char_display(st, ' ');
        append_char_log(st, ' ');
    }
}
