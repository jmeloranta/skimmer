#include "morse_internal.h"
#include "calldb.h"
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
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

static const char *encode_symbol(char c) {
    for (size_t i = 0; i < MORSE_TABLE_SIZE; i++) {
        if (MORSE_TABLE[i].character == c) {
            return MORSE_TABLE[i].pattern;
        }
    }
    return NULL;
}

static int has_callsign_shape(const char *w) {
    int len = (int)strlen(w);
    if (len < 4 || len > 10) return 0;
    if (strcmp(w, "TEST") == 0 || strcmp(w, "POTA") == 0 || strcmp(w, "SOTA") == 0 ||
        strcmp(w, "IOTA") == 0 || strcmp(w, "QRZ?") == 0 || strcmp(w, "5NN") == 0 ||
        strcmp(w, "599") == 0 || strcmp(w, "579") == 0 || strcmp(w, "559") == 0) {
        return 0;
    }
    int letters = 0, digits = 0;
    for (int i = 0; i < len; i++) {
        unsigned char c = (unsigned char)w[i];
        if (isalpha(c)) letters++;
        else if (isdigit(c)) digits++;
        else if (c != '/') return 0;
    }
    return (letters >= 2 && digits >= 1 && isalnum((unsigned char)w[0]) && isalnum((unsigned char)w[len - 1]));
}

static void correct_callsign_with_db(StationTracker *st, const char *in_word, char *out_word, size_t out_cap) {
    snprintf(out_word, out_cap, "%s", in_word);
    if (calldb_count() == 0 || !has_callsign_shape(in_word)) {
        return;
    }

    if (calldb_exists(in_word)) {
        if (st && st->last_callsign[0] != '\0' && strcmp(in_word, st->last_callsign) != 0 &&
            strlen(in_word) == strlen(st->last_callsign)) {
            int diff_chars = 0;
            int diff_pos = -1;
            for (size_t i = 0; in_word[i] != '\0'; i++) {
                if (in_word[i] != st->last_callsign[i]) {
                    diff_chars++;
                    diff_pos = (int)i;
                }
            }
            if (diff_chars == 1 && diff_pos >= 0) {
                const char *p1 = encode_symbol(in_word[diff_pos]);
                const char *p2 = encode_symbol(st->last_callsign[diff_pos]);
                if (p1 && p2 && strlen(p1) == strlen(p2)) {
                    int elem_diffs = 0;
                    for (size_t k = 0; p1[k] != '\0'; k++) {
                        if (p1[k] != p2[k]) elem_diffs++;
                    }
                    if (elem_diffs == 1) {
                        snprintf(out_word, out_cap, "%s", st->last_callsign);
                        return;
                    }
                }
            }
        }
        if (st) {
            snprintf(st->last_callsign, sizeof(st->last_callsign), "%s", in_word);
        }
        return;
    }

    int len = (int)strlen(in_word);
    char best_match[16] = {0};
    int best_priority = -1;

    for (int pos = 0; pos < len; pos++) {
        const char *orig_pat = encode_symbol(in_word[pos]);
        if (!orig_pat) continue;
        int plen = (int)strlen(orig_pat);

        char cand_pat[12];
        char cand_word[16];
        snprintf(cand_word, sizeof(cand_word), "%s", in_word);

        for (int k = 0; k < plen; k++) {
            snprintf(cand_pat, sizeof(cand_pat), "%s", orig_pat);
            cand_pat[k] = (cand_pat[k] == '.') ? '-' : '.';
            char rep = decode_symbol(cand_pat);
            if (!rep || !isalnum((unsigned char)rep)) continue;

            cand_word[pos] = rep;
            if (has_callsign_shape(cand_word) && calldb_exists(cand_word)) {
                int prio = 1;
                if (st && strcmp(st->last_callsign, cand_word) == 0) prio = 3;
                else if (st && strstr(st->rolling_text, cand_word) != NULL) prio = 2;

                if (prio > best_priority) {
                    best_priority = prio;
                    snprintf(best_match, sizeof(best_match), "%s", cand_word);
                } else if (prio == best_priority && strcmp(best_match, cand_word) != 0) {
                    best_match[0] = '\0';
                }
            }
        }

        if (best_priority < 2 && plen + 1 <= 5) {
            const char edges[2] = {'.', '-'};
            for (int e = 0; e < 2; e++) {
                cand_pat[0] = edges[e];
                memcpy(cand_pat + 1, orig_pat, (size_t)plen + 1);
                char rep = decode_symbol(cand_pat);
                if (rep && isalnum((unsigned char)rep)) {
                    cand_word[pos] = rep;
                    if (has_callsign_shape(cand_word) && calldb_exists(cand_word)) {
                        int prio = 1;
                        if (st && strcmp(st->last_callsign, cand_word) == 0) prio = 3;
                        else if (st && strstr(st->rolling_text, cand_word) != NULL) prio = 2;

                        if (prio > best_priority) {
                            best_priority = prio;
                            snprintf(best_match, sizeof(best_match), "%s", cand_word);
                        } else if (prio == best_priority && strcmp(best_match, cand_word) != 0) {
                            best_match[0] = '\0';
                        }
                    }
                }

                memcpy(cand_pat, orig_pat, (size_t)plen);
                cand_pat[plen] = edges[e];
                cand_pat[plen + 1] = '\0';
                rep = decode_symbol(cand_pat);
                if (rep && isalnum((unsigned char)rep)) {
                    cand_word[pos] = rep;
                    if (has_callsign_shape(cand_word) && calldb_exists(cand_word)) {
                        int prio = 1;
                        if (st && strcmp(st->last_callsign, cand_word) == 0) prio = 3;
                        else if (st && strstr(st->rolling_text, cand_word) != NULL) prio = 2;

                        if (prio > best_priority) {
                            best_priority = prio;
                            snprintf(best_match, sizeof(best_match), "%s", cand_word);
                        } else if (prio == best_priority && strcmp(best_match, cand_word) != 0) {
                            best_match[0] = '\0';
                        }
                    }
                }
            }
        }
    }

    if (best_match[0] != '\0') {
        snprintf(out_word, out_cap, "%s", best_match);
        if (st) {
            snprintf(st->last_callsign, sizeof(st->last_callsign), "%s", best_match);
        }
    }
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

    if (st->locked_dot_ms > 1.0) {
        double min_allowed = st->locked_dot_ms * 0.78;
        double max_allowed = st->locked_dot_ms * 1.22;
        if (dot_sample_ms < min_allowed || dot_sample_ms > max_allowed) {
            return;
        }
    }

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
  char corrected[64];
  correct_callsign_with_db(st, word, corrected, sizeof(corrected));
  int wlen = (int)strlen(corrected);
  int is_noise_syllable = (wlen >= 1 && wlen <= 2);
  for (int k = 0; k < wlen && is_noise_syllable; k++) {
    char ch = corrected[k];
    if (ch != 'E' && ch != 'I' && ch != 'T' && ch != '?') {
      is_noise_syllable = 0;
    }
  }
  if (is_noise_syllable) {
    st->consec_et++;
    if (st->verified && st->consec_et >= 5) {
      flush_station_log(state, st);
      st->active = 0;
      return;
    }
  } else {
    st->consec_et = 0;
  }
  for (size_t i = 0; corrected[i] != '\0'; i++) {
    char c = corrected[i];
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
