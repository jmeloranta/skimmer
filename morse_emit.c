#include "morse_internal.h"
#include "calldb.h"
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <time.h>

void spotter_process_station_text(DecoderState *state, StationTracker *st);
const char *encode_symbol(char c);

static int has_callsign_shape(const char *w) {
    int len = (int)strlen(w);
    if (len < 4 || len > 10) return 0;
    if (strcmp(w, "TEST") == 0 || strcmp(w, "POTA") == 0 || strcmp(w, "SOTA") == 0 ||
        strcmp(w, "IOTA") == 0 || strcmp(w, "QRZ?") == 0 || strcmp(w, "5NN") == 0 ||
        strcmp(w, "599") == 0 || strcmp(w, "579") == 0 || strcmp(w, "559") == 0) return 0;
    int letters = 0, digits = 0;
    for (int i = 0; i < len; i++) {
        unsigned char c = (unsigned char)w[i];
        if (isalpha(c)) letters++;
        else if (isdigit(c)) digits++;
        else if (c != '/') return 0;
    }
    return (letters >= 2 && digits >= 1 && isalnum((unsigned char)w[0]) && isalnum((unsigned char)w[len - 1]));
}

static int word_to_morse(const char *w, char *out_morse, size_t cap) {
    size_t pos = 0;
    for (size_t i = 0; w[i] != '\0'; i++) {
        const char *p = encode_symbol(w[i]);
        if (!p) return 0;
        size_t plen = strlen(p);
        if (pos + plen >= cap) return 0;
        memcpy(out_morse + pos, p, plen);
        pos += plen;
    }
    out_morse[pos] = '\0';
    return (int)pos;
}

static int morse_within_one_elem(const char *a, int l1, const char *b, int l2) {
    if (l1 <= 0 || l2 <= 0) return 0;
    if (l1 == l2) {
        int diffs = 0;
        for (int k = 0; k < l1; k++) if (a[k] != b[k]) diffs++;
        return diffs <= 1;
    }
    if (l1 - l2 != 1 && l2 - l1 != 1) return 0;
    const char *shorter = (l1 < l2) ? a : b, *longer = (l1 < l2) ? b : a;
    int ls = (l1 < l2) ? l1 : l2, ll = (l1 < l2) ? l2 : l1, i = 0, j = 0, edits = 0;
    while (i < ls && j < ll) {
        if (shorter[i] != longer[j]) { if (++edits > 1) return 0; j++; }
        else { i++; j++; }
    }
    return 1;
}

static void try_candidate_call(StationTracker *st, const char *cand_word,
                               char *best_match, size_t best_cap, int *best_priority) {
    if (!has_callsign_shape(cand_word) || !calldb_exists(cand_word)) return;
    int prio = 1;
    if (st && strcmp(st->last_callsign, cand_word) == 0) prio = 3;
    else if (st && strstr(st->rolling_text, cand_word) != NULL) prio = 2;
    if (prio > *best_priority) { *best_priority = prio; snprintf(best_match, best_cap, "%s", cand_word); }
    else if (prio == *best_priority && strcmp(best_match, cand_word) != 0) best_match[0] = '\0';
}

static const char *strip_stray_call_prefix(const char *w) {
    size_t len = strlen(w);
    if (calldb_count() > 0 && len >= 5 &&
        (w[0] == 'U' || w[0] == 'E' || w[0] == 'T' || w[0] == 'X') &&
        !calldb_exists(w) && has_callsign_shape(w + 1) && calldb_exists(w + 1)) return w + 1;
    return w;
}

static void split_glued_contest_tokens(const char *in_word, char *out_word, size_t out_cap) {
    if ((in_word[0] == 'E' || in_word[0] == 'T') &&
        (strncmp(in_word + 1, "TEST", 4) == 0 || strncmp(in_word + 1, "TESY", 4) == 0 ||
         strncmp(in_word + 1, "CQ", 2) == 0 || strcmp(in_word + 1, "TU") == 0)) in_word++;
    size_t len = strlen(in_word);
    if (strcmp(in_word, "CQTEST") == 0) { snprintf(out_word, out_cap, "CQ TEST"); return; }
    if (len >= 8 && (len % 2) == 0 && strncmp(in_word, in_word + len / 2, len / 2) == 0) {
        snprintf(out_word, out_cap, "%.*s %s", (int)(len / 2), in_word, in_word + len / 2);
        return;
    }
    const char *prefixes[] = { "CQTEST", "TEST", "5NN", "599", "TU", "DE", "CQ" };
    for (size_t i = 0; i < 7; i++) {
        size_t plen = strlen(prefixes[i]);
        if (strncmp(in_word, prefixes[i], plen) == 0 && len >= plen + 2) {
            const char *rest = strip_stray_call_prefix(in_word + plen);
            if (i == 0) snprintf(out_word, out_cap, "CQ TEST %s", rest);
            else snprintf(out_word, out_cap, "%s %s", prefixes[i], rest);
            return;
        }
    }
    if ((len == 5 || len == 6) && isalpha((unsigned char)in_word[3]) && isalpha((unsigned char)in_word[4]) &&
        (strncmp(in_word, "5CN", 3) == 0 || strncmp(in_word, "5GW", 3) == 0 ||
         strncmp(in_word, "ENN", 3) == 0 || strncmp(in_word, "SNN", 3) == 0)) {
        snprintf(out_word, out_cap, "5NN %s", in_word + 3);
        return;
    }
    if (calldb_count() > 0) {
        if (strncmp(in_word, "TESY", 4) == 0 && len >= 7 && len <= 9) {
            char w_call[16];
            snprintf(w_call, sizeof(w_call), "W%s", in_word + 4);
            if (has_callsign_shape(w_call) && calldb_exists(w_call)) { snprintf(out_word, out_cap, "TEST %s", w_call); return; }
        }
        const char *fuzzy_test[] = { "TESN", "AEST", "TIST", "EST", "NST", "THT" };
        for (size_t i = 0; i < 6; i++) {
            size_t plen = strlen(fuzzy_test[i]);
            if (strncmp(in_word, fuzzy_test[i], plen) == 0 &&
                has_callsign_shape(in_word + plen) && calldb_exists(in_word + plen)) {
                snprintf(out_word, out_cap, "TEST %s", in_word + plen);
                return;
            }
        }
    }
    if (strcmp(in_word, "CONTEST") != 0) {
        const char *suffixes[] = { "TEST", "5NN", "599" };
        for (size_t i = 0; i < 3; i++) {
            size_t slen = strlen(suffixes[i]);
            if (len >= slen + 2 && strcmp(in_word + len - slen, suffixes[i]) == 0) {
                snprintf(out_word, out_cap, "%.*s %s", (int)(len - slen), in_word, suffixes[i]);
                return;
            }
        }
    }
    snprintf(out_word, out_cap, "%s", strip_stray_call_prefix(in_word));
}

static int snap_contest_keyword(const StationTracker *st, char *word, size_t cap) {
    if (strcmp(word, "NST") == 0 || strcmp(word, "AEST") == 0 || strcmp(word, "THT") == 0 ||
        strcmp(word, "T5T") == 0 || strcmp(word, "TES?") == 0 || strcmp(word, "TIST") == 0 ||
        strcmp(word, "CMPST") == 0 || strcmp(word, "TESE") == 0 || strcmp(word, "TEVE") == 0) {
        snprintf(word, cap, "TEST");
        return 1;
    }
    int has_ctx = (st && (strstr(st->rolling_text, "TEST") != NULL || strstr(st->rolling_text, "5NN") != NULL || st->last_callsign[0] != '\0'));
    if (has_ctx && (strcmp(word, "5RN") == 0 || strcmp(word, "5NT") == 0 || strcmp(word, "ENN") == 0 || strcmp(word, "T4") == 0)) {
        snprintf(word, cap, (strcmp(word, "T4") == 0) ? "TEST" : "5NN");
        return 1;
    }
    return 0;
}

static void correct_callsign_with_db(StationTracker *st, const char *in_word, char *out_word, size_t out_cap) {
    split_glued_contest_tokens(in_word, out_word, out_cap);
    if (strchr(out_word, ' ') != NULL || snap_contest_keyword(st, out_word, out_cap)) return;

    if (st && st->last_callsign[0] != '\0' && strcmp(out_word, st->last_callsign) != 0 && strlen(out_word) >= 4) {
        char m_in[64], m_last[64];
        int l1 = word_to_morse(out_word, m_in, sizeof(m_in));
        int l2 = word_to_morse(st->last_callsign, m_last, sizeof(m_last));
        if (morse_within_one_elem(m_in, l1, m_last, l2)) { snprintf(out_word, out_cap, "%s", st->last_callsign); return; }
    }

    if (calldb_count() == 0 || !has_callsign_shape(out_word)) return;
    if (calldb_exists(out_word)) { if (st) snprintf(st->last_callsign, sizeof(st->last_callsign), "%s", out_word); return; }

    int len = (int)strlen(out_word);
    char best_match[16] = {0};
    int best_priority = -1;

    for (int pos = 0; pos < len; pos++) {
        const char *orig_pat = encode_symbol(out_word[pos]);
        if (!orig_pat) continue;
        int plen = (int)strlen(orig_pat);
        char cand_pat[12], cand_word[16];
        snprintf(cand_word, sizeof(cand_word), "%s", out_word);

        for (int k = 0; k < plen; k++) {
            snprintf(cand_pat, sizeof(cand_pat), "%s", orig_pat);
            cand_pat[k] = (cand_pat[k] == '.') ? '-' : '.';
            char rep = decode_symbol(cand_pat);
            if (!rep || !isalnum((unsigned char)rep)) continue;
            cand_word[pos] = rep;
            try_candidate_call(st, cand_word, best_match, sizeof(best_match), &best_priority);
        }

        if (best_priority < 2 && plen + 1 <= 5) {
            const char edges[2] = {'.', '-'};
            for (int e = 0; e < 2; e++) {
                cand_pat[0] = edges[e];
                memcpy(cand_pat + 1, orig_pat, (size_t)plen + 1);
                char rep = decode_symbol(cand_pat);
                if (rep && isalnum((unsigned char)rep)) { cand_word[pos] = rep; try_candidate_call(st, cand_word, best_match, sizeof(best_match), &best_priority); }
                memcpy(cand_pat, orig_pat, (size_t)plen);
                cand_pat[plen] = edges[e];
                cand_pat[plen + 1] = '\0';
                rep = decode_symbol(cand_pat);
                if (rep && isalnum((unsigned char)rep)) { cand_word[pos] = rep; try_candidate_call(st, cand_word, best_match, sizeof(best_match), &best_priority); }
            }
        }
    }

    if (best_match[0] != '\0') {
        snprintf(out_word, out_cap, "%s", best_match);
        if (st) snprintf(st->last_callsign, sizeof(st->last_callsign), "%s", best_match);
    }
}

void append_char_display(StationTracker *st, char c) {
    if (!st) return;
    if (st->text_len > 0 && c == ' ' && st->rolling_text[st->text_len - 1] == ' ') return;
    if (st->text_len == 0 && c == ' ') return;
    if (st->text_len >= TEXT_VIEW_LEN) { memmove(st->rolling_text, st->rolling_text + 1, TEXT_VIEW_LEN - 1); st->text_len = TEXT_VIEW_LEN - 1; }
    st->rolling_text[st->text_len++] = c;
    st->rolling_text[st->text_len] = '\0';
}

void append_char_log(StationTracker *st, char c) {
    if (!st) return;
    if (st->log_idx > 0 && c == ' ' && st->log_buf[st->log_idx - 1] == ' ') return;
    if (st->log_idx == 0 && c == ' ') return;
    if (st->log_idx < (int)sizeof(st->log_buf) - 1) { st->log_buf[st->log_idx++] = c; st->log_buf[st->log_idx] = '\0'; }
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
    if (state->dial_khz > 0.0) printf("[%s] [TRK %02d @ %8.2f kHz | %2d WPM]: %s\n", ts, st->track_id, state->dial_khz + (st->kf_freq_hz / 1000.0), wpm, st->log_buf);
    else printf("[%s] [TRK %02d @ %6.1f Hz | %2d WPM]: %s\n", ts, st->track_id, st->kf_freq_hz, wpm, st->log_buf);
    fflush(stdout);
  }
  if (state->log_file) {
    if (state->dial_khz > 0.0) fprintf(state->log_file, "[%s] [TRK %02d @ %8.2f kHz | %2d WPM]: %s\n", ts, st->track_id, state->dial_khz + (st->kf_freq_hz / 1000.0), wpm, st->log_buf);
    else fprintf(state->log_file, "[%s] [TRK %02d @ %6.1f Hz | %2d WPM]: %s\n", ts, st->track_id, st->kf_freq_hz, wpm, st->log_buf);
    fflush(state->log_file);
  }
  st->log_idx = 0;
  st->log_buf[0] = '\0';
}

static void emit_single_token(DecoderState *state, StationTracker *st, const char *tok, int add_space) {
  char corrected[64];
  correct_callsign_with_db(st, tok, corrected, sizeof(corrected));
  int wlen = (int)strlen(corrected);
  if (wlen <= 4 && strchr(corrected, '/') != NULL && st->log_idx >= 5 && st->log_buf[st->log_idx - 1] == ' ') {
    int p = st->log_idx - 2;
    while (p > 0 && st->log_buf[p - 1] != ' ') p--;
    char prev[16] = {0};
    snprintf(prev, sizeof(prev), "%.*s", (st->log_idx - 1) - p, st->log_buf + p);
    if (has_callsign_shape(prev)) {
      st->log_buf[--st->log_idx] = '\0';
      if (st->text_len > 0 && st->rolling_text[st->text_len - 1] == ' ') st->rolling_text[--st->text_len] = '\0';
    }
  }
  int is_noise_syllable = (wlen >= 1 && strcmp(corrected, "TEST") != 0);
  for (int k = 0; k < wlen && is_noise_syllable; k++) {
    char ch = corrected[k];
    if (ch != 'E' && ch != 'I' && ch != 'S' && ch != 'H' && ch != '5' && ch != 'T' && ch != '?') is_noise_syllable = 0;
  }
  if (is_noise_syllable) {
    if (!st->verified) st->valid_elements = 0;
    st->consec_et++;
    if (st->verified && st->consec_et >= 5) { flush_station_log(state, st); st->active = 0; return; }
  } else st->consec_et = 0;
  for (size_t i = 0; corrected[i] != '\0'; i++) {
    st->valid_elements++;
    if (!st->verified && st->valid_elements >= 4 && !is_noise_syllable) st->verified = 1;
    append_char_display(st, corrected[i]);
    append_char_log(st, corrected[i]);
    if (st->verified && st->log_idx >= (int)sizeof(st->log_buf) - 16) flush_station_log(state, st);
  }
  if (st->verified && st->log_idx > 0) spotter_process_station_text(state, st);
  if (add_space) { append_char_display(st, ' '); append_char_log(st, ' '); }
}

void emit_word_and_space(DecoderState *state, StationTracker *st, const char *word, int add_space) {
  if (!st || !word || word[0] == '\0') return;
  char tmp[72];
  snprintf(tmp, sizeof(tmp), "%s", word);
  char *saveptr = NULL, *tok = strtok_r(tmp, " ", &saveptr);
  while (tok && st->active) {
    char *next = strtok_r(NULL, " ", &saveptr);
    emit_single_token(state, st, tok, (next != NULL) ? 1 : add_space);
    tok = next;
  }
}
