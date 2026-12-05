#include "spotter.h"
#include "calldb.h"
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <time.h>

static int is_valid_callsign_syntax(const char *call) {
    int len = (int)strlen(call);
    if (len < 3 || len > 10) return 0;
    if (isdigit((unsigned char)call[0]) && len < 4) return 0;

    if (strcmp(call, "TEST") == 0 || strcmp(call, "POTA") == 0 || strcmp(call, "SOTA") == 0 ||
        strcmp(call, "IOTA") == 0 || strcmp(call, "QRZ") == 0 || strcmp(call, "5NN") == 0 ||
        strcmp(call, "599") == 0 || strcmp(call, "579") == 0 || strcmp(call, "559") == 0 ||
        strcmp(call, "QSL") == 0 || strcmp(call, "QTH") == 0 || strcmp(call, "QRM") == 0 ||
        strcmp(call, "QRN") == 0 || strcmp(call, "QSB") == 0) {
        return 0;
    }

    const char *slash = strchr(call, '/');
    if (slash) {
        if (strchr(slash + 1, '/') != NULL) return 0;
        size_t left_len = (size_t)(slash - call);
        size_t right_len = strlen(slash + 1);
        if (left_len == 0 || right_len == 0) return 0;
        if (left_len > 3 && right_len > 3) return 0;
    }

    int letters = 0, digits = 0, pre_chars = 0, suf_letters = 0, seen_digit = 0;
    for (int i = 0; i < len; i++) {
        unsigned char c = (unsigned char)call[i];
        if (c == '/') { pre_chars = 0; suf_letters = 0; seen_digit = 0; continue; }
        if (isalpha(c)) {
            letters++;
            if (!seen_digit) pre_chars++;
            else suf_letters++;
        } else if (isdigit(c)) {
            digits++;
            if (!seen_digit) { seen_digit = 1; }
            else if (suf_letters > 0) return 0;
        } else return 0;
    }

    if (letters < 2 || digits < 1 || pre_chars < 1 || pre_chars > 3 || suf_letters < 1 || suf_letters > 3) return 0;
    if (!isalnum((unsigned char)call[0]) || !isalnum((unsigned char)call[len - 1])) return 0;

    return 1;
}

static int is_near_duplicate_call(const char *a, const char *b) {
    size_t la = strlen(a), lb = strlen(b);
    if (la != lb || la < 4) return 0;
    int diffs = 0;
    for (size_t i = 0; i < la; i++) if (a[i] != b[i]) diffs++;
    return diffs == 1;
}

static void record_spot(DecoderState *state, const StationTracker *st, const char *call, const char *mode_tag) {
    int in_db = calldb_exists(call);
    if (state->strict_db && calldb_count() > 0 && !in_db) return;
    if (!in_db && calldb_count() > 0 && strlen(call) < 4) return;

    double freq_hz = st->kf_freq_hz;
    int wpm = (int)(1200.0 / st->est_dot_ms + 0.5);

    double snr_ratio = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
    int snr_db = (snr_ratio > 1.0) ? (int)(20.0 * log10(snr_ratio) + 0.5) : 0;
    if (snr_db < 1) snr_db = 1;
    if (snr_db > 60) snr_db = 60;

    int limit = (state->spot_count < MAX_SPOTS) ? state->spot_count : MAX_SPOTS;
    for (int i = 0; i < limit; i++) {
        double df = fabs(state->spots[i].freq_hz - freq_hz);
        if (strcmp(state->spots[i].callsign, call) == 0 && df < 150.0) {
            state->spots[i].snr_db = snr_db;
            state->spots[i].wpm = wpm;
            return;
        }
        if (df < 45.0 && (is_near_duplicate_call(state->spots[i].callsign, call) || (!in_db && state->spots[i].in_db))) {
            return;
        }
    }

    time_t now = time(NULL);
    struct tm *t = localtime(&now);
    char ts[16];
    strftime(ts, sizeof(ts), "%H:%M:%S", t);

    int slot = state->spot_count % MAX_SPOTS;
    state->spot_count++;

    DxSpot *sp = &state->spots[slot];
    snprintf(sp->callsign, sizeof(sp->callsign), "%s", call);
    snprintf(sp->mode_tag, sizeof(sp->mode_tag), "%s", mode_tag);
    snprintf(sp->time_str, sizeof(sp->time_str), "%s", ts);
    sp->freq_hz = freq_hz;
    sp->wpm = wpm;
    sp->snr_db = snr_db;
    sp->in_db = in_db;

    const char *label = in_db ? "SPOT*" : "SPOT";
    if (state->dial_khz > 0.0) {
        double rf_khz = state->dial_khz + (freq_hz / 1000.0);
        snprintf(state->last_spot_banner, sizeof(state->last_spot_banner),
                 "[%s] [%-5s] %-10s @ %8.2f kHz | %2d WPM | %2d dB SNR | %s",
                 ts, label, call, rf_khz, wpm, snr_db, mode_tag);
    } else {
        snprintf(state->last_spot_banner, sizeof(state->last_spot_banner),
                 "[%s] [%-5s] %-10s @ %6.1f Hz | %2d WPM | %2d dB SNR | %s",
                 ts, label, call, freq_hz, wpm, snr_db, mode_tag);
    }

    if (state->quiet_mode) {
        printf("%s\n", state->last_spot_banner);
        fflush(stdout);
    }
    if (state->log_file) {
        fprintf(state->log_file, "%s\n", state->last_spot_banner);
        fflush(state->log_file);
    }
    if (state->spot_file) {
        fprintf(state->spot_file, "%s\n", state->last_spot_banner);
        fflush(state->spot_file);
    }
}

void spotter_process_station_text(DecoderState *state, StationTracker *st) {
    if (!state || !st || !st->verified || st->text_len < 6) return;

    char buf[TEXT_VIEW_LEN + 1];
    memcpy(buf, st->rolling_text, st->text_len);
    buf[st->text_len] = '\0';

    char *tokens[64];
    int n_tok = 0;
    char *p = strtok(buf, " ");
    while (p && n_tok < 64) {
        tokens[n_tok++] = p;
        p = strtok(NULL, " ");
    }

    for (int i = 0; i < n_tok - 1; i++) {
        int is_cq = (strcmp(tokens[i], "CQ") == 0 || strcmp(tokens[i], "TEST") == 0 || strcmp(tokens[i], "QRZ?") == 0);
        int is_de = (strcmp(tokens[i], "DE") == 0);

        if (is_cq || is_de) {
            const char *cand = tokens[i + 1];
            if (!is_valid_callsign_syntax(cand)) continue;
            int confirmed = 0;
            if (i + 2 < n_tok && strcmp(tokens[i + 2], cand) == 0) confirmed = 1;
            if (i + 2 < n_tok && (strcmp(tokens[i + 2], "TEST") == 0 || strcmp(tokens[i + 2], "CQ") == 0 || strcmp(tokens[i + 2], "K") == 0)) confirmed = 1;
            if (i > 0 && strcmp(tokens[i - 1], cand) == 0) confirmed = 1;
            if (i + 3 < n_tok && strcmp(tokens[i + 2], "CQ") == 0 && strcmp(tokens[i + 3], "TEST") == 0) confirmed = 1;
            if (!confirmed && calldb_exists(cand)) {
                int hits = 0;
                for (int k = 0; k < n_tok; k++) if (strcmp(tokens[k], cand) == 0) hits++;
                if (hits >= 2 || (i > 0 && (strcmp(tokens[i - 1], "TU") == 0 || strcmp(tokens[i - 1], "R") == 0))) confirmed = 1;
            }
            if (confirmed) {
                record_spot(state, st, cand, is_cq ? (strcmp(tokens[i], "TEST") == 0 ? "TEST" : "CQ") : "DE");
            }
        }
    }

    for (int i = 0; i < n_tok - 2; i++) {
        if (strcmp(tokens[i], tokens[i + 1]) == 0 &&
            (strcmp(tokens[i + 2], "5NN") == 0 || strcmp(tokens[i + 2], "599") == 0 || strcmp(tokens[i + 2], "TU") == 0)) {
            if (is_valid_callsign_syntax(tokens[i])) {
                record_spot(state, st, tokens[i], "QSO");
            }
        }
    }
}
