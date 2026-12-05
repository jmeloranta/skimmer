#include "morse_internal.h"
#include "calldb.h"
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <time.h>

static int is_probable_callsign(const char *w) {
    int len = (int)strlen(w);
    if (len < 3 || len > 12) return 0;

    if (strcmp(w, "599") == 0 || strcmp(w, "579") == 0 || strcmp(w, "559") == 0 ||
        strcmp(w, "5NN") == 0 || strcmp(w, "57N") == 0 || strcmp(w, "55N") == 0 ||
        strcmp(w, "5N9") == 0 || strcmp(w, "ENN") == 0 ||
        strcmp(w, "73") == 0 || strcmp(w, "88") == 0 || strcmp(w, "CQ") == 0 ||
        strcmp(w, "DE") == 0 || strcmp(w, "QRZ") == 0 || strcmp(w, "PSE") == 0 ||
        strcmp(w, "TEST") == 0 || strcmp(w, "POTA") == 0 || strcmp(w, "SOTA") == 0 ||
        strcmp(w, "IOTA") == 0 || strcmp(w, "WW") == 0 || strcmp(w, "DX") == 0 ||
        strcmp(w, "CONTEST") == 0 || strcmp(w, "UR") == 0 || strcmp(w, "TU") == 0 ||
        strcmp(w, "BK") == 0 || strcmp(w, "SK") == 0 || strcmp(w, "AR") == 0 ||
        strcmp(w, "QTH") == 0 || strcmp(w, "QSL") == 0 || strcmp(w, "QRM") == 0 ||
        strcmp(w, "QRN") == 0 || strcmp(w, "QSB") == 0 || strcmp(w, "AGN") == 0) {
        return 0;
    }

    int letters = 0, digits = 0;
    for (int i = 0; i < len; i++) {
        unsigned char c = (unsigned char)w[i];
        if (isalpha(c)) letters++;
        else if (isdigit(c)) digits++;
        else if (c != '/') return 0;
    }

    if (letters < 2 || digits < 1) return 0;
    if (!isalnum((unsigned char)w[0]) || !isalnum((unsigned char)w[len - 1])) return 0;
    if (isdigit((unsigned char)w[0]) && isdigit((unsigned char)w[1])) return 0;

    return 1;
}

static void record_dx_spot(DecoderState *state, StationTracker *st, const char *call, const char *mode_tag, int strong_context) {
    int in_db = calldb_exists(call);
    int len = (int)strlen(call);

    if (state->strict_db && calldb_count() > 0 && !in_db) {
        return;
    }
    if (calldb_count() > 0 && !in_db) {
        // Reject truncated 3-char calls (like K4F, N4W, W5G) unless present in MASTER.SCP
        if (len < 4 || !strong_context) {
            return;
        }
    }

    double reported_freq = (state->dial_khz > 0.0)
        ? (state->dial_khz + (st->kf_freq_hz / 1000.0))
        : st->kf_freq_hz;

    for (int i = 0; i < state->spot_count; i++) {
        if (strcmp(state->spots[i].callsign, call) == 0 &&
            fabs(state->spots[i].freq_hz - reported_freq) < ((state->dial_khz > 0.0) ? 0.5 : 250.0)) {
            if (strcmp(mode_tag, "QSO") != 0 && strcmp(state->spots[i].mode_tag, "QSO") == 0) {
                snprintf(state->spots[i].mode_tag, sizeof(state->spots[i].mode_tag), "%s", mode_tag);
            }
            if (in_db) state->spots[i].in_db = 1;
            return;
        }
    }

    time_t now = time(NULL);
    struct tm *t = localtime(&now);
    char ts[16];
    strftime(ts, sizeof(ts), "%H:%M:%S", t);

    int wpm = (int)(1200.0 / st->est_dot_ms + 0.5);
    double peak_snr_lin = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : st->last_frame_snr;
    if (st->last_frame_snr > peak_snr_lin) peak_snr_lin = st->last_frame_snr;
    int snr_db = (peak_snr_lin > 1.0) ? (int)(20.0 * log10(peak_snr_lin) + 0.5) : 0;
    if (snr_db < 1) snr_db = 1;

    if (state->spot_count < MAX_SPOTS) {
        memmove(&state->spots[1], &state->spots[0], state->spot_count * sizeof(DxSpot));
        state->spot_count++;
    } else {
        memmove(&state->spots[1], &state->spots[0], (MAX_SPOTS - 1) * sizeof(DxSpot));
    }

    DxSpot *sp = &state->spots[0];
    snprintf(sp->callsign, sizeof(sp->callsign), "%s", call);
    snprintf(sp->mode_tag, sizeof(sp->mode_tag), "%s", mode_tag);
    snprintf(sp->time_str, sizeof(sp->time_str), "%s", ts);
    sp->freq_hz = reported_freq;
    sp->wpm = wpm;
    sp->snr_db = snr_db;
    sp->in_db = in_db;

    const char *spot_badge = in_db ? "SPOT*" : "SPOT";
    if (state->dial_khz > 0.0) {
        snprintf(state->last_spot_banner, sizeof(state->last_spot_banner),
                 "[%s] %-10s @ %8.2f kHz | %2d WPM | %2d dB SNR | %s",
                 spot_badge, call, reported_freq, wpm, snr_db, mode_tag);
    } else {
        snprintf(state->last_spot_banner, sizeof(state->last_spot_banner),
                 "[%s] %-10s @ %6.1f Hz | %2d WPM | %2d dB SNR | %s",
                 spot_badge, call, reported_freq, wpm, snr_db, mode_tag);
    }

    if (state->quiet_mode) {
        printf("[%s] %s\n", ts, state->last_spot_banner);
        fflush(stdout);
    }

    if (state->log_file) {
        fprintf(state->log_file, "[%s] %s\n", ts, state->last_spot_banner);
        fflush(state->log_file);
    }

    if (!state->spot_file) {
        state->spot_file = fopen(state->csv_path, "a");
        if (state->spot_file) {
            fseek(state->spot_file, 0, SEEK_END);
            if (ftell(state->spot_file) == 0) {
                fprintf(state->spot_file, "timestamp,callsign,freq_or_khz,wpm,snr_db,mode,verified\n");
            }
        }
    }
    if (state->spot_file) {
        fprintf(state->spot_file, "%s,%s,%.2f,%d,%d,%s,%d\n",
                ts, call, reported_freq, wpm, snr_db, mode_tag, in_db);
        fflush(state->spot_file);
    }
}

void spotter_process_station_text(DecoderState *state, StationTracker *st) {
    char buf[128];
    snprintf(buf, sizeof(buf), "%s", st->log_buf);

    char words[24][20];
    int wc = 0;
    char *tok = strtok(buf, " ");
    while (tok && wc < 24) {
        const char *clean = tok;
        if ((strncmp(tok, "TU", 2) == 0 || strncmp(tok, "DE", 2) == 0) &&
            is_probable_callsign(tok + 2) &&
            (calldb_count() == 0 || calldb_exists(tok + 2))) {
            clean = tok + 2;
        }
        snprintf(words[wc], sizeof(words[wc]), "%s", clean);
        wc++;
        tok = strtok(NULL, " ");
    }

    for (int i = 0; i < wc; i++) {
        if (!is_probable_callsign(words[i])) continue;

        int is_sender = 0;
        int strong_context = 0;
        const char *mode_tag = "QSO";

        if (i >= 1 && strcmp(words[i - 1], "DE") == 0) {
            is_sender = 1;
            strong_context = 1;
            for (int j = 0; j < i - 1; j++) {
                if (strcmp(words[j], "CQ") == 0) mode_tag = "CQ";
                else if (strcmp(words[j], "TEST") == 0) mode_tag = "TEST";
                else if (strcmp(words[j], "QRZ") == 0 || strcmp(words[j], "QRZ?") == 0) mode_tag = "QRZ?";
            }
        } else if (i + 1 < wc && strcmp(words[i], words[i + 1]) == 0) {
            is_sender = 1;
            strong_context = 1;
            for (int j = 0; j < i; j++) {
                if (strcmp(words[j], "CQ") == 0) mode_tag = "CQ";
                else if (strcmp(words[j], "TEST") == 0) mode_tag = "TEST";
                else if (strcmp(words[j], "QRZ") == 0 || strcmp(words[j], "QRZ?") == 0) mode_tag = "QRZ?";
            }
        } else if (i >= 1 && (strcmp(words[i - 1], "CQ") == 0 ||
                              strcmp(words[i - 1], "TEST") == 0 ||
                              strcmp(words[i - 1], "QRZ") == 0 ||
                              strcmp(words[i - 1], "QRZ?") == 0)) {
            is_sender = 1;
            mode_tag = words[i - 1];
        } else if (i + 1 < wc && (strcmp(words[i + 1], "TEST") == 0 ||
                                  strcmp(words[i + 1], "K") == 0 ||
                                  strcmp(words[i + 1], "CQ") == 0)) {
            is_sender = 1;
            if (strcmp(words[i + 1], "TEST") == 0) mode_tag = "TEST";
            else if (strcmp(words[i + 1], "CQ") == 0) mode_tag = "CQ";
        }

        if (is_sender) {
            record_dx_spot(state, st, words[i], mode_tag, strong_context);
        }
    }
}
