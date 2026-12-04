#include "spotter.h"
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <time.h>

static int is_valid_callsign(const char *w) {
    if (!w) return 0;
    size_t len = strlen(w);
    if (len < 3 || len > 12) return 0;

    int has_alpha = 0;
    int has_digit = 0;
    for (size_t i = 0; i < len; i++) {
        unsigned char c = (unsigned char)w[i];
        if (isalpha(c)) has_alpha = 1;
        else if (isdigit(c)) has_digit = 1;
        else if (c != '/') return 0;
    }
    if (!has_alpha || !has_digit) return 0;
    if (strcmp(w, "73") == 0 || strcmp(w, "88") == 0) return 0;
    return 1;
}

static int is_cq_or_test_word(const char *w) {
    return (strcmp(w, "CQ") == 0 ||
            strcmp(w, "TEST") == 0 ||
            strcmp(w, "QRZ?") == 0);
}

static int is_duplicate_spot(const DecoderState *state, const char *callsign, double freq_hz) {
    for (int i = 0; i < state->spot_count; i++) {
        const DxSpot *sp = &state->spots[i];
        if (strcmp(sp->callsign, callsign) == 0 && fabs(sp->freq_hz - freq_hz) < 120.0) {
            return 1;
        }
    }
    return 0;
}

static void record_local_spot(DecoderState *state, const StationTracker *st,
                              const char *callsign, const char *mode_tag) {
    if (!state || !st || !callsign || callsign[0] == '\0') return;
    if (is_duplicate_spot(state, callsign, st->kf_freq_hz)) return;

    int wpm = (st->est_dot_ms > 1.0) ? (int)(1200.0 / st->est_dot_ms + 0.5) : 20;
    double key_down_ratio = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
    int snr_db = (key_down_ratio > 1.0) ? (int)(20.0 * log10(key_down_ratio) + 0.5) : 0;
    if (snr_db < 1) snr_db = 1;

    time_t now = time(NULL);
    struct tm *tm_info = localtime(&now);
    char time_str[16] = "00:00:00";
    if (tm_info) {
        strftime(time_str, sizeof(time_str), "%H:%M:%S", tm_info);
    }

    DxSpot spot;
    memset(&spot, 0, sizeof(spot));
    snprintf(spot.callsign, sizeof(spot.callsign), "%s", callsign);
    snprintf(spot.mode_tag, sizeof(spot.mode_tag), "%s", mode_tag);
    snprintf(spot.time_str, sizeof(spot.time_str), "%s", time_str);
    spot.freq_hz = st->kf_freq_hz;
    spot.wpm = wpm;
    spot.snr_db = snr_db;

    if (state->spot_count < MAX_SPOTS) {
        state->spots[state->spot_count++] = spot;
    } else {
        memmove(&state->spots[0], &state->spots[1], (MAX_SPOTS - 1) * sizeof(DxSpot));
        state->spots[MAX_SPOTS - 1] = spot;
    }

    char freq_label[24];
    double rf_khz = 0.0;
    if (state->dial_khz > 0.0) {
        rf_khz = state->dial_khz + (spot.freq_hz / 1000.0);
        snprintf(freq_label, sizeof(freq_label), "%8.1f kHz", rf_khz);
    } else {
        snprintf(freq_label, sizeof(freq_label), "%6.1f Hz", spot.freq_hz);
    }

    snprintf(state->last_spot_banner, sizeof(state->last_spot_banner),
             "[%s] %-10s @ %s | %2d WPM | %2d dB | %s",
             spot.time_str, spot.callsign, freq_label, spot.wpm, spot.snr_db, spot.mode_tag);

    if (state->log_file != NULL) {
        fprintf(state->log_file, "[%s] [SPOT] %-10s @ %s | %2d WPM | %2d dB SNR | %s\n",
                spot.time_str, spot.callsign, freq_label, spot.wpm, spot.snr_db, spot.mode_tag);
        fflush(state->log_file);
    }
    if (state->spot_file != NULL) {
        fprintf(state->spot_file, "%s,%s,%.1f,%.2f,%d,%d,%s\n",
                spot.time_str, spot.callsign, spot.freq_hz, rf_khz,
                spot.wpm, spot.snr_db, spot.mode_tag);
        fflush(state->spot_file);
    }
}

void spotter_init(DecoderState *state) {
    if (!state) return;
    state->spot_count = 0;
    snprintf(state->last_spot_banner, sizeof(state->last_spot_banner), "None yet");
    state->spot_file = fopen(state->csv_path, "a");
    if (state->spot_file != NULL) {
        fseek(state->spot_file, 0, SEEK_END);
        if (ftell(state->spot_file) == 0) {
            fprintf(state->spot_file, "time,callsign,audio_hz,rf_khz,wpm,snr_db,type\n");
            fflush(state->spot_file);
        }
    }
}

void spotter_cleanup(DecoderState *state) {
    if (!state) return;
    if (state->spot_file != NULL) {
        fclose(state->spot_file);
        state->spot_file = NULL;
    }
}

void spotter_process_station_text(DecoderState *state, StationTracker *st) {
    if (!state || !st || !st->verified || st->log_idx < 6) return;
    if (st->log_buf[st->log_idx - 1] != ' ') return;

    char copy[128];
    snprintf(copy, sizeof(copy), "%s", st->log_buf);

    char *words[24];
    int nwords = 0;
    char *tok = strtok(copy, " ");
    while (tok != NULL && nwords < 24) {
        words[nwords++] = tok;
        tok = strtok(NULL, " ");
    }

    for (int i = 0; i < nwords - 1; i++) {
        if (strcmp(words[i], "DE") == 0 && is_valid_callsign(words[i + 1])) {
            const char *tag = "QSO";
            for (int j = 0; j < i; j++) {
                if (is_cq_or_test_word(words[j])) {
                    tag = words[j];
                    break;
                }
            }
            record_local_spot(state, st, words[i + 1], tag);
        }
    }
}
