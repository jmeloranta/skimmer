#include "ui.h"
#include "morse.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>

#ifdef _WIN32
#include <conio.h>
#include <windows.h>

void enable_ansi_terminal(void) {
    HANDLE hOut = GetStdHandle(STD_OUTPUT_HANDLE);
    if (hOut != INVALID_HANDLE_VALUE) {
        DWORD dwMode = 0;
        if (GetConsoleMode(hOut, &dwMode)) {
            SetConsoleMode(hOut, dwMode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
        }
    }
}

int poll_keypress(void) {
    return _kbhit() ? _getch() : -1;
}
#else
#include <unistd.h>
#include <termios.h>
#include <fcntl.h>

static struct termios orig_termios;
static int termios_saved = 0;

static void restore_terminal(void) {
    if (termios_saved) {
        tcsetattr(STDIN_FILENO, TCSANOW, &orig_termios);
    }
}

void enable_ansi_terminal(void) {
    if (!isatty(STDIN_FILENO)) return;
    if (tcgetattr(STDIN_FILENO, &orig_termios) == 0) {
        termios_saved = 1;
        atexit(restore_terminal);
        struct termios raw = orig_termios;
        raw.c_lflag &= ~(ECHO | ICANON);
        tcsetattr(STDIN_FILENO, TCSANOW, &raw);
        int flags = fcntl(STDIN_FILENO, F_GETFL, 0);
        fcntl(STDIN_FILENO, F_SETFL, flags | O_NONBLOCK);
    }
}

int poll_keypress(void) {
    if (!isatty(STDIN_FILENO)) return -1;
    unsigned char ch;
    ssize_t n = read(STDIN_FILENO, &ch, 1);
    return (n == 1) ? (int)ch : -1;
}
#endif

int get_sorted_verified_stations(const DecoderState *state, int *sorted_idx) {
    int count = 0;
    for (int i = 0; i < MAX_STATIONS; i++) {
        if (state->stations[i].active && state->stations[i].verified) {
            sorted_idx[count++] = i;
        }
    }
    for (int i = 0; i < count - 1; i++) {
        for (int j = i + 1; j < count; j++) {
            if (state->stations[sorted_idx[j]].kf_freq_hz <
                state->stations[sorted_idx[i]].kf_freq_hz) {
                int tmp = sorted_idx[i];
                sorted_idx[i] = sorted_idx[j];
                sorted_idx[j] = tmp;
            }
        }
    }
    return count;
}

void handle_keypress(DecoderState *state, int key, int *running) {
    if (!state || !running) return;
    if (key == 'q' || key == 'Q' || key == '\n' || key == '\r') {
        *running = 0;
        return;
    }

    ma_mutex_lock(&state->state_mutex);
    if (key >= '1' && key <= '8') {
        int target_row = key - '1';
        int sorted_idx[MAX_STATIONS];
        int active_count = get_sorted_verified_stations(state, sorted_idx);
        if (target_row < active_count) {
            int idx = sorted_idx[target_row];
            flush_station_log(state, &state->stations[idx]);
            state->stations[idx].active = 0;
        }
    } else if (key == 'c' || key == 'C') {
        for (int i = 0; i < MAX_STATIONS; i++) {
            if (state->stations[i].active) {
                flush_station_log(state, &state->stations[i]);
                state->stations[i].text_len = 0;
                state->stations[i].rolling_text[0] = '\0';
            }
        }
    } else if (key == 'a' || key == 'A') {
        state->auto_squelch = !state->auto_squelch;
    } else if (key == '+' || key == '=') {
        state->squelch_snr += 0.3;
        if (state->squelch_snr > 15.0) state->squelch_snr = 15.0;
    } else if (key == '-' || key == '_') {
        state->squelch_snr -= 0.3;
        if (state->squelch_snr < 2.0) state->squelch_snr = 2.0;
    }
    ma_mutex_unlock(&state->state_mutex);
}

static int is_callsign_token(const char *tok, size_t len) {
    if (len < 3 || len > 12) return 0;
    int has_alpha = 0;
    int has_digit = 0;
    for (size_t i = 0; i < len; i++) {
        unsigned char c = (unsigned char)tok[i];
        if (isalpha(c)) has_alpha = 1;
        else if (isdigit(c)) has_digit = 1;
        else if (c != '/') return 0;
    }
    return has_alpha && has_digit;
}

static int is_rst_token(const char *tok, size_t len) {
    if (len != 3) return 0;
    return (tok[0] >= '1' && tok[0] <= '5') &&
           (tok[1] >= '1' && tok[1] <= '9') &&
           (tok[2] >= '1' && tok[2] <= '9');
}

static void print_highlighted_text(const char *text, int width) {
    char buf[TEXT_VIEW_LEN + 1];
    snprintf(buf, sizeof(buf), "%-*s", width, text);

    size_t i = 0;
    size_t n = strlen(buf);
    while (i < n) {
        if (buf[i] == ' ') {
            putchar(' ');
            i++;
            continue;
        }
        size_t start = i;
        while (i < n && buf[i] != ' ') i++;
        size_t len = i - start;

        if ((len == 2 && strncmp(buf + start, "CQ", 2) == 0) ||
            (len == 4 && strncmp(buf + start, "TEST", 4) == 0) ||
            (len == 4 && strncmp(buf + start, "QRZ?", 4) == 0)) {
            printf("\033[1;33m%.*s\033[0m", (int)len, buf + start);
        } else if (is_callsign_token(buf + start, len)) {
            printf("\033[1;36m%.*s\033[0m", (int)len, buf + start);
        } else if (is_rst_token(buf + start, len)) {
            printf("\033[1;32m%.*s\033[0m", (int)len, buf + start);
        } else {
            printf("\033[1;37m%.*s\033[0m", (int)len, buf + start);
        }
    }
}

void render_dashboard(const DecoderState *state) {
    static const char *BLOCKS[] = {" ", " ", "▂", "▃", "▄", "▅", "▆", "▇", "█"};

    printf("\033[H");

    int sorted_idx[MAX_STATIONS];
    int active_count = get_sorted_verified_stations(state, sorted_idx);

    double disp_sql = state->squelch_snr + (state->auto_squelch ? state->dyn_squelch_offset : 0.0);
    if (disp_sql > 15.0) disp_sql = 15.0;

    // 10-segment input level bar covering -60 dBFS to 0 dBFS
    double lvl_db = state->peak_dbfs;
    if (lvl_db < -60.0) lvl_db = -60.0;
    if (lvl_db > 0.0) lvl_db = 0.0;
    int filled = (int)(((lvl_db + 60.0) / 60.0) * 10.0 + 0.5);
    if (filled < 0) filled = 0;
    if (filled > 10) filled = 10;

    char meter_bar[11];
    for (int m = 0; m < 10; m++) {
        meter_bar[m] = (m < filled) ? '#' : '-';
    }
    meter_bar[10] = '\0';

    const char *lvl_color = "\033[1;32m"; // Green: sweet spot (-48 to -2 dBFS)
    if (state->clip_hold_frames > 0 || lvl_db >= -1.0) {
        lvl_color = "\033[1;31m";         // Red: clipping / too hot
    } else if (lvl_db < -48.0) {
        lvl_color = "\033[1;33m";         // Yellow: too quiet
    }

    printf("\033[1;36m========================================================================================\033[0m\033[K\n");
    printf(" \033[1;37mCW SKIMMER\033[0m | Src: \033[1;33m%-15.15s\033[0m | In: %s[%s]%3.0fdB\033[0m | Trk: \033[1;32m%d/%d\033[0m | SQL: \033[1;35m%.1f(%s)\033[0m\033[K\n",
           state->source_name, lvl_color, meter_bar, lvl_db, active_count, MAX_STATIONS, disp_sql, state->auto_squelch ? "AUTO" : "MAN");
    printf("\033[1;36m========================================================================================\033[0m\033[K\n");

    double peak = state->avg_noise_floor * 8.0;
    for (int b = 0; b < NUM_BINS; b++) {
        if (state->display_spectrum[b] > peak) peak = state->display_spectrum[b];
    }
    if (peak < 1.0) peak = 1.0;

    printf(" \033[0;37m50Hz\033[0m  ");
    for (int col = 0; col < SPEC_COLS; col++) {
        int b0 = (col * NUM_BINS) / SPEC_COLS;
        int b1 = ((col + 1) * NUM_BINS) / SPEC_COLS;
        double max_val = 0.0;
        for (int b = b0; b < b1; b++) {
            if (state->display_spectrum[b] > max_val) max_val = state->display_spectrum[b];
        }
        int lvl = (int)((max_val / peak) * 8.0 + 0.5);
        if (lvl < 0) lvl = 0;
        if (lvl > 8) lvl = 8;

        int has_track = 0;
        for (int s = 0; s < active_count; s++) {
            int tb = state->stations[sorted_idx[s]].tracked_bin;
            if (tb >= b0 && tb <= b1) has_track = 1;
        }
        if (has_track) printf("\033[1;32m%s\033[0m", BLOCKS[lvl]);
        else if (lvl >= 5) printf("\033[1;33m%s\033[0m", BLOCKS[lvl]);
        else printf("\033[0;36m%s\033[0m", BLOCKS[lvl]);
    }
    printf(" \033[0;37m5000Hz\033[0m\033[K\n");
    printf("\033[0;36m----------------------------------------------------------------------------------------\033[0m\033[K\n");

    for (int i = 0; i < active_count; i++) {
        const StationTracker *st = &state->stations[sorted_idx[i]];

        double wpm = (st->est_dot_ms > 1.0) ? (1200.0 / st->est_dot_ms) : 20.0;
        const char *tx_badge = st->is_tone_active ? "\033[1;32mTX\033[0m" : "\033[0;90m--\033[0m";

        double contrast = (st->env_low > 1e-6) ? (st->env_high / st->env_low) : 1.0;
        const char *cond_badge = "\033[0;32mCLR\033[0m";
        if (st->qrm_collision) {
            cond_badge = "\033[1;31mQRM\033[0m";
        } else if (fabs(st->kf_drift_hz_s) >= 1.2) {
            cond_badge = "\033[1;33mDRF\033[0m";
        } else if (contrast > 6.5 && st->last_frame_snr < contrast * 0.45) {
            cond_badge = "\033[1;35mQSB\033[0m";
        }

        printf(" \033[1;33m[%d]\033[0m \033[1;37m%6.1fHz\033[0m \033[1;36m%2.0fW\033[0m %s %s \033[1;35m%-6s\033[0m | ",
               i + 1, st->kf_freq_hz, wpm, tx_badge, cond_badge, st->current_symbol);
        print_highlighted_text(st->rolling_text, TEXT_VIEW_LEN);
        printf("\033[K\n");
    }

    for (int shown = active_count; shown < MAX_STATIONS; shown++) {
        printf(" \033[0;90m[.]   ---.-Hz --W -- ---        |\033[0m\033[K\n");
    }

    printf("\033[0;36m----------------------------------------------------------------------------------------\033[0m\033[K\n");
    printf(" \033[1;32mLast Spot:\033[0m \033[1;37m%-74s\033[0m\033[K\n", state->last_spot_banner);
    printf(" \033[0;37mControls: [1-8] Drop Track  [+/-] Squelch  [A] Auto/Man  [C] Clear Text  [Q/Enter] Quit  | NB: %lu\033[0m\033[K\n",
           state->nb_blanked_frames);
    fflush(stdout);
}
