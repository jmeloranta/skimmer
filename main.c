#define _POSIX_C_SOURCE 200809L
#include "skimmer.h"
#include "audio.h"
#include "morse.h"
#include "ui.h"
#include "spotter.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <signal.h>

#ifdef _WIN32
#include <windows.h>
#define SLEEP_MS(ms) Sleep(ms)
#else
#define SLEEP_MS(ms) do { \
    struct timespec ts = {(ms) / 1000, ((ms) % 1000) * 1000000L}; \
    nanosleep(&ts, NULL); \
} while (0)
#endif

static volatile sig_atomic_t g_signal_stop = 0;

static void handle_exit_signal(int sig) {
    (void)sig;
    g_signal_stop = 1;
}

int compare_doubles(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static void print_usage(const char *prog) {
    printf("Usage: %s [options] [wav_file]\n\n"
           "Options:\n"
           "  -q, --quiet            Headless mode (disable live ANSI dashboard)\n"
           "  -s, --squelch <snr>    Initial SNR squelch threshold (default: 3.8, range: 1.8-15.0)\n"
           "  -d, --dial <khz>       USB receiver VFO dial frequency in kHz (e.g., 14032.0)\n"
           "  -o, --log <path>       Transcript log file path (default: morse_log.txt)\n"
           "  -c, --csv <path>       Local spots CSV output path (default: spots.csv)\n"
           "  -h, --help             Show this help message and exit\n\n"
           "If [wav_file] is omitted, interactive audio capture device selection is launched.\n",
           prog);
}

static void init_decoder_state(DecoderState *state) {
    memset(state, 0, sizeof(DecoderState));
    state->next_track_id = 1;
    state->squelch_snr = 3.8;
    state->dial_khz = 0.0;
    state->quiet_mode = 0;
    snprintf(state->log_path, sizeof(state->log_path), "morse_log.txt");
    snprintf(state->csv_path, sizeof(state->csv_path), "spots.csv");
    state->running_rms = 0.05;
    state->ring_fill = WIN_SIZE / 2;
    atomic_init(&state->playback_finished, 0);

    for (int i = 0; i < WIN_SIZE; i++) {
        state->hann_window[i] = 0.5 * (1.0 - cos((2.0 * M_PI * i) / (WIN_SIZE - 1)));
    }
    for (int i = 0; i < CORR_WIN_SIZE; i++) {
        state->corr_hann_window[i] = 0.5 * (1.0 - cos((2.0 * M_PI * i) / (CORR_WIN_SIZE - 1)));
    }
}

static int parse_cli_args(int argc, char **argv, DecoderState *state, const char **out_wav_path) {
    *out_wav_path = NULL;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return 2;
        } else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            state->quiet_mode = 1;
        } else if (strcmp(argv[i], "-s") == 0 || strcmp(argv[i], "--squelch") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing value for %s\n", argv[i]);
                return 0;
            }
            char *endp = NULL;
            double v = strtod(argv[++i], &endp);
            if (endp == argv[i] || *endp != '\0' || v < 1.8 || v > 15.0) {
                fprintf(stderr, "Invalid squelch value '%s' (must be 1.8 to 15.0)\n", argv[i]);
                return 0;
            }
            state->squelch_snr = v;
        } else if (strcmp(argv[i], "-d") == 0 || strcmp(argv[i], "--dial") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing value for %s\n", argv[i]);
                return 0;
            }
            char *endp = NULL;
            double khz = strtod(argv[++i], &endp);
            if (endp == argv[i] || *endp != '\0' || khz < 0.0 || khz > 3000000.0) {
                fprintf(stderr, "Invalid dial frequency '%s' kHz\n", argv[i]);
                return 0;
            }
            state->dial_khz = khz;
        } else if (strcmp(argv[i], "-o") == 0 || strcmp(argv[i], "--log") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing path for %s\n", argv[i]);
                return 0;
            }
            snprintf(state->log_path, sizeof(state->log_path), "%.*s",
                     (int)(sizeof(state->log_path) - 1), argv[++i]);
        } else if (strcmp(argv[i], "-c") == 0 || strcmp(argv[i], "--csv") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing path for %s\n", argv[i]);
                return 0;
            }
            snprintf(state->csv_path, sizeof(state->csv_path), "%.*s",
                     (int)(sizeof(state->csv_path) - 1), argv[++i]);
        } else if (argv[i][0] == '-') {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            print_usage(argv[0]);
            return 0;
        } else {
            if (*out_wav_path != NULL) {
                fprintf(stderr, "Unexpected extra positional argument: %s\n", argv[i]);
                return 0;
            }
            *out_wav_path = argv[i];
        }
    }
    return 1;
}

int main(int argc, char **argv) {
    DecoderState state;
    init_decoder_state(&state);

    const char *wav_path = NULL;
    int parse_res = parse_cli_args(argc, argv, &state, &wav_path);
    if (parse_res == 2) return 0;
    if (parse_res == 0) return 1;

    if (ma_mutex_init(&state.state_mutex) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize state mutex.\n");
        return 1;
    }

    state.log_file = fopen(state.log_path, "a");
    if (state.log_file != NULL) {
        time_t now = time(NULL);
        fprintf(state.log_file, "\n--- Session started: %s", ctime(&now));
        fflush(state.log_file);
    }
    spotter_init(&state);

    AudioEngine engine;
    int audio_ok = (wav_path != NULL) ? audio_init_wav(&engine, &state, wav_path)
                                      : audio_init_mic(&engine, &state);
    if (!audio_ok) {
        spotter_cleanup(&state);
        if (state.log_file) fclose(state.log_file);
        ma_mutex_uninit(&state.state_mutex);
        return 1;
    }

    signal(SIGINT, handle_exit_signal);
    signal(SIGTERM, handle_exit_signal);
    if (!state.quiet_mode) {
        enable_ansi_terminal();
    }

    if (!audio_start(&engine)) {
        audio_cleanup(&engine);
        spotter_cleanup(&state);
        if (state.log_file) fclose(state.log_file);
        ma_mutex_uninit(&state.state_mutex);
        return 1;
    }

    if (!state.quiet_mode) {
        printf("\033[2J\033[?25l");
        fflush(stdout);
    }

    int running = 1;
    while (running && !g_signal_stop && !atomic_load(&state.playback_finished)) {
        if (!state.quiet_mode) {
            ma_mutex_lock(&state.state_mutex);
            render_dashboard(&state);
            ma_mutex_unlock(&state.state_mutex);

            int key = poll_keypress();
            if (key != -1) {
                handle_keypress(&state, key, &running);
            }
        }
        SLEEP_MS(50);
    }

    if (!state.quiet_mode) {
        ma_mutex_lock(&state.state_mutex);
        render_dashboard(&state);
        ma_mutex_unlock(&state.state_mutex);
        printf("\033[?25h\nStopped.\n");
    }

    audio_cleanup(&engine);

    ma_mutex_lock(&state.state_mutex);
    for (int i = 0; i < MAX_STATIONS; i++) {
        if (state.stations[i].active) {
            process_station_morse(&state, &state.stations[i], 0, 500.0);
            flush_station_log(&state, &state.stations[i]);
        }
    }
    ma_mutex_unlock(&state.state_mutex);

    spotter_cleanup(&state);
    if (state.log_file) fclose(state.log_file);
    ma_mutex_uninit(&state.state_mutex);
    return 0;
}
