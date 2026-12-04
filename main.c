#define _DEFAULT_SOURCE
#define MINIAUDIO_IMPLEMENTATION
#include "skimmer.h"
#include "dsp.h"
#include "morse.h"
#include "calldb.h"
#include "ui.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <signal.h>
#include <unistd.h>
#include <time.h>

static volatile sig_atomic_t keep_running = 1;

static void handle_sigint(int sig) {
    (void)sig;
    keep_running = 0;
}

int compare_doubles(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static void process_audio_chunk(DecoderState *state, const float *samples, ma_uint32 frame_count, double step_ms) {
    for (ma_uint32 i = 0; i < frame_count; i++) {
        float s = samples[i];
        state->corr_ring[state->corr_head] = s;
        state->corr_head++;
        if (state->corr_head >= CORR_WIN_SIZE) state->corr_head = 0;

        state->sample_ring[state->ring_fill++] = s;
        if (state->ring_fill == WIN_SIZE) {
            double sum_sq = 0.0;
            for (int k = 0; k < WIN_SIZE; k++) {
                double v = state->sample_ring[k];
                sum_sq += v * v;
            }
            double rms = sqrt(sum_sq / WIN_SIZE);
            state->running_rms = (0.85 * state->running_rms) + (0.15 * rms);

            ma_mutex_lock(&state->state_mutex);
            process_fft_frame(state, step_ms);
            ma_mutex_unlock(&state->state_mutex);

            memmove(state->sample_ring, state->sample_ring + HOP_SIZE, (WIN_SIZE - HOP_SIZE) * sizeof(float));
            state->ring_fill = WIN_SIZE - HOP_SIZE;
        }
    }
}

static void capture_data_callback(ma_device *pDevice, void *pOutput, const void *pInput, ma_uint32 frameCount) {
    (void)pOutput;
    DecoderState *state = (DecoderState *)pDevice->pUserData;
    if (!pInput || !state) return;

    const float *in = (const float *)pInput;
    float scaled[4096];
    double step_ms = ((double)HOP_SIZE / SAMPLE_RATE) * 1000.0;

    ma_uint32 offset = 0;
    while (offset < frameCount) {
        ma_uint32 chunk = frameCount - offset;
        if (chunk > 4096) chunk = 4096;
        for (ma_uint32 i = 0; i < chunk; i++) {
            scaled[i] = in[offset + i] * INPUT_SCALE;
        }
        process_audio_chunk(state, scaled, chunk, step_ms);
        offset += chunk;
    }
}

static void print_usage(const char *prog) {
    printf("Usage: %s [options] [input.wav]\n", prog);
    printf("Options:\n");
    printf("  -s, --squelch <snr>   Set detection SNR threshold (default: 3.8)\n");
    printf("  -f, --freq <khz>      Set USB VFO dial frequency in kHz (e.g., 7030.0)\n");
    printf("  -d, --db <file>       Set callsign database path (default: MASTER.SCP)\n");
    printf("      --strict-db       Only emit DX spots found in callsign database\n");
    printf("  -l, --log <file>      Set decoded text log file (default: cw_skimmer_log.txt)\n");
    printf("  -c, --csv <file>      Set DX spot CSV log file (default: cw_spots.csv)\n");
    printf("  -q, --quiet           Headless mode (no TUI, print spots/decodes to stdout)\n");
    printf("      --debug-elements  Print early element timings on speed lock (stderr)\n");
    printf("  -h, --help            Show this help message\n");
}

int main(int argc, char **argv) {
    signal(SIGINT, handle_sigint);
    signal(SIGTERM, handle_sigint);

    DecoderState *state = calloc(1, sizeof(DecoderState));
    if (!state) {
        fprintf(stderr, "Fatal: Out of memory\n");
        return 1;
    }

    state->next_track_id = 1;
    state->squelch_snr = 3.8;
    state->dial_khz = 0.0;
    state->quiet_mode = 0;
    state->debug_elements = 0;
    state->strict_db = 0;
    snprintf(state->db_path, sizeof(state->db_path), "MASTER.SCP");
    snprintf(state->log_path, sizeof(state->log_path), "cw_skimmer_log.txt");
    snprintf(state->csv_path, sizeof(state->csv_path), "cw_spots.csv");
    snprintf(state->last_spot_banner, sizeof(state->last_spot_banner), "Listening for CQ / QRZ / Callsigns...");

    const char *wav_path = NULL;
    for (int i = 1; i < argc; i++) {
        if ((strcmp(argv[i], "-s") == 0 || strcmp(argv[i], "--squelch") == 0) && i + 1 < argc) {
            state->squelch_snr = atof(argv[++i]);
            if (state->squelch_snr < 2.0) state->squelch_snr = 2.0;
        } else if ((strcmp(argv[i], "-f") == 0 || strcmp(argv[i], "--freq") == 0) && i + 1 < argc) {
            state->dial_khz = atof(argv[++i]);
        } else if ((strcmp(argv[i], "-d") == 0 || strcmp(argv[i], "--db") == 0) && i + 1 < argc) {
            snprintf(state->db_path, sizeof(state->db_path), "%s", argv[++i]);
        } else if (strcmp(argv[i], "--strict-db") == 0) {
            state->strict_db = 1;
        } else if ((strcmp(argv[i], "-l") == 0 || strcmp(argv[i], "--log") == 0) && i + 1 < argc) {
            snprintf(state->log_path, sizeof(state->log_path), "%s", argv[++i]);
        } else if ((strcmp(argv[i], "-c") == 0 || strcmp(argv[i], "--csv") == 0) && i + 1 < argc) {
            snprintf(state->csv_path, sizeof(state->csv_path), "%s", argv[++i]);
        } else if (strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "--quiet") == 0) {
            state->quiet_mode = 1;
        } else if (strcmp(argv[i], "--debug-elements") == 0) {
            state->debug_elements = 1;
        } else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            free(state);
            return 0;
        } else if (argv[i][0] != '-') {
            wav_path = argv[i];
        }
    }

    int loaded_calls = calldb_load(state->db_path);
    if (loaded_calls > 0 && state->quiet_mode) {
        fprintf(stderr, "[CALLDB] Loaded %d callsigns from %s\n", loaded_calls, state->db_path);
    }

    if (ma_mutex_init(&state->state_mutex) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize state mutex\n");
        calldb_free();
        free(state);
        return 1;
    }

    for (int i = 0; i < WIN_SIZE; i++) {
        state->hann_window[i] = 0.5 * (1.0 - cos((2.0 * M_PI * i) / (WIN_SIZE - 1)));
    }
    for (int i = 0; i < CORR_WIN_SIZE; i++) {
        state->corr_hann_window[i] = 0.5 * (1.0 - cos((2.0 * M_PI * i) / (CORR_WIN_SIZE - 1)));
    }
    state->ring_fill = WIN_SIZE / 2;

    state->log_file = fopen(state->log_path, "a");
    if (state->log_file) {
        time_t now = time(NULL);
        struct tm *t = localtime(&now);
        char ts[32];
        strftime(ts, sizeof(ts), "%Y-%m-%d %H:%M:%S", t);
        if (state->quiet_mode) {
            printf("\n--- Session started: %s ---\n", ts);
        }
        fprintf(state->log_file, "\n--- Session started: %s ---\n", ts);
        fflush(state->log_file);
    }

    if (wav_path != NULL) {
        state->is_wav_mode = 1;
        snprintf(state->source_name, sizeof(state->source_name), "WAV: %s", wav_path);

        ma_decoder_config dec_cfg = ma_decoder_config_init(ma_format_f32, 1, SAMPLE_RATE);
        ma_decoder decoder;
        if (ma_decoder_init_file(wav_path, &dec_cfg, &decoder) != MA_SUCCESS) {
            fprintf(stderr, "Failed to open WAV file: %s\n", wav_path);
            if (state->log_file) fclose(state->log_file);
            ma_mutex_uninit(&state->state_mutex);
            calldb_free();
            free(state);
            return 1;
        }

        if (!state->quiet_mode) {
            printf("\033[2J\033[?25l");
            fflush(stdout);
        }

        float chunk[1024];
        double step_ms = ((double)HOP_SIZE / SAMPLE_RATE) * 1000.0;
        int frame_counter = 0;

        while (keep_running) {
            ma_uint64 frames_read = 0;
            ma_result res = ma_decoder_read_pcm_frames(&decoder, chunk, 1024, &frames_read);
            if (frames_read > 0) {
                process_audio_chunk(state, chunk, (ma_uint32)frames_read, step_ms);
                frame_counter++;
                if (!state->quiet_mode && (frame_counter % 3 == 0)) {
                    render_dashboard(state);
                    usleep(12000);
                }
            }
            if (res != MA_SUCCESS || frames_read == 0) {
                break;
            }
        }

        float tail_silence[4096] = {0};
        for (int t = 0; t < 30 && keep_running; t++) {
            process_audio_chunk(state, tail_silence, 4096, step_ms);
        }

        atomic_store(&state->playback_finished, 1);
        if (!state->quiet_mode) {
            render_dashboard(state);
        }

        ma_decoder_uninit(&decoder);
    } else {
        state->is_wav_mode = 0;
        snprintf(state->source_name, sizeof(state->source_name), "LIVE MIC/RADIO (48 kHz)");

        ma_device_config dev_cfg = ma_device_config_init(ma_device_type_capture);
        dev_cfg.capture.format   = ma_format_f32;
        dev_cfg.capture.channels = 1;
        dev_cfg.sampleRate       = SAMPLE_RATE;
        dev_cfg.dataCallback     = capture_data_callback;
        dev_cfg.pUserData        = state;

        ma_device device;
        if (ma_device_init(NULL, &dev_cfg, &device) != MA_SUCCESS) {
            fprintf(stderr, "Failed to initialize audio capture device.\n");
            if (state->log_file) fclose(state->log_file);
            ma_mutex_uninit(&state->state_mutex);
            calldb_free();
            free(state);
            return 1;
        }

        if (ma_device_start(&device) != MA_SUCCESS) {
            fprintf(stderr, "Failed to start audio capture device.\n");
            ma_device_uninit(&device);
            if (state->log_file) fclose(state->log_file);
            ma_mutex_uninit(&state->state_mutex);
            calldb_free();
            free(state);
            return 1;
        }

        if (!state->quiet_mode) {
            printf("\033[2J\033[?25l");
            fflush(stdout);
        }

        while (keep_running) {
            if (!state->quiet_mode) {
	      render_dashboard(state);
	    }
	    usleep(65000);
	}
	ma_device_uninit(&device);
    }
    ma_mutex_lock(&state->state_mutex);
    for (int i = 0; i < MAX_STATIONS; i++) {
      if (state->stations[i].active) {
	flush_station_log(state, &state->stations[i]);
      }
    }
    ma_mutex_unlock(&state->state_mutex);
    if (!state->quiet_mode) {
      printf("\033[?25h\033[0m\n");
    }
    if (state->log_file) fclose(state->log_file);
    if (state->spot_file) fclose(state->spot_file);
    ma_mutex_uninit(&state->state_mutex);
    calldb_free();
    free(state);
    return 0;
}
