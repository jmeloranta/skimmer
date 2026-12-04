#define _DEFAULT_SOURCE
#define MINIAUDIO_IMPLEMENTATION
#include "audio.h"
#include "dsp.h"
#include "ui.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>

static void process_audio_chunk(DecoderState *state, const float *samples, ma_uint32 frame_count, double step_ms) {
    for (ma_uint32 i = 0; i < frame_count; i++) {
        float s = samples[i];
        state->corr_ring[state->corr_head] = s;
        state->corr_head++;
        if (state->corr_head >= CORR_WIN_SIZE) state->corr_head = 0;

        state->sample_ring[state->ring_fill++] = s;
        if (state->ring_fill == WIN_SIZE) {
            double sum_sq = 0.0;
            double max_abs = 0.0;
            for (int k = 0; k < WIN_SIZE; k++) {
                double v = fabs((double)state->sample_ring[k]);
                sum_sq += v * v;
                if (v > max_abs) max_abs = v;
            }
            double rms = sqrt(sum_sq / WIN_SIZE);
            state->running_rms = (0.85 * state->running_rms) + (0.15 * rms);

            double inst_dbfs = (max_abs > 1e-5) ? (20.0 * log10(max_abs)) : -100.0;
            if (inst_dbfs > state->peak_dbfs) {
                state->peak_dbfs = (0.40 * state->peak_dbfs) + (0.60 * inst_dbfs);
            } else {
                state->peak_dbfs = (0.94 * state->peak_dbfs) + (0.06 * inst_dbfs);
            }

            if (max_abs >= 0.985) {
                state->clip_hold_frames = 40;
            } else if (state->clip_hold_frames > 0) {
                state->clip_hold_frames--;
            }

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

static void poll_ui_keys(DecoderState *state, volatile sig_atomic_t *keep_running) {
    if (state->quiet_mode) return;
    int running = (int)(*keep_running);
    int key;
    while ((key = poll_keypress()) != -1) {
        handle_keypress(state, key, &running);
    }
    if (!running) {
        *keep_running = 0;
    }
}

static int select_capture_device(ma_context *context, ma_device_info **ppCaptureInfos, ma_uint32 *pCaptureCount, int *selected_idx) {
    if (ma_context_init(NULL, 0, NULL, context) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize miniaudio context.\n");
        return 0;
    }

    ma_device_info *pPlaybackInfos = NULL;
    ma_uint32 playbackCount = 0;
    if (ma_context_get_devices(context, &pPlaybackInfos, &playbackCount, ppCaptureInfos, pCaptureCount) != MA_SUCCESS) {
        fprintf(stderr, "Failed to enumerate audio devices.\n");
        ma_context_uninit(context);
        return 0;
    }

    if (*pCaptureCount == 0) {
        fprintf(stderr, "No audio capture devices found.\n");
        ma_context_uninit(context);
        return 0;
    }

    printf("Available Audio Capture Devices:\n");
    for (ma_uint32 i = 0; i < *pCaptureCount; i++) {
        printf("  [%u] %s%s\n", i, (*ppCaptureInfos)[i].name, (*ppCaptureInfos)[i].isDefault ? " (default)" : "");
    }

    printf("Select capture device [0-%u, Enter for default]: ", *pCaptureCount - 1);
    fflush(stdout);

    char line[64];
    *selected_idx = -1;
    if (fgets(line, sizeof(line), stdin) != NULL) {
        if (strchr(line, '\n') == NULL) {
            int ch;
            while ((ch = getchar()) != '\n' && ch != EOF) {}
        }
        char *endptr = NULL;
        long val = strtol(line, &endptr, 10);
        if (endptr != line && val >= 0 && (ma_uint32)val < *pCaptureCount) {
            *selected_idx = (int)val;
        }
    }

    return 1;
}

int run_wav_playback(DecoderState *state, const char *wav_path, volatile sig_atomic_t *keep_running) {
    state->is_wav_mode = 1;
    snprintf(state->source_name, sizeof(state->source_name), "WAV: %s", wav_path);

    ma_decoder_config dec_cfg = ma_decoder_config_init(ma_format_f32, 1, SAMPLE_RATE);
    ma_decoder decoder;
    if (ma_decoder_init_file(wav_path, &dec_cfg, &decoder) != MA_SUCCESS) {
        fprintf(stderr, "Failed to open WAV file: %s\n", wav_path);
        return 0;
    }

    if (!state->quiet_mode) {
        enable_ansi_terminal();
        while (poll_keypress() != -1) {}
        printf("\033[2J\033[?25l");
        fflush(stdout);
    }

    float chunk[1024];
    double step_ms = ((double)HOP_SIZE / SAMPLE_RATE) * 1000.0;
    int frame_counter = 0;

    while (*keep_running) {
        poll_ui_keys(state, keep_running);
        if (!*keep_running) break;

        ma_uint64 frames_read = 0;
        ma_result res = ma_decoder_read_pcm_frames(&decoder, chunk, 1024, &frames_read);
        if (frames_read > 0) {
            process_audio_chunk(state, chunk, (ma_uint32)frames_read, step_ms);
            frame_counter++;
            if (!state->quiet_mode && (frame_counter % 3 == 0)) {
                ma_mutex_lock(&state->state_mutex);
                render_dashboard(state);
                ma_mutex_unlock(&state->state_mutex);
                usleep(12000);
            }
        }
        if (res != MA_SUCCESS || frames_read == 0) {
            break;
        }
    }

    float tail_silence[4096] = {0};
    for (int t = 0; t < 30 && *keep_running; t++) {
        process_audio_chunk(state, tail_silence, 4096, step_ms);
    }

    atomic_store(&state->playback_finished, 1);
    if (!state->quiet_mode) {
        ma_mutex_lock(&state->state_mutex);
        render_dashboard(state);
        ma_mutex_unlock(&state->state_mutex);
    }

    ma_decoder_uninit(&decoder);
    return 1;
}

int run_live_capture(DecoderState *state, volatile sig_atomic_t *keep_running) {
    state->is_wav_mode = 0;

    ma_context context;
    ma_device_info *pCaptureInfos = NULL;
    ma_uint32 captureCount = 0;
    int selected_idx = -1;

    if (!select_capture_device(&context, &pCaptureInfos, &captureCount, &selected_idx)) {
        return 0;
    }

    ma_device_config dev_cfg = ma_device_config_init(ma_device_type_capture);
    dev_cfg.capture.format   = ma_format_f32;
    dev_cfg.capture.channels = 1;
    dev_cfg.sampleRate       = SAMPLE_RATE;
    dev_cfg.dataCallback     = capture_data_callback;
    dev_cfg.pUserData        = state;

    if (selected_idx >= 0) {
        dev_cfg.capture.pDeviceID = &pCaptureInfos[selected_idx].id;
        snprintf(state->source_name, sizeof(state->source_name), "%.*s",
                 (int)(sizeof(state->source_name) - 1), pCaptureInfos[selected_idx].name);
    } else {
        snprintf(state->source_name, sizeof(state->source_name), "DEFAULT MIC/RADIO");
    }

    ma_device device;
    if (ma_device_init(&context, &dev_cfg, &device) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize audio capture device.\n");
        ma_context_uninit(&context);
        return 0;
    }

    if (ma_device_start(&device) != MA_SUCCESS) {
        fprintf(stderr, "Failed to start audio capture device.\n");
        ma_device_uninit(&device);
        ma_context_uninit(&context);
        return 0;
    }

    if (!state->quiet_mode) {
        enable_ansi_terminal();
        while (poll_keypress() != -1) {}
        printf("\033[2J\033[?25l");
        fflush(stdout);
    }

    while (*keep_running) {
        poll_ui_keys(state, keep_running);
        if (!*keep_running) break;

        if (!state->quiet_mode) {
            ma_mutex_lock(&state->state_mutex);
            render_dashboard(state);
            ma_mutex_unlock(&state->state_mutex);
        }
        usleep(65000);
    }

    ma_device_uninit(&device);
    ma_context_uninit(&context);
    return 1;
}
