#define MINIAUDIO_IMPLEMENTATION
#include "audio.h"
#include "dsp.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void process_audio_samples(DecoderState *state, const float *samples, ma_uint32 count, ma_uint32 sample_rate) {
    double step_ms = (HOP_SIZE * 1000.0) / sample_rate;
    ma_mutex_lock(&state->state_mutex);
    for (ma_uint32 i = 0; i < count; i++) {
        float s = samples[i] * INPUT_SCALE;

        double abs_s = fabs((double)s);
        state->running_rms = 0.999 * state->running_rms + 0.001 * (abs_s * abs_s);
        double rms = sqrt(state->running_rms);
        if (rms > 1e-4 && abs_s > rms * 4.5) {
            s = (s > 0.0f) ? (float)(rms * 4.5) : (float)(-rms * 4.5);
        }

        state->sample_ring[state->ring_fill++] = s;

        memmove(state->corr_ring, state->corr_ring + 1, (CORR_WIN_SIZE - 1) * sizeof(float));
        state->corr_ring[CORR_WIN_SIZE - 1] = s;

        if (state->ring_fill == WIN_SIZE) {
            process_fft_frame(state, step_ms);
            memmove(state->sample_ring, state->sample_ring + HOP_SIZE, (WIN_SIZE - HOP_SIZE) * sizeof(float));
            state->ring_fill = WIN_SIZE - HOP_SIZE;
        }
    }
    ma_mutex_unlock(&state->state_mutex);
}

static void capture_callback(ma_device *pDevice, void *pOutput, const void *pInput, ma_uint32 frameCount) {
    (void)pOutput;
    if (pInput == NULL || frameCount == 0) return;
    DecoderState *state = (DecoderState *)pDevice->pUserData;
    process_audio_samples(state, (const float *)pInput, frameCount, pDevice->sampleRate);
}

static void playback_callback(ma_device *pDevice, void *pOutput, const void *pInput, ma_uint32 frameCount) {
    (void)pInput;
    ma_decoder *pDecoder = (ma_decoder *)pDevice->pUserData;
    DecoderState *state = (DecoderState *)pDecoder->pUserData;

    float *out = (float *)pOutput;
    ma_uint64 framesRead = 0;
    ma_decoder_read_pcm_frames(pDecoder, out, frameCount, &framesRead);

    if (framesRead > 0) {
        process_audio_samples(state, out, (ma_uint32)framesRead, pDevice->sampleRate);
    }
    if (framesRead < frameCount) {
        memset(out + framesRead, 0, (frameCount - framesRead) * sizeof(float));
        atomic_store(&state->playback_finished, 1);
    }
}

int audio_init_wav(AudioEngine *engine, DecoderState *state, const char *wav_path) {
    memset(engine, 0, sizeof(AudioEngine));
    if (ma_context_init(NULL, 0, NULL, &engine->context) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize audio context.\n");
        return 0;
    }

    state->is_wav_mode = 1;

    snprintf(state->source_name, sizeof(state->source_name), "%.*s",
	     (int)(sizeof(state->source_name) - 1), wav_path);
    ma_decoder_config decConfig = ma_decoder_config_init(ma_format_f32, 1, SAMPLE_RATE);
    if (ma_decoder_init_file(wav_path, &decConfig, &engine->wav_decoder) != MA_SUCCESS) {
        fprintf(stderr, "Failed to open WAV file: %s\n", wav_path);
        ma_context_uninit(&engine->context);
        return 0;
    }
    engine->has_wav = 1;
    engine->wav_decoder.pUserData = state;

    ma_device_config devConfig = ma_device_config_init(ma_device_type_playback);
    devConfig.playback.format = ma_format_f32;
    devConfig.playback.channels = 1;
    devConfig.sampleRate = SAMPLE_RATE;
    devConfig.periodSizeInMilliseconds = 8;
    devConfig.dataCallback = playback_callback;
    devConfig.pUserData = &engine->wav_decoder;

    if (ma_device_init(&engine->context, &devConfig, &engine->device) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize playback device for WAV.\n");
        ma_decoder_uninit(&engine->wav_decoder);
        ma_context_uninit(&engine->context);
        return 0;
    }
    return 1;
}

int audio_init_mic(AudioEngine *engine, DecoderState *state) {
    memset(engine, 0, sizeof(AudioEngine));
    if (ma_context_init(NULL, 0, NULL, &engine->context) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize audio context.\n");
        return 0;
    }

    ma_device_info *pCaptureInfos;
    ma_uint32 captureCount;
    if (ma_context_get_devices(&engine->context, NULL, NULL, &pCaptureInfos, &captureCount) != MA_SUCCESS || captureCount == 0) {
        fprintf(stderr, "No audio capture devices found.\n");
        ma_context_uninit(&engine->context);
        return 0;
    }

    printf("Available Audio Capture Devices:\n");
    for (ma_uint32 i = 0; i < captureCount; i++) {
        printf("  [%u] %s%s\n", i, pCaptureInfos[i].name, pCaptureInfos[i].isDefault ? " (Default)" : "");
    }

    int selected_idx = -1;
    char input_buf[32];
    while (selected_idx < 0 || (ma_uint32)selected_idx >= captureCount) {
        printf("\nSelect capture device index [0-%u] (or press Enter for Default): ", captureCount - 1);
        if (fgets(input_buf, sizeof(input_buf), stdin) == NULL) {
            ma_context_uninit(&engine->context);
            return 0;
        }
        if (input_buf[0] == '\n' || input_buf[0] == '\r') {
            selected_idx = -1;
            break;
        }
        char *endptr;
        long val = strtol(input_buf, &endptr, 10);
        if (endptr != input_buf && (*endptr == '\n' || *endptr == '\r' || *endptr == '\0') &&
            val >= 0 && (ma_uint32)val < captureCount) {
            selected_idx = (int)val;
        } else {
            printf("Invalid selection. Please enter a number between 0 and %u.\n", captureCount - 1);
        }
    }

    ma_device_config devConfig = ma_device_config_init(ma_device_type_capture);
    devConfig.capture.pDeviceID = (selected_idx >= 0) ? &pCaptureInfos[selected_idx].id : NULL;
    devConfig.capture.format = ma_format_f32;
    devConfig.capture.channels = 1;
    devConfig.sampleRate = SAMPLE_RATE;
    devConfig.periodSizeInMilliseconds = 8;
    devConfig.dataCallback = capture_callback;
    devConfig.pUserData = state;

    if (ma_device_init(&engine->context, &devConfig, &engine->device) != MA_SUCCESS) {
        fprintf(stderr, "Failed to initialize selected capture device.\n");
        ma_context_uninit(&engine->context);
        return 0;
    }

    snprintf(state->source_name, sizeof(state->source_name), "%.*s",
	     (int)(sizeof(state->source_name) - 1), engine->device.capture.name);
    return 1;
}

int audio_start(AudioEngine *engine) {
    if (ma_device_start(&engine->device) != MA_SUCCESS) {
        fprintf(stderr, "Failed to start audio device.\n");
        return 0;
    }
    return 1;
}

void audio_cleanup(AudioEngine *engine) {
    ma_device_uninit(&engine->device);
    if (engine->has_wav) {
        ma_decoder_uninit(&engine->wav_decoder);
    }
    ma_context_uninit(&engine->context);
}
