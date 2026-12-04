#define _DEFAULT_SOURCE
#define MINIAUDIO_IMPLEMENTATION
#include "audio.h"
#include "dsp.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>

struct AudioSession {
    DecoderState *state;
    const char *wav_path;
    ma_context context;
    int has_context;
    ma_device_info *capture_infos;
    ma_uint32 capture_count;

    ma_device device;
    int device_open;

    ma_thread wav_thread;
    int wav_thread_running;
    atomic_int stop_flag;
};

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

static ma_thread_result MA_THREADCALL wav_worker_thread(void *pUserData) {
    AudioSession *sess = (AudioSession *)pUserData;
    DecoderState *state = sess->state;

    ma_decoder_config dec_cfg = ma_decoder_config_init(ma_format_f32, 1, SAMPLE_RATE);
    ma_decoder decoder;
    if (ma_decoder_init_file(sess->wav_path, &dec_cfg, &decoder) != MA_SUCCESS) {
        fprintf(stderr, "Failed to open WAV file: %s\n", sess->wav_path);
        atomic_store(&state->playback_finished, 1);
        return (ma_thread_result)0;
    }

    float chunk[1024];
    double step_ms = ((double)HOP_SIZE / SAMPLE_RATE) * 1000.0;
    int frame_counter = 0;

    while (!atomic_load(&sess->stop_flag)) {
        ma_uint64 frames_read = 0;
        ma_result res = ma_decoder_read_pcm_frames(&decoder, chunk, 1024, &frames_read);
        if (frames_read > 0) {
            process_audio_chunk(state, chunk, (ma_uint32)frames_read, step_ms);
            frame_counter++;
            if (frame_counter % 3 == 0) {
                usleep(12000);
            }
        }
        if (res != MA_SUCCESS || frames_read == 0) {
            break;
        }
    }

    float tail_silence[4096] = {0};
    for (int t = 0; t < 30 && !atomic_load(&sess->stop_flag); t++) {
        process_audio_chunk(state, tail_silence, 4096, step_ms);
    }

    atomic_store(&state->playback_finished, 1);
    ma_decoder_uninit(&decoder);
    return (ma_thread_result)0;
}

AudioSession *audio_session_create(DecoderState *state, const char *wav_path) {
    AudioSession *sess = calloc(1, sizeof(AudioSession));
    if (!sess) return NULL;
    sess->state = state;
    sess->wav_path = wav_path;
    atomic_init(&sess->stop_flag, 0);

    if (wav_path != NULL) {
        state->is_wav_mode = 1;
        snprintf(state->source_name, sizeof(state->source_name), "WAV: %s", wav_path);
        return sess;
    }

    state->is_wav_mode = 0;
    if (ma_context_init(NULL, 0, NULL, &sess->context) == MA_SUCCESS) {
        sess->has_context = 1;
        ma_device_info *pPlayback = NULL;
        ma_uint32 playbackCount = 0;
        ma_context_get_devices(&sess->context, &pPlayback, &playbackCount, &sess->capture_infos, &sess->capture_count);
    }
    return sess;
}

int audio_session_get_device_count(AudioSession *sess) {
    return sess ? (int)sess->capture_count : 0;
}

const char *audio_session_get_device_name(AudioSession *sess, int index, int *is_default) {
    if (!sess || index < 0 || (ma_uint32)index >= sess->capture_count) return NULL;
    if (is_default) *is_default = sess->capture_infos[index].isDefault;
    return sess->capture_infos[index].name;
}

int audio_session_start(AudioSession *sess, int device_index) {
    if (!sess) return 0;
    audio_session_stop(sess);
    atomic_store(&sess->stop_flag, 0);

    if (sess->wav_path != NULL) {
        if (ma_thread_create(&sess->wav_thread, ma_thread_priority_normal, 0, wav_worker_thread, sess, NULL) != MA_SUCCESS) {
            return 0;
        }
        sess->wav_thread_running = 1;
        return 1;
    }

    if (!sess->has_context || sess->capture_count == 0) return 0;

    ma_device_config dev_cfg = ma_device_config_init(ma_device_type_capture);
    dev_cfg.capture.format   = ma_format_f32;
    dev_cfg.capture.channels = 1;
    dev_cfg.sampleRate       = SAMPLE_RATE;
    dev_cfg.dataCallback     = capture_data_callback;
    dev_cfg.pUserData        = sess->state;

    if (device_index >= 0 && (ma_uint32)device_index < sess->capture_count) {
        dev_cfg.capture.pDeviceID = &sess->capture_infos[device_index].id;
        snprintf(sess->state->source_name, sizeof(sess->state->source_name), "%.*s",
                 (int)(sizeof(sess->state->source_name) - 1), sess->capture_infos[device_index].name);
    } else {
        snprintf(sess->state->source_name, sizeof(sess->state->source_name), "DEFAULT CAPTURE");
    }

    if (ma_device_init(&sess->context, &dev_cfg, &sess->device) != MA_SUCCESS) {
        return 0;
    }
    if (ma_device_start(&sess->device) != MA_SUCCESS) {
        ma_device_uninit(&sess->device);
        return 0;
    }
    sess->device_open = 1;
    return 1;
}

void audio_session_stop(AudioSession *sess) {
    if (!sess) return;
    atomic_store(&sess->stop_flag, 1);
    if (sess->wav_thread_running) {
        ma_thread_wait(&sess->wav_thread);
        sess->wav_thread_running = 0;
    }
    if (sess->device_open) {
        ma_device_uninit(&sess->device);
        sess->device_open = 0;
    }
}

void audio_session_destroy(AudioSession *sess) {
    if (!sess) return;
    audio_session_stop(sess);
    if (sess->has_context) {
        ma_context_uninit(&sess->context);
        sess->has_context = 0;
    }
    free(sess);
}

int run_wav_playback_quiet(DecoderState *state, const char *wav_path, volatile sig_atomic_t *keep_running) {
    state->is_wav_mode = 1;
    snprintf(state->source_name, sizeof(state->source_name), "WAV: %s", wav_path);

    ma_decoder_config dec_cfg = ma_decoder_config_init(ma_format_f32, 1, SAMPLE_RATE);
    ma_decoder decoder;
    if (ma_decoder_init_file(wav_path, &dec_cfg, &decoder) != MA_SUCCESS) {
        fprintf(stderr, "Failed to open WAV file: %s\n", wav_path);
        return 0;
    }

    float chunk[1024];
    double step_ms = ((double)HOP_SIZE / SAMPLE_RATE) * 1000.0;

    while (*keep_running) {
        ma_uint64 frames_read = 0;
        ma_result res = ma_decoder_read_pcm_frames(&decoder, chunk, 1024, &frames_read);
        if (frames_read > 0) {
            process_audio_chunk(state, chunk, (ma_uint32)frames_read, step_ms);
        }
        if (res != MA_SUCCESS || frames_read == 0) break;
    }

    float tail_silence[4096] = {0};
    for (int t = 0; t < 30 && *keep_running; t++) {
        process_audio_chunk(state, tail_silence, 4096, step_ms);
    }

    atomic_store(&state->playback_finished, 1);
    ma_decoder_uninit(&decoder);
    return 1;
}

int run_live_capture_quiet(DecoderState *state, volatile sig_atomic_t *keep_running) {
    AudioSession *sess = audio_session_create(state, NULL);
    if (!sess || !audio_session_start(sess, -1)) {
        fprintf(stderr, "Failed to start audio capture device.\n");
        audio_session_destroy(sess);
        return 0;
    }
    while (*keep_running) {
        usleep(65000);
    }
    audio_session_destroy(sess);
    return 1;
}
