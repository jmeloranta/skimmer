#ifndef AUDIO_H
#define AUDIO_H

#include "miniaudio.h"
#include "skimmer.h"

typedef struct {
    ma_context context;
    ma_device device;
    ma_decoder wav_decoder;
    int has_wav;
} AudioEngine;

int audio_init_wav(AudioEngine *engine, DecoderState *state, const char *wav_path);
int audio_init_mic(AudioEngine *engine, DecoderState *state);
int audio_start(AudioEngine *engine);
void audio_cleanup(AudioEngine *engine);

#endif // AUDIO_H
