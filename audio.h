#ifndef AUDIO_H
#define AUDIO_H

#include <signal.h>
#include "skimmer.h"

int run_wav_playback(DecoderState *state, const char *wav_path, volatile sig_atomic_t *keep_running);
int run_live_capture(DecoderState *state, volatile sig_atomic_t *keep_running);

#endif // AUDIO_H
