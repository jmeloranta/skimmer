#ifndef UI_H
#define UI_H

#include "skimmer.h"

void enable_ansi_terminal(void);
int poll_keypress(void);
void handle_keypress(DecoderState *state, int key, int *running);
int get_sorted_verified_stations(const DecoderState *state, int *sorted_idx);
void render_dashboard(const DecoderState *state);

#endif // UI_H
