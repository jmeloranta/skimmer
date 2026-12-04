#ifndef VITERBI_INTERNAL_H
#define VITERBI_INTERNAL_H

#include "morse_internal.h"

double score_viterbi_char(const double *durs, const double *gaps, int start, int len,
                          double dot_ms, int callsign_state, int has_slash,
                          int prefix_len, int suffix_len, int after_punct,
                          char *out_ch);

void advance_callsign_state(char ch, int cur_cs, int cur_slash,
                            int cur_pre, int cur_suf,
                            int *next_cs, int *next_slash,
                            int *next_pre, int *next_suf,
                            int *next_punct);

#endif // VITERBI_INTERNAL_H
