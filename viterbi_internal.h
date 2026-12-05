#ifndef VITERBI_INTERNAL_H
#define VITERBI_INTERNAL_H

#include "morse_internal.h"

int is_known_token(const char *w);
void extract_active_word(const int parent[][4], const int parent_cs[][4],
                         const char chosen_ch[][4], const int insert_space[][4],
                         int idx, int cs, char *out_word, size_t cap);

double score_viterbi_char(const double *durs, const double *gaps, int start, int len,
                          double dot_ms, double dah_ms, double char_gap_ms,
                          int callsign_state, int has_slash,
                          int prefix_len, int suffix_len, int after_punct,
                          char *out_ch);

void advance_callsign_state(char ch, int cur_cs, int cur_slash,
                            int cur_pre, int cur_suf,
                            int *next_cs, int *next_slash,
                            int *next_pre, int *next_suf,
                            int *next_punct);

#endif // VITERBI_INTERNAL_H
