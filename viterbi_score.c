#include "viterbi_internal.h"
#include <ctype.h>

static double cw_char_prior_cost(char ch) {
    switch (ch) {
        case 'E': case 'T': case 'A': case 'N':
        case 'I': case 'S': case 'R': case 'D':
        case 'C': case 'K': case 'M': case 'O':
        case 'W': case 'U': case 'L': case 'P':
        case 'G': case 'B': case 'Y':
            return 0.36;
        case 'H': case 'V': case 'F': case 'J':
        case 'X': case 'Z': case 'Q':
            return 0.62;
        default:
            if (isdigit((unsigned char)ch)) return 0.42;
            return 0.48;
    }
}

double score_viterbi_char(const double *durs, const double *gaps, int start, int len,
                          double dot_ms, int callsign_state, int has_slash,
                          int prefix_len, int suffix_len, int after_punct,
                          char *out_ch) {
    if (len < 1 || len > 6) return 1e9;

    char pat[8];
    double elem_cost = 0.0;

    for (int k = 0; k < len; k++) {
        double u = durs[start + k] / dot_ms;
        double thresh_u = (len == 6 && k == 5 && callsign_state == 1 && prefix_len >= 3) ? 2.45 : 2.05;

        if (u < thresh_u) {
            pat[k] = '.';
            double diff = (u - 1.0) / 0.42;
            elem_cost += diff * diff;
            if (len == 1 && u > 1.45) {
                elem_cost += 0.65;
            }
        } else {
            pat[k] = '-';
            double diff = (u - 3.0) / 0.72;
            elem_cost += diff * diff;
        }

        if (k > 0) {
            double g_u = gaps[start + k] / dot_ms;
            if (g_u > 2.85) return 1e9;
            if (g_u > 1.75) {
                double g_pen = (g_u - 1.45) / 0.85;
                elem_cost += g_pen * g_pen;
            }
        }
    }
    pat[len] = '\0';

    char ch = decode_symbol(pat);
    if (ch == '\0') return 1e9;

    double cost = elem_cost + cw_char_prior_cost(ch);

    if (callsign_state == 3 && (ch == 'X' || ch == 'Y' || ch == 'Z' || ch == 'Q')) {
        cost -= 0.26;
    }

    if (len == 1 && ch == 'E' && callsign_state == 1 && prefix_len >= 3) {
        cost += 0.55;
    }

    if (ch == '=' || ch == '+' || ch == '@' || ch == ',') {
        cost += 1.85;
    }
    if (after_punct && isalnum((unsigned char)ch)) {
        cost += 1.60;
    }
    if (len == 6 && ch == '?') {
        cost -= (callsign_state == 1 && prefix_len >= 3) ? 1.95 : 1.35;
    }
    if (len == 5 && ch == '/') {
        cost -= 0.65;
    }
    if (callsign_state == 0 && len == 5 && (ch == '9' || ch == '8')) {
        cost -= 0.45;
    }
    if (callsign_state == 0 && start == 0 && (ch == 'C' || ch == 'K' || ch == 'W')) {
        cost -= 0.55;
    }
    if (callsign_state == 1 && isdigit((unsigned char)ch)) {
        if (prefix_len >= 1 && prefix_len <= 2) {
            cost -= 0.35;
        } else if (prefix_len >= 3) {
            cost += 0.85;
        }
    }
    if (callsign_state == 3 && !has_slash) {
        if (isdigit((unsigned char)ch)) {
            cost += 1.65;
        } else if (isalpha((unsigned char)ch) && suffix_len >= 3) {
            cost += 0.85;
        } else if (suffix_len == 1 && ch == 'W') {
            cost -= 0.35;
        }
    }

    *out_ch = ch;
    return cost;
}

void advance_callsign_state(char ch, int cur_cs, int cur_slash,
                            int cur_pre, int cur_suf,
                            int *next_cs, int *next_slash,
                            int *next_pre, int *next_suf,
                            int *next_punct) {
    *next_cs = cur_cs;
    *next_slash = cur_slash;
    *next_pre = cur_pre;
    *next_suf = cur_suf;
    *next_punct = (ch == '?' || ch == '.' || ch == ',');

    if (ch == '/') {
        *next_slash = 1;
        *next_cs = 0;
        *next_pre = 0;
        *next_suf = 0;
    } else if (!cur_slash) {
        if (cur_cs == 0 && isalpha((unsigned char)ch)) {
            *next_cs = 1;
            *next_pre = 1;
        } else if (cur_cs == 1 && isalpha((unsigned char)ch)) {
            *next_pre = cur_pre + 1;
        } else if (cur_cs == 1 && isdigit((unsigned char)ch)) {
            *next_cs = 2;
        } else if (cur_cs == 2 && isalpha((unsigned char)ch)) {
            *next_cs = 3;
            *next_suf = 1;
        } else if (cur_cs == 3 && isalpha((unsigned char)ch)) {
            *next_suf = cur_suf + 1;
        }
    }
}
