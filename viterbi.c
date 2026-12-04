#include "morse_internal.h"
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

static double score_viterbi_char(const double *durs, const double *gaps, int start, int len,
                                 double dot_ms, int callsign_state, int has_slash,
                                 int prefix_len, int suffix_len, int after_punct,
                                 char *out_ch) {
    if (len < 1 || len > 6) return 1e9;

    char pat[8];
    double elem_cost = 0.0;
    double thresh_u = 2.05;

    for (int k = 0; k < len; k++) {
        double u = durs[start + k] / dot_ms;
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

    if (ch == '=' || ch == '+' || ch == '@' || ch == ',') {
        cost += 1.45;
    }
    if (after_punct && isalnum((unsigned char)ch)) {
        cost += 1.60;
    }
    if (len == 6 && ch == '?') {
        cost -= (callsign_state == 1 && prefix_len >= 3) ? 1.55 : 1.15;
    }
    if (len == 5 && ch == '/') {
        cost -= 0.45;
    }
    if (callsign_state == 0 && len == 5 && (ch == '9' || ch == '8')) {
        cost -= 0.45;
    }
    if (callsign_state == 0 && start == 0 && ch == 'C') {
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
        }
    }

    *out_ch = ch;
    return cost;
}

static void advance_callsign_state(char ch, int cur_cs, int cur_slash,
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

void viterbi_segment_elements(const double *durs, const double *gaps, int n,
                              double dot_ms, double lead_gap_ms, char *out_buf, size_t out_cap) {
    if (n <= 0 || out_cap == 0) {
        if (out_cap > 0) out_buf[0] = '\0';
        return;
    }
    if (n > 32) n = 32;

    double dp[33];
    int parent[33];
    char chosen_ch[33];
    int cs_state[33];
    int slash_state[33];
    int prefix_len[33];
    int suffix_len[33];
    int after_punct[33];

    for (int i = 0; i <= n; i++) {
        dp[i] = 1e9;
        parent[i] = -1;
        chosen_ch[i] = '\0';
        cs_state[i] = 0;
        slash_state[i] = 0;
        prefix_len[i] = 0;
        suffix_len[i] = 0;
        after_punct[i] = 0;
    }
    dp[0] = 0.0;

    for (int i = 0; i < n; i++) {
        if (dp[i] >= 1e8) continue;

        double boundary_gap_ms = (i == 0) ? lead_gap_ms : gaps[i];
        double gap_cost = 0.0;
        if (i > 0) {
            double g_u = boundary_gap_ms / dot_ms;
            if (g_u < 1.35) {
                gap_cost += 2.2;
            } else if (g_u < 2.45) {
                double d = (2.65 - g_u) / 0.55;
                gap_cost += d * d;
            }
        }

        for (int len = 1; len <= 6 && (i + len) <= n; len++) {
            char ch = '\0';
            double c_cost = score_viterbi_char(durs, gaps, i, len, dot_ms,
                                               cs_state[i], slash_state[i],
                                               prefix_len[i], suffix_len[i],
                                               after_punct[i], &ch);
            if (c_cost >= 1e8) continue;

            double total = dp[i] + gap_cost + c_cost;
            if (total < dp[i + len]) {
                dp[i + len] = total;
                parent[i + len] = i;
                chosen_ch[i + len] = ch;
                advance_callsign_state(ch, cs_state[i], slash_state[i],
                                       prefix_len[i], suffix_len[i],
                                       &cs_state[i + len], &slash_state[i + len],
                                       &prefix_len[i + len], &suffix_len[i + len],
                                       &after_punct[i + len]);
            }
        }

        for (int len = 2; len <= 6 && (i + len + 1) <= n; len++) {
            for (int skip = 1; skip <= len; skip++) {
                double blip_u = durs[i + skip] / dot_ms;
                double max_blip = 0.85;
                if (len == 6 && skip == 6) max_blip = 1.35;
                else if (cs_state[i] == 3 && suffix_len[i] >= 1) max_blip = 1.65;
                if (blip_u >= max_blip) continue;

                double sub_durs[6];
                double sub_gaps[6];
                int m = 0;
                for (int k = 0; k <= len; k++) {
                    if (k == skip) continue;
                    sub_durs[m] = durs[i + k];
                    if (m == 0) {
                        sub_gaps[m] = gaps[i];
                    } else if (k == skip + 1) {
                        double raw_comb = gaps[i + skip] + durs[i + skip] + gaps[i + skip + 1];
                        sub_gaps[m] = (raw_comb > dot_ms * 1.35) ? (dot_ms * 1.35) : raw_comb;
                    } else {
                        sub_gaps[m] = gaps[i + k];
                    }
                    m++;
                }

                char ch = '\0';
                double c_cost = score_viterbi_char(sub_durs, sub_gaps, 0, len, dot_ms,
                                                   cs_state[i], slash_state[i],
                                                   prefix_len[i], suffix_len[i],
                                                   after_punct[i], &ch);
                if (c_cost >= 1e8) continue;

                double skip_pen = (len == 6 && skip == 6)
                                  ? (1.05 + blip_u * 0.25)
                                  : ((cs_state[i] == 3 && suffix_len[i] >= 1)
                                     ? (1.10 + blip_u * 0.20)
                                     : (1.45 + blip_u * 0.30));
                double total = dp[i] + gap_cost + c_cost + skip_pen;
                if (total < dp[i + len + 1]) {
                    dp[i + len + 1] = total;
                    parent[i + len + 1] = i;
                    chosen_ch[i + len + 1] = ch;
                    advance_callsign_state(ch, cs_state[i], slash_state[i],
                                           prefix_len[i], suffix_len[i],
                                           &cs_state[i + len + 1], &slash_state[i + len + 1],
                                           &prefix_len[i + len + 1], &suffix_len[i + len + 1],
                                           &after_punct[i + len + 1]);
                }
            }
        }
    }

    if (dp[n] >= 1e8) {
        size_t pos = 0;
        for (int i = 0; i < n && pos + 1 < out_cap; i++) {
            out_buf[pos++] = (durs[i] < dot_ms * 2.05) ? 'E' : 'T';
        }
        out_buf[pos] = '\0';
        return;
    }

    char rev[36];
    int rlen = 0;
    int cur = n;
    while (cur > 0 && parent[cur] >= 0 && rlen < 34) {
        rev[rlen++] = chosen_ch[cur];
        cur = parent[cur];
    }

    size_t pos = 0;
    for (int i = rlen - 1; i >= 0 && pos + 1 < out_cap; i--) {
        out_buf[pos++] = rev[i];
    }
    out_buf[pos] = '\0';
}
