#include "viterbi_internal.h"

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
                gap_cost += 3.1;
            } else if (g_u < 2.45) {
                double d = (2.45 - g_u) / 0.62;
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

            // At 34+ WPM cold start, C's first (- .) can merge into one >4.6-dot pulse before Q (--.-)
            if (i == 0 && len == 3 && ch == 'G' && durs[0] >= dot_ms * 4.6 && (i + len + 4) <= n) {
                char second_ch = '\0';
                double c2 = score_viterbi_char(durs, gaps, i + len, 4, dot_ms,
                                               1, 0, 1, 0, 0, &second_ch);
                if (second_ch == 'Q' && c2 < 1e8) {
                    ch = 'C';
                    c_cost -= 1.25;
                }
            }

            if (i == 0 && len == 4 && ch == 'C' && (i + len + 4) <= n) {
                char second_ch = '\0';
                double c2 = score_viterbi_char(durs, gaps, i + len, 4, dot_ms,
                                               1, 0, 1, 0, 0, &second_ch);
                if (second_ch == 'Q' && c2 < 1e8) {
                    c_cost -= 0.85;
                }
            }
            if (i == 0 && (ch == 'F' || ch == 'G') && (i + len + 4) <= n) {
                char second_ch = '\0';
                double c2 = score_viterbi_char(durs, gaps, i + len, 4, dot_ms,
                                               1, 0, 1, 0, 0, &second_ch);
                if (second_ch == 'Q' && c2 < 1e8) {
                    c_cost += 1.25;
                }
            }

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

        for (int len = 1; len <= 6 && (i + len + 1) <= n; len++) {
            for (int skip = 0; skip <= len; skip++) {
                double blip_u = durs[i + skip] / dot_ms;
                double max_blip = 0.85;
                if (skip == 0) max_blip = 0.72;
                else if (len == 6) max_blip = 1.65;
                else if (cs_state[i] == 3 && suffix_len[i] >= 1) max_blip = 1.65;
                if (blip_u >= max_blip) continue;

                double sub_durs[6];
                double sub_gaps[6];
                int m = 0;
                for (int k = 0; k <= len; k++) {
                    if (k == skip) continue;
                    sub_durs[m] = durs[i + k];
                    if (m == 0) {
                        sub_gaps[m] = (skip == 0) ? gaps[i + 1] : gaps[i];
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

                double skip_pen = (len == 6 && ch == '?')
                                  ? (0.35 + blip_u * 0.20)
                                  : ((len == 6 && skip == 6)
                                     ? (1.05 + blip_u * 0.25)
                                     : ((cs_state[i] == 3 && suffix_len[i] == 1 && ch == 'W')
                                        ? (0.35 + blip_u * 0.15)
                                        : ((cs_state[i] == 3 && suffix_len[i] >= 1)
                                           ? (1.15 + blip_u * 0.20)
                                           : (1.45 + blip_u * 0.30))));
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
