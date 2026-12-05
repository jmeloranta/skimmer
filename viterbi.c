#include "viterbi_internal.h"
#include <string.h>

void viterbi_segment_elements(const double *durs, const double *gaps, int n,
                              double dot_ms, double dah_ms, double char_gap_ms,
                              double lead_gap_ms, char *out_buf, size_t out_cap) {
    if (n <= 0 || out_cap == 0) {
        if (out_cap > 0) out_buf[0] = '\0';
        return;
    }
    if (n > 32) n = 32;
    if (dah_ms < dot_ms * 2.2) dah_ms = dot_ms * 3.0;
    if (char_gap_ms < dot_ms * 2.8) char_gap_ms = dot_ms * 3.0;

    double dp[33][4];
    int parent[33][4], parent_cs[33][4], insert_space[33][4];
    char chosen_ch[33][4];
    int slash_state[33][4], prefix_len[33][4], suffix_len[33][4], after_punct[33][4];

    for (int i = 0; i <= n; i++) {
        for (int s = 0; s < 4; s++) {
            dp[i][s] = 1e9;
            parent[i][s] = -1;
            parent_cs[i][s] = 0;
            chosen_ch[i][s] = '\0';
            insert_space[i][s] = 0;
            slash_state[i][s] = 0;
            prefix_len[i][s] = 0;
            suffix_len[i][s] = 0;
            after_punct[i][s] = 0;
        }
    }
    dp[0][0] = 0.0;

    double word_ref_ms = (char_gap_ms * 1.55 > dot_ms * 4.35) ? (char_gap_ms * 1.55) : (dot_ms * 4.35);

    for (int i = 0; i < n; i++) {
        double boundary_gap_ms = (i == 0) ? lead_gap_ms : gaps[i];

        for (int s = 0; s < 4; s++) {
            if (dp[i][s] >= 1e8) continue;

            int in_call_core = (s == 1 || s == 2 || (s == 3 && suffix_len[i][s] <= 2));
            char prev_word[36] = {0};
            int prev_known = 0;
            if (i > 0 && boundary_gap_ms >= dot_ms * 3.45) {
                extract_active_word(parent, parent_cs, chosen_ch, insert_space, i, s, prev_word, sizeof(prev_word));
                prev_known = is_known_token(prev_word);
            }
            double req_gap_ms = (s == 3 && prev_known) ? (dot_ms * 3.65)
                              : (in_call_core ? (word_ref_ms * 0.96) : (dot_ms * 3.45));
            int max_mode = (i > 0 && boundary_gap_ms >= req_gap_ms) ? 1 : 0;

            double prev_word_bonus = 0.0;
            if (max_mode == 1) {
                if (prev_known) {
                    prev_word_bonus = (s == 3) ? -2.15 : -1.95;
                } else if (strlen(prev_word) == 1 && prev_word[0] != 'R' && prev_word[0] != 'K') {
                    prev_word_bonus = 1.15;
                }
            }

            for (int sp_mode = 0; sp_mode <= max_mode; sp_mode++) {
                double gap_cost = 0.0;
                int eff_cs     = sp_mode ? 0 : s;
                int eff_slash  = sp_mode ? 0 : slash_state[i][s];
                int eff_plen   = sp_mode ? 0 : prefix_len[i][s];
                int eff_slen   = sp_mode ? 0 : suffix_len[i][s];
                int eff_apunct = sp_mode ? 0 : after_punct[i][s];

                if (i > 0) {
                    if (sp_mode == 0) {
                        double c_ratio = boundary_gap_ms / char_gap_ms;
                        if (c_ratio < 0.45) {
                            gap_cost += 3.1;
                        } else if (c_ratio < 0.85) {
                            double d = (0.85 - c_ratio) / 0.22;
                            gap_cost += 0.5 * d * d;
                        }
                    } else {
                        double sp_pen = (boundary_gap_ms < word_ref_ms)
                                        ? (((word_ref_ms - boundary_gap_ms) / dot_ms) * 1.15)
                                        : 0.10;
                        gap_cost += sp_pen + prev_word_bonus;
                    }
                }

                for (int len = 1; len <= 6 && (i + len) <= n; len++) {
                    char ch = '\0';
                    double c_cost = score_viterbi_char(durs, gaps, i, len, dot_ms, dah_ms, char_gap_ms,
                                                       eff_cs, eff_slash, eff_plen, eff_slen,
                                                       eff_apunct, &ch);
                    if (c_cost >= 1e8) {
                        if (len <= 5) {
                            ch = '?';
                            c_cost = 7.5 + (len * 0.8);
                        } else {
                            continue;
                        }
                    }

                    double slash_sp_pen = (sp_mode == 1 && (ch == '/' || (s == 3 && i + len + 5 == n))) ? 5.0 : 0.0;
                    int next_cs, next_slash, next_pre, next_suf, next_punct;
                    advance_callsign_state(ch, eff_cs, eff_slash, eff_plen, eff_slen,
                                           &next_cs, &next_slash, &next_pre, &next_suf, &next_punct);

                    double end_bonus = 0.0;
                    if (i + len == n) {
                        char trail_word[36];
                        if (sp_mode == 1) {
                            trail_word[0] = ch;
                            trail_word[1] = '\0';
                        } else {
                            char base_w[36];
                            extract_active_word(parent, parent_cs, chosen_ch, insert_space, i, s, base_w, sizeof(base_w));
                            size_t bl = strlen(base_w);
                            if (bl + 1 < sizeof(trail_word)) {
                                memcpy(trail_word, base_w, bl);
                                trail_word[bl] = ch;
                                trail_word[bl + 1] = '\0';
                            } else {
                                trail_word[0] = '\0';
                            }
                        }
                        if (strchr(trail_word, '/') != NULL && strlen(trail_word) >= 5) {
                            end_bonus = -3.25;
                        } else if (is_known_token(trail_word)) {
                            end_bonus = (strlen(trail_word) >= 6) ? -2.75 : ((next_cs == 3) ? -2.05 : -1.75);
                        }
                    }

                    double total = dp[i][s] + gap_cost + slash_sp_pen + c_cost + end_bonus;
                    if (total < dp[i + len][next_cs]) {
                        dp[i + len][next_cs] = total;
                        parent[i + len][next_cs] = i;
                        parent_cs[i + len][next_cs] = s;
                        chosen_ch[i + len][next_cs] = ch;
                        insert_space[i + len][next_cs] = sp_mode;
                        slash_state[i + len][next_cs] = next_slash;
                        prefix_len[i + len][next_cs] = next_pre;
                        suffix_len[i + len][next_cs] = next_suf;
                        after_punct[i + len][next_cs] = next_punct;
                    }
                }

                if (sp_mode == 1) continue;

                for (int len = 1; len <= 6 && (i + len + 1) <= n; len++) {
                    for (int skip = 0; skip <= len; skip++) {
                        double blip_u = durs[i + skip] / dot_ms;
                        double max_blip = (skip == 0) ? 0.35 : ((len == 6 || (s == 3 && suffix_len[i][s] >= 1)) ? 1.60 : 0.80);
                        if (blip_u >= max_blip) continue;

                        double sub_durs[6], sub_gaps[6];
                        int m = 0;
                        for (int k = 0; k <= len; k++) {
                            if (k == skip) continue;
                            sub_durs[m] = durs[i + k];
                            if (m == 0) sub_gaps[m] = (skip == 0) ? gaps[i + 1] : gaps[i];
                            else if (k == skip + 1) {
                                double raw_comb = gaps[i + skip] + durs[i + skip] + gaps[i + skip + 1];
                                sub_gaps[m] = (raw_comb > dot_ms * 1.35) ? (dot_ms * 1.35) : raw_comb;
                            } else sub_gaps[m] = gaps[i + k];
                            m++;
                        }

                        char ch = '\0';
                        double c_cost = score_viterbi_char(sub_durs, sub_gaps, 0, len, dot_ms, dah_ms, char_gap_ms,
                                                           s, slash_state[i][s], prefix_len[i][s], suffix_len[i][s],
                                                           after_punct[i][s], &ch);
                        if (c_cost >= 1e8) continue;

                        double skip_pen = (len == 6 && ch == '?') ? (0.40 + blip_u * 0.20)
                                        : ((s == 3 && suffix_len[i][s] >= 1) ? (1.10 + blip_u * 0.20)
                                        : (1.45 + blip_u * 0.30));
                        int next_cs, next_slash, next_pre, next_suf, next_punct;
                        advance_callsign_state(ch, s, slash_state[i][s], prefix_len[i][s], suffix_len[i][s],
                                               &next_cs, &next_slash, &next_pre, &next_suf, &next_punct);

                        double total = dp[i][s] + gap_cost + c_cost + skip_pen;
                        if (total < dp[i + len + 1][next_cs]) {
                            dp[i + len + 1][next_cs] = total;
                            parent[i + len + 1][next_cs] = i;
                            parent_cs[i + len + 1][next_cs] = s;
                            chosen_ch[i + len + 1][next_cs] = ch;
                            insert_space[i + len + 1][next_cs] = 0;
                            slash_state[i + len + 1][next_cs] = next_slash;
                            prefix_len[i + len + 1][next_cs] = next_pre;
                            suffix_len[i + len + 1][next_cs] = next_suf;
                            after_punct[i + len + 1][next_cs] = next_punct;
                        }
                    }
                }
            }
        }
    }

    int best_s = 0;
    for (int s = 1; s < 4; s++) {
        if (dp[n][s] < dp[n][best_s]) best_s = s;
    }

    char rev[72];
    int rlen = 0, cur = n, cur_s = best_s;
    while (cur > 0 && parent[cur][cur_s] >= 0 && rlen < 70) {
        rev[rlen++] = chosen_ch[cur][cur_s];
	if (insert_space[cur][cur_s]) rev[rlen++] = ' ';
	int pi = parent[cur][cur_s];
	int ps = parent_cs[cur][cur_s];
	cur = pi;
	cur_s = ps;
    }
    size_t pos = 0;
    for (int i = rlen - 1; i >= 0 && pos + 1 < out_cap; i--) out_buf[pos++] = rev[i];
    out_buf[pos] = '\0';
}
