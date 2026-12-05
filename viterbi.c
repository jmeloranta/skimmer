#include "viterbi_internal.h"
#include "calldb.h"
#include <string.h>

static int is_known_token(const char *w) {
    if (!w || w[0] == '\0') return 0;
    if (strcmp(w, "CQ") == 0 || strcmp(w, "DE") == 0 || strcmp(w, "TEST") == 0 ||
        strcmp(w, "5NN") == 0 || strcmp(w, "599") == 0 || strcmp(w, "579") == 0 ||
        strcmp(w, "TU") == 0 || strcmp(w, "QRZ") == 0 || strcmp(w, "QRZ?") == 0 ||
        strcmp(w, "BK") == 0 || strcmp(w, "AGN") == 0 || strcmp(w, "POTA") == 0 ||
        strcmp(w, "SOTA") == 0) {
        return 1;
    }
    if (strlen(w) >= 4 && calldb_exists(w)) {
        return 1;
    }
    return 0;
}

static void extract_active_word(const int *parent, const char *chosen_ch, const int *insert_space,
                                int idx, char *out_word, size_t cap) {
    char rev[36];
    int rlen = 0;
    int cur = idx;
    while (cur > 0 && parent[cur] >= 0 && rlen < 34) {
        rev[rlen++] = chosen_ch[cur];
        if (insert_space[cur]) break;
        cur = parent[cur];
    }
    size_t pos = 0;
    for (int i = rlen - 1; i >= 0 && pos + 1 < cap; i--) {
        out_word[pos++] = rev[i];
    }
    out_word[pos] = '\0';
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
    int insert_space[33];
    int cs_state[33];
    int slash_state[33];
    int prefix_len[33];
    int suffix_len[33];
    int after_punct[33];

    for (int i = 0; i <= n; i++) {
        dp[i] = 1e9;
        parent[i] = -1;
        chosen_ch[i] = '\0';
        insert_space[i] = 0;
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
        double g_u = boundary_gap_ms / dot_ms;

        // Option 0: Continue current word; Option 1: Insert word space at gap >= 2.75 dots
        int max_mode = (i > 0 && g_u >= 2.75) ? 1 : 0;

        char prev_word[36] = {0};
        double prev_word_bonus = 0.0;
        if (max_mode == 1) {
            extract_active_word(parent, chosen_ch, insert_space, i, prev_word, sizeof(prev_word));
            if (is_known_token(prev_word)) {
                prev_word_bonus = -1.35;
            }
        }

        for (int sp_mode = 0; sp_mode <= max_mode; sp_mode++) {
            double gap_cost = 0.0;
            int eff_cs     = sp_mode ? 0 : cs_state[i];
            int eff_slash  = sp_mode ? 0 : slash_state[i];
            int eff_plen   = sp_mode ? 0 : prefix_len[i];
            int eff_slen   = sp_mode ? 0 : suffix_len[i];
            int eff_apunct = sp_mode ? 0 : after_punct[i];

            if (i > 0) {
                if (sp_mode == 0) {
                    if (g_u < 1.35) {
                        gap_cost += 3.1;
                    } else if (g_u < 2.45) {
                        double d = (2.45 - g_u) / 0.62;
                        gap_cost += d * d;
                    }
                } else {
                    // Word-space transition cost (cheaper as gap approaches 3.85 dots)
                    double sp_pen = (g_u < 3.85) ? ((3.85 - g_u) * 1.45) : 0.15;
                    gap_cost += sp_pen + prev_word_bonus;
                }
            }

            for (int len = 1; len <= 6 && (i + len) <= n; len++) {
                char ch = '\0';
                double c_cost = score_viterbi_char(durs, gaps, i, len, dot_ms,
                                                   eff_cs, eff_slash,
                                                   eff_plen, eff_slen,
                                                   eff_apunct, &ch);
                if (c_cost >= 1e8) {
                    if (len <= 5) {
                        ch = '?';
                        c_cost = 7.5 + (len * 0.8);
                    } else {
                        continue;
                    }
                }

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

                double end_bonus = 0.0;
                if (i + len == n) {
                    char trail_word[36];
                    if (sp_mode == 1) {
                        trail_word[0] = ch;
                        trail_word[1] = '\0';
                    } else {
                        char base_w[36];
                        extract_active_word(parent, chosen_ch, insert_space, i, base_w, sizeof(base_w));
                        size_t bl = strlen(base_w);
                        if (bl + 1 < sizeof(trail_word)) {
                            memcpy(trail_word, base_w, bl);
                            trail_word[bl] = ch;
                            trail_word[bl + 1] = '\0';
                        } else {
                            trail_word[0] = '\0';
                        }
                    }
                    if (is_known_token(trail_word)) {
                        end_bonus = -1.35;
                    }
                }

                double total = dp[i] + gap_cost + c_cost + end_bonus;
                if (total < dp[i + len]) {
                    dp[i + len] = total;
                    parent[i + len] = i;
                    chosen_ch[i + len] = ch;
                    insert_space[i + len] = sp_mode;
                    advance_callsign_state(ch, eff_cs, eff_slash,
                                           eff_plen, eff_slen,
                                           &cs_state[i + len], &slash_state[i + len],
                                           &prefix_len[i + len], &suffix_len[i + len],
                                           &after_punct[i + len]);
                }
            }

            if (sp_mode == 1) continue; // Only evaluate skip-blip when continuing a word

            for (int len = 1; len <= 6 && (i + len + 1) <= n; len++) {
                for (int skip = 0; skip <= len; skip++) {
                    double blip_u = durs[i + skip] / dot_ms;
                    double max_blip = 0.85;
                    if (skip == 0) max_blip = 0.32;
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
			insert_space[i + len + 1] = 0;
			advance_callsign_state(ch, cs_state[i], slash_state[i],
					       prefix_len[i], suffix_len[i],
					       &cs_state[i + len + 1], &slash_state[i + len + 1],
					       &prefix_len[i + len + 1], &suffix_len[i + len + 1],
					       &after_punct[i + len + 1]);
		    }
		}
	    }
	}
    }
    char rev[72];
    int rlen = 0;
    int cur = n;
    while (cur > 0 && parent[cur] >= 0 && rlen < 70) {
      rev[rlen++] = chosen_ch[cur];
      if (insert_space[cur]) {
	rev[rlen++] = ' ';
      }
      cur = parent[cur];
    }
    size_t pos = 0;
    for (int i = rlen - 1; i >= 0 && pos + 1 < out_cap; i--) {
      out_buf[pos++] = rev[i];
    }
    out_buf[pos] = '\0';
}
