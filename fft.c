#include "dsp.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

void fft_radix2(double *real, double *imag, int n) {
    int j = 0;
    for (int i = 0; i < n; i++) {
        if (i < j) {
            double tr = real[i]; real[i] = real[j]; real[j] = tr;
            double ti = imag[i]; imag[i] = imag[j]; imag[j] = ti;
        }
        int m = n >> 1;
        while (m >= 1 && j >= m) {
            j -= m;
            m >>= 1;
        }
        j += m;
    }

    for (int m = 2; m <= n; m <<= 1) {
        int half_m = m >> 1;
        double theta = -2.0 * M_PI / m;
        double w_step_r = cos(theta);
        double w_step_i = sin(theta);

        for (int k = 0; k < n; k += m) {
            double w_r = 1.0;
            double w_i = 0.0;
            for (int jj = 0; jj < half_m; jj++) {
                int even = k + jj;
                int odd  = even + half_m;
                double t_r = w_r * real[odd] - w_i * imag[odd];
                double t_i = w_r * imag[odd] + w_i * real[odd];

                real[odd]  = real[even] - t_r;
                imag[odd]  = imag[even] - t_i;
                real[even] += t_r;
                imag[even] += t_i;

                double next_w_r = w_r * w_step_r - w_i * w_step_i;
                w_i = w_r * w_step_i + w_i * w_step_r;
                w_r = next_w_r;
            }
        }
    }
}

double estimate_band_noise(const double *mags, double *out_p75) {
    double sorted[NUM_BINS];
    memcpy(sorted, mags, NUM_BINS * sizeof(double));
    qsort(sorted, NUM_BINS, sizeof(double), compare_doubles);
    double noise = sorted[NUM_BINS / 2];
    if (noise < 1e-6) noise = 1e-6;
    if (out_p75) {
        double p75 = sorted[(NUM_BINS * 3) / 4];
        *out_p75 = (p75 < noise) ? noise : p75;
    }
    return noise;
}

double bin_to_hz(int rel_bin) {
    return (MIN_BIN + rel_bin) * BIN_HZ;
}

int hz_to_bin(double hz) {
    int b = (int)floor((hz / BIN_HZ) - MIN_BIN + 0.5);
    if (b < 0) b = 0;
    if (b >= NUM_BINS) b = NUM_BINS - 1;
    return b;
}

double interpolate_subbin_hz(const double *mags, int peak_bin) {
    double center_hz = bin_to_hz(peak_bin);
    if (peak_bin <= 0 || peak_bin >= NUM_BINS - 1) return center_hz;

    double m_left   = mags[peak_bin - 1];
    double m_center = mags[peak_bin];
    double m_right  = mags[peak_bin + 1];

    if (m_center <= m_left || m_center <= m_right || m_left <= 1e-9 || m_right <= 1e-9) {
        return center_hz;
    }

    double alpha = log(m_left);
    double beta  = log(m_center);
    double gamma = log(m_right);

    double denom = alpha - (2.0 * beta) + gamma;
    if (fabs(denom) < 1e-12) return center_hz;

    double delta = 0.5 * (alpha - gamma) / denom;
    if (delta > 0.5)  delta = 0.5;
    if (delta < -0.5) delta = -0.5;

    return (MIN_BIN + peak_bin + delta) * BIN_HZ;
}
