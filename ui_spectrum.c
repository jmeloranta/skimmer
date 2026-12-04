#include "ui_spectrum.h"
#include "ui_markup.h"
#include "dsp.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

#define WF_ROWS 120

struct UiSpectrum {
    DecoderState *state;
    GtkWidget *area;
    cairo_surface_t *wf_surface;
    double raw_spec[NUM_BINS];
    double smooth_spec[NUM_BINS];
    double smooth_peak;
    int initialized;
};

static uint32_t waterfall_pixel(double norm) {
    if (!isfinite(norm) || norm < 0.0) norm = 0.0;
    if (norm > 1.0) norm = 1.0;
    double r, g, b;
    if (norm < 0.25) {
        double t = norm / 0.25;
        r = 0.03; g = 0.06 + t * 0.18; b = 0.14 + t * 0.36;
    } else if (norm < 0.55) {
        double t = (norm - 0.25) / 0.30;
        r = 0.03 + t * 0.12; g = 0.24 + t * 0.56; b = 0.50 + t * 0.35;
    } else if (norm < 0.85) {
        double t = (norm - 0.55) / 0.30;
        r = 0.15 + t * 0.82; g = 0.80 + t * 0.15; b = 0.85 * (1.0 - t);
    } else {
        double t = (norm - 0.85) / 0.15;
        r = 0.97 + t * 0.03; g = 0.95 * (1.0 - t * 0.65); b = t * 0.2;
    }
    uint32_t ir = (uint32_t)(r * 255.0);
    uint32_t ig = (uint32_t)(g * 255.0);
    uint32_t ib = (uint32_t)(b * 255.0);
    return (0xFFu << 24) | (ir << 16) | (ig << 8) | ib;
}

static void on_destroy_spectrum(gpointer data) {
    UiSpectrum *sp = (UiSpectrum *)data;
    if (sp->wf_surface) {
        cairo_surface_destroy(sp->wf_surface);
        sp->wf_surface = NULL;
    }
    g_free(sp);
}

void ui_spectrum_tick(UiSpectrum *sp) {
    if (!sp || !sp->state || !sp->wf_surface) return;

    double noise_floor = 1e-4;
    ma_mutex_lock(&sp->state->state_mutex);
    memcpy(sp->raw_spec, sp->state->display_spectrum, sizeof(sp->raw_spec));
    noise_floor = sp->state->avg_noise_floor;
    ma_mutex_unlock(&sp->state->state_mutex);

    if (!isfinite(noise_floor) || noise_floor < 1e-5) noise_floor = 1e-5;

    for (int b = 0; b < NUM_BINS; b++) {
        if (!isfinite(sp->raw_spec[b]) || sp->raw_spec[b] < 0.0) {
            sp->raw_spec[b] = 0.0;
        }
    }

    for (int b = 0; b < NUM_BINS; b++) {
        double left  = (b > 0) ? sp->raw_spec[b - 1] : sp->raw_spec[b];
        double mid   = sp->raw_spec[b];
        double right = (b < NUM_BINS - 1) ? sp->raw_spec[b + 1] : sp->raw_spec[b];
        double spatial = 0.20 * left + 0.60 * mid + 0.20 * right;

        if (!sp->initialized || !isfinite(sp->smooth_spec[b])) {
            sp->smooth_spec[b] = spatial;
        } else {
            double alpha = (spatial > sp->smooth_spec[b]) ? 0.45 : 0.25;
            sp->smooth_spec[b] = (1.0 - alpha) * sp->smooth_spec[b] + alpha * spatial;
        }
    }

    double target_peak = noise_floor * 7.0;
    for (int b = 0; b < NUM_BINS; b++) {
        if (sp->smooth_spec[b] > target_peak) target_peak = sp->smooth_spec[b];
    }
    if (!isfinite(target_peak) || target_peak < 1e-4) target_peak = 1e-4;

    if (!sp->initialized || !isfinite(sp->smooth_peak) || sp->smooth_peak < 1e-4) {
        sp->smooth_peak = target_peak;
        sp->initialized = 1;
    } else {
        double p_alpha = (target_peak > sp->smooth_peak) ? 0.20 : 0.04;
        sp->smooth_peak = (1.0 - p_alpha) * sp->smooth_peak + p_alpha * target_peak;
    }

    cairo_surface_flush(sp->wf_surface);
    unsigned char *buf = cairo_image_surface_get_data(sp->wf_surface);
    int stride = cairo_image_surface_get_stride(sp->wf_surface);

    memmove(buf + stride, buf, (size_t)(WF_ROWS - 1) * (size_t)stride);
    uint32_t *top_row = (uint32_t *)buf;
    for (int b = 0; b < NUM_BINS; b++) {
        double val = 0.70 * sp->raw_spec[b] + 0.30 * sp->smooth_spec[b];
        top_row[b] = waterfall_pixel(val / sp->smooth_peak);
    }
    cairo_surface_mark_dirty(sp->wf_surface);

    gtk_widget_queue_draw(sp->area);
}

static void on_draw_spectrum(GtkDrawingArea *area, cairo_t *cr, int width, int height, gpointer user_data) {
    (void)area;
    UiSpectrum *sp = (UiSpectrum *)user_data;
    if (!sp || !sp->state || width <= 0 || height <= 0) return;

    int sorted_idx[MAX_STATIONS];
    double track_hz[MAX_STATIONS];
    int track_tx[MAX_STATIONS];

    ma_mutex_lock(&sp->state->state_mutex);
    int active_count = get_sorted_verified_stations(sp->state, sorted_idx);
    for (int i = 0; i < active_count; i++) {
        track_hz[i] = sp->state->stations[sorted_idx[i]].kf_freq_hz;
        track_tx[i] = sp->state->stations[sorted_idx[i]].is_tone_active;
    }
    ma_mutex_unlock(&sp->state->state_mutex);

    double peak = (isfinite(sp->smooth_peak) && sp->smooth_peak > 1e-4) ? sp->smooth_peak : 1e-4;
    int spec_h = (int)(height * 0.45);
    if (spec_h < 40) spec_h = 40;
    int axis_h = 20;
    int wf_y = spec_h + axis_h;
    int wf_h = height - wf_y;

    cairo_set_source_rgb(cr, 0.05, 0.07, 0.10);
    cairo_rectangle(cr, 0, 0, width, height);
    cairo_fill(cr);

    double min_hz = bin_to_hz(0);
    double max_hz = bin_to_hz(NUM_BINS - 1);
    double span_hz = max_hz - min_hz;

    // Frequency grid & labels
    cairo_set_line_width(cr, 1.0);
    cairo_select_font_face(cr, "Monospace", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_NORMAL);
    cairo_set_font_size(cr, 10.5);
    for (int hz = 500; hz <= 5000; hz += 500) {
        double x = ((hz - min_hz) / span_hz) * width;
        cairo_set_source_rgba(cr, 0.25, 0.32, 0.40, 0.45);
        cairo_move_to(cr, x, 0);
        cairo_line_to(cr, x, spec_h);
        cairo_stroke(cr);

        char lbl[16];
        snprintf(lbl, sizeof(lbl), "%d", hz);
        double lbl_x = x - 14;
        if (lbl_x + 32 > width) lbl_x = width - 34;
        cairo_set_source_rgb(cr, 0.65, 0.72, 0.80);
        cairo_move_to(cr, lbl_x, spec_h + 14);
        cairo_show_text(cr, lbl);
    }

    // Spectrum baseline
    cairo_set_source_rgba(cr, 0.30, 0.40, 0.50, 0.6);
    cairo_move_to(cr, 0, spec_h);
    cairo_line_to(cr, width, spec_h);
    cairo_stroke(cr);

    // Smoothed spectrum curve
    cairo_new_path(cr);
    cairo_move_to(cr, 0, spec_h);
    for (int b = 0; b < NUM_BINS; b++) {
        double x = ((double)b / (NUM_BINS - 1)) * width;
        double norm = sp->smooth_spec[b] / peak;
        if (!isfinite(norm) || norm < 0.0) norm = 0.0;
        if (norm > 1.0) norm = 1.0;
        double y = spec_h - (norm * (spec_h - 6));
        cairo_line_to(cr, x, y);
    }
    cairo_line_to(cr, width, spec_h);
    cairo_close_path(cr);
    cairo_set_source_rgba(cr, 0.20, 0.75, 0.90, 0.30);
    cairo_fill_preserve(cr);
    cairo_set_source_rgb(cr, 0.35, 0.88, 1.0);
    cairo_set_line_width(cr, 1.8);
    cairo_stroke(cr);

    // Blit pre-rendered waterfall surface clipped strictly to the waterfall region
    if (wf_h > 4 && sp->wf_surface) {
        cairo_save(cr);
        cairo_rectangle(cr, 0, wf_y, width, wf_h);
        cairo_clip(cr);
        cairo_translate(cr, 0, wf_y);
        cairo_scale(cr, (double)width / NUM_BINS, (double)wf_h / WF_ROWS);
        cairo_set_source_surface(cr, sp->wf_surface, 0, 0);
        cairo_pattern_set_extend(cairo_get_source(cr), CAIRO_EXTEND_PAD);
        cairo_pattern_set_filter(cairo_get_source(cr), CAIRO_FILTER_BILINEAR);
        cairo_paint(cr);
        cairo_restore(cr);
    }

    // Active station markers
    cairo_set_font_size(cr, 11.0);
    for (int i = 0; i < active_count; i++) {
        if (!isfinite(track_hz[i])) continue;
        double x = ((track_hz[i] - min_hz) / span_hz) * width;
        if (track_tx[i]) {
            cairo_set_source_rgba(cr, 0.25, 0.95, 0.45, 0.90);
        } else {
            cairo_set_source_rgba(cr, 0.25, 0.80, 0.45, 0.50);
        }
        cairo_set_line_width(cr, 1.5);
        cairo_move_to(cr, x, 0);
        cairo_line_to(cr, x, height);
        cairo_stroke(cr);

        char tag[16];
        snprintf(tag, sizeof(tag), "[%d]", i + 1);
        cairo_set_source_rgb(cr, 0.95, 0.85, 0.35);
        cairo_move_to(cr, x + 3, 12);
        cairo_show_text(cr, tag);
    }
}

UiSpectrum *ui_spectrum_create(GtkWidget *parent, DecoderState *state) {
    UiSpectrum *sp = g_new0(UiSpectrum, 1);
    sp->state = state;
    sp->smooth_peak = 1e-4;
    sp->wf_surface = cairo_image_surface_create(CAIRO_FORMAT_ARGB32, NUM_BINS, WF_ROWS);

    cairo_surface_flush(sp->wf_surface);
    unsigned char *buf = cairo_image_surface_get_data(sp->wf_surface);
    int stride = cairo_image_surface_get_stride(sp->wf_surface);
    uint32_t bg = waterfall_pixel(0.0);
    for (int r = 0; r < WF_ROWS; r++) {
        uint32_t *row = (uint32_t *)(buf + r * stride);
        for (int b = 0; b < NUM_BINS; b++) {
            row[b] = bg;
        }
    }
    cairo_surface_mark_dirty(sp->wf_surface);

    sp->area = gtk_drawing_area_new();
    gtk_drawing_area_set_content_height(GTK_DRAWING_AREA(sp->area), 230);
    gtk_widget_set_size_request(sp->area, -1, 210);
    gtk_widget_set_vexpand(sp->area, TRUE);
    gtk_drawing_area_set_draw_func(GTK_DRAWING_AREA(sp->area), on_draw_spectrum, sp, on_destroy_spectrum);
    gtk_box_append(GTK_BOX(parent), sp->area);
    return sp;
}
