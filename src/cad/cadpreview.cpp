// cadpreview.cpp - a small shaded picture of a part (see cadpreview.h)
#include "cadpreview.h"

extern "C" {
#include "../render/swrender.h"
}

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace cadpreview {

Rgb metal() { return {0.74f, 0.76f, 0.79f}; }

Rgb label_colour(int i) {
    /* the studio look's accent, warning and good colours first (docs/app/DESIGN.md), then quieter ones */
    static const float C[][3] = {{0.910f, 0.333f, 0.110f}, {0.165f, 0.498f, 0.620f}, {0.118f, 0.557f, 0.306f}, {0.478f, 0.310f, 0.639f},
                                 {0.231f, 0.435f, 0.824f}, {0.690f, 0.439f, 0.039f}, {0.824f, 0.231f, 0.231f}, {0.549f, 0.427f, 0.353f},
                                 {0.361f, 0.380f, 0.439f}, {0.333f, 0.639f, 0.612f}};
    const float *c = C[(unsigned)i % (sizeof C / sizeof C[0])];
    return {c[0], c[1], c[2]};
}

namespace {

const unsigned char PAGE[3] = {0xF2, 0xF1, 0xEE}, INK[3] = {0x11, 0x11, 0x11}, DIM[3] = {0x7A, 0x7A, 0x80};

/* one view of the triangles kept, framed on the whole part's box, drawn at twice the size and filtered down */
bool view(const std::vector<double> &tris, const std::vector<Rgb> &colour, const std::vector<char> &keep, const double lo[3], const double hi[3],
          int w, int h, SwImage *out) {
    SwImage big{};
    if (!sw_image_init(&big, 2 * w, 2 * h)) return false;
    sw_clear(&big, PAGE, PAGE);
    SwCamera cam{};
    sw_camera_preset(&cam, "iso", lo, hi, 30, 2 * w, 2 * h);
    size_t n = tris.size() / 9;
    Rgb m = metal();
    for (size_t t = 0; t < n; t++) {
        if (!keep.empty() && !keep[t]) continue;
        const float *c = colour.empty() ? m.data() : colour[t].data();
        sw_triangle(&big, &cam, &tris[9 * t], &tris[9 * t + 3], &tris[9 * t + 6], c, c, c, true, 0);
    }
    bool ok = sw_downsample(&big, out);
    sw_image_free(&big);
    return ok;
}

} // namespace

bool write_png(const std::vector<double> &tris, const std::vector<Rgb> &colour, const std::vector<Key> &legend, const std::string &title,
               const std::string &path, std::string *why) {
    const int W = 480, H = 380, cols = 3, rows = ((int)legend.size() + cols - 1) / cols, strip = rows ? 18 * rows + 12 : 0;
    size_t n = tris.size() / 9;
    if (!n) return *why = "no triangles to draw", false;
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (size_t i = 0; i < 3 * n; i++)
        for (int k = 0; k < 3; k++) lo[k] = std::fmin(lo[k], tris[3 * i + k]), hi[k] = std::fmax(hi[k], tris[3 * i + k]);
    /* the cut: through the centre, containing the box's longest side and as square to the view as that allows, the
     * half nearer the eye left out */
    SwCamera cam{};
    sw_camera_preset(&cam, "iso", lo, hi, 30, W, H);
    int along = 0;
    for (int k = 1; k < 3; k++)
        if (hi[k] - lo[k] > hi[along] - lo[along]) along = k;
    double nrm[3] = {cam.forward[0], cam.forward[1], cam.forward[2]}, c[3];
    nrm[along] = 0;
    double len = std::sqrt(nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]);
    if (len < 1e-9) nrm[0] = cam.forward[0], nrm[1] = cam.forward[1], nrm[2] = cam.forward[2], len = 1;
    for (int k = 0; k < 3; k++) nrm[k] /= len, c[k] = 0.5 * (lo[k] + hi[k]);
    std::vector<char> keep(n);
    for (size_t t = 0; t < n; t++) {
        double s = 0;
        for (int k = 0; k < 3; k++) s += ((tris[9 * t + k] + tris[9 * t + 3 + k] + tris[9 * t + 6 + k]) / 3 - c[k]) * nrm[k];
        keep[t] = s >= 0;
    }
    SwImage a{}, b{}, all{};
    bool ok = view(tris, colour, {}, lo, hi, W, H, &a) && view(tris, colour, keep, lo, hi, W, H, &b) && sw_image_init(&all, 2 * W, H + strip);
    if (ok) {
        sw_clear(&all, PAGE, PAGE);
        for (int y = 0; y < H; y++) {
            std::memcpy(all.rgb + 3 * (size_t)y * (size_t)(2 * W), a.rgb + 3 * (size_t)y * (size_t)W, 3 * (size_t)W);
            std::memcpy(all.rgb + 3 * ((size_t)y * (size_t)(2 * W) + (size_t)W), b.rgb + 3 * (size_t)y * (size_t)W, 3 * (size_t)W);
        }
        sw_text(&all, 12, 10, 2, title.c_str(), INK);
        sw_text(&all, W + 12, 10, 2, "half, cut through the centre", DIM);
        for (size_t i = 0; i < legend.size(); i++) { /* the names in a strip under the views, three columns */
            const Key &k = legend[i];
            int x = 12 + (int)(i % cols) * (2 * W / cols), y = H + 4 + 18 * (int)(i / cols);
            unsigned char rgb[3] = {(unsigned char)std::lround(255 * k.rgb[0]), (unsigned char)std::lround(255 * k.rgb[1]),
                                    (unsigned char)std::lround(255 * k.rgb[2])};
            sw_rect(&all, x, y, 12, 12, rgb);
            sw_text(&all, x + 18, y - 1, 2, k.name.c_str(), INK);
        }
        unsigned char *png = nullptr;
        size_t bytes = 0;
        ok = sw_png(&all, &png, &bytes);
        if (ok) {
            std::string tmp = path + ".tmp";
            FILE *f = std::fopen(tmp.c_str(), "wb");
            ok = f && std::fwrite(png, 1, bytes, f) == bytes;
            if (f) ok = std::fclose(f) == 0 && ok;
            ok = ok && std::rename(tmp.c_str(), path.c_str()) == 0;
            if (!ok) std::remove(tmp.c_str()), *why = "cannot write " + path;
        } else *why = "the PNG could not be encoded";
        std::free(png);
    } else *why = "out of memory drawing the picture";
    sw_image_free(&a), sw_image_free(&b), sw_image_free(&all);
    return ok;
}

} // namespace cadpreview
