/* cadpreview.h - a small shaded picture of a part for whoever asked for it (docs/cad.md#the-picture): two views side
 * by side, the whole part and the half of it beyond a cut through its centre along its longest side (the inside of a
 * nozzle or a channel), drawn by the software renderer of src/render (no window, no GPU) and written as a PNG 960
 * pixels wide and 380 high, with a strip under the views naming the colours (at most 12, three to a row). */
#pragma once

#include <array>
#include <string>
#include <vector>

namespace cadpreview {

using Rgb = std::array<float, 3>; /* 0..1 */

struct Key {
    std::string name;
    Rgb rgb;
};

/* the part's own colour (the light metal of the lab's solid colour map) and a colour for the i-th named surface */
Rgb metal();
Rgb label_colour(int i);

/* tris: 9 coordinates a triangle (mm); colour: one a triangle (empty: all metal); legend: the colours named, in order;
 * title: one line over the first view. False with *why when it cannot be drawn or written. */
bool write_png(const std::vector<double> &tris, const std::vector<Rgb> &colour, const std::vector<Key> &legend, const std::string &title,
               const std::string &path, std::string *why);

} // namespace cadpreview
