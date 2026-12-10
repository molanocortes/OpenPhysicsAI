"""raster.py - a small raster for the campaign tools, standard library only: a PNG decoder (colour types 0, 2, 3, 4, 6
at 8 bits, every scanline filter) and encoder, an RGB canvas with filled rectangles, area-averaged image scaling, and
the 5x7 bitmap font of src/render/swrender.c (the same glyphs the engine's pictures carry), drawn at any integer scale.
The decoder is checked against tools/pngcheck.py's independent one by tools/campaigntest_report.py."""
import operator
import struct
import zlib
from itertools import accumulate

# the 5x7 font of src/render/swrender.c: 101 glyphs of 7 rows, 5 bits each (bit 4 is the left column); 0..94 are ASCII
# 32..126, then the degree sign, the multiplication sign, micro, superscript 2 and 3, plus-minus
_FONT_HEX = (
    "00000000000000040404040400040a0a0a000000000a0a1f0a1f0a0a040f140e051e0418190204081303"
    "0c12140815120d0c04080000000002040808080402080402020204080004150e1504000004041f040400"
    "000000000c04080000001f00000000000000000c0c000102040810000e11131519110e040c040404040e"
    "0e11010204081f1f02040201110e02060a121f02021f101e0101110e0608101e11110e1f010204080808"
    "0e11110e11110e0e11110f01020c000c0c000c0c00000c0c000c04080204081008040200001f001f0000"
    "080402010204080e1101020400040e11010d15150e0e1111111f11111e11111e11111e0e11101010110e"
    "1c12111111121c1f10101e10101f1f10101e1010100e11101711110f1111111f1111110e04040404040e"
    "0702020202120c111214181412111010101010101f111b1515111111111119151311110e11111111110e"
    "1e11111e1010100e11111115120d1e11111e1412110f10100e01011e1f0404040404041111111111110e"
    "11111111110a041111111515150a11110a040a11111111110a0404041f01020408101f0e08080808080e"
    "001008040201000e02020202020e040a11000000000000000000001f0804020000000000000e010f110f"
    "1010161911111e00000e1010110e01010d1311110f00000e111f100e0609081c080808000f11110f010e"
    "1010161911111104000c0404040e0200060202120c101012141814120c04040404040e00001a15151111"
    "0000161911111100000e1111110e00001e111e101000000d130f01010000161910101000000e100e011e"
    "08081c080809060000111111130d00001111110a040000111115150a0000110a040a11000011110f010e"
    "00001f0204081f020404080404020404040404040408040402040408000008150200000c12120c000000"
    "00110a040a110000001111131d100c0204080e00000e0206020e000004041f0404001f"
)
FONT = [bytes.fromhex(_FONT_HEX[14 * g:14 * g + 14]) for g in range(101)]
_EXTRA = {0xB0: 95, 0xD7: 96, 0xB5: 97, 0x3BC: 97, 0xB2: 98, 0xB3: 99, 0xB1: 100}


def glyph(ch):
    c = ord(ch)
    if 32 <= c <= 126:
        return FONT[c - 32]
    return FONT[_EXTRA.get(c, 31)]  # '?' for anything the font lacks


# ---- PNG -----------------------------------------------------------------------------------------------------------

_AND255 = (255).__and__


def _paeth(a, b, c):
    """the Paeth predictor as the PNG specification writes it; decode_png inlines it"""
    p = a + b - c
    pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
    return a if pa <= pb and pa <= pc else (b if pb <= pc else c)


def decode_png(data):
    """(width, height, rgb bytearray) of an 8-bit PNG, without interlacing; alpha is composited over white"""
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG")
    pos, idat, ihdr, plte, trns = 8, [], None, None, None
    while pos < len(data):
        (n,) = struct.unpack(">I", data[pos:pos + 4])
        kind, body = data[pos + 4:pos + 8], data[pos + 8:pos + 8 + n]
        if zlib.crc32(kind + body) & 0xFFFFFFFF != struct.unpack(">I", data[pos + 8 + n:pos + 12 + n])[0]:
            raise ValueError(f"CRC mismatch in {kind!r}")
        if kind == b"IHDR":
            ihdr = struct.unpack(">IIBBBBB", body)
        elif kind == b"PLTE":
            plte = body
        elif kind == b"tRNS":
            trns = body
        elif kind == b"IDAT":
            idat.append(body)
        elif kind == b"IEND":
            break
        pos += 12 + n
    if not ihdr:
        raise ValueError("no IHDR")
    w, h, depth, ctype, _, _, inter = ihdr
    if depth != 8 or inter != 0 or ctype not in (0, 2, 3, 4, 6):
        raise ValueError(f"unsupported PNG: depth {depth}, colour type {ctype}, interlace {inter}")
    ch = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}[ctype]
    raw = zlib.decompress(b"".join(idat))
    stride = w * ch
    if len(raw) != h * (stride + 1):
        raise ValueError("decompressed size mismatch")
    px = bytearray(h * stride)
    prev = bytearray(stride)
    for y in range(h):
        f = raw[y * (stride + 1)]
        line = bytearray(raw[y * (stride + 1) + 1:(y + 1) * (stride + 1)])
        # filters 1, 2 and 4 are reversed one channel at a time, with the same integer steps as the rule for each byte
        # (2026-11-08: the dossier's pictures decode in about half the time; checked against tools/pngcheck.py, C3b)
        if f == 1:  # the running sum of each channel, modulo 256
            for k in range(min(ch, stride)):
                line[k::ch] = bytes(map(_AND255, accumulate(line[k::ch])))
        elif f == 2:
            line = bytearray(map(_AND255, map(operator.add, line, prev)))
        elif f == 3:
            for x in range(stride):
                line[x] = (line[x] + ((line[x - ch] if x >= ch else 0) + prev[x]) // 2) & 255
        elif f == 4:  # _paeth inlined: a is the byte just decoded in this channel, b the one above, c above a
            for k in range(min(ch, stride)):
                a = (line[k] + prev[k]) & 255  # _paeth(0, b, 0) is b
                out = [a]
                for v, b, c in zip(line[k + ch::ch], prev[k + ch::ch], prev[k::ch]):
                    pa = b - c  # p - a, with p = a + b - c
                    pb = a - c  # p - b
                    pc = pa + pb  # p - c
                    if pa < 0:
                        pa = -pa
                    if pb < 0:
                        pb = -pb
                    if pc < 0:
                        pc = -pc
                    a = (v + (a if pa <= pb and pa <= pc else (b if pb <= pc else c))) & 255
                    out.append(a)
                line[k::ch] = bytes(out)
        elif f != 0:
            raise ValueError(f"bad filter {f}")
        px[y * stride:(y + 1) * stride] = line
        prev = line
    if ctype == 2:
        return w, h, px
    rgb = bytearray(w * h * 3)
    if ctype == 0:
        rgb[0::3] = px
        rgb[1::3] = px
        rgb[2::3] = px
    elif ctype == 3:
        for i, k in enumerate(px):
            a = trns[k] if trns and k < len(trns) else 255
            for c in range(3):
                rgb[3 * i + c] = (plte[3 * k + c] * a + 255 * (255 - a)) // 255
    else:
        n = 2 if ctype == 4 else 4
        for i in range(w * h):
            a = px[n * i + n - 1]
            for c in range(3):
                v = px[n * i + (0 if ctype == 4 else c)]
                rgb[3 * i + c] = (v * a + 255 * (255 - a)) // 255
    return w, h, rgb


def encode_png(w, h, rgb):
    """an RGB PNG, filter 0 (none) on every row"""
    stride = 3 * w
    raw = b"".join(b"\x00" + bytes(rgb[y * stride:(y + 1) * stride]) for y in range(h))

    def chunk(kind, body):
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body) & 0xFFFFFFFF)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


def hexrgb(s):
    s = s.lstrip("#")
    return bytes(int(s[i:i + 2], 16) for i in (0, 2, 4))


# ---- the canvas ----------------------------------------------------------------------------------------------------

class Canvas:
    def __init__(self, w, h, bg=b"\xff\xff\xff"):
        self.w, self.h = w, h
        self.px = bytearray(bytes(bg) * (w * h))

    def rect(self, x, y, w, h, rgb):
        x0, y0, x1, y1 = max(0, x), max(0, y), min(self.w, x + w), min(self.h, y + h)
        if x1 <= x0 or y1 <= y0:
            return
        row = bytes(rgb) * (x1 - x0)
        for j in range(y0, y1):
            o = 3 * (j * self.w + x0)
            self.px[o:o + len(row)] = row

    def text(self, x, y, s, scale, rgb, bold=False):
        """5x7 glyphs on a 6 x scale advance; returns the pen's end"""
        pen = x
        for ch in s:
            g = glyph(ch)
            for r in range(7):
                bits = g[r]
                for c in range(5):
                    if bits & (0x10 >> c):
                        self.rect(pen + c * scale, y + r * scale, scale + (1 if bold else 0), scale, rgb)
            pen += 6 * scale
        return pen

    @staticmethod
    def text_width(s, scale):
        return len(s) * 6 * scale - (scale if s else 0)

    def blit(self, src_w, src_h, src, x, y, tw, th):
        """the source image area-averaged into tw x th pixels at (x, y): each target pixel is the mean of the source
        area it covers, weighted by overlap, so the image's mean colour is kept"""
        sx = src_w / tw
        sy = src_h / th
        # per target column: the source columns it covers with their weights
        cols = []
        for i in range(tw):
            a, b = i * sx, (i + 1) * sx
            c = []
            k = int(a)
            while k < b and k < src_w:
                wgt = min(b, k + 1) - max(a, k)
                if wgt > 0:
                    c.append((3 * k, wgt))
                k += 1
            cols.append(c)
        for j in range(th):
            a, b = j * sy, (j + 1) * sy
            rows = []
            k = int(a)
            while k < b and k < src_h:
                wgt = min(b, k + 1) - max(a, k)
                if wgt > 0:
                    rows.append((3 * k * src_w, wgt))
                k += 1
            ty = y + j
            if ty < 0 or ty >= self.h:
                continue
            out = bytearray(3 * tw)
            for i in range(tw):
                r = g = bl = 0.0
                tot = 0.0
                for ro, rw in rows:
                    for co, cw in cols[i]:
                        wgt = rw * cw
                        o = ro + co
                        r += src[o] * wgt
                        g += src[o + 1] * wgt
                        bl += src[o + 2] * wgt
                        tot += wgt
                out[3 * i] = int(r / tot + 0.5)
                out[3 * i + 1] = int(g / tot + 0.5)
                out[3 * i + 2] = int(bl / tot + 0.5)
            x0, x1 = max(0, x), min(self.w, x + tw)
            if x1 > x0:
                o = 3 * (ty * self.w + x0)
                self.px[o:o + 3 * (x1 - x0)] = out[3 * (x0 - x):3 * (x1 - x)]

    def png(self):
        return encode_png(self.w, self.h, self.px)


def mean_rgb(w, h, px, x=0, y=0, rw=None, rh=None):
    """the mean colour of a rectangle of an RGB buffer"""
    rw = w if rw is None else rw
    rh = h if rh is None else rh
    s = [0, 0, 0]
    for j in range(y, y + rh):
        o = 3 * (j * w + x)
        row = px[o:o + 3 * rw]
        s[0] += sum(row[0::3])
        s[1] += sum(row[1::3])
        s[2] += sum(row[2::3])
    n = rw * rh
    return [v / n for v in s]
