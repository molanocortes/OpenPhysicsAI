#!/usr/bin/env python3
"""labwrite.py - write the lab's one result format (src/lab/labio.h) from Python, so that an outside engine's answer
opens in the app, labfilm and labprobe like any solver's (GOALS.md G26). Byte for byte the layout labio.c writes:
"OPLAB01\\n", a uint32 header length and the JSON header, then frames ("FRAM", a uint64 byte count, the frame: its time
as a double, then parts, each "PART", its kind, a 48-byte name, its geometry, a field count and the fields, each
"FELD", a 48-byte name, its location, a uint64 count and float32 values).

    w = LabWriter('out.lab', {'domain': 'engine', 'title': '...', 'fields': {'p': 'Pa'}})
    w.frame_begin(0.0); w.part_points('cells', xyz); w.field('p', 1, values); w.frame_end(); w.close()
"""
import json
import struct

import numpy as np

LAB_BLOCKS, LAB_POINTS, LAB_CELLS = 1, 2, 3
AT_CELL, AT_NODE = 0, 1


def _name(s):
    b = s.encode()[:47]
    return b + b"\0" * (48 - len(b))


class LabWriter:
    def __init__(self, path, header):
        self.f = open(path, "wb")
        h = json.dumps(header).encode()
        self.f.write(b"OPLAB01\n" + struct.pack("<I", len(h)) + h)
        self.buf = None
        self.nf_at = None
        self.frames = 0

    def frame_begin(self, time):
        self.buf = bytearray(struct.pack("<d", float(time)))
        self.nf_at = None

    def _close_part(self):
        self.nf_at = None

    def _part(self, kind, name):
        self.buf += b"PART" + struct.pack("<i", kind) + _name(name)

    def _open_fields(self):
        self.nf_at = len(self.buf)
        self.buf += struct.pack("<i", 0)

    def part_points(self, name, xyz):
        xyz = np.ascontiguousarray(xyz, dtype="<f8").reshape(-1, 3)
        self._part(LAB_POINTS, name)
        self.buf += struct.pack("<i", len(xyz)) + xyz.tobytes()
        self._open_fields()

    def part_cells(self, name, xyz, conn, cell_type):
        xyz = np.ascontiguousarray(xyz, dtype="<f8").reshape(-1, 3)
        conn = np.ascontiguousarray(conn, dtype="<i4").reshape(-1, cell_type)
        self._part(LAB_CELLS, name)
        self.buf += struct.pack("<i", len(xyz)) + xyz.tobytes() + struct.pack("<2i", len(conn), cell_type) + conn.tobytes()
        self._open_fields()

    def part_blocks(self, name, blocks):
        """blocks: [(n[3], level, plane, origin[3], dx[3])]"""
        self._part(LAB_BLOCKS, name)
        self.buf += struct.pack("<i", len(blocks))
        for n, level, plane, o, dx in blocks:
            self.buf += struct.pack("<5i", n[0], n[1], n[2], level, plane) + struct.pack("<3d", *o) + struct.pack("<3d", *dx)
        self._open_fields()

    def field(self, name, location, data):
        if self.nf_at is None:
            raise ValueError("a field needs a part before it")
        v = np.ascontiguousarray(data, dtype="<f4").ravel()
        self.buf += b"FELD" + _name(name) + struct.pack("<i", location) + struct.pack("<Q", v.size) + v.tobytes()
        n = struct.unpack_from("<i", self.buf, self.nf_at)[0] + 1
        struct.pack_into("<i", self.buf, self.nf_at, n)

    def frame_end(self):
        self.f.write(b"FRAM" + struct.pack("<Q", len(self.buf)) + bytes(self.buf))
        self.f.flush()
        self.buf = None
        self.frames += 1

    def close(self):
        self.f.close()
