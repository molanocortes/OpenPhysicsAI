"""Readers of the engine's and the lab's result files, with the Python standard library and NumPy when it is there.

    from openphysicsai.readers import read_npz, read_nvr, read_npy, LabFile
    z = read_npz("results.npz")              # NumPy arrays when NumPy is importable, else Array objects
    meta = z.metadata                          # every member with its dtype, shape, unit and meaning
    u = z["displacement_m"]                    # (N, 3) for a static job, (T, N, 3) for a transient one
    r = read_nvr("results.nvr")                # the run's own results file: r.header, r.arrays (flat, as stored)
    u = r.vectors("u")                         # (N, 3)

numpy=None (the default) uses NumPy when it can be imported; numpy=False never does (then every array is an Array:
dtype, shape and the values flat in C order); numpy=True requires it. LabFile (the lab's .lab results, src/lab/labio.h)
needs NumPy, as tools/labread.py always did. The formats: docs/contracts/results-npz.md, docs/analysis.md (Run
directory), src/lab/labio.h.
"""
import array
import ast
import io
import json
import struct
import sys
import zipfile
from pathlib import Path

# .npy descr -> (array typecode, item size); the npz contract writes <f8, <i4 and |u1, probe files <f8
_NPY = {"f8": "d", "f4": "f", "i4": "i", "u4": "I", "i8": "q", "u8": "Q", "i2": "h", "u2": "H", "u1": "B", "i1": "b", "b1": "B"}
# results.nvr array types (docs/analysis.md): float64 d, int32 i, uint8 b, int8 c
_NVR = {"d": ("d", "<f8"), "i": ("i", "<i4"), "b": ("B", "|u1"), "c": ("b", "|i1")}


def _numpy(use):
    if use is False:
        return None
    try:
        import numpy as np
        return np
    except ImportError:
        if use:
            raise
        return None


def _typecode(code, size):
    """an array typecode of exactly that item size (C int and long differ between platforms)"""
    for c in {"i": "il", "I": "IL", "q": "ql", "Q": "QL"}.get(code, code):
        if array.array(c).itemsize == size:
            return c
    raise ValueError(f"no array typecode of {size} bytes for {code}")


class Array:
    """an array read without NumPy: dtype (as NumPy names it), shape, and values (an array.array, flat, C order)"""

    def __init__(self, dtype, shape, values):
        self.dtype, self.shape, self.values = dtype, tuple(int(n) for n in shape), values
        size = 1
        for n in self.shape:
            size *= n
        if size != len(values):
            raise ValueError(f"shape {self.shape} does not hold {len(values)} values")

    @property
    def ndim(self):
        return len(self.shape)

    @property
    def size(self):
        return len(self.values)

    def __len__(self):
        return self.shape[0] if self.shape else 1

    def _row(self):
        n = 1
        for m in self.shape[1:]:
            n *= m
        return n

    def __getitem__(self, i):
        """a value of a 1-D array, a row (a list) of a 2-D one, a sub-array of a higher one"""
        if self.ndim <= 1:
            return self.values[i]
        n = len(self)
        if i < 0:
            i += n
        if not 0 <= i < n:
            raise IndexError(i)
        w = self._row()
        if self.ndim == 2:
            return list(self.values[i * w:(i + 1) * w])
        return Array(self.dtype, self.shape[1:], self.values[i * w:(i + 1) * w])

    def reshape(self, *shape):
        if len(shape) == 1 and isinstance(shape[0], (tuple, list)):
            shape = tuple(shape[0])
        if shape.count(-1) == 1:
            known = 1
            for n in shape:
                if n != -1:
                    known *= n
            shape = tuple(len(self.values) // known if n == -1 else n for n in shape)
        return Array(self.dtype, shape, self.values)

    def tolist(self):
        if self.ndim <= 1:
            return list(self.values)
        return [self[i] if self.ndim == 2 else self[i].tolist() for i in range(len(self))]

    def tobytes(self):
        """the values as little-endian bytes, as NumPy's tobytes() gives them for these dtypes"""
        if sys.byteorder == "little" or self.values.itemsize == 1:
            return self.values.tobytes()
        v = array.array(self.values.typecode, self.values)
        v.byteswap()
        return v.tobytes()

    def __repr__(self):
        head = list(self.values[:6])
        return f"Array({self.dtype}, shape {self.shape}, {head}{'...' if len(self.values) > 6 else ''})"


def parse_npy(data, numpy=None):
    """one .npy file (NumPy NEP 1, versions 1 to 3) from its bytes"""
    np = _numpy(numpy)
    if np is not None:
        return np.load(io.BytesIO(data), allow_pickle=False)
    if data[:6] != b"\x93NUMPY":
        raise ValueError("not a .npy file")
    major = data[6]
    if major == 1:
        (hlen,), at = struct.unpack_from("<H", data, 8), 10
    elif major in (2, 3):
        (hlen,), at = struct.unpack_from("<I", data, 8), 12
    else:
        raise ValueError(f".npy format version {major} is not known")
    head = ast.literal_eval(data[at:at + hlen].decode("latin1" if major < 3 else "utf8"))
    descr, shape = head["descr"], tuple(head["shape"])
    if head.get("fortran_order"):
        raise ValueError(".npy in Fortran order is not read without NumPy (the engine writes C order)")
    if not isinstance(descr, str) or descr[1:] not in _NPY:
        raise ValueError(f".npy dtype {descr!r} is not read without NumPy")
    size = int(descr[2:])
    code = _typecode(_NPY[descr[1:]], size)
    count = 1
    for n in shape:
        count *= n
    start = at + hlen
    values = array.array(code)
    values.frombytes(data[start:start + count * size])
    if len(values) != count:
        raise ValueError(f".npy holds {len(values)} values, its shape {shape} says {count}")
    if size > 1 and ((descr[0] == "<" and sys.byteorder == "big") or (descr[0] == ">" and sys.byteorder == "little")):
        values.byteswap()
    return Array(("<" if size > 1 else "|") + descr[1:], shape, values)


def read_npy(path, numpy=None):
    """a probe file (results_probe output_file) or any .npy"""
    return parse_npy(Path(path).read_bytes(), numpy)


class Npz:
    """results.npz (docs/contracts/results-npz.md): its members by name, each read when first asked for"""

    def __init__(self, path, numpy=None):
        self.path = Path(path)
        self._np = _numpy(numpy)
        self._zip = zipfile.ZipFile(self.path)
        self.names = [n[:-4] for n in self._zip.namelist() if n.endswith(".npy")]
        self._cache = {}

    def __getitem__(self, name):
        if name not in self._cache:
            if name not in self.names:
                raise KeyError(f"{name} is not a member of {self.path.name}")
            self._cache[name] = parse_npy(self._zip.read(name + ".npy"), self._np is not None)
        return self._cache[name]

    def __contains__(self, name):
        return name in self.names

    def __iter__(self):
        return iter(self.names)

    def __len__(self):
        return len(self.names)

    def keys(self):
        return list(self.names)

    @property
    def metadata(self):
        """the metadata member: every array with its dtype, shape, unit and meaning"""
        m = self["metadata"]
        return json.loads(m.tobytes().decode())

    def close(self):
        self._zip.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def read_npz(path, numpy=None):
    return Npz(path, numpy)


class Nvr:
    """results.nvr (docs/analysis.md, Run directory): the JSON header and every array of its table, flat as stored"""

    def __init__(self, header, arrays, np):
        self.header, self.arrays, self._np = header, arrays, np

    def __getitem__(self, name):
        return self.arrays[name]

    def vectors(self, name, width=3):
        """a per-node or per-point array as rows of width values (u, xyz, reaction, nodal_force: 3; node_stress: 6)"""
        a = self.arrays[name]
        return a.reshape(-1, width)


def read_nvr(path, numpy=None):
    np = _numpy(numpy)
    data = Path(path).read_bytes()
    if data[:8] != b"NVRES001":
        raise ValueError(f"{path}: not an OpenPhysicsAI results file (results.nvr)")
    (hlen,) = struct.unpack_from("<Q", data, 8)
    header = json.loads(data[16:16 + hlen])
    at, arrays = 16 + hlen, {}
    for a in header.get("arrays", []):
        t, n = a["type"], int(a["count"])
        if t not in _NVR:
            raise ValueError(f"{path}: array {a['name']} has type {t!r}, not one of d, i, b, c")
        code, dtype = _NVR[t]
        size = int(dtype[2:])
        if at + n * size > len(data):
            raise ValueError(f"{path}: array {a['name']} runs past the end of the file")
        if np is not None:
            arrays[a["name"]] = np.frombuffer(data, dtype=dtype, count=n, offset=at)
        else:
            v = array.array(_typecode(code, size))
            v.frombytes(data[at:at + n * size])
            if size > 1 and sys.byteorder == "big":
                v.byteswap()
            arrays[a["name"]] = Array(dtype, (n,), v)
        at += n * size
    if at != len(data):
        raise ValueError(f"{path}: {len(data) - at} bytes after the last array of the table")
    return Nvr(header, arrays, np)


# ---- the lab's results (moved here from tools/labread.py on 2026-11-07; tools/labread.py re-exports them) ------------

class Part:
    def __init__(self, kind, name):
        self.kind, self.name = kind, name
        self.blocks = []      # (n[3], level, plane, origin[3], dx[3]) for block parts
        self.xyz = None       # nodes or points, (n, 3)
        self.conn = None      # cells, (ncells, nodes per cell)
        self.fields = {}

    def cell_centres(self):
        """x, y, z of every cell of a block part, in the order of its fields."""
        np = _numpy(True)
        xs, ys, zs = [], [], []
        for n, level, plane, o, dx in self.blocks:
            i, j, k = np.meshgrid(np.arange(n[0]), np.arange(n[1]), np.arange(max(n[2], 1)), indexing='ij')
            i, j, k = (a.transpose(2, 1, 0).ravel() for a in (i, j, k))
            u, v, w = o[0] + (i + 0.5) * dx[0], o[1] + (j + 0.5) * dx[1], o[2] + (k + 0.5) * dx[2]
            if n[2] <= 1 and plane == 1:
                u, v, w = u, np.full_like(u, o[1]), o[2] + (j + 0.5) * dx[1]
            elif n[2] <= 1 and plane == 2:
                u, v, w = np.full_like(u, o[0]), o[1] + (i + 0.5) * dx[0], o[2] + (j + 0.5) * dx[1]
            xs.append(u), ys.append(v), zs.append(w)
        return np.concatenate(xs), np.concatenate(ys), np.concatenate(zs)

    def cell_levels(self):
        np = _numpy(True)
        return np.concatenate([np.full(n[0] * n[1] * max(n[2], 1), level) for n, level, _, _, _ in self.blocks])


class LabFile:
    """a physics-lab result (src/lab/labio.h): the header, and any frame as parts with NumPy fields (NumPy needed)

        f = LabFile('run.lab'); fr = f.frame(-1); rho = fr['gas'].fields['rho']; x, y, z = fr['gas'].cell_centres()
    """

    def __init__(self, path):
        self.data = open(path, 'rb').read()
        if self.data[:8] != b'OPLAB01\n':
            raise ValueError('%s is not a lab result' % path)
        hl = struct.unpack_from('<I', self.data, 8)[0]
        self.header = json.loads(self.data[12:12 + hl].decode())
        self.offsets, self.times = [], []
        at = 12 + hl
        while at + 12 <= len(self.data) and self.data[at:at + 4] == b'FRAM':
            n = struct.unpack_from('<Q', self.data, at + 4)[0]
            if at + 12 + n > len(self.data):
                break
            self.offsets.append((at + 12, n))
            self.times.append(struct.unpack_from('<d', self.data, at + 12)[0])
            at += 12 + n

    def __len__(self):
        return len(self.offsets)

    def frame(self, i):
        np = _numpy(True)
        off, n = self.offsets[i]
        d, c, end = self.data, off + 8, off + n
        parts = {}
        while c < end:
            assert d[c:c + 4] == b'PART'
            kind = struct.unpack_from('<i', d, c + 4)[0]
            name = d[c + 8:c + 56].split(b'\0')[0].decode()
            c += 56
            p = Part(kind, name)
            if kind == 1:
                nb = struct.unpack_from('<i', d, c)[0]
                c += 4
                for _ in range(nb):
                    nx, ny, nz, lev, pl = struct.unpack_from('<5i', d, c)
                    o = struct.unpack_from('<3d', d, c + 20)
                    dx = struct.unpack_from('<3d', d, c + 44)
                    p.blocks.append(((nx, ny, nz), lev, pl, o, dx))
                    c += 68
            else:
                npts = struct.unpack_from('<i', d, c)[0]
                p.xyz = np.frombuffer(d, '<f8', 3 * npts, c + 4).reshape(npts, 3)
                c += 4 + 24 * npts
                if kind == 3:
                    ncells, ct = struct.unpack_from('<2i', d, c)
                    p.conn = np.frombuffer(d, '<i4', ncells * ct, c + 8).reshape(ncells, ct)
                    c += 8 + 4 * ncells * ct
            nf = struct.unpack_from('<i', d, c)[0]
            c += 4
            for _ in range(nf):
                fname = d[c + 4:c + 52].split(b'\0')[0].decode()
                cnt = struct.unpack_from('<Q', d, c + 56)[0]
                p.fields[fname] = np.frombuffer(d, '<f4', cnt, c + 64)
                c += 64 + 4 * cnt
            parts[name] = p
        return parts


def read_lab(path):
    return LabFile(path)
