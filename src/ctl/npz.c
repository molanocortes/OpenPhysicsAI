/* npz.c - .npy and .npz writers (npz.h) */
#include "npz.h"
#include "../core/paths.h"
#include "../core/png.h"

#include <errno.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* CRC-32 of zip (IEEE 802.3, reflected polynomial 0xEDB88320): the PNG encoder's, src/core/png.c. Its table is filled on
 * first use without a lock; a first call through pthread_once fills it before any archive is written, so archives
 * written on several threads at once all see the complete table. */
static pthread_once_t CRC_READY = PTHREAD_ONCE_INIT;
static void crc_fill(void) { crc32_update(0, (const unsigned char *)"", 0); }
static uint32_t crc32_of(uint32_t crc, const void *data, size_t n) {
    pthread_once(&CRC_READY, crc_fill);
    return (uint32_t)crc32_update(crc, (const unsigned char *)data, n);
}

static bool little_endian(void) {
    uint16_t x = 1;
    return *(unsigned char *)&x == 1;
}

size_t npy_type_size(NpyType t) { return t == NPY_F8 ? 8 : (t == NPY_I4 ? 4 : 1); }

size_t npy_header(char *buf, size_t cap, NpyType t, const size_t *shape, int ndim) {
    static const char *const DESCR[3] = {"<f8", "<i4", "|u1"};
    char dict[512], dims[256] = "";
    size_t used = 0;
    for (int i = 0; i < ndim; i++) {
        int w = snprintf(dims + used, sizeof dims - used, "%s%zu", i ? ", " : "", shape[i]);
        if (w < 0 || (size_t)w >= sizeof dims - used) return 0;
        used += (size_t)w;
    }
    /* a one-dimensional shape is written (n,), as Python writes a tuple of one */
    int dl = snprintf(dict, sizeof dict, "{'descr': '%s', 'fortran_order': False, 'shape': (%s%s), }", DESCR[t], dims, ndim == 1 ? "," : "");
    if (dl < 0 || (size_t)dl >= sizeof dict) return 0;
    size_t total = 10 + (size_t)dl + 1; /* magic (6), version (2), header length (2), dict, newline */
    size_t padded = (total + 63) / 64 * 64;
    if (padded > cap || padded - 10 > 65535) return 0;
    memcpy(buf, "\x93NUMPY", 6);
    buf[6] = 1, buf[7] = 0;
    size_t hl = padded - 10;
    buf[8] = (char)(hl & 0xFF), buf[9] = (char)(hl >> 8);
    memcpy(buf + 10, dict, (size_t)dl);
    memset(buf + 10 + dl, ' ', padded - 10 - (size_t)dl - 1);
    buf[padded - 1] = '\n';
    return padded;
}

static size_t elements(const size_t *shape, int ndim) {
    size_t n = 1;
    for (int i = 0; i < ndim; i++) n *= shape[i];
    return n;
}

static bool write_block(FILE *f, const void *data, size_t n) {
    const unsigned char *p = data;
    while (n > 0) {
        size_t chunk = n > ((size_t)64 << 20) ? (size_t)64 << 20 : n;
        if (fwrite(p, 1, chunk, f) != chunk) return false;
        p += chunk, n -= chunk;
    }
    return true;
}

bool npy_write_file(const char *path, NpyType t, const size_t *shape, int ndim, const void *data, char *err, size_t errlen) {
    char hdr[1024], tmp[NV_PATH_MAX + 32];
    size_t hl = npy_header(hdr, sizeof hdr, t, shape, ndim);
    if (!little_endian() || !hl) {
        snprintf(err, errlen, little_endian() ? "the array shape does not fit a .npy header" : ".npy files are written little-endian; this host is not");
        return false;
    }
    snprintf(tmp, sizeof tmp, "%s.tmp%ld", path, (long)getpid());
    FILE *f = fopen(tmp, "wb");
    if (!f) {
        snprintf(err, errlen, "cannot write %s: %s", tmp, strerror(errno));
        return false;
    }
    bool ok = write_block(f, hdr, hl) && write_block(f, data, elements(shape, ndim) * npy_type_size(t));
    if (fclose(f) != 0) ok = false;
    if (!ok || rename(tmp, path) != 0) {
        remove(tmp);
        snprintf(err, errlen, "cannot write %s (disk full?)", path);
        return false;
    }
    return true;
}

typedef struct {
    char name[200];
    uint32_t crc;
    uint64_t size, offset;
} Member;

struct NpzWriter {
    FILE *f;
    char path[NV_PATH_MAX], tmp[NV_PATH_MAX + 32];
    uint64_t offset;
    Member *m;
    int n, cap;
    bool failed;
    bool force64; /* zip64 records for every member (npz_force_zip64) */
    char err[512];
};

/* little-endian fields */
static void put16(unsigned char *p, uint32_t v) { p[0] = (unsigned char)v, p[1] = (unsigned char)(v >> 8); }
static void put32(unsigned char *p, uint32_t v) {
    for (int i = 0; i < 4; i++) p[i] = (unsigned char)(v >> (8 * i));
}
static void put64(unsigned char *p, uint64_t v) {
    for (int i = 0; i < 8; i++) p[i] = (unsigned char)(v >> (8 * i));
}

enum { ZIP_DOS_TIME = 0, ZIP_DOS_DATE = (0 << 9) | (1 << 5) | 1 }; /* 1980-01-01 00:00:00, the earliest date zip can hold */
static const uint64_t ZIP32_MAX = 0xFFFFFFFFull;

NpzWriter *npz_open(const char *path, char *err, size_t errlen) {
    if (!little_endian()) {
        snprintf(err, errlen, ".npz files are written little-endian; this host is not");
        return NULL;
    }
    NpzWriter *w = calloc(1, sizeof *w);
    if (!w) {
        snprintf(err, errlen, "out of memory");
        return NULL;
    }
    snprintf(w->path, sizeof w->path, "%s", path);
    snprintf(w->tmp, sizeof w->tmp, "%s.tmp%ld", path, (long)getpid());
    w->f = fopen(w->tmp, "wb");
    if (!w->f) {
        snprintf(err, errlen, "cannot write %s: %s", w->tmp, strerror(errno));
        free(w);
        return NULL;
    }
    return w;
}

static bool fail(NpzWriter *w, const char *msg) {
    if (!w->failed) snprintf(w->err, sizeof w->err, "%s", msg);
    w->failed = true;
    return false;
}

bool npz_add(NpzWriter *w, const char *name, NpyType t, const size_t *shape, int ndim, const void *data) {
    if (w->failed) return false;
    char hdr[1024];
    size_t hl = npy_header(hdr, sizeof hdr, t, shape, ndim);
    size_t nbytes = elements(shape, ndim) * npy_type_size(t);
    if (!hl) return fail(w, "an array shape does not fit a .npy header");
    if (nbytes && !data) return fail(w, "an array to export is missing");
    if (w->n == w->cap) {
        int nc = w->cap ? 2 * w->cap : 32;
        Member *g = realloc(w->m, (size_t)nc * sizeof *g);
        if (!g) return fail(w, "out of memory");
        w->m = g, w->cap = nc;
    }
    Member *m = &w->m[w->n];
    int nl = snprintf(m->name, sizeof m->name, "%s.npy", name);
    if (nl <= 4 || (size_t)nl >= sizeof m->name) return fail(w, "an array name is empty or too long");
    m->crc = crc32_of(crc32_of(0, hdr, hl), data, nbytes);
    m->size = (uint64_t)hl + nbytes;
    m->offset = w->offset;
    bool z64 = w->force64 || m->size >= ZIP32_MAX || m->offset >= ZIP32_MAX;
    unsigned char lh[30 + 20];
    put32(lh, 0x04034b50u);
    put16(lh + 4, z64 ? 45 : 20);             /* version needed: 4.5 for zip64, else 2.0 */
    put16(lh + 6, 0);                          /* flags: sizes and CRC are in this header */
    put16(lh + 8, 0);                          /* method: stored */
    put16(lh + 10, ZIP_DOS_TIME), put16(lh + 12, ZIP_DOS_DATE);
    put32(lh + 14, m->crc);
    put32(lh + 18, z64 ? 0xFFFFFFFFu : (uint32_t)m->size); /* compressed size */
    put32(lh + 22, z64 ? 0xFFFFFFFFu : (uint32_t)m->size); /* uncompressed size */
    put16(lh + 26, (uint32_t)nl);
    put16(lh + 28, z64 ? 20 : 0);
    size_t lhl = 30;
    if (z64) { /* zip64 extended information: both sizes */
        put16(lh + 30, 0x0001), put16(lh + 32, 16);
        put64(lh + 34, m->size), put64(lh + 42, m->size);
        lhl = 50;
    }
    bool ok = write_block(w->f, lh, 30) && write_block(w->f, m->name, (size_t)nl) && write_block(w->f, lh + 30, lhl - 30) &&
              write_block(w->f, hdr, hl) && write_block(w->f, data, nbytes);
    if (!ok) return fail(w, "writing the archive failed (disk full?)");
    w->offset += lhl + (uint64_t)nl + m->size;
    w->n++;
    return true;
}

const char *npz_error(const NpzWriter *w) { return w->err; }

void npz_force_zip64(NpzWriter *w) { w->force64 = true; }

void npz_abort(NpzWriter *w) {
    if (!w) return;
    if (w->f) fclose(w->f);
    remove(w->tmp);
    free(w->m);
    free(w);
}

bool npz_close(NpzWriter *w, char *err, size_t errlen) {
    if (w->failed) {
        snprintf(err, errlen, "%s", w->err);
        npz_abort(w);
        return false;
    }
    uint64_t cd_offset = w->offset, cd_size = 0;
    bool ok = true, any64 = w->force64 || w->n > 0xFFFF || cd_offset >= ZIP32_MAX;
    for (int i = 0; i < w->n && ok; i++) {
        const Member *m = &w->m[i];
        bool big = w->force64 || m->size >= ZIP32_MAX, far = w->force64 || m->offset >= ZIP32_MAX;
        unsigned char ch[46], ex[4 + 24];
        size_t exl = 0;
        if (big || far) {
            size_t q = 4;
            if (big) put64(ex + q, m->size), q += 8, put64(ex + q, m->size), q += 8; /* uncompressed, then compressed */
            if (far) put64(ex + q, m->offset), q += 8;
            put16(ex, 0x0001), put16(ex + 2, (uint32_t)(q - 4));
            exl = q;
            any64 = true;
        }
        size_t nl = strlen(m->name);
        put32(ch, 0x02014b50u);
        put16(ch + 4, (3u << 8) | 45);              /* made by: UNIX, specification 4.5 */
        put16(ch + 6, exl ? 45 : 20);
        put16(ch + 8, 0), put16(ch + 10, 0);
        put16(ch + 12, ZIP_DOS_TIME), put16(ch + 14, ZIP_DOS_DATE);
        put32(ch + 16, m->crc);
        put32(ch + 20, big ? 0xFFFFFFFFu : (uint32_t)m->size);
        put32(ch + 24, big ? 0xFFFFFFFFu : (uint32_t)m->size);
        put16(ch + 28, (uint32_t)nl), put16(ch + 30, (uint32_t)exl), put16(ch + 32, 0);
        put16(ch + 34, 0), put16(ch + 36, 0);
        put32(ch + 38, 0100644u << 16);             /* external attributes: a regular file, mode 0644 */
        put32(ch + 42, far ? 0xFFFFFFFFu : (uint32_t)m->offset);
        ok = write_block(w->f, ch, sizeof ch) && write_block(w->f, m->name, nl) && write_block(w->f, ex, exl);
        cd_size += sizeof ch + nl + exl;
    }
    any64 = any64 || cd_size >= ZIP32_MAX;
    if (ok && any64) {
        uint64_t z64_offset = cd_offset + cd_size;
        unsigned char r[56], loc[20];
        put32(r, 0x06064b50u);
        put64(r + 4, 44);                           /* size of the rest of the record */
        put16(r + 12, (3u << 8) | 45), put16(r + 14, 45);
        put32(r + 16, 0), put32(r + 20, 0);
        put64(r + 24, (uint64_t)w->n), put64(r + 32, (uint64_t)w->n);
        put64(r + 40, cd_size), put64(r + 48, cd_offset);
        put32(loc, 0x07064b50u), put32(loc + 4, 0), put64(loc + 8, z64_offset), put32(loc + 16, 1);
        ok = write_block(w->f, r, sizeof r) && write_block(w->f, loc, sizeof loc);
    }
    if (ok) {
        unsigned char e[22];
        put32(e, 0x06054b50u);
        put16(e + 4, 0), put16(e + 6, 0);
        uint32_t ne = w->n > 0xFFFF ? 0xFFFFu : (uint32_t)w->n;
        put16(e + 8, ne), put16(e + 10, ne);
        put32(e + 12, cd_size >= ZIP32_MAX ? 0xFFFFFFFFu : (uint32_t)cd_size);
        put32(e + 16, cd_offset >= ZIP32_MAX ? 0xFFFFFFFFu : (uint32_t)cd_offset);
        put16(e + 20, 0);
        ok = write_block(w->f, e, sizeof e);
    }
    if (fclose(w->f) != 0) ok = false;
    w->f = NULL;
    if (!ok || rename(w->tmp, w->path) != 0) {
        snprintf(err, errlen, "cannot write %s (disk full?)", w->path);
        npz_abort(w);
        return false;
    }
    free(w->m);
    free(w);
    return true;
}
