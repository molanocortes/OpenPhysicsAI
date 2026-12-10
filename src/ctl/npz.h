/* npz.h - NumPy files written in C, without NumPy: .npy format version 1.0 (little-endian, C order) and .npz, a zip
 * archive of .npy members stored uncompressed, each with its CRC-32 (the polynomial zip and PNG share, src/core/png.h)
 * in the local header and the central directory, and the zip64 extensions when a member or an offset reaches 4 GiB.
 * Output is deterministic: every member carries the same fixed date (1980-01-01 00:00), so the same arrays give the same
 * bytes (and the same SHA-256).
 * Format references: NumPy NEP 1 (the .npy format), PKWARE APPNOTE.TXT 6.3 (zip, sections 4.3 and 4.5.3). */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef enum { NPY_F8 = 0, NPY_I4, NPY_U1 } NpyType;
enum { NPY_MAX_DIMS = 4 };

size_t npy_type_size(NpyType t);
/* the .npy preamble (magic, version 1.0, header length, header dict padded with spaces to a multiple of 64 bytes and
 * ended by a newline); returns its length, 0 when cap is too small */
size_t npy_header(char *buf, size_t cap, NpyType t, const size_t *shape, int ndim);
/* a whole .npy file, written to a temporary name and renamed */
bool npy_write_file(const char *path, NpyType t, const size_t *shape, int ndim, const void *data, char *err, size_t errlen);

typedef struct NpzWriter NpzWriter;
/* starts path (written as path.tmp<pid> and renamed by npz_close) */
NpzWriter *npz_open(const char *path, char *err, size_t errlen);
/* adds the member name.npy holding an array of this type and shape; the data is one contiguous block in C order */
bool npz_add(NpzWriter *w, const char *name, NpyType t, const size_t *shape, int ndim, const void *data);
/* writes the central directory and the end records and renames the file into place; frees w */
bool npz_close(NpzWriter *w, char *err, size_t errlen);
/* removes the partial file and frees w (after a failure) */
void npz_abort(NpzWriter *w);
/* the error of the first failed npz_add */
const char *npz_error(const NpzWriter *w);
/* writes every member and the end of the archive with the zip64 records, as an archive past 4 GiB needs: lets a test check
 * that path (tools/resultstest.c) without writing 4 GiB */
void npz_force_zip64(NpzWriter *w);
