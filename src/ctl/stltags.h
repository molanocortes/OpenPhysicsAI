/* stltags.h - surface tags on STL triangles: the sidecar that names the tag ids a binary STL carries in the attribute
 * field of its records (format openphysicsai-stl-tags/1, docs/contracts/stl-tags.md)
 *
 * A builder that knows what each triangle is (hot wall, cooling channel, ring, cut plane) writes the id of its tag into
 * the 16-bit attribute field of the triangle's record and names the ids in NAME.stl.tags.json beside the file. Reading
 * a sidecar checks it completely (its format, its keys, every id and name, the file's triangle count and, when the
 * sidecar states it, the file's SHA-256) and then checks the file's attribute fields against it: an id the sidecar does
 * not name is refused, never guessed. Without a sidecar the attribute fields mean nothing to this engine. */
#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define STLTAGS_FORMAT "openphysicsai-stl-tags/1"
#define STLTAGS_SUFFIX ".tags.json"

enum { STLTAG_NAME_MAX = 64 }; /* a name has 1 to 63 characters */

typedef struct StlTag {
    uint16_t id;                 /* 1..65535; 0 means untagged and is never named */
    char name[STLTAG_NAME_MAX];
} StlTag;

typedef struct StlTagTable {
    int n;
    StlTag *tag;                 /* increasing id order */
    uint32_t triangles;          /* the STL's triangle count as the sidecar states it */
    char stl_sha256[65];         /* "" when the sidecar does not state it */
    char generator[256];
} StlTagTable;

/* 1 to 63 characters of A-Z a-z 0-9 _ - . : / */
bool stltags_name_valid(const char *s);
/* reads and checks a sidecar on its own (format, keys, ids, names); err says what is wrong */
bool stltags_read(const char *path, StlTagTable *t, char *err, size_t errlen);
/* checks the table against an STL: its triangle count, its SHA-256 when the table states one, and every attribute
 * value (attr may hold ntri values; a non-zero value must be a named id). unused (optional) counts named ids no
 * triangle carries. */
bool stltags_check(const StlTagTable *t, const uint16_t *attr, uint32_t ntri, const char *stl_sha256, int *unused, char *err,
                   size_t errlen);
/* the name of an id, NULL when the table does not name it (0 is never named) */
const char *stltags_name(const StlTagTable *t, uint16_t id);
/* the position of an id in t->tag, -1 when the table does not name it */
int stltags_index(const StlTagTable *t, uint16_t id);
/* writes a sidecar for an STL of ntri triangles whose SHA-256 is stl_sha256 (NULL to leave it out) */
bool stltags_write(const char *path, const StlTagTable *t, uint32_t ntri, const char *stl_sha256, const char *generator, char *err,
                   size_t errlen);
bool stltags_copy(StlTagTable *dst, const StlTagTable *src);
void stltags_free(StlTagTable *t);
