/* stltags.c - the sidecar of surface tags on STL triangles (format openphysicsai-stl-tags/1, docs/contracts/stl-tags.md) */
#include "stltags.h"
#include "../core/json.h"
#include "../core/paths.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

bool stltags_name_valid(const char *s) {
    size_t n = s ? strlen(s) : 0;
    if (n == 0 || n >= STLTAG_NAME_MAX) return false;
    for (size_t i = 0; i < n; i++) {
        char c = s[i];
        bool ok = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.' || c == ':' ||
                  c == '/';
        if (!ok) return false;
    }
    return true;
}

void stltags_free(StlTagTable *t) {
    if (!t) return;
    free(t->tag);
    memset(t, 0, sizeof *t);
}

static int cmp_tag(const void *a, const void *b) {
    const StlTag *x = a, *y = b;
    return (x->id > y->id) - (x->id < y->id);
}

/* a tag id as the sidecar writes it: decimal digits, no sign, no leading zero, 1..65535 */
static bool parse_id(const char *k, uint16_t *id) {
    size_t n = strlen(k);
    if (n == 0 || n > 5 || k[0] == '0') return false;
    long v = 0;
    for (size_t i = 0; i < n; i++) {
        if (k[i] < '0' || k[i] > '9') return false;
        v = 10 * v + (k[i] - '0');
    }
    if (v < 1 || v > 65535) return false;
    *id = (uint16_t)v;
    return true;
}

static bool is_sha256_hex(const char *s) {
    if (!s || strlen(s) != 64) return false;
    for (int i = 0; i < 64; i++)
        if (!((s[i] >= '0' && s[i] <= '9') || (s[i] >= 'a' && s[i] <= 'f'))) return false;
    return true;
}

bool stltags_read(const char *path, StlTagTable *t, char *err, size_t errlen) {
    memset(t, 0, sizeof *t);
    size_t len = 0;
    char rerr[300];
    char *text = path_read_file(path, (size_t)16 << 20, &len, rerr, sizeof rerr);
    if (!text) {
        snprintf(err, errlen, "cannot read the sidecar %s: %s", path_basename(path), rerr);
        return false;
    }
    JsonError jerr;
    JsonLimits lim = {0, 0, 65536, 0}; /* every id may be named: up to 65535 keys in "tags" */
    JsonValue *root = json_parse(text, len, &lim, &jerr);
    free(text);
    if (!root) {
        snprintf(err, errlen, "the sidecar %s is not valid JSON: %s (line %d)", path_basename(path), jerr.message, jerr.line);
        return false;
    }
    bool ok = false;
    static const char *const KEYS[] = {"format", "tags", "triangles", "stl_sha256", "generator", "description", NULL};
    if (root->type != JSON_OBJECT) {
        snprintf(err, errlen, "the sidecar must be a JSON object");
        goto done;
    }
    for (size_t i = 0; i < json_len(root); i++) {
        const char *k = json_key_at(root, i);
        bool known = false;
        for (int j = 0; KEYS[j] && !known; j++) known = !strcmp(KEYS[j], k);
        if (!known) {
            snprintf(err, errlen, "the sidecar has an unknown key \"%s\" (allowed: format, tags, triangles, stl_sha256, generator, description)", k);
            goto done;
        }
    }
    const char *fmt = json_get_str(root, "format", NULL);
    if (!fmt || strcmp(fmt, STLTAGS_FORMAT) != 0) {
        snprintf(err, errlen, "the sidecar's format is %s%s%s, expected \"%s\"", fmt ? "\"" : "", fmt ? fmt : "missing", fmt ? "\"" : "", STLTAGS_FORMAT);
        goto done;
    }
    const JsonValue *tri = json_get(root, "triangles");
    if (!tri || !json_is_integer(tri) || tri->u.number < 1 || tri->u.number > 4294967295.0) {
        snprintf(err, errlen, "the sidecar must state \"triangles\": the STL's triangle count (an integer of at least 1)");
        goto done;
    }
    t->triangles = (uint32_t)tri->u.number;
    const JsonValue *sha = json_get(root, "stl_sha256");
    if (sha) {
        if (!is_sha256_hex(json_str(sha))) {
            snprintf(err, errlen, "\"stl_sha256\" must be the STL file's SHA-256 as 64 lowercase hexadecimal digits");
            goto done;
        }
        snprintf(t->stl_sha256, sizeof t->stl_sha256, "%s", json_str(sha));
    }
    for (int k = 0; k < 2; k++) {
        const char *key = k ? "description" : "generator";
        const JsonValue *g = json_get(root, key);
        if (g && !json_str(g)) {
            snprintf(err, errlen, "\"%s\" must be a string", key);
            goto done;
        }
    }
    snprintf(t->generator, sizeof t->generator, "%s", json_get_str(root, "generator", ""));
    const JsonValue *tags = json_get(root, "tags");
    if (!tags || tags->type != JSON_OBJECT || !json_len(tags)) {
        snprintf(err, errlen, "the sidecar must name at least one tag: \"tags\": {\"1\": \"hot_wall:cowl\", ...}");
        goto done;
    }
    t->tag = calloc(json_len(tags), sizeof *t->tag);
    if (!t->tag) {
        snprintf(err, errlen, "out of memory reading %zu tags", json_len(tags));
        goto done;
    }
    for (size_t i = 0; i < json_len(tags); i++) {
        const char *k = json_key_at(tags, i);
        const char *name = json_str(json_value_at(tags, i));
        uint16_t id;
        if (!parse_id(k, &id)) {
            snprintf(err, errlen, "tag id \"%s\" is not an integer from 1 to 65535 written without sign or leading zeros (0 means untagged and is never named)", k);
            goto done;
        }
        if (!name || !stltags_name_valid(name)) {
            snprintf(err, errlen, "tag %u has no valid name: a name is 1 to 63 characters of A-Z a-z 0-9 _ - . : / (got %s%s%s)", id, name ? "\"" : "",
                     name ? name : "no string", name ? "\"" : "");
            goto done;
        }
        t->tag[t->n].id = id;
        snprintf(t->tag[t->n].name, sizeof t->tag[t->n].name, "%s", name);
        t->n++;
    }
    qsort(t->tag, (size_t)t->n, sizeof *t->tag, cmp_tag);
    for (int i = 0; i < t->n; i++)
        for (int j = i + 1; j < t->n; j++)
            if (!strcmp(t->tag[i].name, t->tag[j].name)) {
                snprintf(err, errlen, "tags %u and %u have the same name \"%s\": a name must say which surface it is", t->tag[i].id, t->tag[j].id, t->tag[i].name);
                goto done;
            }
    ok = true;
done:
    json_free(root);
    if (!ok) stltags_free(t);
    return ok;
}

int stltags_index(const StlTagTable *t, uint16_t id) {
    int lo = 0, hi = t ? t->n - 1 : -1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2;
        if (t->tag[mid].id < id) lo = mid + 1;
        else if (t->tag[mid].id > id) hi = mid - 1;
        else return mid;
    }
    return -1;
}

const char *stltags_name(const StlTagTable *t, uint16_t id) {
    int i = stltags_index(t, id);
    return i >= 0 ? t->tag[i].name : NULL;
}

bool stltags_check(const StlTagTable *t, const uint16_t *attr, uint32_t ntri, const char *stl_sha256, int *unused, char *err,
                   size_t errlen) {
    if (unused) *unused = 0;
    if (!attr) {
        snprintf(err, errlen, "the STL is an ASCII file, which has no attribute field to carry tag ids: tags need a binary STL");
        return false;
    }
    if (t->triangles != ntri) {
        snprintf(err, errlen, "the sidecar describes %u triangles but the STL has %u: it belongs to another version of the file", t->triangles, ntri);
        return false;
    }
    if (t->stl_sha256[0] && (!stl_sha256 || strcmp(t->stl_sha256, stl_sha256) != 0)) {
        snprintf(err, errlen, "the sidecar was written for an STL with SHA-256 %.12s..., but this file's is %.12s...: it belongs to another version of the file",
                 t->stl_sha256, stl_sha256 ? stl_sha256 : "?");
        return false;
    }
    unsigned char *seen = calloc(65536, 1);
    if (!seen) {
        snprintf(err, errlen, "out of memory checking the tag ids");
        return false;
    }
    for (int i = 0; i < t->n; i++) seen[t->tag[i].id] = 1; /* 1 named, 2 named and used, 3 unknown */
    uint32_t unknown = 0, first = 0;
    int nlisted = 0;
    char list[160] = "";
    for (uint32_t k = 0; k < ntri; k++) {
        uint16_t a = attr[k];
        if (!a) continue;
        if (seen[a] == 1) seen[a] = 2;
        else if (seen[a] == 0 || seen[a] == 3) {
            if (!unknown) first = k;
            unknown++;
            if (seen[a] == 0 && nlisted < 8) {
                size_t L = strlen(list);
                snprintf(list + L, sizeof list - L, "%s%u", nlisted ? ", " : "", a);
                nlisted++;
            }
            seen[a] = 3;
        }
    }
    int nunused = 0;
    for (int i = 0; i < t->n; i++) nunused += seen[t->tag[i].id] == 1;
    free(seen);
    if (unknown) {
        snprintf(err, errlen, "%u triangles (the first is triangle %u) carry tag ids the sidecar does not name: %s%s", unknown, first, list,
                 nlisted == 8 ? ", ..." : "");
        return false;
    }
    if (unused) *unused = nunused;
    return true;
}

bool stltags_write(const char *path, const StlTagTable *t, uint32_t ntri, const char *stl_sha256, const char *generator, char *err,
                   size_t errlen) {
    JsonValue *o = json_object();
    if (!o) {
        snprintf(err, errlen, "out of memory");
        return false;
    }
    json_set_string(o, "format", STLTAGS_FORMAT);
    if (generator && generator[0]) json_set_string(o, "generator", generator);
    json_set_int(o, "triangles", (long long)ntri);
    if (stl_sha256 && stl_sha256[0]) json_set_string(o, "stl_sha256", stl_sha256);
    JsonValue *tags = json_set_object(o, "tags");
    for (int i = 0; tags && i < t->n; i++) {
        char key[8];
        snprintf(key, sizeof key, "%u", t->tag[i].id);
        json_set_string(tags, key, t->tag[i].name);
    }
    size_t n = 0;
    char *text = tags ? json_dump(o, JSON_PRETTY, &n, NULL) : NULL;
    json_free(o);
    if (!text) {
        snprintf(err, errlen, "out of memory writing the sidecar");
        return false;
    }
    bool ok = path_write_file_atomic(path, text, n, err, errlen);
    free(text);
    return ok;
}

bool stltags_copy(StlTagTable *dst, const StlTagTable *src) {
    *dst = *src;
    dst->tag = NULL;
    if (src->n > 0) {
        dst->tag = malloc((size_t)src->n * sizeof *dst->tag);
        if (!dst->tag) {
            memset(dst, 0, sizeof *dst);
            return false;
        }
        memcpy(dst->tag, src->tag, (size_t)src->n * sizeof *dst->tag);
    }
    return true;
}
