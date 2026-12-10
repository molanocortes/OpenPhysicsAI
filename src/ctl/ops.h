/* ops.h - the typed operation registry and dispatcher
 *
 * An operation is a named, schema-validated function on the Engine. The schemas live in ops_schema.json (embedded
 * at build time); ops_invoke validates parameters (applying defaults), enforces expected_revision, replays
 * idempotent retries, serialises access to the engine, runs the handler and journals the change. Terminal
 * commands, UI actions, the control socket and MCP tools are thin adapters over ops_invoke. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/errors.h"
#include "../core/json.h"
#include "engine.h"

enum { OP_MAX_IMAGES = 4 };

typedef struct OpImage {
    char mime[32];
    unsigned char *data;
    size_t len;
    char name[96];
} OpImage;

typedef struct OpResult {
    bool ok;
    JsonValue *value; /* result object on success */
    JsonValue *error; /* {code, message, hint?, details?} on failure */
    OpImage images[OP_MAX_IMAGES];
    int nimages;
    bool replayed;    /* returned from the idempotency cache */
    uint64_t revision;
} OpResult;

typedef struct OpCaller {
    const char *transport; /* "console", "ui", "socket", "mcp", "test" */
    const char *client;    /* free text, e.g. the MCP clientInfo name */
} OpCaller;

typedef struct OpInfo {
    const char *name, *title, *description;
    const JsonValue *input;  /* input schema (owned by the registry) */
    bool mutating, idempotent, destructive;
    bool engine_lock; /* false: the handler does its own locking (jobs, results) */
    /* "served": {"same_as": NAME} beside the input (docs/mcp-clients.md, "Compact schemas"): the keys this operation shares
     * with NAME, schema for schema, are served as "as in NAME" (ops_served_schema); validation keeps the full input */
    const char *served_as;
} OpInfo;

/* Parses and checks the embedded schema and binds handlers (fails if any operation lacks one). Thread-safe. */
bool ops_registry_init(char *err, size_t errlen);
int ops_count(void);
const OpInfo *ops_at(int i);
/* the edit distance of two names of up to 63 characters (99 for longer ones): what "did you mean" suggestions use */
int ops_edit_distance(const char *a, const char *b);
const OpInfo *ops_find(const char *name);
const char *ops_contract_version(void);
/* Stand-alone input schema for an operation: its input plus the $defs it references (caller frees). */
JsonValue *ops_input_schema(const OpInfo *op);
/* The schema a tool list serves (caller frees): ops_input_schema, except that an operation declaring "served" has each
 * top-level key whose stand-alone schema is byte for byte its sibling's (and longer than the stand-in) replaced by
 * {"type": (the full one's, when it has one), "description": "as in SIBLING"}. Every key, required and
 * additionalProperties stay, so the served schema accepts every request the full one accepts. *ncompact (may be NULL)
 * receives the number of keys replaced. */
JsonValue *ops_served_schema(const OpInfo *op, int *ncompact);
/* One operation as tool lists give it: {name, title, description, kind, idempotent, destructive, input_schema}, with
 * the full schema, or with the served one (and then, when a key was replaced, a sentence naming the sibling appended to
 * the description). The control socket's ops.list and openphysics-mcp's engine list both use it. */
JsonValue *ops_list_entry(const OpInfo *op, bool served);
/* The validation ops_invoke applies to a request, without running anything: true when the operation's input grammar
 * accepts params (NULL means {}); otherwise false with the message ops_invoke would answer in msg. An unknown name or
 * parameters that are not an object fail with ops_invoke's message for them. Both come from one check, so the message
 * is ops_invoke's byte for byte, cut at 1 023 characters as ops_invoke cuts it (and at cap - 1 when cap is smaller).
 * (tools/schemaverdicts.c) */
bool ops_validate(const char *name, const JsonValue *params, char *msg, size_t cap);

void ops_invoke(Engine *e, const char *name, const JsonValue *params, const OpCaller *caller, OpResult *out);
void op_result_free(OpResult *r);
/* {"ok":..., "revision":..., "value" | "error":..., "replayed":?, "images":[{"mime_type","name","data"(base64)}]} */
JsonValue *op_result_json(const OpResult *r, bool include_image_data);
