/* schemaverdicts.c - the validation verdict of recorded requests against the schemas this binary embeds
 * (docs/mcp-clients.md, "Compact schemas", K3).
 *
 * Reads JSON lines, each one request: {"op": NAME, "params"?: {...}} (what OPENPHYSICS_REQUEST_LOG writes; no params
 * means none given), {"operation": NAME, "params": {...}} (a study's operations.jsonl) or {"tool": NAME, "arguments":
 * {...}}. Writes one JSON line per request, {"line", "op", "grammar", "full", "served"}:
 *   grammar  "ok", or the message ops_invoke answers for it (ops_validate: the operation's input grammar against the
 *            registry, the one validation every call gets)
 *   full     "ok" or the report of the stand-alone schema ops_input_schema (what tool lists served before 2026-11-07)
 *   served   "ok" or the report of the schema a tool list serves now, ops_served_schema
 * full and served are null for an unknown operation or parameters that are not an object. A line that is not a request
 * is written as {"line", "broken": true}. tools/schemaverdicts.py builds this program twice, over this tree's schema
 * files and over an earlier commit's (build/schemaverdicts_base), and compares the two outputs.
 *   make build/schemaverdicts && ./build/schemaverdicts FILE.jsonl > verdicts.jsonl
 */
#include "../src/core/jschema.h"
#include "../src/core/json.h"
#include "../src/ctl/ops.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char *verdict(const JsonValue *schema, const JsonValue *params, char *buf, size_t cap) {
    JsonValue *p = params ? json_clone(params) : json_object();
    JsonSchemaReport rep;
    memset(&rep, 0, sizeof rep);
    bool ok = p && jschema_validate(schema, schema, p, false, &rep);
    if (!ok) {
        if (p) jschema_report_text(&rep, buf, cap);
        else snprintf(buf, cap, "out of memory");
    }
    json_free(p);
    return ok ? "ok" : buf;
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: schemaverdicts FILE.jsonl\n");
        return 2;
    }
    char err[512];
    if (!ops_registry_init(err, sizeof err)) {
        fprintf(stderr, "schemaverdicts: %s\n", err);
        return 1;
    }
    FILE *f = fopen(argv[1], "r");
    if (!f) {
        fprintf(stderr, "schemaverdicts: cannot read %s\n", argv[1]);
        return 1;
    }
    int nops = ops_count();
    JsonValue **full = calloc((size_t)nops, sizeof *full), **served = calloc((size_t)nops, sizeof *served);
    char *line = NULL;
    size_t cap = 0;
    long lineno = 0, nreq = 0, nbroken = 0;
    ssize_t len;
    while ((len = getline(&line, &cap, f)) >= 0) {
        lineno++;
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = 0;
        if (!len) continue;
        JsonValue *req = json_parse(line, (size_t)len, NULL, NULL);
        const char *name = json_get_str(req, "op", json_get_str(req, "operation", json_get_str(req, "tool", NULL)));
        JsonValue *out = json_object();
        json_set_int(out, "line", lineno);
        if (!req || req->type != JSON_OBJECT || !name) {
            json_set_bool(out, "broken", true);
            nbroken++;
        } else {
            const JsonValue *params = json_get(req, json_get(req, "tool") && !json_get(req, "op") ? "arguments" : "params");
            char msg[4096], b1[2048], b2[2048];
            bool ok = ops_validate(name, params, msg, sizeof msg);
            json_set_string(out, "op", name);
            json_set_string(out, "grammar", ok ? "ok" : msg);
            const OpInfo *op = ops_find(name);
            int idx = -1;
            for (int i = 0; op && i < nops; i++)
                if (ops_at(i) == op) idx = i;
            if (idx >= 0 && (!params || params->type == JSON_OBJECT)) {
                if (!full[idx]) full[idx] = ops_input_schema(op);
                if (!served[idx]) served[idx] = ops_served_schema(op, NULL);
                json_set_string(out, "full", verdict(full[idx], params, b1, sizeof b1));
                json_set_string(out, "served", verdict(served[idx], params, b2, sizeof b2));
            } else {
                json_set(out, "full", json_null());
                json_set(out, "served", json_null());
            }
            nreq++;
        }
        char *text = json_dump(out, 0, NULL, NULL);
        if (text) puts(text);
        free(text);
        json_free(out);
        json_free(req);
    }
    fclose(f);
    free(line);
    for (int i = 0; i < nops; i++) json_free(full[i]), json_free(served[i]);
    free(full);
    free(served);
    fprintf(stderr, "schemaverdicts: %ld requests, %ld broken lines, contract %s\n", nreq, nbroken, ops_contract_version());
    return 0;
}
