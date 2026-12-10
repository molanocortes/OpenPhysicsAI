/* cli_local.h - openphysics-ctl without a server: operations, comparison studies and diagnostics on an engine inside the
 * command-line process */
#pragma once

#include "engine.h"

/* argv[i] is the command (call, study, doctor). Exit codes: 0 success, 1 operation error, 2 usage error, 3 job failed or
 * cancelled, 4 the study needs input, 5 not supported, 6 replay differs, 7 a diagnostic failed. */
int cli_local_main(int argc, char **argv, int i, EngineConfig *cfg);
/* call ... --images DIR: the images of a result written to DIR as files instead of left out. Each entry of images
 * ({name, mime_type, data}) gets "path" and "sha256" in place of its base64 "data"; the number written, -1 when DIR
 * cannot be made or a file cannot be written. */
int cli_save_images(JsonValue *images, const char *dir, const char *op);
