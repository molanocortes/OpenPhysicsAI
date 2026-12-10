/* asan_selftest.c - two planted defects that stage B of tools/check.sh must find, so that a green stage B means the
 * sanitizers ran, not that they were absent (docs/release/GATES.md criterion (c)).
 *
 *   1. a signed integer overflow, INT_MAX + 1: UndefinedBehaviorSanitizer reports "runtime error: signed integer
 *      overflow" and the program goes on (UBSan recovers by default);
 *   2. a read one element past a one-element heap block: AddressSanitizer reports "heap-buffer-overflow" and stops.
 *
 * Built and run by `bash tools/check.sh b --selftest` (the findings are counted, so the stage fails) and at the start
 * of every stage B run (the stage fails unless exactly these two findings come back). Not a test of the project's
 * code, and not built by the Makefile. The values pass through volatile objects so that the compiler cannot fold the
 * overflow or drop the read. */
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    (void)argv;
    volatile int big = INT_MAX - (argc - 1); /* INT_MAX when run without arguments */
    int sum = big + 1;                       /* planted defect 1 */
    int *one = malloc(sizeof *one);
    if (!one) return 2;
    one[0] = sum;
    volatile int k = 1;
    int past = one[k]; /* planted defect 2: one element past the block */
    free(one);
    printf("asan_selftest: both defects ran without a report (%d %d): the sanitizers are not live\n", sum, past);
    return 0;
}
