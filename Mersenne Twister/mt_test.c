/* mt_test.c - test K1: the library build must reproduce mt19937ar.out exactly.
   Calls mt19937ar_reference_main() with stdout redirected to a temporary file, then
   compares that file with mt19937ar.out token by token (line endings are ignored).
   Usage: mt_test [path/to/mt19937ar.out]      exit code 0 = pass, 1 = fail */
#include <stdio.h>
#include <string.h>
#include "mt19937ar.h"

#define TMP_FILE "mt_test_output.tmp"

int main(int argc, char **argv)
{
    const char *ref_path = (argc > 1) ? argv[1] : "mt19937ar.out";
    char a[64], b[64];
    long n_tokens = 0, n_diff = 0;

    if (freopen(TMP_FILE, "w", stdout) == NULL) return 1;   /* capture the reference main */
    mt19937ar_reference_main();
    fclose(stdout);

    FILE *ours = fopen(TMP_FILE, "r"), *ref = fopen(ref_path, "r");
    if (ours == NULL || ref == NULL) { fprintf(stderr, "K1: cannot open files\n"); return 1; }
    for (;;) {                                  /* whitespace-separated tokens */
        int ra = fscanf(ours, "%63s", a), rb = fscanf(ref, "%63s", b);
        if (ra != 1 || rb != 1) { if (ra != rb) n_diff++; break; }
        n_tokens++;
        if (strcmp(a, b) != 0) n_diff++;
    }
    fclose(ours);
    fclose(ref);
    remove(TMP_FILE);
    fprintf(stderr, "K1: %ld tokens compared, %ld differences -> %s\n",
            n_tokens, n_diff, n_diff == 0 ? "PASS" : "FAIL");
    return n_diff == 0 ? 0 : 1;
}
