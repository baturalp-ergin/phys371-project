/* mt19937ar_lib.c - library build of the unmodified reference file mt19937ar.c.
   Its main() is renamed so that the reference output can be reproduced from a test
   program (test K1). Compile as its own translation unit and link; mt19937ar.c defines
   the macros N and M, which must not leak into any other file. */
#include "mt19937ar.h"   /* lets the compiler check the prototypes against the file */
#define main mt19937ar_reference_main
#include "mt19937ar.c"
