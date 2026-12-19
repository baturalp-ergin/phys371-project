/* mt19937ar.h - prototypes for the unmodified reference Mersenne Twister, mt19937ar.c
   (M. Matsumoto, T. Nishimura; see the copyright notice in mt19937ar.c).
   Prototypes only: never include mt19937ar.c, which defines the macros N and M.
   The library is built from the separate translation unit mt19937ar_lib.c. */
#ifndef MT19937AR_H
#define MT19937AR_H

void init_genrand(unsigned long s);                        /* seed with one integer   */
void init_by_array(unsigned long init_key[], int key_length); /* seed with an array   */
unsigned long genrand_int32(void);                         /* uniform on [0, 2^32-1]  */
double genrand_res53(void);                                /* uniform on [0,1), 53 bit */
int mt19937ar_reference_main(void);  /* the original main(): prints the reference output */

#endif
