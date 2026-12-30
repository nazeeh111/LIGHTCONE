#ifndef LIGHTCONE_C_API_H
#define LIGHTCONE_C_API_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Complex arrays consist of interleaved binary64 real and imaginary parts.
 * Green has n*n entries in row-major order. Drive and probe have n each.
 * Calls on the same handle must be serialized. The caller owns all inputs. */
const char *lc_error(void);
void *lc_create(int n,const void *green,const void *drive,const void *probe,int depth,double scale);
void lc_destroy(void *handle);
/* out receives Re V, Im V, Re F, Im F, pivot ratio, revision, pending width, folds. */
int lc_edit(void *handle,int k,const int *ids,int accept,double *out);
/* Both use an n by n augmented trace with the last two rows for observations.
 * Offsets has count+1 elements. Output has 2*count complex entries for sweep,
 * and 2*2^bits for family. Controls has n-2 unsigned entries. */
int lc_sweep(int n,const void *matrix,int count,const int *offsets,const int *ids,int workers,void *out);
/* Program is 2^bits - 1 unsigned bytes in breadth-first order. */
int lc_plan(int n,const void *matrix,const unsigned *controls,int bits,const unsigned char *program,void *out);
int lc_family(int n,const void *matrix,const unsigned *controls,int bits,void *out);
#ifdef __cplusplus
}
#endif
#endif
