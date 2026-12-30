#include "lightcone/c_api.h"
#include <math.h>
#include <stdio.h>
int main(void) {
    double G[] = {2,0, 1,0, 1,0, 3,0};
    double drive[] = {1,0, 0,0};
    double sensor[] = {0,0, 1,0};
    double output[8];
    int edge = 1;
    void *handle = lc_create(2, G, drive, sensor, 8, 1.);
    if (!handle) { puts(lc_error()); return 1; }
    /* The native object owns its copy after construction. */
    G[0] = drive[0] = sensor[2] = 0;
    int bad = lc_edit(handle, 1, &edge, 0, output)
           || fabs(output[0]-5./3) > 1e-13 || output[5] != 0
           || lc_edit(handle, 0, NULL, 0, output) || output[0] != 2
           || lc_edit(handle, 1, &edge, 1, output) || output[5] != 1
           || lc_edit(handle, 1, &edge, 1, output) || output[5] != 2
           || fabs(output[0]-2.) > 1e-13;
    lc_destroy(handle);
    if (bad) { puts("C ABI trial or commit mismatch"); return 1; }
    printf("C ABI restored voltage %.16g\n",output[0]);
    return 0;
}
