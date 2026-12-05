/* Replays the exported Python cases through the real-time locator and prints decisions and timing. */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "vsd_diag.h"
int main(void)
{
    FILE *f = fopen("cases.bin", "rb"); if (!f) { perror("cases.bin"); return 1; }
    int B, N; float g;
    if (fread(&B, 4, 1, f) != 1 || fread(&N, 4, 1, f) != 1 || fread(&g, 4, 1, f) != 1) return 1;
    float *rpm = malloc(sizeof(float) * B), *m = malloc(sizeof(float) * B * N * 6), *u = malloc(sizeof(float) * B * N * 2);
    if (fread(rpm, 4, B, f) != (size_t)B || fread(m, 4, (size_t)B * N * 6, f) != (size_t)B * N * 6 || fread(u, 4, (size_t)B * N * 2, f) != (size_t)B * N * 2) return 1;
    fclose(f);
    struct timespec t0, t1; double tot = 0; long steps = 0;
    printf("case n0 C V plausible\n");
    for (int b = 0; b < B; b++) {
        vd_state s; vd_init(&s, g, 0.018f, 0.30e-3f, 360.0f, 0.025f, 6.14f, 14.0f);
        float wm = rpm[b] * 6.2831853f / 60.0f;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        for (int n = 0; n < N; n++) {
            vd_step(&s, &m[((size_t)b * N + n) * 6], u[((size_t)b * N + n) * 2], u[((size_t)b * N + n) * 2 + 1], wm);
            steps++;
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        tot += (t1.tv_sec - t0.tv_sec) * 1e9 + (t1.tv_nsec - t0.tv_nsec);
        printf("%d %d %d %d %d\n", b, s.alarm ? s.n_alarm_sample : -1, s.decided ? s.switch_C : 0, s.decided ? s.switch_V : 0, s.plausible);
    }
    fprintf(stderr, "mean time per sample: %.1f ns over %ld samples\n", tot / steps, steps);
    return 0;
}
