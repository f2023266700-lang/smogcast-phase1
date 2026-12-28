#define _POSIX_C_SOURCE 199309L
#include "smog_common.h"
#include <time.h>

static double now(void) {                      /* wall-clock seconds */
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: %s n members outfile\n", argv[0]); return 2; }
    int n = atoi(argv[1]), M = atoi(argv[2]);
    FILE *f = fopen(argv[3], "w");
    if (!f) { perror("outfile"); return 1; }

    Grid g = make_grid(n);
    const double dx = g.dx, dt = g.dt;
    const int w = n + 2;
    const size_t sz = (size_t)w * w;

    double *C    = malloc(sz * sizeof(double));
    double *Cn   = malloc(sz * sizeof(double));
    double *S    = calloc(sz, sizeof(double));
    double *peak = malloc(sz * sizeof(double));
    if (!C || !Cn || !S || !peak) { fprintf(stderr, "out of memory\n"); return 1; }

    long prob_sum = 0;
    double t_stencil = 0, t_host = 0, t_stats = 0, t0 = now();

    for (int m = 0; m < M; m++) {
        for (size_t k = 0; k < sz; k++) { C[k] = Cn[k] = CBG; peak[k] = 0.0; }

        for (int h = 0; h < HOURS; h++) {
            double a = now();
            double u, v; wind(m, h, &u, &v);
            fill_source(S, n, n, 1, dx, h);
            set_ghosts(C,  n, n, 1, 1, h);     /* BOTH buffers */
            set_ghosts(Cn, n, n, 1, 1, h);
            double b = now(); t_host += b - a;

            for (int s = 0; s < g.steps_per_hour; s++) {
                for (int j = 1; j <= n; j++)
                    for (int i = 1; i <= n; i++) {
                        size_t k = (size_t)j * w + i;
                        double c = C[k];
                        double D  = KDIFF * (C[k+1] + C[k-1] + C[k+w] + C[k-w] - 4.0*c) / (dx*dx);
                        double Ax = (u > 0) ? u * (c - C[k-1]) / dx : u * (C[k+1] - c) / dx;
                        double Ay = (v > 0) ? v * (c - C[k-w]) / dx : v * (C[k+w] - c) / dx;
                        Cn[k] = c + dt * (D - Ax - Ay - LAMBDA * c + S[k]);
                    }
                double *tmp = C; C = Cn; Cn = tmp;   /* swap */
            }
            double c2 = now(); t_stencil += c2 - b;

            Stats st; stats_zero(&st);
            accum_stats(C, n, n, 1, dx, &st);
            write_stats(f, m, h + 1, &st, n, dx);    /* label 1..48 */
            for (int j = 1; j <= n; j++)
                for (int i = 1; i <= n; i++) {
                    size_t k = (size_t)j * w + i;
                    if (C[k] > peak[k]) peak[k] = C[k];  /* end-of-hour peak only */
                }
            t_stats += now() - c2;
        }
        for (int j = 1; j <= n; j++)
            for (int i = 1; i <= n; i++)
                if (peak[(size_t)j * w + i] > TAU2) prob_sum++;
    }
    fprintf(f, "# prob_sum %ld\n", prob_sum);
    fclose(f);

    fprintf(stderr, "n=%d M=%d total=%.3f s | stencil=%.3f host=%.3f stats=%.3f\n",
            n, M, now() - t0, t_stencil, t_host, t_stats);
    free(C); free(Cn); free(S); free(peak);
    return 0;
}
