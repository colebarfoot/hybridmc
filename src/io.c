#include "io.h"
#include <stdio.h>

void obs_write(const ObsTable *run, const char *prefix)
{
    char file[256];

    snprintf(file, sizeof file, "%s.dat", prefix);
    FILE *f = fopen(file, "w");

    if (!f) {
        perror(file);
        return;
    }

    fprintf(f, "# t dh");
    for (int i = 0; i < run->nspec; i++)
        if (run->spec[i].ncols == 1)
            fprintf(f, " %s", run->name[run->spec[i].col0]);
    fprintf(f, "\n");

    for (int t = 0; t < run->ntraj; t++) {
        fprintf(f, "%d %.10e", t, run->dh[t]);
        for (int i = 0; i < run->nspec; i++)
            if (run->spec[i].ncols == 1) 
                fprintf(f, " %.10e", run->data[run->spec[i].col0][t]);
        fprintf(f, "\n");
    }
    fclose(f);

    for (int i = 0; i < run->nspec; i++) {
        const ObsSpec *sp = &run->spec[i];
        if (sp->ncols == 1)
            continue;

        snprintf(file, sizeof file, "%s_%s.dat", prefix, sp->def->name);
        f = fopen(file, "w");

        if (!f) {
            perror(file);
            continue;
        }

        fprintf(f, "# t");
        for (int k = 0; k < sp->ncols; k++)
            fprintf(f, " %s", run->name[sp->col0 + k]);
        fprintf(f, "\n");

        for (int r = 0; r < sp->nrows; r++) {
            fprintf(f, "%d", r * sp->every);
            for (int k = 0; k < sp->ncols; k++)
                fprintf(f, " %.10e", run->data[sp->col0 + k][r]);
            fprintf(f, "\n");
        }
        fclose(f);
    }
}
