#include "measurements.h"
#include <stdio.h>
#include <stdlib.h>

Measurements meas_alloc(const Model *m, int ntraj)
{
    Measurements meas;

    meas.nobs  = m->nobs;
    meas.ntraj = ntraj;
    meas.acc   = 0;

    meas.name = malloc(meas.nobs * (sizeof *meas.name));
    meas.data = malloc(meas.nobs * (sizeof *meas.data));
    for (int i = 0; i < meas.nobs; i++) {
        meas.name[i] = m->obs[i].name;
        meas.data[i] = malloc(ntraj * (sizeof *meas.data[i]));
    }
    meas.dh = malloc(ntraj * (sizeof *meas.dh));

    return meas;
}

void meas_free(Measurements *meas)
{
    for (int i = 0; i < meas->nobs; i++)
        free(meas->data[i]);
    free(meas->data);
    free(meas->name);
    free(meas->dh);
}

void meas_write(const char *file, Measurements *meas)
{
    FILE *f = fopen(file, "w");
    if (!f) {
        perror(file);
        return;
    }

    fprintf(f, "# t dh");
    for (int i = 0; i < meas->nobs; i++)
        fprintf(f, " %s", meas->name[i]);
    fprintf(f, "\n");

    for (int t = 0; t < meas->ntraj; t++) {
        fprintf(f, "%d %.10e", t, meas->dh[t]);
        for (int i = 0; i < meas->nobs; i++)
            fprintf(f, " %.10e", meas->data[i][t]);
        fprintf(f, "\n");
    }
    fclose(f);
}
