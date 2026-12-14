#include "obs.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

ObsTable obs_alloc(const ObsDef *defs, int ndefs, const void *state, int ntraj)
{
    ObsTable run;
    
    run.ntraj = ntraj;
    run.nspec = ndefs;
    run.spec  = malloc(ndefs * (sizeof *run.spec));

    int c = 0;
    for (int i = 0; i < ndefs; i++) {
        ObsSpec *sp = &run.spec[i];

        sp->def   = &defs[i];
        sp->ncols = defs[i].ncols ? defs[i].ncols(state) : 1;
        sp->col0  = c;
        sp->every = 1;
        sp->nrows = ntraj / sp->every;

        c += sp->ncols;
    }
    run.ncols = c;

    run.name = malloc(run.ncols * (sizeof *run.name));
    run.data = malloc(run.ncols * (sizeof *run.data));

    for (int i = 0; i < run.nspec; i++) {
        const ObsSpec *sp = &run.spec[i];
        for (int k = 0; k < sp->ncols; k++) {
            int col = sp->col0 + k;

            char buf[64];
            if (sp->ncols == 1)
                snprintf(buf, sizeof buf, "%s", sp->def->name);
            else
                snprintf(buf, sizeof buf, "%s%d", sp->def->name, k);

            run.name[col] = malloc(strlen(buf) + 1);
            strcpy(run.name[col], buf);

            run.data[col] = malloc(sp->nrows * (sizeof *run.data[col]));
        }
    }
    
    run.dh = malloc(ntraj * (sizeof *run.dh));
    run.acc = 0;

    return run;
}

void obs_free(ObsTable *tab)
{
    for (int c = 0; c < tab->ncols; c++) {
        free(tab->name[c]);
        free(tab->data[c]);
    }
    free(tab->name);
    free(tab->data);
    free(tab->spec);
    free(tab->dh);
}

void obs_record(ObsTable *run, const void *state, int t)
{
    for (int i = 0; i < run->nspec; i++) {
        const ObsSpec *sp = &run->spec[i];

        if (t % sp->every != 0)
            continue;

        int row = t / sp->every;

        double out[sp->ncols];
        sp->def->f(state, out);

        for (int k = 0; k < sp->ncols; k++)
            run->data[sp->col0 + k][row] = out[k];
    }
}
