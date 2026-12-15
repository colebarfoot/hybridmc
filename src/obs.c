/**
 * Author: Cole Barfoot
 * Date: 14-12-2026
 *
 * Description:
 *   Storage for measurements. 
 *
 *   obs_alloc() turns a list of requested observables (ObsReq: which 
 *   observable, how often) into an ObsTable: one data column per scalar 
 *   observable and ncols columns per vector observable, each with a 
 *   generated name ("energy", "xhist0", ...). 
 *
 *   obs_record() measures and stores a row.
 **/

#include "obs.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// allocate memory for values of 
// requested observables
ObsTable obs_alloc(const ObsReq *req, int ndefs, const void *state, int ntraj)
{
    ObsTable run = {0};
    
    run.ntraj = ntraj;

    run.nspec = ndefs;  // number of requested observable

    // allocate space for ObsSpecs
    run.spec  = malloc(ndefs * (sizeof *run.spec)); 
    
    // first pass:
    // ObsSpec for each requested observable
    int c = 0;
    for (int i = 0; i < ndefs; i++) {
        ObsSpec *sp = &run.spec[i];
        const ObsDef *d = req[i].def;

        sp->def   = d;
        sp->ncols = d->ncols ? d->ncols(state) : 1;
        sp->col0  = c;
        sp->every = req[i].every;
        sp->nrows = (ntraj + sp->every - 1) / sp->every;

        c += sp->ncols;
    }
    run.ncols = c;
    
    // allocate space for observable names array
    // and data array pointers
    run.name = malloc(run.ncols * (sizeof *run.name));
    run.data = malloc(run.ncols * (sizeof *run.data));

    // second pass:
    // fill observable name array and
    // allocate space for observable data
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
   
    // allocate space for delta H data
    run.dh = malloc(ntraj * (sizeof *run.dh));

    // set number of accepted trajectories
    // to zero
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

// perform a measurement of requested observables
void obs_record(ObsTable *run, const void *state, int t)
{
    // loop through requested observables
    for (int i = 0; i < run->nspec; i++) {
        const ObsSpec *sp = &run->spec[i];
   
        // only measure if the timestep is
        // a multiple of the 'every' parameter
        if (t % sp->every != 0)
            continue;

        int row = t / sp->every;

        double out[sp->ncols];
        sp->def->f(state, out); // perform measurement

        // store measurement results
        for (int k = 0; k < sp->ncols; k++)
            run->data[sp->col0 + k][row] = out[k];
    }
}
