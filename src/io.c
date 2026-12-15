/**
 * Author: Cole Barfoot
 * Date: 14-12-2026
 *
 * Description:
 *   Output of results. 
 *
 *   obs_write() writes the scalar observables and dH of a run to 
 *   prefix.dat and each vector observable to its own prefix_name.dat. 
 *
 *   obs_report() prints the acceptance rate, <e^{-dH}> and the mean, 
 *   error and tau_int of each scalar observable.
 **/

#include "io.h"
#include "stats.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// scalar observable printing format
static void print_stats(const char *name, Stats s);

// write observables to data file
void obs_write(const ObsTable *run, const char *prefix)
{
    char file[256];
    
    // main data file has name [prefix].dat
    //
    // note: main file contains only scalar
    // observables
    snprintf(file, sizeof file, "%s.dat", prefix);
    FILE *f = fopen(file, "w");
    if (!f) {
        perror(file);
        return;
    }
    
    // print scalar observable names 
    //
    // note: timestep and delta H always
    // printed
    fprintf(f, "# t dh");
    for (int i = 0; i < run->nspec; i++)
        if (run->spec[i].ncols == 1)
            fprintf(f, " %s", run->name[run->spec[i].col0]);
    fprintf(f, "\n");
    
    // print scalar observable values
    for (int t = 0; t < run->ntraj; t++) {
        fprintf(f, "%d %.10e", t, run->dh[t]);
        for (int i = 0; i < run->nspec; i++)
            if (run->spec[i].ncols == 1) 
                fprintf(f, " %.10e", run->data[run->spec[i].col0][t]);
        fprintf(f, "\n");
    }
    fclose(f);

    // create new file for each vector observable
    for (int i = 0; i < run->nspec; i++) {
        const ObsSpec *sp = &run->spec[i];
        if (sp->ncols == 1)
            continue;
        
        // vector observable files have name
        // [prefix]_[observable name].dat
        snprintf(file, sizeof file, "%s_%s.dat", prefix, sp->def->name);
        f = fopen(file, "w");
        if (!f) {
            perror(file);
            continue;
        }
    
        // print ncol column names [observable name]k
        // where k = 0, ..., ncol
        //
        // note: timestep always printed
        fprintf(f, "# t");
        for (int k = 0; k < sp->ncols; k++)
            fprintf(f, " %s", run->name[sp->col0 + k]);
        fprintf(f, "\n");
    
        // print vector observable columns
        for (int r = 0; r < sp->nrows; r++) {
            fprintf(f, "%d", r * sp->every);
            for (int k = 0; k < sp->ncols; k++)
                fprintf(f, " %.10e", run->data[sp->col0 + k][r]);
            fprintf(f, "\n");
        }
        fclose(f);
    }
}

// final output of each simulation
void obs_report(const Model *m, const ObsTable *run) 
{
    printf("model:      %s\n", m->name);

    // print monte carlo acceptance rate
    printf("acceptance: %.3f\n", (double)run->acc/run->ntraj);
    
    // print average over e^{-dh}
    // should be 1.0
    double *dhexp = malloc(run->ntraj * (sizeof *dhexp));
    for (int t = 0; t < run->ntraj; t++)
        dhexp[t] = exp(-run->dh[t]);
    print_stats("<e^{-dh}>", stats(dhexp, run->ntraj));
    free(dhexp);

    printf("\n");
    
    // print average of requested scalar observables
    // with errors
    for (int i = 0; i < run->nspec; i++) {
        const ObsSpec *sp_i = &run->spec[i];
        if (sp_i->ncols != 1)   // skip vector observables
            continue;
        print_stats(run->name[sp_i->col0],
                stats(run->data[sp_i->col0], sp_i->nrows));
    }
}

// print scalar observable helper
static void print_stats(const char *name, Stats s)
{
    printf("%-12s %12.5e ± %.2e    tau = %6.2f ± %.2f\n",
            name, s.mean, s.err, s.tau, s.tau_err);
}
