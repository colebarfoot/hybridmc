/**
 * Author: Cole Barfoot
 * Date: 14-12-2026
 *
 * Description:
 *   Input-file parser.
 *
 *   File is read line by line; '#' starts a comment and each line is split 
 *   into words. First word is looked up in a table of commands and the rest 
 *   are passed to as arguments.
 *
 *   Commands record settings in a Sim struct (model, param, seed, observe, 
 *   output, thermalise) or act on them (run).
 *
 *   Model parameters are set by name through each model's ParamDef table
 *   (name, type, offsetof).  
 *
 *   Model state is created at the first run.
 **/

#include "config.h"
#include "models.h"
#include "hmc.h"
#include "obs.h"
#include "io.h"
#include "stats.h"
#include "rng.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>

#define MAXLINE 256
#define MAXARGS 16
#define MAXREQ  16

#define ARRAY_LEN(a) ((int)(sizeof (a) / sizeof (a)[0]))

// list of models available for sim
static const Model *models[] = {
    &plain_qm,
    &fa_qm,
    &plain_spin,
    &fa_spin,
};

// user-provided data
typedef struct {
    const Model *m;
    void *params;
    void *st;
    ObsReq req[MAXREQ];
    int nreq;
    char prefix[256];
    int ntherm;
} Sim;

// command structure
typedef struct {
    const char *name;
    int nargs;
    int (*exec)(Sim *sim, int argc, char **argv);
} Command;

// commands
static int cmd_model(Sim *sim, int argc, char **argv);
static int cmd_param(Sim *sim, int argc, char **argv);
static int cmd_seed(Sim *sim, int argc, char **argv);
static int cmd_output(Sim *sim, int argc, char **argv);
static int cmd_observe(Sim *sim, int argc, char **argv);
static int cmd_thermalise(Sim *sim, int argc, char **argv);
static int cmd_run(Sim *sim, int argc, char **argv);

// command helpers
static const Model *find_model(const char *name);
static const ParamDef *find_param(const Model *m, const char *name);
static int set_param(void *params, const ParamDef *pd, const char *val);
static const ObsDef *find_obs(const Model *m, const char *name);
static int need_model(const Sim *sim, const char *cmd);
static int parse_int(const char *s, int *out);

/* list of keywords with expected number of
 * arguments and associated command
 *
 * note: narg = -1 for variable number of 
 * arguments */
static const Command commands[] = {
    { "model",      1, cmd_model      },
    { "param",      2, cmd_param      },
    { "seed",       1, cmd_seed       },
    { "output",     1, cmd_output     },
    { "observe",   -1, cmd_observe    },
    { "thermalise", 1, cmd_thermalise },
    { "run",        1, cmd_run        },
};

// run helpers
static int tokenise(char *line, char **argv, int max);
static int dispatch(Sim *sim, int argc, char **argv);

// post-sim cleanup
static void sim_free(Sim *sim);

// main config parser loop
int config_run(const char *path)
{
    // open config file
    FILE *fp = fopen(path, "r");
    if (!fp) {
        perror(path);
        return 1;
    }
    
    // initialise empty user data
    Sim sim = {0};

    char line[MAXLINE];
    int nline = 0;
    int err = 0;
    
    /* loop through lines in config file:
     * break at either the end of the file 
     * or if the parser encounters an error */
    while (!err && fgets(line, sizeof line, fp)) {
        nline++;
        
        /* split lines into 'tokens':
         * return an array of strings in argv 
         * delimited by ' ', '\t', '\r', '\n' 
         * up to a maximum of 16. argc counts
         * length of argv */
        char *argv[MAXARGS];
        int argc = tokenise(line, argv, MAXARGS);
        if (argc == 0)
            continue;   // skip empty lines
        if (argc < 0) {
            fprintf(stderr, "%s:%d: too many words\n", path, nline);
            err = 1;
            break;
        }
        
        // execute command with args
        err = dispatch(&sim, argc, argv);

        if (err)
            fprintf(stderr, "%s:%d: error in '%s'\n", path, nline, argv[0]);
    }

    fclose(fp);
    
    // args
    sim_free(&sim);

    return err;
}

// main loop 'tokenise' helper
static int tokenise(char *line, char **argv, int max)
{
    // ignore comments
    char *hash = strchr(line, '#');
    if (hash)
        *hash = '\0';
    
    /* split line into tokens and place 
     * tokens in **argv
     *
     * note: strtok(NULL, ...) begins where
     * strtok(line, ...) ended previously,
     * returns 0 when it finds '\0' */
    int argc = 0;
    for (char *tok = strtok(line, " \t\r\n"); tok; 
            tok = strtok(NULL, " \t\r\n")) {
        if (argc == max)
            return -1;
        argv[argc++] = tok;
    }
    return argc;
}

// execute commands in a line from main loop
static int dispatch(Sim *sim, int argc, char **argv)
{
    // loop through possible commands
    for (int i = 0; i < ARRAY_LEN(commands); i++) {
        const Command *c = &commands[i];
        
        if (strcmp(argv[0], c->name) != 0)  // skip if no match
            continue;

        // check number of arguments is correct if match
        if (c->nargs >= 0 && argc-1 != c->nargs) {
            fprintf(stderr, "%s: expected %d argument(s), got %d\n",
                    c->name, c->nargs, argc-1);
            return 1;
        }
        // execute command
        return c->exec(sim, argc, argv);
    }
    fprintf(stderr, "unknown command '%s'\n", argv[0]);
    return 1;
}

// command for 'model' keyword
static int cmd_model(Sim *sim, int argc, char **argv)
{
    (void)argc;

    if (sim->m) {
        fprintf(stderr, "model already set\n");
        return 1;
    }
    
    // match arg to possible models and set parameter
    sim->m = find_model(argv[1]);
    if (!sim->m) {
        fprintf(stderr, "unknown model '%s'\n", argv[1]);
        return 1;
    }

    // allocate memory to the model's parameter 
    // struct and put in defaults
    sim->params = malloc(sim->m->psize);
    memcpy(sim->params, sim->m->pdefault, sim->m->psize);

    return 0;
}

// model search helper 
static const Model *find_model(const char *name)
{
    for (int i = 0; i < ARRAY_LEN(models); i++)
        if (strcmp(models[i]->name, name) == 0)
            return models[i];
    return NULL;
}

// command for 'param' keyword
static int cmd_param(Sim *sim, int argc, char **argv)
{
    (void)argc;
    if (!sim->m) {
        fprintf(stderr, "param before model\n");
        return 1;
    }
    if (sim->st) {
        fprintf(stderr, "param after run\n");
        return 1;
    }
    
    // match param to argv[1] and set param to argv[2]
    const ParamDef *pd = find_param(sim->m, argv[1]);
    if (!pd) {
        fprintf(stderr, "%s has no param '%s'\n", sim->m->name, argv[1]);
        return 1;
    }
    if (set_param(sim->params, pd, argv[2])) {
        fprintf(stderr, "bad value '%s' for %s\n", argv[2], argv[1]);
        return 1;
    }
    return 0;
}

// parameter search helper
static const ParamDef *find_param(const Model *m, const char *name)
{
    for (int i = 0; i < m->nparams; i++)
        if (strcmp(m->params[i].name, name) == 0)
            return &m->params[i];
    return NULL;
}

// set parameter helper
static int set_param(void *params, const ParamDef *pd, const char *val)
{
    // pointer to parameter
    char *field = (char *)params + pd->offset;

    char *end;
    
    // check whether parameter is type int 
    // or type double
    if (pd->type == P_INT) {
        // logic for type int
        long v = strtol(val, &end, 10);
        if (end == val || *end != '\0' || v < INT_MIN || v > INT_MAX)
            return 1;
        *(int *)field = (int)v; // cast as type int
    } else {
        // logic for type double
        double v = strtod(val, &end);
        if (end == val || *end != '\0' || !isfinite(v))
            return 1;
        *(double *)field = v;   // cast as type double
    }
    return 0;
}

// command for 'seed' keyword
static int cmd_seed(Sim *sim, int argc, char **argv)
{
    (void)sim;
    (void)argc;
    
    // set random number generator seed
    int s;
    if (parse_int(argv[1], &s)) {
        fprintf(stderr, "bad seed '%s'\n", argv[1]);
        return 1;
    }

    seed_rng(s);

    return 0;
}

// command for 'output' keyword
static int cmd_output(Sim *sim, int argc, char **argv)
{
    (void)argc;

    // set data file prefix to argv[1]
    int n = snprintf(sim->prefix, sizeof sim->prefix, "%s", argv[1]);

    if (n >= (int)sizeof sim->prefix) {
        fprintf(stderr, "output prefix is too long\n");
        return 1;
    }
    return 0;
}

// command for 'observe' keyword
static int cmd_observe(Sim *sim, int argc, char **argv)
{
    if (need_model(sim, "observe"))
        return 1;
    if (sim->nreq == MAXREQ) {
        fprintf(stderr, "too many obervables\n");
        return 1;
    }

    // choose observation interval for vector 
    // observables e.g. G(t), rho(t), ... 
    int every = 1;
    if (argc == 4 && strcmp(argv[2], "every") == 0) {
        if (parse_int(argv[3], &every) || every < 1) {
            fprintf(stderr, "bad interval '%s'\n", argv[3]);
            return 1;
        }
    } else if (argc != 2) {
        fprintf(stderr, "usage: observe NAME|all [every k]\n");
        return 1;
    }
    
    // passing "all" as argument to observe
    // requests that the simulation measure
    // all scalar observables for the given model
    if (strcmp(argv[1], "all") == 0) {
        int nscalar = 0;
        for (int i = 0; i < sim->m->nobs; i++)
            if (sim->m->obs[i].ncols == NULL)
                nscalar++;

        if (sim->nreq + nscalar > MAXREQ) {
            fprintf(stderr, "too many observables\n");
            return 1;
        }
        for (int i = 0; i < sim->m->nobs; i++)
            if (sim->m->obs[i].ncols == NULL)
                sim->req[sim->nreq++] = (ObsReq){ &sim->m->obs[i], every };
        return 0;
    }

    // match argv[1] to observable name
    const ObsDef *d = find_obs(sim->m, argv[1]);
    if (!d) {
        fprintf(stderr, "%s has no observable '%s'\n", sim->m->name, argv[1]);
        return 1;
    }
    
    // create request for memory for the observable
    for (int i = 0; i < sim->nreq; i++)
        if (d == sim->req[i].def)   // skip if observable already requested
            return 0;
    sim->req[sim->nreq++] = (ObsReq){ d, every };

    return 0;
}

// observable search helper
static const ObsDef *find_obs(const Model *m, const char *name)
{
    for (int i = 0; i < m->nobs; i++)
        if (strcmp(m->obs[i].name, name) == 0)
            return &m->obs[i];
    return NULL;
}

// command for 'thermalise' keyword
static int cmd_thermalise(Sim *sim, int argc, char **argv)
{
    (void)argc;

    // set number of thermalisation trajectories
    if (parse_int(argv[1], &sim->ntherm)) {
        fprintf(stderr, "bad count '%s'\n", argv[1]);
        return 1;
    }

    return 0;
}

// command for 'run' keyword
static int cmd_run(Sim *sim, int argc, char **argv)
{
    (void)argc;

    if (need_model(sim, "run"))
        return 1;
   
    // set number of production trajectories
    int ntraj;
    if (parse_int(argv[1], &ntraj) || ntraj < 1) {
        fprintf(stderr, "bad count '%s'\n", argv[1]);
        return 1;
    }

    // init system state
    if (!sim->st) 
        sim->st = sim->m->init(sim->params);
    
    // allocate memory for observables
    ObsTable tab = obs_alloc(sim->req, sim->nreq, sim->st, ntraj);

    // run simulation
    run_hmc(sim->m, sim->st, sim->ntherm, ntraj, &tab);

    // thermalisation steps 'used up'
    sim->ntherm = 0;

    // print scalar observables to stdout
    obs_report(sim->m, &tab);

    // print requested observables to data file
    if (sim->prefix[0])
        obs_write(&tab, sim->prefix);

    obs_free(&tab);

    return 0;
}

// check if model has been chosen
static int need_model(const Sim *sim, const char *cmd)
{
    if (sim->m)
        return 0;
    fprintf(stderr, "%s: no model chosen yet\n", cmd);
    return 1;
}

// convert string to int
static int parse_int(const char *s, int *out)
{
    char *end;
    long v = strtol(s, &end, 10);
    if (*end != '\0' || v < 0 || v > INT_MAX)
        return 1;
    *out = (int)v;
    return 0;
}

static void sim_free(Sim *sim)
{
    if (sim->st)
        sim->m->free(sim->st);
    free(sim->params);
}
