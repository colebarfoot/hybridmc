#ifndef OBS_H 
#define OBS_H

typedef struct { 
    const char *name;
    int (*ncols)(const void *state);
    void (*f)(const void *state, double *out);
} ObsDef;

typedef struct {
    const ObsDef *def;
    int every;
} ObsReq;

typedef struct {
    const ObsDef *def;
    int ncols;
    int col0;
    int every;
    int nrows;
} ObsSpec;

typedef struct {
    int nspec;
    ObsSpec *spec;

    int ncols;
    int ntraj;
    char **name;
    double **data;

    double *dh;
    long acc;
} ObsTable;

ObsTable obs_alloc(const ObsReq *req, int ndefs, const void *state, int ntraj);
void obs_free(ObsTable *tab);

void obs_record(ObsTable *run, const void *state, int t);

#endif
