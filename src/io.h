#ifndef IO_H
#define IO_H

#include "obs.h"
#include "models.h"

void obs_write(const ObsTable *run, const char *prefix);
void obs_report(const Model *m, const ObsTable *run);

#endif
