/**
 * Author: Cole Barfoot
 * Date: 02-10-2026
 *
 * Description:
 *   Entry point. 
 *
 *   Takes the path to an input file, and passes it to config_run(), 
 *   which reads the file and runs the simulation it describes. 
 *
 *   Returns nonzero if the input file has an error.
 *
 *   usage: ./hmc input-file
 **/

#include "config.h"
#include <stdio.h>

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s cfg-file\n", argv[0]);
        return 1;
    }

    const char *path = argv[1];
    return config_run(path);
}

