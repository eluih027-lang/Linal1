#include "linalg.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void usage(const char *program) {
    printf("Usage: %s [all|single|multi|hilbert]\n", program);
}

int main(int argc, char **argv) {
    srand(42);
    const char *mode = argc > 1 ? argv[1] : "all";

    if (strcmp(mode, "single") == 0) {
        experiment_single_system();
    } else if (strcmp(mode, "multi") == 0) {
        experiment_multiple_rhs();
    } else if (strcmp(mode, "hilbert") == 0) {
        experiment_hilbert();
    } else if (strcmp(mode, "all") == 0) {
        experiment_single_system();
        experiment_multiple_rhs();
        experiment_hilbert();
    } else {
        usage(argv[0]);
        return EXIT_FAILURE;
    }

    printf("\nCSV files are saved in ./csv\n");
    return EXIT_SUCCESS;
}
