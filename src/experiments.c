#include "linalg.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void ensure_csv_dir(void) {
#if defined(_WIN32)
    system("if not exist csv mkdir csv");
#else
    system("mkdir -p csv");
#endif
}

static void checked_solve(int ok, const char *name) {
    if (!ok) fprintf(stderr, "Warning: method failed: %s\n", name);
}

void experiment_single_system(void) {
    ensure_csv_dir();
    const size_t sizes[] = {100, 200, 500, 1000};
    FILE *f = fopen("csv/results1.csv", "w");
    if (!f) { perror("csv/results1.csv"); return; }
    fprintf(f, "n,gauss_no_pivot_s,gauss_pivot_s,lu_decompose_s,lu_solve_s,lu_total_s,residual_no_pivot,residual_pivot,residual_lu\n");

    printf("\nExperiment 1: one system\n");
    printf("n, gauss_no_pivot, gauss_pivot, lu_decompose, lu_solve, lu_total\n");

    for (size_t t = 0; t < sizeof(sizes) / sizeof(sizes[0]); ++t) {
        size_t n = sizes[t];
        Matrix a = matrix_create(n);
        double *b = malloc(n * sizeof(double));
        double *x1 = calloc(n, sizeof(double));
        double *x2 = calloc(n, sizeof(double));
        double *x3 = calloc(n, sizeof(double));
        if (!b || !x1 || !x2 || !x3) exit(EXIT_FAILURE);
        fill_random_matrix(&a);
        fill_random_vector(b, n);

        double t0 = now_seconds();
        checked_solve(solve_gauss_no_pivot(&a, b, x1), "gauss_no_pivot");
        double gauss_no = now_seconds() - t0;

        t0 = now_seconds();
        checked_solve(solve_gauss_pivot(&a, b, x2), "gauss_pivot");
        double gauss_p = now_seconds() - t0;

        Matrix l = matrix_create(n), u = matrix_create(n);
        t0 = now_seconds();
        checked_solve(lu_decompose(&a, &l, &u), "lu_decompose");
        double lu_dec = now_seconds() - t0;
        t0 = now_seconds();
        checked_solve(solve_lu_ready(&l, &u, b, x3), "lu_solve");
        double lu_sol = now_seconds() - t0;
        double lu_total = lu_dec + lu_sol;

        double r1 = residual_norm(&a, x1, b);
        double r2 = residual_norm(&a, x2, b);
        double r3 = residual_norm(&a, x3, b);

        printf("%zu, %.6f, %.6f, %.6f, %.6f, %.6f\n", n, gauss_no, gauss_p, lu_dec, lu_sol, lu_total);
        fprintf(f, "%zu,%.9f,%.9f,%.9f,%.9f,%.9f,%.12e,%.12e,%.12e\n", n, gauss_no, gauss_p, lu_dec, lu_sol, lu_total, r1, r2, r3);

        matrix_free(&l); matrix_free(&u); matrix_free(&a);
        free(b); free(x1); free(x2); free(x3);
    }
    fclose(f);
}

void experiment_multiple_rhs(void) {
    ensure_csv_dir();
    const size_t n = 500;
    const size_t ks[] = {1, 10, 100};
    FILE *f = fopen("csv/results2.csv", "w");
    if (!f) { perror("csv/results2.csv"); return; }
    fprintf(f, "n,k,gauss_pivot_total_s,lu_decompose_s,lu_substitutions_s,lu_total_s\n");

    Matrix a = matrix_create(n);
    fill_random_matrix(&a);
    printf("\nExperiment 2: multiple right-hand sides, n=%zu\n", n);
    printf("k, gauss_pivot_total, lu_decompose, lu_substitutions, lu_total\n");

    for (size_t idx = 0; idx < sizeof(ks) / sizeof(ks[0]); ++idx) {
        size_t k = ks[idx];
        double **rhs = malloc(k * sizeof(double *));
        double *x = calloc(n, sizeof(double));
        if (!rhs || !x) exit(EXIT_FAILURE);
        for (size_t i = 0; i < k; ++i) {
            rhs[i] = malloc(n * sizeof(double));
            if (!rhs[i]) exit(EXIT_FAILURE);
            fill_random_vector(rhs[i], n);
        }

        double t0 = now_seconds();
        for (size_t i = 0; i < k; ++i) checked_solve(solve_gauss_pivot(&a, rhs[i], x), "gauss_pivot");
        double gauss_total = now_seconds() - t0;

        Matrix l = matrix_create(n), u = matrix_create(n);
        t0 = now_seconds();
        checked_solve(lu_decompose(&a, &l, &u), "lu_decompose");
        double lu_dec = now_seconds() - t0;
        t0 = now_seconds();
        for (size_t i = 0; i < k; ++i) checked_solve(solve_lu_ready(&l, &u, rhs[i], x), "lu_solve");
        double lu_subs = now_seconds() - t0;

        printf("%zu, %.6f, %.6f, %.6f, %.6f\n", k, gauss_total, lu_dec, lu_subs, lu_dec + lu_subs);
        fprintf(f, "%zu,%zu,%.9f,%.9f,%.9f,%.9f\n", n, k, gauss_total, lu_dec, lu_subs, lu_dec + lu_subs);

        matrix_free(&l); matrix_free(&u);
        for (size_t i = 0; i < k; ++i) free(rhs[i]);
        free(rhs); free(x);
    }
    matrix_free(&a);
    fclose(f);
}

void experiment_hilbert(void) {
    ensure_csv_dir();
    const size_t sizes[] = {5, 10, 15};
    FILE *f = fopen("csv/results3.csv", "w");
    if (!f) { perror("csv/results3.csv"); return; }
    fprintf(f, "n,method,relative_error,residual\n");

    printf("\nExperiment 3: Hilbert matrices\n");
    printf("n, method, relative_error, residual\n");

    for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); ++s) {
        size_t n = sizes[s];
        Matrix h = matrix_create(n);
        fill_hilbert_matrix(&h);
        double *exact = malloc(n * sizeof(double));
        double *b = malloc(n * sizeof(double));
        double *x = calloc(n, sizeof(double));
        if (!exact || !b || !x) exit(EXIT_FAILURE);
        for (size_t i = 0; i < n; ++i) exact[i] = 1.0;
        matvec(&h, exact, b);

        memset(x, 0, n * sizeof(double));
        checked_solve(solve_gauss_no_pivot(&h, b, x), "gauss_no_pivot");
        double err = relative_error(x, exact, n);
        double res = residual_norm(&h, x, b);
        printf("%zu, gauss_no_pivot, %.12e, %.12e\n", n, err, res);
        fprintf(f, "%zu,gauss_no_pivot,%.12e,%.12e\n", n, err, res);

        memset(x, 0, n * sizeof(double));
        checked_solve(solve_gauss_pivot(&h, b, x), "gauss_pivot");
        err = relative_error(x, exact, n);
        res = residual_norm(&h, x, b);
        printf("%zu, gauss_pivot, %.12e, %.12e\n", n, err, res);
        fprintf(f, "%zu,gauss_pivot,%.12e,%.12e\n", n, err, res);

        memset(x, 0, n * sizeof(double));
        checked_solve(solve_lu_full(&h, b, x), "lu");
        err = relative_error(x, exact, n);
        res = residual_norm(&h, x, b);
        printf("%zu, lu, %.12e, %.12e\n", n, err, res);
        fprintf(f, "%zu,lu,%.12e,%.12e\n", n, err, res);

        matrix_free(&h); free(exact); free(b); free(x);
    }
    fclose(f);
}
