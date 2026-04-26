#include "linalg.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define EPS 1e-18
#define IDX(m, i, j) ((i) * (m)->n + (j))

Matrix matrix_create(size_t n) {
    Matrix m;
    m.n = n;
    m.a = (double *)calloc(n * n, sizeof(double));
    if (!m.a) {
        fprintf(stderr, "Memory allocation error for %zu x %zu matrix\n", n, n);
        exit(EXIT_FAILURE);
    }
    return m;
}

void matrix_free(Matrix *m) {
    if (m && m->a) {
        free(m->a);
        m->a = NULL;
        m->n = 0;
    }
}

Matrix matrix_clone(const Matrix *m) {
    Matrix copy = matrix_create(m->n);
    memcpy(copy.a, m->a, m->n * m->n * sizeof(double));
    return copy;
}

double matrix_get(const Matrix *m, size_t row, size_t col) {
    return m->a[IDX(m, row, col)];
}

void matrix_set(Matrix *m, size_t row, size_t col, double value) {
    m->a[IDX(m, row, col)] = value;
}

static double rnd_uniform(void) {
    return 2.0 * (double)rand() / (double)RAND_MAX - 1.0;
}

void fill_random_matrix(Matrix *m) {
    for (size_t i = 0; i < m->n; ++i) {
        double row_sum = 0.0;
        for (size_t j = 0; j < m->n; ++j) {
            double value = rnd_uniform();
            matrix_set(m, i, j, value);
            row_sum += fabs(value);
        }
        /* Небольшое диагональное преобладание делает случайные тесты устойчивыми
           и помогает LU без перестановок не упасть на нулевом ведущем элементе. */
        matrix_set(m, i, i, matrix_get(m, i, i) + row_sum + 1.0);
    }
}

void fill_random_vector(double *v, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        v[i] = rnd_uniform();
    }
}

void fill_hilbert_matrix(Matrix *m) {
    for (size_t i = 0; i < m->n; ++i) {
        for (size_t j = 0; j < m->n; ++j) {
            matrix_set(m, i, j, 1.0 / (double)(i + j + 1));
        }
    }
}

void matvec(const Matrix *a, const double *x, double *b) {
    for (size_t i = 0; i < a->n; ++i) {
        double sum = 0.0;
        for (size_t j = 0; j < a->n; ++j) sum += matrix_get(a, i, j) * x[j];
        b[i] = sum;
    }
}

static double vector_norm(const double *v, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; ++i) sum += v[i] * v[i];
    return sqrt(sum);
}

double residual_norm(const Matrix *a, const double *x, const double *b) {
    double *ax_minus_b = (double *)malloc(a->n * sizeof(double));
    if (!ax_minus_b) exit(EXIT_FAILURE);
    matvec(a, x, ax_minus_b);
    for (size_t i = 0; i < a->n; ++i) ax_minus_b[i] -= b[i];
    double result = vector_norm(ax_minus_b, a->n);
    free(ax_minus_b);
    return result;
}

double relative_error(const double *x, const double *exact, size_t n) {
    double *diff = (double *)malloc(n * sizeof(double));
    if (!diff) exit(EXIT_FAILURE);
    for (size_t i = 0; i < n; ++i) diff[i] = x[i] - exact[i];
    double denom = vector_norm(exact, n);
    double result = vector_norm(diff, n) / (denom > EPS ? denom : 1.0);
    free(diff);
    return result;
}

int solve_gauss_no_pivot(const Matrix *a, const double *b, double *x) {
    size_t n = a->n;
    Matrix m = matrix_clone(a);
    double *rhs = (double *)malloc(n * sizeof(double));
    if (!rhs) exit(EXIT_FAILURE);
    memcpy(rhs, b, n * sizeof(double));

    for (size_t k = 0; k < n; ++k) {
        double pivot = matrix_get(&m, k, k);
        if (fabs(pivot) < EPS) { matrix_free(&m); free(rhs); return 0; }
        for (size_t i = k + 1; i < n; ++i) {
            double factor = matrix_get(&m, i, k) / pivot;
            matrix_set(&m, i, k, 0.0);
            for (size_t j = k + 1; j < n; ++j) {
                matrix_set(&m, i, j, matrix_get(&m, i, j) - factor * matrix_get(&m, k, j));
            }
            rhs[i] -= factor * rhs[k];
        }
    }

    int ok = backward_substitution(&m, rhs, x);
    matrix_free(&m);
    free(rhs);
    return ok;
}

static void swap_rows(Matrix *m, size_t r1, size_t r2) {
    if (r1 == r2) return;
    for (size_t j = 0; j < m->n; ++j) {
        double tmp = matrix_get(m, r1, j);
        matrix_set(m, r1, j, matrix_get(m, r2, j));
        matrix_set(m, r2, j, tmp);
    }
}

int solve_gauss_pivot(const Matrix *a, const double *b, double *x) {
    size_t n = a->n;
    Matrix m = matrix_clone(a);
    double *rhs = (double *)malloc(n * sizeof(double));
    if (!rhs) exit(EXIT_FAILURE);
    memcpy(rhs, b, n * sizeof(double));

    for (size_t k = 0; k < n; ++k) {
        size_t best = k;
        double best_abs = fabs(matrix_get(&m, k, k));
        for (size_t i = k + 1; i < n; ++i) {
            double current = fabs(matrix_get(&m, i, k));
            if (current > best_abs) { best_abs = current; best = i; }
        }
        if (best_abs < EPS) { matrix_free(&m); free(rhs); return 0; }
        swap_rows(&m, k, best);
        double tmp = rhs[k]; rhs[k] = rhs[best]; rhs[best] = tmp;

        double pivot = matrix_get(&m, k, k);
        for (size_t i = k + 1; i < n; ++i) {
            double factor = matrix_get(&m, i, k) / pivot;
            matrix_set(&m, i, k, 0.0);
            for (size_t j = k + 1; j < n; ++j) {
                matrix_set(&m, i, j, matrix_get(&m, i, j) - factor * matrix_get(&m, k, j));
            }
            rhs[i] -= factor * rhs[k];
        }
    }

    int ok = backward_substitution(&m, rhs, x);
    matrix_free(&m);
    free(rhs);
    return ok;
}

int lu_decompose(const Matrix *a, Matrix *l, Matrix *u) {
    size_t n = a->n;
    for (size_t i = 0; i < n; ++i) matrix_set(l, i, i, 1.0);

    for (size_t k = 0; k < n; ++k) {
        for (size_t j = k; j < n; ++j) {
            double sum = 0.0;
            for (size_t s = 0; s < k; ++s) sum += matrix_get(l, k, s) * matrix_get(u, s, j);
            matrix_set(u, k, j, matrix_get(a, k, j) - sum);
        }
        double pivot = matrix_get(u, k, k);
        if (fabs(pivot) < EPS) return 0;
        for (size_t i = k + 1; i < n; ++i) {
            double sum = 0.0;
            for (size_t s = 0; s < k; ++s) sum += matrix_get(l, i, s) * matrix_get(u, s, k);
            matrix_set(l, i, k, (matrix_get(a, i, k) - sum) / pivot);
        }
    }
    return 1;
}

int forward_substitution(const Matrix *l, const double *b, double *y) {
    size_t n = l->n;
    for (size_t i = 0; i < n; ++i) {
        double sum = b[i];
        for (size_t j = 0; j < i; ++j) sum -= matrix_get(l, i, j) * y[j];
        double diag = matrix_get(l, i, i);
        if (fabs(diag) < EPS) return 0;
        y[i] = sum / diag;
    }
    return 1;
}

int backward_substitution(const Matrix *u, const double *y, double *x) {
    size_t n = u->n;
    for (size_t ii = 0; ii < n; ++ii) {
        size_t i = n - 1 - ii;
        double sum = y[i];
        for (size_t j = i + 1; j < n; ++j) sum -= matrix_get(u, i, j) * x[j];
        double diag = matrix_get(u, i, i);
        if (fabs(diag) < EPS) return 0;
        x[i] = sum / diag;
    }
    return 1;
}

int solve_lu_ready(const Matrix *l, const Matrix *u, const double *b, double *x) {
    double *y = (double *)malloc(l->n * sizeof(double));
    if (!y) exit(EXIT_FAILURE);
    int ok = forward_substitution(l, b, y) && backward_substitution(u, y, x);
    free(y);
    return ok;
}

int solve_lu_full(const Matrix *a, const double *b, double *x) {
    Matrix l = matrix_create(a->n);
    Matrix u = matrix_create(a->n);
    int ok = lu_decompose(a, &l, &u) && solve_lu_ready(&l, &u, b, x);
    matrix_free(&l);
    matrix_free(&u);
    return ok;
}

double now_seconds(void) {
#if defined(CLOCK_MONOTONIC)
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
#else
    return (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}
