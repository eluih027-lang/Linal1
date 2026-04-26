#ifndef LINALG_H
#define LINALG_H

#include <stddef.h>

typedef struct {
    size_t n;
    double *a;
} Matrix;

typedef struct {
    double gauss_no_pivot;
    double gauss_pivot;
    double lu_total;
    double lu_decompose;
    double lu_solve;
    double residual_no_pivot;
    double residual_pivot;
    double residual_lu;
} SingleResult;

Matrix matrix_create(size_t n);
void matrix_free(Matrix *m);
Matrix matrix_clone(const Matrix *m);
double matrix_get(const Matrix *m, size_t row, size_t col);
void matrix_set(Matrix *m, size_t row, size_t col, double value);

void fill_random_matrix(Matrix *m);
void fill_random_vector(double *v, size_t n);
void fill_hilbert_matrix(Matrix *m);
void matvec(const Matrix *a, const double *x, double *b);

double residual_norm(const Matrix *a, const double *x, const double *b);
double relative_error(const double *x, const double *exact, size_t n);

int solve_gauss_no_pivot(const Matrix *a, const double *b, double *x);
int solve_gauss_pivot(const Matrix *a, const double *b, double *x);
int lu_decompose(const Matrix *a, Matrix *l, Matrix *u);
int forward_substitution(const Matrix *l, const double *b, double *y);
int backward_substitution(const Matrix *u, const double *y, double *x);
int solve_lu_ready(const Matrix *l, const Matrix *u, const double *b, double *x);
int solve_lu_full(const Matrix *a, const double *b, double *x);

double now_seconds(void);

void experiment_single_system(void);
void experiment_multiple_rhs(void);
void experiment_hilbert(void);

#endif
