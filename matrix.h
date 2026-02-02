#ifndef MATRIX_H
#define MATRIX_H

struct Matrix {
    double **data;
    int shape[2];
};
typedef struct Matrix Matrix;

Matrix *new_matrix(int shape[2]);
Matrix *identity_matrix(int n);
void free_matrix(Matrix *m);

Matrix *add_matrix(Matrix *a, Matrix *b);
Matrix *sub_matrix(Matrix *a, Matrix *b);
Matrix *mul_matrix(Matrix *a, Matrix *b);
Matrix *hadamard_product(Matrix *a, Matrix *b);
Matrix *hadamard_matrix(int n);
Matrix *kronecker_product(Matrix *a, Matrix *b);
void print_matrix(Matrix *m);
Matrix *transpose(Matrix *m);
Matrix *outer_product(Matrix *a, Matrix *b);
Matrix *scalar_mul(double scalar, Matrix *m);

#endif
