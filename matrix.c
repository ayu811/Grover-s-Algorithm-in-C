#include "matrix.h"
#include <stdlib.h>
#include <stdio.h>

Matrix *new_matrix(int shape[2]) {
    Matrix *new = calloc(1, sizeof(Matrix));
    new->shape[0] = shape[0];
    new->shape[1] = shape[1];
    new->data = calloc(shape[0], sizeof(double*));
    for(int i=0; i < shape[0]; i++) {
        new->data[i] = calloc(shape[1], sizeof(double));
    }
    return new;
}

Matrix *identity_matrix(int n) {
    int shape[2] = {n, n};
    Matrix *m = new_matrix(shape);
    for (int i = 0; i < n; i++) {
        m->data[i][i] = 1.0;
    }
    return m;
}

void free_matrix(Matrix *m) {
    for (int i = 0; i < m->shape[0]; i++) {
        free(m->data[i]);
    }
    free(m->data);
    free(m);
}

Matrix *add_matrix(Matrix *a, Matrix *b) {
    if (a->shape[0] != b->shape[0] || a->shape[1] != b->shape[1]) {
        fprintf(stderr, "Error: add_matrix size mismatch (%dx%d) + (%dx%d)\n",
                a->shape[0], a->shape[1], b->shape[0], b->shape[1]);
        exit(1);
    }
    int shape[2] = {a->shape[0], a->shape[1]};
    Matrix *result = new_matrix(shape);
    for (int i = 0; i < a->shape[0]; i++) {
        for (int j = 0; j < a->shape[1]; j++) {
            result->data[i][j] = a->data[i][j] + b->data[i][j];
        }
    }
    return result;
}

Matrix *sub_matrix(Matrix *a, Matrix *b) {
    if (a->shape[0] != b->shape[0] || a->shape[1] != b->shape[1]) {
        fprintf(stderr, "Error: sub_matrix size mismatch (%dx%d) - (%dx%d)\n",
                a->shape[0], a->shape[1], b->shape[0], b->shape[1]);
        exit(1);
    }
    int shape[2] = {a->shape[0], a->shape[1]};
    Matrix *result = new_matrix(shape);
    for (int i = 0; i < a->shape[0]; i++) {
        for (int j = 0; j < a->shape[1]; j++) {
            result->data[i][j] = a->data[i][j] - b->data[i][j];
        }
    }
    return result;
}

Matrix *mul_matrix(Matrix *a, Matrix *b) {
    if (a->shape[1] != b->shape[0]) {
        fprintf(stderr, "Error: mul_matrix size mismatch (%dx%d) * (%dx%d)\n",
                a->shape[0], a->shape[1], b->shape[0], b->shape[1]);
        exit(1);
    }
    int shape[2] = {a->shape[0], b->shape[1]};
    Matrix *result = new_matrix(shape);
    for (int i = 0; i < a->shape[0]; i++) {
        for (int j = 0; j < b->shape[1]; j++) {
            for (int k = 0; k < a->shape[1]; k++) {
                result->data[i][j] += a->data[i][k] * b->data[k][j];
            }
        }
    }
    return result;
}

Matrix *hadamard_product(Matrix *a, Matrix *b) {
    if (a->shape[0] != b->shape[0] || a->shape[1] != b->shape[1]) {
        fprintf(stderr, "Error: hadamard_product size mismatch (%dx%d) o (%dx%d)\n",
                a->shape[0], a->shape[1], b->shape[0], b->shape[1]);
        exit(1);
    }
    int shape[2] = {a->shape[0], a->shape[1]};
    Matrix *result = new_matrix(shape);
    for (int i = 0; i < a->shape[0]; i++) {
        for (int j = 0; j < a->shape[1]; j++) {
            result->data[i][j] = a->data[i][j] * b->data[i][j];
        }
    }
    return result;
}

Matrix *hadamard_matrix(int n) {
    int size = 1;  // 2^n
    for (int i = 0; i < n; i++) {
        size *= 2;
    }
    int shape[2] = {size, size};
    Matrix *h = new_matrix(shape);

    // H_n: 2^n × 2^n のアダマール行列
    double sqrt2 = 1.4142135623730950488;
    for (int i = 0; i < size; i++) {
        for (int j = 0; j < size; j++) {
            int sign = 1;
            // ビットごとの積のパリティで符号を決定
            int count = 0;
            for (int k = 0; k < n; k++) {
                if (((i >> k) & 1) && ((j >> k) & 1)) {
                    count++;
                }
            }
            if (count % 2 == 1) {
                sign = -1;
            }
            h->data[i][j] = sign / sqrt2;
        }
    }
    return h;
}

Matrix *kronecker_product(Matrix *a, Matrix *b) {
    int rows_a = a->shape[0];
    int cols_a = a->shape[1];
    int rows_b = b->shape[0];
    int cols_b = b->shape[1];

    int result_shape[2] = {rows_a * rows_b, cols_a * cols_b};
    Matrix *result = new_matrix(result_shape);

    for (int i = 0; i < rows_a; i++) {
        for (int j = 0; j < cols_a; j++) {
            for (int k = 0; k < rows_b; k++) {
                for (int l = 0; l < cols_b; l++) {
                    result->data[i * rows_b + k][j * cols_b + l] =
                        a->data[i][j] * b->data[k][l];
                }
            }
        }
    }
    return result;
}

void print_matrix(Matrix *m) {
    for (int i = 0; i < m->shape[0]; i++) {
        for (int j = 0; j < m->shape[1]; j++) {
            printf("%6.3f ", m->data[i][j]);
        }
        printf("\n");
    }
}

Matrix *transpose(Matrix *m) {
    int shape[2] = {m->shape[1], m->shape[0]};
    Matrix *result = new_matrix(shape);
    for (int i = 0; i < m->shape[0]; i++) {
        for (int j = 0; j < m->shape[1]; j++) {
            result->data[j][i] = m->data[i][j];
        }
    }
    return result;
}

Matrix *outer_product(Matrix *a, Matrix *b) {
    int rows_a = a->shape[0];
    int rows_b = b->shape[0];

    int result_shape[2] = {rows_a, rows_b};
    Matrix *result = new_matrix(result_shape);

    for (int i = 0; i < rows_a; i++) {
        for (int j = 0; j < rows_b; j++) {
            result->data[i][j] = a->data[i][0] * b->data[j][0];
        }
    }
    return result;
}

Matrix *scalar_mul(double scalar, Matrix *m) {
    int shape[2] = {m->shape[0], m->shape[1]};
    Matrix *result = new_matrix(shape);
    for (int i = 0; i < m->shape[0]; i++) {
        for (int j = 0; j < m->shape[1]; j++) {
            result->data[i][j] = scalar * m->data[i][j];
        }
    }
    return result;
}
