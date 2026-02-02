#include <stdio.h>
#include "matrix.h"

int main() {
    int shape1[2] = {2, 2};
    int shape2[2] = {2, 2};

    Matrix *a = new_matrix(shape1);
    Matrix *b = new_matrix(shape2);

    a->data[0][0] = 1; a->data[0][1] = 2;
    a->data[1][0] = 3; a->data[1][1] = 4;

    b->data[0][0] = 5; b->data[0][1] = 6;
    b->data[1][0] = 7; b->data[1][1] = 8;

    Matrix *result;

    printf("A + B:\n");
    result = add_matrix(a, b);
    if (result != NULL) {
        for (int i = 0; i < result->shape[0]; i++) {
            for (int j = 0; j < result->shape[1]; j++) {
                printf("%.1f ", result->data[i][j]);
            }
            printf("\n");
        }
        free_matrix(result);
    }

    printf("\nA * B:\n");
    result = mul_matrix(a, b);
    if (result != NULL) {
        for (int i = 0; i < result->shape[0]; i++) {
            for (int j = 0; j < result->shape[1]; j++) {
                printf("%.1f ", result->data[i][j]);
            }
            printf("\n");
        }
        free_matrix(result);
    }

    free_matrix(a);
    free_matrix(b);

    return 0;
}
