#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "matrix.h"


void test1() {
    printf("2量子ビットの場合\n");
    // setting params
    int n = 2;
    int N = pow(2, n);
    int target_state = 3;
    // define gate
    int n_size[2] = {n, n};
    Matrix *I = new_matrix(n_size);
    Matrix *H = hadamard_matrix(1);
    Matrix *Z = new_matrix(n_size);

    // オラクルマーク
    Matrix *Uf = identity_matrix(N);
    Uf->data[target_state][target_state] = -1;

    // 拡散演算子(Us?)
    Matrix *H_2 = kronecker_product(H, H);
    int N_size[2] = {N, N};
    Matrix *M = new_matrix((int []){N, N});
    for(int i=0; i < N; i++) {
        for(int j = 0; j < N; j++) {
            if(i == j) {
                if(i ==0)
                    M->data[i][j] = 1;
                else
                    M->data[i][j] = -1;
            } else {
                M->data[i][j] = 0;
            }
        }
    }
    Matrix *Us = mul_matrix(mul_matrix(H_2, M), H_2);
    Matrix *one_zeros_array = new_matrix((int[]){4, 1});
    one_zeros_array->data[0][0] = 1;
    Matrix *state = mul_matrix(H_2,one_zeros_array);
    printf("初期状態\n");
    print_matrix(state);
    //オラクル適用
    state = mul_matrix(Uf, state);
    printf("オラクル適応後\n");
    print_matrix(state);
    // 拡散演算子適用
    state = mul_matrix(Us, state);
    printf("拡散演算子適用後\n");
    print_matrix(state);

    // 観測することで決定する
    Matrix *prob = new_matrix((int[]){1,4});
    for(int i=0; i < 4; i++) {
        prob->data[0][i] = pow(transpose(state)->data[0][i], 2);
    }
    printf("各状態の確率\n");
    print_matrix(prob);
    printf("測定結果最大確率のindex\n");
    int max = prob->data[0][0];
    int max_index = 0;
    for(int i = 0; i < 4; i++) {
        if (prob->data[0][i] > max) {
            max = prob->data[0][i];
            max_index = i;
        }
    }
    printf("max(should be 3(|11>)): %d\n", max_index);
}

// define gate and op


void normal() {
    // setting params
    int n = 10;
    int N = pow(2, n);
    int target_state = 777; //10ビットだから0~1023

    // オラクルの実装
    Matrix *Uf = identity_matrix(N);
    Uf->data[target_state][target_state] = -1;

    // 拡散演算子
    Matrix *s = new_matrix((int[]){N, 1});
    for(int i = 0; i < N; i++) {
        s->data[i][0] = 1.0 / sqrt((double)N);
    }
    Matrix *P = outer_product(s, s);
    Matrix *twoP = scalar_mul(2.0, P);
    Matrix *Us = sub_matrix(twoP, identity_matrix(N));
    free_matrix(s); free_matrix(P); free_matrix(twoP);

    Matrix *state = new_matrix((int[]){N, 1});
    for(int i=0;i<N;i++)
        state->data[i][0] = 1.0 / sqrt((double)N);
    int iter = (M_PI / 4) * sqrt(N);
    printf("量子ビット数: %d, 状態数: %d\n", n, N);
    printf("ターゲット: %d\n", target_state);
    printf("計算された反復回数: %d\n", iter);

    // main loop for calc
    for(int i=0; i < iter; i++) {
        Matrix *tmp;
        tmp = mul_matrix(Uf, state);
        free_matrix(state);
        state = tmp;

        tmp = mul_matrix(Us, state);
        free_matrix(state);
        state = tmp;

        if((i+1) % 5 == 0 || i == 0) {
            double amp = state->data[target_state][0];
            printf("Iter: %d, ターゲットの確率 = %f\n", i+1, amp * amp);
        }
    }

    // 結果の確認
    Matrix *prob = new_matrix((int[]){1, N});
    for(int i=0; i < N; i++)
        prob->data[0][i] = pow(state->data[i][0], 2);
    double max = prob->data[0][0];
    int max_index = 0;
    for(int i = 0; i < N; i++) {
        if (prob->data[0][i] > max) {
            max = prob->data[0][i];
            max_index = i;
        }
    }
    printf("最終的な測定結果: %d>\n", max_index);
    printf("一致してるか?: %s\n", max_index == target_state ? "True" : "False");
    printf("ターゲット確率: %f\n", prob->data[0][target_state]);
    printf("もっとも高い確率(max_index): %f\n",prob->data[0][max_index]);
}

int main() {
    normal();
    return 0;
}
