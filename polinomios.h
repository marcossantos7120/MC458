#include <stdint.h>
#include <stdlib.h>
#include <stdbool.h>

uint32_t *cria_pol(uint32_t grau, const uint32_t *coef){
    uint32_t *polinomio = (uint32_t *)calloc(grau + 1, sizeof(uint32_t));
    for (uint32_t i = 0; i <= grau; i++){
        polinomio[i] = coef[i];
    }
    return polinomio;
}

uint32_t *multiplica_ingenua(uint32_t grau, const uint32_t *coef1, const uint32_t *coef2){
    uint32_t *ans = calloc(2*grau + 1, sizeof(uint32_t));
    for (uint32_t i = 0; i <= grau; i++)
        for (uint32_t j = 0; j <= grau; j++)
            ans[i+j] += coef1[i] * coef2[j];
    return ans;
}

uint32_t *multiplica_polinomio(uint32_t grau, const uint32_t *coef1, const uint32_t *coef2){

    // Caso base: grau <= 15 usa multiplicação ingênua
    if (grau <= 15){
        return multiplica_ingenua(grau, coef1, coef2);
    }

    uint32_t n  = grau + 1; // tam dos polinomios de entrada
    uint32_t m  = n / 2; // tam parte baixa
    uint32_t m1 = n - m; // tam parte alta

    // A0 = coef1[0...m-1], A1 = coef1[m...n-1]
    // B0 = coef2[0...m-1], B1 = coef2[m...n-1]

    uint32_t *A0 = cria_pol(m  - 1, coef1);
    uint32_t *B0 = cria_pol(m  - 1, coef2);
    uint32_t *A1 = cria_pol(m1 - 1, coef1 + m);
    uint32_t *B1 = cria_pol(m1 - 1, coef2 + m);

    // C0 = A0*B0, C1 = A1*B1
    uint32_t *C0 = multiplica_polinomio(m  - 1, A0, B0);
    uint32_t *C1 = multiplica_polinomio(m1 - 1, A1, B1);

    uint32_t *S1 = calloc(m1, sizeof(uint32_t));
    uint32_t *S2 = calloc(m1, sizeof(uint32_t));


    // S1 = A0 + A1, S2 = B0 + B1
    for (uint32_t i = 0; i < m;  i++) { 
        S1[i] = A0[i] + A1[i]; 
        S2[i] = B0[i] + B1[i]; 
    }


    for (uint32_t i = m; i < m1; i++) { 
        S1[i] = A1[i];         
        S2[i] = B1[i]; 
    }

    uint32_t *C2 = multiplica_polinomio(m1 - 1, S1, S2);
    // C2 = (A0 + A1) * (B0 + B1)

    uint32_t tam_k = 2 * m1 - 1;
    int64_t *K = calloc(tam_k, sizeof(int64_t));
    for (uint32_t i = 0; i < tam_k;     i++) K[i]  = (int64_t)C2[i];
    for (uint32_t i = 0; i < 2*m  - 1; i++) K[i] -= (int64_t)C0[i];
    for (uint32_t i = 0; i < 2*m1 - 1; i++) K[i] -= (int64_t)C1[i];
    free(C2);

    uint32_t *ans = calloc(2 * grau + 1, sizeof(uint32_t));
    for (uint32_t i = 0; i < 2*m  - 1; i++) ans[i]       += C0[i];
    for (uint32_t i = 0; i < tam_k;     i++) ans[i + m]   += (uint32_t)K[i];
    for (uint32_t i = 0; i < 2*m1 - 1; i++) ans[i + n] += C1[i];

    free(A0); free(B0); free(A1); free(B1);
    free(C0); free(C1); free(S1); free(S2); free(K);
    return ans;
}

int32_t avalia_polinomio(int32_t x, uint32_t grau, const uint32_t *coef)
{
    int64_t ans = 0;
    int64_t pot = 1;
    for (int32_t i = grau; i >= 0; i--){
        ans += (int64_t)coef[i] * pot;
        pot *= x;
    }
    return (int32_t)ans;
}

uint32_t *divide_por_binomio(uint32_t grau, uint32_t *coef, int32_t raiz)
{
    uint32_t *resultado = (uint32_t *)calloc(grau, sizeof(uint32_t));
    resultado[0] = coef[0];
    for(uint32_t i = 1; i < grau; i++)
    {
        resultado[i] = coef[i] + raiz * resultado[i - 1];
    }
    return resultado;
}

uint32_t *decodifica_mensagem(uint32_t grau, uint32_t *coef, uint32_t n_raizes, int32_t *raizes)
{
    uint32_t *coeficientes = (uint32_t *)calloc(grau + 1, sizeof(uint32_t));
    for (uint32_t i = 0; i <= grau; i++)
        coeficientes[i] = coef[i];
    for (uint32_t i = 0; i < n_raizes; i++)
    {
        uint32_t *temp = coeficientes;
        coeficientes = divide_por_binomio(grau - i, temp, raizes[i]);
        free(temp);
    }
    return coeficientes;
}

_Bool verifica_erros(uint32_t grau, const uint32_t *coef, uint32_t n_raizes, const int32_t *raizes)
{
    for (uint32_t i = 0; i < n_raizes; i++)
        if (avalia_polinomio(raizes[i], grau, coef) != 0) return 1;
    return 0;
}

void adiciona_ruido(uint32_t grau, uint32_t *coef, uint32_t m)
{
    for (uint32_t i = 0; i < m; i++)
    {
        uint32_t indice = rand() % (grau + 1);
        uint32_t ruido = (rand() % 10) + 1;
        coef[indice] += ruido;
    }
}