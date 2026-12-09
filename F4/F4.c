#include "structure.h"

int cmp_lex(const Term T1, const Term T2){

    for (int k = 0; k < MAX_VARS; k++){
        if (T1.mono.exp[k] > T2.mono.exp[k]){ return 1;}
        else if  (T1.mono.exp[k] < T2.mono.exp[k]) { return 0;}
    }
    return T1.coeff > T2.coeff;
}

// Fonction qui renvoie 1 si T1 > T2 selon l'ordre deglex, 0 sinon
int cmp_deglex(const Term T1, const Term T2){

    int deg1 = 0, deg2 = 0;
    int cmp_lex = 0;

    for (int k = 0; k < MAX_VARS; k++){
        deg1 += T1.mono.exp[k];
        deg2 += T2.mono.exp[k];

        if (cmp_lex == 0 && T1.mono.exp[k] > T2.mono.exp[k]){ cmp_lex = 1;}
        else if  (cmp_lex == 0 && T1.mono.exp[k] < T2.mono.exp[k]) { cmp_lex = -1;}
    }

    if (deg1 != deg2) { return deg1 > deg2; }
    return (cmp_lex == 0) ? T1.coeff > T2.coeff : (cmp_lex > 0 ? 1 : 0);
}


// Fonction qui renvoie 1 si T1 > T2 selon l'ordre degrevlex, 0 sinon
int cmp_degrevlex(const Term T1, const Term T2){

    int deg1 = 0, deg2 = 0;
    int cmp_revlex = 0;

    for (int k = MAX_VARS - 1; k >= 0; k--){
        deg1 += T1.mono.exp[k];
        deg2 += T2.mono.exp[k];

        // On compare les exposant de X_i
        if (cmp_revlex == 0 && T1.mono.exp[k] > T2.mono.exp[k]){ cmp_revlex = -1;}
        else if  (cmp_revlex == 0 && T1.mono.exp[k] < T2.mono.exp[k]) { cmp_revlex = 1;}
    }

    if (deg1 != deg2) { return deg1 > deg2; }
    return (cmp_revlex == 0) ? T1.coeff > T2.coeff : (cmp_revlex > 0 ? 1 : 0);
}
