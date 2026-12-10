#include "structure.h"


// Les fonctions cmp(M1,M2) renverront 1 si M1 > M2, -1 si M1 < M2 0 en cas d'égalité

int cmp_lex(const Monomial M1, Monomial M2){

    for (int k = 0; k < MAX_VARS; k++){
        if ( M1.exp[k] > M2.exp[k]) return 1;
        if ( M1.exp[k] < M2.exp[k]) return -1;
    }

    return 0;
}


// Plus ou moins efficace que de calculer lex en même temps ? plus efficace car si les degres sont diff on fait des calculs en moins et sinon on en fait autant
int cmp_deglex(const Monomial M1, const Monomial M2){

    int deg1 = 0, deg2 = 0;

    for (int k = 0; k < MAX_VARS; k++){

        deg1 += M1.exp[k];
        deg2 += M2.exp[k];

    }

    return deg1 == deg2 ? cmp_lex(M1,M2) : (deg1 > deg2 ? 1 : -1);
}


int cmp_degrevlex(const Monomial M1, const Monomial M2){

    int deg1 = 0, deg2 = 0;

    for (int k = MAX_VARS - 1; k >= 0; k--){
        deg1 += M1.exp[k];
        deg2 += M2.exp[k];
    }

    if (deg1 != deg2) { return deg1 > deg2 ? 1 : -1; }

    for (int k = MAX_VARS -1; k >= 0; k--){

        if (M1.exp[k] < M2.exp[k]) return 1;
        if (M1.exp[k] > M2.exp[k]) return -1;

    }

    return 0;
}
