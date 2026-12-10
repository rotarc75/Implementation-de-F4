#include "ordres.c"

// Ce fichier contient les opérations sur les monômes,termes et polynômes dont on a besoin dans la suite.



int mdeg(Monomial M){
    int deg = 0;
    for (int k = 0; k < MAX_VARS; k++){
        deg += M.exp[k];
    }
    return deg;
}


// TODO : fonction qui renvoie 1 si M1 divise M2, 0 sinon
int divise(Monomial M1, Monomial M2){
    return 1;
}

Monomial LM(Poly P, int (*cmp)(const Term, const Term)){

    Monomial LM_P;
    for (int k = 0; k < MAX_VARS; k++){
        LM_P.exp[k] = 0;
    }

    for (size_t i = 0; i < P.len; i++){
        if (cmp(P.terms[i], (Term){.coeff=1, .mono=LM_P})){
            LM_P = P.terms[i].mono;
        }
    }
    return LM_P;
}

Term LT(Poly P, int (*cmp)(const Term, const Term)){

    Term LT_P = (Term){.coeff=0, .mono={.exp={0}}};

    for (size_t i = 0; i < P.len; i++){
        if (cmp(P.terms[i], LT_P)){
            LT_P = P.terms[i];
        }
    }
    return LT_P;
}

Monomial ppcm(Monomial M1, Monomial M2){

    Monomial ppcmM;
    for (int k = 0; k < MAX_VARS; k++){
        ppcmM.exp[k] = (M1.exp[k] > M2.exp[k]) ? M1.exp[k] : M2.exp[k];
    }
    return ppcmM;
}

// division de M par T (avec M | LM(T) )
Term divide(Monomial M, Term T){

    Term T_div;
    T_div.coeff = 1/T.coeff; // TODO : Quand on sera dans F_p, il faudra calculer l'inverse de T.coeff dans F_p
    for (int k = 0; k < MAX_VARS; k++){
        T_div.mono.exp[k] = T.mono.exp[k] - M.exp[k];
    }
    return T_div;

}


// Multiplie un polynôme P par un terme T
Poly produit_term_poly(Term M, Poly P){

    Poly P_prod;
    P_prod.len = P.len;
    P_prod.cap = P.cap;
    P_prod.terms = malloc(P.cap * sizeof(Term));

    for (size_t i = 0; i < P.len; i++){
        P_prod.terms[i].coeff = M.coeff * P.terms[i].coeff; // TODO : Quand on sera dans F_p, il faudra faire le produit dans F_p
        for (int k = 0; k < MAX_VARS; k++){
            P_prod.terms[i].mono.exp[k] = M.mono.exp[k] + P.terms[i].mono.exp[k];
        }
    }

    return P_prod;

}



