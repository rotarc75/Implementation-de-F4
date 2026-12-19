#include <stdio.h>
#include <stdlib.h>

#include "poly.h"
#include "structure.h"

// Ce fichier contient les opérations sur les monômes,termes et polynômes dont on a besoin dans la suite.

// ATTENTION !! HYPOTHESE : Les polynômes sont donnés dans l'ordre décroissant et non nuls.
// On effectuera un premier traitement des polynômes au moment où les recoit.

int mdeg(Monomial M){
    int deg = 0;
    for (int k = 0; k < MAX_VARS; k++){
        deg += M.exp[k];
    }
    return deg;
}


Monomial LM(Poly P) { return P.terms[0].mono; }


int sont_egaux(Monomial M1, Monomial M2){

    for (size_t k = 0; k < MAX_VARS; k++)
        if (M1.exp[k] != M2.exp[k]) return 0;
    return 1;

}


Term LT(Poly P) { return P.terms[0]; }


Monomial ppcm(Monomial M1, Monomial M2){

    Monomial ppcmM;
    for (int k = 0; k < MAX_VARS; k++){
        ppcmM.exp[k] = (M1.exp[k] > M2.exp[k]) ? M1.exp[k] : M2.exp[k];
    }
    return ppcmM;
}


// fonction qui renvoie 1 si M1 divise M2, 0 sinon
int divise(Monomial M1, Monomial M2){

    for (int k = 0; k < MAX_VARS; k++){
        if (M1.exp[k] > M2.exp[k]) return 0;
    }

    return 1;
}


// division de M par T (ON NE VERIFIE PAS QUE T divise M)
Term divide(Monomial M, Term T){

    Term quo;
    quo.coeff = 1/T.coeff; // A terme on travaillera dans F_p donc on voudra inverser T.coeff mod p

    for (int k = 0; k < MAX_VARS; k++){
        quo.mono.exp[k] = M.exp[k] - T.mono.exp[k];
    }

    return quo;
}

// division de M1 par M2 (ON NE VERIFIE PAS QUE M2 divise M1)
Monomial divideMonomes(Monomial M1, Monomial M2){

    Monomial quo;

    for (int k = 0; k < MAX_VARS; k++){
        quo.exp[k] = M1.exp[k] - M2.exp[k];
    }

    return quo;
}


Term produit_terms(Term T1, Term T2){

    Term prod;
    prod.coeff = T1.coeff * T2.coeff;
    for (int k = 0; k < MAX_VARS; k++)
        prod.mono.exp[k] = T1.mono.exp[k] + T2.mono.exp[k];

    return prod;
}

Monomial produit_monomes(Monomial M1, Monomial M2){

    Monomial prod;
    for (int k = 0; k < MAX_VARS; k++)
        prod.exp[k] = M1.exp[k] + M2.exp[k];

    return prod;
}

// Multiplie un polynôme P par un terme T
Poly produit_term_poly(Term T, Poly P){

    Poly prod;
    prod.len = P.len;

    prod.terms = malloc(prod.len * sizeof(Term));

    if (prod.terms == NULL && prod.len != 0) {
        fprintf(stderr,"Erreur d'allocation : produit terme polynôme.");
        exit(EXIT_FAILURE);
    }

    for (size_t k = 0; k < P.len; k++)
        prod.terms[k] = produit_terms(T,P.terms[k]);

    return prod;
}

// Multiplie un polynôme P par un monôme M
Poly produit_monome_poly(Monomial M, Poly P){

    Poly prod;
    prod.len = P.len;

    prod.terms = malloc(prod.len * sizeof(Term));

    if (prod.terms == NULL && prod.len != 0) {
        fprintf(stderr,"Erreur d'allocation : produit terme polynôme.");
        exit(EXIT_FAILURE);
    }

    for (size_t k = 0; k < P.len; k++)
        prod.terms[k] = (Term){.coeff = P.terms[k].coeff, .mono = produit_monomes(M,P.terms[k].mono)};

    return prod;
}

