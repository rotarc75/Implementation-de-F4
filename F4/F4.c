#include "poly.c"

/* A IMPLEMENTER :


    Contexte : I = <g_1,...,g_m> un idéal de k[x_1,...,x_n]
        On pose G = {g_1,...,g_m}

    Etape de l'algorithme.


    1) Pré-traitement des polynômes :
        - Choix des paires à traiter
        - Calcul des demi S-polynômes
        - Calcul de la matrice de Macaulay

    2) Pivot de Gauss (réduction de la matrice de Macaulay)

    3) Determiner les polynômes à ajouter à G.

    Répéter tant qu'on ajouter des polynômes à G.

*/


// Pré-traitement des polynômes :


// Ce type a pour but de stocker toutes les infos dont on aura besoin pour la construction de la matrice de Macaulay
typedef struct ContexteMacaulay {
    int cardG;
    Poly *G; // ensemble des polynômes de départ
    Monomial *ppcmLMpaires; // dans l'ordre (0,1), (0,2), ..., (0,m-1), (1,2), ..., (m-2,m-1) de longueur cardG*(cardG-1)/2
    int nb_paires_min; // nombre de paires dont le mdeg(LM) est minimal
    Paire *PairesMin; // l'ensemble des paires choisies pour la suite
    Poly *demiSPols; // de cardinal 2*nb_paires_min
    Monomial *monomesMacaulay; // l'ensemble des monômes apparaissant dans les termes des S-polynômes de toutes les paires
} ContexteMacaulay;

ContexteMacaulay contexte = {
    .cardG = 0,
    .G = NULL,
    .ppcmLMpaires = NULL,
    .nb_paires_min = 0,
    .PairesMin = NULL,
    .demiSPols = NULL,
    .monomesMacaulay = NULL
};

void choix_paires(Poly *G);
void nouveaux_poly();
matrix *matrice_macaulay(Poly *G);



// Calculer les ppcm de chaque paire
void calcul_des_ppcm(int (*cmp)(const Term, const Term)){

    int k = 0;

    for (int i = 0; i < contexte.cardG ; i++){
        for (int j = 0; j < contexte.cardG ; j++){

            if (i != j) {
                contexte.ppcmLMpaires[k] = ppcm(LM(contexte.G[i], cmp), LM(contexte.G[j], cmp));
            }
            k++;
        }
    }
}


// On prend les paires telles que mdeg(LM) est minimal et on les stockes dans contexte.Paires
void choix_paire(){

    int L = contexte.cardG * (contexte.cardG - 1) / 2; // nombre de paires distinctes (i,j) avec i < j

    int min_mdeg = -1;
    int nb_paires_min = 0;

    // On calcul le mdeg minimum
    for (int k = 0; k < L; k++){
        if ( mdeg(contexte.ppcmLMpaires[k]) < min_mdeg){
            min_mdeg = mdeg(contexte.ppcmLMpaires[k]);
            nb_paires_min ++;
        }

    }

    contexte.nb_paires_min = nb_paires_min;

    // On garde toutes les paires dont le mdeg est minimal
    for (int k = 0; k < L; k++){
        if ( mdeg(contexte.ppcmLMpaires[k]) == min_mdeg){

            // Calcul de la paire (i,j) à partie de k (Théorème de Reczulski)
            int i =  k / contexte.cardG;
            int j = k - i*contexte.cardG + (i*(i+1))/2;

            contexte.PairesMin[k] = (Paire){.i = i, .j = j};
        }
    }
}


// Calculer les deux parties du S-polynôme de chaque paire
void nouveaux_poly(int (*cmp)(const Term, const Term)){

    int nb_paires = contexte.nb_paires_min;
    int m = contexte.cardG;
    Poly S1,S2;

    // On parcourt les paires choisies et on calcul les deux parties du S-polynôme de chaque paire
    for (int k = 0; k < nb_paires; k++){

        // Calcul des deux termes du S-polynômes de la paire (g_i, g_j)
        int i = contexte.PairesMin[k].i;
        int j = contexte.PairesMin[k].j;
        int indice_ppcm = j + i*m - (i*(i+1))/2; // indice du ppcm de la paire (g_i, g_j) dans contexte.ppcmLMpaires (Théorème de Reczulski)
        Monomial ppcmLM = contexte.ppcmLMpaires[indice_ppcm];

        Term T1 = divide(ppcmLM, LT(contexte.G[i], cmp));
        S1 = produit_term_poly(T1, contexte.G[i]);

        Term T2 = divide(ppcmLM, LT(contexte.G[j], cmp));
        S2 = produit_term_poly(T2, contexte.G[j]);

        contexte.demiSPols[2*k] = S1;
        contexte.demiSPols[2*k+1] = S2;

    }

}


// Determiner tous les monômes qui apparaissent dans les S-polynômes de toutes les paires
void monomes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    int nb_poly = 2 * contexte.nb_paires_min;
    int i = 0;
    // On parcourt toutes les moities de S-polynômes
    for (int k = 0; k < nb_poly; k++){

        // On parcourt les termes du polynôme actuel et on ajoute les monômes s'il n'est pas dedans à contexte.monomesMacaulay
        for (int i = 0; i < contexte.demiSPols[k].len; i++){

            int est_dedans = 0;
            for (int j = 0; j < i; j++){
                if (cmp(contexte.demiSPols[k].terms[i].mono, contexte.monomesMacaulay[j]) == 0){
                    est_dedans = 1;
                    break;
                }
            }

            if (!est_dedans){
                contexte.monomesMacaulay[i] = contexte.demiSPols[k].terms[i].mono;
                i++;
            }
        }

    }

}

// Construire la matrice de Macaulay
matrix *matrice_macaulay(Poly *G){}

