#include "ordres.c"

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

typedef struct matrix {
    size_t rows, cols;
    uint32_t **data;
} matrix;


typedef struct Paire {
    size_t i, j; /* identifiants stables, i < j */
} Paire;

typedef struct ContexteMacaulay {
    Poly *G;
    Monomial *ppcmLMpaires;
    Paire *Paires;
    Poly *polynomesMacaulay;
} ContexteMacaulay;

ContexteMacaulay contexte = {
    .G = NULL,
    .ppcmLMpaires = NULL,
    .Paires = NULL,
    .polynomesMacaulay = NULL
};

void choix_paires(Poly *G);
void nouveaux_poly();
matrix *matrice_macaulay(Poly *G);


// Calculer les ppcm de chaque paire
void calcul_des_ppcm(){}


// Calculer les deux parties du S-polynôme de chaque paire
void nouveaux_poly(){

    int nb_paires;;
    for (int k = 0; k < nb_paires; k++){

        // Calcul des deux termes du S-polynômes de la paire (g_i, g_j)

    }

}


// Determiner tous les monômes qui apparaissent dans les S-polynômes de toutes les paires
void monomes_macaulay(){}

// Construire la matrice de Macaulay
matrix *matrice_macaulay(Poly *G){}

