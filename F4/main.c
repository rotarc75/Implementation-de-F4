#include "ordres.h"
#include "paires.h"
#include "pre_traitement.h"


#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>



void afficher_matrice(const matrix *M){

    printf("Matrice de taille %zu x %zu :\n", M->rows, M->cols);

    for (size_t i = 0; i < M->rows; i++){

        printf("| ");

        for (size_t j = 0; j < M->cols; j++){
            printf("%6" PRIu32 " ", M->data[i][j]);
        }

        printf("|\n");
    }
}

int main(){

    // Supposons que l'on soit dans F2;

    Term tg1 = (Term){.coeff = 1, .mono = (Monomial){.exp = {2,1} } };
    Term tg2 = (Term){.coeff = 1, .mono = (Monomial){.exp = {0,1} } };

    Term *terms1 = malloc(2*sizeof(Term));
    terms1[0] = tg1;
    terms1[1] = tg2;

    Poly g1 = {.len = 2, .terms = terms1};


    Term tg3 = (Term){.coeff = 1, .mono = (Monomial){.exp = {1,2} } };
    Term tg4 = (Term){.coeff = 1, .mono = (Monomial){.exp = {0,1} } };

    Term *terms2 = malloc(2*sizeof(Term));
    terms2[0] = tg3;
    terms2[1] = tg4;

    Poly g2 = {.len = 2, .terms = terms2};


    Poly *G = malloc(2 * sizeof(Poly));
    G[0] = g1;
    G[1] = g2;

    EnsemblePaires pairesRestantes = init_paires(G,2);

    EnsemblePaires pairesCritiques = choix_paires(&pairesRestantes);

    Macaulay M = matrice_macaulay(&pairesCritiques,G,2,cmp_deglex);

    afficher_matrice(&M.matrice);

    liberer_paires(&pairesRestantes);
    liberer_paires(&pairesCritiques);
    free_macaulay(&M);
    free(terms1);
    free(terms2);
    free(G);

}