#include "F4.h"
#include "gauss.h"
#include "paires.h"
#include "pre_traitement.h"
#include "structure.h"

#include <stdlib.h>

/*

Fichier pour la boucle principale de F4

Tant que P != emptyset : (P l'ensemble des paires critiques)
    - Trouver la matrice de macaulay
    - Echelonner la matrice
    - Extraire les nouveaux polynômes et les ajouter à G


*/

// Fonction qui à partir de la matrice de Macaulay ajoute des nouveaux polynômes à G
// et renvoie le nombre de polynômes ajouté à G.
size_t extraire(Macaulay *M, Poly **G, size_t *cardG, size_t *capG, size_t rgM){

    size_t nbAjouts = 0;
    size_t indice = cardG;

    for (size_t l = 0; l < rgM; l++){

        int est_lm = 0;
        for (size_t c = 0; c < M->matrice.rows; c++){
            if (M->matrice.data[l][c] && M->lm_initiaux[c]){
                est_lm = 1;
                break;
            }
        }

        if (!est_lm){
            Poly P;
            // Calculer P_l
            if ( indice == capG && !realloc(*G, (*capG *= 2)  * sizeof(Poly) )){
                fprintf("Erreur de réallocation : extraire");
                exit(EXIT_FAILURE);
            }

            (*G)[indice] = P;
            indice++;
            nbAjouts++;
        }
    }

    return nbAjouts;

}


void F4(Poly *G, size_t cardG, size_t p, int (*cmp)(const Monomial,const Monomial)){

    size_t capG = cardG;
    Macaulay mat;
    EnsemblePaires pairesRestantes = init_paires(G,cardG);
    EnsemblePaires pairesCritiques;



    while (pairesRestantes.len > 0){

        pairesCritiques = choix_paires(&pairesRestantes);
        mat = matrice_macaulay(&pairesCritiques,G,cardG,cmp);
        size_t rg = gauss(&mat.matrice,p);
        size_t nbAjouts = extraire(&mat,G,&cardG,&capG, rg);
        ajout_paires(&pairesRestantes,nbAjouts,G,cardG);

        liberer_paires(&pairesCritiques);
        free_macaulay(&mat);

    }

    liberer_paires(&pairesRestantes);
}
