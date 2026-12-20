#include "F4.h"
#include "gauss.h"
#include "paires.h"
#include "pre_traitement.h"
#include "structure.h"

#include <stdio.h>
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
    size_t indice = *cardG;

    for (size_t l = 0; l < rgM; l++){

        int est_lm = 0;
        for (size_t c = 0; c < M->matrice.cols; c++){
            if (M->matrice.data[l][c]){
                est_lm = M->lm_initiaux[c];
                break;
            }
        }

        if (!est_lm){
            // On determine P_l
            Poly P;
            if (!(P.terms = malloc(M->matrice.cols * sizeof(Term)))){
                fprintf(stderr,"Erreur d'allocation : extraire.");
                exit(EXIT_FAILURE);
            }


            size_t len = 0;
            for (size_t c = 0; c < M->matrice.cols; c++){
                if (M->matrice.data[l][c]){
                    P.terms[len] = (Term){.coeff = M->matrice.data[l][c],
                        .mono =  M->colonnes[c]};
                    len++;
                }
            }
            P.len = len;

            if ( indice == *capG && !(*G =realloc(*G, (*capG *= 2)  * sizeof(Poly) ))){
                fprintf(stderr,"Erreur de réallocation : extraire");
                exit(EXIT_FAILURE);
            }

            (*G)[indice] = P;
            indice++;
            nbAjouts++;
        }
    }
    *cardG = indice;

    return nbAjouts;

}


void F4(Poly **G, size_t *cardG, size_t p, int (*cmp)(const Monomial,const Monomial)){

    size_t capG = *cardG;
    Macaulay mat;
    EnsemblePaires pairesRestantes = init_paires(*G,*cardG);
    EnsemblePaires pairesCritiques;


    int k = 1;
    while (pairesRestantes.len > 0){

        k++;
        //cleprintf("Début de l'itération %d.\n",k);

        //cleprintf("Paires restantes : %ld\n",pairesRestantes.len);

        pairesCritiques = choix_paires(&pairesRestantes);

        //cleprintf("Paires Critiques : %ld\n",pairesCritiques.len);
        mat = matrice_macaulay(&pairesCritiques,*G,*cardG,cmp);

        //cleprintf("Taille de la matrice : %ldx%ld\n",mat.matrice.rows,mat.matrice.cols);
        size_t rg = gauss(&mat.matrice,p);
        size_t nbAjouts = extraire(&mat,G,cardG,&capG, rg);
        ajout_paires(&pairesRestantes,nbAjouts,*G,*cardG);

        //printf("|G| = %ld\n",*cardG);

        liberer_paires(&pairesCritiques);
        free_macaulay(&mat);

        //cleprintf("Fin de l'itération %d.\n\n",k);
        //cleprintf("------------------------\n");
    }

    liberer_paires(&pairesRestantes);
}
