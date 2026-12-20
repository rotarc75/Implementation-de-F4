#include <stdio.h>
#include <stdlib.h>

#include "paires.h"
#include "ordres.h"
#include "poly.h"
#include "pre_traitement.h"



ContexteMacaulay contexte;

void init_contexte(const Poly *G, int cardG){

    contexte.cardG = cardG;
    contexte.G = G;

    contexte.nbLignesMacaulay = 0;
    contexte.capLignesMacaulay = 0;
    contexte.lignesMacaulay = NULL;

    contexte.nbMonomesMacaulay = 0;
    contexte.capMonomesMacaulay = 0;
    contexte.monomesMacaulay = NULL;

}

void free_macaulay(Macaulay *M){

    for (size_t k = 0; k < M->matrice.rows; k++){
        free(M->matrice.data[k]);
    }
    free(M->lm_initiaux);
    free(M->colonnes);
    free(M->matrice.data);
    M->lm_initiaux = NULL;
    M->colonnes = NULL;
    M->matrice.data = NULL;

}

// ATTENTION ! Hypothèse: |G| >= 2. Si C'est 1 renvoyer directement G !


// Calculer les deux parties du S-polynôme de chaque paire critique
void nouveaux_poly(const EnsemblePaires *pairesCritiques){

    Poly S1,S2;
    int nb_paires = pairesCritiques->len;
    contexte.lignesMacaulay = malloc( 2* nb_paires * sizeof(Poly) );
    contexte.nbLignesMacaulay = 2 * nb_paires;
    contexte.capLignesMacaulay = 2 * nb_paires;

    if (contexte.lignesMacaulay == NULL) {
        fprintf(stderr,"Erreur d'allocation.");
        exit(EXIT_FAILURE);
    }

    // On parcourt les paires critiques et on calcul les deux parties du S-polynôme de chaque paire
    for (int k = 0; k < nb_paires; k++){

        // Calcul des deux termes du S-polynômes de la paire (g_i, g_j)
        int i = pairesCritiques->tab[k].i;
        int j = pairesCritiques->tab[k].j;

        Term T1 = divide(pairesCritiques->tab[k].ppcm, LT(contexte.G[i]));
        S1 = produit_term_poly(T1, contexte.G[i]);

        Term T2 = divide(pairesCritiques->tab[k].ppcm, LT(contexte.G[j]));
        S2 = produit_term_poly(T2, contexte.G[j]);

        contexte.lignesMacaulay[2*k] = S1;
        contexte.lignesMacaulay[2*k+1] = S2;

    }

}


// Determiner tous les monômes qui apparaissent dans les S-polynômes de toutes les paires
void monomes_macaulay(){

    int borne = 0;
    int indice_monome = 0;

    //Calcul d'une borne pour le nombre de monomes
    for (int k = 0; k < contexte.nbLignesMacaulay; k++){
        borne += contexte.lignesMacaulay[k].len;
    }

    contexte.capMonomesMacaulay = borne;

    contexte.monomesMacaulay = malloc(borne * sizeof(Monomial));
    if (contexte.monomesMacaulay == NULL) {
        fprintf(stderr,"Erreur d'allocation : monomes_macaulay.");
        exit(EXIT_FAILURE);
    }

    // On parcourt toutes les moities de S-polynômes
    for (int k = 0; k < contexte.nbLignesMacaulay; k++){

        Poly P = contexte.lignesMacaulay[k];

        for (size_t l = 0; l < P.len; l++){

            // On l'ajoute à monome_macaulay s'il n'est pas dans la liste des monômes déjà présents.
            int est_dedans = 0;
            for (int p = 0; p < indice_monome; p++){
                if (sont_egaux(P.terms[l].mono, contexte.monomesMacaulay[p]) ){
                    est_dedans = 1;
                    break;
                }
            }

            if (!est_dedans){
                contexte.monomesMacaulay[indice_monome] = P.terms[l].mono;
                indice_monome++;
            }

        }
    }

    contexte.nbMonomesMacaulay = indice_monome;
}


// Construire des lignes et colonnes de la matrice de macaulay
void lignes_colonnes_macaulay(const EnsemblePaires *pC){

    Poly P;
    int indice_colonne = contexte.nbMonomesMacaulay;
    int indice_ligne = contexte.nbLignesMacaulay;

    for (int k = 0; k < contexte.nbMonomesMacaulay; k++){

        int flag = 0;

        // Est ce qu'il est dans les ppcm des paires critiques ?
        for (size_t l = 0; l < pC->len; l++){

            if ( sont_egaux(contexte.monomesMacaulay[k], pC->tab[l].ppcm) ) {
                flag = 1;
                break;
            }

        }

        if (flag ==  1) continue; // Il est déjà réduit.

        flag = 0;
        // On regarde si un LM de G divise le monome courant. Si c'est le cas on ajoute une nouvelle ligne.
        for (int l = 0; l < contexte.cardG; l++){

            if ( divise(LM(contexte.G[l]), contexte.monomesMacaulay[k]) ) {

                if (indice_ligne == contexte.capLignesMacaulay){
                    contexte.lignesMacaulay = realloc(contexte.lignesMacaulay,2*indice_ligne * (sizeof(Poly)));
                    contexte.capLignesMacaulay *= 2;

                    if (contexte.lignesMacaulay == NULL){
                        fprintf(stderr,"Erreur de réallocation : Ligne Macaulay");
                        exit(EXIT_FAILURE);
                    }
                }

                Monomial M = divideMonomes(contexte.monomesMacaulay[k],LM(contexte.G[l]));
                P = produit_monome_poly(M,contexte.G[l]);
                contexte.lignesMacaulay[indice_ligne] = P;
                indice_ligne++;
                flag = 1;
                break;

            }
        }

        if (flag ==  0) continue; // On ne peut pas le réduire avec les autres monômes


        // On regarde s'il faut ajouter les monomes de P s'ils ne sont pas déjà dans la liste
        for (size_t l = 0; l < P.len; l++){

            // On l'ajoute à monome_macaulay s'il n'est pas dans la liste des monômes déjà présents.
            int est_dedans = 0;
            for (int p = 0; p < indice_colonne; p++){
                if ( sont_egaux(P.terms[l].mono, contexte.monomesMacaulay[p]) ){
                    est_dedans = 1;
                    break;
                }
            }

            if (!est_dedans){

                if (indice_colonne == contexte.capMonomesMacaulay){
                    contexte.monomesMacaulay = realloc(contexte.monomesMacaulay,2*indice_colonne * (sizeof(Monomial)));
                    contexte.capMonomesMacaulay *= 2;
                    if (contexte.monomesMacaulay == NULL){
                        fprintf(stderr,"Erreur de réallocation : Monomes Macaulay");
                        exit(EXIT_FAILURE);
                    }
                }

                contexte.monomesMacaulay[indice_colonne] = P.terms[l].mono;
                indice_colonne++;
            }

        }

        contexte.nbMonomesMacaulay = indice_colonne;

    }

    contexte.nbLignesMacaulay = indice_ligne;
}


// Remplissage de la matrice, grâce aux lignes et colonnes calculées.
Macaulay matrice_macaulay(const EnsemblePaires *pC, const Poly *G, size_t cardG,
    int (*cmp)(const Monomial, const Monomial)){

    if (cardG < 2){
        fprintf(stderr,"Pour le cas cardG = 1, gérer avant.");
        exit(EXIT_FAILURE);
    }

    init_contexte(G,cardG);

    nouveaux_poly(pC);
    monomes_macaulay();

    lignes_colonnes_macaulay(pC);
    qsort(contexte.monomesMacaulay,contexte.nbMonomesMacaulay,sizeof(Monomial),adapter_cmp(cmp));

    matrix macaulay;
    macaulay.cols = contexte.nbMonomesMacaulay;
    macaulay.rows = contexte.nbLignesMacaulay;


    macaulay.data = malloc(macaulay.rows * sizeof(uint32_t *));
    if (macaulay.data == NULL && macaulay.rows != 0){
        fprintf(stderr,"Erreur d'allocation : matrice Macaulay");
        exit(EXIT_FAILURE);
    }

    // Lent le calloc... Mieux ? Pas vraiment...
    for (size_t l = 0; l < macaulay.rows; l++){
        macaulay.data[l] = calloc(macaulay.cols, sizeof(uint8_t));

        if (macaulay.data[l] == NULL && macaulay.cols != 0){
            fprintf(stderr,"Erreur d'allocation : matrice Macaulay");
            exit(EXIT_FAILURE);
        }
    }


    int *lm_initiaux = calloc( macaulay.cols, sizeof(int));
    // Remplissage de la matrice
    for (size_t l = 0; l < macaulay.rows; l++){

        int debut = 0;
        for (size_t k = 0; k < contexte.lignesMacaulay[l].len; k++){

            // Recherche de l'indice de la colonne
            // Dichotomie (liste des monômes triés dans l'ordre DECROISSANT)
            int fin = contexte.nbMonomesMacaulay;
            int mid = (debut + fin)/2;
            while (debut < fin){

                int comp = cmp (contexte.monomesMacaulay[mid],contexte.lignesMacaulay[l].terms[k].mono);
                if ( comp == 1 ){
                    debut = mid + 1;
                    mid = (debut + fin)/2;
                } else if (comp == -1){
                    fin = mid - 1;
                    mid = (debut + fin)/2;
                } else {
                    fin = debut;
                }
            }

            macaulay.data[l][mid] = contexte.lignesMacaulay[l].terms[k].coeff;
            if (!k) lm_initiaux[mid] = 1;
            debut = mid + 1 ; // Les polynômes sont triés par ordres décroissant...

        }

    }

    Macaulay M;
    M.colonnes = contexte.monomesMacaulay;
    M.matrice = macaulay;
    M.lm_initiaux = lm_initiaux;

    for (int k = 0; k < contexte.nbLignesMacaulay; k++)
        free(contexte.lignesMacaulay[k].terms);

    free(contexte.lignesMacaulay);


    contexte.lignesMacaulay = NULL;
    contexte.monomesMacaulay = NULL;
    return M;

};

