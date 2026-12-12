#include <stdio.h>
#include <stdlib.h>

#include "ordres.h"
#include "poly.h"
#include "pre_traitement.h"



ContexteMacaulay contexte;

void init_contexte(Poly *G, int cardG){

    contexte.cardG = cardG;
    contexte.G = G;
    contexte.nbPairesCritiques = 0;
    contexte.ppcmPairesCritiques = NULL;
    contexte.pairesCritiques = NULL;

    contexte.nbLignesMacaulay = 0;
    contexte.capLignesMacaulay = 0;
    contexte.lignesMacaulay = NULL;

    contexte.nbMonomesMacaulay = 0;
    contexte.capMonomesMacaulay = 0;
    contexte.monomesMacaulay = NULL;

}

void free_macaulay(Macaulay *M){

    for (size_t k = 0; k < M->matrice.rows; k++){
        free(M->lignes[k].terms);
        free(M->matrice.data[k]);
    }

    free(M->lignes);
    free(M->colonnes);
    free(M->matrice.data);
    M->lignes = NULL;
    M->colonnes = NULL;
    M->matrice.data = NULL;

}

// Hypothèse : |G| >= 2. Si C'est 1 renvoyer directement G !


// On prend les paires telles que mdeg(LM) est minimal et on les stockes dans contexte.Paires
void choix_paires(){

    int min_mdeg = mdeg(ppcm(LM(contexte.G[0]),LM(contexte.G[1])));
    int mdeg_actuel;
    int nbPairesCritiques = 0;

    // On calcul le mdeg minimum et le nombre de paires critiques
    for (int i = 0; i < contexte.cardG; i++){
        for (int j = i+1; j < contexte.cardG; j++){

            mdeg_actuel = mdeg(ppcm(LM(contexte.G[i]),LM(contexte.G[j])));
            if (mdeg_actuel < min_mdeg){
                min_mdeg =  mdeg_actuel;
                nbPairesCritiques = 1;
            } else if (mdeg_actuel == min_mdeg){
                nbPairesCritiques++;
            }

        }
    }

    contexte.nbPairesCritiques = nbPairesCritiques;
    contexte.pairesCritiques = malloc( (nbPairesCritiques) * sizeof(Paire));
    contexte.ppcmPairesCritiques = malloc( (nbPairesCritiques) * sizeof(Monomial));

    if (contexte.pairesCritiques == NULL || contexte.ppcmPairesCritiques == NULL) {
        fprintf(stderr,"Erreur d'allocation : choix des paires critiques.");
        exit(EXIT_FAILURE);
    }

    int k = 0;
    // On garde toutes les paires et le ppcm associé dont le mdeg est minimal
    for (int i = 0; i < contexte.cardG; i++){
        for (int j = i+1; j < contexte.cardG; j++){

            mdeg_actuel = mdeg(ppcm(LM(contexte.G[i]),LM(contexte.G[j])));
            if (mdeg_actuel == min_mdeg){

                contexte.pairesCritiques[k] = (Paire){.i = i, .j = j};
                contexte.ppcmPairesCritiques[k] = ppcm(LM(contexte.G[i]),LM(contexte.G[j]));
                k++;
            }
        }

    }

}


// Calculer les deux parties du S-polynôme de chaque paire critique
void nouveaux_poly(){

    choix_paires();


    Poly S1,S2;
    int nb_paires = contexte.nbPairesCritiques;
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
        int i = contexte.pairesCritiques[k].i;
        int j = contexte.pairesCritiques[k].j;

        Term T1 = divide(contexte.ppcmPairesCritiques[k], LT(contexte.G[i]));
        S1 = produit_term_poly(T1, contexte.G[i]);

        Term T2 = divide(contexte.ppcmPairesCritiques[k], LT(contexte.G[j]));
        S2 = produit_term_poly(T2, contexte.G[j]);

        contexte.lignesMacaulay[2*k] = S1;
        contexte.lignesMacaulay[2*k+1] = S2;

    }

}


// Determiner tous les monômes qui apparaissent dans les S-polynômes de toutes les paires
void monomes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    nouveaux_poly();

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
                if (cmp(P.terms[l].mono, contexte.monomesMacaulay[p]) == 0 ){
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
void lignes_colonnes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    monomes_macaulay(cmp);

    Poly P;
    int indice_colonne = contexte.nbMonomesMacaulay;
    int indice_ligne = contexte.nbLignesMacaulay;

    for (int k = 0; k < contexte.nbMonomesMacaulay; k++){

        int flag = 0;

        // Est ce qu'il est dans les ppcm des paires critiques ?
        for (int l = 0; l < contexte.nbPairesCritiques; l++){

            if ( cmp(contexte.monomesMacaulay[k], contexte.ppcmPairesCritiques[l]) == 0 ){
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
                if (cmp(P.terms[l].mono, contexte.monomesMacaulay[p]) == 0 ){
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

    qsort(contexte.monomesMacaulay,contexte.nbMonomesMacaulay,sizeof(Monomial),adapter_cmp(cmp));
}


// Remplissage de la matrice, grâce aux lignes et colonnes calculées.
Macaulay matrice_macaulay(Poly *G, int cardG, int (*cmp)(const Monomial, const Monomial)){

    if (cardG < 2){
        fprintf(stderr,"Pour le cas cardG = 1, gérer avant.");
        exit(EXIT_FAILURE);
    }

    init_contexte(G,cardG);

    lignes_colonnes_macaulay(cmp);

    matrix macaulay;
    macaulay.cols = contexte.nbMonomesMacaulay;
    macaulay.rows = contexte.nbLignesMacaulay;

    macaulay.data = malloc(macaulay.rows * sizeof(uint32_t *));
    if (macaulay.data == NULL && macaulay.rows != 0){
        fprintf(stderr,"Erreur d'allocation : matrice Macaulay");
        exit(EXIT_FAILURE);
    }

    for (size_t l = 0; l < macaulay.rows; l++){
        macaulay.data[l] = calloc(macaulay.cols, sizeof(uint32_t));

        if (macaulay.data[l] == NULL && macaulay.cols != 0){
            fprintf(stderr,"Erreur d'allocation : matrice Macaulay");
            exit(EXIT_FAILURE);
        }
    }


    // Remplissage de la matrice
    for (size_t l = 0; l < macaulay.rows; l++){


        for (size_t k = 0; k < contexte.lignesMacaulay[l].len; k++){

            for (size_t c = 0; c < macaulay.cols; c++){

                if ( cmp(contexte.lignesMacaulay[l].terms[k].mono,contexte.monomesMacaulay[c]) == 0 ){
                    macaulay.data[l][c] = contexte.lignesMacaulay[l].terms[k].coeff;
                    break;
                }

            }

        }

    }

    Macaulay M;
    M.colonnes = contexte.monomesMacaulay;
    M.lignes = contexte.lignesMacaulay;
    M.matrice = macaulay;



    // libérer la mémoire
    free(contexte.pairesCritiques);
    free(contexte.ppcmPairesCritiques);
    contexte.lignesMacaulay = NULL;
    contexte.pairesCritiques = NULL;
    contexte.monomesMacaulay = NULL;
    contexte.ppcmPairesCritiques = NULL;

    return M;

};

