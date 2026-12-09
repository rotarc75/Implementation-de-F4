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

