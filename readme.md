Ce projet est réalisé dans le cadre du M2 Algèbre Appliquées à la Cryptographie. <br>
L'objectif est d'implémenter l'algorithme F4 de Faugère.

Pour compiler le projet : `Make`, pour compiler et exécuter `Make run` et pour nettoyer les fichiers générés `Make clean`

Dans un premier temps nous implémenterons une version basique sans optimisation ni mathématique ni liée aux structures de donnée.
Optimisation envisagée : 
 - Critères d'éliminations de paires
 - Tables de hachage des monômes
 - Améliorer la représentation des monômes (par exemple par un uint16_t pour 16 vars)
 
 - Algèbre linéaire spécifique à F4 (crée par Faugère)
 - Radix Sort (tri qui tient compte de la structure particulière des monômes)
 - Parallélisation 

Ce qui a déjà été fait : 
 - Critère du produit de Buchberger
 - Dichotomie dans le remplissage de la matrice 

   
Note : Aucune ligne de code n'a été générée par IA. Son utilisation s'est limitée à localiser des problèmes d'implémentation pour gagner du temps.
