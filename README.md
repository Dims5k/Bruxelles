# Bruxelles en scooter

Un jeu 3D dans le navigateur : livrer des frites en scooter dans le vrai centre de Bruxelles (2 km sur 1 km, de la place Anneessens au Parc de Bruxelles).

Jouer : https://dims5k.github.io/Bruxelles/

## Commandes

- Téléphone : glisser le pouce à gauche pour tourner, Gaz et Frein à droite.
- Ordinateur : flèches ou ZQSD, V pour changer de vue.
- Bouton « Heure » : fin de journée, plein jour ou nuit.

## Ce qui est vrai, ce qui est imaginé

- Vrai : la place, la forme et la hauteur des bâtiments, les toits, les rues et leurs noms, les places, les allées des parcs, les pentes. Source : UrbIS, Paradigm, Région de Bruxelles-Capitale, licence CC0.
- Imaginé : les façades, les commerces, les arbres, les lampadaires, les voitures.

## Fichiers

- `jeu.js` : conduite, caméra, livraisons ; `moteur.js` : rendu 3D (WebGL 2, sans bibliothèque) ; `matieres.js` : façades et sols peints par le code ; `modeles.js` : scooter, voitures, arbres
- `data/` : la ville, découpée en carrés de 128 m, chargés du plus proche au plus lointain
- `outils/construire.py` : fabrique `data/` à partir des fichiers UrbIS (bâtiments 3D en SHP, couches StreetSurfaces, Blocks, StreetAxes et ContourLines)

Pour agrandir la zone : télécharger d'autres carrés UrbIS et relancer `construire.py`.
