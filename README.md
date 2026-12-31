# Bruxelles à moto

Un jeu 3D dans le navigateur : livrer des frites à moto dans le vrai centre de Bruxelles (2 km sur 1 km, de la place Anneessens au Parc de Bruxelles).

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

## Sources des matières et des corps

- Photos de matières (`data/photo`) : Poly Haven et ambientCG, domaine public (CC0).
- Corps du pilote et des passants : MakeHuman (CC0), habillés et mis en pose par `outils/corps.py`.
- La moto, le casque et les voitures sont modélisés dans `modeles.js`.

## Circulation et transports

- Lignes, tracés et arrêts : données ouvertes STIB-MIVB (extrait dans `outils/donnees/stib.json`, repris du dépôt Huntsama/brussels-live, licence MIT). Rails des trams 92 et 93 posés sur la plateforme de tram d'UrbIS.
- Largeur des rues : UrbIS. Sens de circulation, feux et passages piétons : estimés.
- `trafic.js` : voitures, motos, vélos, bus et trams.

## Véhicules

Voitures, bus et tram : modèles 3D de Michael van Bonn, [3dcity.live](https://3dcity.live), licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Modifiés : couleurs, plaques, roues séparées, versions allégées (`outils/vehicules.py`).
