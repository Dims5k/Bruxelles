# Bruxelles à moto

Un jeu 3D dans le navigateur : livrer des frites à moto dans Bruxelles. Le centre (2 km sur 1 km) vient des fichiers 3D UrbIS ; tout le reste de la Région, et Halle, se construit pendant qu'on roule.

Jouer : https://dims5k.github.io/Bruxelles/

## Commandes

- Téléphone : glisser le pouce à gauche pour tourner, Gaz et Frein à droite.
- Ordinateur : flèches ou ZQSD, V pour changer de vue.
- Bouton « Heure » : fin de journée, plein jour ou nuit.

## Conduite

120 km/h au plus sur la route. Un choc abîme la moto (barre sous le compteur : elle tire moins, fume, se raye) ; au-delà de 30 km/h de face, le pilote tombe puis repart au même endroit. Chaque livraison répare 25 %. Code : `conduite.js`.

## Chocs et circulation

`chocs.js` : chaque véhicule a une masse ; un choc le pousse, le fait tourner et enfonce la tôle du côté touché (six zones, niveau rangé dans la couleur envoyée à la carte graphique). Une voiture peu abîmée repart, une épave fume et les autres la contournent. Les voitures garées bougent aussi.

Les voitures suivent les sens uniques et évitent les rues piétonnes (OpenStreetMap, centre compris), roulent à 30 ou 50 km/h, s'arrêtent aux feux et cèdent la priorité à droite. Hors du centre, les rails de tram suivent le tracé d'OpenStreetMap et les trams de la STIB s'y calent. Contrôle : `outils/verif.html#lat,lon,sens` et `outils/verif.html#centre`.

## Monuments faits à la main

`monuments.js` (modèles) et `sites.js` (emplacement, orientation, bâtiments remplacés, emprises). Faits : Atomium, arcades du Cinquantenaire, Palais de justice, Basilique, Porte de Hal, Colonne du Congrès, Cathédrale, Hôtel de Ville, Maison du Roi (tour et lucarnes autour de la photo de façade), Bourse, Palais royal (façade sur la place), église du Sablon, Galerie de la Reine et Galerie du Roi (on y passe), Saint-Jacques-sur-Coudenberg, Old England, la Monnaie, Palais de la Nation, Berlaymont, église Sainte-Marie de Schaerbeek, Notre-Dame de la Chapelle, Gare Centrale (façades), Sainte-Catherine, Béguinage, Flagey, Tour du Midi (`monuments3.js`).
- Fontaines (`fontaines.js`) : Manneken-Pis en habit, Minerve, Egmont et Hornes avec la grille aux 48 métiers, Anspach, bassins du parc. Eau : couches 73 (nappe) et 74 (jets), animées par `uTe`. `homme()` sculpte un personnage articulé. Le Cracheur est dans `statues.js`.
- Statues (`statues.js`) : `tete()` modèle un visage fin, `cheval()` un cheval articulé. Godefroid de Bouillon, Léopold II, Charles de Lorraine (emplacement sur la place à confirmer), Belliard, t'Serclaes, Don Quichotte. `monuments2.js` : sculptures d'une seule peau (`chair`), façades refaites sur les murs UrbIS (`habiller`), verrières gothiques (`verriere`, `rose`). Dans le centre, `outils/construire.py` retire les volumes UrbIS remplacés (liste de numéros). Pour en ajouter un : relever l'emprise avec `outils/verif.html#bat,x,n,rayon`, ajouter une ligne dans `SITES` et une fonction dans `MONUMENTS`.

## Ce qui est vrai, ce qui est imaginé

- Vrai : la place, la forme et la hauteur des bâtiments, les toits, les rues et leurs noms, les places, les allées des parcs, les pentes. Source : UrbIS, Paradigm, Région de Bruxelles-Capitale, licence CC0.
- Imaginé : les façades, les commerces, les arbres, les lampadaires, les voitures.

## Fichiers

- `jeu.js` : conduite, caméra, livraisons ; `moteur.js` : rendu 3D (WebGL 2, sans bibliothèque) ; `matieres.js` : façades et sols peints par le code ; `modeles.js` : scooter, voitures, arbres
- `data/` : la ville, découpée en carrés de 128 m, chargés du plus proche au plus lointain
- `outils/construire.py` : fabrique `data/` à partir des fichiers UrbIS (bâtiments 3D en SHP, couches StreetSurfaces, Blocks, StreetAxes et ContourLines)

- `terrain.js` : projection belge et relief ; `monde.js` : l'atelier, qui construit un carré de ville à partir des tuiles OpenStreetMap ; `quartiers.js` : charge les carrés devant la moto et retire ceux de derrière
- `outils/verif.html#lat,lon` : contrôle du plan produit par l'atelier avec les vraies tuiles, sans 3D
- `outils/reseau.py` : lignes, arrêts et rails STIB ; `outils/grandplace.py` : façades photographiées de la Grand-Place (voir `CREDITS.md`)

Hors du centre : emprise des bâtiments, rues, eau, parcs et commerces viennent d'OpenStreetMap (© contributeurs OpenStreetMap, ODbL, via OpenFreeMap / OpenMapTiles). Les hauteurs manquantes sont estimées, les façades sont imaginées, les tunnels et les ponts superposés sont remis à plat.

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
- Gare Centrale (`gare.js`) : grande entrée en ellipse, hall visible de la rue (couche 75, éclairage intérieur), voyageurs scriptés (`voyager`), marquise en anneau, façades du carrefour de l'Europe.
- Carte ouverte (`carte.js`) : plan vectoriel de toute la ville (message `plan` de l'atelier), toucher un lieu pour y aller.
- Doublons d'OpenStreetMap (bloc + morceaux) : `sansDoublons()` dans `monde.js`.
- `outils/verif.html#zoom,x,n,rayon` : plan détaillé d'un endroit avec les vraies tuiles.
- Place Flagey (`flagey.js`) : auvent à 27 colonnes, bancs, jets, édicules ; `SITES.place` force un sol de place, `SITES.arbres` y plante des arbres.
- Atelier : parkings (`allee`, emplacements le long des `parking_aisle`), clôtures (`cloture` : terrains de sport, plaines de jeux, cimetières, étangs, parcs de la liste `FERMES`), étangs animés (couche 73).
- Place Poelaert (`terrain.js` : `poelaert()`, `MURS_PO`, `falaise()` ; `poelaert.js`) : plateau à 63 m, rue des Minimes à 45 m, murs, double rampe, ascenseurs. `SITES.routes` ajoute une rue à la main.
- `outils/verif.html#haut,x,n,pas,nombre` : altitudes sur une grille.
