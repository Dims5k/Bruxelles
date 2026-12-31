/* Les monuments faits à la main : où ils sont, vers où ils regardent, ce qu'ils remplacent dans la carte. Partagé par le jeu et par l'atelier. Repère local : x à droite de la façade, z vers l'avant (mètres).
   vers = direction de la façade [est, nord] ; sans = bâtiments à enlever [x, n, rayon du centre] ; murs = emprises pleines (rectangles [x0, z0, x1, z1] ou cercles [x, z, r]) */
const SITES = [
  { m: "cinquantenaire", nom: "Arcades du Cinquantenaire", x: 3707, n: 8, vers: [-.960, .279], y: "min", sans: [[3703, 17, 3], [3715, 14, 3], [3699, 3, 3], [3710, -1, 3], [3699, -15, 4], [3670, -38, 5], [3707, 8, 4]], coupe: { c: [3681, 100, 6], P: [[-36, 78], [-29, 87], [-14, 85], [-3, 78], [7, 69], [13, 59], [16, 48], [17, 36], [41, 42]], de: [-36, 78], a: [41, 42] },
    murs: [[20.2, -9, 28.5, 9], [-28.5, -9, -20.2, 9], [5.3, -9, 10.1, -2.6], [5.3, 2.6, 10.1, 9], [-10.1, -9, -5.3, -2.6], [-10.1, 2.6, -5.3, 9], ...[[31, 1], [38.5, 4], [46, 8.5], [51, 12], [55.5, 17], [59, 21], [62, 25], [64.5, 31], [66, 36], [67, 42], [67, 48]].flatMap(([a, b]) => [[a, b, 5.6], [-a, b, 5.6]])] },
  { m: "justice", nom: "Palais de justice", x: 793.6, n: -415.4, vers: [.670, .742], y: "max", sans: [[790, -416, 30]], murs: [[-70, -85, 70, 57], [43, 57, 70, 82], [-70, 57, -43, 82]] },
  { m: "basilique", nom: "Basilique de Koekelberg", x: -1647.2, n: 2968, vers: [.939, -.344], y: "moy", sans: [[-1643, 2966, 25]], murs: [[-19, -62, 19, 66], [-53, -17, 53, 17], [0, 66, 13], [0, -60, 15]] },
  { m: "hal", nom: "Porte de Hal", x: 320, n: -821, vers: [.14, .99], y: "moy", sans: [[319, -821, 8]], murs: [[-11.5, -8, 11.5, 12], [0, -8, 9.5], [2, 12.5, 3.6]] },
  { m: "congres", nom: "Colonne du Congrès", x: 1627.5, n: 1080, vers: [.953, -.302], y: "moy", sans: [[1629, 1079, 8]], murs: [[-6, -6, 6, 6]] },
  { m: "cathedrale", nom: "Cathédrale", x: 1386, n: 825.5, vers: [-.998, .063], y: "max", sans: [], murs: [], marches: [-17, 57, 17, 64] },
  { m: "hotelville", nom: "Hôtel de Ville", x: 823.1, n: 691.9, vers: [.766, .643], y: "max", pts: [[-30, 0], [0, 0], [30, 0]], sans: [], murs: [] },
  { m: "maisonroi", nom: "Maison du Roi", x: 870.35, n: 724.8, vers: [-.679, -.734], y: "moy", pts: [[-14, 1], [14, 1]], sans: [], murs: [] },
  { m: "bourse", nom: "Bourse", x: 709.3, n: 838.8, vers: [-.836, .549], y: "max", pts: [[-19, 38], [19, 38], [-19, -38], [19, -38]], sans: [], murs: [], marches: [-10, 44, 10, 51], lions: [[-13.4, 47.5], [13.4, 47.5]] },
  { m: "palais", nom: "Palais royal", x: 1548.3, n: 184.1, vers: [.313, .950], y: "min", pts: [[-60, 2], [0, 7], [60, 2]], sans: [], murs: [], masques: [[-70, -90, 70, 6]] },
  { m: "sablon", nom: "Église du Sablon", x: 1115.7, n: -4.4, vers: [-.67, -.74], y: "max", pts: [[-14, 36], [14, 36], [0, -36], [-19, -7], [19, -7]], sans: [[1116, -6, 14]], murs: [[-14.5, 0, 14.5, 36], [-19.5, -15, 19.5, 0], [-15, -26, 18, -15], [0, -28, 9.5]] },
  { m: "galerie", nom: "Galerie de la Reine", x: 1004.4, n: 766.7, vers: [-.428, -.904], y: "min", pts: [[0, 52], [0, 0], [0, -53]], sans: [], murs: [], passage: [-3.9, -56, 3.9, 54.5], masques: [[-19, 46, 19, 58], [-19, -60, 25, -48]] },
    { m: "galerieroi", nom: "Galerie du Roi", x: 1058.4, n: 863.4, vers: [.5099, .8602], y: "min", pts: [[0, 47], [0, 0], [0, -48]], sans: [], murs: [], passage: [-3.9, -51.5, 3.9, 51.5], masques: [[-21, 44, 21, 53], [-19, -54, 19, -46]] },
    { m: "jacques", nom: "Saint-Jacques-sur-Coudenberg", x: 1380, n: 179.4, vers: [-.748, .663], y: "max", pts: [[-8, 1], [8, 1]], sans: [], murs: [[-13, -5, 13, .3]], marches: [-8.6, 1, 8.6, 7.4] },
    { m: "oldengland", nom: "Old England", x: 1293.2, n: 274.6, vers: [-.70, -.71], y: "moy", pts: [[0, 1], [9, 2], [18, 2]], sans: [], murs: [], masques: [[-3.4, -13.6, 18.2, 3]] },
    { m: "monnaie", nom: "Théâtre royal de la Monnaie", x: 980.3, n: 1021.4, vers: [-.83, .555], y: "max", pts: [[-14, 34], [14, 34], [16, -27], [-16, -27]], sans: [[978, 1023, 6]], murs: [[-17.3, -28.6, 17.3, 26.8], [-14, 26, 14, 34.6]] },
    { m: "nation", nom: "Palais de la Nation", x: 1721.5, n: 709.9, vers: [-.314, -.949], y: "moy", pts: [[-12, 1], [12, 1]], sans: [], murs: [[-13.6, -1, 13.6, 3.7]], masques: [[-41, -24, 41, 6]] },
    { m: "berlaymont", nom: "Berlaymont", x: 2975, n: 377, vers: [0, 1], y: "moy", pts: [[60, -58], [-40, -80], [-55, 15], [5, 42], [0, -15]], sans: [], murs: [[0, -20, 1]], poly: [[91, -67], [25, -47], [16, -46], [7, -47], [2, -49], [-4, -52], [-11, -58], [-40, -95], [-59, -81], [-33, -40], [-30, -35], [-30, -27], [-31, -24], [-35, -19], [-74, 14], [-60, 33], [-31, 6], [-15, 12], [1, 54], [25, 46], [12, -2], [13, -11], [19, -19], [40, -27], [99, -44]] },
    { m: "marie", nom: "Église royale Sainte-Marie", x: 1997.8, n: 2073.5, vers: [-.277, -.961], y: "max", pts: [[-8, 37], [8, 37], [17, 3], [-17, 3], [0, -34]], sans: [[1998, 2072, 8]], murs: [[-9, 14, 9, 38.4], [0, 3, 18.8], [-8.4, -36, 10.4, -12], [17.6, 3, 5.5], [-17.6, 3, 5.5], [12.4, 15.4, 5.5], [-12.4, 15.4, 5.5], [12.4, -9.4, 5.5], [-12.4, -9.4, 5.5]] }
];
for (const s of SITES) { const l = Math.hypot(...s.vers); s.fx = s.vers[0] / l; s.fn = s.vers[1] / l; s.h = Math.atan2(s.fx, -s.fn); }
/* local → carte : +z = façade, +x = droite du modèle */
const enCarte = (s, x, z) => [s.x + x * -s.fn + z * s.fx, s.n + x * s.fx + z * s.fn];
const enLocal = (s, x, n) => { const u = x - s.x, v = n - s.n; return [-u * s.fn + v * s.fx, u * s.fx + v * s.fn]; };
const dansPoly = (P, a, b) => { let d = false; for (let i = 0, j = P.length - 1; i < P.length; j = i++) if (P[i][1] > b !== P[j][1] > b && a < (P[j][0] - P[i][0]) * (b - P[i][1]) / (P[j][1] - P[i][1]) + P[i][0]) d = !d; return d; };
const dansSite = (s, x, n) => { const [a, b] = enLocal(s, x, n); return s.poly && dansPoly(s.poly, a, b) || s.murs.some(m => m.length === 3 ? Math.hypot(a - m[0], b - m[1]) < m[2] : a > m[0] && a < m[2] && b > m[1] && b < m[3]); };
