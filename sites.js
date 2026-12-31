/* Les monuments faits à la main : où ils sont, vers où ils regardent, ce qu'ils remplacent dans la carte. Partagé par le jeu et par l'atelier. Repère local : x à droite de la façade, z vers l'avant (mètres).
   vers = direction de la façade [est, nord] ; sans = bâtiments à enlever [x, n, rayon du centre] ; murs = emprises pleines (rectangles [x0, z0, x1, z1] ou cercles [x, z, r]) */
const SITES = [
  { m: "cinquantenaire", nom: "Arcades du Cinquantenaire", x: 3707, n: 8, vers: [-.960, .279], y: "min", sans: [[3703, 17, 3], [3715, 14, 3], [3699, 3, 3], [3710, -1, 3], [3699, -15, 4], [3670, -38, 5], [3707, 8, 4]], coupe: { c: [3681, 100, 6], P: [[-36, 78], [-29, 87], [-14, 85], [-3, 78], [7, 69], [13, 59], [16, 48], [17, 36], [41, 42]], de: [-36, 78], a: [41, 42] },
    murs: [[20.2, -9, 28.5, 9], [-28.5, -9, -20.2, 9], [5.3, -9, 10.1, -2.6], [5.3, 2.6, 10.1, 9], [-10.1, -9, -5.3, -2.6], [-10.1, 2.6, -5.3, 9], ...[[31, 1], [38.5, 4], [46, 8.5], [51, 12], [55.5, 17], [59, 21], [62, 25], [64.5, 31], [66, 36], [67, 42], [67, 48]].flatMap(([a, b]) => [[a, b, 5.6], [-a, b, 5.6]])] },
  { m: "justice", nom: "Palais de justice", x: 793.6, n: -415.4, vers: [.670, .742], y: "max", sans: [[790, -416, 30]], murs: [[-70, -85, 70, 57], [43, 57, 70, 82], [-70, 57, -43, 82]] },
  { m: "basilique", nom: "Basilique de Koekelberg", x: -1647.2, n: 2968, vers: [.939, -.344], y: "moy", sans: [[-1643, 2966, 25]], murs: [[-19, -62, 19, 66], [-53, -17, 53, 17], [0, 66, 13], [0, -60, 15]] },
  { m: "hal", nom: "Porte de Hal", x: 320, n: -821, vers: [.14, .99], y: "moy", sans: [[319, -821, 8]], murs: [[-11.5, -8, 11.5, 12], [0, -8, 9.5], [2, 12.5, 3.6]] },
  { m: "congres", nom: "Colonne du Congrès", x: 1627.5, n: 1080, vers: [.953, -.302], y: "moy", sans: [[1629, 1079, 8]], murs: [[-6, -6, 6, 6]] },
  { m: "cathedrale", nom: "Cathédrale", x: 1386, n: 825.5, vers: [-.998, .063], y: "max", sans: [], murs: [], marches: [-17, 57, 17, 64] }
];
for (const s of SITES) { const l = Math.hypot(...s.vers); s.fx = s.vers[0] / l; s.fn = s.vers[1] / l; s.h = Math.atan2(s.fx, -s.fn); }
/* local → carte : +z = façade, +x = droite du modèle */
const enCarte = (s, x, z) => [s.x + x * -s.fn + z * s.fx, s.n + x * s.fx + z * s.fn];
const enLocal = (s, x, n) => { const u = x - s.x, v = n - s.n; return [-u * s.fn + v * s.fx, u * s.fx + v * s.fn]; };
const dansSite = (s, x, n) => { const [a, b] = enLocal(s, x, n); return s.murs.some(m => m.length === 3 ? Math.hypot(a - m[0], b - m[1]) < m[2] : a > m[0] && a < m[2] && b > m[1] && b < m[3]); };
