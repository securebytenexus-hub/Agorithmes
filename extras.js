'use strict';
const flow = (init, step, test, out) => `flowchart TD
  A[Début] --> B["${init}"]
  B --> C["${step}"]
  C --> D{"${test}"}
  D -->|Non| C
  D -->|Oui| E["${out}"]`;
const doc = (title, math, pseudo, c, fl) => ({ title, math: '<h3>Formule</h3><p>' + math + '</p>', pseudo, c, flow: fl });

/* Intégration : poids de Newton-Cotes du cours */
const W = { rg: [1, 0], rd: [0, 1], mil: null, trap: [1/2, 1/2], simp: [1/6, 2/3, 1/6],
  boole: [7/90, 16/45, 2/15, 16/45, 7/90], wed: [41/840, 9/35, 9/280, 34/105, 9/280, 9/35, 41/840] };
const INT = { rg: 'Rectangles à gauche', rd: 'Rectangles à droite', mil: 'Point milieu', trap: 'Trapèzes', simp: 'Simpson', boole: 'Boole-Villarceau', wed: 'Weddle-Hardy' };
const ODE = { eul: 'Euler progressif', eulr: 'Euler rétrograde', heun: 'Heun', eulm: 'Euler modifié', rk4: 'Runge-Kutta 4' };
const OTHER = { regula: 'Interpolation linéaire (regula falsi)', fixe: 'Point fixe x = g(x)', newtp: 'Newton (différences divisées)', mc: 'Moindres carrés' };

for (const [k, t] of Object.entries(INT)) {
  const w = W[k] || [1], list = k === 'mil' ? 'f(u + H/2)' : w.map((v, i) => [v, i]).filter(p => p[0]).map(([v, i]) => `${+v.toFixed(6)}*f(u + ${i}*H/${w.length - 1})`).join(' + ');
  DOCS[k] = doc(t, `I ≈ Σ H · (${list}), avec H = (b−a)/n`, `H ← (b−a)/n ; I ← 0\nPour i de 0 à n−1\n  u ← a + iH\n  I ← I + H·(${list})\nRetourner I`,
    `double integrale(double (*f)(double), double a, double b, int n) {\n  double H = (b-a)/n, I = 0;\n  for (int i = 0; i < n; i++) {\n    double u = a + i*H;\n    I += H*(${list});\n  }\n  return I;\n}`,
    flow('H = (b-a)/n, I = 0, i = 0', 'Ajouter la formule sur le sous-intervalle i, puis i = i+1', 'i = n ?', 'Retourner I'));
}
const STEP = {
  eul: 'y += h*f(t, y);', eulr: 'double z = y; for (int k = 0; k < 100; k++) z = y + h*f(t+h, z);\n    y = z;',
  heun: 'double k1 = f(t, y); y += h/2*(k1 + f(t+h, y+h*k1));', eulm: 'y += h*f(t+h/2, y + h/2*f(t, y));',
  rk4: 'double k1 = f(t,y), k2 = f(t+h/2, y+h/2*k1);\n    double k3 = f(t+h/2, y+h/2*k2), k4 = f(t+h, y+h*k3);\n    y += h/6*(k1 + 2*k2 + 2*k3 + k4);' };
for (const [k, t] of Object.entries(ODE)) DOCS[k] = doc(t, "Résout y' = f(t, y), y(a) = y₀ avec un pas h = (b−a)/n. " + (k === 'eulr' ? 'Schéma implicite résolu par point fixe (h assez petit).' : ''),
  `y ← y0 ; h ← (b−a)/n\nPour i de 0 à n−1\n  t ← a + ih\n  ${STEP[k]}\nRetourner y`,
  `double resoudre(double (*f)(double,double), double a, double b, double y, int n) {\n  double h = (b-a)/n;\n  for (int i = 0; i < n; i++) {\n    double t = a + i*h;\n    ${STEP[k]}\n  }\n  return y;\n}`,
  flow('y = y0, h = (b-a)/n, i = 0', 'Calculer y au pas suivant, i = i+1', 'i = n ?', 'Retourner y'));

DOCS.regula = doc(OTHER.regula, 'x<sub>m</sub> = (a·f(b) − b·f(a)) / (f(b) − f(a))', 'Tant que non convergé\n  xm ← (a·f(b) − b·f(a))/(f(b) − f(a))\n  Si f(a)·f(xm) < 0 alors b ← xm sinon a ← xm\nRetourner xm',
  'double regula(double (*f)(double), double a, double b, double eps, int max) {\n  double m = a;\n  for (int k = 0; k < max; k++) {\n    m = (a*f(b) - b*f(a)) / (f(b) - f(a));\n    if (fabs(f(m)) <= eps) break;\n    if (f(a)*f(m) < 0) b = m; else a = m;\n  }\n  return m;\n}', flow('a, b avec f(a)f(b) < 0', 'Calculer xm et réduire [a, b]', '|f(xm)| ≤ ε ou k = max ?', 'Afficher xm'));
DOCS.fixe = doc(OTHER.fixe, "x<sub>n+1</sub> = g(x<sub>n</sub>), converge si |g'| < 1 près de la racine", 'x ← x0\nRépéter\n  y ← g(x)\n  arrêter si |y−x| ≤ ε ; x ← y',
  'double pointfixe(double (*g)(double), double x, double eps, int max) {\n  for (int k = 0; k < max; k++) {\n    double y = g(x);\n    if (fabs(y-x) <= eps) return y;\n    x = y;\n  }\n  return NAN;\n}', flow('x = x0', 'y = g(x), puis x = y', 'Convergé ou k = max ?', 'Afficher x ou échec'));
DOCS.newtp = doc(OTHER.newtp, 'P(x) = α₀ + α₁(x−x₀) + … avec αₚ = f[x₀,…,xₚ]', 'α ← y\nPour p de 1 à n\n  Pour i de n à p (décroissant)\n    α[i] ← (α[i] − α[i−1]) / (x[i] − x[i−p])\nÉvaluer P par Horner',
  'double newton_interp(double x[], double a[], int n, double v) {\n  /* a[] contient les y au départ ; n = nombre de points */\n  for (int p = 1; p < n; p++)\n    for (int i = n-1; i >= p; i--) a[i] = (a[i]-a[i-1])/(x[i]-x[i-p]);\n  double s = a[n-1];\n  for (int i = n-2; i >= 0; i--) s = s*(v-x[i]) + a[i];\n  return s;\n}', flow('α = y, p = 1', 'Différences divisées d’ordre p, p = p+1', 'p = nombre de points ?', 'Évaluer P(x)'));
DOCS.mc = doc(OTHER.mc, 'Équations normales : Σⱼ (Σᵢ xᵢ<sup>j+k</sup>) aⱼ = Σᵢ yᵢ xᵢ<sup>k</sup>', 'Construire P et B\nRésoudre P·A = B par Gauss\nRetourner A',
  'void moindres_carres(double x[], double y[], int n, int p, double a[]) {\n  double M[11][12] = {{0}};\n  for (int i = 0; i < n; i++)\n    for (int k = 0; k <= p; k++) {\n      M[k][p+1] += y[i]*pow(x[i], k);\n      for (int j = 0; j <= p; j++) M[k][j] += pow(x[i], j+k);\n    }\n  for (int k = 0; k <= p; k++)\n    for (int i = 0; i <= p; i++) if (i != k) {\n      double c = M[i][k]/M[k][k];\n      for (int j = k; j <= p+1; j++) M[i][j] -= c*M[k][j];\n    }\n  for (int i = 0; i <= p; i++) a[i] = M[i][p+1]/M[i][i];\n}', flow('P = 0, B = 0', 'Ajouter la contribution du point i', 'Tous les points traités ?', 'Résoudre P A = B'));

/* Interface */
for (const [label, set] of [['Autres méthodes', OTHER], ['Intégration', INT], ['Équations différentielles', ODE]]) {
  const g = document.createElement('optgroup'); g.label = label;
  for (const [k, t] of Object.entries(set)) g.append(new Option(t, k));
  $('m').append(g);
}
$('go').insertAdjacentHTML('beforebegin', `<div class="row"><div><label>Tolérance ε</label><input id="eps" value="1e-8"></div><div><label>Itérations max</label><input id="mx" value="500"></div><div id="dy"><label>y₀</label><input id="y0" value="1"></div><div id="dd"><label>Degré p</label><input id="deg" value="2"></div></div>
<button type="button" id="cmp" class="btn-ghost">Comparer les méthodes</button> <button type="button" id="cc" class="btn-ghost">Copier le code C</button> <button type="button" id="csv" class="btn-ghost">Exporter CSV</button>`);
$('t').parentElement.insertAdjacentHTML('beforebegin', '<canvas id="cv" width="600" height="220" hidden></canvas>');
const oldUi = ui;
ui = function () {
  oldUi();
  const m = $('m').value, eq = ['regula','fixe'].includes(m) || m in INT || m in ODE, pts = ['newtp','mc'].includes(m);
  $('dy').hidden = !(m in ODE); $('dd').hidden = m !== 'mc';
  if (pts) $('interp').hidden = false;
  if (eq) {
    $('eq').hidden = false; $('db').hidden = m === 'fixe'; $('dn').hidden = !(m in INT || m in ODE);
    $('la').textContent = m === 'fixe' ? 'x₀' : 'a'; $('lb').textContent = 'b';
  }
  document.querySelector('label[for="f"]').textContent = m in ODE ? "f(t, y) : écrire x pour t" : m === 'fixe' ? 'g(x)' : 'f(x)';
};
$('m').onchange = ui; ui();

const points = () => $('pts').value.trim().split('\n').map(l => l.trim().split(/[\s;]+/).map(num));
function solve(m) {
  if (m === 'newtp' || m === 'mc') {
    const P = points(), X = P.map(p => p[0]); let c, f;
    if (m === 'newtp') {
      if (new Set(X).size < X.length) err('Les xᵢ doivent être distincts.');
      c = P.map(p => p[1]);
      for (let p = 1; p < c.length; p++) for (let i = c.length - 1; i >= p; i--) c[i] = (c[i] - c[i-1]) / (X[i] - X[i-p]);
      f = v => c.reduceRight((s, a, i) => s * (v - X[i]) + a, 0);
    } else {
      const d = num($('deg').value);
      if (!Number.isInteger(d) || d < 0 || d >= new Set(X).size) err('Degré : entier inférieur au nombre de points distincts.');
      const sum = g => P.reduce((s, p) => s + g(p), 0);
      const M = Array.from({ length: d + 1 }, (_, k) => [...Array.from({ length: d + 1 }, (_, j) => sum(p => p[0] ** (j + k))), sum(p => p[1] * p[0] ** k)]);
      for (let k = 0; k <= d; k++) for (let i = 0; i <= d; i++) if (i !== k) { const q = M[i][k] / M[k][k]; M[i] = M[i].map((v, j) => v - q * M[k][j]); }
      c = M.map((r, i) => r[d+1] / r[i]);
      f = v => c.reduceRight((s, a) => s * v + a, 0);
    }
    const v = num($('xeval').value);
    return { msg: 'P(' + fmt(v) + ') = ' + fmt(f(v)), head: ['i', 'coefficient'], rows: c.map((a, i) => [i, a]), plot: [f, Math.min(...X), Math.max(...X)] };
  }
  const f = compile($('f').value), a = num($('a').value);
  const ok = v => isFinite(v) ? v : err('Valeur non définie pendant le calcul.');
  if (m === 'fixe' || m === 'regula') {
    let x = a, l = a, r = m === 'regula' ? num($('b').value) : 0; const rows = [];
    if (m === 'regula' && f(l) * f(r) > 0) err('f(a) et f(b) doivent être de signes contraires.');
    for (let k = 1; k <= MAX_EQ; k++) {
      let y, done;
      if (m === 'fixe') { y = ok(f(x)); done = Math.abs(y - x) <= EPS; }
      else { y = ok((l * f(r) - r * f(l)) / (f(r) - f(l))); const v = ok(f(y)); done = Math.abs(v) <= EPS; if (f(l) * v < 0) r = y; else l = y; }
      rows.push([k, y, f(y), Math.abs(y - x)]); x = y;
      if (done) return { msg: 'Racine ≈ ' + fmt(x) + ' (' + k + ' itérations)', head: ['k', 'x', m === 'fixe' ? 'g(x)' : 'f(x)', '|Δx|'], rows };
    }
    err('Pas de convergence.');
  }
  const b = num($('b').value), n = num($('n').value);
  if (!Number.isInteger(n) || n < 1 || n > 10000) err('n doit être un entier entre 1 et 10000.');
  const h = (b - a) / n;
  if (m in INT) {
    const w = W[m]; let I = 0;
    for (let i = 0; i < n; i++) { const u = a + i * h; I += h * (w ? w.reduce((s, q, j) => s + (q ? q * ok(f(u + j * h / (w.length - 1))) : 0), 0) : ok(f(u + h / 2))); }
    return { msg: 'Intégrale ≈ ' + fmt(I), plot: [f, a, b] };
  }
  const F = (t, y) => { window.Y = y; return ok(f(t)); };
  let y = num($('y0').value); const rows = [[0, a, y]];
  for (let i = 0; i < n; i++) {
    const t = a + i * h;
    if (m === 'eul') y += h * F(t, y);
    else if (m === 'eulr') { let z = y, p, k = 0; do { p = z; z = y + h * F(t + h, p); } while (Math.abs(z - p) > EPS && ++k < MAX_EQ); if (k >= MAX_EQ) err('Euler rétrograde ne converge pas : augmentez n.'); y = z; }
    else if (m === 'heun') { const k = F(t, y); y += h / 2 * (k + F(t + h, y + h * k)); }
    else if (m === 'eulm') y += h * F(t + h / 2, y + h / 2 * F(t, y));
    else { const k1 = F(t, y), k2 = F(t + h/2, y + h/2*k1), k3 = F(t + h/2, y + h/2*k2), k4 = F(t + h, y + h*k3); y += h / 6 * (k1 + 2*k2 + 2*k3 + k4); }
    rows.push([i + 1, t + h, ok(y)]);
  }
  const g = x => rows[Math.max(0, Math.min(n, Math.round((x - a) / h)))][2];
  return { msg: 'y(' + fmt(b) + ') ≈ ' + fmt(y), head: ['i', 't', 'y'], rows, plot: [g, a, b] };
}
function table(head, rows) {
  $('t').textContent = '';
  [head, ...rows.slice(0, 500)].forEach(r => { const tr = $('t').insertRow(); r.forEach(v => tr.insertCell().textContent = typeof v === 'number' ? fmt(v) : v); });
}
function errorChart() {
  const rows = [...$('t').rows], col = rows.length ? [...rows[0].cells].findIndex(c => c.textContent.startsWith('f(')) : -1;
  const v = col < 0 ? [] : rows.slice(1).map(r => Math.log10(Math.abs(+r.cells[col].textContent) || 1e-16));
  $('cv').hidden = v.length < 2; if (v.length < 2) return;
  const g = $('cv').getContext('2d'), lo = Math.min(...v), hi = Math.max(...v);
  g.clearRect(0, 0, 600, 220); g.fillStyle = g.strokeStyle = '#3b82f6'; g.fillText('log₁₀|f(x)| par itération', 10, 14);
  g.beginPath(); v.forEach((y, i) => g.lineTo(20 + 560 * i / (v.length - 1), 200 - 170 * (y - lo) / (hi - lo || 1))); g.stroke();
}
const oldGo = $('go').onclick;
$('go').onclick = () => {
  const m = $('m').value; $('cv').hidden = true;
  try {
    EPS = num($('eps').value); MAX_EQ = MAX_SYS = num($('mx').value);
    if (!(EPS > 0) || !(MAX_EQ >= 1 && MAX_EQ <= 100000)) err('ε doit être positif, itérations entre 1 et 100000.');
    if (!(m in OTHER || m in INT || m in ODE)) { oldGo(); errorChart(); return; }
    $('t').textContent = ''; $('c').hidden = true; $('extra').hidden = true;
    const r = solve(m); $('msg').textContent = r.msg; $('msg').className = 'msg success';
    if (r.rows) table(r.head, r.rows);
    if (r.plot) plot(r.plot, [], null);
    errorChart();
  } catch (e) { $('msg').textContent = e.message; $('msg').className = 'msg error'; }
};
$('cmp').onclick = () => {
  const f = $('f').value;
  EPS = +$('eps').value || 1e-8; MAX_EQ = +$('mx').value || 500; $('c').hidden = true; $('cv').hidden = true;
  const rows = [['dich','Dichotomie'], ['regula','Regula falsi'], ['sec','Sécante'], ['newt','Newton (x₀ = b)']].map(([m, name]) => {
    const a = $('a').value;
    try { if (m === 'newt') $('a').value = $('b').value; const r = m === 'regula' ? solve(m) : equation(m); return [name, r.msg]; }
    catch (e) { return [name, e.message]; } finally { $('a').value = a; }
  });
  table(['Méthode', 'Résultat'], rows); $('msg').textContent = 'Comparaison pour f(x) = ' + f; $('msg').className = 'msg';
};
$('cc').onclick = () => navigator.clipboard.writeText(DOCS[$('m').value].c).then(() => $('msg').textContent = 'Code C copié.', () => $('msg').textContent = 'Copie refusée par le navigateur.');
$('csv').onclick = () => {
  const s = [...$('t').rows].map(r => [...r.cells].map(c => '"' + c.textContent.replace(/"/g, '""') + '"').join(';')).join('\n');
  if (!s) return;
  const l = document.createElement('a'); l.href = URL.createObjectURL(new Blob(['\ufeff' + s], { type: 'text/csv' })); l.download = 'resultats.csv'; l.click();
};
