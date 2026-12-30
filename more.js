'use strict';
const MORE = { gsp: 'Gauss sans pivot', gpt: 'Gauss à pivot total', nl: 'Approximation quelconque (Gauss-Newton)', der: 'Dérivation numérique', cn: 'Crank-Nicolson', peano: 'Noyau de Peano' };
const Q = { rg: 0, rd: 0, mil: 1, trap: 1, simp: 3, boole: 5, wed: 7 };

/* A|b : mode false = sans pivot, true = pivot total */
function gaussX(rows, total) {
  const M = rows.map(r => r.slice()), n = M.length, ord = [...Array(n).keys()];
  if (M.some(r => r.length !== n + 1)) err('Il faut n lignes de n+1 nombres.');
  for (let k = 0; k < n; k++) {
    if (total) {
      let pi = k, pj = k;
      for (let i = k; i < n; i++) for (let j = k; j < n; j++) if (Math.abs(M[i][j]) > Math.abs(M[pi][pj])) { pi = i; pj = j; }
      [M[k], M[pi]] = [M[pi], M[k]];
      M.forEach(r => [r[k], r[pj]] = [r[pj], r[k]]); [ord[k], ord[pj]] = [ord[pj], ord[k]];
    }
    if (Math.abs(M[k][k]) < 1e-12) err(total ? 'Matrice singulière.' : 'Pivot nul : utilisez un pivot.');
    for (let i = k + 1; i < n; i++) { const c = M[i][k] / M[k][k]; M[i] = M[i].map((v, j) => v - c * M[k][j]); }
  }
  const z = Array(n), x = Array(n);
  for (let i = n - 1; i >= 0; i--) { let s = M[i][n]; for (let j = i + 1; j < n; j++) s -= M[i][j] * z[j]; z[i] = s / M[i][i]; }
  ord.forEach((v, i) => x[v] = z[i]);
  return x;
}
/* Gauss-Newton : (JᵗJ) Δ = Jᵗ(y − g), pas réduit si l'erreur augmente */
function fit(g, pts, start) {
  const n = start.length, set = a => ['P', 'Q', 'R'].forEach((k, i) => window[k] = a[i] ?? 0);
  const val = (a, x) => { set(a); return g(x); };
  const cost = a => pts.reduce((s, [x, y]) => s + (y - val(a, x)) ** 2, 0);
  let a = start.slice();
  for (let it = 0; it < 100; it++) {
    const J = pts.map(([x]) => a.map((v, k) => { const h = 1e-6 * Math.max(1, Math.abs(v)), u = a.slice(), l = a.slice(); u[k] += h; l[k] -= h; return (val(u, x) - val(l, x)) / (2 * h); }));
    const res = pts.map(([x, y]) => y - val(a, x));
    const d = gaussX(a.map((_, i) => [...a.map((_, j) => J.reduce((s, r) => s + r[i] * r[j], 0)), J.reduce((s, r, m) => s + r[i] * res[m], 0)]), true);
    let t = 1, next = a.map((v, i) => v + d[i]);
    while (!(cost(next) <= cost(a)) && t > 1e-6) { t /= 2; next = a.map((v, i) => v + t * d[i]); }
    if (!(cost(next) <= cost(a))) next = a;
    const step = Math.max(...next.map((v, i) => Math.abs(v - a[i]))); a = next;
    if (step < 1e-9) { set(a); return { a, sse: cost(a) }; }
  }
  err('Gauss-Newton ne converge pas : changez les valeurs initiales.');
}
function kernel(m, a, b) {
  const N = Q[m], w = W[m], xs = w ? w.map((_, i) => a + i * (b - a) / (w.length - 1)) : [(a + b) / 2];
  const plus = u => u > 0 ? u ** N : 0;
  return t => (b - t) ** (N + 1) / (N + 1) - (b - a) * xs.reduce((s, x, i) => s + (w ? w[i] : 1) * plus(x - t), 0);
}
const fl = (x, y) => `flowchart TD\n  A[Début] --> B["${x}"]\n  B --> C["${y}"]\n  C --> D[Afficher le résultat]`;
const gc = total => `int gauss(int n, double M[n][n+1], double x[]) {\n  int ord[n]; double z[n];\n  for (int i = 0; i < n; i++) ord[i] = i;\n  for (int k = 0; k < n; k++) {\n${total ? `    int pi = k, pj = k;\n    for (int i = k; i < n; i++) for (int j = k; j < n; j++)\n      if (fabs(M[i][j]) > fabs(M[pi][pj])) { pi = i; pj = j; }\n    for (int j = 0; j <= n; j++) { double t = M[k][j]; M[k][j] = M[pi][j]; M[pi][j] = t; }\n    for (int i = 0; i < n; i++) { double t = M[i][k]; M[i][k] = M[i][pj]; M[i][pj] = t; }\n    int o = ord[k]; ord[k] = ord[pj]; ord[pj] = o;\n` : ''}    if (fabs(M[k][k]) < 1e-12) return 0;\n    for (int i = k+1; i < n; i++) {\n      double c = M[i][k]/M[k][k];\n      for (int j = k; j <= n; j++) M[i][j] -= c*M[k][j];\n    }\n  }\n  for (int i = n-1; i >= 0; i--) {\n    double s = M[i][n];\n    for (int j = i+1; j < n; j++) s -= M[i][j]*z[j];\n    z[i] = s/M[i][i];\n  }\n  for (int i = 0; i < n; i++) x[ord[i]] = z[i];\n  return 1;\n}`;
for (const k of ['gsp', 'gpt']) DOCS[k] = doc(MORE[k], 'a<sub>ij</sub> ← a<sub>ij</sub> − (a<sub>ik</sub>/a<sub>kk</sub>)·a<sub>kj</sub>, puis remontée', (k === 'gpt' ? 'À chaque étape : chercher le plus grand |a_ij| restant, permuter lignes et colonnes\n' : '') + 'Éliminer sous le pivot\nRésoudre par retour en arrière' + (k === 'gpt' ? '\nRemettre les inconnues dans l’ordre' : ''), gc(k === 'gpt'), fl(k === 'gpt' ? 'Pivot total puis élimination' : 'Élimination sans permutation', 'Retour en arrière'));
DOCS.nl = doc(MORE.nl, 'Minimiser Σ(yᵢ − g(xᵢ))² : (JᵗJ)Δa = Jᵗr, a ← a + Δa', 'Choisir a initial\nRépéter\n  r ← y − g(x, a) ; J ← dérivées de g\n  Résoudre (JᵗJ)Δ = Jᵗr ; a ← a + Δ\njusqu’à Δ petit', '/* exemple du cours : g(x) = a0*sqrt(x) + a1 (lineaire en a0, a1) */\nvoid ajuster(double x[], double y[], int n, double *a0, double *a1) {\n  double s = 0, u = 0, v = 0, w = 0;\n  for (int i = 0; i < n; i++) {\n    double r = sqrt(x[i]);\n    s += x[i]; u += r; v += r*y[i]; w += y[i];\n  }\n  double det = s*n - u*u;\n  *a0 = (v*n - u*w)/det; *a1 = (s*w - u*v)/det;\n}', fl('Paramètres initiaux', 'Corriger les paramètres jusqu’à convergence'));
DOCS.der = doc(MORE.der, 'Progressive (f(x+h)−f(x))/h ; rétrograde (f(x)−f(x−h))/h ; centrée (f(x+h)−f(x−h))/(2h)', 'Lire x, h\nCalculer les trois différences finies', 'void deriver(double (*f)(double), double x, double h, double d[3]) {\n  d[0] = (f(x+h) - f(x))/h;\n  d[1] = (f(x) - f(x-h))/h;\n  d[2] = (f(x+h) - f(x-h))/(2*h);\n}', fl('Lire x et h', 'Différences progressive, rétrograde, centrée'));
DOCS.cn = doc(MORE.cn, 'yₙ₊₁ = yₙ + h/2·(f(tₙ,yₙ) + f(tₙ₊₁,yₙ₊₁)), implicite, résolu par Newton', 'Pour chaque pas\n  résoudre z − y − h/2·(f(t,y) + f(t+h,z)) = 0 par Newton\n  y ← z', 'double crank(double (*f)(double,double), double a, double b, double y, int n) {\n  double h = (b-a)/n;\n  for (int i = 0; i < n; i++) {\n    double t = a + i*h, z = y, c = y + h/2*f(t,y);\n    for (int k = 0; k < 50; k++) {\n      double G = z - c - h/2*f(t+h,z);\n      double d = 1 - h/2*(f(t+h,z+1e-6) - f(t+h,z-1e-6))/2e-6;\n      z -= G/d;\n      if (fabs(G/d) < 1e-12) break;\n    }\n    y = z;\n  }\n  return y;\n}', fl('y = y0, h = (b-a)/n', 'Résoudre chaque pas implicite par Newton'));
DOCS.peano = doc(MORE.peano, 'K<sub>N</sub>(t) = E((x−t)<sub>+</sub><sup>N</sup>) ; E(f) = (1/N!)∫K<sub>N</sub>(t)f<sup>(N+1)</sup>(t)dt', 'Choisir la formule (ordre N)\nK(t) ← (b−t)^(N+1)/(N+1) − (b−a) Σ wᵢ (ξᵢ−t)₊^N', '/* formule des trapezes, N = 1 */\ndouble K(double t, double a, double b) {\n  return (b-t)*(b-t)/2 - (b-a)/2*(b-t);\n}', fl('Choisir la formule', 'Calculer K(t) sur l’intervalle'));

/* Interface */
const grp = document.createElement('optgroup'); grp.label = 'Compléments du cours';
for (const [k, t] of Object.entries(MORE)) grp.append(new Option(t, k));
$('m').append(grp);
$('go').insertAdjacentHTML('beforebegin', `<div id="xnl"><label>Modèle g(x) avec paramètres p, q, r</label><input id="model" value="p*sqrt(x)+q"><label>Valeurs initiales (1 à 3)</label><input id="p0" value="1 1"></div><div id="xpe"><label>Formule de quadrature</label><select id="qm">${Object.keys(Q).map(k => `<option value="${k}">${INT[k]}</option>`).join('')}</select></div>`);
$('mat').insertAdjacentHTML('afterend', '<div id="grid"></div><button type="button" id="add" class="btn-ghost">+ inconnue</button> <button type="button" id="del" class="btn-ghost">− inconnue</button>');
const cells = () => $('mat').value.trim().split('\n').map(l => l.trim().split(/[\s;]+/));
function grid(M = cells()) {
  const n = M.length, box = $('grid'); box.textContent = ''; box.style.gridTemplateColumns = `repeat(${n + 1}, minmax(52px, 1fr))`;
  M.forEach((r, i) => Array.from({ length: n + 1 }, (_, j) => {
    const c = document.createElement('input'); c.value = r[j] ?? '0'; c.ariaLabel = j < n ? `a ${i+1},${j+1}` : `b ${i+1}`;
    c.oninput = () => { const v = [...box.children].map(e => e.value.trim() || '0'); $('mat').value = M.map((_, k) => v.slice(k * (n + 1), (k + 1) * (n + 1)).join(' ')).join('\n'); };
    box.append(c);
  }));
  $('mat').hidden = true;
}
const resize = d => { const M = cells(), n = M.length + d; if (n < 1 || n > 10) return;
  const R = Array.from({ length: n }, (_, i) => Array.from({ length: n + 1 }, (_, j) => (j === n ? M[i]?.[M.length] : j < M.length ? M[i]?.[j] : null) ?? (i === j ? '1' : '0')));
  $('mat').value = R.map(r => r.join(' ')).join('\n'); grid(); };
$('add').onclick = () => resize(1); $('del').onclick = () => resize(-1);
const prevUi = ui;
ui = function () {
  prevUi();
  const m = $('m').value;
  $('xnl').hidden = m !== 'nl'; $('xpe').hidden = m !== 'peano';
  if (m === 'gsp' || m === 'gpt') { $('sys').hidden = false; $('eq').hidden = true; }
  if (m === 'nl') { $('interp').hidden = false; $('eq').hidden = true; }
  if (['der', 'cn', 'peano'].includes(m)) {
    $('eq').hidden = false; $('db').hidden = false; $('dn').hidden = m !== 'cn'; $('dy').hidden = m !== 'cn';
    $('la').textContent = m === 'der' ? 'x' : 'a'; $('lb').textContent = m === 'der' ? 'pas h' : 'b';
  }
  if (m === 'cn') document.querySelector('label[for="f"]').textContent = 'f(t, y) : écrire x pour t';
  if (!$('sys').hidden) grid();
};
$('m').onchange = ui; ui();
function solveMore(m) {
  if (m === 'gsp' || m === 'gpt') { const x = gaussX(cells().map(r => r.map(num)), m === 'gpt'); return { msg: 'Solution trouvée', head: ['i', 'xᵢ'], rows: x.map((v, i) => [i + 1, v]) }; }
  if (m === 'nl') {
    const start = $('p0').value.trim().split(/\s+/).map(num), pts = points(), g = compile($('model').value);
    if (start.length > 3 || pts.length < start.length) err('1 à 3 paramètres, et au moins autant de points.');
    const r = fit(g, pts, start), X = pts.map(p => p[0]);
    return { msg: 'Somme des carrés des écarts : ' + fmt(r.sse), head: ['paramètre', 'valeur'], rows: r.a.map((v, i) => ['pqr'[i], v]), plot: [g, Math.min(...X), Math.max(...X)] };
  }
  const a = num($('a').value), b = num($('b').value);
  if (m === 'peano') {
    if (!(b > a)) err('Il faut a < b.');
    const q = $('qm').value, K = kernel(q, a, b);
    return { msg: 'Noyau K' + Q[q] + ' tracé sur [a, b]', head: ['t', 'K(t)'], rows: Array.from({ length: 11 }, (_, i) => { const t = a + i * (b - a) / 10; return [t, K(t)]; }), plot: [K, a, b] };
  }
  const f = compile($('f').value), ok = v => isFinite(v) ? v : err('Valeur non définie.');
  if (m === 'der') { if (!b) err('h doit être non nul.'); const u = ok(f(a + b)), c = ok(f(a)), l = ok(f(a - b));
    return { msg: 'Dérivée en x = ' + fmt(a), head: ['différence', 'valeur'], rows: [['progressive', (u - c) / b], ['rétrograde', (c - l) / b], ['centrée', (u - l) / (2 * b)]] }; }
  const n = num($('n').value); if (!Number.isInteger(n) || n < 1 || n > 10000) err('n entier entre 1 et 10000.');
  const h = (b - a) / n, F = (t, y) => { window.Y = y; return ok(f(t)); };
  let y = num($('y0').value); const rows = [[0, a, y]];
  for (let i = 0; i < n; i++) {
    const t = a + i * h, c = y + h / 2 * F(t, y); let z = y, d, k = 0;
    do { d = (z - c - h / 2 * F(t + h, z)) / (1 - h / 2 * (F(t + h, z + 1e-6) - F(t + h, z - 1e-6)) / 2e-6); z = ok(z - d); } while (Math.abs(d) > 1e-12 && ++k < 50);
    if (k >= 50) err('Newton ne converge pas : augmentez n.');
    y = z; rows.push([i + 1, t + h, y]);
  }
  return { msg: 'y(' + fmt(b) + ') ≈ ' + fmt(y), head: ['i', 't', 'y'], rows };
}
const prevGo = $('go').onclick;
$('go').onclick = () => {
  const m = $('m').value; if (!(m in MORE)) return prevGo();
  $('cv').hidden = true; $('c').hidden = true; $('extra').hidden = true; $('t').textContent = '';
  try { EPS = num($('eps').value); const r = solveMore(m); $('msg').textContent = r.msg; $('msg').className = 'msg success'; table(r.head, r.rows); if (r.plot) plot(r.plot, [], null); }
  catch (e) { $('msg').textContent = e.message; $('msg').className = 'msg error'; }
};
