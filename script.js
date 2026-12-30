/* AlgoNum 300 — Version complète
   Méthodes + Documentation (pseudo-code, C, organigramme, formules)
   Vérification mathématique effectuée pour chaque algorithme.
*/

const $ = id => document.getElementById(id);
let EPS = 1e-8;
let MAX_EQ = 200;
let MAX_SYS = 500;

/* ========== Parseur ========== */
function compile(src) {
  const s = src.toLowerCase().replace(/,/g, '.').replace(/\s/g, '');
  const tk = s.match(/\d+(?:\.\d+)?(?:e[+-]?\d+)?|[a-z]+|./g) || [];
  let i = 0;
  const F = { sin: Math.sin, cos: Math.cos, tan: Math.tan, exp: Math.exp, ln: Math.log, log: Math.log10, sqrt: Math.sqrt, abs: Math.abs };
  const fail = () => { throw Error('Expression non reconnue : « ' + src + ' »'); };
  const expr = () => { let l = term(); while (tk[i] === '+' || tk[i] === '-') { const o = tk[i++], p = l, r = term(); l = o === '+' ? x => p(x) + r(x) : x => p(x) - r(x); } return l; };
  const term = () => { let l = un(); while (tk[i] === '*' || tk[i] === '/') { const o = tk[i++], p = l, r = un(); l = o === '*' ? x => p(x) * r(x) : x => p(x) / r(x); } return l; };
  const un = () => { if (tk[i] === '-') { i++; const v = un(); return x => -v(x); } if (tk[i] === '+') { i++; return un(); } const b = atom(); if (tk[i] === '^') { i++; const p = un(); return x => Math.pow(b(x), p(x)); } return b; };
  const par = () => { if (tk[i++] !== '(') fail(); const v = expr(); if (tk[i++] !== ')') fail(); return v; };
  const atom = () => {
    const t = tk[i]; if (t === '(') return par(); i++;
    if (t === 'x') return x => x; if (t === 'y') return () => window.Y; if (t === 'p' || t === 'q' || t === 'r') return () => window[t.toUpperCase()]; if (t === 'pi') return () => Math.PI; if (t === 'e') return () => Math.E;
    if (Object.prototype.hasOwnProperty.call(F, t)) { const g = F[t], v = par(); return x => g(v(x)); }
    if (t !== undefined && t !== '' && !Number.isNaN(Number(t))) { const n = Number(t); return () => n; }
    fail();
  };
  const r = expr(); if (i < tk.length) fail(); return r;
}
const num = s => { const v = compile(s)(NaN); if (!isFinite(v)) throw Error('Nombre invalide : « ' + s + ' »'); return v; };
const fmt = v => { if (!isFinite(v)) return String(v); if (Number.isInteger(v) && Math.abs(v) < 1e12) return String(v); return (+v.toPrecision(10)).toString(); };
const err = m => { throw Error(m); };

/* ========== Utilitaires ========== */
function matCopy(M) { return M.map(r => r.slice()); }
function residual(A, x, B) {
  let maxR = 0;
  for (let i = 0; i < A.length; i++) {
    let s = 0; for (let j = 0; j < A.length; j++) s += A[i][j] * x[j];
    maxR = Math.max(maxR, Math.abs(s - B[i]));
  }
  return maxR;
}
function isDiagonallyDominant(A) {
  for (let i = 0; i < A.length; i++) {
    let off = 0; for (let j = 0; j < A.length; j++) if (j !== i) off += Math.abs(A[i][j]);
    if (Math.abs(A[i][i]) < off - 1e-14) return false;
  }
  return true;
}
function fmtMat(M, title) {
  return (title ? title + '\n' : '') + M.map(r => r.map(v => fmt(v).padStart(12)).join(' ')).join('\n');
}

/* ========== Équations ========== */
function equation(m) {
  const f = compile($('f').value);
  const a0 = num($('a').value);
  const rows = [];
  const ev = x => { const v = f(x); return isFinite(v) ? v : err('f non définie en x = ' + fmt(x)); };
  let roots = [], lo = a0, hi = a0 + 1;
  let head = ['k', 'x', 'f(x)', '|Δx|'];
  const done = (x, k) => ({ msg: 'Racine ≈ ' + fmt(x) + ' (' + k + ' itérations)', roots: [x], success: true });
  let res = null;

  if (m === 'newt') {
    let x = a0;
    for (let k = 1; k <= MAX_EQ && !res; k++) {
      const h = 1e-7 * Math.max(1, Math.abs(x));
      const d = (ev(x + h) - ev(x - h)) / (2 * h);
      if (Math.abs(d) < 1e-14) err('Dérivée nulle en x = ' + fmt(x));
      const y = x - ev(x) / d;
      const dx = Math.abs(y - x);
      rows.push([k, y, ev(y), dx]);
      if (dx <= EPS || Math.abs(ev(y)) <= EPS) res = done(y, k);
      x = y;
    }
    lo = x - 2; hi = x + 2;
  } else {
    const b0 = num($('b').value); hi = b0; lo = a0;
    if (m === 'bal') {
      const n = Math.round(num($('n').value));
      if (!Number.isInteger(n) || n < 1 || n > 100000 || b0 <= a0) err('a < b et 1 ≤ n ≤ 100000 requis.');
      head = ['#', 'Début', 'Fin', 'Approx'];
      const h = (b0 - a0) / n;
      for (let i = 0; i < n; i++) {
        const x = a0 + i * h, y = a0 + (i + 1) * h;
        const u = ev(x), v = ev(y);
        if (Math.abs(u) <= EPS) { roots.push(x); rows.push([roots.length, x, x, x]); }
        else if (u * v < 0) { const mid = (x + y) / 2; roots.push(mid); rows.push([roots.length, x, y, mid]); }
      }
      if (Math.abs(ev(b0)) <= EPS) { roots.push(b0); rows.push([roots.length, b0, b0, b0]); }
      res = { msg: roots.length ? roots.length + ' changement(s) de signe détecté(s).' : 'Aucun changement de signe.', roots, success: roots.length > 0 };
    } else if (m === 'dich') {
      let l = a0, r = b0;
      if (Math.abs(ev(l)) <= EPS) res = done(l, 0);
      else if (Math.abs(ev(r)) <= EPS) res = done(r, 0);
      else if (ev(l) * ev(r) > 0) err('f(a) et f(b) même signe.');
      for (let k = 1; k <= MAX_EQ && !res; k++) {
        const c = (l + r) / 2, vc = ev(c), errAbs = Math.abs(r - l) / 2;
        rows.push([k, c, vc, errAbs]);
        if (Math.abs(vc) <= EPS || errAbs <= EPS) res = done(c, k);
        else if (ev(l) * vc < 0) r = c; else l = c;
      }
    } else { // sécante
      let u = a0, v = b0;
      for (let k = 1; k <= MAX_EQ && !res; k++) {
        const p = ev(u), q = ev(v);
        if (Math.abs(p - q) < 1e-14) err('Sécante horizontale.');
        const w = (q * u - p * v) / (q - p), dx = Math.abs(w - v);
        rows.push([k, w, ev(w), dx]);
        if (dx <= EPS || Math.abs(ev(w)) <= EPS) res = done(w, k);
        u = v; v = w;
      }
      lo = Math.min(a0, b0, v) - 0.5; hi = Math.max(a0, b0, v) + 0.5;
    }
  }
  if (!res) err('Pas de convergence après ' + MAX_EQ + ' itérations.');
  return { ...res, head, rows, plot: [f, Math.min(lo, hi), Math.max(lo, hi)] };
}

/* ========== Systèmes ========== */
function systeme(m) {
  const lines = $('mat').value.trim().split('\n').filter(l => l.trim());
  if (!lines.length) err('Matrice vide.');
  const M = lines.map(l => l.trim().split(/\s+/).map(num));
  const n = M.length;
  if (M.some(r => r.length !== n + 1)) err('Chaque ligne doit avoir ' + (n + 1) + ' nombres.');
  const A0 = M.map(r => r.slice(0, n)), B0 = M.map(r => r[n]);
  const pivTol = 1e-12;
  const swapRows = (i, j) => { if (i === j) return; [M[i], M[j]] = [M[j], M[i]]; };
  const partialPivot = k => {
    let max = Math.abs(M[k][k]), piv = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(M[i][k]) > max) { max = Math.abs(M[i][k]); piv = i; }
    if (max < pivTol) err('Matrice singulière (pivot trop petit).');
    swapRows(k, piv);
  };
  const forward = (L, b) => { const y = Array(n); for (let i = 0; i < n; i++) { let s = b[i]; for (let j = 0; j < i; j++) s -= L[i][j] * y[j]; y[i] = s / L[i][i]; } return y; };
  const back = (U, b) => { const x = Array(n); for (let i = n - 1; i >= 0; i--) { let s = b[i]; for (let j = i + 1; j < n; j++) s -= U[i][j] * x[j]; x[i] = s / U[i][i]; } return x; };

  let sol = null, rows = [], head = ['Inconnue', 'Valeur'], info = '', extra = '', warn = '';

  if (m === 'gauss') {
    for (let k = 0; k < n; k++) {
      partialPivot(k);
      for (let i = k + 1; i < n; i++) {
        const c = M[i][k] / M[k][k];
        for (let j = k; j <= n; j++) M[i][j] -= c * M[k][j];
      }
    }
    sol = back(M, M.map(r => r[n]));
    extra = fmtMat(M.map(r => r.slice(0, n + 1)), 'Matrice après élimination :');
  } else if (m === 'jordan') {
    for (let k = 0; k < n; k++) {
      partialPivot(k);
      const piv = M[k][k];
      for (let j = k; j <= n; j++) M[k][j] /= piv;
      for (let i = 0; i < n; i++) {
        if (i === k) continue;
        const c = M[i][k];
        for (let j = k; j <= n; j++) M[i][j] -= c * M[k][j];
      }
    }
    sol = M.map(r => r[n]);
    extra = fmtMat(M.map(r => r.slice(0, n + 1)), 'Matrice réduite :');
  } else if (m === 'crout') {
    // Crout correct : L avec diagonale, U unitaire
    const L = Array.from({length: n}, () => Array(n).fill(0));
    const U = Array.from({length: n}, () => Array(n).fill(0));
    for (let i = 0; i < n; i++) U[i][i] = 1;
    for (let j = 0; j < n; j++) {
      for (let i = j; i < n; i++) {
        let s = A0[i][j]; for (let k = 0; k < j; k++) s -= L[i][k] * U[k][j];
        L[i][j] = s;
      }
      if (Math.abs(L[j][j]) < pivTol) err('Pivot nul (Crout).');
      for (let i = j + 1; i < n; i++) {
        let s = A0[j][i]; for (let k = 0; k < j; k++) s -= L[j][k] * U[k][i];
        U[j][i] = s / L[j][j];
      }
    }
    sol = back(U, forward(L, B0));
    extra = fmtMat(L, 'L (Crout) :') + '\n\n' + fmtMat(U, 'U (unitaire) :');
  } else if (m === 'chol') {
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++)
      if (Math.abs(A0[i][j] - A0[j][i]) > 1e-10) err('Matrice non symétrique.');
    const L = Array.from({length: n}, () => Array(n).fill(0));
    for (let j = 0; j < n; j++) {
      let s = A0[j][j]; for (let k = 0; k < j; k++) s -= L[j][k] ** 2;
      if (s <= 1e-12) err('Matrice non définie positive.');
      L[j][j] = Math.sqrt(s);
      for (let i = j + 1; i < n; i++) {
        let t = A0[i][j]; for (let k = 0; k < j; k++) t -= L[i][k] * L[j][k];
        L[i][j] = t / L[j][j];
      }
    }
    const Lt = L.map((r, i) => r.map((_, j) => L[j][i]));
    sol = back(Lt, forward(L, B0));
    extra = fmtMat(L, 'L (Cholesky) :');
  } else {
    for (let i = 0; i < n; i++) if (Math.abs(A0[i][i]) < pivTol) err('Diagonale nulle.');
    if (!isDiagonallyDominant(A0)) warn = '⚠ Matrice non diagonalement dominante. Convergence non garantie.';
    head = ['k', ...Array.from({length: n}, (_, i) => 'x' + (i + 1)), 'erreur'];
    const x = Array(n).fill(0);
    let converged = false;
    for (let k = 1; k <= MAX_SYS && !converged; k++) {
      const old = x.slice(); let e = 0;
      for (let i = 0; i < n; i++) {
        const src = m === 'jac' ? old : x;
        let s = B0[i]; for (let j = 0; j < n; j++) if (j !== i) s -= A0[i][j] * src[j];
        x[i] = s / A0[i][i];
        e = Math.max(e, Math.abs(x[i] - old[i]));
      }
      if (x.some(v => !isFinite(v))) break;
      rows.push([k, ...x.map(v => +v), e]);
      if (e <= EPS) { sol = x.slice(); info = ' (' + k + ' itérations)'; converged = true; }
    }
    if (!sol) err('Pas de convergence après ' + MAX_SYS + ' itérations.');
  }

  if (sol.some(v => !isFinite(v))) err('Valeurs non finies.');
  const resNorm = residual(A0, sol, B0);
  if (!rows.length) rows = sol.map((v, i) => ['x' + (i + 1), v]);
  let msg = 'Solution' + info + ' :\n' + sol.map((v, i) => 'x' + (i + 1) + ' = ' + fmt(v)).join('\n');
  msg += '\n\nRésidu max |Ax − b| ≈ ' + fmt(resNorm);
  if (warn) msg = warn + '\n\n' + msg;
  return { msg, head, rows, extra, success: resNorm < 1e-6, warn: !!warn };
}

/* ========== Lagrange ========== */
function lagrange() {
  const raw = $('pts').value.trim().split('\n').filter(l => l.trim());
  if (raw.length < 2) err('Au moins 2 points requis.');
  const xs = [], ys = [];
  for (const line of raw) {
    const p = line.trim().split(/\s+/);
    if (p.length < 2) err('Format invalide : ' + line);
    xs.push(num(p[0])); ys.push(num(p[1]));
  }
  const n = xs.length - 1;
  for (let i = 0; i <= n; i++) for (let j = i + 1; j <= n; j++)
    if (Math.abs(xs[i] - xs[j]) < 1e-14) err('Abscisses non distinctes.');
  const w = Array(n + 1);
  for (let i = 0; i <= n; i++) {
    let p = 1; for (let j = 0; j <= n; j++) if (j !== i) p *= (xs[i] - xs[j]);
    w[i] = 1 / p;
  }
  function P(x) {
    for (let i = 0; i <= n; i++) if (Math.abs(x - xs[i]) < 1e-14) return ys[i];
    let num = 0, den = 0;
    for (let i = 0; i <= n; i++) { const t = w[i] / (x - xs[i]); num += t * ys[i]; den += t; }
    return num / den;
  }
  const xeval = num($('xeval').value);
  const pval = P(xeval);
  const rows = [], head = ['i', 'xᵢ', 'yᵢ', 'wᵢ'];
  for (let i = 0; i <= n; i++) rows.push([i, xs[i], ys[i], w[i]]);
  let maxErr = 0; for (let i = 0; i <= n; i++) maxErr = Math.max(maxErr, Math.abs(P(xs[i]) - ys[i]));
  const xmin = Math.min(...xs), xmax = Math.max(...xs);
  const margin = (xmax - xmin) * 0.15 || 1;
  let msg = 'Polynôme de Lagrange de degré ≤ ' + n + '\nP(' + fmt(xeval) + ') ≈ ' + fmt(pval);
  msg += '\n\nVérification nœuds : max |P(xᵢ)−yᵢ| ≈ ' + fmt(maxErr);
  let extra = 'ℓᵢ(' + fmt(xeval) + ') :\n';
  for (let i = 0; i <= n; i++) {
    let ell = 1; for (let j = 0; j <= n; j++) if (j !== i) ell *= (xeval - xs[j]) / (xs[i] - xs[j]);
    extra += 'ℓ' + i + ' = ' + fmt(ell) + '\n';
  }
  return { msg, head, rows, extra, success: maxErr < 1e-8, plot: [P, xmin - margin, xmax + margin], points: xs.map((x, i) => [x, ys[i]]) };
}

/* ========== Graphique ========== */
function plot(data, roots = [], points = null) {
  const [f, a, b] = data;
  const c = $('c'); c.hidden = false;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const W = c.width = Math.floor(c.clientWidth * dpr);
  const H = c.height = Math.floor(300 * dpr);
  const g = c.getContext('2d');
  const col = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
  const N = 600, ys = [];
  for (let i = 0; i <= N; i++) { try { ys.push(f(a + (b - a) * i / N)); } catch { ys.push(NaN); } }
  const fin = ys.filter(isFinite);
  let yLo = Math.min(0, ...fin), yHi = Math.max(0, ...fin);
  if (points) for (const [, y] of points) if (isFinite(y)) { yLo = Math.min(yLo, y); yHi = Math.max(yHi, y); }
  if (yHi === yLo) { yHi++; yLo--; }
  const pad = (yHi - yLo) * 0.12; yLo -= pad; yHi += pad;
  const X = x => ((x - a) / (b - a)) * (W - 40) + 20;
  const Y = y => H - 30 - ((y - yLo) / (yHi - yLo)) * (H - 50);
  g.fillStyle = col('--bg'); g.fillRect(0, 0, W, H);
  g.strokeStyle = col('--grid'); g.lineWidth = 1;
  for (let i = 0; i <= 5; i++) { const yy = 25 + i * (H - 50) / 5; g.beginPath(); g.moveTo(20, yy); g.lineTo(W - 20, yy); g.stroke(); }
  g.strokeStyle = col('--ink'); g.lineWidth = 1.5 * dpr; g.globalAlpha = 0.5;
  g.beginPath(); g.moveTo(20, Y(0)); g.lineTo(W - 20, Y(0)); g.stroke(); g.globalAlpha = 1;
  g.strokeStyle = col('--accent'); g.lineWidth = 2.5 * dpr; g.beginPath();
  let pen = false;
  ys.forEach((y, i) => { if (!isFinite(y)) { pen = false; return; } const px = 20 + (i / N) * (W - 40), py = Y(y); if (pen) g.lineTo(px, py); else g.moveTo(px, py); pen = true; });
  g.stroke();
  if (points) { g.fillStyle = col('--root'); points.forEach(([px, py]) => { g.beginPath(); g.arc(X(px), Y(py), 6 * dpr, 0, 7); g.fill(); }); }
  else if (roots) { g.fillStyle = col('--root'); roots.forEach(r => { if (r >= a && r <= b) { g.beginPath(); g.arc(X(r), Y(0), 6 * dpr, 0, 7); g.fill(); } }); }
  g.fillStyle = col('--ink'); g.font = (12 * dpr) + 'px system-ui'; g.textAlign = 'left'; g.fillText(fmt(a), 22, H - 8); g.textAlign = 'right'; g.fillText(fmt(b), W - 22, H - 8);
}

/* ========== Documentation des algorithmes ========== */
const DOCS = {
  bal: {
    title: 'Balayage (scan de signes)',
    math: `<h3>Principe</h3><p>On découpe [a,b] en n sous-intervalles de largeur h = (b−a)/n. Pour chaque sous-intervalle [xᵢ, xᵢ₊₁], on teste le produit f(xᵢ)·f(xᵢ₊₁). Un changement de signe indique la présence d’au moins une racine (théorème des valeurs intermédiaires).</p><p>Approximation : milieu du sous-intervalle.</p>`,
    pseudo: `Algorithme Balayage(f, a, b, n)
  h ← (b − a) / n
  racines ← liste vide
  Pour i de 0 à n−1 faire
    x ← a + i·h
    y ← a + (i+1)·h
    Si f(x) = 0 alors ajouter x aux racines
    Sinon si f(x)·f(y) < 0 alors
      ajouter (x+y)/2 aux racines
    Fin Si
  Fin Pour
  Retourner racines`,
    c: `void balayage(double (*f)(double), double a, double b, int n) {
  double h = (b - a) / n;
  for (int i = 0; i < n; i++) {
    double x = a + i * h;
    double y = a + (i + 1) * h;
    if (fabs(f(x)) < 1e-12) printf("Racine exacte : %g\\n", x);
    else if (f(x) * f(y) < 0)
      printf("Changement de signe dans [%g, %g] → approx %g\\n", x, y, (x+y)/2);
  }
  if (fabs(f(b)) < 1e-12) printf("Racine exacte : %g\\n", b);
}`,
    flow: `flowchart TD
  A["Début"] --> B["h = (b-a)/n"]
  B --> C["i = 0"]
  C --> D{"i < n ?"}
  D -->|Oui| E["x = a + i*h<br>y = a + (i+1)*h"]
  E --> F{"f(x)*f(y) < 0<br>ou f(x)=0 ?"}
  F -->|Oui| G["Enregistrer racine"]
  F -->|Non| H["i = i+1"]
  G --> H
  H --> D
  D -->|Non| I["Afficher racines"]
  I --> J["Fin"]`
  },
  dich: {
    title: 'Dichotomie (Bisection)',
    math: `<h3>Principe</h3><p>On part d’un intervalle [a,b] tel que f(a)·f(b) < 0. On calcule le milieu c = (a+b)/2. Selon le signe de f(c), on réduit l’intervalle de moitié. Convergence garantie et linéaire (erreur divisée par 2 à chaque itération).</p>`,
    pseudo: `Algorithme Dichotomie(f, a, b, ε)
  Si f(a)·f(b) > 0 alors Erreur
  Tant que |b − a|/2 > ε faire
    c ← (a + b) / 2
    Si f(c) = 0 alors Retourner c
    Si f(a)·f(c) < 0 alors b ← c
    Sinon a ← c
  Fin Tant que
  Retourner (a + b) / 2`,
    c: `double dichotomie(double (*f)(double), double a, double b, double eps) {
  if (f(a) * f(b) > 0) { printf("Même signe\\n"); return NAN; }
  while (fabs(b - a) / 2 > eps) {
    double c = (a + b) / 2.0;
    if (fabs(f(c)) < eps) return c;
    if (f(a) * f(c) < 0) b = c; else a = c;
  }
  return (a + b) / 2.0;
}`,
    flow: `flowchart TD
  A["Début"] --> B{"f(a)*f(b) < 0 ?"}
  B -->|Non| E["Erreur"]
  B -->|Oui| C["c = (a+b)/2"]
  C --> D{"|b-a|/2 ≤ ε ou f(c)=0 ?"}
  D -->|Oui| F["Retourner c"]
  D -->|Non| G{"f(a)*f(c) < 0 ?"}
  G -->|Oui| H["b = c"]
  G -->|Non| I["a = c"]
  H --> C
  I --> C`
  },
  newt: {
    title: 'Newton-Raphson',
    math: `<h3>Formule</h3><p>x<sub>k+1</sub> = x<sub>k</sub> − f(x<sub>k</sub>) / f'(x<sub>k</sub>)</p><p>Convergence quadratique si f' ≠ 0 et x₀ assez proche de la racine. Ici la dérivée est approximée numériquement.</p>`,
    pseudo: `Algorithme Newton(f, x0, ε, max)
  x ← x0
  Pour k de 1 à max faire
    h ← 1e-7 * max(1, |x|)
    df ← (f(x+h) − f(x−h)) / (2h)
    Si df ≈ 0 alors Erreur
    x_new ← x − f(x) / df
    Si |x_new − x| ≤ ε alors Retourner x_new
    x ← x_new
  Fin Pour
  Échec`,
    c: `double newton(double (*f)(double), double x0, double eps, int maxit) {
  double x = x0;
  for (int k = 1; k <= maxit; k++) {
    double h = 1e-7 * fmax(1.0, fabs(x));
    double df = (f(x+h) - f(x-h)) / (2*h);
    if (fabs(df) < 1e-14) return NAN;
    double xnew = x - f(x) / df;
    if (fabs(xnew - x) <= eps) return xnew;
    x = xnew;
  }
  return NAN;
}`,
    flow: `flowchart TD
  A["Début x = x0"] --> B["Calculer f'(x) numérique"]
  B --> C{"f' ≈ 0 ?"}
  C -->|Oui| D["Erreur"]
  C -->|Non| E["x_new = x - f(x)/f'"]
  E --> F{"|x_new - x| ≤ ε ?"}
  F -->|Oui| G["Retourner x_new"]
  F -->|Non| H{"k < max ?"}
  H -->|Oui| I["x = x_new, k++"]
  I --> B
  H -->|Non| J["Échec"]
`
  },
  sec: {
    title: 'Méthode de la sécante',
    math: `<h3>Formule</h3><p>x<sub>k+1</sub> = (x<sub>k-1</sub>·f(x<sub>k</sub>) − x<sub>k</sub>·f(x<sub>k-1</sub>)) / (f(x<sub>k</sub>) − f(x<sub>k-1</sub>))</p><p>Ne nécessite pas de dérivée. Convergence superlinéaire (ordre ≈ 1.618).</p>`,
    pseudo: `Algorithme Secante(f, x0, x1, ε, max)
  Pour k de 1 à max faire
    Si f(x1) ≈ f(x0) alors Erreur
    x2 ← (x0·f(x1) − x1·f(x0)) / (f(x1) − f(x0))
    Si |x2 − x1| ≤ ε alors Retourner x2
    x0 ← x1 ; x1 ← x2
  Fin Pour
  Échec`,
    c: `double secante(double (*f)(double), double x0, double x1, double eps, int maxit) {
  for (int k = 1; k <= maxit; k++) {
    double f0 = f(x0), f1 = f(x1);
    if (fabs(f1 - f0) < 1e-14) return NAN;
    double x2 = (x0*f1 - x1*f0) / (f1 - f0);
    if (fabs(x2 - x1) <= eps) return x2;
    x0 = x1; x1 = x2;
  }
  return NAN;
}`,
    flow: `flowchart TD
  A["Début x0, x1"] --> Z{"f(x1) ≈ f(x0) ?"}
  Z -->|Oui| G
  Z -->|Non| B["x2 = (x0*f1 - x1*f0)/(f1-f0)"]
  B --> C{"|x2-x1| ≤ ε ?"}
  C -->|Oui| D["Retourner x2"]
  C -->|Non| E["x0=x1, x1=x2"]
  E --> F{"k < max ?"}
  F -->|Oui| Z
  F -->|Non| G["Échec"]`
  },
  gauss: {
    title: 'Élimination de Gauss (pivot partiel)',
    math: `<h3>Principe</h3><p>On transforme le système en un système triangulaire supérieur par élimination successive, avec pivotement partiel pour la stabilité numérique, puis on résout par remontée.</p>`,
    pseudo: `Algorithme Gauss(A|b, n)
  Pour k de 0 à n−1 faire
    Trouver le plus grand |a_ik| pour i≥k  → pivoter
    Pour i de k+1 à n−1 faire
      c ← a_ik / a_kk
      Pour j de k à n faire
        a_ij ← a_ij − c · a_kj
  Résolution par remontée
  Retourner x`,
    c: `void gauss(double A[][N+1], int n, double x[]) {
  for (int k = 0; k < n; k++) {
    // pivot partiel
    int piv = k;
    for (int i = k+1; i < n; i++)
      if (fabs(A[i][k]) > fabs(A[piv][k])) piv = i;
    // échange lignes
    if (fabs(A[piv][k]) < 1e-12) { puts("Matrice singuliere"); return; }
    for (int j = 0; j <= n; j++) {
      double t = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = t;
    }
    for (int i = k+1; i < n; i++) {
      double c = A[i][k] / A[k][k];
      for (int j = k; j <= n; j++) A[i][j] -= c * A[k][j];
    }
  }
  // remontée
  for (int i = n-1; i >= 0; i--) {
    double s = A[i][n];
    for (int j = i+1; j < n; j++) s -= A[i][j] * x[j];
    x[i] = s / A[i][i];
  }
}`,
    flow: `flowchart TD
  A["Début"] --> B["k = 0"]
  B --> C["Pivot partiel colonne k"]
  C --> D["Élimination lignes i > k"]
  D --> E{"k < n-1 ?"}
  E -->|Oui| F["k = k+1"]
  F --> C
  E -->|Non| G["Remontée"]
  G --> H["Solution x"]
  H --> I["Fin"]`
  },
  jordan: {
    title: 'Gauss-Jordan (pivot partiel)',
    math: `<h3>Principe</h3><p>Version complète de Gauss : on réduit la matrice à la matrice identité. La solution se lit directement dans la colonne du second membre.</p>`,
    pseudo: `Algorithme GaussJordan(A|b, n)
  Pour k de 0 à n−1 faire
    Pivot partiel
    Normaliser la ligne k (diviser par a_kk)
    Pour toutes les autres lignes i ≠ k faire
      Soustraire a_ik · ligne_k
  x_i ← a_i,n
  Retourner x`,
    c: `void gauss_jordan(double A[][N+1], int n, double x[]) {
  for (int k = 0; k < n; k++) {
    // pivot partiel + normalisation + élimination complète
    int piv = k;
    for (int i = k+1; i < n; i++)
      if (fabs(A[i][k]) > fabs(A[piv][k])) piv = i;
    for (int j = 0; j <= n; j++) {
      double t = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = t;
    }
    double pivVal = A[k][k];
    for (int j = k; j <= n; j++) A[k][j] /= pivVal;
    for (int i = 0; i < n; i++) {
      if (i == k) continue;
      double c = A[i][k];
      for (int j = k; j <= n; j++) A[i][j] -= c * A[k][j];
    }
  }
  for (int i = 0; i < n; i++) x[i] = A[i][n];
}`,
    flow: `flowchart TD
  A["Début"] --> B["k = 0"]
  B --> C["Pivot partiel"]
  C --> D["Normaliser ligne k"]
  D --> E["Éliminer colonne k<br>dans toutes les autres lignes"]
  E --> F{"k < n-1 ?"}
  F -->|Oui| G["k++"]
  G --> C
  F -->|Non| H["x = colonne b"]
  H --> I["Fin"]`
  },
  crout: {
    title: 'Décomposition de Crout (LR)',
    math: `<h3>Définition</h3><p>A = L·U où L est triangulaire inférieure (avec diagonale) et U est triangulaire supérieure <strong>unitaire</strong> (1 sur la diagonale).</p><p>Attention : ce n’est pas Doolittle (qui a L unitaire).</p>`,
    pseudo: `Algorithme Crout(A, n)
  Pour j de 0 à n−1 faire
    Pour i de j à n−1 faire          // colonne de L
      L[i][j] ← A[i][j] − Σ L[i][k]·U[k][j]
    U[j][j] ← 1
    Pour i de j+1 à n−1 faire        // ligne de U
      U[j][i] ← (A[j][i] − Σ L[j][k]·U[k][i]) / L[j][j]
  Résoudre L y = b puis U x = y
  Retourner x`,
    c: `void crout(double A[][N], double b[], int n, double x[]) {
  double L[N][N] = {0}, U[N][N] = {0};
  for (int i = 0; i < n; i++) U[i][i] = 1.0;
  for (int j = 0; j < n; j++) {
    for (int i = j; i < n; i++) {
      double s = A[i][j];
      for (int k = 0; k < j; k++) s -= L[i][k] * U[k][j];
      L[i][j] = s;
    }
    for (int i = j+1; i < n; i++) {
      double s = A[j][i];
      for (int k = 0; k < j; k++) s -= L[j][k] * U[k][i];
      U[j][i] = s / L[j][j];
    }
  }
  // Ly = b puis Ux = y
  double y[N];
  for (int i = 0; i < n; i++) {
    double s = b[i];
    for (int k = 0; k < i; k++) s -= L[i][k] * y[k];
    y[i] = s / L[i][i];
  }
  for (int i = n-1; i >= 0; i--) {
    double s = y[i];
    for (int k = i+1; k < n; k++) s -= U[i][k] * x[k];
    x[i] = s; // Uii = 1
  }
}`,
    flow: `flowchart TD
  A["Début"] --> B["j = 0"]
  B --> C["Calculer colonne j de L"]
  C --> D["Calculer ligne j de U"]
  D --> E{"j < n-1 ?"}
  E -->|Oui| F["j++"]
  F --> C
  E -->|Non| G["Résoudre Ly = b"]
  G --> H["Résoudre Ux = y"]
  H --> I["Solution x"]`
  },
  chol: {
    title: 'Décomposition de Cholesky',
    math: `<h3>Conditions</h3><p>A doit être <strong>symétrique définie positive</strong>.</p><p>A = L·Lᵀ où L est triangulaire inférieure avec diagonale positive.</p>`,
    pseudo: `Algorithme Cholesky(A, n)
  Vérifier symétrie et définie positivité
  Pour j de 0 à n−1 faire
    L[j][j] ← sqrt( A[j][j] − Σ L[j][k]² )
    Pour i de j+1 à n−1 faire
      L[i][j] ← (A[i][j] − Σ L[i][k]·L[j][k]) / L[j][j]
  Résoudre L y = b puis Lᵀ x = y
  Retourner x`,
    c: `int cholesky(double A[][N], double b[], int n, double x[]) {
  double L[N][N] = {0};
  for (int j = 0; j < n; j++) {
    double s = A[j][j];
    for (int k = 0; k < j; k++) s -= L[j][k] * L[j][k];
    if (s <= 0) return -1; // pas SDP
    L[j][j] = sqrt(s);
    for (int i = j+1; i < n; i++) {
      double t = A[i][j];
      for (int k = 0; k < j; k++) t -= L[i][k] * L[j][k];
      L[i][j] = t / L[j][j];
    }
  }
  // Ly = b, L^T x = y
  double y[N];
  for (int i = 0; i < n; i++) {
    double s = b[i];
    for (int k = 0; k < i; k++) s -= L[i][k] * y[k];
    y[i] = s / L[i][i];
  }
  for (int i = n-1; i >= 0; i--) {
    double s = y[i];
    for (int k = i+1; k < n; k++) s -= L[k][i] * x[k];
    x[i] = s / L[i][i];
  }
  return 0;
}`,
    flow: `flowchart TD
  A["Début"] --> B{"A symétrique ?"}
  B -->|Non| C["Erreur"]
  B -->|Oui| D["j = 0"]
  D --> E["Ljj = sqrt(...)"]
  E --> F{"Ljj > 0 ?"}
  F -->|Non| C
  F -->|Oui| G["Calculer Lij"]
  G --> H{"j < n-1 ?"}
  H -->|Oui| I["j++"]
  I --> E
  H -->|Non| J["Ly = b puis Lᵀx = y"]
  J --> K["Solution"]`
  },
  jac: {
    title: 'Méthode de Jacobi',
    math: `<h3>Formule</h3><p>xᵢ⁽ᵏ⁺¹⁾ = (bᵢ − Σ<sub>j≠i</sub> aᵢⱼ xⱼ⁽ᵏ⁾) / aᵢᵢ</p><p>Convergence si A est strictement diagonalement dominante (ou définie positive).</p>`,
    pseudo: `Algorithme Jacobi(A, b, x0, ε, max)
  x ← x0
  Pour k de 1 à max faire
    x_old ← x
    Pour i de 0 à n−1 faire
      s ← bᵢ − Σ_{j≠i} aᵢⱼ · x_oldⱼ
      xᵢ ← s / aᵢᵢ
    Si max|xᵢ − x_oldᵢ| ≤ ε alors Retourner x
  Échec`,
    c: `int jacobi(double A[][N], double b[], double x[], int n, double eps, int maxit) {
  double xnew[N];
  for (int k = 1; k <= maxit; k++) {
    for (int i = 0; i < n; i++) {
      double s = b[i];
      for (int j = 0; j < n; j++) if (j != i) s -= A[i][j] * x[j];
      xnew[i] = s / A[i][i];
    }
    double err = 0;
    for (int i = 0; i < n; i++) {
      err = fmax(err, fabs(xnew[i] - x[i]));
      x[i] = xnew[i];
    }
    if (err <= eps) return k;
  }
  return -1;
}`,
    flow: `flowchart TD
  A["Début x = 0"] --> B["k = 1"]
  B --> C["Calculer tous les xnewᵢ<br>à partir de x_old"]
  C --> D["erreur = max|xnew - x|"]
  D --> E["x = xnew"]
  E --> F{"erreur ≤ ε ?"}
  F -->|Oui| G["Convergence"]
  F -->|Non| H{"k < max ?"}
  H -->|Oui| I["k++"]
  I --> C
  H -->|Non| J["Échec"]`
  },
  gs: {
    title: 'Gauss-Seidel',
    math: `<h3>Formule</h3><p>Identique à Jacobi, mais on utilise les nouvelles valeurs dès qu’elles sont disponibles (xⱼ⁽ᵏ⁺¹⁾ pour j < i).</p><p>Souvent plus rapide que Jacobi.</p>`,
    pseudo: `Algorithme GaussSeidel(A, b, x0, ε, max)
  x ← x0
  Pour k de 1 à max faire
    x_old ← x
    Pour i de 0 à n−1 faire
      s ← bᵢ − Σ_{j<i} aᵢⱼ·xⱼ − Σ_{j>i} aᵢⱼ·x_oldⱼ
      xᵢ ← s / aᵢᵢ
    Si max|x − x_old| ≤ ε alors Retourner x
  Échec`,
    c: `int gauss_seidel(double A[][N], double b[], double x[], int n, double eps, int maxit) {
  for (int k = 1; k <= maxit; k++) {
    double err = 0;
    for (int i = 0; i < n; i++) {
      double s = b[i], old = x[i];
      for (int j = 0; j < n; j++) if (j != i) s -= A[i][j] * x[j];
      x[i] = s / A[i][i];
      err = fmax(err, fabs(x[i] - old));
    }
    if (err <= eps) return k;
  }
  return -1;
}`,
    flow: `flowchart TD
  A["Début x = 0"] --> B["k = 1"]
  B --> C["Pour i = 0 à n-1<br>mettre à jour xᵢ immédiatement"]
  C --> D["erreur = max |Δxᵢ|"]
  D --> E{"erreur ≤ ε ?"}
  E -->|Oui| F["Convergence"]
  E -->|Non| G{"k < max ?"}
  G -->|Oui| H["k++"]
  H --> C
  G -->|Non| I["Échec"]`
  },
  lag: {
    title: 'Interpolation de Lagrange',
    math: `<h3>Formule</h3><p>P(x) = Σ yᵢ · ℓᵢ(x) &nbsp; avec &nbsp; ℓᵢ(x) = Π<sub>j≠i</sub> (x − xⱼ)/(xᵢ − xⱼ)</p><p>Forme barycentrique (plus stable) : P(x) = [Σ (wᵢ/(x−xᵢ)) yᵢ] / [Σ wᵢ/(x−xᵢ)] où wᵢ = 1 / Π<sub>j≠i</sub>(xᵢ−xⱼ)</p>`,
    pseudo: `Algorithme Lagrange(points, x)
  n ← nombre de points − 1
  Calculer les poids wᵢ = 1 / Π_{j≠i}(xᵢ − xⱼ)
  Si x = xᵢ pour un i alors Retourner yᵢ
  num ← 0 ; den ← 0
  Pour i de 0 à n faire
    t ← wᵢ / (x − xᵢ)
    num ← num + t · yᵢ
    den ← den + t
  Retourner num / den`,
    c: `double lagrange(double xs[], double ys[], int n, double x) {
  // n = nombre de points - 1
  double w[20];
  for (int i = 0; i <= n; i++) {
    double p = 1.0;
    for (int j = 0; j <= n; j++) if (j != i) p *= (xs[i] - xs[j]);
    w[i] = 1.0 / p;
  }
  for (int i = 0; i <= n; i++)
    if (fabs(x - xs[i]) < 1e-14) return ys[i];
  double num = 0, den = 0;
  for (int i = 0; i <= n; i++) {
    double t = w[i] / (x - xs[i]);
    num += t * ys[i];
    den += t;
  }
  return num / den;
}`,
    flow: `flowchart TD
  A["Début"] --> B["Calculer poids wᵢ"]
  B --> C{"x est un nœud ?"}
  C -->|Oui| D["Retourner yᵢ"]
  C -->|Non| E["num = 0, den = 0"]
  E --> F["Pour chaque i<br>t = wᵢ/(x-xᵢ)"]
  F --> G["num += t·yᵢ<br>den += t"]
  G --> H["P = num/den"]
  H --> I["Fin"]`
  }
};

/* ========== Interface ========== */
function ui() {
  const m = $('m').value;
  const isEq = ['bal','dich','newt','sec'].includes(m);
  const isSys = ['gauss','jordan','crout','chol','jac','gs'].includes(m);
  $('eq').hidden = !isEq;
  $('sys').hidden = !isSys;
  $('interp').hidden = m !== 'lag';
  if (isEq) {
    $('db').hidden = m === 'newt';
    $('dn').hidden = m !== 'bal';
    $('la').textContent = (m === 'newt' || m === 'sec') ? 'x₀' : 'a';
    $('lb').textContent = m === 'sec' ? 'x₁' : 'b';
  }
}

function setTheme() {
  const root = document.documentElement;
  const cur = root.getAttribute('data-theme');
  let next = cur === 'dark' ? 'light' : cur === 'light' ? 'dark' :
    (window.matchMedia('(prefers-color-scheme: dark)').matches ? 'light' : 'dark');
  root.setAttribute('data-theme', next);
  try { localStorage.setItem('algonum-theme', next); } catch {}
}
function loadTheme() {
  try { const t = localStorage.getItem('algonum-theme'); if (t) document.documentElement.setAttribute('data-theme', t); } catch {}
}

const EXAMPLES = {
  eq1: { m: 'dich', f: 'x^2 - 4', a: '0', b: '3', n: '200' },
  eq2: { m: 'newt', f: 'exp(x)*sin(x)-1', a: '0.5', b: '1' },
  sys1: { m: 'gauss', mat: '2 1 5\n1 3 6' },
  sys2: { m: 'gauss', mat: '0 1 3\n1 1 4' },
  lag1: { m: 'lag', pts: '-1 1\n0 0\n1 1\n2 4', xeval: '0.5' },
  lag2: { m: 'lag', pts: '-1 0.03846\n-0.75 0.06639\n-0.5 0.13793\n-0.25 0.39024\n0 1\n0.25 0.39024\n0.5 0.13793\n0.75 0.06639\n1 0.03846', xeval: '0.9' }
};

function applyExample(key) {
  const ex = EXAMPLES[key]; if (!ex) return;
  $('m').value = ex.m; ui();
  if (ex.f) { $('f').value = ex.f; $('a').value = ex.a; $('b').value = ex.b; if (ex.n) $('n').value = ex.n; }
  if (ex.mat) $('mat').value = ex.mat;
  if (ex.pts) { $('pts').value = ex.pts; $('xeval').value = ex.xeval || '0'; }
}

function resetAll() {
  $('m').value = 'dich'; $('f').value = 'x^2 - 4'; $('a').value = '0'; $('b').value = '3'; $('n').value = '200';
  $('mat').value = '2 1 5\n1 3 6'; $('pts').value = '-1 1\n0 0\n1 1\n2 4'; $('xeval').value = '0.5';
  ui(); $('msg').textContent = 'Choisissez une méthode puis appuyez sur « Résoudre ».';
  $('msg').className = 'msg'; $('t').textContent = ''; $('c').hidden = true;
  $('extra').hidden = true; $('docPanel').hidden = true;
}

function showDoc() {
  const m = $('m').value;
  const d = DOCS[m];
  if (!d) return;
  $('docTitle').textContent = d.title;
  $('pseudoCode').textContent = d.pseudo;
  $('cCode').textContent = d.c;
  $('mathContent').innerHTML = d.math;
  $('flowCode').textContent = d.flow;
  $('docPanel').hidden = false;
  // Réinitialiser les onglets
  document.querySelectorAll('.doc-tab').forEach(t => t.classList.remove('active'));
  document.querySelector('.doc-tab[data-tab="pseudo"]').classList.add('active');
  document.querySelectorAll('.doc-content').forEach(c => c.classList.remove('active'));
  $('tab-pseudo').classList.add('active');
  $('docPanel').scrollIntoView({ behavior: 'smooth' });
}

/* Events */
$('m').onchange = ui; ui(); loadTheme();
$('themeBtn').onclick = setTheme;
$('resetBtn').onclick = resetAll;
$('docBtn').onclick = showDoc;
$('closeDoc').onclick = () => { $('docPanel').hidden = true; };

document.querySelectorAll('.doc-tab').forEach(btn => {
  btn.onclick = () => {
    document.querySelectorAll('.doc-tab').forEach(t => t.classList.remove('active'));
    document.querySelectorAll('.doc-content').forEach(c => c.classList.remove('active'));
    btn.classList.add('active');
    $('tab-' + btn.dataset.tab).classList.add('active');
    if (btn.dataset.tab === 'flow' && window.mermaid) {
      $('flowCode').textContent = DOCS[$('m').value].flow;
      $('flowCode').removeAttribute('data-processed');
      mermaid.init(undefined, $('flowCode'));
    }
  };
});

document.querySelectorAll('.btn-ex').forEach(btn => btn.onclick = () => applyExample(btn.dataset.ex));

$('go').onclick = () => {
  $('t').textContent = ''; $('c').hidden = true; $('extra').hidden = true; $('extra').textContent = '';
  $('msg').className = 'msg';
  try {
    const m = $('m').value;
    let r;
    if (['bal','dich','newt','sec'].includes(m)) r = equation(m);
    else if (m === 'lag') r = lagrange();
    else r = systeme(m);
    $('msg').textContent = r.msg;
    if (r.success === false) $('msg').classList.add('error');
    else if (r.warn) $('msg').classList.add('warn');
    else $('msg').classList.add('success');
    const line = (cells, tag) => {
      const tr = $('t').insertRow();
      cells.forEach(v => { const td = document.createElement(tag); td.textContent = typeof v === 'number' ? fmt(v) : v; tr.appendChild(td); });
    };
    if (r.rows?.length) { line(r.head, 'th'); r.rows.slice(0, 500).forEach(c => line(c, 'td')); }
    if (r.extra) { $('extra').hidden = false; $('extra').innerHTML = '<strong>Détails</strong><pre>' + r.extra + '</pre>'; }
    if (r.plot) plot(r.plot, r.roots || [], r.points || null);
  } catch (e) { $('msg').textContent = e.message; $('msg').classList.add('error'); }
};

document.addEventListener('keydown', e => {
  if (e.key === 'Enter' && (e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT')) {
    e.preventDefault(); $('go').click();
  }
});

// Init Mermaid
if (window.mermaid) mermaid.initialize({ startOnLoad: false, theme: 'neutral', securityLevel: 'loose' });
