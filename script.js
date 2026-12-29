/* AlgoNum 300 — Analyse numérique
   Méthodes : balayage, dichotomie, Newton-Raphson, sécante,
              Gauss (pivot partiel), Gauss-Jordan, Crout, Cholesky,
              Jacobi, Gauss-Seidel.
   EPS = 1e-8 ; MAX_ITER_EQ = 200 ; MAX_ITER_SYS = 500
*/

const $ = id => document.getElementById(id);
const EPS = 1e-8;
const MAX_EQ = 200;
const MAX_SYS = 500;

/* ---------- Parseur d’expressions ---------- */
function compile(src) {
  const s = src.toLowerCase().replace(/,/g, '.').replace(/\s/g, '');
  const tk = s.match(/\d+(?:\.\d+)?(?:e[+-]?\d+)?|[a-z]+|./g) || [];
  let i = 0;

  const F = {
    sin: Math.sin, cos: Math.cos, tan: Math.tan, exp: Math.exp,
    ln: Math.log, log: Math.log10, sqrt: Math.sqrt, abs: Math.abs
  };

  const fail = () => { throw Error('Expression non reconnue : « ' + src + ' »'); };

  const expr = () => {
    let l = term();
    while (tk[i] === '+' || tk[i] === '-') {
      const o = tk[i++], p = l, r = term();
      l = o === '+' ? x => p(x) + r(x) : x => p(x) - r(x);
    }
    return l;
  };

  const term = () => {
    let l = un();
    while (tk[i] === '*' || tk[i] === '/') {
      const o = tk[i++], p = l, r = un();
      l = o === '*' ? x => p(x) * r(x) : x => p(x) / r(x);
    }
    return l;
  };

  const un = () => {
    if (tk[i] === '-') { i++; const v = un(); return x => -v(x); }
    if (tk[i] === '+') { i++; return un(); }
    const b = atom();
    if (tk[i] === '^') {
      i++;
      const p = un();
      return x => Math.pow(b(x), p(x));
    }
    return b;
  };

  const par = () => {
    if (tk[i++] !== '(') fail();
    const v = expr();
    if (tk[i++] !== ')') fail();
    return v;
  };

  const atom = () => {
    const t = tk[i];
    if (t === '(') return par();
    i++;
    if (t === 'x') return x => x;
    if (t === 'pi') return () => Math.PI;
    if (t === 'e') return () => Math.E;
    if (Object.prototype.hasOwnProperty.call(F, t)) {
      const g = F[t], v = par();
      return x => g(v(x));
    }
    if (t !== undefined && t !== '' && !Number.isNaN(Number(t))) {
      const n = Number(t);
      return () => n;
    }
    fail();
  };

  const r = expr();
  if (i < tk.length) fail();
  return r;
}

const num = s => {
  const v = compile(s)(NaN);
  if (!isFinite(v)) throw Error('Nombre invalide : « ' + s + ' »');
  return v;
};

const fmt = v => {
  if (!isFinite(v)) return String(v);
  if (Number.isInteger(v) && Math.abs(v) < 1e12) return String(v);
  return (+v.toPrecision(10)).toString();
};

const err = m => { throw Error(m); };

/* ---------- Utilitaires matrices ---------- */
function matCopy(M) {
  return M.map(r => r.slice());
}

function residual(A, x, B) {
  const n = A.length;
  let maxR = 0;
  for (let i = 0; i < n; i++) {
    let s = 0;
    for (let j = 0; j < n; j++) s += A[i][j] * x[j];
    maxR = Math.max(maxR, Math.abs(s - B[i]));
  }
  return maxR;
}

function isDiagonallyDominant(A) {
  const n = A.length;
  for (let i = 0; i < n; i++) {
    let off = 0;
    for (let j = 0; j < n; j++) if (j !== i) off += Math.abs(A[i][j]);
    if (Math.abs(A[i][i]) < off - 1e-14) return false;
  }
  return true;
}

function fmtMat(M, title) {
  const lines = M.map(r => r.map(v => fmt(v).padStart(12)).join(' '));
  return (title ? title + '\n' : '') + lines.join('\n');
}

/* ---------- Équations non linéaires ---------- */
function equation(m) {
  const f = compile($('f').value);
  const a0 = num($('a').value);
  const rows = [];
  const ev = x => {
    const v = f(x);
    return isFinite(v) ? v : err('f n’est pas définie en x = ' + fmt(x));
  };

  let roots = [], lo = a0, hi = a0 + 1;
  let head = ['k', 'x', 'f(x)', '|Δx| ou |f|'];
  const done = (x, k, note = '') => ({
    msg: 'Racine ≈ ' + fmt(x) + ' (' + k + ' itérations)' + (note ? '\n' + note : ''),
    roots: [x],
    success: true
  });
  let res = null;

  if (m === 'newt') {
    let x = a0;
    for (let k = 1; k <= MAX_EQ && !res; k++) {
      const h = 1e-7 * Math.max(1, Math.abs(x));
      const d = (ev(x + h) - ev(x - h)) / (2 * h);
      if (Math.abs(d) < 1e-14) err('Dérivée numériquement nulle en x = ' + fmt(x) + '. Choisissez un autre x₀.');
      const fx = ev(x);
      const y = x - fx / d;
      const dx = Math.abs(y - x);
      rows.push([k, y, ev(y), dx]);
      if (dx <= EPS || Math.abs(ev(y)) <= EPS) res = done(y, k);
      x = y;
    }
    lo = x - 2;
    hi = x + 2;
  } else {
    const b0 = num($('b').value);
    hi = b0;
    lo = a0;

    if (m === 'bal') {
      const n = Math.round(num($('n').value));
      if (!Number.isInteger(n) || n < 1 || n > 100000 || b0 <= a0) {
        err('Il faut a < b et un nombre entier de sous-intervalles entre 1 et 100 000.');
      }
      head = ['#', 'Début', 'Fin', 'Approximation'];
      const h = (b0 - a0) / n;
      for (let i = 0; i < n; i++) {
        const x = a0 + i * h;
        const y = a0 + (i + 1) * h;
        const u = ev(x), v = ev(y);
        if (Math.abs(u) <= EPS) {
          roots.push(x);
          rows.push([roots.length, x, x, x]);
        } else if (u * v < 0) {
          const mid = (x + y) / 2;
          roots.push(mid);
          rows.push([roots.length, x, y, mid]);
        }
      }
      // dernière borne exacte
      if (Math.abs(ev(b0)) <= EPS) {
        roots.push(b0);
        rows.push([roots.length, b0, b0, b0]);
      }
      res = {
        msg: roots.length
          ? roots.length + ' changement(s) de signe ou racine(s) exacte(s) détecté(s). Approximations = milieux des sous-intervalles.'
          : 'Aucun changement de signe détecté sur [' + fmt(a0) + ', ' + fmt(b0) + '].',
        roots,
        success: roots.length > 0
      };
    } else if (m === 'dich') {
      let l = a0, r = b0;
      if (Math.abs(ev(l)) <= EPS) res = done(l, 0);
      else if (Math.abs(ev(r)) <= EPS) res = done(r, 0);
      else if (ev(l) * ev(r) > 0) err('f(a) et f(b) ont le même signe. Aucune garantie de racine dans l’intervalle.');

      for (let k = 1; k <= MAX_EQ && !res; k++) {
        const c = (l + r) / 2;
        const vc = ev(c);
        const errAbs = Math.abs(r - l) / 2;
        rows.push([k, c, vc, errAbs]);
        if (Math.abs(vc) <= EPS || errAbs <= EPS) res = done(c, k);
        else if (ev(l) * vc < 0) r = c;
        else l = c;
      }
    } else { // sécante
      let u = a0, v = b0;
      for (let k = 1; k <= MAX_EQ && !res; k++) {
        const p = ev(u), q = ev(v);
        if (Math.abs(p - q) < 1e-14) err('Sécante quasi horizontale (f(xₖ) ≈ f(xₖ₋₁)). Changez les points de départ.');
        const w = (q * u - p * v) / (q - p);
        const dx = Math.abs(w - v);
        rows.push([k, w, ev(w), dx]);
        if (dx <= EPS || Math.abs(ev(w)) <= EPS) res = done(w, k);
        u = v;
        v = w;
      }
      lo = Math.min(a0, b0, v) - 0.5;
      hi = Math.max(a0, b0, v) + 0.5;
    }
  }

  if (!res) err('Pas de convergence après ' + MAX_EQ + ' itérations.');
  return { ...res, head, rows, plot: [f, Math.min(lo, hi), Math.max(lo, hi)] };
}

/* ---------- Systèmes linéaires ---------- */
function systeme(m) {
  const lines = $('mat').value.trim().split('\n').filter(l => l.trim());
  if (!lines.length) err('Matrice vide.');
  const M = lines.map(l => l.trim().split(/\s+/).map(num));
  const n = M.length;
  if (M.some(r => r.length !== n + 1)) {
    err('Avec ' + n + ' ligne(s), chaque ligne doit contenir exactement ' + (n + 1) + ' nombres (coefficients + second membre).');
  }

  const A0 = M.map(r => r.slice(0, n));
  const B0 = M.map(r => r[n]);
  const A = matCopy(A0);
  const B = B0.slice();
  const pivTol = 1e-12;

  const swapRows = (i, j) => {
    if (i === j) return;
    [M[i], M[j]] = [M[j], M[i]];
    [A[i], A[j]] = [A[j], A[i]];
    [B[i], B[j]] = [B[j], B[i]];
  };

  // Pivotement partiel sur la colonne k à partir de la ligne k
  const partialPivot = k => {
    let max = Math.abs(M[k][k]), piv = k;
    for (let i = k + 1; i < n; i++) {
      const v = Math.abs(M[i][k]);
      if (v > max) { max = v; piv = i; }
    }
    if (max < pivTol) err('Matrice singulière ou quasi-singulière (pivot trop petit).');
    swapRows(k, piv);
  };

  const forward = (L, b) => {
    const y = Array(n);
    for (let i = 0; i < n; i++) {
      let s = b[i];
      for (let j = 0; j < i; j++) s -= L[i][j] * y[j];
      y[i] = s / L[i][i];
    }
    return y;
  };

  const back = (U, b) => {
    const x = Array(n);
    for (let i = n - 1; i >= 0; i--) {
      let s = b[i];
      for (let j = i + 1; j < n; j++) s -= U[i][j] * x[j];
      x[i] = s / U[i][i];
    }
    return x;
  };

  let sol = null, rows = [], head = ['Inconnue', 'Valeur'], info = '', extra = '', warn = '';

  if (m === 'gauss') {
    // Élimination de Gauss avec pivot partiel
    for (let k = 0; k < n; k++) {
      partialPivot(k);
      for (let i = k + 1; i < n; i++) {
        const c = M[i][k] / M[k][k];
        for (let j = k; j <= n; j++) M[i][j] -= c * M[k][j];
      }
    }
    sol = back(M, M.map(r => r[n]));
    extra = fmtMat(M.map(r => r.slice(0, n + 1)), 'Matrice après élimination (forme triangulaire supérieure) :');
  } else if (m === 'jordan') {
    // Gauss-Jordan avec pivot partiel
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
    extra = fmtMat(M.map(r => r.slice(0, n + 1)), 'Matrice réduite (forme échelonnée réduite) :');
  } else if (m === 'crout') {
    // Crout : L inférieure avec diagonale, U unitaire supérieure
    const L = Array.from({ length: n }, () => Array(n).fill(0));
    const U = Array.from({ length: n }, () => Array(n).fill(0));
    for (let i = 0; i < n; i++) U[i][i] = 1;

    for (let j = 0; j < n; j++) {
      // Colonne j de L
      for (let i = j; i < n; i++) {
        let s = A0[i][j];
        for (let k = 0; k < j; k++) s -= L[i][k] * U[k][j];
        L[i][j] = s;
      }
      if (Math.abs(L[j][j]) < pivTol) err('Pivot nul lors de la décomposition de Crout (matrice singulière ou mauvais conditionnement).');
      // Ligne j de U (hors diagonale)
      for (let i = j + 1; i < n; i++) {
        let s = A0[j][i];
        for (let k = 0; k < j; k++) s -= L[j][k] * U[k][i];
        U[j][i] = s / L[j][j];
      }
    }
    const y = forward(L, B0);
    sol = back(U, y);
    extra = fmtMat(L, 'Facteur L (Crout) :') + '\n\n' + fmtMat(U, 'Facteur U (unitaire) :');
  } else if (m === 'chol') {
    // Vérification symétrie
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        if (Math.abs(A0[i][j] - A0[j][i]) > 1e-10) {
          err('Cholesky exige une matrice symétrique. A[' + i + '][' + j + '] ≠ A[' + j + '][' + i + '].');
        }
      }
    }
    const L = Array.from({ length: n }, () => Array(n).fill(0));
    for (let j = 0; j < n; j++) {
      let s = A0[j][j];
      for (let k = 0; k < j; k++) s -= L[j][k] * L[j][k];
      if (s <= 1e-12) err('La matrice n’est pas définie positive (élément diagonal ≤ 0 après réduction).');
      L[j][j] = Math.sqrt(s);
      for (let i = j + 1; i < n; i++) {
        let t = A0[i][j];
        for (let k = 0; k < j; k++) t -= L[i][k] * L[j][k];
        L[i][j] = t / L[j][j];
      }
    }
    // Résolution L y = B puis Lᵀ x = y
    const y = forward(L, B0);
    const Lt = L.map((r, i) => r.map((_, j) => L[j][i]));
    sol = back(Lt, y);
    extra = fmtMat(L, 'Facteur L (Cholesky, A = L Lᵀ) :');
  } else {
    // Jacobi ou Gauss-Seidel
    for (let i = 0; i < n; i++) {
      if (Math.abs(A0[i][i]) < pivTol) err('Élément diagonal nul : la méthode itérative ne peut pas démarrer.');
    }
    if (!isDiagonallyDominant(A0)) {
      warn = '⚠ La matrice n’est pas strictement diagonalement dominante. La convergence n’est pas garantie.';
    }
    head = ['k', ...Array.from({ length: n }, (_, i) => 'x' + (i + 1)), 'erreur'];
    const x = Array(n).fill(0);
    let converged = false;

    for (let k = 1; k <= MAX_SYS && !converged; k++) {
      const old = x.slice();
      let e = 0;
      for (let i = 0; i < n; i++) {
        const src = m === 'jac' ? old : x;
        let s = B0[i];
        for (let j = 0; j < n; j++) if (j !== i) s -= A0[i][j] * src[j];
        x[i] = s / A0[i][i];
        e = Math.max(e, Math.abs(x[i] - old[i]));
      }
      if (x.some(v => !isFinite(v))) break;
      rows.push([k, ...x.map(v => +v), e]);
      if (e <= EPS) {
        sol = x.slice();
        info = ' (' + k + ' itérations)';
        converged = true;
      }
    }
    if (!sol) err('Pas de convergence après ' + MAX_SYS + ' itérations. Essayez une matrice à diagonale dominante ou une méthode directe.');
  }

  if (sol.some(v => !isFinite(v))) err('Calcul impossible (valeurs non finies).');

  const resNorm = residual(A0, sol, B0);
  if (!rows.length) {
    rows = sol.map((v, i) => ['x' + (i + 1), v]);
  }

  let msg = 'Solution' + info + ' :\n' + sol.map((v, i) => 'x' + (i + 1) + ' = ' + fmt(v)).join('\n');
  msg += '\n\nRésidu max |Ax − b| ≈ ' + fmt(resNorm);
  if (warn) msg = warn + '\n\n' + msg;

  return {
    msg,
    head,
    rows,
    extra,
    success: resNorm < 1e-6,
    warn: !!warn
  };
}

/* ---------- Graphique ---------- */
function plot([f, a, b], roots) {
  const c = $('c');
  c.hidden = false;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const W = c.width = Math.floor(c.clientWidth * dpr);
  const H = c.height = Math.floor(280 * dpr);
  const g = c.getContext('2d');
  const col = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();

  const N = 500;
  const ys = [];
  for (let i = 0; i <= N; i++) {
    const x = a + (b - a) * i / N;
    try { ys.push(f(x)); } catch { ys.push(NaN); }
  }
  const fin = ys.filter(isFinite);
  let yLo = Math.min(0, ...fin), yHi = Math.max(0, ...fin);
  if (yHi === yLo) { yHi = yLo + 1; yLo = yLo - 1; }
  const pad = (yHi - yLo) * 0.08;
  yLo -= pad; yHi += pad;

  const X = x => ((x - a) / (b - a)) * (W - 40) + 20;
  const Y = y => H - 30 - ((y - yLo) / (yHi - yLo)) * (H - 50);

  // fond
  g.fillStyle = col('--bg');
  g.fillRect(0, 0, W, H);

  // grille légère
  g.strokeStyle = col('--grid');
  g.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const yy = 30 + i * (H - 50) / 4;
    g.beginPath(); g.moveTo(20, yy); g.lineTo(W - 20, yy); g.stroke();
  }

  // axe x
  g.strokeStyle = col('--ink');
  g.lineWidth = 1.5;
  g.beginPath();
  g.moveTo(20, Y(0));
  g.lineTo(W - 20, Y(0));
  g.stroke();

  // courbe
  g.strokeStyle = col('--accent');
  g.lineWidth = 2.5 * dpr;
  g.beginPath();
  let pen = false;
  ys.forEach((y, i) => {
    if (!isFinite(y)) { pen = false; return; }
    const px = 20 + (i / N) * (W - 40);
    const py = Y(y);
    if (pen) g.lineTo(px, py); else g.moveTo(px, py);
    pen = true;
  });
  g.stroke();

  // racines
  g.fillStyle = col('--root');
  roots.slice(0, 100).forEach(r => {
    if (r < a || r > b) return;
    g.beginPath();
    g.arc(X(r), Y(0), 6 * dpr, 0, Math.PI * 2);
    g.fill();
  });

  // labels
  g.fillStyle = col('--ink');
  g.font = (12 * dpr) + 'px system-ui, sans-serif';
  g.textAlign = 'left';
  g.fillText(fmt(a), 22, H - 8);
  g.textAlign = 'right';
  g.fillText(fmt(b), W - 22, H - 8);
  g.textAlign = 'left';
  g.fillText('y = 0', 22, Y(0) - 6);
}

/* ---------- Interface ---------- */
function ui() {
  const m = $('m').value;
  const eq = ['bal', 'dich', 'newt', 'sec'].includes(m);
  $('eq').hidden = !eq;
  $('sys').hidden = eq;
  $('db').hidden = m === 'newt';
  $('dn').hidden = m !== 'bal';
  $('la').textContent = (m === 'newt' || m === 'sec') ? 'x₀' : 'a';
  $('lb').textContent = m === 'sec' ? 'x₁' : 'b';
}

function setTheme(force) {
  const root = document.documentElement;
  let next;
  if (force === 'light' || force === 'dark') next = force;
  else {
    const cur = root.getAttribute('data-theme');
    if (cur === 'dark') next = 'light';
    else if (cur === 'light') next = 'dark';
    else next = window.matchMedia('(prefers-color-scheme: dark)').matches ? 'light' : 'dark';
  }
  root.setAttribute('data-theme', next);
  try { localStorage.setItem('algonum-theme', next); } catch (_) {}
}

function loadTheme() {
  try {
    const t = localStorage.getItem('algonum-theme');
    if (t === 'light' || t === 'dark') document.documentElement.setAttribute('data-theme', t);
  } catch (_) {}
}

const EXAMPLES = {
  eq1: { m: 'dich', f: 'x^2 - 4', a: '0', b: '3', n: '200' },
  eq2: { m: 'newt', f: 'exp(x)*sin(x)-1', a: '0.5', b: '1', n: '100' },
  sys1: { m: 'gauss', mat: '2 1 5\n1 3 6' },
  sys2: { m: 'gauss', mat: '0 1 3\n1 1 4' },
  sys3: { m: 'chol', mat: '4 1 1 6\n1 5 2 8\n1 2 6 9' }
};

function applyExample(key) {
  const ex = EXAMPLES[key];
  if (!ex) return;
  $('m').value = ex.m;
  ui();
  if (ex.f !== undefined) {
    $('f').value = ex.f;
    $('a').value = ex.a;
    $('b').value = ex.b;
    $('n').value = ex.n || '200';
  }
  if (ex.mat !== undefined) $('mat').value = ex.mat;
}

function resetAll() {
  $('m').value = 'dich';
  $('f').value = 'x^2 - 4';
  $('a').value = '0';
  $('b').value = '3';
  $('n').value = '200';
  $('mat').value = '2 1 5\n1 3 6';
  ui();
  $('msg').textContent = 'Choisissez une méthode puis appuyez sur « Résoudre ».';
  $('msg').className = 'msg';
  $('t').textContent = '';
  $('c').hidden = true;
  $('extra').hidden = true;
  $('extra').textContent = '';
}

/* ---------- Événements ---------- */
$('m').onchange = ui;
ui();
loadTheme();

$('themeBtn').onclick = () => setTheme();
$('resetBtn').onclick = resetAll;

document.querySelectorAll('.btn-ex').forEach(btn => {
  btn.onclick = () => applyExample(btn.dataset.ex);
});

$('go').onclick = () => {
  $('t').textContent = '';
  $('c').hidden = true;
  $('extra').hidden = true;
  $('extra').textContent = '';
  $('msg').className = 'msg';

  try {
    const m = $('m').value;
    const isEq = ['bal', 'dich', 'newt', 'sec'].includes(m);
    const r = isEq ? equation(m) : systeme(m);

    $('msg').textContent = r.msg;
    if (r.success === false) $('msg').classList.add('error');
    else if (r.warn) $('msg').classList.add('warn');
    else $('msg').classList.add('success');

    const line = (cells, tag) => {
      const tr = $('t').insertRow();
      cells.forEach(v => {
        const td = document.createElement(tag);
        td.textContent = typeof v === 'number' ? fmt(v) : v;
        tr.appendChild(td);
      });
    };

    if (r.rows && r.rows.length) {
      line(r.head, 'th');
      r.rows.slice(0, 500).forEach(c => line(c, 'td'));
    }

    if (r.extra) {
      $('extra').hidden = false;
      $('extra').innerHTML = '<strong>Matrices intermédiaires</strong><pre>' + r.extra + '</pre>';
    }

    if (r.plot) plot(r.plot, r.roots || []);
  } catch (e) {
    $('msg').textContent = e.message;
    $('msg').classList.add('error');
  }
};

// Raccourci Entrée
document.addEventListener('keydown', e => {
  if (e.key === 'Enter' && (e.target.tagName === 'INPUT' || e.target.tagName === 'SELECT')) {
    e.preventDefault();
    $('go').click();
  }
});