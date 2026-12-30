'use strict';
// Working figures for "Exact Transversal Logical Groups of Quantum MDS–CSS Codes".
// conic: the conductor test of Theorem 1.1 on the six-point codes C_t of Section 6.
// sites: the site-dependent blocks of Proposition 3.3 on generalized Reed–Solomon codes of length six.
// All arithmetic is exact, in a field with a prime number of elements.
function createPlateControls($, element) {
  const SVG = 'http://www.w3.org/2000/svg';
  const DIGITS = '₀₁₂₃₄₅₆₇₈₉';
  let current = null;

  const low = n => [...String(n)].map(c => DIGITS[c]).join('');
  const mod = (n, q) => ((n % q) + q) % q;
  function inverse(n, q) {
    let r = 1, b = mod(n, q);
    for (let e = q - 2; e; e >>= 1, b = b * b % q) if (e & 1) r = r * b % q;
    return r;
  }
  // Row reduction. The result holds the pivot rows and their columns.
  function reduce(rows, q) {
    const m = rows.map(row => row.map(x => mod(x, q))), pivots = [];
    for (let c = 0; c < rows[0].length; c++) {
      const r = pivots.length, p = m.findIndex((row, i) => i >= r && row[c]);
      if (p < 0) continue;
      [m[r], m[p]] = [m[p], m[r]];
      const k = inverse(m[r][c], q);
      m[r] = m[r].map(x => x * k % q);
      m.forEach((row, i) => { if (i !== r && row[c]) m[i] = row.map((x, j) => mod(x - row[c] * m[r][j], q)); });
      pivots.push(c);
    }
    return { rows: m.slice(0, pivots.length), pivots };
  }
  function kernel(rows, q) {
    const { rows: m, pivots } = reduce(rows, q), n = rows[0].length, found = [];
    for (let f = 0; f < n; f++) if (!pivots.includes(f)) {
      const v = Array(n).fill(0);
      v[f] = 1;
      pivots.forEach((p, i) => { v[p] = mod(-m[i][f], q); });
      found.push(v);
    }
    return found;
  }
  const products = basis => basis.flatMap((u, i) => basis.slice(i).map(v => u.map((x, k) => x * v[k])));

  function drawn(name, attributes, text) {
    const el = document.createElementNS(SVG, name);
    for (const [key, value] of Object.entries(attributes)) el.setAttribute(key, value);
    if (text !== undefined) el.textContent = text;
    return el;
  }
  // The buttons and the slider stay in place, so the keyboard focus does too.
  function choice(row, items, get, set) {
    const buttons = items.map(([value, label]) => {
      const b = element('button', label);
      b.type = 'button';
      b.dataset.value = String(value);
      b.onclick = () => { set(value); current.draw(); };
      return b;
    });
    row.append(...buttons);
    return () => { for (const b of buttons) b.setAttribute('aria-pressed', String(b.dataset.value === String(get()))); };
  }
  function cells(tag, values) {
    const row = element('tr', '');
    row.append(...values.map(value => element(tag, value)));
    return row;
  }

  // The columns of H_t.
  const columns = (t, q) => [[0, 1, 1 - t], [0, 1, t - 1], [1, 1 - t, 0], [1, t - 1, 0], [1, 0, -t], [1, 0, t]].map(v => v.map(x => mod(x, q)));
  const det = (a, b, c) => a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  const monomials = ([x, y, z]) => [x * x, y * y, z * z, x * y, x * z, y * z];
  const dot = (u, v, q) => mod(u.reduce((sum, x, i) => sum + x * v[i], 0), q);
  function study(t, q) {
    const points = columns(t, q);
    let dependent = null;
    for (let i = 0; i < 6 && !dependent; i++) for (let j = i + 1; j < 6 && !dependent; j++) for (let k = j + 1; k < 6; k++)
      if (mod(det(points[i], points[j], points[k]), q) === 0) { dependent = [i + 1, j + 1, k + 1]; break; }
    const code = kernel([0, 1, 2].map(r => points.map(p => p[r])), q);
    const square = reduce(products(code), q).rows.length;
    const witness = kernel(products(code), q);
    return { points, dependent, square, witness, G: mod(t ** 4 - 4 * t ** 3 + 7 * t * t - 4 * t + 1, q) };
  }
  // All points of the plane, one vector for each.
  function plane(q) {
    const all = [[0, 0, 1]];
    for (let z = 0; z < q; z++) all.push([0, 1, z]);
    for (let y = 0; y < q; y++) for (let z = 0; z < q; z++) all.push([1, y, z]);
    return all;
  }
  // A line that misses every given point is sent to infinity, so that all of them can be drawn.
  function chart(points, everything, q) {
    const line = everything.find(l => points.every(p => dot(l, p, q)));
    const drop = line.findIndex(x => x), keep = [0, 1, 2].filter(i => i !== drop);
    return p => { const k = inverse(dot(line, p, q), q); return keep.map(i => p[i] * k % q); };
  }

  function conic(box) {
    box.innerHTML =
      '<div class="figure-controls" data-row="q" role="group" aria-label="Number of elements of the field"></div>' +
      '<div class="figure-controls"><label for="mds-t">Parameter t</label><input id="mds-t" data-control="t" type="range" min="0" step="1"><span class="value"></span></div>' +
      '<p class="figure-result" role="status"></p><svg class="points" role="img"></svg>' +
      '<table><tbody></tbody></table><p class="range"></p>';
    let q = 17, t = 2;
    const part = name => box.querySelector(name), input = part('input');
    const update = choice(part('[data-row=q]'), [5, 11, 17, 29].map(n => [n, 'q = ' + n]), () => q, v => { q = v; t = Math.min(t, q - 1); });
    input.oninput = () => { t = Number(input.value); current.draw(); };
    function picture(found) {
      const svg = part('svg'), everything = plane(q), size = 168, step = size / q;
      svg.replaceChildren(drawn('rect', { x: 6, y: 6, width: size, height: size, class: 'frame' }));
      svg.setAttribute('viewBox', '0 0 360 180');
      let curve = [];
      if (!found.dependent) {
        const [form] = kernel(found.points.slice(0, 5).map(monomials), q);
        curve = everything.filter(p => dot(form, monomials(p), q) === 0);
      }
      const place = chart([...found.points, ...curve], everything, q);
      const at = p => { const [x, y] = place(p); return [6 + (x + .5) * step, 6 + size - (y + .5) * step]; };
      const radius = Math.min(4, step * .42), size6 = Math.min(4, step * .48);
      for (const p of curve) { const [cx, cy] = at(p); svg.append(drawn('circle', { cx, cy, r: radius, class: 'curve' })); }
      const spots = new Map();
      found.points.forEach((p, i) => { const key = at(p).join(); spots.set(key, [...spots.get(key) || [], i + 1]); });
      const last = found.dependent ? '' : found.witness.length ? ' on' : ' off';
      const marks = [...spots].map(([key, names]) => ({ names, spot: key.split(',').map(Number) }));
      for (const { names, spot: [cx, cy] } of marks) {
        const sixth = names.includes(6) ? last : '';
        svg.append(sixth === ' off'
          ? drawn('rect', { x: cx - size6, y: cy - size6, width: 2 * size6, height: 2 * size6, class: 'point off' })
          : drawn('circle', { cx, cy, r: size6, class: 'point' + sixth }));
      }
      // A number stands in the free place nearest to its mark. It may not cover a mark or another number.
      const used = [], open = curve.map(at);
      for (const { names, spot: [cx, cy] } of marks) {
        const text = names.join(', '), wide = 3.5 * text.length, high = 5.5;
        const covers = ([x, y], [a, b], w, h) => Math.max(0, w - Math.abs(x - a)) * Math.max(0, h - Math.abs(y - b));
        let best;
        for (let ring = 0; ring < 6; ring++) for (let turn = 0; turn < 16; turn++) {
          const angle = Math.PI * (turn / 8 - .25), away = 1 + ring * .25;
          const x = cx + (wide + size6 + 1) * away * Math.cos(angle), y = cy + (high + size6 + 1) * away * Math.sin(angle);
          const out = x < 6 + wide || x > 6 + size - wide || y < 6 + high || y > 6 + size - high;
          const cost = (out ? 1e4 : 0) + ring + turn / 100 +
            100 * marks.reduce((sum, mark) => sum + covers([x, y], mark.spot, wide + size6, high + size6), 0) +
            100 * used.reduce((sum, other) => sum + covers([x, y], other.at, wide + other.wide, 2 * high), 0) +
            .2 * open.reduce((sum, spot) => sum + covers([x, y], spot, wide + radius, high + radius), 0);
          if (!best || cost < best.cost) best = { cost, x, y };
        }
        used.push({ at: [best.x, best.y], wide });
        svg.append(drawn('text', { x: best.x, y: best.y, class: 'number' }, text));
      }
      const legend = [['point', 'columns 1 to 6 of Hₜ']];
      if (curve.length) legend.push(['curve', 'conic through 1 to 5']);
      if (last === ' off') legend.push(['off', 'column 6, off the conic']);
      legend.forEach(([kind, text], i) => {
        const y = 30 + 26 * i;
        svg.append(kind === 'off' ? drawn('rect', { x: 190, y: y - 4, width: 8, height: 8, class: 'point off' })
          : drawn('circle', { cx: 194, cy: y, r: 4, class: kind }), drawn('text', { x: 206, y, class: 'start' }, text));
      });
      svg.setAttribute('aria-label', 'The six points in a plane over the field with ' + q + ' elements. ' + part('.figure-result').textContent);
    }
    function draw() {
      update();
      input.max = q - 1;
      input.value = t;
      part('.value').textContent = t;
      const found = study(t, q), out = part('.figure-result'), full = found.witness.length === 1;
      const special = q * (q * q - 1), linear = full ? special : q - 1;
      out.classList.toggle('figure-warm', !!found.dependent);
      out.classList.toggle('figure-cool', !found.dependent);
      const rows = [['G(t) in F' + low(q), String(found.G)]];
      if (found.dependent) {
        out.textContent = 'Columns ' + found.dependent.join(', ') + ' are linearly dependent. The code is not MDS, so Theorem 1.1 does not apply.';
      } else {
        out.textContent = full
          ? 'All six points lie on one conic. The conductor is a line, and the linear part is SL₂(' + q + ').'
          : 'Column 6 misses the conic. The conductor is zero, and the linear part is only the torus T.';
        rows.push(['Dimension of C ⋆ C', String(found.square)], ['Dimension of Cond(C, C⊥)', String(found.witness.length)],
          ['Logical Pauli translations', String(q * q)], ['Matrices in ' + (full ? 'SL₂(' + q + ')' : 'T'), String(linear)],
          ['Order of the logical group', String(q * q * linear)]);
      }
      part('tbody').replaceChildren(...rows.map(row => cells('td', row)));
      const kinds = Array.from({ length: q }, (_, n) => study(n, q));
      const list = test => kinds.flatMap((kind, n) => test(kind) ? [n] : []);
      const onConic = list(kind => !kind.dependent && kind.witness.length), bad = list(kind => kind.dependent);
      part('.range').textContent = 'Over F' + low(q) + ', ' + (onConic.length ? 'the parameters ' + onConic.join(', ') + ' give an MDS code with points on a conic' : 'no parameter gives an MDS code with points on a conic') +
        ', and ' + bad.join(', ') + ' give no MDS code.';
      picture(found);
    }
    return { draw, save: () => ({ q, t }), restore: v => { ({ q, t } = v); draw(); } };
  }

  // Evaluation points x_1, ..., x_6. The code holds the values of all polynomials of degree at most two.
  const CODES = { a: [7, [0, 1, 2, 3, 4, 5]], b: [13, [0, 1, 2, 3, 4, 5]], c: [13, [0, 1, 2, 3, 5, 11]] };
  const BLOCKS = {
    torus: ['diagonal', q => [2, 0, 0, inverse(2, q)]], upper: ['upper shear', () => [1, 1, 0, 1]],
    lower: ['lower shear', () => [1, 0, 1, 1]], swap: ['X–Z exchange', q => [0, 1, q - 1, 0]],
  };
  function sites(box) {
    box.innerHTML =
      '<div class="figure-controls" data-row="code" role="group" aria-label="Field and evaluation points"></div>' +
      '<div class="figure-controls" data-row="block" role="group" aria-label="Block A at the input site"></div>' +
      '<div class="figure-controls" data-row="input" role="group" aria-label="Input site j"></div>' +
      '<p class="figure-result" role="status"></p>' +
      '<div class="wide"><table><thead><tr><th>Site i</th><th>xᵢ</th><th>sᵢ</th><th>tᵢ = sᵢ/sⱼ</th><th>Square?</th><th>Block φᵢ(A)</th></tr></thead><tbody></tbody></table></div>' +
      '<p class="range"></p>';
    let code = 'a', block = 'swap', j = 1;
    const part = name => box.querySelector(name);
    const update = [
      choice(part('[data-row=code]'), Object.entries(CODES).map(([key, [q, xs]]) => [key, 'F' + low(q) + ': ' + xs.join(', ')]), () => code, v => { code = v; }),
      choice(part('[data-row=block]'), Object.entries(BLOCKS).map(([key, [label]]) => [key, label]), () => block, v => { block = v; }),
      choice(part('[data-row=input]'), [1, 2, 3, 4, 5, 6].map(n => [n, 'j = ' + n]), () => j, v => { j = v; }),
    ];
    function draw() {
      update.forEach(f => f());
      const [q, xs] = CODES[code], [a, b, c, d] = BLOCKS[block][1](q);
      // The multipliers that carry the code onto its dual.
      const s = xs.map((x, i) => inverse(xs.reduce((product, y, k) => k === i ? product : mod(product * (x - y), q), 1), q));
      const squares = new Set(Array.from({ length: q - 1 }, (_, n) => (n + 1) ** 2 % q));
      const show = m => '(' + m[0] + ' ' + m[1] + ' ; ' + m[2] + ' ' + m[3] + ')';
      const data = xs.map((x, i) => {
        const t = s[i] * inverse(s[j - 1], q) % q;
        return { x, t, square: squares.has(t), block: show([a, b * inverse(t, q) % q, c * t % q, d]) };
      });
      const rows = data.map((row, i) => cells('td', [String(i + 1), String(row.x), String(s[i]), String(row.t), row.square ? 'yes' : 'no', row.block]));
      rows[j - 1].className = 'input';
      part('tbody').replaceChildren(...rows);
      const kinds = new Set(data.map(row => row.block)).size, bad = data.filter(row => !row.square).length;
      const out = part('.figure-result');
      out.classList.toggle('figure-cool', kinds === 1);
      out.classList.toggle('figure-warm', kinds > 1);
      out.textContent = 'A = ' + show([a, b, c, d]) + ' at site ' + j + '. ' + (kinds === 1
        ? 'Every site carries the same block, because A is diagonal.'
        : 'The six sites carry ' + kinds + ' different blocks.');
      part('.range').textContent = bad
        ? bad + ' of the six ratios ' + (bad === 1 ? 'is not a square' : 'are not squares') + ' in F' + low(q) + '. By Proposition A.1, no fixed change of the local Clifford frames makes the whole SL₂(' + q + ') action uniform.'
        : 'All six ratios are squares in F' + low(q) + '. By Proposition A.1, a fixed change of the local Clifford frames makes the whole SL₂(' + q + ') action uniform.';
    }
    return { draw, save: () => ({ code, block, j }), restore: v => { ({ code, block, j } = v); draw(); } };
  }

  const scenes = { conic, sites };
  const captions = {
    conic: 'The code is the kernel of the matrix Hₜ of Section 6, so m = 3 and the encoder has five physical qudits. The drawing is a finite plane: its places are the pairs of field elements, and a line that meets none of the marked points is left out. Everything is computed exactly for the field and parameter shown. The theorem covers all lengths 2m with m ≥ 2 and every odd prime q.',
    sites: 'The code holds the values of all polynomials of degree at most two at the points xᵢ, a generalized Reed–Solomon code with m = 3. A block (a b ; c d) acts on Pauli labels, and (a b) is its first row. The numbers sᵢ carry the code onto its dual. A is the block at the input site j. The logical matrix is A with the signs of b and c changed, as the proof of Theorem 1.1 explains.',
  };
  return {
    show(scene) {
      current = null;
      if (!scenes[scene]) return;
      const box = element('div', '', 'figure-body mds');
      $('model').replaceChildren(box);
      $('caption').textContent = captions[scene];
      current = scenes[scene](box);
      current.scene = scene;
      current.draw();
    },
    save: () => current ? { scene: current.scene, state: current.save() } : null,
    restore(scene, saved) { if (current && saved?.scene === scene) current.restore(saved.state); },
  };
}
