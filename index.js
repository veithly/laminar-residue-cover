'use strict';

const DEFAULTS = Object.freeze({
  countMode: 'atMost',
  distinct: true,
  maxOutputPhases: 200000,
  maxNodes: 100000,
  maxBudgetStates: 50000,
  maxWork: 10000000,
});

function integer(value, label, min = 0) {
  if (!Number.isSafeInteger(value) || value < min) {
    throw new RangeError(label + ' must be a safe integer >= ' + min);
  }
  return value;
}

function optionsOf(options) {
  if (!options || typeof options !== 'object' || Array.isArray(options)) {
    throw new TypeError('options must be an object');
  }
  const opts = {...DEFAULTS, ...options};
  if (!['atMost', 'exact'].includes(opts.countMode)) {
    throw new RangeError("countMode must be 'atMost' or 'exact'");
  }
  if (typeof opts.distinct !== 'boolean') {
    throw new TypeError('distinct must be a boolean');
  }
  for (const key of ['maxOutputPhases', 'maxNodes', 'maxBudgetStates', 'maxWork']) {
    integer(opts[key], key, 1);
  }
  return opts;
}

function normalize(moduli, multiplicities, opts) {
  if (!Array.isArray(moduli) || !Array.isArray(multiplicities) ||
      moduli.length !== multiplicities.length || !moduli.length) {
    throw new TypeError('moduli and multiplicities must be nonempty arrays of equal length');
  }
  const counts = new Map();
  for (let i = 0; i < moduli.length; i++) {
    const m = integer(moduli[i], 'modulus', 1);
    const count = integer(multiplicities[i], 'multiplicity');
    counts.set(m, (counts.get(m) ?? 0n) + BigInt(count));
  }

  const ds = [...counts.keys()].sort((a, b) => a - b);
  for (let i = 1; i < ds.length; i++) {
    if (ds[i] % ds[i - 1]) throw new RangeError('moduli must form a divisibility chain');
  }
  const requested = ds.map(m => counts.get(m));
  if (opts.countMode === 'exact') {
    if (opts.distinct && ds.some((m, i) => requested[i] > BigInt(m))) {
      throw new RangeError('more distinct phases requested than the modulus provides');
    }
    const total = requested.reduce((a, b) => a + b, 0n);
    if (total > BigInt(opts.maxOutputPhases)) {
      throw new RangeError('exact witness would exceed maxOutputPhases');
    }
  }

  // Repeated phases add no new coverage. Clip only the search budget, not
  // the requested exact count, which is handled when the witness is emitted.
  const ks = ds.map((m, i) => Number(requested[i] < BigInt(m) ? requested[i] : BigInt(m)));
  return {ds, ks, requested, M: ds.at(-1)};
}

function emitPhase(phases, item, opts) {
  if (phases.length >= opts.maxOutputPhases) throw new RangeError('witness exceeds maxOutputPhases');
  phases.push(item);
}

function finishWitness(phases, model, opts) {
  if (opts.countMode !== 'exact') return phases;
  const used = new Map(model.ds.map(d => [d, new Set()]));
  for (const [d, r] of phases) used.get(d).add(r);

  for (let i = 0; i < model.ds.length; i++) {
    const d = model.ds[i], set = used.get(d);
    let left = Number(model.requested[i]) - set.size;
    for (let r = 0; left > 0 && r < d; r++) {
      if (!set.has(r)) {
        emitPhase(phases, [d, r], opts);
        set.add(r);
        left--;
      }
    }
    // In exact/non-distinct mode, all distinct phases are already present
    // here. Repeating phase zero is valid and cannot change coverage.
    if (opts.distinct && left) throw new Error('internal distinct phase count invariant');
    while (left > 0) {
      emitPhase(phases, [d, 0], opts);
      left--;
    }
  }
  return phases;
}

function positivePeriod(value, M) {
  const x = typeof value === 'bigint' ? value : BigInt(integer(value, 'period', 1));
  if (x < 1n || x % BigInt(M)) throw new RangeError('period must be a positive multiple of the largest modulus');
  return x;
}

/**
 * Maximum number deleted in one complete uniform period.
 * Returns {covered: bigint, phases: Array<[modulus, residue]>}.
 */
function maxUniformCoverage(moduli, multiplicities, options = {}) {
  const opts = optionsOf(options), model = normalize(moduli, multiplicities, opts);
  const {ds, ks, M} = model;
  const period = positivePeriod(opts.period ?? M, M);
  const ratios = ds.map((m, i) => m / (i ? ds[i - 1] : 1));
  const phases = [];
  let filled = 0; // leaf ranks in the mixed-radix ordering
  for (let i = 0; i < ds.length && filled < M; i++) {
    const width = M / ds[i];
    for (let n = 0; n < ks[i] && filled < M; n++) {
      let prefix = filled / width, residue = 0;
      for (let j = i; j >= 0; j--) {
        const digit = prefix % ratios[j];
        prefix = Math.floor(prefix / ratios[j]);
        residue += digit * (j ? ds[j - 1] : 1);
      }
      emitPhase(phases, [ds[i], residue], opts);
      filled += width;
    }
  }
  return {covered: BigInt(filled) * (period / BigInt(M)), phases: finishWitness(phases, model, opts)};
}

function bigWeight(value) {
  if (typeof value === 'bigint') {
    if (value < 0n) throw new RangeError('weights must be nonnegative');
    return value;
  }
  return BigInt(integer(value, 'weight'));
}

function algebra(ks, opts, ds) {
  let nr = 0n, q = 1n, p = 1n;
  for (const d of ds) nr += BigInt(d);
  for (const k of ks) {
    q *= BigInt(k) + 1n;
    p *= (BigInt(k) + 1n) * (BigInt(k) + 2n) / 2n;
  }
  if (nr > BigInt(opts.maxNodes)) throw new RangeError('tree exceeds maxNodes');
  if (q > BigInt(opts.maxBudgetStates) || q >= 4294967296n) {
    throw new RangeError('budget grid exceeds maxBudgetStates or the index representation');
  }
  if (nr * p > BigInt(opts.maxWork)) throw new RangeError('exact convolution exceeds maxWork');
  const size = Number(q);
  let power = 1;
  const strides = ks.map(k => { const s = power; power *= k + 1; return s; });
  const vectors = Array.from({length: size}, (_, idx) =>
    ks.map((k, i) => Math.floor(idx / strides[i]) % (k + 1)));
  const splits = vectors.map(v => {
    const out = [];
    function enumerate(i, index) {
      if (i === v.length) { out.push(index); return; }
      for (let k = 0; k <= v[i]; k++) enumerate(i + 1, index + k * strides[i]);
    }
    enumerate(0, 0);
    return out;
  });
  return {size, vectors, splits};
}

/**
 * Maximum deleted mass on an arbitrary nonnegative weighted residue set.
 * weights[r] is the total mass at residue r modulo the largest modulus.
 * Returns {covered: bigint, phases: Array<[modulus, residue]>}.
 */
function maxWeightedCoverage(moduli, multiplicities, weights, options = {}) {
  const opts = optionsOf(options), model = normalize(moduli, multiplicities, opts);
  const {ds, ks, M} = model;
  if (!Array.isArray(weights) || weights.length !== M) {
    throw new RangeError('weights must have one entry per residue of the largest modulus');
  }
  // Check the exact search limits before copying the supplied weights.
  const {size, vectors, splits} = algebra(ks, opts, ds);
  const mass = ds.map(d => Array(d).fill(0n));
  for (let x = 0; x < M; x++) {
    const w = bigWeight(weights[x]);
    for (let j = 0; j < ds.length; j++) mass[j][x % ds[j]] += w;
  }

  function combine(children) {
    let value = Array(size).fill(0n);
    const history = [];
    for (const child of children) {
      const next = new Array(size), selected = new Uint32Array(size);
      for (let b = 0; b < size; b++) {
        let best = -1n, at = 0;
        for (const s of splits[b]) {
          // No mixed-radix borrow: s is coordinatewise <= b.
          const x = value[b - s] + child.value[s];
          if (x > best) { best = x; at = s; }
        }
        next[b] = best; selected[b] = at;
      }
      history.push(selected);
      value = next;
    }
    return {value, children, history};
  }

  function node(level, residue) {
    const children = [];
    if (level + 1 < ds.length) {
      for (let r = residue; r < ds[level + 1]; r += ds[level]) {
        children.push(node(level + 1, r));
      }
    }
    const merged = combine(children), take = new Uint8Array(size);
    const w = mass[level][residue];
    for (let i = 0; i < size; i++) {
      if (vectors[i][level] > 0 && w > merged.value[i]) {
        merged.value[i] = w;
        take[i] = 1;
      }
    }
    return {...merged, level, residue, take};
  }

  const root = combine(Array.from({length: ds[0]}, (_, r) => node(0, r)));
  const phases = [];
  function recover(t, b) {
    if (t.take && t.take[b]) {
      emitPhase(phases, [ds[t.level], t.residue], opts);
      return;
    }
    for (let i = t.children.length - 1; i >= 0; i--) {
      const s = t.history[i][b];
      recover(t.children[i], s);
      b -= s;
    }
  }

  // The maximum index has all budget coordinates at their maxima.
  recover(root, size - 1);
  return {covered: root.value[size - 1], phases: finishWitness(phases, model, opts)};
}

module.exports = {maxUniformCoverage, maxWeightedCoverage};
