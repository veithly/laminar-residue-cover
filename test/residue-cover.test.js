'use strict';

const test = require('node:test');
const assert = require('node:assert/strict');
const {maxUniformCoverage, maxWeightedCoverage} = require('../index.js');

function actualWeight(phases, weights) {
  let n = 0n;
  for (let i = 0; i < weights.length; i++) {
    if (phases.some(([d, r]) => i % d === r)) n += BigInt(weights[i]);
  }
  return n;
}

function verifyPhases(phases, ds, quotas, exact = false, distinct = true) {
  const counts = new Map(), seen = new Set();
  for (const [d,r] of phases) {
    assert.ok(ds.includes(d));
    assert.ok(Number.isInteger(r) && r >= 0 && r < d);
    const key = d + ':' + r;
    if (distinct) assert.ok(!seen.has(key));
    seen.add(key);
    counts.set(d, (counts.get(d) ?? 0) + 1);
  }
  for (let i = 0; i < ds.length; i++) {
    const n = counts.get(ds[i]) ?? 0;
    if (exact) assert.equal(n, quotas[i]);
    else assert.ok(n <= quotas[i]);
  }
}

// Standalone oracle: choose exact distinct phase subsets at each level and
// enumerate unions by bit masks. Exact distinct and at-most optima coincide
// here because all weights are nonnegative and all quotas are feasible.
function oracleMasks(ds, q) {
  const limit = ds.at(-1);
  let current = [0];
  for (let i = 0; i < ds.length; i++) {
    const d = ds[i], phaseMasks = Array(d).fill(0), layer = [];
    for (let x = 0; x < limit; x++) phaseMasks[x % d] |= 1 << x;
    function choose(from, left, combined) {
      if (left === 0) { layer.push(combined); return; }
      for (let r = from; r + left <= d; r++) choose(r + 1, left - 1, combined | phaseMasks[r]);
    }
    choose(0, q[i], 0);
    const next = new Set();
    for (const old of current) for (const added of layer) next.add(old | added);
    current = [...next];
  }
  return current;
}

function bruteValue(masks, weights) {
  let best = 0n;
  for (const mask of masks) {
    let w = 0n;
    for (let i = 0; i < weights.length; i++) if (mask & (1 << i)) w += BigInt(weights[i]);
    if (w > best) best = w;
  }
  return best;
}

test('uniform exact formula with a BigInt period and alternate radices', () => {
  const period = 48n * (1n << 200n);
  const u = maxUniformCoverage([8,2,4], [2,1,0], {period, countMode:'exact'});
  assert.equal(u.covered, 3n * period / 4n);
  verifyPhases(u.phases, [2,4,8], [1,0,2], true);
  assert.equal(actualWeight(u.phases, Array(8).fill(1n)), 6n);
  const v = maxUniformCoverage([3,6,12], [1,2,2]);
  assert.equal(v.covered, 10n);
  assert.equal(actualWeight(v.phases, Array(12).fill(1)), 10n);
});

test('weighted residue optimum is not the sum of its individual maxima', () => {
  const q = [1,1], ds = [2,4];
  const a = [4n,2n,1n,2n], b = [4n,4n,1n,0n];
  const x = maxWeightedCoverage(ds, q, a), y = maxWeightedCoverage(ds, q, b);
  assert.equal(x.covered, 8n);
  assert.equal(y.covered, 9n);
  assert.equal(actualWeight(x.phases, a), x.covered);
  assert.equal(actualWeight(y.phases, b), y.covered);
  verifyPhases(x.phases, ds, q);verifyPhases(y.phases, ds, q);
});

test('weight arithmetic is exact beyond 512 bits', () => {
  const x = 1n << 513n, w = [4n*x+3n,2n*x,1n*x+7n,2n*x+4n];
  const ans = maxWeightedCoverage([2,4], [1,1], w);
  assert.equal(ans.covered, 8n*x+7n);
  assert.equal(actualWeight(ans.phases, w), ans.covered);
  assert.equal(ans.covered, bruteValue(oracleMasks([2,4],[1,1]), w));
});

test('at-most versus exact, same-modulus repetitions, zero weights', () => {
  const atMost = maxUniformCoverage([2,2], [2,3]);
  assert.equal(atMost.covered, 2n);
  verifyPhases(atMost.phases, [2], [5]);
  assert.throws(() => maxUniformCoverage([2,2], [2,3], {countMode:'exact'}), RangeError);
  const rep = maxUniformCoverage([2,2], [2,3], {countMode:'exact', distinct:false});
  assert.equal(rep.covered, 2n);
  verifyPhases(rep.phases, [2], [5], true, false);
  const weighted = maxWeightedCoverage([2,4,4], [1,1,2], [0n,0n,0n,0n], {countMode:'exact'});
  assert.equal(weighted.covered, 0n);
  verifyPhases(weighted.phases, [2,4], [1,3], true, true);
  const weightedRep = maxWeightedCoverage([2], [5], [4n,6n], {countMode:'exact', distinct:false});
  assert.equal(weightedRep.covered, 10n);
  verifyPhases(weightedRep.phases, [2], [5], true, false);
});

test('reject malformed chain, unsafe weights, impossible counts and undersized exact limits', () => {
  assert.throws(() => maxUniformCoverage([4,6], [1,1]), RangeError);
  assert.throws(() => maxUniformCoverage([4], [1], {period: 6n}), RangeError);
  assert.throws(() => maxWeightedCoverage([2], [1], [1n,-1n]), RangeError);
  assert.throws(() => maxWeightedCoverage([2], [1], [1n,Number.MAX_SAFE_INTEGER+1]), RangeError);
  assert.throws(() => maxWeightedCoverage([4], [1], [1n]), RangeError);
  assert.throws(() => maxWeightedCoverage([2,4], [1,1], [0n,0n,0n,0n], {maxWork:4}), RangeError);
  assert.throws(() => maxWeightedCoverage([2,4], [1,1], [0n,0n,0n,0n], {maxNodes:5}), RangeError);
  assert.throws(() => maxWeightedCoverage([2,4], [1,1], [0n,0n,0n,0n], {maxBudgetStates:3}), RangeError);
  assert.throws(() => maxWeightedCoverage([2], [3], [1n,1n], {countMode:'exact'}), RangeError);
  assert.throws(() => maxUniformCoverage([2], [3], {countMode:'exact',distinct:false,maxOutputPhases:2}), RangeError);
  assert.throws(() => maxUniformCoverage([2,4], [1,2], {maxOutputPhases:1}), RangeError);
});

test('exact weighted oracle exhaustive: 729 weight vectors times six quotas', () => {
  const ds = [2,6], qs = [[0,0],[0,2],[1,1],[1,2],[1,3],[2,3]];
  const surfaces = qs.map(q => oracleMasks(ds, q));
  for (let c=0; c<729; c++) {
    let z=c; const weights=[];
    for (let i=0; i<6; i++) { weights.push(BigInt(z%3)); z=Math.floor(z/3); }
    qs.forEach((q,i) => {
      const exact = (c + i) % 11===0;
      const ans = maxWeightedCoverage(ds, q, weights, {countMode: exact?'exact':'atMost'});
      assert.equal(ans.covered, bruteValue(surfaces[i], weights));
      assert.equal(actualWeight(ans.phases, weights), ans.covered);
      verifyPhases(ans.phases, ds, q, exact, true);
    });
  }
});

test('deterministic three-level BigInt-weight oracle and uniform witness comparisons', () => {
  const ds=[2,4,8]; let seed=0x45e93a17;
  const next=()=> (seed=(1664525*seed+1013904223)>>>0);
  for(let i=0;i<240;i++){
    const q=ds.map(d=>next()%(Math.min(d,3)+1));
    const weights=Array.from({length:8},()=>BigInt(next()>>>28)*(1n<<120n)+BigInt(next()>>>28));
    const masks=oracleMasks(ds,q), ans=maxWeightedCoverage(ds,q,weights);
    assert.equal(ans.covered,bruteValue(masks,weights));
    assert.equal(actualWeight(ans.phases,weights),ans.covered);
    verifyPhases(ans.phases,ds,q);
    const u=maxUniformCoverage(ds,q), units=Array(8).fill(1n);
    assert.equal(u.covered, bruteValue(masks,units));
    assert.equal(actualWeight(u.phases,units),u.covered);
    verifyPhases(u.phases,ds,q);
  }
});
