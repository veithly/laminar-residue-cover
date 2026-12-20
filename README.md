# laminar-residue-cover

Exact, dependency-free JavaScript for choosing residue classes whose moduli form a divisibility chain. Both solvers return the maximum attainable coverage and explicit phase pairs [modulus, residue]. This is a CommonJS library, not a CLI. It performs no file, network, or process operations.

## Examples

```js
const { maxUniformCoverage, maxWeightedCoverage } = require('laminar-residue-cover');

const uniform = maxUniformCoverage([2, 4, 8], [1, 0, 2], { period: 48n });
// uniform.covered === 36n

const weighted = maxWeightedCoverage([2, 4], [1, 1], [4n, 2n, 1n, 2n]);
// weighted.covered === 8n; one optimum is [[2, 1], [4, 0]].
```

## API and counting

- `maxUniformCoverage(moduli, multiplicities, options?)`: counts integers covered in one complete period. The default period is the largest modulus; an explicit `period` may be a positive `BigInt` or safe integer divisible by that modulus.
- `maxWeightedCoverage(moduli, multiplicities, weights, options?)`: `weights[r]` is the total nonnegative mass at residue `r` modulo the largest modulus. The array must have exactly that many entries. Exact nonnegative `BigInt` weights of arbitrary magnitude are accepted. Safe nonnegative integer `Number` weights are converted to `BigInt`; fractional or unsafe Number weights are rejected. To handle a finite set or multiset, aggregate its weights by residue before calling.
- Both return `{ covered: bigint, phases: Array<[number, number]> }`. Moduli are positive safe integers; multiplicities are nonnegative safe integers. Inputs can be unsorted; repeated moduli are merged by summing their multiplicities. The distinct sorted moduli must form a divisibility chain.
- `countMode: 'atMost'` (default) allows fewer phases than the quota. `countMode: 'exact'` fills every quota, including zero-benefit phases where needed. Exact fillers can overlap other selected classes; they do not reduce the optimum.
- `distinct: true` (default) forbids reusing an identical phase **at the same modulus**, not overlaps between different classes. Exact distinct quotas above the number of residues throw `RangeError`. `distinct: false` allows repeated phase pairs when filling exact quotas. For at-most counting repeats never help, and the solver does not add them.

## What is exact

For a uniform period L, the optimum is `min(L, sum_i k_i * (L/d_i))`; a mixed-radix ordering of the finest residues gives aligned disjoint placements until the requested placements are exhausted or coverage is complete.

For arbitrary weights the per-modulus maxima do not suffice. The library uses a laminar-tree dynamic program: at a node either choose its phase and collect the whole subtree, or distribute the per-level budget across disjoint children. It never reports a partial result as optimal. In the weighted example, choosing the heavier even class first gives 7, while the best joint choice gives 8.

## Search limits

The uniform solver takes at most O(P * t) work to construct P phases at t levels, plus input sorting/normalization. The weighted solver caps the search multiplicity k_i at the number of possible phases at level i. Let `N = sum_i d_i`, `Q = product_i (k_i + 1)` and `B = product_i ((k_i + 1) * (k_i + 2) / 2)`. It uses O(N * B) candidate split operations and O(N * Q + B * t) stored entries, apart from input preprocessing and the cost of arithmetic on large integers. This is practical only when the budget grid and the finest modulus are small enough. The weighted search limits are checked before the search. The witness-size limit is enforced while the witness is constructed (and up front for an exact quota):

| Option | Default | Guard |
|---|---:|---|
| `maxNodes` | 100,000 | Weighted tree vertices, excluding the dummy root |
| `maxBudgetStates` | 50,000 | Size Q of the budget grid; also subject to the index type limit |
| `maxWork` | 10,000,000 | Exact weighted estimate N × B |
| `maxOutputPhases` | 200,000 | Returned phase pairs, including exact fillers |

An exceeded limit throws `RangeError`; no heuristic result is substituted. Increasing limits can increase time and memory substantially.

The included `node:test` suite exercises exact versus at-most semantics, oversized integers, limits, repeated phases, the counterexample, and independent brute-force phase-union oracles. Tests use standard Node facilities and require no dependencies.

MIT licensed.
