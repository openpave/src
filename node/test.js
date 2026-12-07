// Test for the node addon.  Run by "meson test", or by hand with:
//     node test.js <path to openpave.node>
'use strict';
const assert = require('assert');
const path = require('path');

const OP = require(path.resolve(process.argv[2] || 'openpave.node'));

function close(a, b, tol, what) {
	assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)),
		`${what}: ${a} should be ${b}`);
}

assert.strictEqual(typeof OP.version, 'string');

// A three layer system with one load and three points down the centre.
const h = [100, 200, 0], E = [3000, 300, 100], v = [0.35, 0.35, 0.35];
const f = [1, 1, 1];
const pz = [0, 100, 300];

// All in one call.
const res = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40e3], [0.7], [0],
	[0, 0, 0], [0, 0, 0], pz, [0, 0, 0]);
assert.ok(res instanceof Float64Array);
assert.strictEqual(res.length, 3 * 27);
for (const x of res)
	assert.ok(Number.isFinite(x));
// The vertical stress at the surface under the load is the pressure
// (compression is negative), and the surface moves down.
close(res[2], -0.7, 1e-6, 'surface vertical stress');
assert.ok(res[14] > 0, 'surface deflection');
// Stress and deflection die away with depth.
assert.ok(Math.abs(res[27 + 2]) < Math.abs(res[2]));
assert.ok(res[2 * 27 + 14] < res[14]);

// Typed arrays work as arguments too.
const res2 = OP.OP_LE_Calc(0, Float64Array.from(h), E, v, f, [0], [0],
	[40e3], [0.7], [0], [0, 0, 0], [0, 0, 0], Float32Array.from(pz),
	Uint32Array.from([0, 0, 0]));
assert.deepStrictEqual(res2, res);

// The same system built up with a token gives the same answers.
const t = OP.OP_LE_Create();
assert.ok(t > 0);
for (let i = 0; i < h.length; i++)
	OP.OP_LE_AddLayer(t, h[i], E[i], v[i], f[i]);
OP.OP_LE_AddLoad(t, 0, 0, 40e3, 0.7, 0);
for (const z of pz)
	OP.OP_LE_AddPoint(t, 0, 0, z, 0);
assert.strictEqual(OP.OP_LE_NumResults(t), 0);
assert.throws(() => OP.OP_LE_Results(t), /No results/);
OP.OP_LE_Calculate(t, 0);
assert.strictEqual(OP.OP_LE_NumResults(t), 3);
const all = OP.OP_LE_Results(t);
assert.strictEqual(all.length, 3 * 27);
// The points are kept in order, so each must match one of the first set.
for (let i = 0; i < 3; i++) {
	const one = OP.OP_LE_Result(t, i);
	assert.deepStrictEqual(one, all.subarray(i * 27, (i + 1) * 27));
	let found = false;
	for (let j = 0; j < 3 && !found; j++)
		found = one.every((x, k) =>
			Math.abs(x - res[j * 27 + k]) <= 1e-9 * Math.max(1, Math.abs(x)));
	assert.ok(found, `token result ${i} matches`);
}
assert.throws(() => OP.OP_LE_Result(t, 3), RangeError);
OP.OP_LE_Reset(t);

// Load groups: two groups with different loads at the same place.
const tg = OP.OP_LE_Create();
for (let i = 0; i < h.length; i++)
	OP.OP_LE_AddLayer(tg, h[i], E[i], v[i], f[i]);
OP.OP_LE_AddGroupLoad(tg, 0, 0, 0, 40e3, 0.7, 0);
OP.OP_LE_AddGroupLoad(tg, 1, 0, 0, 80e3, 0.7, 0);
OP.OP_LE_AddPoint(tg, 0, 0, 0, 0);
OP.OP_LE_Calculate(tg, 0);
assert.strictEqual(OP.OP_LE_NumGroups(tg), 2);
const g0 = OP.OP_LE_GroupResults(tg, 0), g1 = OP.OP_LE_GroupResults(tg, 1);
assert.strictEqual(g0.length, 27);
const single = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40e3], [0.7], [0],
	[0], [0], [0], [0]);
close(g0[14], single[14], 1e-9, 'group 0 deflection');
assert.ok(g1[14] > g0[14], 'bigger load deflects more');
assert.deepStrictEqual(OP.OP_LE_GroupResult(tg, 1, 0), g1);
assert.throws(() => OP.OP_LE_GroupResults(tg, 2), RangeError);
OP.OP_LE_Reset(tg);

// Errors from the library are thrown, with its message.
assert.throws(() => OP.OP_LE_AddLayer(t, 100, 3000, 0.35, 1),
	/Invalid token/);
assert.throws(() => OP.OP_LE_Result(12345, 0), /Invalid token/);

// Bad arguments are caught before they get to the library.
assert.throws(() => OP.OP_LE_AddLayer('x', 100, 3000, 0.35, 1), TypeError);
assert.throws(() => OP.OP_LE_Calc(0, h, [3000], v, f, [0], [0], [40e3],
	[0.7], [0], [0], [0], [0], [0]), RangeError);
assert.throws(() => OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40e3], [0.7],
	[0], [0], [0], [0], [-1]), RangeError);

// Backcalculation: make deflections from known moduli, then recover them.
const px = [0, 200, 300, 450, 600, 900, 1200, 1500, 1800];
const zero = px.map(() => 0);
const bowl = OP.OP_LE_Calc(0, h, E, v, f, [0], [0], [40], [0], [150],
	px, zero, zero, zero);
const dz = px.map((_, i) => bowl[i * 27 + 14]);
const back = OP.OP_LE_BackCalc(1e-4, 0, 1e-12, 12, h, [2000, 200, 150], v, f,
	[0], [0], [40], [0], [150], px, zero, dz);
assert.strictEqual(back.converged, true);
assert.strictEqual(back.E.length, 3);
for (let i = 0; i < 3; i++)
	close(back.E[i], E[i], 0.02, `backcalculated modulus ${i + 1}`);
assert.throws(() => OP.OP_LE_BackCalc(1e-4, 0, 1e-12, 12, [], [], [], [],
	[0], [0], [40], [0], [150], px, zero, dz), /without layers/);

// Heat transfer: a uniform temperature with a matching surface stays put.
const nd = [0, 50, 100, 200, 300];
const ht = OP.OP_HT_Init([100, 200], [0.5, 0.5], nd, nd.map(() => 20), 1, 1);
assert.notStrictEqual(ht, 0, 'a token is never zero');
OP.OP_HT_Step(ht, [20, 20, 20], 20);
const temps = OP.OP_HT_Interpolate(ht, [25, 150, 250]);
assert.strictEqual(temps.length, 3);
for (const x of temps)
	close(x, 20, 1e-6, 'temperature');
OP.OP_HT_Reset(ht);
assert.throws(() => OP.OP_HT_Init([100, 200], [0.5, 0.5], nd,
	nd.map(() => 20), 3, 1), /bandwidth/);
// The depths to interpolate at can be in any order.
const nd2 = [0, 100, 200, 300];
const ht2 = OP.OP_HT_Init([300], [0.5], nd2, [0, 10, 40, 90], 1, 1);
const temps2 = OP.OP_HT_Interpolate(ht2, [250, 50, 300, 100, 150, 0]);
[65, 5, 90, 10, 25, 0].forEach((y, i) =>
	close(temps2[i], y, 1e-9, 'unsorted temperature'));
OP.OP_HT_Reset(ht2);
// A mesh that goes below the last layer is an error.
assert.throws(() => OP.OP_HT_Init([100, 100], [0.5, 0.5], nd2,
	nd2.map(() => 20), 1, 1), /below the layers/);

console.log('node addon: all tests passed');
