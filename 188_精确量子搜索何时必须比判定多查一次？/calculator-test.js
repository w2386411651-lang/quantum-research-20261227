// Run with Node.js 18 or later. No packages, browser or network are required.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const crypto = require("node:crypto");
const assert = require("node:assert/strict");

function read(file) {
  return fs.readFileSync(path.join(__dirname, file), "utf8");
}
const code = read("calculator.html").split("<script>")[1].split("</script>")[0];
const calc = vm.runInNewContext(code + "\n; ({ endpoint, queryCost, parseEntry," +
  " LIMIT, MAX_BUDGET, START, DIV, UNIT, A, B, K, G, ETA })");
const {endpoint, queryCost, parseEntry, LIMIT, MAX_BUDGET, START} = calc;
const reference = read("effective.py");
for (const name of ["A", "B", "K", "G", "ETA"]) {
  const value = reference.match(new RegExp("^" + name + "=(\\d+)\\s*$", "m"))[1];
  assert.equal(calc[name], BigInt(value), name);
}
assert.equal(calc.DIV, 10n**100n);
assert.equal(calc.UNIT, 10n**30n);
assert.equal(START, 1000000);
assert.equal(MAX_BUDGET, 100000000);
assert.equal(LIMIT, 6731819490971136n);
const rows = read("proofs/first/base/lengths.csv").trim().split(/\r?\n/).slice(1);
assert.equal(rows.length, 12267);
for (const row of rows) {
  const [n,d,s] = row.split(",");
  const {D,S} = queryCost(BigInt(n));
  assert.deepEqual([D,S], [Number(d),Number(s)], "n=" + n);
}

// Both reference digests were computed from effective.py endpoint(t).
// The encoding is the signed decimal endpoint followed by one LF.
// Use +N_t for an extra query, -N_t otherwise, with no literal plus sign.
function record(hash, result) {
  hash.update(String(result.extra ? result.hi : -result.hi) + "\n", "ascii");
}
function checkInterval(t, previous, {hi, extra}) {
  const lo = previous + 1n;
  assert.ok(hi >= lo);
  for (const n of [lo, (lo+hi)/2n, hi-1n, hi]) {
    const got = queryCost(n);
    assert.deepEqual([got.D, got.S, got.lo, got.hi, got.extra],
      [t, t + Number(extra && n === hi), lo, hi, extra], "n=" + n);
  }
}

const first = crypto.createHash("sha256");
let last = 1n, gaps = 0;
for (let t = 2; t <= START; t++) {
  const result = endpoint(t);
  assert.ok(result.hi > last);
  record(first, result);
  gaps += Number(result.extra);
  if (t <= 135 || t % 73 === 0 || t >= START-1) checkInterval(t, last, result);
  last = result.hi;
}
assert.equal(last, 673181949097n);
assert.equal(gaps, 833618);
const firstHash = first.digest("hex");
assert.equal(firstHash, "211730b3a252423614aa3ebd75146398a31153637d393e3d0eded3765f4e7657");
console.log("Budgets 2..1000000 SHA256:", firstHash);

// Includes 1000001 and 100000000. All integer products here are below 2^53.
const sample = crypto.createHash("sha256");
let sampledGaps = 0;
for (let i = 0; i < 4096; i++) {
  const t = START + 1 + Math.floor(i*(MAX_BUDGET-START-1)/4095);
  const result = endpoint(t);
  assert.ok(result.hi > last);
  record(sample, result);
  checkInterval(t, endpoint(t-1).hi, result);
  sampledGaps += Number(result.extra);
  last = result.hi;
}
const sampleHash = sample.digest("hex");
assert.equal(sampleHash, "2e65b6ade43e1d03d2a964a27c57924b17c2e72558c07863d7042294546d9110");
assert.equal(sampledGaps, 3419);
assert.equal(last, LIMIT);
assert.equal(queryCost(LIMIT).S, MAX_BUDGET+1);
console.log("4096 later budgets SHA256:", sampleHash);

for (const n of [0n,1n,LIMIT+1n,NaN,4,"7"]) assert.throws(() => queryCost(n));
for (const t of [1,MAX_BUDGET+1,3.4,"129",NaN]) assert.throws(() => endpoint(t));
assert.equal(parseEntry("6,731,819,490,971,136", false), LIMIT);
assert.equal(parseEntry("００６，７３１，８１９，４９０，９７１，１３６", false), LIMIT);
assert.equal(parseEntry("100,000,000", true), BigInt(MAX_BUDGET));
for (const s of ["", "1", "0", "-5", "3.2", "5e7", "3,4", "6731819490971137"]) {
  assert.throws(() => parseEntry(s, false));
}
assert.throws(() => parseEntry("100,000,001", true));
console.log("PASS. All 12267 tabulated lengths, both digests, sampled intervals and input limits match.");
