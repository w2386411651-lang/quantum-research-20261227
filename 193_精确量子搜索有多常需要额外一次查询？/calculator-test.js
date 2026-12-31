// Optional independent check of the local calculator with Node 18 or later.
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const crypto = require("node:crypto");
const assert = require("node:assert/strict");
function read(file) {
  return fs.readFileSync(path.join(__dirname, file), "utf8");
}
const code = read("calculator.html").split("<script>")[1].split("</script>")[0];
const { endpoint, queryCost } = vm.runInNewContext(code + "\n; ({ endpoint, queryCost })");
let rows = read("base/lengths.csv").trim().split(/\r?\n/).slice(1);
assert.equal(rows.length, 12267);
for (const row of rows) {
  const [n, d, s] = row.split(",").slice(0,3).map(Number);
  const {D,S} = queryCost(BigInt(n));
  assert.deepEqual([D,S], [d,s]);
}
const hash = crypto.createHash("sha256");
let last=1n, gaps=0;
for (let t=2; t<=1000000; ++t) {
  const {hi, extra} = endpoint(t);
  assert.ok(hi>last);
  hash.update(String(extra?hi:-hi)+"\n","ascii");
  gaps+=Number(extra);
  if (t%73===0 || t<=135 || t===1000000) {
    for (const n of [last+1n, (last+1n+hi)/2n, hi-1n, hi]) {
      const c = queryCost(n);
      assert.deepEqual([c.D,c.S,c.lo,c.hi,c.extra],
                       [t,t+Number(extra && n===hi), last+1n,hi,extra]);
    }
  }
  last=hi;
}
assert.equal(last,673181949097n);
assert.equal(gaps,833618);
for (const n of [-1n,0n,1n,last+1n,NaN,4,"7"]) assert.throws(()=>queryCost(n));
const digest=hash.digest("hex");
console.log("Signed endpoint SHA256:",digest);
assert.equal(digest,"211730b3a252423614aa3ebd75146398a31153637d393e3d0eded3765f4e7657");
console.log("PASS. Calculator endpoints and sampled queries match.");
