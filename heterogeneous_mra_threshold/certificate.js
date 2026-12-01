// Exact certificate for the raw-moment Jacobian. Node.js, no packages.
// node certificate.js                 Verify the recorded certificate.
// node certificate.js --emit          Recompute the certificate and print JSON.
"use strict";
const {createHash} = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");

const K = 16, p = 91, q = 251, D = K * p + K - 1;
const mod = n => ((n % q) + q) % q;
function inverse(n) {
    for (let v = 1; v < q; v++) if (mod(v * n) === 1) return v;
    throw new Error("Noninvertible denominator " + n);
}
const invP = inverse(p);
const sumWeights = K * (K + 1) / 2;
const weights = Array.from({length: K}, (_, j) => mod((j + 1) * inverse(sumWeights)));
function hashResidue(label) {
    return createHash("sha256").update(label, "utf8").digest().readUInt32BE(0) % q;
}
const X = Array.from({length: K}, (_, j) =>
    Array.from({length: p}, (_, i) => hashResidue("mra-raw-v1/" + j + "/" + i)));

function compare(a, b) {
    for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return a[i] - b[i];
    return 0;
}
// Shift each distinct member to zero, sort, and take the lexicographically
// least tuple. All other sorted shifts have strictly positive first element.
function canonical(t) {
    return t.every(h => {
        const shifted = t.map(i => (i + p - h) % p).sort((a, b) => a - b);
        return compare(t, shifted) <= 0;
    });
}
function momentRows() {
    const rows = [[0]];
    for (let a = 0; a < p; a++) if (canonical([0, a])) rows.push([0, a]);
    for (let a = 0; a < p; a++)
        for (let b = a; b < p; b++)
            if (canonical([0, a, b])) rows.push([0, a, b]);
    return rows;
}
const rows = momentRows();

// The first Kp columns are templates (component-major), followed by K-1
// independent weights. Differentiate each slot even when indices coincide.
function jacobianRow(t) {
    const out = new Uint8Array(D);
    const averages = [];
    for (let j = 0; j < K; j++) {
        let value = 0;
        const partial = new Int32Array(p);
        for (let s = 0; s < p; s++) {
            const ix = t.map(i => (s + i) % p);
            const product = ix.reduce((a, i) => a * X[j][i], 1);
            value += product;
            for (let h = 0; h < t.length; h++) {
                let derivative = 1;
                for (let k = 0; k < t.length; k++) if (k !== h) derivative *= X[j][ix[k]];
                partial[ix[h]] += derivative;
            }
        }
        averages.push(mod(value * invP));
        for (let i = 0; i < p; i++) out[j * p + i] = mod(partial[i] * weights[j] * invP);
    }
    for (let j = 0; j < K - 1; j++) out[K * p + j] = mod(averages[j] - averages[K - 1]);
    return out;
}

// Independently check the derivative in one direction, via exact evaluation
// of the original raw moments. Along a line each moment has degree <= 4.
function checkDirection(matrix) {
    const v = Array.from({length: D}, (_, i) => hashResidue("mra-tangent/" + i));
    const weightTangent = v.slice(K * p);
    weightTangent.push(mod(-weightTangent.reduce((a, b) => a + b, 0)));
    const evalAt = h => {
        const Z = X.map((xx, j) => xx.map((z, i) => mod(z + h * v[j * p + i])));
        const pi = weights.map((w, j) => mod(w + h * weightTangent[j]));
        return rows.map(t => {
            let total = 0;
            for (let j = 0; j < K; j++) {
                let avgNumerator = 0;
                for (let s = 0; s < p; s++) {
                    let product = 1;
                    for (const r of t) product *= Z[j][(r + p - s) % p];
                    avgNumerator += product;
                }
                total += pi[j] * mod(avgNumerator);
            }
            return mod(total * invP);
        });
    };
    const [m2, m1, p1, p2] = [-2, -1, 1, 2].map(evalAt);
    rows.forEach((_, r) => {
        const slope = mod((m2[r] - 8 * m1[r] + 8 * p1[r] - p2[r]) * inverse(12));
        const dot = mod(matrix[r].reduce((a, z, c) => a + z * v[c], 0));
        assert.equal(slope, dot, "Directional derivative failed at row " + r);
    });
}
// Return original pivot row IDs, and the product of pivots in that row order.
// All entries are in [0,250]. Inner-loop arithmetic is exact in Number.
function eliminate(A) {
    const order = A.map((_, i) => i);
    let product = 1;
    for (let c = 0; c < D; c++) {
        let r = c;
        while (r < A.length && A[r][c] === 0) r++;
        if (r === A.length) throw new Error("No pivot in column " + c);
        [A[c], A[r]] = [A[r], A[c]];
        [order[c], order[r]] = [order[r], order[c]];
        const pivotRow = A[c], inv = inverse(pivotRow[c]);
        product = mod(product * pivotRow[c]);
        for (let i = c + 1; i < A.length; i++) {
            const row = A[i], factor = mod(row[c] * inv);
            if (!factor) continue;
            row[c] = 0;
            for (let k = c + 1; k < D; k++)
                row[k] = (row[k] + q * q - factor * pivotRow[k]) % q;
        }
    }
    return {selected: order.slice(0, D), product};
}
function orderedDet(result) {
    let det = result.product;
    const ids = result.selected;
    for (let i = 0; i < ids.length; i++)
        for (let j = i + 1; j < ids.length; j++) if (ids[i] > ids[j]) det = -det;
    return mod(det);
}
function run() {
    const matrix = rows.map(jacobianRow);
    assert.equal(matrix.length, 1473);
    checkDirection(matrix);
    const matrixHash = createHash("sha256");
    matrix.forEach(row => matrixHash.update(row));
    const expectedPath = path.join(__dirname, "certificate.json");
    const emit = process.argv[2] === "--emit";
    // Verification uses only the specified square minor. Discovery uses all rows.
    const expected = emit ? null : JSON.parse(fs.readFileSync(expectedPath, "utf8").replace(/^\uFEFF/, ""));
    const input = emit ? matrix : matrix.filter((_, i) => !expected.omittedRowsZeroBased.includes(i));
    assert.equal(input.length, emit ? rows.length : D);
    const result = eliminate(input);
    const included = new Set(result.selected);
    const omitted = emit ? rows.map((_, i) => i).filter(i => !included.has(i)) : expected.omittedRowsZeroBased;
    const cert = {
        K, p, prime: q, dimensions: [rows.length, D],
        templateEntry: "uint32_be(sha256(utf8('mra-raw-v1/' + j + '/' + i))[0:4]) mod 251, decimal 0-based j,i",
        rationalWeights: "(j+1)/136, j=0,...,15; independent weights are j=0,...,14",
        matrixSha256RowMajorUint8: matrixHash.digest("hex"),
        omittedRowsZeroBased: omitted,
        omittedMomentIndices: omitted.map(i => rows[i]),
        determinantSortedRows: orderedDet(result),
    };
    assert.ok(cert.determinantSortedRows !== 0);
    if (emit) console.log(JSON.stringify(cert, null, 2));
    else {
        assert.deepEqual(cert, expected);
        console.log("Verified: " + rows.length + " x " + D + ", det = " +
            cert.determinantSortedRows + " mod " + q + ", omitted rows " + omitted.join(", "));
    }
}
run();
