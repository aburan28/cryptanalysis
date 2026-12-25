// Rebuild the examples in strict i < j < k coordinates, without panel inputs.
import assert from 'node:assert/strict'

const slots = [[0, 1], [1, 2], [0, 2]]
const key = (t, s) => slots[s].map(i => t[i]).join(',')
function check(triples, groups, cap) {
  for (const {slot, pairs} of groups) {
    assert(slot === 0 || slot === 1)
    assert(pairs.size > 0 && pairs.size <= cap, 'capacity')
  }
  for (const t of triples) {
    const hits = groups.filter(g => g.pairs.has(key(t, g.slot)))
    assert.equal(hits.length, 1, 'partition')
  }
}

// Nine groups would have exactly enough space for the progressions.
// Only their projected pairs can occur. Enumerate all choices of adjacent
// pairs at the middle index. Charge a separate slot for each uncovered cell.
function excludeNine(ts, allowed, cap) {
  const required = slots.map(() => new Set())
  for (const t of ts) {
    const candidates = [0, 1, 2].filter(s => allowed[s].has(key(t, s)))
    assert(candidates.length)
    if (candidates.length === 1) {
      const s = candidates[0]
      required[s].add(key(t, s))
    }
  }
  assert.deepEqual(required.map(set => set.size), [15, 15, 0])
  const middle = ts.filter(t => t[1] === 6)
  assert.equal(middle.length, 36)
  const adjacent = [0, 1].map(s => [...new Set(middle.map(t => key(t, s)))])
  const masks = adjacent.map((pairs, s) => {
    assert.equal(pairs.length, 6)
    assert(pairs.every(p => !required[s].has(p)))
    return Array.from({length: 64}, (_, m) =>
      new Set(pairs.filter((_, i) => m & (1 << i))))
  })
  const groups = n => Math.ceil(n / cap)
  for (const left of masks[0]) for (const right of masks[1]) {
    const missed = middle.filter(t => !left.has(key(t, 0)) && !right.has(key(t, 1)))
    const ends = new Set(missed.map(t => key(t, 2)))
    assert(groups(15 + left.size) + groups(15 + right.size) + groups(ends.size) > 9)
  }
}

for (const [B, cap, optimum] of [[13, 4, 10], [19, 9, 9], [27, 16, 11]]) {
  const ts = []
  const sides = [new Set(), new Set()]
  for (let k = B - 1; k >= 2; k--) for (let j = k - 1; j >= 1; j--) {
    for (let i = j - 1; i >= 0; i--) {
      const t = [i, j, k]
      ts.push(t)
      const s = 2 * j < B - 1 ? 0 : 1
      sides[s].add(key(t, s))
    }
  }
  assert.equal(ts.length, B * (B - 1) * (B - 2) / 6)
  const groups = []
  for (const [slot, side] of sides.entries()) {
    const entries = [...side]
    for (let i = 0; i < entries.length; i += cap)
      groups.push({slot, pairs: new Set(entries.slice(i, i + cap))})
  }
  check(ts, groups, cap)
  assert.equal(groups.length, optimum)
  assert.throws(() => check(ts, groups.slice(1), cap), /partition/)
  assert.throws(() => check(ts, [...groups, groups[0]], cap), /partition/)
  assert.throws(() => check(ts, groups, cap - 1), /capacity/)

  const progressions = ts.filter(([i, j, k]) => i + k === 2 * j)
  const allowed = slots.map((_, s) => new Set(progressions.map(t => key(t, s))))
  assert(allowed.every(ps => ps.size === progressions.length))
  assert.equal(sides[0].size + sides[1].size, progressions.length)
  if (B === 13) {
    assert.equal(progressions.length, 9 * cap)
    excludeNine(ts, allowed, cap)
  } else {
    assert.equal(Math.ceil(progressions.length / cap), optimum)
  }
  console.log({B, cap, optimum, triples: ts.length, mutationsRejected: 3})
}
