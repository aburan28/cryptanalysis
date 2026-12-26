// Independent finite audit. No producer imports. Coordinates here are strict.
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
const raw = JSON.parse(readFileSync(process.argv[2], 'utf8'))
const tiny = raw.panel === 'tiny'
assert(tiny || raw.panel === 'fresh')
const expected = tiny ? Array.from({length:28}, (_,i)=>[3+(i>>2),1+i%4]) :
  [[13,2],[19,3],[27,4]]
assert.deepEqual(raw.rows.map(r=>[r.B,r.h]),expected)
const triples = B => {
  const out = []
  for(let k=2;k<B;k++) for(let j=1;j<k;j++) for(let i=0;i<j;i++) out.push([i,j,k])
  return out
}
const pairs = (t,s) => [t[s]-s,t[s+1]-s-1]
const hits = (t,[s,a,b],h) => {
  const [x,y] = pairs(t,s)
  return a*h<=x && x<(a+1)*h && b*h<=y && y<(b+1)*h
}
const checkCover = (ts,tiles,h) => {
  const keys = tiles.map(()=>new Map())
  for (const t of ts) {
    let seen = 0
    tiles.forEach((g,l)=>{
      assert([0,1].includes(g[0]))
      if(!hits(t,g,h)) return
      seen++
      const [x,y] = pairs(t,g[0])
      const key = (x%h)*h+y%h
      if(keys[l].has(key)) assert.equal(keys[l].get(key),x+','+y)
      keys[l].set(key,x+','+y)
    })
    assert.equal(seen,1)
  }
  return keys
}
let tests=0, packChecks=0, incidences=0, matches=0, falseCertificates=0
for(const r of raw.rows) {
  const {B,h,tiles} = r
  const ts = triples(B)
  const n = Math.floor((B-3)/h)+1
  assert.equal(r.n,n)
  const packing = ts.filter(([i,j,k])=>i%h===0 && (j-1)%h===0 && i+k===2*j)
  for(const [a,b] of [[0,1],[0,2],[1,2]]) {
    assert.equal(new Set(packing.map(t=>t[a]+','+t[b])).size,packing.length)
    packChecks+=packing.length
  }
  const keys = checkCover(ts,tiles,h)
  const sizes = keys.map(m=>m.size)
  assert(sizes.every(s=>s>0 && s<=h*h))
  assert.equal(sizes.reduce((x,y)=>x+y),r.extraction_pairs)
  assert.equal(tiles.length,packing.length)
  assert.equal(r.guards,tiles.length)
  assert.equal(r.triples,ts.length)
  assert.equal(r.setup_triples,ts.length)
  assert.equal(r.verification_incidences,ts.length*tiles.length)
  assert.equal(r.search_projections,ts.length*6*(n+1))
  assert.equal(r.matrix_bits,r.verification_incidences)
  assert.equal(r.arity,2)
  assert.equal(r.degree,ts.length)
  assert.equal(r.index_bits,Math.ceil(Math.log2(B)))
  assert.equal(r.mutations,3)
  assert.equal(r.rank,tiles.length) // disjoint nonempty support
  for (let c=0;c<=n;c++) {
    assert.equal(r.cut_costs[c],c*(c+1)/2+(n-c)*(n-c+1)/2)
  }
  assert.equal(r.cut_costs[r.cut],packing.length)
  assert.equal(r.singleton,ts.filter(([i,j,k])=>i+k===2*j).length)
  assert.equal(r.row,new Set(ts.map(t=>t[1])).size)
  assert.equal(r.unrestricted,1)
  // Reconstruct dispersed pair sets from quotient labels, independently
  // of the producer's inverse map, and compare covered pairs and sizes.
  for(let arm=0;arm<3;arm++) {
    const table = new Set(), groups=[]
    for(let a=0;a<n;a++) for(let b=0;b<n;b++) {
      let cnt=0
      for(let x=0;x<h;x++) for(let y=0;y<h;y++) {
        const u=a*h+x, v=((b+[0,x,x*y][arm])%n)*h+y
        if(u>v || v>=B-2) continue
        const key=u*B+v
        assert(!table.has(key))
        table.add(key)
        cnt++
      }
      if(cnt) groups.push(cnt)
    }
    assert.deepEqual(r.arms[arm],[groups.length,Math.max(...groups)])
    for(const [i,j] of ts) assert(table.has(i*B+j-1))
  }
  assert.throws(()=>checkCover(ts,tiles.slice(1),h),assert.AssertionError)
  for (const t of packing) assert.equal(tiles.filter(g=>hits(t,g,h)).length,1)
  tests+=ts.length
  incidences+=ts.length*tiles.length
}
// Recover a cyclic log table by intersecting a line with the cubic.
// No slope division or EC addition routine is imported.
const pts=[]
for(let x=0;x<7;x++) for(let y=0;y<7;y++) if((y*y-x*x*x-3)%7===0) pts.push([x,y])
assert.equal(pts.length,12)
const neg=([x,y])=>[x,7-y]
const [u,v]=pts[0]
const orbit=[null,pts[0]]
for(let r=1;r<12;r++) {
  const [x,y]=orbit[r]
  const [a,b]=r===1 ? [3*u*u,-2*v] : [y-v,u-x]
  const line=pts.filter(([s,t])=>(a*(s-u)+b*(t-v))%7===0)
  let third=line.find(q=>q!==pts[0] && q!==orbit[r])
  if(!third) {
    // Either endpoint may be the tangent point.
    const tangent=line.filter(([s,t])=>(a*2*t+b*3*s*s)%7===0)
    assert.equal(tangent.length,1)
    third=tangent[0]
  }
  const next=pts.find(q=>q.toString()===neg(third).toString())
  assert(next && !orbit.includes(next))
  orbit.push(next)
}
assert.deepEqual(orbit[12],neg(pts[0]))
const logs = pts.map(q=>orbit.indexOf(q))
assert.deepEqual(raw.field.map(f=>f.B),tiny?[3,4,5,6]:[])
for(const f of raw.field) {
  assert.deepEqual(f.targets.map(t=>t[0]),pts)
  const ts=triples(f.B)
  for(const [id,[,ws]] of f.targets.entries()) {
    const truth=[]
    for(const t of ts) for(let m=0;m<8;m++) {
      const sum=t.reduce((s,i,l)=>s+logs[2*i+((m>>l)&1)],0)
      if(sum%13===logs[id]) truth.push([...t,m])
    }
    assert.deepEqual(truth.sort(),ws.sort())
    for(const row of raw.rows.filter(r=>r.B===f.B)) {
      // Reject a guard if even one signed witness projects into it.
      const safe=row.tiles.filter(g=>!truth.some(t=>hits(t,g,row.h)))
      const accepted=ts.every(t=>safe.some(g=>hits(t,g,row.h)))
      assert.equal(accepted,truth.length===0)
      if(!accepted) falseCertificates++
    }
    matches++
  }
}
console.log(JSON.stringify({panel:raw.panel,cases:raw.rows.length,tests,packChecks,
  incidences,matches,falseCertificates,passed:true}))
