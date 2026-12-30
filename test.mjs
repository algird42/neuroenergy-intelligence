import {test} from 'node:test'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {fit,parseAF} from './public/fit.mjs'
const genes=JSON.parse(readFileSync('public/data.json'))
// Reference values independently calculated via SVD.
for(const [key,n,exp,pred] of [['SOD2',198,.69929545,.29962391],['SLC6A4',535,.44221493,1.02943019]]){
 test(key,()=>{
  const g=genes[key],[a,b]=Object.values(g.pdb)
  const model=Object.fromEntries(g.points.map((p,i)=>[i+1,[g.seq[i],...p]]))
  const result=fit(a,model)
  assert.equal(result.ids.length,n)
  assert.ok(Math.abs(result.rmsd-pred)<1e-6)
  assert.ok(Math.abs(fit(a,b).rmsd-exp)<1e-6)
 })
}
test('reject incompatible file',()=>assert.throws(()=>parseAF('','ABC')))
import {hypothesis} from './public/hypotheses.mjs'
test('hypothesis contrasts',()=>{
 const sets=JSON.parse(readFileSync('public/cohorts.json'))
 const h=hypothesis('IL6',null,sets.ven.IL6)
 assert.match(h.body,/ниже/)
 assert.equal(h.source,'GSE132312')
 assert.throws(()=>hypothesis('x',null,{yes:[0,null],no:[2,1]}))
 const probe=Object.keys(genes.SLC6A4.probes)[0]
 const data=genes.SLC6A4.probes[probe]
 assert.match(hypothesis('SLC6A4',probe,{yes:data.DLX1,no:data.DLX0}).body,/выше/)
})
import {csv,respiration} from './public/compare.mjs'
test('export includes both independent GEO series only',()=>{
 const panel=JSON.parse(readFileSync('public/comparison.json'))
 const lines=csv(panel).trimEnd().split('\r\n')
 assert.equal(lines.length,41)
 assert.equal(lines.filter(l=>l.startsWith('GSE132314,')).length,20)
 assert.equal(lines.filter(l=>l.startsWith('GSE132312,')).length,20)
 assert.ok(lines.every(l=>l.split(',').length===11))
 assert.equal(respiration.length,6)
})
