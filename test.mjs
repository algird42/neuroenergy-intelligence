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
