// Horn's quaternion method. Match by UniProt residue number and amino acid.
const axes=[0,1,2]
const mean=rows=>axes.map(i=>rows.reduce((s,r)=>s+r[i],0)/rows.length)
const sub=(a,b)=>axes.map(i=>a[i]-b[i])
const mul=(m,v)=>m.map(row=>row.reduce((s,x,i)=>s+x*v[i],0))
export function fit(ref,mobile){
 const ids=Object.keys(ref).filter(i=>mobile[i]?.[0]===ref[i][0]).map(Number)
 if(ids.length<3)throw Error('Недостаточно общих позиций')
 function center(data){
   const rows=ids.map(i=>data[i].slice(1,4)),c=mean(rows)
   return rows.map(p=>sub(p,c))
 }
 const a=center(ref),b=center(mobile)
 const [[xx,xy,xz],[yx,yy,yz],[zx,zy,zz]]=axes.map(i=>axes.map(j=>b.reduce((s,p,k)=>s+p[i]*a[k][j],0)))
 const h=[[xx+yy+zz,yz-zy,zx-xz,xy-yx],[yz-zy,xx-yy-zz,xy+yx,zx+xz],
          [zx-xz,xy+yx,yy-zz-xx,yz+zy],[xy-yx,zx+xz,yz+zy,zz-xx-yy]]
 const shift=Math.max(...h.map(r=>r.reduce((s,t)=>s+Math.abs(t),0)))
 if(!shift)throw Error('Нулевой разброс координат')
 h.forEach((row,i)=>row[i]+=shift)
 let best=-Infinity,q
 for(let j=0;j<4;j++){
   let v=h.map((_,i)=>+(i===j))
   for(let k=0;k<300;k++){
     const next=mul(h,v),norm=Math.hypot(...next)
     if(!norm)break
     const u=next.map(t=>t/norm),err=Math.hypot(...u.map((t,i)=>t-v[i]))
     v=u
     if(err<1e-13)break
   }
   const value=mul(h,v).reduce((s,t,i)=>s+t*v[i],0)
   if(value>best){best=value;q=v}
 }
 const [w,x,y,z]=q
 const rot=[[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],
            [2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],
            [2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)]]
 const aligned=b.map(v=>mul(rot,v))
 const distances=a.map((p,i)=>Math.hypot(...sub(p,aligned[i])))
 return {ids,a,b:aligned,distances,rmsd:Math.sqrt(distances.reduce((s,d)=>s+d*d,0)/ids.length)}
}

export function parseAF(text,seq){
 const letters='ARNDCQEGHILKMFPSTWYV'
 const names='ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(' ')
 const rows=[]
 for(const line of text.split('\n')){
   if(!line.startsWith('ATOM  ')||line.slice(12,16).trim()!=='CA')continue
   const p=[30,38,46,60].map(i=>parseFloat(line.slice(i,i+(i===60?6:8))))
   if(line[21]!=='A'||Number(line.slice(22,26))!==rows.length+1||
      letters[names.indexOf(line.slice(17,20))]!==seq[rows.length]||
      !p.every(Number.isFinite)||p[3]<0||p[3]>100)throw Error('Проверьте цепь A, последовательность и формат PDB')
   rows.push(p)
 }
 if(rows.length!==seq.length)throw Error('Нужна полная модель AlphaFold F1 для выбранного белка')
 return {points:rows,seq}
}
