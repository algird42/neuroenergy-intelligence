const canvas=document.querySelector('canvas'), ctx=canvas.getContext('2d')
const hint=document.querySelector('#hint')
let labels=[],points=[], angle, tilt, zoom, projected=[], drag
const colors=['#448bff','#6ee2ff','#ffdb54','#ff8738']
function draw(){
 if(!points.length)return
 const {width:w,height:h}=canvas.getBoundingClientRect()
 const r=devicePixelRatio
 canvas.width=w*r; canvas.height=h*r
 ctx.scale(r,r)
 const c=Math.cos(angle),s=Math.sin(angle),a=Math.cos(tilt),b=Math.sin(tilt)
 const scale=Math.min(w,h)*zoom
 projected=points.map(([x,y,z,p,id])=>{
   const depth=z*c-x*s
   return [w/2+scale*(x*c+z*s),h/2+scale*(y*a-depth*b),depth*a+y*b,p,id]
 })
 ctx.lineCap='round'
 const segments=projected.slice(1).map((end,i)=>[projected[i],end])
 segments.sort(([u,v],[m,n])=>u[2]+v[2]-m[2]-n[2])
 for(const [u,v] of segments){
   if(u[4]+1!==v[4])continue
   const p=v[3]
   ctx.beginPath();ctx.moveTo(u[0],u[1]);ctx.lineTo(v[0],v[1])
   ctx.lineWidth=Math.max(2,scale*.018)
   ctx.strokeStyle='#061928';ctx.stroke()
   ctx.lineWidth*=.76
   ctx.globalAlpha=Math.min(1,Math.max(.4,.81+v[2]*.45))
   ctx.strokeStyle=p===-1?"#52e3c1":p===-2?"#ffb766":colors[p>=90?0:p>=70?1:p>=50?2:3]
   ctx.stroke();ctx.globalAlpha=1
 }
}
function reset(){
 angle=tilt=0;zoom=.86;draw()
 hint.textContent='Перетащите для вращения · Колесо для масштаба'
}
export function show(model){
 const axes=[0,1,2].map(i=>model.points.map(p=>p[i]))
 const center=axes.map(t=>(Math.max(...t)+Math.min(...t))/2)
 const size=Math.max(...axes.map(t=>Math.max(...t)-Math.min(...t)))
 labels=model.ids; points=model.points.map((p,j)=>[...center.map((v,i)=>(p[i]-v)/size),p[3],labels[j]])
 reset()
 canvas.onpointermove=e=>{
   if(drag){
     angle+=(e.clientX-drag[0])*.01;tilt-=(e.clientY-drag[1])*.01
     drag=[e.clientX,e.clientY];draw();return
   }
   let dist=15,nearest=-1
   projected.forEach(([x,y],i)=>{
     const d=Math.hypot(x-e.offsetX,y-e.offsetY)
     if(d<dist){dist=d;nearest=i}
   })
   hint.textContent=nearest<0?'Перетащите для вращения · Колесо для масштаба':
     model.tips[nearest]
 }
}
canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY]}
canvas.onlostpointercapture=()=>drag=null
function magnify(f){zoom=Math.min(6,Math.max(.3,zoom*f));draw()}
canvas.onwheel=e=>{e.preventDefault();magnify(Math.exp(-e.deltaY*.001))}
canvas.onkeydown=e=>{
 const k=e.key
 if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-'].includes(k))return
 e.preventDefault()
 angle+=.12*((k==='ArrowRight')-(k==='ArrowLeft'))
 tilt+=.12*((k==='ArrowUp')-(k==='ArrowDown'))
 magnify(k==='+'?1.1:k==='-'?.9:1)
}
document.querySelector('#reset').onclick=reset
new ResizeObserver(draw).observe(canvas)
