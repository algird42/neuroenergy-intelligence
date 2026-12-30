import {show} from './view.js'
import {fit,parseAF} from './fit.mjs'
const $=id=>document.getElementById(id)
const genes=await (await fetch('./data.json')).json()
const names={SLC6A4:'Переносчик серотонина',SLC6A2:'Переносчик норадреналина',BDNF:'Нейротрофический фактор мозга',SOD2:'Митохондриальная супероксиддисмутаза',ATP5F1A:'Альфа-субъединица АТФ-синтазы',SOD1:'Супероксиддисмутаза Cu/Zn'}
const modules={'A2 · BrainFold':['SLC6A4','SLC6A2','BDNF'],'A8 · MitoLife':['SOD2','ATP5F1A','SOD1']}
const link=(url,label)=>`<a href="${url}" target="_blank" rel="noopener noreferrer">${label} ↗</a>`
const geo=link('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146446','GSE146446')
const trial=link('https://clinicaltrials.gov/study/NCT01407094?tab=results','EMBARC')
const pub=(id,label)=>link('https://pubmed.ncbi.nlm.nih.gov/'+id+'/',label)
const af=g=>link('https://alphafold.ebi.ac.uk/entry/'+g.uid,'AlphaFold DB v'+g.version)
const pdb=id=>link('https://www.rcsb.org/structure/'+id,id)
const fmt=(n,d=3)=>n.toFixed(d).replace('.',',')
const stat=(a,b)=>`<div><b>${a}</b><small>${b}</small></div>`
let gene='SLC6A4',section='atlas',layer,request=0
const models={...genes}
let experimental=false
function buttons(id,choices,current,select){
 $(id).replaceChildren(...choices.map(key=>{
  const b=document.createElement('button')
  b.textContent=key
  b.classList.toggle('active',current===key)
  b.onclick=()=>select(key)
  return b
 }))
}
function bar(name,n,total,alt=false){
 return `<div class="flex"><strong>${name}</strong><span>${n} из ${total}　·　<b>${fmt(100*n/total,1)}%</b></span></div>
 <div class="bar ${alt?'alt':''}"><div style="width:${100*n/total}%"></div></div>`
}
function expression(g){
 const probes=Object.keys(g.probes)
 $('geo').innerHTML=`<div class="flex"><b class="kicker">GEO · Цельная кровь</b>${geo}</div>
 <h2>Ответ на лечение за 8 недель</h2>
 <p>203 участника с парными образцами. Доля с отметкой «ответ» показана для всей выборки и не зависит от выбора гена.</p>
 <div id="bars"></div>
 <div class="flex"><strong>Экспрессия ${gene}</strong><select aria-label="Зонд" id="probe">${probes.map(p=>'<option>'+p+'</option>').join('')}</select></div>
 <div id="stats"></div><small>Δ — среднее изменение сигнала T8 − T0. SD — стандартное отклонение парных изменений. Группы выделены по исходу лечения.</small>
 <p>По этим данным нельзя оценить тревогу, активность белка в мозге или предсказать индивидуальный ответ.</p>`
 function update(){
  const d=g.probes[$('probe').value]
  const arms={DLX:'Дулоксетин',PLB:'Плацебо'}
  $('bars').innerHTML=Object.entries(arms).map(([k,name])=>bar(name,d[k+1][0],d[k+1][0]+d[k+0][0],k==='PLB')).join('')
  $('stats').innerHTML='<table><tr><th>Группа</th><th>Ответ</th><th>n</th><th>Δ</th><th>SD</th></tr>'+
   ['DLX1','DLX0','PLB1','PLB0'].map(key=>{
    const [n,m,s]=d[key]
    return `<tr><td>${arms[key.slice(0,3)]}</td><td>${key.endsWith('1')?'Да':'Нет'}</td><td>${n}</td><td>${fmt(m,4)}</td><td>${fmt(s)}</td></tr>`
   }).join('')+'</table>'
 }
 $('probe').onchange=update
 update()
}
function structure(){
 const g=genes[gene],model=models[gene],layers={},codes=Object.keys(g.pdb)
 const useAF=model&&!experimental
 $('meta').innerHTML=`${af(g)}　·　средний pLDDT ${fmt(g.score,2)}　·　${link('https://www.uniprot.org/uniprotkb/'+g.uid,g.uid)}`
 const tips=ids=>ids.map(i=>g.seq[i-1]+i)
 for(const code of codes){
  const ids=Object.keys(g.pdb[code]).map(Number)
  layers[code]={ids,points:ids.map(i=>[...g.pdb[code][i].slice(1),-1]),tips:ids.map(i=>code+' · '+g.pdb[code][i][0]+i)}
 }
 if(model){
  const ids=model.points.map((_,i)=>i+1)
  layers.AlphaFold={...model,ids,tips:tips(ids).map((t,i)=>t+' · pLDDT '+model.points[i][3])}
 }
 if(codes.length){
  const ref=g.pdb[codes[0]]
  const mobile=useAF?Object.fromEntries(model.points.map((p,i)=>[i+1,[g.seq[i],...p]])):g.pdb[codes[1]]
  const result=fit(ref,mobile),{ids,a,b,rmsd,distances}=result
  const pair=codes[0]+' / '+(useAF?'AlphaFold':codes[1])
  const labels=tips(ids).map((t,i)=>t+' · Δ '+fmt(distances[i],2)+' Å')
  layers['Наложение']={ids:ids.concat(ids),points:[...a.map(v=>[...v,-1]),...b.map(v=>[...v,-2])],tips:labels.concat(labels)}
  $('compare').innerHTML=`<div class="stats">${stat(pair,'Бирюзовый / оранжевый')}${stat(fmt(rmsd,3)+' Å','RMSD по Cα')}${stat(ids.length+' / '+g.seq.length,'Общие позиции')}${stat(fmt(Math.max(...distances),2)+' Å','Максимальное отклонение')}</div>
  <p>${codes.map(pdb).join(' · ')}　Цепь A. ${gene==='SLC6A4'?'Комплексы с эсциталопрамом и пароксетином.':'Зрелый белок, смещение нумерации +24.'} ${useAF?'Первая структура сопоставлена с моделью.':'Сравниваются две экспериментальные структуры.'} Совмещены только одинаковые остатки. RMSD не измеряет эффективность лечения.</p><button id="swap">${useAF?'Сравнить две структуры PDB':'Сравнить с AlphaFold'}</button>`
  $('swap').onclick=()=>{experimental=!experimental;layer='Наложение';structure()}
 }else $('compare').innerHTML='<p>Для этого белка в сборке нет экспериментальной пары. Доступен просмотр полной модели AlphaFold.</p>'
 const keys=Object.keys(layers)
 $('hint').hidden=$('reset').hidden=document.querySelector('canvas').hidden=!keys.length
 $('legend').textContent=''
 if(!keys.length){
  $('layers').innerHTML='<p style="color:white">Координаты не загружены. В разделе FoldCheck выберите загрузку из базы или файл модели PDB.</p>'
  return
 }
 function display(k){
  $('legend').textContent=k==='AlphaFold'?'pLDDT　🔵 ≥90　🩵 70–90　🟡 50–70　🟠 <50':k==='Наложение'?codes[0]+' (бирюзовый) + '+(useAF?'AlphaFold':codes[1])+' (оранжевый)':'PDB · цепь A · Cα'
  layer=k;buttons('layers',keys,k,display);show(layers[k])}
 display(keys.includes(layer)?layer:keys[0])
}
function choose(key){
 request++
 gene=key
 experimental=false
 layer="AlphaFold"
 $('status').textContent=''
 const mod=Object.keys(modules).find(m=>modules[m].includes(key))
 buttons('modules',Object.keys(modules),mod,m=>choose(modules[m][0]))
 buttons('genes',modules[mod],key,choose)
 $('gene').textContent=key
 $('protein').textContent=names[key]+(key==='SOD1'?' · контроль для сравнения':'')+' · Homo sapiens'
 expression(genes[key])
 structure()
}
async function load(file){
 const token=++request,g=genes[gene]
 $('status').textContent='Проверяем модель…'
 try{
  if(file?.size>8000000)throw Error('Максимум 8 МБ')
  const model=file?parseAF(await file.text(),g.seq):await (await fetch('/api/model/'+g.uid)).json()
  if(token!==request)return
  if(model.seq!==g.seq)throw Error('Последовательность не совпадает')
  experimental=false
  models[gene]=model
  layer=Object.keys(g.pdb).length?'Наложение':'AlphaFold'
  structure()
  $('status').textContent='Модель загружена · pLDDT от оранжевого (низкий) до синего (высокий)'
 }catch(e){
  if(token===request)$('status').textContent=file?e.message:'Модель недоступна. Можно открыть файл AlphaFold PDB.'
 }
}
$('load').onclick=()=>load()
$('file').onchange=e=>{if(e.target.files[0])load(e.target.files[0]);e.target.value=''}
function therapy(){
 $('other').innerHTML=`<div class="grid"><article><b class="kicker">Дулоксетин · GEO</b>
 <h2>Динамика экспрессии в крови</h2><p>В выборке ${geo} есть две точки измерения и метка ответа. 96 участников получали дулоксетин, 107 — плацебо. Это подвыборка с образцами крови. Её доли ответа нельзя переносить на всех пациентов.</p>
 <button id="mito">Изучить SOD2 →</button><button id="sert">Изучить SLC6A4 →</button></article>
 <article><b class="kicker">Сертралин · ClinicalTrials.gov</b><h2>Тяжесть депрессии на 8-й неделе</h2>
 <p>${trial} · HAM-D17. Меньший балл соответствует меньшей выраженности симптомов.</p>
 <div id="result" role="status">Запрашиваем результаты из реестра…</div>
 <button id="refresh">Обновить из реестра</button></article>
 <article><b class="kicker">Тревожная депрессия · STAR*D</b><h2>Время до ремиссии</h2>
 <p>В ${pub('18172020','опубликованном анализе')} у 53,2% участников первого этапа исходный показатель тревоги и соматизации HAM-D был ≥ 7. В этой группе ремиссия отмечалась реже и наступала позже. Это критерий исследования, а не отдельный диагноз.</p><small>Использовано открытое резюме публикации. Индивидуальные записи STAR*D не загружаются.</small></article>
 <article><b class="kicker">Эсциталопрам и пароксетин · PDB</b><h2>Структуры переносчика серотонина</h2>
 <p>Сопоставьте цепи белка в двух экспериментальных комплексах ${pdb('5I71')} и ${pdb('5I6X')}. Просмотрщик показывает только Cα белка. Координаты лигандов не отображаются.</p><button id="pair">Сравнить структуры →</button></article></div>
 <p>У исследований разные участники и исходы. Прямое сравнение препаратов по этим материалам некорректно.</p>`
 $('mito').onclick=()=>openGene('SOD2')
 $('pair').onclick=$('sert').onclick=()=>openGene('SLC6A4')
 const result=$('result'),refresh=$('refresh')
 refresh.onclick=async()=>{
  refresh.disabled=true
  result.textContent='Запрашиваем результаты…'
  try{
   const rows=await (await fetch('/api/embarc')).json()
   result.innerHTML='<table><tr><th>Группа</th><th>Среднее</th><th>SD</th></tr>'+rows.map(([m,s],i)=>`<tr><td>${i?'Плацебо':'Сертралин'}</td><td>${fmt(m,2)}</td><td>${fmt(s,2)}</td></tr>`).join('')+'</table><p>Групповые значения в конце периода. Статистическая значимость здесь не оценивалась.</p>'
  }catch{result.textContent='Реестр недоступен. Откройте ссылку EMBARC или повторите запрос.'}
  refresh.disabled=false
 }
 refresh.click()
}
function openGene(g){gene=g;page('atlas');scrollTo(0,0)}
function page(id){
 section=id
 for(const k of ['atlas','therapy','sources'])$(k).classList.toggle('active',id===k)
 $('workspace').hidden=id!=='atlas'
 $('other').hidden=id==='atlas'
 $('title').textContent={atlas:'Атлас белков',therapy:'Антидепрессанты и лечение',sources:'Источники и методы'}[id]
 $('kicker').textContent={atlas:'A2 + A8　/　Депрессия и энергетика клеток',therapy:'A12　/　PharmaMind',sources:'NeuroEnergy　/　Методика'}[id]
 if(id==='atlas')choose(gene)
 if(id==='therapy')therapy()
 if(id==='sources')$('other').innerHTML=`<article>
 <h2>От образца крови до белка</h2>
 <p>${geo} · ${link('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558','GPL10558')}. Для каждого зонда рассчитана разность нормализованных сигналов между неделями 8 и 0 для одного участника, затем среднее и выборочное SD внутри групп. ATP5A1 обозначен современным символом ATP5F1A. Изменение сигнала не доказывает изменение митохондриального дыхания.</p>
 <h3>Структуры и уверенность</h3>
 <p>${af(genes[gene])} · Google DeepMind и EMBL-EBI, CC BY 4.0. Средний pLDDT относится к предсказанию, а не к экспериментальным координатам. ${['5I71','5I6X','1N0J','1MSD'].map(pdb).join(' · ')} · wwPDB, CC0. Метод Хорна минимизирует сумму квадратов расстояний между общими атомами Cα. Пропуски и несовпадающие аминокислоты исключаются.</p>
 <h3>Почему выводы о митохондриях предварительные</h3>
 <p>В ${pub('26126180','одной работе')} сообщалось о снижении дыхания клеток крови при депрессии. В ${pub('33383159','другой выборке')} различия не обнаружены. Эти исследования не измеряли функцию нейронов напрямую.</p>
 <h3>Клинические данные</h3><p>${trial} — актуальные групповые показатели из ClinicalTrials.gov. ${pub('18172020','STAR*D')} — открытая публикация. Нет связки участников между исследованиями, медицинских карт и закрытых архивов.</p></article>`
}
for(const id of ['atlas','therapy','sources'])$(id).onclick=()=>page(id)
page(section)
