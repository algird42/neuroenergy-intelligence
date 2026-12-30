import {compare} from './compare.mjs'
import {hypothesis} from "./hypotheses.mjs"
import {show} from './view.js'
import {fit,parseAF} from './fit.mjs'
const $=id=>document.getElementById(id)
const genes=await (await fetch('./data.json')).json()
const names={SLC6A4:'Переносчик серотонина',SLC6A2:'Переносчик норадреналина',BDNF:'Нейротрофический фактор мозга',SOD2:'Митохондриальная супероксиддисмутаза',ATP5F1A:'Альфа-субъединица АТФ-синтазы',SOD1:'Супероксиддисмутаза Cu/Zn'}
const modules=Object.fromEntries(['A2 · BrainFold','A8 · MitoLife'].map(m=>[m,Object.keys(genes).filter(k=>m.startsWith(genes[k].module))]))
const [drugs,sets,snapshots]=await Promise.all(['drugs','cohorts','papers'].map(async k=>(await fetch('./'+k+'.json')).json()))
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
  $('fitInfo').innerHTML=`<div class="stats">${stat(pair,'Бирюзовый / оранжевый')}${stat(fmt(rmsd,3)+' Å','RMSD по Cα')}${stat(ids.length+' / '+g.seq.length,'Общие позиции')}${stat(fmt(Math.max(...distances),2)+' Å','Максимальное отклонение')}</div>
  <p>${codes.map(pdb).join(' · ')}　Цепь A. ${gene==='SLC6A4'?'Комплексы с эсциталопрамом и пароксетином.':'Зрелый белок, смещение нумерации +24.'} ${useAF?'Первая структура сопоставлена с моделью.':'Сравниваются две экспериментальные структуры.'} Совмещены только одинаковые остатки. RMSD не измеряет эффективность лечения.</p><button id="swap">${useAF?'Сравнить две структуры PDB':'Сравнить с AlphaFold'}</button>`
  $('swap').onclick=()=>{experimental=!experimental;layer='Наложение';structure()}
 }else $('fitInfo').innerHTML='<p>Для этого белка в сборке нет экспериментальной пары. Доступен просмотр полной модели AlphaFold.</p>'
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
 $('findGene').value=''
 filterGenes(mod)
 $('pickGene').value=gene
 $('gene').textContent=key
 $('protein').textContent=(names[key]||genes[key].name)+(key==='SOD1'?' · контроль для сравнения':'')+' · Homo sapiens'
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
function filterGenes(mod){
 const term=$('findGene').value.trim().toLowerCase()
 const list=term?Object.keys(genes).filter(k=>[k,names[k],genes[k].uid,genes[k].name].join(' ').toLowerCase().includes(term)):modules[mod]
 const pick=$('pickGene')
 pick.replaceChildren(...list.map(k=>new Option(k+' · '+genes[k].uid,k)))
 if(term)pick.prepend(new Option(list.length?'Выбрать · '+list.length:'Нет совпадений','',true,true))
 pick.onchange=()=>{if(pick.value)choose(pick.value)}
 $('findGene').oninput=()=>filterGenes(mod)
 $('findGene').onkeydown=e=>{if(e.key==='Enter'&&list.length)choose(list[0])}
}
$('geneSearch').onclick=()=>lookup(gene,'depression')
$('hypothesis').onclick=()=>generate(gene,$('probe').value)
const [panel,studies]=await Promise.all(['comparison','evidence'].map(async key=>(await fetch('./'+key+'.json')).json()))
const pages={compare:'Воспаление, энергетика и ответ на лечение',atlas:'Атлас белков',therapy:'Антидепрессанты и лечение',sources:'Источники и методы',drugs:'Каталог антидепрессантов',papers:'Открытые публикации',memory:'Научная память',cohorts:'Тревога и депрессивные симптомы'}
function page(id,focus='all'){
 section=id
 history.replaceState(null,"","#"+id)
 for(const k of Object.keys(pages))$(k).classList.toggle('active',id===k)
 $('workspace').hidden=id!=='atlas'
 $('other').hidden=id==='atlas'
 $('title').textContent=pages[id]
 $('kicker').textContent={compare:'A2 × A8 × A12　/　Сравнительный анализ',atlas:'A2 + A8　/　100 белков человека',therapy:'A12　/　PharmaMind',sources:'NeuroEnergy　/　Методика',drugs:'A12　/　36 действующих веществ',cohorts:'PANDA　/　DASS-42',papers:'PubMed　/　Europe PMC',memory:'Локальный журнал'}[id]
 if(id==='atlas')choose(gene)
 if(id==='drugs')catalog()
 if(id==='cohorts')anxiety()
 if(id==='compare')compare($('other'),panel,studies,openGene,focus)
 if(id==='papers')research()
 if(id==='memory')journal()
 if(id==='therapy'){therapy();venPanel()}
 if(id==='sources')$('other').innerHTML=`<article>
 <h2>От образца крови до белка</h2>
 <p>В BrainFold 60 белков, в MitoLife 40, включая SOD1 для сравнения. Для поиска по обоим модулям введите символ гена или номер UniProt. Встроены 100 моделей и 160 зондов экспрессии. Экспериментальные пары есть только у SLC6A4 и SOD2.</p>
 <p>${geo} · ${link('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558','GPL10558')}. Для каждого зонда рассчитана разность нормализованных сигналов между неделями 8 и 0 для одного участника, затем среднее и выборочное SD внутри групп. ATP5A1 обозначен современным символом ATP5F1A. Изменение сигнала не доказывает изменение митохондриального дыхания.</p>
 <h3>Структуры и уверенность</h3>
 <p>${af(genes[gene])} · Google DeepMind и EMBL-EBI, CC BY 4.0. Средний pLDDT относится к предсказанию, а не к экспериментальным координатам. ${['5I71','5I6X','1N0J','1MSD'].map(pdb).join(' · ')} · wwPDB, CC0. Метод Хорна минимизирует сумму квадратов расстояний между общими атомами Cα. Пропуски и несовпадающие аминокислоты исключаются.</p>
 <h3>Почему выводы о митохондриях предварительные</h3>
 <p>В ${pub('26126180','одной работе')} сообщалось о снижении дыхания клеток крови при депрессии. В ${pub('33383159','другой выборке')} различия не обнаружены. Эти исследования не измеряли функцию нейронов напрямую.</p>
 <h3>Клинические данные</h3><p>${trial} — актуальные групповые показатели из ClinicalTrials.gov. ${pub('18172020','STAR*D')} — открытая публикация. Нет связки участников между исследованиями, медицинских карт и закрытых архивов.</p>
 <h3>Венлафаксин, сертралин и симптомы тревоги</h3>
 <p>${link(venURL,'GSE132312')} · в нормализованной таблице сопоставлены 36 столбцов по номерам SAMPLE. Два столбца без меток исключены. ${pub(31543474,'PANDA')} — групповые баллы шкал. ${link('https://openpsychometrics.org/_rawdata/','DASS-42')} — независимая онлайн-выборка. ${link('https://atcddd.fhi.no/atc_ddd_index/?code=N06A','АТХ')} — коды веществ.</p>
 <h3>Поиск и научная память</h3><p>Фильтры по гену, препарату и теме передаются в Europe PMC. Поиск ограничен открытыми работами с PMID. Заметки остаются в браузере. Гипотезы формируются по знаку разности в выбранной группе без проверки значимости. Они требуют независимого воспроизведения.</p></article>`
}
for(const id of Object.keys(pages))$(id).onclick=()=>page(id)

const escapeHTML=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')
const drugInfo={
 venlafaxine:'Венлафаксин влияет на обратный захват серотонина и норадреналина. Его изучали при депрессии и тревожных расстройствах. В публикациях XR и ER обозначают пролонгированное высвобождение. Десвенлафаксин имеет собственный код АТХ.',
 sertraline:'Сертралин подавляет обратный захват серотонина. Изучался при депрессии и тревожных расстройствах. В исследовании PANDA динамику тревоги и депрессивных симптомов оценивали раздельно.',
 escitalopram:'Эсциталопрам подавляет обратный захват серотонина. Его применяют при депрессии и генерализованном тревожном расстройстве. Структура 5I71 показывает его комплекс с переносчиком серотонина.',
 duloxetine:'В GEO доступны парные образцы крови до лечения и через восемь недель. Данные об экспрессии и ответе на дулоксетин представлены в атласе.'
}
const classes={N06AB:'СИОЗС',N06AA:'Неселективные ингибиторы обратного захвата моноаминов',N06AF:'Неселективные ингибиторы МАО',N06AG:'Ингибиторы МАО-А',N06AX:'Другие антидепрессанты по АТХ'}
const snri=['venlafaxine','desvenlafaxine','duloxetine','milnacipran','levomilnacipran']
const drugClass=en=>snri.includes(en)?'СИОЗСН':classes[drugs[en].atc.slice(0,5)]
const venURL='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132312'
const velURL='https://egispro.ru/medications/velaksin/instructions/velaksin_75_mg_28_sht/'
let currentDrug='venlafaxine'
function catalog(){
 $('other').innerHTML=`<div class="catalog"><article><input id="drugFind" type="search" placeholder="Велаксин, СИОЗС, код АТХ…" aria-label="Поиск препарата"><div class="menu" id="drugList"></div></article><article id="card"></article></div>`
 function draw(){
  const term=$('drugFind').value.trim().toLowerCase()
  const keys=Object.keys(drugs).filter(k=>[k,drugs[k].ru,drugs[k].atc,...drugs[k].brands,drugClass(k)].join(' ').toLowerCase().includes(term))
  const list=$('drugList')
  if(!keys.length){list.textContent='Нет совпадений';$('card').textContent='Попробуйте название действующего вещества.';return}
  if(!keys.includes(currentDrug))currentDrug=keys[0]
  list.innerHTML=keys.map(k=>`<button data-drug="${k}" class="${k===currentDrug?'active':''}">${drugs[k].ru}<small>${k} · ${drugs[k].atc}</small></button>`).join('')
  for(const b of list.children)b.onclick=()=>{currentDrug=b.dataset.drug;draw()}
  const k=currentDrug,{ru,brands,atc}=drugs[k]
  const related=snri.includes(k)?['SLC6A4','SLC6A2']:atc.startsWith('N06AB')?['SLC6A4']:[]
  $('card').innerHTML=`<div class="flex"><b class="kicker">${drugClass(k)}</b>${link('https://atcddd.fhi.no/atc_ddd_index/?code='+atc,atc)}</div>
  <h2>${ru}</h2><p>${k} ${brands.length?' · '+brands.join(' · '):''}</p>
  <p>${drugInfo[k]||'Группа по АТХ — '+classes[atc.slice(0,5)]+'. Подробности об отдельных формах и исследованиях доступны в источниках ниже.'}</p>
  ${k==='venlafaxine'?`<div class="note"><b>Депрессия с тревогой</b><p>${pub(30870236,'Анализ восьми испытаний')} включал 1 573 участника. Связь эффекта лечения с исходной тревогой обнаружили только по суммарному баллу MADRS. Анализ подгрупп был проведён после завершения испытаний.</p>
  <p>В ${pub(21731835,'открытом сравнении с СИОЗС')} через шесть месяцев частота ремиссии составила 35,5% и 32,0%. Различие не достигло статистической значимости (p = 0,195). Исследование завершили 51% участников.</p></div>
  <button id="venGo">Открыть данные по 20 генам →</button>`:''}
  ${['escitalopram','venlafaxine'].includes(k)?'<p>'+pub(18050245,'Венлафаксин XR, эсциталопрам и плацебо при генерализованной тревоге')+'</p>':''}
  ${k==='sertraline'?'<button id="pandaGo">PANDA · тревога и депрессия →</button>':''}
  <div class="actions"><button class="active" id="drugSearch">Искать в PubMed</button>${related.map(g=>'<button data-gene="'+g+'">'+g+' →</button>').join('')}</div>
  <h3>Справочные источники</h3>
  <p>${k==='venlafaxine'?link(velURL,'Инструкция Велаксина')+' · ':''}${drugInfo[k]?link('https://www.nhs.uk/medicines/'+k+'/','NHS')+' · ':''}
  ${link('https://dailymed.nlm.nih.gov/dailymed/search.cfm?query='+k,'Поиск в DailyMed')} · ${link('https://clinicaltrials.gov/search?intr='+k,'Клинические испытания')}</p>
  <small>Состав каталога не отражает регистрацию в конкретной стране. Названия служат для поиска. Лекарственные формы и показания уточняйте по местной инструкции.</small>`
  if(['venlafaxine','sertraline','escitalopram'].includes(k)){
   const button=document.createElement('button')
   button.textContent='Воспаление и энергетика →'
   button.onclick=()=>{page('compare',k.slice(0,3));scrollTo(0,0)}
   $('drugSearch').parentNode.append(button)
  }
  $('drugSearch').onclick=()=>lookup(k,'anxiety')
  if($('venGo'))$('venGo').onclick=()=>{page('therapy');scrollTo(0,0)}
  if($('pandaGo'))$('pandaGo').onclick=()=>{page('cohorts');scrollTo(0,0)}
  for(const b of $('card').querySelectorAll('[data-gene]'))b.onclick=()=>openGene(b.dataset.gene)
 }
 $('drugFind').oninput=draw
 draw()
}
function venPanel(){
 const block=document.createElement('article')
 $('other').prepend(block)
 block.innerHTML=`<div class="flex"><b class="kicker">Венлафаксин · моноциты</b>${link(venURL,'GSE132312')}</div>
 <h2>Исходные измерения и последующий ответ</h2>
 <p>Измерение выполнено однократно до терапии. GEO указывает 6 недель, ${pub(31354538,'публикация')} описывает курс в 7 недель. Группы пациентов разделены по последующему ответу. Здоровые участники служат контролем и не получали плацебо в рамках этого сравнения.</p>
 <div class="flex"><select aria-label="Маркер моноцитов" id="marker">${Object.keys(sets.ven).map(k=>'<option>'+k+'</option>').join('')}</select><div id="markerActions"></div></div>
 <div id="median"></div><small>Медиана нормализованного сигнала qPCR по таблице авторов (2⁻ΔCt, ABL1). Для каждого маркера указано число доступных измерений. Небольшие группы не позволяют судить об эффективности или предсказывать ответ.</small>`
 const select=$('marker')
 select.value='IL6'
 select.onchange=()=>{
  const k=select.value
  $('median').innerHTML='<table><tr><th>Группа</th><th>n</th><th>Медиана</th></tr>'+['yes','no','control'].map((g,i)=>{
    const [n,m]=sets.ven[k][g]
    return `<tr><td>${['Ответ','Без ответа','Здоровые участники'][i]}</td><td>${n}</td><td>${n?fmt(m,6):'—'}</td></tr>`
  }).join('')+'</table>'
  buttons('markerActions',[...(genes[k]?['В атлас']:[]),'Сформировать гипотезу'],'',key=>key==='В атлас'?openGene(k):generate(k,null))
 }
 select.onchange()
}
function anxiety(){
 const {total,bins}=sets.dass
 const ranges=['0–9','10–19','20–29','30–39','40–42']
 const max=Math.max(...bins.flat())
 $('other').innerHTML=`<article><div class="flex"><b class="kicker">Сертралин · PANDA</b>${pub(31543474,'Публикация')}</div>
 <h2>Два исхода на шестой неделе</h2><p>Средние баллы в исследовании первичной помощи. В последнем столбце приведено скорректированное отношение с 95% доверительным интервалом.</p>
 <table><tr><th>Шкала</th><th>Сертралин</th><th>Плацебо</th><th>Отношение</th></tr>
 <tr><td>PHQ-9</td><td>7,98</td><td>8,76</td><td>0,95 (0,85–1,07)</td></tr>
 <tr><td>GAD-7</td><td>5,55</td><td>6,96</td><td>0,79 (0,70–0,89)</td></tr></table>
 <p>Для депрессивных симптомов (PHQ-9, первичный исход) интервал включает 1. Для тревоги (GAD-7, вторичный исход) средний балл ниже в группе сертралина. ${link('https://discovery.ucl.ac.uk/id/eprint/10082721/1/Gemma_PANDA_RCT_2019.pdf','Полный текст')}</p></article>
 <article><div class="flex"><b class="kicker">DASS-42 · 2017–2019</b>${link('https://openpsychometrics.org/_rawdata/','OpenPsychometrics')}</div><h2>Сочетание симптомов в онлайн-опросе</h2>
 <p>${total.toLocaleString('ru')} анкет. Строки показывают баллы депрессивных симптомов, столбцы — тревоги. Чем насыщеннее цвет, тем больше анкет в ячейке.</p>
 <table><tr><th>Депр. ↓</th>${ranges.map(r=>'<th>'+r+'</th>').join('')}</tr>${bins.map((row,i)=>'<tr><td>'+ranges[i]+'</td>'+row.map(v=>`<td class="heat" style="background:rgba(23,170,144,${.04+.62*Math.sqrt(v/max)})">${v}</td>`).join('')+'</tr>').join('')}</table>
 <small>По 14 вопросов на шкалу, ответы переведены из 1–4 в 0–3. Интервалы выбраны для визуализации. Это самоотчёты добровольцев без клинической диагностики. Связи с данными GEO или лечением нет.</small></article>
 <article><h2>Поиск дополнительных выборок</h2><p>Поиск публикаций с отдельными шкалами тревоги и приложениями или данными. Доступность индивидуальных измерений требует проверки в каждой статье.</p><button id="extra">Искать выборки в PubMed →</button></article>`
 $('extra').onclick=()=>lookup('all','scales')
}
const topics={anxiety:'Тревога и депрессия',depression:'Депрессия',mito:'Митохондрии и депрессия',scales:'Шкалы тревоги · материалы к статьям'}
let term='venlafaxine',topic='anxiety'
function lookup(k,t){term=k;topic=t;page('papers');scrollTo(0,0)}
function readLocal(key){
 try{return JSON.parse(localStorage.getItem('neuro2:'+key)||'null')}catch{return null}
}
function writeLocal(key,value){
 try{localStorage.setItem('neuro2:'+key,JSON.stringify(value));return true}catch{return false}
}
let entries=readLocal('journal')||[]
function save(record){
 if(entries.some(e=>e.key===record.key))return 'Уже в памяти'
 const next=[{...record,stamp:new Date().toISOString(),events:[]},...entries]
 if(!writeLocal('journal',next))return 'Нет доступа к хранилищу'
 entries=next
 return 'Сохранено'
}
function generate(k,probe){
 const d=probe?genes[k].probes[probe]:sets.ven[k]
 const item=hypothesis(k,probe,probe?{yes:d.DLX1,no:d.DLX0}:d)
 const status=save(item)
 if(status.startsWith('Нет')){alert(status);return}
 page('memory')
 document.getElementById('entry'+entries.findIndex(x=>x.key===item.key)).scrollIntoView()
}
function research(){
 const options=(obj,label)=>Object.keys(obj).map(k=>`<option value="${k}">${label(k)}</option>`).join('')
 $('other').innerHTML=`<article><div class="flex"><select aria-label="Препарат или ген" id="term">
 <option value="all">Все препараты и гены</option><optgroup label="Препараты">${options(drugs,k=>drugs[k].ru)}</optgroup>
 <optgroup label="Гены">${options(genes,k=>k)}</optgroup></select>
 <select aria-label="Тема" id="topic">${options(topics,k=>topics[k])}</select><button id="run" class="active">Обновить</button></div>
 <p>До 12 открытых статей с PMID через Europe PMC. Упоминание в аннотации не подтверждает связь. Проверяйте дизайн, вид организма и доступность исходных данных.</p>
 <div id="state" role="status"></div><div id="results"></div></article>`
 const result=$('results'),state=$('state'),a=$('term'),b=$('topic')
 a.value=term;b.value=topic
 let serial=0
 function display(data,origin){
  result.innerHTML=''
  if(!data)return
  const stamp=new Date(data.stamp).toLocaleString('ru')
  result.innerHTML=`<p>${origin} · ${stamp} · найдено ${Number(data.count)} · показано ${data.papers.length}</p>
   <details><summary>Запрос Europe PMC</summary><p>${escapeHTML(data.query)}</p></details>`
  for(const p of data.papers){
   const row=document.createElement('div')
   row.className='record'
   row.innerHTML=`<b>${escapeHTML(p.title)}</b><p>${escapeHTML(p.journal)} · ${escapeHTML(p.year)} · ${pub(encodeURIComponent(p.id),'PMID '+escapeHTML(p.id))}</p><button>Сохранить статью</button>`
   const btn=row.querySelector('button')
   btn.onclick=()=>btn.textContent=save({type:'paper',key:'pmid:'+p.id,title:p.title,id:p.id,body:p.journal+' · '+p.year+' · '+data.query})
   result.append(row)
  }
 }
 async function run(){
  term=a.value;topic=b.value
  const token=++serial,key='search:'+term+':'+topic
  const cached=readLocal(key)||snapshots.find(d=>d.term===term&&d.topic===topic)
  display(cached,'Сохранённая выдача')
  state.textContent='Обновляем из Europe PMC…'
  try{
   const response=await fetch('/api/papers/'+term+'/'+topic)
   if(!response.ok)throw Error()
   const data=await response.json()
   if(serial!==token)return
   state.textContent=writeLocal(key,data)?'':'Выдача не сохранена на устройстве.'
   display(data,'Получено из Europe PMC')
  }catch{
   if(token===serial)state.textContent='Нет ответа от базы. '+(cached?'Показана предыдущая выдача.':'Повторите поиск позже.')
  }
 }
 a.onchange=b.onchange=$('run').onclick=run
 run()
}
function journal(){
 $('other').innerHTML=`<article><div class="flex"><h2>Статьи и гипотезы · ${entries.length}</h2><button id="export">Экспорт JSON</button></div>
 <p>Журнал хранится в этом браузере. Добавьте статью из PubMed или сформируйте гипотезу из таблицы экспрессии. Сохранённые гипотезы — проверяемые предположения по одному набору данных.</p>
 <button id="read">Открыть PubMed</button><button id="venHyp">Гипотеза по IL6 и венлафаксину</button>
 <div id="records"></div></article>`
 $('read').onclick=()=>page('papers')
 $('venHyp').onclick=()=>generate('IL6',null)
 $('export').onclick=()=>{
  const a=document.createElement('a')
  a.href=URL.createObjectURL(new Blob([JSON.stringify(entries,null,2)],{type:'application/json'}))
  a.download='neuroenergy-journal.json';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)
 }
 entries.forEach((e,i)=>{
  const row=document.createElement('div')
  row.className='record';row.id='entry'+i
  const ref=e.type==='paper'?pub(encodeURIComponent(e.id),'PubMed'):link('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+encodeURIComponent(e.source),escapeHTML(e.source))
  row.innerHTML=`<small>${new Date(e.stamp).toLocaleString('ru')} · ${ref}</small><h3>${escapeHTML(e.title)}</h3><p>${escapeHTML(e.body)}</p>
  ${e.test?'<p>'+escapeHTML(e.test)+'</p>':''}
  <div class="history"></div>
  <textarea maxlength="3000" aria-label="Заметка" placeholder="Наблюдение и ссылка на источник"></textarea>
  <select aria-label="Оценка"><option>Заметка</option><option>В поддержку</option><option>Против</option><option>Неопределённо</option></select><button>Записать</button><small role="status"></small>`
  function history(){
   row.querySelector('.history').innerHTML=e.events.map(x=>`<p class="note">${new Date(x.stamp).toLocaleString('ru')} · ${escapeHTML(x.label)} · ${escapeHTML(x.note)}</p>`).join('')
  }
  history()
  row.querySelector('button').onclick=()=>{
   const box=row.querySelector('textarea'),status=row.querySelector('[role=status]')
   if(!box.value.trim()){status.textContent='Введите заметку';return}
   e.events.push({stamp:new Date().toISOString(),label:row.querySelector('select').value,note:box.value.trim()})
   if(!writeLocal('journal',entries)){e.events.pop();status.textContent='Не сохранено';return}
   box.value='';history();status.textContent='Сохранено'
  }
  $('records').append(row)
 })
}
page(Object.hasOwn(pages,location.hash.slice(1))?location.hash.slice(1):section)
window.addEventListener('hashchange',()=>{const id=location.hash.slice(1);if(Object.hasOwn(pages,id))page(id)})
