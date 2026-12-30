const fmt=(n,d=3)=>n.toFixed(d).replace('.',',').replace('-','−')
const names={ven:'Венлафаксин',ser:'Сертралин'}
const access={ven:'GSE132312',ser:'GSE132314'}
const ref=(id,title)=>`<a href="${id.startsWith('GSE')?'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+id:id.startsWith('PMC')?'https://pmc.ncbi.nlm.nih.gov/articles/'+id+'/':'https://pubmed.ncbi.nlm.nih.gov/'+id+'/'}" target="_blank" rel="noreferrer">${title||id} ↗</a>`

// Published table 2, PMC8599473. Values refer to all four SSRIs together.
export const respiration=[
 ['Комплекс I',6.8,5,.01,1],['Комплекс II',79,69.3,.27,.46],
 ['Комплекс IV',10.1,9.9,.76,.07],['Цитратсинтаза',50.1,38.2,.02,1.05],
 ['Копийность мтДНК',464.6,416.1,.02,.89],['Индекс MHI',99.2,95.4,.42,.31]
]
export function csv(panel){
 const rows=[['geo','gene','response_n','no_response_n','response_median','no_response_median','cliff_delta','exact_p','bh_q','loo_min','loo_max']]
 for(const [gene,pair] of Object.entries(panel)){
  for(const [k,r] of Object.entries(pair))rows.push([access[k],gene,...r.n,...r.medians,r.delta,r.p,r.q,...r.loo])
 }
 return rows.map(row=>row.join(',')).join('\r\n')+'\r\n'
}
const meter=v=>`<span class="effect"><i style="left:${50+Math.min(0,v)*50}%;width:${Math.abs(v)*50}%"></i></span>`
function stats(pair){
 return Object.entries(pair).map(([k,r])=>`<tr><td>${names[k]} (${r.n.join("/")})</td>
 <td>${fmt(r.medians[0],5)} / ${fmt(r.medians[1],5)}</td><td>${fmt(r.delta)}</td><td>${fmt(r.p,4)}</td><td>${fmt(r.q,4)}</td>
 <td>${fmt(r.loo[0])} … ${fmt(r.loo[1])}</td></tr>`).join('')
}

export function compare(root,panel,studies,openGene,initial='all'){
 const keys=Object.keys(panel)
 const tests=Object.values(panel).flatMap(Object.values)
 const same=keys.filter(g=>panel[g].ven.delta*panel[g].ser.delta>0).length
 root.innerHTML=`<article class="intro"><b class="kicker">Главный результат</b>
 <h2>По этим данным нельзя выбрать препарат по уровню воспаления</h2>
 <p>В двух выборках моноцитов из ${tests.length} сравнений после поправки значимы ${tests.filter(x=>x.q<.05).length}. Прямые измерения ферментов дыхательной цепи опубликованы для нескольких СИОЗС вместе. Среди найденных открытых данных нет общей выборки для трёх препаратов, где у одних и тех же людей одновременно оценивали воспаление в ЦНС, функцию митохондрий и клинический ответ.</p>
 <div class="actions"><button data-block="clinical">Исследования</button><button data-block="genePanel">20 генов GEO</button><button data-block="mitochondria">Дыхательная цепь</button></div></article>
 <article id="clinical"><div class="flex"><h2>Что измеряли у пациентов</h2><select id="focusDrug" aria-label="Выбор препарата"><option value="all">Все три препарата</option>${studies.map(s=>'<option value="'+s.drug+'">'+s.title+'</option>').join('')}</select></div>
 <p>Опубликованные групповые данные. Маркеры крови характеризуют периферическое воспаление. Ремиссия, ответ и изменение баллов шкалы — разные исходы. Срок и состав выборки также различаются.</p>
 <div id="clinicalRows"></div></article>
 <article id="genePanel"><div class="flex"><b class="kicker">Повторный анализ · GEO</b><button id="saveCSV">Скачать 40 сравнений CSV</button></div>
 <h2>Экспрессия в моноцитах до терапии</h2>
 <p>Сравниваем тех, у кого HAM-D снизилась хотя бы на 50%, с остальными внутри каждой выборки. Венлафаксин — 5 и 9 человек, сертралин с плацебо — 13 и 6. У двух участников без ответа на венлафаксин отсутствует измерение CCL7. Здоровые участники исключены. Разные центры и схемы лечения не позволяют оценить разницу эффективности препаратов.</p>
 <div class="note">Положительная δ означает, что у ответивших исходный сигнал чаще выше, отрицательная — чаще ниже. Направление совпало у ${same} из ${keys.length} генов. Это описательный результат. Нажмите на ген для подробностей.</div>
 <div class="flex actions"><select id="whichGene" aria-label="Ген для сравнения">${keys.map(g=>'<option>'+g+'</option>').join('')}</select>
 <button id="toAtlas">Открыть белок в атласе</button></div>
 <div id="pairDetails"></div>
 <small>Размеры групп и медианы 2⁻ΔCt показаны в порядке «ответ / без ответа». Последний столбец — диапазон δ при поочерёдном исключении одного человека, не доверительный интервал.</small>
 <div class="plotgrid"><strong>Ген</strong><strong>Венлафаксин</strong><strong>Сертралин</strong></div>
 <div id="plotRows"></div>
 <p>Шкала от −1 до +1. Центральная линия соответствует нулю. Величина δ показывает направление и размер различия рангов, а не его статистическую значимость.</p>
 <details><summary>Метод, ограничения и расхождения в источниках</summary>
 <p>${ref(access.ven)} и ${ref(access.ser)} · лист нормализованных сигналов qPCR, привязка по SAMPLE. Исключены два столбца венлафаксина без меток. Для него GEO указывает 6 недель, а ${ref('PMC6630191','статья')} описывает 7-недельный курс. Использованы метки GEO без пересчёта даты ответа. Для сертралина срок 6 недель. Группа сертралина с целекоксибом исключена из-за совместного лечения и расхождения меток (16 ответов в GEO, 13 в статье).</p>
 <p>δ Клиффа — доля пар с более высоким сигналом у ответившего минус доля пар с более низким. Для двустороннего p перебраны все разбиения при фиксированных размерах групп. q рассчитаны по Бенджамини и Хохбергу для 40 тестов. Без поправки на возраст, пол, тяжесть и другие ковариаты. Малые группы дают низкую точность. Для эсциталопрама опубликованы корреляции GENDEP, поэтому третьего ряда δ нет.</p></details></article>
 <article id="mitochondria"><b class="kicker">Ферменты и маркеры митохондрий · 8 недель</b><h2>Что показала общая выборка СИОЗС</h2>
 <p>Из 33 участников 12 получали сертралин, 11 — эсциталопрам, 6 — флуоксетин и 4 — циталопрам. Венлафаксин не изучался. Исходные измерения выполнены в мононуклеарах крови. Ответ — снижение HDRS-25 более чем на 50%.</p>
 <div class="scrollTable"><table><tr><th>Показатель</th><th>Ответ</th><th>Без ответа</th><th>d Коэна</th><th>p</th></tr>
 ${respiration.map(([name,a,b,p,d])=>`<tr><td>${name}</td><td>${fmt(a,1)}</td><td>${fmt(b,1)}</td><td>${fmt(d,2)}</td><td>${fmt(p,2)}</td></tr>`).join('')}</table></div>
 <p>Показаны исходные средние в единицах авторов и опубликованные статистики из ${ref('PMC8599473','таблицы 2')}. В группах 11 и 22 человека, для ряда ферментов есть пропуски. Сравнивайте значения только внутри строки. Тесты авторов проводились на логарифмах, без поправки на множественные проверки.</p>
 <div class="note">У ответивших исходная активность комплекса I была выше. Для сводного индекса MHI убедительного различия нет. Раздельных оценок по препаратам нет. Эти результаты не устанавливают, что воспаление меняет ответ через митохондрии.</div></article>`
 const $=id=>root.querySelector('#'+id)
 for(const b of root.querySelectorAll('[data-block]'))b.onclick=()=>$(b.dataset.block).scrollIntoView()
 const focus=$('focusDrug')
 focus.value=initial
 focus.onchange=()=>{
  $('clinicalRows').innerHTML=studies.filter(s=>focus.value==='all'||s.drug===focus.value).map(s=>`
   <div class="record"><h3>${s.title} · ${ref(s.source,s.study)}</h3><small>${s.sample}</small>
   <div class="pairGrid"><div><b>Воспаление</b><p>${s.inflammation}</p>
   <p>${s.extra} ${ref(s.extraSource,'Источник')} ${s.extraPrimary?ref(s.extraPrimary,'Резюме'):''}</p></div>
   <div><b>Косвенные показатели обмена</b><p>${s.energy} ${ref(s.energySource,'Источник')}</p></div></div></div>`).join('')
 }
 focus.onchange()
 const pick=$('whichGene')
 const rows=$('plotRows')
 rows.innerHTML=keys.map(g=>`<button class="plotgrid" data-key="${g}"><b>${g}</b>${['ven','ser'].map(k=>{
  const d=panel[g][k].delta
  return `<span>${meter(d)}${fmt(d,2)}</span>`
 }).join('')}</button>`).join('')
 function change(){
  const g=pick.value
  for(const b of rows.children)b.setAttribute('aria-pressed',String(b.dataset.key===g))
  $('pairDetails').innerHTML=`<div class="scrollTable"><table><tr><th>${g}</th><th>Медианы</th><th>δ</th><th>p</th><th>q</th><th>δ без одного</th></tr>${stats(panel[g])}</table></div>`+
    (g==='IL1B'?'<p>В GENDEP для эсциталопрама r = −0,54 по снижению MADRS. У венлафаксина δ меняет знак при исключении одного участника. Эти оценки используют разные популяции клеток крови, шкалы и методы.</p>':'')
  $('toAtlas').hidden=!['IL1B','IL6'].includes(g)
  $('toAtlas').onclick=()=>openGene(g)
 }
 pick.onchange=change
 for(const b of rows.children)b.onclick=()=>{pick.value=b.dataset.key;change();pick.scrollIntoView({block:'center'})}
 pick.value='IL1B';change()
 $('saveCSV').onclick=()=>{
  const a=document.createElement('a')
  a.href=URL.createObjectURL(new Blob([csv(panel)],{type:'text/csv;charset=utf-8'}))
  a.download='neuroenergy-geo-contrasts.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)
 }
}
