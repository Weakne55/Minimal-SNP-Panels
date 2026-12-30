"""Small offline view of the locked outer procedures."""
import json,os
from pathlib import Path
import pandas as pd
import grid

def render(out):
    data={}
    for sp in grid.SPECIES:
        f=pd.read_csv(out/f'{sp}_outer_summary.tsv',sep='\t')
        data[sp]=json.loads(f.set_index('target').to_json(orient='index'))
    page="""<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Внешняя проверка · R3.4</title>
<style>body{margin:auto;max-width:1370px;padding:20px;background:#eef3f6;color:#123048;font:15px/1.5 system-ui}h1{margin:0}h2{font-size:20px}section{border:1px solid #d6e0e5;border-radius:12px;background:white;padding:18px;margin:12px 0;overflow:auto}select{font:inherit;padding:8px;border-radius:6px;border:1px solid #98acae}table{border-collapse:collapse;font-variant-numeric:tabular-nums;width:100%;white-space:nowrap}td,th{padding:7px;text-align:right;border-bottom:1px solid #dbe8eb}td:first-child,th:first-child{text-align:left}th{background:#e2eeef}td:nth-child(2){font-weight:700;color:#01645b}.tag{color:#087469;font-weight:700;letter-spacing:1.6px}</style>
<div class="tag">SNP · R3.4　/　ВНЕШНЯЯ CV</div><h1>Проверка на отложенных животных</h1>
<p>Для каждого внешнего разбиения конфигурации выбраны по трём внутренним фолдам. В каждом повторе одна особь даёт один тестовый прогноз для каждой процедуры. В таблицах показаны средние по пяти полным повторам. Пропуски означают неполное покрытие.</p>
<select id="sp"><option value="polar_bear">Белый медведь</option><option value="beluga">Белуха</option></select>
<section><h2>Выбор по внутренней CV</h2><p>BEST максимизирует BA. Для пороговых панелей берётся минимальный подходящий размер. Достижение порога внутри обучения не гарантирует его на внешней проверке.</p><div id="top"></div></section>
<section><h2>Классификаторы и фильтрация LD</h2><p>Ранжирование и размер выбраны внутри обучения. В первом столбце BA режим LD также выбирается по внутренней CV. В двух последних столбцах режим фиксирован.</p><div id="comp"></div></section>
<section><h2>Качество при фиксированном размере панели</h2><p>Для каждого размера и классификатора внутри обучения выбираются ранжирование и LD. Нажмите на название модели в легенде, чтобы скрыть её линию. Двойной щелчок оставляет одну модель.</p><div id="plot"></div></section>
<p>SD описывает разброс между повторами. Повторы зависимы. Кривые и сравнения отдельных моделей являются исследовательскими. Выбор лучшей внешней точки и отчёт о ней на тех же данных завышают ожидаемое качество. Если метки популяций получены по геному всей когорты, проверяется воспроизведение этих меток.</p>
<script>/*PLOT*/</script><script>
const data=/*DATA*/,models=/*MODELS*/,sizes=/*SIZES*/,el=id=>document.getElementById(id),pct=x=>x==null?'—':(x*100).toFixed(2).replace('.',',');
function table(id,head,rows){el(id).innerHTML='<table><tr>'+head.map(h=>'<th>'+h+'</th>').join('')+'</tr>'+rows.map(r=>'<tr>'+r.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</table>'}
function render(){
 let d=data[el('sp').value],row=(k,l)=>{let r=d[k];return [l,pct(r.BA),pct(r.BA_sd),pct(r.accuracy),pct(r.min_recall),r.n_complete+'/5']};
 let h=['Выбор','BA, %','SD, п.п.','Accuracy, %','Min recall, %','Повторы'];
 table('top',h,['BEST','BEST__none','BEST__global05','P80','P90','P95','P99'].map(k=>row(k,k)));
 table('comp',['Модель',...h.slice(1),'BA без LD, %','BA при r² ≤ 0,5, %'],models.map(c=>[...row('MODEL__'+c,c),...['none','global05'].map(m=>pct(d['LD__'+m+'__'+c].BA))]));
 Plotly.react('plot',models.map((c,i)=>({x:sizes,y:sizes.map(z=>{let v=d['SIZE__'+z+'__'+c].BA;return v==null?null:v*100}),name:c,mode:'lines+markers',connectgaps:false,line:{dash:i>=10?'dot':'solid'},hovertemplate:c+' · %{x} SNP · %{y:.2f}%<extra></extra>'})),{height:530,xaxis:{type:'log',tickvals:[1,2,5,10,20,50,100,200,500,1000],title:{text:'Количество SNP'}},yaxis:{range:[0,100],title:{text:'Balanced accuracy, %'}},legend:{orientation:'h',y:-.23},margin:{t:10,l:63,r:25,b:95}},{responsive:true,displaylogo:false});
}
el('sp').onchange=render;render();
</script></html>"""
    page=page.replace('/*DATA*/',json.dumps(data)).replace('/*MODELS*/',json.dumps(grid.CLASSES)).replace('/*SIZES*/',json.dumps(grid.SIZES)).replace('/*PLOT*/',Path(__file__).with_name('plotly.min.js').read_text())
    tmp=out/'outer.html.tmp';tmp.write_text(page,encoding='utf-8');os.replace(tmp,out/'outer.html')
