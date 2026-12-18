"""Check rendered SVG axes, file provenance and donor-level display domains."""
from pathlib import Path
import csv, hashlib, json, math, re
import xml.etree.ElementTree as ET

root=Path(__file__).resolve().parents[1]
def sha(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def rows(name):
    with (root/'source_data'/f'{name}.tsv').open(encoding='utf8') as h:
        return list(csv.DictReader(h,delimiter='\t'))
def num(r,f):return float(r[f])
def line(a):
    if a.tag.endswith('}line'):
        return tuple(float(a.get(k)) for k in ('x1','y1','x2','y2'))
    if a.tag.endswith('}polyline'):
        q=tuple(float(c) for c in re.split('[, ]+',a.get('points').strip()))
        if len(q)==4: return q
def oriented(ll):
    x,y,u,v=ll
    return (0,y,*sorted((x,u))) if abs(v-y)<.02 else (1,x,*sorted((y,v)))
def length(ll):return math.hypot(ll[0]-ll[2],ll[1]-ll[3])
res={}
for fig,expected in [('1',4),('2',8),('3',10),('4',8),('S1',2),('S2',5)]:
    doc=ET.parse(root/'figures'/f'Figure{fig}.svg')
    data=[(line(t),t.get("style","")) for t in doc.iter() if 'stroke: #354961' in t.get("style","")]
    axes=[(oriented(seg),float(re.search(r'stroke-width: ([\d.]+)',sty)[1])) for seg,sty in data if seg and 'linecap: square' in sty]
    assert len(axes)==expected,(fig,len(axes))
    ticks=[oriented(seg) for seg,sty in data if seg and 'linecap: butt' in sty and abs(length(seg)-2.49)<.05]
    same_axis=[]
    for (a,b,l,r),width in axes:
        coords=sorted(c for i,c,mx,mn in ticks if a!=i and min(abs(mx-b),abs(mn-b))<=.03 and l-.08<=c<=r+.08)
        assert len(coords)>=2 and abs(l-coords[0])<=.035 and abs(r-coords[-1])<=.035,(fig,a,b,l,r,coords)
        same_axis.append(dict(axis='y' if a else 'x',position_pt=b,first_pt=l,last_pt=r,ticks=len(coords),width_pt=width))
    res[fig]=same_axis
for f,groups in [('1',[3]),('2',[3,2,2]),('3',[2,3]),('4',[2,2,4]),('S2',[2,3])]:
    xx=[i['position_pt'] for i in res[f] if i['axis']=='x']
    for n in groups:
        assert len(xx)>=n and max(xx[:n])-min(xx[:n])<.035,(f,xx,n)
        xx=xx[n:]
report={'svg_axes':res,'axes_checked':sum(len(val) for val in res.values()),'tolerance_points':.035}
widths=[k['width_pt'] for seq in res.values() for k in seq]
assert max(widths)-min(widths)<.02,widths
report['stroke_width_in_svg_pt']=[min(widths),max(widths)]
limits={}
def check(k,vec,lo,hi):
    assert all(lo<=v<=hi for v in vec),(k,min(vec),max(vec))
    limits[k]=dict(display_ticks=[lo,hi],min=min(vec),max=max(vec),n=len(vec))
r=rows('F2g_recovery')
check('2g_rate',[100*num(i,k) for i in r for k in ('top1','top3')],45,90)
check('2g_paired_interval',[num(i,k) for i in r[1:] for k in ('lo95_pp','hi95_pp','lo953_pp','hi953_pp')],-5,30)
r=rows('F3_donors')
for k,lo,hi in [('combined',10,50),('omission',-5,30)]:
    check('3f_'+k,[100*(1-num(v,k)/num(v,k+'_base')) for v in r],lo,hi)
check('3i_components',[100*num(v,k)/num(v,'omission_base') for v in r for k in ('common','direction')],-5,30)
r=rows('F3_endpoints')
shown=[]
for p,n in [('ASMC22',22),('ASMC45_CV',45)]:
    for m in ['Zero','Fixed reference','Mean ridge','Channel closure','Scaled midpoint','PRIES']:
        grp=[v for v in r if v['panel']==p and v['method']==m]
        assert len(grp)==len(set(t['unit'] for t in grp))==n
        shown.append(1000*sum(num(v,'omit_mean') for v in grp)/n)
check('3g_summary',shown,20,50)
r=rows('F3_swap')
assert len(r)==len(set(t['unit'] for t in r))==22
check('3h_paired',[1000*num(v,k) for v in r for k in ['correct','reversed']],15,120)
r=rows('F4_panels')
check('4a_bars',[num(v,k) for v in r if v['panel'] in ('GSE232168','GSE315599','GSE77814','GSE69639','GSE255828','GSE168710') for k in ['gainA','gainB','gain']],-20,50)
check('4b',[num(v,'omit_mean') for v in rows('F4_units') if v['panel']=='GSE168710'],.1,5)
check('4d',[num(v,'gain') for v in rows('F4_pbmc')],0,45)
check('4e',[num(v,'rank_gain') for v in rows('F4_ranks')],-16,24)
check('4f',[num(v,'logratio') for v in rows('F4_skin')],.1,1)
check('4g',[num(v,k) for v in rows('F4_pairing') for k in ['min_reduction_pct','max_reduction_pct']],-30,20)
for k,factor,lo,hi in [('omission',1000,25,45),('recall',100,50,100)]:
    a=[]
    for m in ('PRIES','Mean ridge'):
        for s in ('Local','Archive'):
            v=[num(t,k) for t in rows('F4_refswap') if t['method']==m and t['source']==s]
            assert len(v)==22
            a.append(factor*sum(v)/len(v))
    check('4h_'+k,a,lo,hi)
report['plotted_extrema']=limits
report['input_hashes']={k['name']:sha(root/'source_data'/(k['name']+'.tsv')) for k in rows('index')}
assert all(report['input_hashes'][v['name']]==v['sha256'] for v in rows('index'))
(root/'checks/axes.json').write_text(json.dumps(report,indent=2),encoding='utf8')
print(report['axes_checked'],'capped axes. Aligned rows, finite display ranges and source hashes checked.')
