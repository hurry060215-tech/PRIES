"""Read horizontal panel axes and row centres in the actual SVG exports."""
import csv
from pathlib import Path
from xml.etree import ElementTree as ET
import sys

# Each item names panels at a common physical baseline, measured from the top.
groups = {1:[("1c",),("1d","1e","1f","1g")],
          2:[("2a","2b"),("2e","2f"),("2d","2g","2h")],
          3:[("3c_MSE",),("3a","3b","3c_Recall"),("3e","3f"),("3h",)],
          4:[("4a_BMMC","4a_BMB","4b"),("4d_weights","4d_quantiles","4e"),("4f","4g")]}
def check(directory):
    records=[]
    for i,labels in groups.items():
        root=ET.parse(directory/f"Figure{i}.svg")
        axes=[]
        for obj in root.findall('.//{*}polyline'):
            if 'stroke-linecap: square' not in obj.attrib.get('style',''):continue
            points=[list(map(float,p.split(','))) for p in obj.attrib['points'].split()]
            if len(points)==2:
                (a,y),(b,z)=points
                if abs(y-z)<.01 and b-a>20:axes.append((y,a,b))
        axes.sort()
        assert len(axes)==sum(map(len,labels)), (i,axes)
        for row in labels:
            take=sorted(axes[:len(row)],key=lambda e:e[1])
            del axes[:len(row)]
            span=(max(v[0] for v in take)-min(v[0] for v in take))*25.4/72
            assert span<=.02,(row,span)
            for panel,(y,x1,x2) in zip(row,take):
                records.append((panel,'x-axis',round(y*25.4/72,4),round(span,4)))
        if i==3:
            cells=[]; bars=[]
            for obj in root.findall('.//{*}rect'):
                if '%' in obj.get('height',''):continue
                x,y,w,h=[float(obj.attrib.get(k,0)) for k in ('x','y','width','height')]
                if y<342:continue
                if 39<x<49 and 15<h<22:cells.append(y+h/2)
                if 359<x<375 and 11<h<17:bars.append(y+h/2)
            assert len(cells)==len(bars)==4,(cells,bars)
            for name,a,b in zip(['PRIES','CytoSig','NicheNet','Lignature'],sorted(cells),sorted(bars)):
                gap=abs(a-b)*25.4/72
                assert gap<.02,(name,gap)
                records.append(('3g/3h_'+name,'row centre',round(a*25.4/72,4),round(gap,4)))
    with (directory.parent/'axis_alignment.tsv').open('w',encoding='utf8',newline='') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow(['panel','feature','y_from_top_mm','max_difference_within_group_mm'])
        out.writerows(records)
    print("Checked",len(records),"SVG axes and heatmap-to-bar row correspondences.")
if __name__=='__main__':
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'figures')
