"""Render the two-level 5T reference using the actual per-level order in the Fig. 9 data."""
import csv
from pathlib import Path

from PIL import Image
import schematic_pumping as g


ROOT = Path(__file__).resolve().parent
CHECK = {'A': ('2','6','Z'), 'B': ('1','3','X')}


def cell_box(x,y,order):
    g.draw.rectangle([g.point(x-65,y-79),g.point(x+65,y+79)], fill='white',
                     outline=g.INK,width=round(1.5*g.S))
    g.math_label(x-39,y,'P',CHECK[order[0]][0])
    g.arrow(x-13,y,x+13,y)
    g.math_label(x+38,y,'P',CHECK[order[1]][0])


def tree(first,second):
    for x,sub in ((119,'in'),(484,'1'),(853,'out')):
        g.math_label(x,35,'F',sub,31)
    for branch,y in enumerate((167,376,585)):
        for j,offset in enumerate((-56,0,56),1):
            wire=y+offset
            g.math_label(37,wire,'ρ',str(3*branch+j),28)
            g.graph_copy(119,wire)
            g.line([(150,wire),(230,wire)])
        cell_box(295,y,first)
        g.arrow(360,y,453,y)
        g.graph_copy(484,y)
        g.math_label(484,y+48,'σ',str(branch+1),28)
        g.arrow(515,y,641,376+56*(branch-1))
    cell_box(706,376,second)
    g.arrow(771,376,822,376)
    g.graph_copy(853,376)
    g.math_label(853,424,'ρ','out',28)


def level(number,order,y):
    g.text(1249,y-111,f'Level {number}',25,'bold')
    symbol = 'ρ' if number==1 else 'σ'
    for i,yy in enumerate((y,y+70,y+140),1):
        g.gate_box(983,yy,symbol,str(i),g.STATE,62,39)
    g.arrow(1014,y,1517,y)
    out_symbol, out_index = ('σ','1') if number==1 else ('ρ','out')
    g.math_label(1558,y,out_symbol,out_index)
    for j,(color,xg,xm) in enumerate(zip(order,(1107,1337),(1192,1422)),1):
        p,h,m=CHECK[color]
        yy=y+70*j
        g.line([(1014,yy),(xm,yy)])
        g.line([(xg,y),(xg,yy)])
        for row in (y,yy):
            g.gate_box(xg,row,'H',h,g.GATE,56,39)
        g.gate_box(xm,yy,'M',m,g.READ,58,39)
        by=y-47
        g.line([(xg-29,by+5),(xg-29,by),(xm+30,by),(xm+30,by+5)],1.3)
        g.math_label((xg+xm)/2,by-19,'P',p,27)
        g.math_label(xm-15,yy+37,'s',color,23)
        g.text(xm+18,yy+37,'= 0',22)


def render(nested_csv, destination):
    with nested_csv.open(newline='') as stream:
        table=list(csv.DictReader(stream))
    orders={(v['first_level'],v['second_level']) for v in table}
    assert orders=={('AB','BA')} and {v['N'] for v in table}=={'9'}
    first,second=orders.pop()
    g.start_canvas(1600,716)
    g.text(32,34,'(a)',31,'bold')
    g.text(963,34,'(b)',31,'bold')
    g.line([(920,52),(920,669)],1,g.RULE)
    tree(first,second)
    level(1,first,157)
    g.line([(953,379),(1577,379)],.8,g.RULE)
    level(2,second,513)
    path=destination
    g.canvas.resize((4800,2148),Image.Resampling.LANCZOS).save(path,dpi=(300,300),optimize=True)
    print(path)
