"""Draw the successful nine-copy branch of alternating graph-state pumping in the Fig. 12 style."""
from functools import lru_cache
from math import hypot
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parent
S = 6
W, H = 1600, 368
INK = '#101010'
RULE = '#c5cbd2'
STATE, GATE, READ = '#e3f1e6', '#f6dddd', '#edf0f3'
def start_canvas(width, height):
    global canvas, draw
    canvas = Image.new('RGB', (width*S, height*S), 'white')
    draw = ImageDraw.Draw(canvas)


def point(x, y):
    return round(x*S), round(y*S)


def line(points, width=1.5, color=INK):
    draw.line([point(x,y) for x,y in points], fill=color, width=round(width*S))


def arrow(x1, y1, x2, y2):
    length = hypot(x2-x1, y2-y1)
    ux, uy = (x2-x1)/length, (y2-y1)/length
    bx, by = x2-8*ux, y2-8*uy
    line([(x1,y1),(bx+ux,by+uy)])
    draw.polygon([point(x2,y2), point(bx-3.4*uy,by+3.4*ux),
                  point(bx+3.4*uy,by-3.4*ux)], fill=INK)


@lru_cache(maxsize=None)
def font(size, face):
    names = {'roman': 'times.ttf', 'italic': 'timesi.ttf', 'bold': 'timesbd.ttf'}
    return ImageFont.truetype(names[face], round(size*S))


def text(x, y, string, size=23, face='roman'):
    f = font(size, face)
    l,t,r,b = f.getbbox(string)
    xx,yy = point(x,y)
    draw.text((xx-(l+r)/2, yy-(t+b)/2), string, font=f, fill=INK)


def math_label(x, y, symbol, subscript, size=29, sub_italic=False):
    base, sub = font(size,'italic'), font(size*.67,'italic' if sub_italic else 'roman')
    offset = base.getlength(symbol) + .5*S
    if symbol == 'F':
        offset -= 2*S
    drop = .22*size*S
    l,t,r,b = base.getbbox(symbol,anchor='ls')
    sl,st,sr,sb = sub.getbbox(subscript,anchor='ls')
    xx,yy = point(x,y)
    left = xx - (min(l,offset+sl)+max(r,offset+sr))/2
    baseline = yy - (min(t,drop+st)+max(b,drop+sb))/2
    draw.text((left,baseline),symbol,font=base,fill=INK,anchor='ls')
    draw.text((left+offset,baseline+drop),subscript,font=sub,fill=INK,anchor='ls')


def gate_box(x,y,symbol,sub,color,width=54,height=41):
    draw.rectangle([point(x-width/2,y-height/2),point(x+width/2,y+height/2)],
                   fill=color,outline=INK,width=round(1.5*S))
    math_label(x,y,symbol,sub,28,sub_italic=(symbol=='M'))


def graph_copy(x,y):
    draw.rounded_rectangle([point(x-31,y-24),point(x+31,y+24)],radius=4*S,
                           fill='white',outline=RULE,width=round(1.1*S))
    nodes = [(x-17,y-15),(x,y-15),(x+17,y-15),(x,y),(x,y+15)]
    for a,b in ((0,1),(1,2),(1,3),(3,4)):
        line([nodes[a],nodes[b]],1.35)
    for xx,yy in nodes:
        draw.ellipse([point(xx-3.2,yy-3.2),point(xx+3.2,yy+3.2)],
                     fill='white',outline=INK,width=round(1.2*S))


def overview():
    retained, fresh = 143, 240
    left, right = 54, 887
    stages = [153+92*i for i in range(8)]
    graph_copy(left,retained)
    graph_copy(right,retained)
    math_label(left,85,'F','in')
    math_label(right,85,'F','out')
    math_label(left,188,'ρ','1',25)
    math_label(right,188,'ρ','out',25)
    start = left+31
    for i,x in enumerate(stages):
        arrow(start,retained,x-27,retained)
        gate_box(x,retained,'P',str(i%2+1),'white')
        graph_copy(x,fresh)
        arrow(x,fresh-24,x,retained+21)
        math_label(x,282,'ρ',str(i+2),25)
        if i in (1,3,5):
            math_label(x+46,113,'σ',str(i+1),23)
        start = x+27
    arrow(start,retained,right-31,retained)
    line([(stages[0]-31,304),(stages[0]-31,311),
          (stages[-1]+31,311),(stages[-1]+31,304)],1.25)
    midpoint = (stages[0]+stages[-1])/2
    text(midpoint-24,337,'Fresh copies at',23)
    math_label(midpoint+69,337,'F','in',25)


def detail():
    top, bottom = 143, 240
    for x,end,step in ((1107,1251,'1'),(1366,1510,'2')):
        line([(x,99),(x,93),(end,93),(end,99)],1.35)
        math_label((x+end)/2,72,'P',step,29)
    text(973,top,'Reg. 1',21)
    text(973,bottom,'Reg. 2',21)
    line([(1043,top),(1528,top)])
    arrow(1504,top,1533,top)
    math_label(1565,top,'σ','2',29)
    for x_in,x_gate,x_meas,raw_idx,h_idx,basis,color in (
        (1043,1138,1219,'2','3','X','B'),
        (1304,1397,1478,'3','6','Z','A'),
    ):
        line([(x_in,bottom),(x_meas,bottom)])
        line([(x_gate,top),(x_gate,bottom)])
        gate_box(x_in,bottom,'ρ',raw_idx,STATE)
        gate_box(x_gate,top,'H',h_idx,GATE)
        gate_box(x_gate,bottom,'H',h_idx,GATE)
        gate_box(x_meas,bottom,'M',basis,READ)
        math_label(x_meas-13,284,'s',color,25)
        text(x_meas+20,284,'= 0',22)
    gate_box(1043,top,'ρ','1',STATE)


def render(destination):
    start_canvas(W,H)
    text(34,33,'(a)',30,'bold')
    text(973,33,'(b)',30,'bold')
    line([(934,45),(934,338)],1,RULE)
    overview()
    detail()
    canvas.resize((4800,3*H),Image.Resampling.LANCZOS).save(
        destination,dpi=(300,300),optimize=True)
