"""Draw Fig. 9 from this run's CSV files. Dependencies: Pillow only."""
import csv
import math
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT=Path(__file__).resolve().parent
S=2
W,H=2320,1000
im=Image.new('RGB',(W*S,H*S),'white')
draw=ImageDraw.Draw(im)
INK='#25282e'
MUTED='#4c535a'
GRID='#e3e6e8'
COLORS={5:'#4682b4',3:'#e59513'}


def font(size,bold=False):
    for name in (('arialbd.ttf','DejaVuSans-Bold.ttf') if bold else ('arial.ttf','DejaVuSans.ttf')):
        try: return ImageFont.truetype(name,round(size*S))
        except OSError: pass
    return ImageFont.load_default(size=round(size*S))


def xy(pt): return tuple(round(x*S) for x in pt)


def text(x,y,content,size=20,bold=False,anchor='lm',color=INK):
    draw.text(xy((x,y)),content,font=font(size,bold),fill=color,anchor=anchor)


def segment(x1,y1,x2,y2,color=INK,width=1):
    draw.line([xy((x1,y1)),xy((x2,y2))],fill=color,width=max(1,round(width*S)))


def dashed(points,on=13,off=8,color=INK,width=2.5):
    phase=0.
    for (x,y),(ex,ey) in zip(points,points[1:]):
        dx,dy=ex-x,ey-y; length=math.hypot(dx,dy); pos=0.
        while pos<length-1e-8:
            visible=phase<on-1e-8
            stop=min(length,pos+(on if visible else on+off)-phase)
            if visible:
                segment(x+dx*pos/length,y+dy*pos/length,x+dx*stop/length,y+dy*stop/length,color,width)
            phase=(phase+stop-pos)%(on+off)
            if phase>=on+off-1e-8: phase=0.
            pos=stop


def marker(x,y,n,color,radius=5.7,filled=True):
    fill=color if filled else 'white'
    edge=INK if filled else color
    width=round((.65 if filled else 1.7)*S)
    if n==4:
        box=(*xy((x-radius,y-radius)),*xy((x+radius,y+radius)))
        draw.ellipse(box,fill=fill,outline=edge,width=width)
        return
    if n==5: shape=[(-.87,-.87),(.87,-.87),(.87,.87),(-.87,.87)]
    if n==6: shape=[(0,-1.13),(1.13,0),(0,1.13),(-1.13,0)]
    if n in (7,8):
        sign=1 if n==7 else -1
        shape=[(0,-1.12*sign),(1.04,.9*sign),(-1.04,.9*sign)]
    if n==9:
        shape=[]
        for j in range(10):
            theta=j*math.pi/5-math.pi/2
            a=1.25 if j%2==0 else .55
            shape.append((a*math.cos(theta),a*math.sin(theta)))
    pts=[xy((x+dx*radius,y+dy*radius)) for dx,dy in shape]
    draw.polygon(pts,fill=fill)
    draw.line(pts+[pts[0]],fill=edge,width=width,joint='curve')
