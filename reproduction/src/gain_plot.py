"""Vector plot of the two ideal single-step gains in Appendix E."""
from xml.etree import ElementTree as ET


def draw(rows, file):
    frame = ET.Element('svg', xmlns='http://www.w3.org/2000/svg', width='760', height='480', viewBox='0 0 760 480')
    def element(kind, **values):
        return ET.SubElement(frame, kind, {key.replace('_', '-'): str(value) for key, value in values.items()})
    def label(x, y, text, size=14):
        element('text', x=x, y=y, text_anchor='middle', font_family='sans-serif', font_size=size).text = text
    def x(f):
        return 75 + 650*f
    def y(g):
        return 410 - (g+.025)*340/.115
    element('rect', x=0,y=0,width=760,height=480,fill='white')
    for v in (0,.25,.5,.75,1):
        element('line', x1=x(v),x2=x(v),y1=70,y2=410,stroke='#ddd')
        label(x(v),434,f'{v:g}')
    for v in (-.02,0,.02,.04,.06,.08):
        element('line',x1=75,x2=725,y1=y(v),y2=y(v),stroke='#aaa' if v==0 else '#ddd')
        label(48,y(v)+4,f'{v:.2f}')
    element('rect',x=75,y=70,width=650,height=340,fill='none',stroke='#555')
    for k, color, dash in [('gain_4q','#1474a5','none'),('gain_5t','#c8731c','8 5')]:
        coords=' '.join(f"{x(row['F_in']):.3f},{y(row[k]):.3f}" for row in rows)
        element('polyline',points=coords,fill='none',stroke=color,stroke_width=2.5,stroke_dasharray=dash)
    label(380,29,'Fidelity gain from a single B-group step',20)
    label(400,466,'Input fidelity F')
    element('text',transform='translate(18 240) rotate(-90)',text_anchor='middle',font_family='sans-serif').text='Fout − F'
    for yy,txt,col,dash in [(92,'4-qubit linear','#1474a5','none'),(116,'5-qubit T-shaped','#c8731c','8 5')]:
        element('line',x1=94,x2=128,y1=yy,y2=yy,stroke=col,stroke_width=2.5,stroke_dasharray=dash)
        element('text',x=136,y=yy+4,font_family='sans-serif',font_size=14).text=txt
    ET.ElementTree(frame).write(file,encoding='utf-8',xml_declaration=True)
