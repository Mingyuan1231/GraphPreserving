import graphics as g
COLORS={'path':'#4682b4','cycle':'#ffa500'}
INPUTS=range(700,951,25)


def draw_matched_fidelities(rows,x,y,radius,*,connect_pairs=True,mark_partial_coupling=True):
    groups={}
    for r in rows:
        groups.setdefault((int(r['Fin1000']),int(r['N'])),{})[r['graph']]=r
    marks=[]
    for (k,n),graphs in sorted(groups.items()):
        cycle,path=graphs['cycle'],graphs['path']
        f0,f1=float(cycle['F_out']),float(path['F_out'])
        center=k/1000+(n-7)*.00425
        endpoints=((cycle,x(center-.00090),y(f0)),(path,x(center+.00090),y(f1)))
        if connect_pairs:
            (_,x0,y0),(_,x1,y1)=endpoints
            g.segment(x0,y0,x1,y1,'#6f7d82',1.45)
        marks.extend(endpoints)
    for r,xx,yy in marks:
        g.marker(xx,yy,int(r['N'])-1,COLORS[r['graph']],radius,
                 filled=not mark_partial_coupling or r.get('nine_inputs_coupled')!='0')
