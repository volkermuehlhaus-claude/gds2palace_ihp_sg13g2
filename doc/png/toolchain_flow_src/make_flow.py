"""Draws the one-row versions of the tool flow: ../toolchain_flow_simple and ../toolchain_flow_files, .svg and .png.

python make_flow.py
"""
import os
from svg_to_png import svg_to_png

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
o = []      # the SVG elements of the drawing


def box(x,y,w,h,kind,title,subs=()):
    f,s,c=dict(data=("#f1f3f5","#98a2ad","#1f2933"),tool=("#e6f0fb","#2b6cb0","#1a4f8a"))[kind]
    o.append(f'  <rect x="{x}" y="{y}" width="{w}" height="{h}" rx="12" fill="{f}" stroke="{s}" stroke-width="2.5"/>')
    cx=x+w/2; total=30+28*len(subs); b=y+(h-total)/2+25
    o.append(f'  <text x="{cx:g}" y="{b:g}" text-anchor="middle" font-size="30" font-weight="700" fill="{c}">{title}</text>')
    for i,t in enumerate(subs):
        o.append(f'  <text x="{cx:g}" y="{b+32+28*i:g}" text-anchor="middle" font-size="22" fill="#47525d">{t}</text>')
def arrow(x1,y1,x2,y2):
    # plain line and triangle: PowerPoint does not reliably draw SVG markers
    o.append(f'  <path d="M {x1} {y1} L {x2-12} {y2}" fill="none" stroke="#4a5560" stroke-width="3.5"/>')
    o.append(f'  <path d="M {x2-15} {y2-9} L {x2} {y2} L {x2-15} {y2+9} z" fill="#4a5560"/>')


def draw(name, with_files):
    """with_files adds a panel below each step with the files it reads or writes."""
    o.clear()
    W, H = 1600, 580 if with_files else 300
    if with_files:
        g, ws = 36, [240, 250, 210, 245, 210, 240]      # gap and widths of the columns
        sub_s, sub_spice = ["Touchstone files"], ["subcircuit netlist"]
    else:
        g, ws = 44, [220, 250, 210, 220, 210, 250]
        sub_s, sub_spice = ["Touchstone file"], ["for ngspice, Xyce", "or VACASK"]
    xs=[]; x=(W-sum(ws)-5*g)/2
    for w in ws: xs.append(int(x)); x+=w+g
    box(xs[0],20,ws[0],115,"data","GDSII layout",["with ports"])
    box(xs[0],165,ws[0],115,"data","Stackup",["layers, materials"])
    Y,HH,M=75,150,150
    box(xs[1],Y,ws[1],HH,"tool","gds2palace",["3D model and mesh","setupEM or Python"])
    box(xs[2],Y,ws[2],HH,"tool","AWS Palace",["FEM solver"])
    box(xs[3],Y,ws[3],HH,"data","S-parameters",sub_s)
    box(xs[4],Y,ws[4],HH,"tool","snp2le",["equivalent circuit"])
    box(xs[5],Y,ws[5],HH,"data","SPICE model",sub_spice)
    arrow(xs[0]+ws[0],110,xs[1]-3,110); arrow(xs[0]+ws[0],190,xs[1]-3,190)
    for i in range(1,5): arrow(xs[i]+ws[i],M,xs[i+1]-3,M)

    def files(i,rows):
        x,w,y=xs[i],ws[i],330; cx=x+w/2; top=283 if i==0 else 228
        o.append(f'  <path d="M {cx:g} {top} V {y}" fill="none" stroke="#98a2ad" stroke-width="2" stroke-dasharray="5 5"/>')
        o.append(f'  <rect x="{x}" y="{y}" width="{w}" height="230" rx="12" fill="#ffffff" stroke="#c3cad2" stroke-width="2"/>')
        for k,(n,d) in enumerate(rows):
            b=y+40+68*k
            o.append(f'  <text x="{cx:g}" y="{b}" text-anchor="middle" font-size="20" font-weight="600" fill="#1f2933" font-family="Consolas, Courier New, monospace">{n}</text>')
            o.append(f'  <text x="{cx:g}" y="{b+25}" text-anchor="middle" font-size="19" fill="#5b6570">{d}</text>')

    if with_files:
        files(0,[("coil.gds","ports on layers 201, 202"),("SG13G2_FEM_200um.xml","comes with gds2palace")])
        files(1,[("coil.py","model script, or .simcfg"),("coil.msh","3D mesh"),("config.json","solver settings")])
        files(2,[("run_sim","starts the run"),("port-S.csv","raw result")])
        files(3,[("coil.s2p","as simulated"),("coil_dc.s2p","DC point added"),("coil_deembedded.s2p","port effect removed")])
        files(5,[("coil.spice","ngspice"),("coil.cir","Xyce"),("coil.inc","VACASK")])

    svg = os.path.join(OUT, name + ".svg")
    with open(svg, "w", encoding="utf-8", newline="\n") as f:
        f.write(f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img"
     aria-labelledby="title" font-family="'Segoe UI', 'Helvetica Neue', Helvetica, Arial, sans-serif">
  <title id="title">From GDSII layout to SPICE model with gds2palace, AWS Palace and snp2le</title>
''' + "\n".join(o) + "\n</svg>\n")
    svg_to_png(svg, os.path.join(OUT, name + ".png"), W, H)


draw("toolchain_flow_simple", with_files=False)
draw("toolchain_flow_files", with_files=True)
