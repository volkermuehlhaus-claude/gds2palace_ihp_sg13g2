"""Draws the version with pictures of the tool flow, ../toolchain_flow_pictures.svg and .png, with the L6n2 inductor.

python make_flow_pictures.py        (about a minute: it meshes the model)

Everything comes from the study more_examples/measured_vs_simulated/more_accurate_models_L6n2_v5: the layout, the
model script that makes the mesh, the Palace result and the figures of the run. The circuit is snp2le's basic wideband
inductor model, fitted here. The server, the matrix and the layer stack (not to scale) are drawings.
Needs gds2palace, gds_viewer, pyvista, scikit-rf and snp2le.
"""
import base64
import csv
import io
import os
import shutil
import subprocess
import sys
import tempfile

import gdstk
import gmsh
import numpy as np
import pyvista as pv
import skrf as rf
from PIL import Image

import gds_viewer
from svg_to_png import svg_to_png

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..")
STUDY = os.path.join(HERE, "..", "..", "..", "more_examples", "measured_vs_simulated", "more_accurate_models_L6n2_v5")
MODEL = "L6n2_with_ports_2um_passi3D"
S2P = os.path.join(STUDY, "results", MODEL + ".s2p")
_tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
TMP = _tmp.name


def make_mesh():
    """Run the study's model script on a copy, so that the study folder stays as it is."""
    for f in (MODEL + ".py", "L6n2_with_ports.gds", "SG13G2_200um_conformal.xml"):
        shutil.copy(os.path.join(STUDY, f), TMP)
    subprocess.run([sys.executable, MODEL + ".py"], cwd=TMP, check=True, stdout=subprocess.DEVNULL)
    return os.path.join(TMP, "palace_model", MODEL + "_data", MODEL + ".msh")


def make_netlist():
    netlist = os.path.join(TMP, "L6n2.spice")
    subprocess.run([sys.executable, "-m", "snp2le", "-b", "convert", S2P, "--mode", "structure", "--structure",
                    "inductor-wideband", "--basic", "--no-progress", "-o", netlist], check=True,
                   env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    return netlist


def mesh_picture(msh):
    """The mesh on the conductors' surfaces."""
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal",0)
    gmsh.open(msh)
    tags,xyz,_=gmsh.model.mesh.getNodes(); xyz=xyz.reshape(-1,3); idx=np.zeros(int(tags.max())+1,int); idx[tags.astype(int)]=np.arange(len(tags))
    names={gmsh.model.getPhysicalName(d,t):(d,t) for d,t in gmsh.model.getPhysicalGroups(3)}
    def surf(name):
        out=[]
        for v in gmsh.model.getEntitiesForPhysicalGroup(*names[name]):
            et,_,en=gmsh.model.mesh.getElements(3,v)
            for e,n in zip(et,en):
                if e==4: out.append(idx[n.astype(int)].reshape(-1,4))
        c=np.vstack(out); cells=np.hstack([np.full((len(c),1),4),c]).ravel()
        g=pv.UnstructuredGrid(cells,np.full(len(c),pv.CellType.TETRA),xyz)
        return g.extract_surface(algorithm="dataset_surface")
    pl=pv.Plotter(off_screen=True,window_size=(1840,1160)); pl.set_background("white")
    for n,c in (("SUBGND","#dfe6ee"),("TopMetal1","#f3dcae"),("TopVia2_x0.28","#c9601a"),("TopMetal2","#ff9a3c")):
        pl.add_mesh(surf(n),color=c,show_edges=True,edge_color="#5a3a1a",line_width=1.1,lighting=True,ambient=0.45,diffuse=0.6)
    pl.enable_anti_aliasing("ssaa")
    c=np.array([-71.5,33,187.]); pl.camera.focal_point=c; pl.camera.position=c+np.array([-150,-420,430.]); pl.camera.up=(0,0,1); pl.camera.zoom(1.3)
    picture = os.path.join(TMP, "mesh.png"); pl.screenshot(picture); gmsh.finalize()
    return picture


# --- rasters
cell=[c for c in gdstk.read_gds(os.path.join(STUDY, "L6n2_with_ports.gds")).cells if c.name=="L_6n2"][0]
keep=gdstk.Cell("k")
for p in cell.get_polygons():
    if p.layer in (126,133,134): keep.add(p)
gds_viewer.render_screenshot(keep,os.path.join(TMP, "layout.png"),background="#000000",width_px=760,pattern_scale=2,fill_alpha=0.6)
lay=Image.open(os.path.join(TMP, "layout.png")).convert("RGB")
mesh=Image.open(mesh_picture(make_mesh())).convert("RGB")
def b64(im,fmt="PNG"):
    b=io.BytesIO(); im.save(b,fmt,**({"quality":92} if fmt=="JPEG" else {"optimize":True})); return f"data:image/{fmt.lower()};base64,"+base64.b64encode(b.getvalue()).decode()
# --- canvas
W,H=1600,892; CW,CH,G=490,410,54; X=[11+i*(CW+G) for i in range(3)]; Y=[10,472]; HD=74
o=[]; A=o.append
KIND=dict(data=("#f1f3f5","#98a2ad","#1f2933"),tool=("#e6f0fb","#2b6cb0","#1a4f8a"))
def T(x,y,s,size,fill="#47525d",anchor="middle",w="400",fam=None,extra=""):
    A(f'  <text x="{x:g}" y="{y:g}" text-anchor="{anchor}" font-size="{size}" font-weight="{w}" fill="{fill}"'+(f' font-family="{fam}"' if fam else '')+f'{extra}>{s}</text>')
def L(d,c="#1f2933",w=2.5,extra=""): A(f'  <path d="{d}" fill="none" stroke="{c}" stroke-width="{w}"{extra}/>')
def card(i,j,kind,title,sub):
    x,y=X[i],Y[j]; f,s,c=KIND[kind]
    A(f'  <rect x="{x}" y="{y}" width="{CW}" height="{CH}" rx="12" fill="#ffffff" stroke="{s}" stroke-width="2.5"/>')
    A(f'  <path d="M {x} {y+HD} V {y+12} A 12 12 0 0 1 {x+12} {y} H {x+CW-12} A 12 12 0 0 1 {x+CW} {y+12} V {y+HD} z" fill="{f}" stroke="{s}" stroke-width="2.5"/>')
    T(x+18,y+48,title,30,c,"start","700"); T(x+CW-18,y+47,sub,22,"#47525d","end")
    return x+10,y+HD+10,CW-20,CH-HD-20      # picture area
def tri(x,y,d): A(f'  <path d="M {x-15*d} {y-9} L {x} {y} L {x-15*d} {y+9} z" fill="#4a5560"/>')
def img(im,x,y,w,h,fmt="PNG"): A(f'  <image x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" href="{b64(im,fmt)}"/>')
# 1 layout and stackup
x,y,w,h=card(0,0,"data","Layout + stackup","GDSII, XML")
lw=h*lay.width/lay.height; A(f'  <rect x="{x+4:g}" y="{y}" width="{lw+16:g}" height="{h}" fill="#000000"/>'); s=0.96
img(lay,x+12+lw*(1-s)/2,y+h*(1-s)/2,lw*s,h*s)
bb=keep.bounding_box(); kx=lambda u:x+12+lw*(1-s)/2+lw*s*(u-bb[0][0])/(bb[1][0]-bb[0][0])
T(kx(-99.7)-10,y+h-12,"P1",20,"#ffe14d","end","700"); T(kx(-43.3)+10,y+h-12,"P2",20,"#ffe14d","start","700")
sx=x+lw+36; sw=x+w-4-sx; yy=y+8
for n,hh,f,ins in (("Passivation",26,"#bfeaf5",0),("TopMetal2",44,"#ff9a3c",16),("TopVia2",36,"#e8a56a",34),("TopMetal1",38,"#f3dcae",16),("SiO2",56,"#e0edf2",0),("EPI",28,"#d8d3c4",0),("Substrate",78,"#c4c0b4",0)):
    if ins: A(f'  <rect x="{sx:g}" y="{yy}" width="{sw:g}" height="{hh}" fill="#e0edf2"/>')
    A(f'  <rect x="{sx+ins:g}" y="{yy}" width="{sw-2*ins:g}" height="{hh}" fill="{f}" stroke="#5b6570" stroke-width="{1.2 if not ins else 1.6}"/>')
    T(sx+sw/2,yy+hh/2+6.5,n,19,"#1f2933"); yy+=hh
# 2 mesh
x,y,w,h=card(1,0,"tool","gds2palace","3D model and mesh"); s=min(w/mesh.width,h/mesh.height); img(mesh,x+(w-mesh.width*s)/2,y+(h-mesh.height*s)/2,mesh.width*s,mesh.height*s)
# 3 fields
x,y,w,h=card(2,0,"tool","AWS Palace","FEM solver")
R=lambda a,b,c,d,f,s="none",sw=0,rx=0: A(f'  <rect x="{a:g}" y="{b:g}" width="{c:g}" height="{d:g}" rx="{rx}" fill="{f}" stroke="{s}" stroke-width="{sw}"/>')
# server rack
rx_,ry,rw,rh=x+10,y+10,154,218
R(rx_+14,ry+rh-2,24,12,"#28323c"); R(rx_+rw-38,ry+rh-2,24,12,"#28323c")
R(rx_,ry,rw,rh,"#3a4753","#28323c",2.5,9)
for k in range(5):
    u=ry+11+k*40; R(rx_+10,u,rw-20,34,"#1b242d","#566472",1.5,4)
    for m in range(9): R(rx_+21+m*8.5,u+9,4,16,"#566472")
    for m,c in enumerate(("#4ade80","#4ade80","#ffb02e" if k in (1,3) else "#4ade80")): A(f'  <circle cx="{rx_+rw-50+m*13}" cy="{u+17}" r="4" fill="{c}"/>')
# sparse matrix equation A x = b (illustration)
rng=np.random.default_rng(4); N=26; c=6.6; ms=N*c; mx,my=rx_+rw+26,ry+22
M=np.eye(N,dtype=bool)
for d_,p in ((1,.8),(2,.35),(7,.5),(8,.25),(15,.22)):
    for k in range(N-d_):
        if rng.random()<p: M[k,k+d_]=M[k+d_,k]=True
def br(a,b,ww,hh):
  e=min(7,ww*0.08); L(f"M {a+e:g} {b-6:g} H {a-5:g} V {b+hh+6:g} H {a+e:g} M {a+ww-e:g} {b-6:g} H {a+ww+5:g} V {b+hh+6:g} H {a+ww-e:g}","#1f2933",2.8)
for a in range(N):
    for b in range(N):
        if M[a,b]: R(mx+b*c+.5,my+a*c+.5,c-1,c-1,"#1a4f8a" if a==b else "#5b94d1")
br(mx,my,ms,ms)
vx=mx+ms+21; bx=vx+c*1.6+42
for a in range(N):
    R(vx+2,my+a*c+.5,c*1.6-2,c-1,"#ff9a3c")
    if a in (3,4): R(bx+2,my+a*c+.5,c*1.6-2,c-1,"#5b6570")
br(vx-1,my,c*1.6+4,ms); T((vx+c*1.6+bx)/2+1,my+ms/2+9,"=",28,"#1f2933",w="700"); br(bx-1,my,c*1.6+4,ms)
# figures of the Palace run; the number of processes is in the study's README
with open(os.path.join(STUDY, "results", "run_data.csv"), encoding="utf-8") as fh:
    run = next(r for r in csv.DictReader(fh) if r["model"] == "2um_passi3D")
T(x+w/2,y+h-44,f"{float(run['dof'])/1e6:.1f} million unknowns",26,"#1a4f8a",w="700")
T(x+w/2,y+h-12,f"{float(run['time_s'])/60:.1f} minutes on 16 cores, {float(run['ram_gb']):.0f} GB RAM",21)
# 4 S-parameters
x,y,w,h=card(0,1,"data","S-parameters","Touchstone")
n=rf.Network(S2P); f=n.f/1e9
px,py,pw,ph=x+58,y+12,w-78,h-66; lo=-60; fx=lambda v:px+pw*v/14; fy=lambda v:py+ph*v/lo
for v in range(0,15,2): L(f"M {fx(v):g} {py} V {py+ph}","#dfe3e8",1.2); T(fx(v),py+ph+24,v,19)
for v in range(0,lo-1,-20): L(f"M {px} {fy(v):g} H {px+pw}","#dfe3e8",1.2); T(px-8,fy(v)+6,str(v).replace("-","\u2212"),19,anchor="end")
L(f"M {px} {py} V {py+ph} H {px+pw}","#5b6570",1.8)
for (a,b),c in (((0,0),"#2b6cb0"),((1,0),"#c2501e")):
    d=20*np.log10(abs(n.s[:,a,b])); L("M "+" L ".join(f"{fx(p):.1f} {fy(q):.1f}" for p,q in zip(f,d)),c,3.5)
T(px+pw/2,y+h-4,"Frequency (GHz)",19)
A(f'  <text transform="translate({x+12} {py+ph/2}) rotate(-90)" text-anchor="middle" font-size="19" fill="#47525d">dB</text>')
d11=20*np.log10(abs(n.s[:,0,0])); d21=20*np.log10(abs(n.s[:,1,0])); at=lambda d,v:np.interp(v,f,d)
T(fx(1.4),fy(at(d11,1.4))+34,"S11",22,"#2b6cb0","start","700"); T(fx(7.6),fy(at(d21,7.6))+38,"S21",22,"#c2501e","end","700")
# 5 circuit
x,y,w,h=card(1,1,"tool","snp2le","equivalent circuit")
K="#1f2933"; yl=y+112; xa,xb=x+50,x+w-50
def res(cx,cy,v=False,l=46):
    z=[(-l/2,0)]+[(-l/2+l*(k+.5)/6,(8 if k%2 else -8)) for k in range(6)]+[(l/2,0)]
    L("M "+" L ".join(f"{cx+(b if v else a):g} {cy+(a if v else b):g}" for a,b in z),K)
def ind(cx,cy,l=64): L(f"M {cx-l/2} {cy} "+" ".join(f"a {l/8} {l/8} 0 0 1 {l/4} 0" for _ in range(4)),K)
def capv(cx,cy): L(f"M {cx-15} {cy-5} H {cx+15} M {cx-15} {cy+5} H {cx+15}",K,3)
def gnd(cx,cy): L(f"M {cx-13} {cy} H {cx+13} M {cx-8} {cy+6} H {cx+8} M {cx-3} {cy+12} H {cx+3}",K,2.2)
def dot(a,b): A(f'  <circle cx="{a:g}" cy="{b:g}" r="4.5" fill="{K}"/>')
# series branch: Rs, Ls, then Rskin parallel Lskin; Cs across all
r,l_,s1,s2=xa+55,xa+140,xa+222,xb-36; m=(s1+s2)/2
L(f"M {xa-26} {yl} H {r-23} M {r+23} {yl} H {l_-32} M {l_+32} {yl} H {s1} M {s2} {yl} H {xb+26}"); res(r,yl); ind(l_,yl)
L(f"M {s1} {yl} V {yl-24} H {m-23} M {m+23} {yl-24} H {s2} V {yl+24} H {m+32} M {m-32} {yl+24} H {s1} V {yl}"); res(m,yl-24); ind(m,yl+24)
yc=y+28; cm=(xa+xb)/2-30
L(f"M {xa} {yl} V {yc} H {cm-5} M {cm+5} {yc} H {xb} V {yl}"); L(f"M {cm-5} {yc-15} V {yc+15} M {cm+5} {yc-15} V {yc+15}",K,3)
F=19
T(cm-18,yc+24,"Cs 32.9 fF",F,anchor="end"); T(r,yl-20,"Rs",F); T(r,yl+32,"4.63 \u03a9",F); T(l_,yl-20,"Ls",F); T(l_,yl+32,"4.89 nH",F)
T(m,yl-40,"Rskin 0.36 \u03a9",F); T(m,yl+48,"Lskin 89 pH",F)
for q,sgn in ((xa,1),(xb,-1)):
    dot(q,yl); yo=yl+70; yn=yl+102; yb=yn+62; a_=q-20 if sgn>0 else q+20; b_=a_+sgn*62
    L(f"M {q} {yl} V {yo-5} M {q} {yo+5} V {yn} M {min(a_,b_)} {yn} H {max(a_,b_)} M {a_} {yn} V {yn+8} M {a_} {yn+54} V {yb} M {b_} {yn} V {yn+26} M {b_} {yn+36} V {yb} M {min(a_,b_)} {yb} H {max(a_,b_)} M {(a_+b_)/2} {yb} V {yb+10}")
    capv(q,yo); res(a_,yn+31,True); capv(b_,yn+31); gnd((a_+b_)/2,yb+10); dot(q,yn)
    an="start" if sgn>0 else "end"
    T(q+sgn*24,yo+7,"Cox 81 fF",F,anchor=an); T(b_+sgn*24,yn+25,"Rsi 2.3 k\u03a9",F,anchor=an); T(b_+sgn*24,yn+49,"Csi 26 fF",F,anchor=an)
for q,t in ((xa-30,"P1"),(xb+30,"P2")):
    A(f'  <circle cx="{q}" cy="{yl}" r="5" fill="#ffffff" stroke="{K}" stroke-width="2.5"/>'); T(q,yl-14,t,20,"#1a4f8a",w="700")
# 6 netlist: element values of the snp2le netlist, shortened
x,y,w,h=card(2,1,"data","SPICE model","ngspice, Xyce, VACASK")
def eng(v):
    for e,u in ((3,"k"),(0,""),(-3,"m"),(-9,"n"),(-12,"p"),(-15,"f")):
        if abs(v)>=10**e*0.9999: return f"{v/10**e:.3g}{u}"
rows=[]
for ln in open(make_netlist(), encoding="utf-8"):
    t=ln.split()
    if ln.startswith("*") or not t: continue
    rows.append(" ".join(t) if t[0][0]=="." else f"{t[0]:<7}{t[1]:<3}{t[2]:<3}{eng(float(t[3]))}")
A(f'  <rect x="{x+4}" y="{y+2}" width="{w-8}" height="{h-4}" rx="6" fill="#f8fafc"/>')
for k,t in enumerate(rows):
    T(x+w*0.27,y+26+k*23.4,t,20,"#1a4f8a" if t[0]=="." else K,"start","600" if t[0]=="." else "400","Consolas, Courier New, monospace",' xml:space="preserve"')
# arrows
for j in (0,1):
    for i in (0,1):
        a=X[i]+CW+4; b=X[i+1]-5; yy=Y[j]+CH/2; L(f"M {a} {yy} H {b-12}","#4a5560",3.5); tri(b,yy,1)
ym=(Y[0]+CH+Y[1])/2; L(f"M {X[2]+CW/2} {Y[0]+CH+3} V {ym} H {X[0]+CW/2} V {Y[1]-14}","#4a5560",3.5)
q=X[0]+CW/2; A(f'  <path d="M {q-9} {Y[1]-17} L {q} {Y[1]-3} L {q+9} {Y[1]-17} z" fill="#4a5560"/>')
svg = os.path.join(OUT, "toolchain_flow_pictures.svg")
with open(svg, "w", encoding="utf-8", newline="\n") as fh:
    fh.write(f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img"
     aria-labelledby="title" font-family="'Segoe UI', 'Helvetica Neue', Helvetica, Arial, sans-serif">
  <title id="title">From layout to SPICE model with gds2palace, AWS Palace and snp2le: the L6n2 inductor</title>
'''+"\n".join(o)+"\n</svg>\n")
svg_to_png(svg, os.path.join(OUT, "toolchain_flow_pictures.png"), W, H)
