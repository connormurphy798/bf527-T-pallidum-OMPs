import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

CYAN="#0cc0df"; RED="#ff5757"; CYAN_D="#0a93aa"; RED_D="#d93f3f"; INK="#111111"; MUTE="#555555"
plt.rcParams["font.family"]="sans-serif"  # change to "Poppins" if you have it installed
h56=[("CsgD",26,36,"-"),("NifA",58,73,"+"),("RhaS",80,95,"-"),("SpoIIID",104,113,"+"),("MetR",132,144,"+"),
     ("PucR",165,175,"-"),("Spo0A",201,212,"-"),("DesT",228,243,"-"),("PrrA",251,259,"+"),("PurR",256,271,"+"),
     ("ArgR",266,281,"-"),("Mta",284,305,"+"),("YedW",307,324,"+"),("YedW",307,324,"-"),("CusR",308,323,"+"),
     ("CusR",308,323,"-"),("NikR",307,331,"-"),("GltC",315,329,"+"),("ToxR",318,327,"+"),("ToxT",318,330,"+")]
h58=[("ComA",105,120,"-"),("PtxR",145,154,"+"),("PtxR",145,154,"-"),("PtxR",206,215,"+"),("AmrZ",216,229,"-"),
     ("PrrA",237,245,"+"),("PtxR",244,253,"-")]
OFF=390
def build(hits,off,win):
    out=[]
    for n,s,e,st in hits:
        inside = (s>=301) if win==56 else (e<200)      # inside a gene's coding sequence
        out.append(dict(name=n,st=st,true=off+(s+e)/2,wm=min(max(e-s+1,10),24),wl=5.4*len(n)+8,
                        ins=inside,col=CYAN if win==56 else RED,cold=CYAN_D if win==56 else RED_D))
    return out
L=build(h56,0,56); R=build(h58,OFF,58)

def cluster(items):
    """merge near-identical positions onto ONE shared dotted line"""
    items.sort(key=lambda d:d["true"]); cid=-1; first=None; groups=[]
    for d in items:
        if first is None or d["true"]-first>10:
            cid+=1; first=d["true"]; groups.append([])
        groups[-1].append(d)
    for g in groups:
        x=sum(d["true"] for d in g)/len(g)
        for d in g: d["x"]=x; d["cid"]=id(g)
    return items,groups

def assign_rows(items):
    rows=[]
    for d in items:
        f=max(d["wl"],d["wm"])/2+3
        for r,occ in enumerate(rows):
            if all(abs(d["x"]-o)>f+of for o,of in occ):
                occ.append((d["x"],f)); d["row"]=r; break
        else:
            rows.append([(d["x"],f)]); d["row"]=len(rows)-1
    return len(rows)

groups_all={}
def prep(items):
    items,g=cluster(items); n=assign_rows(items); return items,g,n
p1,g_p1,np1=prep([d for d in L if d["st"]=="+"]); p2,g_p2,np2=prep([d for d in R if d["st"]=="+"])
m1,g_m1,nm1=prep([d for d in L if d["st"]=="-"]); m2,g_m2,nm2=prep([d for d in R if d["st"]=="-"])
plus=p1+p2; minus=m1+m2; gplus=g_p1+g_p2; gminus=g_m1+g_m2
NP=max(np1,np2); NM=max(nm1,nm2)

ROW=1.75; MH=0.78
TOP=2.05+(NP-1)*ROW+1.5; BOT=-2.7-(NM-1)*ROW-1.4
fig,ax=plt.subplots(figsize=(16,0.4*(TOP-BOT+2.2)),dpi=200)
ax.set_xlim(-25,785); ax.set_ylim(BOT-1.3,TOP+1.2); ax.axis("off")

ax.add_patch(Polygon([(301,0.1),(559,0.1),(589,0.65),(559,1.2),(301,1.2)],color=CYAN,lw=0,zorder=2))
ax.text(445,0.65,"TP0856",ha="center",va="center",fontsize=17,fontweight="bold",color=INK,zorder=3)
ax.add_patch(Rectangle((691,0.1),62,1.1,color=RED,lw=0,zorder=2))
ax.text(722,0.65,"TP0858",ha="center",va="center",fontsize=12.5,fontweight="bold",color=INK,zorder=3)
for x0,base in [(0,934424),(OFF,935710)]:
    ax.plot([x0+1,x0+351],[0,0],color="black",lw=7,solid_capstyle="butt",zorder=3)
    for p in (1,101,201,301,351):
        ax.plot([x0+p,x0+p],[0,-0.5],color="black",lw=7,solid_capstyle="butt",zorder=3)
        ax.text(x0+p,-0.8,f"{base+p:,}",ha="center",va="top",fontsize=11.5,color=INK,zorder=6,bbox=dict(fc="white",ec="none",pad=1.2))
ax.text(371,-1.75,"axis break",ha="center",va="top",fontsize=9.5,color=MUTE,style="italic")

def hourglass(x,y,w,col,alpha):
    h=MH
    ax.add_patch(Polygon([(x-w/2,y+h/2),(x+w/2,y+h/2),(x+w*0.12,y),(x+w/2,y-h/2),(x-w/2,y-h/2),(x-w*0.12,y)],
                         color=col,alpha=alpha,lw=0,zorder=5))
LS=(0,(1.2,2.2))
# ONE dotted line per cluster
for g in gplus:
    top=max(2.05+d["row"]*ROW for d in g)
    ax.plot([g[0]["x"]]*2,[top-MH/2,0.05],color=g[0]["cold"],lw=1.5,ls=LS,zorder=4)
for g in gminus:
    bot=min(-2.7-d["row"]*ROW for d in g)
    ax.plot([g[0]["x"]]*2,[bot+MH/2,-0.05],color=g[0]["cold"],lw=1.5,ls=LS,zorder=1)
for d in plus:
    y=2.05+d["row"]*ROW
    hourglass(d["x"],y,d["wm"],d["col"],0.45 if d["ins"] else 1.0)
    ax.text(d["x"],y+MH/2+0.12,d["name"],ha="center",va="bottom",fontsize=11.5,fontweight="bold",color=INK,zorder=6,bbox=dict(fc="white",ec="none",pad=0.8))
for d in minus:
    y=-2.7-d["row"]*ROW
    hourglass(d["x"],y,d["wm"],d["col"],0.45 if d["ins"] else 1.0)
    ax.text(d["x"],y-MH/2-0.12,d["name"],ha="center",va="top",fontsize=11.5,fontweight="bold",color=INK,zorder=6,bbox=dict(fc="white",ec="none",pad=0.8))

ax.text(380,TOP+0.5,"Positive Strand of Match",ha="center",va="center",fontsize=16,color=INK)
ax.text(380,BOT-0.4,"Negative Strand of Match",ha="center",va="center",fontsize=16,color=INK)
for i,(c,a,t) in enumerate([(CYAN,1,"match in TP0856 window"),(RED,1,"match in TP0858 window"),("#888888",0.45,"transparent = inside a gene")]):
    ax.add_patch(Rectangle((-20,TOP+0.3-i*0.8),12,0.5,color=c,alpha=a,lw=0)); ax.text(-3,TOP+0.55-i*0.8,t,va="center",fontsize=11,color=MUTE)
ax.text(785,BOT-0.4,"27 FIMO matches, p < 0.0001  ·  NC_021490.2 (Nichols)",ha="right",va="center",fontsize=10,color=MUTE)
fig.savefig("fig11_transparent_shared_lines.png",bbox_inches="tight",facecolor="white")
print(len(plus),len(minus),NP,NM,len(gplus),len(gminus))
