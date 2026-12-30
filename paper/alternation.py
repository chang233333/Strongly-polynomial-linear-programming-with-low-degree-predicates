"""Draw the alternating path and the ordered minor in Figure 1."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle, Rectangle

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm",
                     "pdf.fonttype": 42, "font.size": 11})
fig = plt.figure(figsize=(6.03, 1.82))
ax = fig.add_axes([0, 0, 1, 1])
ax.set(xlim=(0, 6.03), ylim=(0, 1.82), aspect="equal")
ax.axis("off")
blue, green, rust = "#153c5d", "#006867", "#a54615"
def txt(x, y, s, c=blue, fs=11):
    ax.text(x, y, s, ha="center", va="center", color=c, fontsize=fs)
def edge(a, b, col, shrink=11, curve=0, dashed=False):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9,
                 color=col, linewidth=1.4, shrinkA=shrink, shrinkB=shrink,
                 connectionstyle=f"arc3,rad={curve}", linestyle="--" if dashed else "-"))
xs=[0.24, 0.91, 1.58, 2.25, 2.92, 3.59]
y=0.55
edge((xs[0],y),(xs[-1],y),rust,12,-0.43,True)
txt(1.91, 1.52, r"candidate $\mathsf{B}$ chord", rust, 9.5)
for j, x in enumerate(xs):
    col=green if j%2 else blue
    ax.add_patch(Circle((x,y),0.143,facecolor="#ffffff",edgecolor=col,lw=1))
    txt(x, y, "$"+("t" if j%2 else "p")+"_"+str(j//2+1)+"$",col,11)
    if j:
        edge((xs[j-1],y),(x,y),col)
        txt(x-0.335,0.265,r"$\mathsf{B}$" if j%2 else r"$\mathsf{A}$",col,10)
cell=.376
x0,y0=4.57,1.19
for i in range(3):
    txt(x0+i*cell,y0+.4,rf"$t_{i+1}$",green)
    txt(x0-.38,y0-i*cell,rf"$p_{i+1}$")
    for j in range(3):
        x,y=x0+j*cell, y0-i*cell
        fill="#d6efeb" if i==j else "#f9e6d9" if i<j else "#f1f3f5"
        ax.add_patch(Rectangle((x-cell/2,y-cell/2),cell,cell,facecolor=fill,
                               edgecolor="white",lw=1))
        txt(x,y,"$H_{"+str(i+1)+str(j+1)+"}$",green if i==j else rust if i<j else blue,10)
ax.add_patch(Rectangle((x0+1.5*cell+.012,y0-cell/2+.012),cell-.024,cell-.024,
                       edgecolor=rust,facecolor="none",lw=1.1))
fig.savefig(Path(__file__).with_suffix(".pdf"),metadata={"Creator":"Matplotlib",
            "Title":"Alternating path and ordered minor","Author":"Shuming Chang"})
