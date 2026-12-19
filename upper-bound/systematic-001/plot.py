"""Optional descriptive plot and fit for the systematic construction."""
import csv
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, LogFormatterMathtext, NullFormatter

source = Path(__file__).with_name("table.tsv")
with source.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
d = np.array([int(row["d"]) for row in rows])
k = np.array([int(row["K_final"]) for row in rows])
exact = [Fraction(row["R_heu"]) for row in rows]
assert d.tolist() == list(range(8,48)) and k[-1] == 40706538
assert np.all(np.diff(k)>0) and all(a>b for a,b in zip(exact,exact[1:]))
for row, r in zip(rows,exact):
    assert (r.numerator*10**8+r.denominator-1)//r.denominator == int(row["R_heu_up"].replace(".", ""))
y = np.array(list(map(float, exact)))
z = np.log2(k)
fit = d >= 33
m,b = np.polyfit(d[fit],z[fit],1)
print(f"log2(K') = {m:.10f} d {b:+.10f}, growth factor = {2**m:.10f}")

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["DejaVu Serif"],
    "mathtext.fontset": "dejavuserif", "font.size": 10,
    "axes.linewidth": .7, "pdf.fonttype": 42, "axes.labelsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
})
fig, axs = plt.subplots(3,1,figsize=(6.25,7.7))
fig.subplots_adjust(left=.135,right=.985,bottom=.066,top=.985,hspace=.50)
color="#17486b"
fitcolor="#a65c30"
ticks=[8,15,20,25,30,35,40,47]

def dimaxis(ax, inset=False):
    ax.set_xlim(29.5,47.7) if inset else ax.set_xlim(7,48)
    ax.set_xticks([30,35,40,47] if inset else ticks)

def supportaxis(ax,inset=False):
    ax.set_xscale("log")
    ax.set_xlim(45000,5.3e7) if inset else ax.set_xlim(9,7e7)
    ax.set_xticks([1e5,1e6,1e7] if inset else [10**p for p in range(1,8)])
    ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax.xaxis.set_minor_formatter(NullFormatter())

def panel_mark(ax, letter):
    ax.text(-.13,1.025,f"({letter})",transform=ax.transAxes,fontsize=11,
            fontweight="bold",ha="left",va="bottom")

def frontier(ax,x,axis,xlabel,letter):
    ax.plot(x,y,"o-",color=color,lw=1.3,ms=3.0,mew=0)
    ax.set_ylim(4.249,4.292)
    ax.set_yticks([4.25,4.26,4.27,4.28,4.29])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_ylabel(r"$R_{\mathrm{heu}}(d)$")
    ax.set_xlabel(xlabel)
    axis(ax)
    ax.grid(axis="y",color=".89",lw=.55); ax.set_axisbelow(True)
    panel_mark(ax,letter)

    ins=ax.inset_axes([.51,.29,.465,.64])
    for sp in ins.spines.values():
        sp.set_visible(True); sp.set_color(".45"); sp.set_linewidth(.6)
    ins.plot(x[d>=30],y[d>=30],"o-",color=color,lw=1.0,ms=2.4,mew=0)
    ins.set_ylim(4.250672,4.250690)
    ins.set_yticks([4.250674,4.250680,4.250686])
    ins.yaxis.set_major_formatter(FormatStrFormatter("%.6f"))
    ins.tick_params(labelsize=7.5,length=2,pad=2)
    ins.grid(axis="y",color=".91",lw=.5); ins.set_axisbelow(True)
    axis(ins,True)
    ins.set_title(r"$30\leq d\leq47$",fontsize=8.5,pad=3)

frontier(axs[0],k,supportaxis,r"Support size $K'$","a")
frontier(axs[1],d,dimaxis,r"Initial dimension $d$","b")

ax=axs[2]
ax.plot(d,z,"o",color=color,ms=3.1,mew=0,label="Computed support sizes")
ax.plot(d,m*d+b,"--",color=fitcolor,lw=1.1,
        label="$"+f"{m:.4f}d{b:+.4f}"+r"$ (fit for $33\leq d\leq47$)")
dimaxis(ax)
ax.set_ylim(2.5,26.5); ax.set_yticks([5,10,15,20,25])
ax.set_xlabel(r"Initial dimension $d$"); ax.set_ylabel(r"$\log_2 K'$")
ax.grid(axis="y",color=".89",lw=.55); ax.set_axisbelow(True)
panel_mark(ax,"c")
ax.legend(loc="upper left",frameon=False,fontsize=8.4,handlelength=2.3)
fig.savefig("Systematic_Three_Panels.pdf",bbox_inches="tight",pad_inches=.04)
