"""Render the correlations and test-input sensitivity from verified CSV rows."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parent/"results"


def read(name):
    with (R/(name+".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    colors = ("#006957", "#395D9B", "#B14319")
    ink = "#182E40"
    plt.rcParams.update({"font.size":11, "font.family":"DejaVu Sans",
                         "text.color":ink, "axes.labelcolor":ink,
                         "axes.spines.top":False, "axes.spines.right":False,
                         "axes.spines.left":False, "axes.edgecolor":"#B8C6CF",
                         "xtick.color":ink, "ytick.color":ink})
    fig, (left,right) = plt.subplots(1,2,figsize=(12,5.15), layout="constrained")
    for ax in (left,right):
        ax.grid(axis="y",lw=.7,color="#DCE4EA")
        ax.axhline(0,color="#8396A5",lw=1.)
        ax.tick_params(axis="both",length=0,pad=7)
        ax.set_axisbelow(True)
    currents = [50,100,150,200,300]
    cor = {r["outcome"]:r for r in read("correlations")}
    for c,marker,(name,prefix,field) in zip(colors,"os^",[
        ("Voltage, within prep.","voltage","within_r"),
        ("Voltage, pooled","voltage","pooled_r"),
        ("CO FE, within prep.","fe_co","within_r")],strict=True):
        y = [float(cor[f"{prefix}_{j}"][field]) for j in currents]
        left.plot(currents,y,marker=marker,label=name,c=c,lw=2,ms=6)
    left.set(xticks=currents,ylim=(-.15,.83),yticks=[-.1,0,.2,.4,.6,.8],
             xlabel="CO₂ reduction current density (mA/cm²)",ylabel="Pearson r with HER voltage")
    left.set_title("A   Association across 327 electrodes",loc="left",pad=14,weight="bold")
    left.legend(frameon=False,fontsize=10,loc="center left",bbox_to_anchor=(.02,.59))

    raw = read("test_input_stress")
    grid = [0,1,2.5,5,10,15,20,30]
    for c,marker,(label,sub,n) in zip(colors,"os^",[
        ("UOFT","uoft",86),("All","all",116),("VSP","vsp",30)],strict=True):
        rec = {int(r["budget_uv"])/1000:float(r["worst_gain_mv"]) for r in raw
               if r["target"]=="five_current_mae" and r["subset"]==sub and int(r["preps"])==n}
        right.plot(grid,[rec[d] for d in grid],color=c,ms=6,lw=2,
                   marker=marker,label=f"{label} ({n} preps.)")
    right.set(xticks=range(0,31,5),xlabel="Bound per test HER reading (mV)",
              ylabel="Worst-case MAE reduction (mV)",ylim=(-30,25))
    right.set_title("B   Sensitivity of predicted voltage gaps",loc="left",pad=14,weight="bold")
    right.legend(frameon=False,fontsize=10,loc="lower left")
    fig.savefig(R/"voltage.png",dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
