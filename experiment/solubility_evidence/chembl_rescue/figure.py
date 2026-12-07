"""Plot the additional cohort's decisions, scaffold coverage and alternative top three."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw

HERE = Path(__file__).resolve().parent
TEAL = "#176a78"
RUST = "#a84729"
INK = "#22343a"


def make_figure():
    stages = pd.read_csv(HERE / "stage_counts.csv").set_index("stage")
    finalists = pd.read_csv(HERE / "finalist_comparison.csv")
    top = finalists[finalists.alternative_rank.le(3)].sort_values("alternative_rank")
    if len(top) != 3:
        raise ValueError("Expected three alternative finalists")
    plt.rcParams.update({"font.family": ["Malgun Gothic", "DejaVu Sans"], "font.size": 11,
                         "axes.unicode_minus": False, "text.color": INK, "axes.labelcolor": INK})
    fig = plt.figure(figsize=(12.4, 7.9), facecolor="white")
    outer = fig.add_gridspec(2, 1, left=.115, right=.97, top=.84, bottom=.065, hspace=.48,
                             height_ratios=[1,1.12])
    upper = outer[0].subgridspec(1, 2, width_ratios=[1.24,1], wspace=.34)
    left = fig.add_subplot(upper[0])
    left.set_title("추가 16,888개 중 단계별로 남은 분자", loc="left", fontsize=14, weight="bold", pad=12)
    bars = stages.loc[["input", "admet_solubility", "all_five", "scaffold_cap"], "alternative_added_n"]
    y = np.arange(len(bars))
    left.barh(y, bars, color=["#c4dadd", "#75aab0", TEAL, "#104950"], height=.51)
    for iy, n in enumerate(bars):
        left.text(n + bars.max()*.017, iy, f"{n:,}", va="center", fontsize=11, weight="bold")
    left.set_yticks(y, labels=["다시 평가", "용해도 통과", "ADMET 5종 통과", "골격 상한 적용"])
    left.invert_yaxis()
    left.set_xlim(0,bars.max()*1.19)
    left.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    left.set_xticks([0,5000,10000,15000,20000])
    left.set_xlabel("추가 모집단의 분자 수", fontsize=10)
    left.spines[["top", "right", "left"]].set_visible(False)
    left.tick_params(axis="y", length=0)
    right = fig.add_subplot(upper[1])
    right.set(xlim=(0,1),ylim=(0,1))
    right.axis("off")
    right.set_title("기존 후보까지 합친 두 선별 결과", loc="left", fontsize=14, weight="bold", pad=12)
    cols = [.01, .66, .98]
    for x, t, align in zip(cols, ["비교 항목", "원래 기준", "ESOL 생략"], ["left","right","right"]):
        right.text(x,.90,t,ha=align,transform=right.transAxes,fontsize=10,color="#455c64",weight="bold")
    order = [("재평가 모집단","input","n"), ("ADMET 5종 통과","all_five","n"),
             ("골격 상한 후 분자","scaffold_cap","n"), ("골격 상한 후 골격","scaffold_cap","scaffolds")]
    for i,(name,stage,field) in enumerate(order):
        y0=.72-i*.19
        right.axhline(y0+.11,xmin=.01,xmax=.98,color="#dfe7e8",lw=.8)
        right.text(cols[0],y0,name,transform=right.transAxes,va="center")
        for x,case in zip(cols[1:],["original","alternative"]):
            n=stages.loc[stage,f"{case}_{field}"]
            right.text(x,y0,f"{n:,}",transform=right.transAxes,ha="right",va="center",
                       color=TEAL if case=="alternative" else INK,weight="bold")
    lower = outer[1].subgridspec(1,3,wspace=.16)
    for i,(_,r) in enumerate(top.iterrows()):
        ax=fig.add_subplot(lower[i])
        ax.axis("off")
        mol=Chem.MolFromSmiles(r.smiles)
        if mol is None:
            raise ValueError(f"Invalid finalist structure {r.molecule_id}")
        img=Draw.MolToImage(mol,size=(600,295))
        structure = ax.inset_axes([0,.17,1,.67])
        structure.imshow(img)
        structure.axis("off")
        ax.set(xlim=(0,1),ylim=(0,1))
        ax.text(0,.95,f"{i+1}위   {r.molecule_id}",fontsize=13,weight="bold")
        tag="ESOL 단독 탈락군" if r.origin=="esol_only" else "기존 통과군"
        ax.text(0,.085,f"{tag}   ·   RF pIC₅₀ {r.predicted_pIC50:.3f}",
                color=RUST if r.origin=="esol_only" else TEAL,fontsize=10.5)
    fig.suptitle("용해도 선별 모델을 바꾸면 최종 3개가 달라지는가?",x=.045,y=.975,ha="left",
                 fontsize=21,weight="bold")
    fig.text(.045,.91,"ChEMBL 37   ·   RF 활성 순위, ADMET-AI 5종 기준, Ro5 및 골격당 최대 3개를 동일하게 적용",
             fontsize=11.5,color="#526973")
    fig.text(.115,.435,"ESOL을 생략한 대안 경로의 상위 3개 구조",fontsize=14,weight="bold")
    fig.text(.115,.032,"용해도 통과는 ADMET-AI 예측 ≥ 10 µM를 뜻한다. 구조별 RF 점수는 예측 활성이다.",
             fontsize=10,color="#526973")
    fig.savefig(HERE / "comparison.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    make_figure()
