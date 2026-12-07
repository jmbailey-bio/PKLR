"""Render four figures from the deposited CSV tables."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen, rdDepictor
from PIL import Image
from io import BytesIO

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
TEAL = "#087c73"
BLUE = "#426899"
RUST = "#ae582e"
GRAY = "#52606c"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": "#233642",
        "xtick.color": "#33444d",
        "ytick.color": "#33444d",
        "legend.frameon": False,
    }
)


def read(file):
    return pd.read_csv(ROOT / file)


def save(fig, name, footer):
    fig.text(0.5, 0.025, footer, ha="center", va="bottom", color=GRAY, fontsize=9, linespacing=1.4)
    fig.savefig(OUT / name, dpi=300, facecolor="white")
    plt.close(fig)


def forest(ax, df, labels):
    y = np.arange(len(df))
    ax.axvline(0, lw=0.9, color=GRAY)
    ax.errorbar(
        df.effect, y, xerr=[df.effect - df.ci_lo, df.ci_hi - df.effect], fmt="o", color=TEAL, capsize=3
    )
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.13)


PATHLABELS = [
    "Glycolysis",
    "Erythroid heme",
    "Oxidative stress",
    "TLR4 / NF-κB",
    "Neutrophil",
    "Adhesion",
]


def genomics():
    g = read("geo_pklr_audit_results.csv").query('model=="paired"')
    v = read("pklr_genetic_variants.csv").query('record=="allele"')
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 5.8))
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.25, top=0.88, wspace=0.68)
    ax, b, c = axes
    v = v.assign(is_pep=v.structural_domain.str.contains("Phosphoenolpyruvate")).sort_values("position")
    y_v = np.arange(len(v))
    pep_m = v.is_pep.to_numpy()
    ax.scatter(v.position[pep_m], y_v[pep_m], c=TEAL, s=43, label="PEP-binding")
    ax.scatter(v.position[~pep_m], y_v[~pep_m], c=BLUE, s=43, label="C-terminal")
    ax.set_yticks(y_v, v.allele)
    ax.invert_yaxis()
    ax.set_xlabel("Erythrocyte PK residue")
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, -0.26), ncol=2, fontsize=8.3, columnspacing=0.8, handletextpad=0.3)
    ax.set_title("A.  ClinVar alleles", pad=12)
    b.set_title("B.  VOE − steady state", pad=12)
    for j, (f, color) in enumerate([("CD45", BLUE), ("CD71", RUST)]):
        d = g.query('family=="pathways" and fraction==@f')
        y = np.arange(len(d)) + (j - 0.5) * 0.22
        b.errorbar(
            d.effect,
            y,
            xerr=[d.effect - d.ci_lo, d.ci_hi - d.effect],
            fmt="o",
            ms=4,
            color=color,
            label=f,
            capsize=2,
        )
    b.set_yticks(np.arange(len(d)), PATHLABELS)
    b.invert_yaxis()
    b.axvline(0, color=GRAY, lw=0.8)
    b.set_xlabel("Pathway score difference")
    b.legend(loc="lower center", bbox_to_anchor=(0.5, -0.26), ncol=2, fontsize=9)
    c.set_title("C.  Hemin − PBS", pad=12)
    d = g.query(
        'fraction=="progenitors" and family=="lead_genes" and feature in ["PKLR","HBB","HBG1","HBG2","ALAS2","HMOX1","GPX1"]'
    ).dropna(subset=["effect"])
    forest(c, d, d.feature)
    c.set_xlabel("Difference in log₂ expression")
    save(
        fig,
        "fig1_pklr_genomics_geo.png",
        "Each donor contributes one within-donor difference. Bars give nominal 95% confidence intervals.\nPathway and gene families were adjusted separately within each cohort.",
    )


def faers():
    f = read("faers_pklr_results.csv")
    fig, ax = plt.subplots(1, 3, figsize=(12.6, 5.4))
    fig.subplots_adjust(left=0.105, right=0.975, top=0.86, bottom=0.25, wspace=0.75)
    a, b, c = ax
    d = f.query('section=="Coverage"')
    bars_a = a.barh(d.arm_a, d.a_pct, color=BLUE)
    for bar, val in zip(bars_a, d.a_pct):
        lbl = "0%" if val == 0 else (f"{val:.2f}%" if val >= 0.05 else f"{val:.3f}%")
        a.text(val + 0.18, bar.get_y() + bar.get_height() / 2, lbl, va="center", ha="left", fontsize=7.6, color="#233642")
    a.invert_yaxis()
    a.set_xlim(0, 10.0)
    a.set_xticks([0, 2, 4, 6, 8, 10])
    a.set_xlabel("Full-union reports missed (%)")
    a.set_title("A.  Generic-name coverage", pad=13)
    d = f.query(
        'arm_a=="AQVESME" and stratum=="all" and endpoint in ["PT_ALT_INCREASED","PT_AST_INCREASED","PT_DILI","COMP_HEPATOTOX","PT_INSOMNIA","PT_NAUSEA"]'
    )
    y = np.arange(len(d))
    ba = b.barh(y - 0.17, d.a_pct, height=0.33, color=TEAL, label="Aqvesme")
    bb = b.barh(y + 0.17, d.b_pct, height=0.33, color=BLUE, label="Pyrukynd")
    for bar, val in zip(ba, d.a_pct):
        lbl = "0%" if val == 0 else f"{val:.1f}%"
        b.text(val + 0.35, bar.get_y() + bar.get_height() / 2, lbl, va="center", ha="left", fontsize=6.8, color=TEAL)
    for bar, val in zip(bb, d.b_pct):
        lbl = "0%" if val == 0 else f"{val:.1f}%"
        b.text(val + 0.35, bar.get_y() + bar.get_height() / 2, lbl, va="center", ha="left", fontsize=6.8, color=BLUE)
    b.set_yticks(y, ["ALT ↑", "AST ↑", "DILI", "Liver cluster", "Insomnia", "Nausea"])
    b.invert_yaxis()
    b.set_xlim(0, 25.0)
    b.set_xticks([0, 5, 10, 15, 20, 25])
    b.set_xlabel("Reports with endpoint (%)")
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=8)
    b.set_title("B.  Explicit mitapivat brands", pad=13)
    d = f.query(
        'section=="Era comparison" and endpoint in ["PT_SICKLE_CELL_CRISIS","COMP_VOC_ACUTE_CHEST","FLAG_DEATH","PT_HAEMOLYSIS","COMP_STROKE_CEREBROVASC"]'
    )
    y = np.arange(len(d))
    c.errorbar(
        d.odds_ratio,
        y,
        xerr=[d.odds_ratio - d.ci_lo, d.ci_hi - d.odds_ratio],
        fmt="o",
        color=RUST,
        capsize=3,
    )
    c.set_xscale("log")
    c.axvline(1, lw=0.8, color=GRAY)
    c.set_yticks(y, ["Crisis PT", "Crisis / chest", "Fatal flag", "Hemolysis", "Stroke cluster"])
    c.invert_yaxis()
    c.set_xlabel("Post / pre reporting odds ratio")
    c.set_title("C.  Voxelotor withdrawal", pad=13)
    save(
        fig,
        "fig2_pklr_faers_forensics.png",
        "The brand comparison excludes dual-brand reports. Withdrawal eras follow initial FDA receipt dates.\nReport proportions use submitted-report denominators and depend on reporting practices.",
    )


def structure():
    s = read("pklr_pdb_sasa_summary.csv")
    it = s.query('site=="interface"')
    d = it.groupby("pdb", sort=True)[["unique1_pp", "unique2_pp", "shared_pp"]].mean()
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12.4, 5.7))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.87, bottom=0.25, wspace=0.67)
    left = np.zeros(len(d))
    for field, label, color in [
        ("unique1_pp", "Subunit 1", TEAL),
        ("unique2_pp", "Subunit 2", BLUE),
        ("shared_pp", "Shared", RUST),
    ]:
        a.barh(d.index, d[field], left=left, color=color, label=label)
        left += d[field].to_numpy()
    a.invert_yaxis()
    a.set_xlim(0, 100)
    a.set_xlabel("Free ligand surface buried (%)")
    a.legend(
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.14),
        fontsize=8,
        columnspacing=0.7,
        handlelength=1,
    )
    a.set_title("A.  Subunit burial", pad=12)
    sub = s.query('pdb=="14CK" and site in ["effector","interface"]')
    for site, col, label in [("interface", TEAL, "Mitapivat"), ("effector", RUST, "FBP")]:
        for j, pos in enumerate([384, 479, 486, 510]):
            dist = sub[sub.site == site][f"Rtype_{pos}_min_A"]
            b.scatter(
                dist,
                np.full(len(dist), j) + (0.12 if site == "interface" else -0.12),
                s=22,
                color=col,
                label=label if j == 0 else None,
            )
    b.set_yticks(np.arange(4), ["T384", "R479", "R486", "R510"])
    b.invert_yaxis()
    b.set_xlabel("Nearest heavy atoms (Å)")
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=8)
    b.set_title("B.  14CK mutation distances", pad=12)
    t = it.groupby("pdb").first()
    for metric, label, color in [
        ("global", "Monomer", BLUE),
        ("two_chain_interface", "Interface", TEAL),
    ]:
        c.scatter(
            t["2VGB_" + metric + "_rmsd_A"],
            np.arange(len(t)),
            s=28,
            color=color,
            label=label,
            zorder=3,
        )
    c.set_yticks(np.arange(len(t)), t.index)
    c.invert_yaxis()
    c.grid(axis="y", ls=":", alpha=0.30)
    c.set_xlabel("Cα RMSD to WT PK-R (Å)")
    c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=8)
    c.set_title("C.  Liver versus red cell PK", pad=12)
    save(
        fig,
        "fig3_pklr_pdb_2026_sasa.png",
        "Burial partitions average the deposited ligand copies in assembly 1. Shared surface is counted once.\nPanel B shows 14CK erythrocyte-numbered mutation distances using observed heavy atoms across the tetramer.",
    )


def chemistry():
    d = read("pklr_activator_candidates.csv")
    opt = d[d.compound.str.startswith("PKLR-OPT")]
    parent = d.query('compound=="WV2"').iloc[0]
    comp = d[~d.compound.str.startswith("PKLR-OPT") & (d.compound != "WV2")]
    fig = plt.figure(figsize=(12.2, 7.2))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.08,
        right=0.97,
        top=0.92,
        bottom=0.13,
        wspace=0.36,
        hspace=0.72,
        height_ratios=[0.90, 1.12],
    )
    a = fig.add_subplot(gs[0, 0])
    b = fig.add_subplot(gs[0, 1])
    a.scatter(comp.TPSA, comp.cLogP, c=GRAY, alpha=0.45, label="PDB/ChEMBL comparators")
    a.scatter(parent.TPSA, parent.cLogP, marker="D", c=RUST, zorder=4, label="Mitapivat (WV2)")
    a.scatter(opt.TPSA, opt.cLogP, c=TEAL, zorder=3, label="PKLR-OPT analogues (6; 4/5 overlap)")
    a.set_xlabel("Topological polar surface area (Å²)")
    a.set_ylabel("cLogP")
    a.legend(fontsize=7.6, loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=2, columnspacing=1.2)
    a.set_title("A.  Polarity and lipophilicity", pad=10)
    labels = [s.split("-")[-1] for s in opt.compound]
    b.bar(labels, opt.Fsp3, color=TEAL)
    b.axhline(parent.Fsp3, color=RUST, ls="--", label="Mitapivat")
    b.set_xlabel("PKLR-OPT analogue")
    b.set_ylabel("Fraction sp³ carbons")
    b.set_ylim(0, 1)
    b.legend(fontsize=8)
    b.set_title("B.  Carbon saturation", pad=11)
    panel = fig.add_subplot(gs[1, :])
    panel.axis("off")
    panel.set_title("C.  Substitutions at mitapivat C16", pad=16)
    sub = gs[1, :].subgridspec(2, 3, wspace=0.07, hspace=0.24)
    ref = Chem.MolFromSmiles(parent.smiles)
    rdCoordGen.AddCoords(ref)
    for j, (_, r) in enumerate(opt.iterrows()):
        ax = fig.add_subplot(sub[j // 3, j % 3])
        ax.axis("off")
        mol = Chem.MolFromSmiles(r.smiles)
        rdDepictor.GenerateDepictionMatching2DStructure(mol, ref)
        core = set(mol.GetSubstructMatch(ref))
        extras = [i for i in range(mol.GetNumAtoms()) if i not in core]
        drawer = Draw.rdMolDraw2D.MolDraw2DCairo(520, 195)
        drawer.drawOptions().fixedBondLength = 28
        drawer.drawOptions().rotate = 90
        drawer.DrawMolecule(
            mol, highlightAtoms=extras, highlightAtomColors={i: (0.67, 0.88, 0.83) for i in extras}
        )
        drawer.FinishDrawing()
        ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
        ax.set_title(r.compound, loc="left", fontsize=8, weight="bold", pad=2)
    save(
        fig,
        "fig4_pklr_activator_design.png",
        "Panel A shows 14 PDB/ChEMBL comparators (3 CCD pairs overlap), mitapivat, and 6 analogues (diastereomers PKLR-OPT-4/-5 share coordinates).\nGreen highlights show C16 substitutions on the parent scaffold. Parent-vector clearance gives no analogue-specific docking or safety proof.",
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    genomics()
    faers()
    structure()
    chemistry()
