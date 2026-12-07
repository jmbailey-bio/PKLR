"""Property hypotheses for assembly-mapped ligand substitutions and database comparators."""

import json
import math
from pathlib import Path
import subprocess
import gemmi
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors as D, Crippen, Lipinski, QED, rdFMCS, rdMolDescriptors as MD
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / ".cache"
CCDS = "WV2 07T WV6 WVB WVF WVO WVT WVX WW5 WWA WWD WWI".split()


def fetch(url, path):
    f = CACHE / path
    f.parent.mkdir(parents=True, exist_ok=True)
    if not f.exists():
        tmp = f.with_suffix(".partial")
        subprocess.run(["curl", "-fsSL", "--retry", "3", url, "-o", str(tmp)], check=True)
        tmp.replace(f)
    return f


def catalog(name):
    params = FilterCatalogParams()
    params.AddCatalog(getattr(params.FilterCatalogs, name))
    return FilterCatalog(params)


PAINS = catalog("PAINS")
BRENK = catalog("BRENK")

# Group-average ionization scenarios. Several heterocycles and coupled sites have poorly constrained pKa.
# Values for the matched functional classes from Dimorphite-DL, DOI 10.1186/s13321-019-0336-9.
RULES = [
    ("sulfonamide", "[NX3H1]-S(=O)=O", "acid", 7.9160),
    ("phenol", "[OX2H]-[c]", "acid", 7.0654),
    ("neutral_alcohol", "[OX2H]-[CX4]", "acid", 14.7804),
    ("aniline", "[NX3;!$(N-C=O);!$(N-S(=O)=O)]-[c]", "base", 3.8993),
    (
        "alkylamine",
        "[NX3;!$(N-C=[O,S,N]);!$(N-S(=O)=O);!$(N-[c,n]);!$(N-N);!$(N-C#N)]-[CX4]",
        "base",
        8.1591,
    ),
    ("aromatic_n", "[nH0;+0]", "base", 4.3535),
    ("aromatic_nh", "[nH;+0]", "acid", 7.17),
]


def properties(name, smiles, source):
    raw_mol = Chem.MolFromSmiles(smiles)
    canon_smiles = Chem.MolToSmiles(raw_mol)
    mol = Chem.MolFromSmiles(canon_smiles)
    logp = Crippen.MolLogP(mol)
    tpsa = MD.CalcTPSA(mol)
    rot = Lipinski.NumRotatableBonds(mol)
    seen = set()
    sites = []
    charge = Chem.GetFormalCharge(mol)
    loss = 0.0
    for group, smarts, kind, pka in RULES:
        for idx, *_ in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            if idx in seen:
                continue
            seen.add(idx)
            factor = pka - 7.4 if kind == "base" else 7.4 - pka
            charge += (1 if kind == "base" else -1) if factor > 0 else 0
            loss += math.log10(1 + 10**factor)
            sites.append(f"{idx}:{group}:{kind}:{pka}")
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    return dict(
        compound=name,
        source=source,
        smiles=canon_smiles,
        MW=D.MolWt(mol),
        cLogP=logp,
        LogD74_model=logp - loss,
        modeled_net_charge_pH74=charge,
        formal_charge_input=Chem.GetFormalCharge(mol),
        independent_sites=" | ".join(sites),
        TPSA=tpsa,
        HBD=Lipinski.NumHDonors(mol),
        HBA=Lipinski.NumHAcceptors(mol),
        RotB=rot,
        Fsp3=MD.CalcFractionCSP3(mol),
        QED=QED.qed(mol),
        AromaticRings=Lipinski.NumAromaticRings(mol),
        Pfizer_3_75=logp > 3 and tpsa < 75,
        Veber=tpsa <= 140 and rot <= 10,
        PAINS=len(PAINS.GetMatches(mol)),
        Brenk=len(BRENK.GetMatches(mol)),
        stereocenters=" | ".join(f"{idx}:{tag}" for idx, tag in centers),
        n_centers=len(centers),
    )


def attachment_template():
    path = fetch("https://files.rcsb.org/ligands/download/WV2.cif", "structures/WV2.cif")
    block = gemmi.cif.read(str(path)).sole_block()
    at = block.get_mmcif_category("_chem_comp_atom.")
    bonds = block.get_mmcif_category("_chem_comp_bond.")
    graph = Chem.RWMol()
    names = at["atom_id"]
    conf = Chem.Conformer(len(names))
    for j, (key, el) in enumerate(zip(names, at["type_symbol"])):
        atom = Chem.Atom("C" if key == "H13" else el.capitalize())
        graph.AddAtom(atom)
        conf.SetAtomPosition(j, [float(at["pdbx_model_Cartn_" + c + "_ideal"][j]) for c in "xyz"])
    types = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE}
    for a, b, t in zip(bonds["atom_id_1"], bonds["atom_id_2"], bonds["value_order"]):
        graph.AddBond(names.index(a), names.index(b), types[t.upper()])
    assert graph.GetBondBetweenAtoms(names.index("C16"), names.index("H13"))
    graph.GetAtomWithIdx(names.index("C16")).SetAtomMapNum(1)
    graph.GetAtomWithIdx(names.index("H13")).SetAtomMapNum(2)
    graph.AddConformer(conf)
    mol = graph.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignAtomChiralTagsFromStructure(mol)
    mol = Chem.RemoveHs(mol)
    # Preserve only stereo at the newly differentiated C16, discard spurious conformational nitrogen centers.
    for a in mol.GetAtoms():
        if a.GetAtomMapNum() != 1:
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    text = Chem.MolToSmiles(mol)
    assert "[CH3:2]" in text and ":1]" in text
    return text


def main():
    rows = []
    for c in CCDS:
        url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{c}"
        data = json.loads(fetch(url, "structures/" + c + ".json").read_text())
        rows.append(properties(c, data["rcsb_chem_comp_descriptor"]["SMILES_stereo"], url))
    for name in ["etavopivat", "tebapivat", "voxelotor"]:
        url = "https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__iexact=" + name
        candidates = json.loads(fetch(url, name + ".json").read_text())["molecules"]
        (m,) = [c for c in candidates if c["pref_name"].casefold() == name]
        rows.append(
            properties(
                name, m["molecule_structures"]["canonical_smiles"], "ChEMBL " + m["molecule_chembl_id"]
            )
        )
    rays = pd.read_csv(ROOT / "pklr_pdb_atom_sasa.csv")
    host = rays.query('pdb=="14CK" and ligand=="WV2" and atom=="C16" and hydrogen=="H13"')
    assert len(host) == 2 and host.ray.eq("PASS_CLEAR").all() and host.bound_sasa.ge(5).all()
    template = attachment_template()
    parent = Chem.MolFromSmiles(rows[0]["smiles"])
    for i, group in enumerate(["CO", "CCO", "C(CO)(CO)", "[C@H](O)CO", "[C@@H](O)CO", "CNC(=O)C"], 1):
        mol = Chem.MolFromSmiles(template.replace("[CH3:2]", group))
        for a in mol.GetAtoms():
            a.SetAtomMapNum(0)
        smi = Chem.MolToSmiles(mol)
        mcs = rdFMCS.FindMCS(
            [parent, mol],
            matchChiralTag=True,
            bondCompare=rdFMCS.BondCompare.CompareOrderExact,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            timeout=15,
        )
        assert not mcs.canceled and mcs.numAtoms == parent.GetNumHeavyAtoms()
        row = properties(f"PKLR-OPT-{i}", smi, "14CK:WV2 C16/H13")
        row.update(
            anchor_atom="C16",
            parent_vector="C16-H13",
            MCS_atoms=mcs.numAtoms,
            minimum_clearance_A=host[["d15", "d30", "d45"]].min().min(),
            minimum_anchor_sasa=host.bound_sasa.min(),
        )
        assert row["n_centers"] > 0 and "?" not in row["stereocenters"]
        assert (
            row["PAINS"] == row["Brenk"] == 0
            and row["Veber"]
            and 90 <= row["TPSA"] <= 125
            and row["cLogP"] < rows[0]["cLogP"]
            and row["Fsp3"] > rows[0]["Fsp3"]
        ), (i, row)
        rows.append(row)
    out = pd.DataFrame(rows)
    assert out.smiles.is_unique
    out.to_csv(ROOT / "pklr_activator_candidates.csv", index=False, float_format="%.6f")


if __name__ == "__main__":
    main()
