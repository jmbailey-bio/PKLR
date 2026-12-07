"""Solvent accessibility in biological assembly 1. Residue keys use erythrocyte P30613 numbering."""

from pathlib import Path
import subprocess
from collections import defaultdict
import gemmi
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / ".cache" / "structures"
IDS = [f"14C{x}" for x in "KLMNOPQRSTUV"] + ["2VGB", "2VGF", "2VGG", "2VGI"]
CCD = "WV2 07T WV6 WVB WVF WVO WVT WVX WW5 WWA WWD WWI".split()
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "SE": 1.90}
n = np.arange(160)
z = 1 - 2 * (n + 0.5) / len(n)
theta = np.pi * (3 - np.sqrt(5)) * n
SPHERE = np.stack([np.sqrt(1 - z * z) * np.cos(theta), np.sqrt(1 - z * z) * np.sin(theta), z], axis=1)


def cached(url, name):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / name
    if not f.exists():
        tmp = f.with_suffix(".partial")
        subprocess.run(["curl", "-fsSL", "--retry", "3", url, "-o", str(tmp)], check=True)
        tmp.replace(f)
    return f


def table(b, cat):
    d = b.get_mmcif_category(cat)
    return [dict(zip(d, r)) for r in zip(*d.values())]


def fit(x, y):
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    sign = np.linalg.det(u @ vt)
    rotation = u @ np.diag([1, 1, np.sign(sign)]) @ vt
    return rotation, np.sqrt(
        np.mean(np.sum(((x - x.mean(0)) @ rotation - (y - y.mean(0))) ** 2, axis=1))
    )


def canonical_map(b):
    refs = {r["id"]: r.get("pdbx_db_isoform") for r in table(b, "_struct_ref.")}
    mapping = {}
    for r in table(b, "_struct_ref_seq."):
        start, end = int(r["seq_align_beg"]), int(r["seq_align_end"])
        for i in range(start, end + 1):
            p = int(r["db_align_beg"]) + i - start
            if refs[r["ref_id"]] == "P30613-2":
                if p <= 2:
                    continue
                p += 31  # UniProt P30613 isoform L replaces canonical 1..33 by ME.
            mapping[i] = p
    return mapping


def atoms(res):
    # One consistent alternate per residue, prioritizing summed occupancy.
    from collections import Counter

    weights = Counter()
    for a in res:
        if a.altloc != "\x00":
            weights[a.altloc] += a.occ
    alt = sorted(weights, key=lambda k: (-weights[k], k))[0] if weights else ""
    return [a for a in res if not a.is_hydrogen() and a.occ > 0 and a.altloc in ("\x00", alt)]


def xyz(a):
    return np.array([a.pos.x, a.pos.y, a.pos.z])


def ray_directions(comp, names, points):
    b = gemmi.cif.read(
        str(cached(f"https://files.rcsb.org/ligands/download/{comp}.cif", comp + ".cif"))
    ).sole_block()
    ideal = {
        r["atom_id"]: np.array([float(r["pdbx_model_Cartn_" + c + "_ideal"]) for c in "xyz"])
        for r in table(b, "_chem_comp_atom.")
    }
    graph = defaultdict(set)
    for r in table(b, "_chem_comp_bond."):
        a, h = r["atom_id_1"], r["atom_id_2"]
        graph[a].add(h)
        graph[h].add(a)
    observed = dict(zip(names, points))
    out = defaultdict(list)
    for a in names:
        # Locally align the bonded frame. For one heavy neighbor include its neighbors to resolve roll.
        neighbors = sorted(graph[a] & observed.keys())
        frame = [a] + neighbors
        if len(frame) < 3 and neighbors:
            frame += sorted((graph[neighbors[0]] & observed.keys()) - set(frame))
        if len(frame) < 3:
            continue
        rot, _ = fit(np.array([ideal[k] for k in frame]), np.array([observed[k] for k in frame]))
        for h in sorted(graph[a]):
            if h.startswith("H"):
                v = (ideal[h] - ideal[a]) @ rot
                out[a].append((h, v / np.linalg.norm(v)))
    return out


def analyze(pid):
    b = gemmi.cif.read(
        str(cached(f"https://files.rcsb.org/download/{pid}.cif.gz", pid + ".cif.gz"))
    ).sole_block()
    s = gemmi.make_structure_from_block(b)
    assembly = next(a for a in s.assemblies if a.name == "1")
    m = gemmi.make_assembly(assembly, s[0], gemmi.HowToNameCopiedChain.AddNumber)
    mapping = canonical_map(b)
    ca = defaultdict(dict)
    aa = []
    ligands = []
    for chain in m:
        for r in chain:
            if r.entity_type == gemmi.EntityType.Polymer:
                p = mapping.get(r.label_seq)
                for a in atoms(r):
                    aa.append(
                        (xyz(a), a.element.name.upper(), chain.name, r.seqid.num, p, r.name, a.name)
                    )
                    if p and a.name == "CA":
                        ca[chain.name][p] = xyz(a)
            elif r.name in CCD + ["FBP", "OXL", "PGA"]:
                ligands.append((chain.name, r))
    assert len(ca) == 4 and assembly.oligomeric_details.lower() == "tetrameric"
    xyzp = np.array([a[0] for a in aa])
    tree = cKDTree(xyzp)
    rs = np.array([RADII[a[1]] + 1.4 for a in aa])
    chains = list(ca)
    summary = []
    atomrows = []
    residues = []
    pockets = defaultdict(set)
    for chain, r in ligands:
        comp = r.name
        lig = atoms(r)
        pos = np.array([xyz(a) for a in lig])
        els = [a.element.name.upper() for a in lig]
        names = [a.name for a in lig]
        radii = np.array([RADII[e] + 1.4 for e in els])
        site = {"FBP": "effector", "OXL": "catalytic", "PGA": "catalytic"}.get(comp, "interface")
        base = dict(pdb=pid, ligand=comp, chain=chain, site_number=r.seqid.num, site=site)
        rays = ray_directions(comp, names, pos) if comp in ("WV2", "WVO") else {}
        hits = tree.query_ball_point(pos, 8.5)
        chain_burial = np.zeros(4)
        store = []
        contacts = defaultdict(list)
        for j, (a, near) in enumerate(zip(lig, hits)):
            shell = pos[j] + SPHERE * radii[j]
            other = np.arange(len(lig)) != j
            accessible = (cdist(shell, pos[other]) >= radii[other]).all(1)
            near = np.array(near, dtype=int)
            d = cdist(shell, xyzp[near])
            block = d < rs[near]
            mask = np.array(
                [np.any(block[:, [aa[k][2] == c for k in near]], axis=1) & accessible for c in chains]
            )
            scale = 4 * np.pi * radii[j] ** 2 / len(SPHERE)
            chain_burial += mask.sum(1) * scale
            ds = np.linalg.norm(xyzp[near] - pos[j], axis=1)
            for k, dist in zip(near[ds <= 5], ds[ds <= 5]):
                _, el, c, num, p, amino, at = aa[k]
                contacts[(c, num, p, amino)].append(
                    (dist, a.name, at, els[j] in ("N", "O") and el in ("N", "O") and dist <= 3.5)
                )
                if p:
                    pockets[site].add(p)
            store.append((accessible, mask, scale))
            full = (accessible & ~mask.any(0)).sum() * scale
            row = dict(
                **base,
                atom=a.name,
                element=els[j],
                free_sasa=accessible.sum() * scale,
                bound_sasa=full,
                nearest_protein_A=tree.query(pos[j])[0],
                occupancy=a.occ,
                b_iso=a.b_iso,
            )
            for h, v in rays.get(a.name, []):
                probes = pos[j] + np.array([1.5, 3.0, 4.5])[:, None] * v
                clear = tree.query(probes)[0]
                # Preserve each candidate vector, including the three independent clearances.
                data = dict(
                    **row,
                    hydrogen=h,
                    d15=clear[0],
                    d30=clear[1],
                    d45=clear[2],
                    ray="PASS_CLEAR" if min(clear) >= 2.2 else "FAIL_CLASH",
                )
                atomrows.append(data)
            if not rays.get(a.name):
                atomrows.append(row)
        order = sorted(range(4), key=lambda i: (-chain_burial[i], chains[i]))
        i, k = order[:2]
        free = delta = unique1 = unique2 = shared = rest = 0.0
        for accessible, mask, scale in store:
            free += accessible.sum() * scale
            delta += mask.any(0).sum() * scale
            unique1 += (mask[i] & ~mask[k]).sum() * scale
            unique2 += (mask[k] & ~mask[i]).sum() * scale
            shared += (mask[i] & mask[k]).sum() * scale
            rest += (mask.any(0) & ~(mask[i] | mask[k])).sum() * scale
        assert np.isclose(delta, unique1 + unique2 + shared + rest)
        row = dict(
            **base,
            resolution_A=s.resolution,
            release=min(b.find_values("_pdbx_audit_revision_history.revision_date")),
            asu_polymers=sum(bool(len(c.get_polymer())) for c in s[0]),
            assembly_polymers=len(ca),
            operators=",".join(op.name for g in assembly.generators for op in g.operators),
            subunit1=chains[i],
            subunit2=chains[k],
            free_sasa=free,
            delta_sasa=delta,
            bound_sasa=free - delta,
            burial_pct=100 * delta / free,
            unique1_pp=100 * unique1 / free,
            unique2_pp=100 * unique2 / free,
            shared_pp=100 * shared / free,
            other_pp=100 * rest / free,
            clash_pairs=sum(x[0] < 2.2 for vals in contacts.values() for x in vals),
            polar_pairs=sum(x[3] for vals in contacts.values() for x in vals),
        )
        for p in (486, 479, 384, 510):
            coords = [a[0] for a in aa if a[4] == p]
            if coords:
                row[f"Rtype_{p}_min_A"] = cdist(coords, pos).min()
        summary.append(row)
        for (c, num, p, amino), v in sorted(contacts.items()):
            nearest = min(v)
            residues.append(
                dict(
                    **base,
                    protein_chain=c,
                    author_number=num,
                    erythrocyte_number=p,
                    residue=amino,
                    nearest_A=nearest[0],
                    ligand_atom=nearest[1],
                    protein_atom=nearest[2],
                    polar_pairs=sum(x[3] for x in v),
                )
            )
    return summary, atomrows, residues, ca, pockets


def align_chain_labels(ca, template):
    # Fix chain A first to avoid arbitrary permutation between symmetry-equivalent active sites.
    a = sorted(ca)[0]
    b = sorted(template)[0]
    idx = sorted(ca[a].keys() & template[b].keys())
    x = np.stack([ca[a][p] for p in idx])
    y = np.stack([template[b][p] for p in idx])
    rot, _ = fit(x, y)
    chains = sorted(ca)
    refs = sorted(template)
    cost = np.empty((len(chains), len(refs)))
    for i, c in enumerate(chains):
        for j, r in enumerate(refs):
            common = sorted(ca[c].keys() & template[r].keys())
            mobile = np.stack([ca[c][p] for p in common])
            fixed = np.stack([template[r][p] for p in common])
            cost[i, j] = np.mean(np.sum(((mobile - x.mean(0)) @ rot + y.mean(0) - fixed) ** 2, axis=1))
    ci, ri = linear_sum_assignment(cost)
    return {refs[j]: ca[chains[i]] for i, j in zip(ci, ri)}


def main():
    data = {pid: analyze(pid) for pid in IDS}
    common_chains = {pid: align_chain_labels(item[3], data["14CK"][3]) for pid, item in data.items()}
    site_keys = {
        (r["protein_chain"], r["erythrocyte_number"])
        for r in data["14CK"][2]
        if r["ligand"] == "WV2" and r["chain"] == "A1" and r["erythrocyte_number"]
    }
    summary = []
    atoms_out = []
    pockets_out = []
    for pid, (rows, a, rr, ca, pockets) in data.items():
        # First author chain in each assembly, with a common site definition taken from 14CK.
        mobile = ca[sorted(ca)[0]]
        for ref in ["14CK", "2VGB", "2VGF", "2VGG", "2VGI"]:
            pairs = [
                (common_chains[pid][c][p], common_chains[ref][c][p])
                for c, p in sorted(site_keys)
                if p in common_chains[pid][c] and p in common_chains[ref][c]
            ]
            mx, fx = map(np.stack, zip(*pairs))
            _, rms = fit(mx, fx)
            for row in rows:
                row[f"{ref}_two_chain_interface_rmsd_A"] = rms
                row[f"{ref}_two_chain_interface_ca_n"] = len(pairs)
            refca = data[ref][3]
            fixed = refca[sorted(refca)[0]]
            common = mobile.keys() & fixed.keys()
            for site, subset in {"global": common, **data["14CK"][4]}.items():
                keys = sorted(common & subset)
                if len(keys) < 3:
                    continue
                _, rmsd = fit(np.array([mobile[p] for p in keys]), np.array([fixed[p] for p in keys]))
                for row in rows:
                    row[f"{ref}_{site}_ca_n"] = len(keys)
                    row[f"{ref}_{site}_rmsd_A"] = rmsd
        summary.extend(rows)
        atoms_out.extend(a)
        pockets_out.extend(rr)
    for name, rows in [("summary", summary), ("atom_sasa", atoms_out), ("pocket_residues", pockets_out)]:
        filename = "pklr_pdb_sasa_summary.csv" if name == "summary" else f"pklr_pdb_{name}.csv"
        pd.DataFrame(rows).to_csv(ROOT / filename, index=False)


if __name__ == "__main__":
    main()
