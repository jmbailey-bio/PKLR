"""Paired human erythroid expression and allele-level PKLR evidence audit."""

import csv
import gzip
import json
import re
import subprocess
import tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.linalg import qr

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / ".cache"
PATHWAYS = {
    "Glycolysis_PKLR_ATP": "PKLR PKM HK1 PFKL PGK1 BPGM",
    "Erythroid_Heme_Globin": "HBB HBA1 HBA2 HBG1 HBG2 ALAS2 AHSP",
    "Hemolysis_Oxidative_Stress": "HMOX1 NQO1 SOD1 CAT GPX1 GCLC",
    "Sterile_Inflammation_TLR4_NFkB": "TLR4 MYD88 NFKB1 RELA TNF IL1B",
    "Neutrophil_GCSF_VasoOcclusion": "CSF3 CSF3R S100A8 S100A9 MPO ELANE",
    "Endothelial_Adhesion_Coagulation": "SELP SELPLG VCAM1 ICAM1 VWF F3",
}
LEADS = "PKLR PKM HK1 BPGM HBB HBG1 HBG2 ALAS2 HMOX1 NQO1 GCLC GPX1 TLR4 NFKB1 TNF IL1B CSF3 CSF3R S100A8 MPO SELP VCAM1 ICAM1 VWF".split()
VIDS = [
    "1513",
    "1511",
    "618827",
    "1510",
    "1507",
    "983093",
    "1509",
    "1456959",
    "1324923",
    "1469002",
    "1163643",
    "1516",
]
EUTIL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def fetch(url, filename, extra=()):
    f = CACHE / filename
    f.parent.mkdir(parents=True, exist_ok=True)
    if not f.exists():
        tmp = f.with_suffix(".partial")
        subprocess.run(["curl", "-fsSL", "--retry", "3", *extra, url, "-o", str(tmp)], check=True)
        tmp.replace(f)
    return f


def genetics():
    uni = json.loads(fetch("https://rest.uniprot.org/uniprotkb/P30613.json", "uniprot.json").read_text())
    pf = json.loads(
        fetch(
            "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/P30613/", "pfam-entries.json"
        ).read_text()
    )["results"]
    cath = json.loads(
        fetch(
            "https://www.ebi.ac.uk/interpro/api/entry/cathgene3d/protein/uniprot/P30613/", "cath.json"
        ).read_text()
    )["results"]
    clin = json.loads(
        fetch(
            EUTIL + "esummary.fcgi?db=clinvar&retmode=json&id=" + ",".join(VIDS), "selected_clinvar.json"
        ).read_text()
    )["result"]
    label = json.loads(
        fetch(
            "https://api.fda.gov/drug/label.json?search=openfda.brand_name.exact:%22PYRUKYND%22&limit=1",
            "pyr.json",
        ).read_text()
    )["results"][0]
    assert "p.R479H" in " ".join(label["clinical_studies"])
    rows = []
    for id in ("ENSG00000143627", "ENSG00000244734"):
        query = (
            '{target(ensemblId:"'
            + id
            + '"){id approvedSymbol associatedDiseases(page:{size:10,index:0}){rows{score disease{id name}}}}}'
        )
        ot = json.loads(
            fetch(
                "https://api.platform.opentargets.org/api/v4/graphql",
                id + ".json",
                ["-H", "Content-Type: application/json", "--data", json.dumps({"query": query})],
            ).read_text()
        )["data"]["target"]
        for rank, e in enumerate(ot["associatedDiseases"]["rows"], 1):
            rows.append(
                dict(
                    record="association",
                    ensembl_id=id,
                    gene=ot["approvedSymbol"],
                    rank=rank,
                    disease=e["disease"]["name"],
                    disease_id=e["disease"]["id"],
                    score=e["score"],
                )
            )
    for vid in VIDS:
        v = clin[vid]
        title = v["title"]
        hgvs, orig, n, alt = re.fullmatch(
            r"NM_000298\.6\(PKLR\):(c\.\S+) \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title
        ).groups()
        import gemmi

        aa = gemmi.find_tabulated_residue(orig.upper()).one_letter_code
        to = "*" if alt == "Ter" else gemmi.find_tabulated_residue(alt.upper()).one_letter_code
        pos = int(n)
        assert uni["sequence"]["value"][pos - 1] == aa
        feats = [
            x
            for x in uni["features"]
            if x["type"] == "Natural variant"
            and x["location"]["start"]["value"] == pos
            and x.get("alternativeSequence", {}).get("originalSequence") == aa
            and to in x.get("alternativeSequence", {}).get("alternativeSequences", [])
        ]
        dbs = [
            x["db_id"]
            for e in v["variation_set"]
            for x in e["variation_xrefs"]
            if x["db_source"] == "dbSNP"
        ]
        domains = []
        for e in pf:
            for loc in e["proteins"][0]["entry_protein_locations"]:
                for x in loc["fragments"]:
                    if x["start"] <= pos <= x["end"]:
                        domains.append(
                            f"{e['metadata']['accession']} {e['metadata']['name']} ({x['start']}-{x['end']})"
                        )
        structural = []
        for e in cath:
            for loc in e["proteins"][0]["entry_protein_locations"]:
                segments = loc["fragments"]
                if any(x["start"] <= pos <= x["end"] for x in segments):
                    bounds = " and ".join(f"{x['start']}-{x['end']}" for x in segments)
                    structural.append(f"{e['metadata']['accession']} {e['metadata']['name']} ({bounds})")
        assert len(structural) == 1
        cls = v["germline_classification"]
        assert (
            cls["description"] in ("Pathogenic", "Pathogenic/Likely pathogenic", "Likely pathogenic")
            and len(dbs) == 1
        )
        assert len(feats) == (0 if to == "*" else 1)
        context = (
            "Missense eligibility depends on the full genotype. Allele-specific benefit unestablished."
        )
        if pos == 479:
            context = "R479H homozygotes excluded from ACTIVATE and ACTIVATE-T after lack of response in dose-ranging study."
        if to == "*":
            context = "Two non-missense alleles without an additional missense allele excluded. Compound heterozygotes could qualify."
        rows.append(
            dict(
                record="allele",
                gene="PKLR",
                allele=f"{aa}{pos}{to}",
                position=pos,
                hgvs="NM_000298.6:" + hgvs,
                protein=f"p.{orig}{pos}{alt}",
                vcv=v["accession_version"],
                rsid="rs" + dbs[0],
                classification=cls["description"],
                review=cls["review_status"],
                uniprot_var=feats[0]["featureId"] if feats else "No exact feature",
                domain="; ".join(domains) or "Outside both Pfam matches",
                structural_domain=structural[0],
                trial_context=context,
                label_effective=label["effective_time"],
            )
        )
    pd.DataFrame(rows).to_csv(ROOT / "pklr_genetic_variants.csv", index=False)


def geo(g, file, area):
    return fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/{area}/{file}", "geo/" + file)


def metadata(g):
    cols = {}
    with gzip.open(geo(g, g + "_series_matrix.txt.gz", "matrix"), "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if len(row) < 2:
                continue
            k, v = row[0], row[1:]
            if k in ("!Sample_geo_accession", "!Sample_title"):
                cols[k[8:]] = v
            if k == "!Sample_characteristics_ch1" or (
                k == "!Sample_description" and v[0].startswith("Library name: ")
            ):
                key = v[0].split(": ", 1)[0]
                assert all(x.startswith(key + ": ") for x in v)
                cols[key] = [x.split(": ", 1)[1] for x in v]
    return pd.DataFrame(cols)


def normalize(counts):
    c = counts.to_numpy(dtype=float)
    assert np.isfinite(c).all() and (c >= 0).all() and np.array_equal(c, np.floor(c))
    libs = c.sum(0)
    log_ref = np.log(c[(c > 0).all(1)])
    loggeomeans = np.nanmean(log_ref, axis=1)
    factors = np.exp(np.nanmedian(log_ref - loggeomeans[:, None], axis=0))
    expr = np.log2(1 + c / factors * (1e6 / libs.mean()))
    diff = np.max(np.abs(expr - np.log2(1 + c / libs * 1e6)))
    assert diff > 0.05 and np.all(factors > 0)
    return pd.DataFrame(expr, index=counts.index, columns=counts.columns), dict(
        reference_genes=len(log_ref),
        mean_library=libs.mean(),
        size_factor_min=min(factors),
        size_factor_max=max(factors),
        max_log2CPM_difference=diff,
    )


def contrast(g, cell, counts, meta, symbols, base, case):
    expr, norm = normalize(counts)
    assert list(expr.columns) == list(meta.index) and meta.index.is_unique
    genes = set(" ".join(PATHWAYS.values()).split())
    features = {}
    filterinfo = {}
    for gene in sorted(genes):
        ens = symbols.get(gene)
        if ens not in counts.index:
            filterinfo[gene] = "outside submitted common matrix"
        else:
            row = counts.loc[ens]
            keep = (row >= 10).mean() >= 0.25
            if keep:
                features[gene] = expr.loc[ens]
            else:
                filterinfo[gene] = (
                    f"counts>=10 in {int((row >= 10).sum())}/{len(row)}; raw sum={int(row.sum())}"
                )
    selected = meta[meta["status"].isin([base, case])]
    pairs = pd.crosstab(selected["donor"], selected["status"])
    donors = pairs.index[(pairs[base] > 0) & (pairs[case] > 0)]

    def paired(v):
        data = selected.assign(value=v).groupby(["donor", "status"]).value.mean().unstack().loc[donors]
        return (data[case] - data[base]).to_numpy()

    models = {"paired": np.ones((len(donors), 1))}
    if "libprep batch" in meta:
        delta = np.column_stack(
            [
                paired((meta["libprep batch"] == b).astype(float))
                for b in sorted(meta["libprep batch"].unique())
            ]
        )
        rank = np.linalg.matrix_rank(delta)
        _, _, perm = qr(delta, pivoting=True, mode="economic")
        mat = np.column_stack([models["paired"], delta[:, perm[:rank]]])
        if np.linalg.matrix_rank(mat) == mat.shape[1] and len(donors) > mat.shape[1]:
            models["paired_batch_sensitivity"] = mat
    rows = []
    specs = [("pathways", k, v.split()) for k, v in PATHWAYS.items()] + [
        ("lead_genes", k, [k]) for k in LEADS
    ]
    for family, key, members in specs:
        incl = [k for k in members if k in features]
        excluded = " | ".join(f"{k}: {filterinfo[k]}" for k in members if k not in features)
        for model, x in models.items():
            row = dict(
                cohort=g,
                fraction=cell,
                contrast=case + " minus " + base,
                model=model,
                family=family,
                feature=key,
                libraries=len(meta),
                unique_donors=meta.donor.nunique(),
                paired_donors=len(donors),
                case_libraries=int((meta.status == case).sum()),
                baseline_libraries=int((meta.status == base).sum()),
                other_libraries=int((~meta.status.isin([case, base])).sum()),
                included=" ".join(incl),
                filter_exclusions=excluded,
                **norm,
            )
            if incl:
                vals = pd.concat([features[k] for k in incl], axis=1)
                if family == "pathways":
                    vals = (vals - vals.mean()) / vals.std()
                y = paired(vals.mean(axis=1))
                coef = np.linalg.lstsq(x, y, rcond=None)[0]
                df = len(y) - x.shape[1]
                se = np.sqrt(np.sum((y - x @ coef) ** 2) / df * np.linalg.inv(x.T @ x)[0, 0])
                ci = stats.t.ppf(0.975, df) * se
                row.update(
                    effect=coef[0],
                    ci_lo=coef[0] - ci,
                    ci_hi=coef[0] + ci,
                    p=2 * stats.t.sf(abs(coef[0] / se), df),
                    df=df,
                )
            rows.append(row)
    return rows


def main():
    genetics()
    hgnc = json.loads(
        fetch(
            "https://rest.genenames.org/fetch/status/Approved",
            "geo/hgnc.json",
            ["-H", "Accept: application/json"],
        ).read_text()
    )
    genes = {
        r["symbol"]: r["ensembl_gene_id"] for r in hgnc["response"]["docs"] if r.get("ensembl_gene_id")
    }
    rows = []
    g = "GSE291257"
    meta = metadata(g).set_index("Library name")
    meta["donor"] = meta["subject id"]
    for cell in ["CD45", "CD71"]:
        f = geo(g, f"{g}_geo_rawcounts_{cell}.txt.gz", "suppl")
        counts = pd.read_csv(f, sep=r"\s+", index_col=0)
        counts.index = counts.index.str.split(".").str[0]
        sub = meta[meta["cell type"] == cell + "+ cells"]
        assert counts.index.is_unique and set(counts.columns) == set(sub.index)
        rows += contrast(g, cell, counts, sub.loc[counts.columns], genes, "Steady State", "VOE")
    g = "GSE302368"
    meta = metadata(g).set_index("geo_accession")
    meta["donor"] = meta.title.str.extract(r"^(Patient\d+)", expand=False)
    assert meta.donor.notna().all()
    meta["status"] = meta.treatment
    series = []
    with tarfile.open(geo(g, g + "_RAW.tar", "suppl")) as t:
        for member in t.getmembers():
            gsm = member.name.split("_")[0]
            with gzip.GzipFile(fileobj=t.extractfile(member)) as f:
                d = pd.read_csv(f, sep="\t", index_col=0)
            assert d.index.is_unique
            series.append(d.iloc[:, -1].rename(gsm))
    counts = pd.concat(series, axis=1, join="inner")
    assert set(counts.columns) == set(meta.index)
    rows += contrast(g, "progenitors", counts, meta.loc[counts.columns], genes, "PBS", "Hemin")
    df = pd.DataFrame(rows)
    # Both enriched fractions belong to one clinical cohort. Adjust jointly within cohort, family and model.
    for _, s in df.dropna(subset=["p"]).groupby(["cohort", "family", "model"]):
        df.loc[s.index, "q"] = stats.false_discovery_control(s.p)
    df.to_csv(ROOT / "geo_pklr_audit_results.csv", index=False)


if __name__ == "__main__":
    main()
