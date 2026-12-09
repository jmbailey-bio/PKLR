# PKLR translational pharmacology

Passed internal AI review (2026-12-07).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24921525.svg)](https://doi.org/10.5281/zenodo.24921525)
[![Source and artifact checks](https://github.com/jmbailey-bio/PKLR/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/PKLR/actions/workflows/verify.yml)

This preprint examines genotype eligibility, RNA expression in two human sickle cell disease cohorts, hemoglobinopathy safety reports and ligand burial in human pyruvate kinase tetramers. The six proposed compounds are computational structures.

[Read the manuscript](PKLR_Translational_Pharmacology_Preprint.pdf) or [inspect its Markdown source](PKLR_Translational_Pharmacology_Preprint.md). Archived on Zenodo under [DOI 10.5281/zenodo.24921525](https://doi.org/10.5281/zenodo.24921525).

## Reproduce the analyses

From this directory, use Python 3.12, uv, curl and a local installation of Chrome or Chromium. The analysis scripts cache public source responses under `.cache/`. Subsequent executions reuse the same responses. A fresh download can reflect database revisions. The drug-event endpoint was indexed on October 28, 2026. Figures read the nine CSVs directly. To select a Chrome executable set `CHROME_BIN`.

```sh
for script in geo_pklr_genomics_audit.py faers_pklr_analysis.py pdb_pklr_structure_sasa.py validate_pklr_activators_rdkit.py make_pklr_figures.py build_pdf.py
do
  uv run --python 3.12 --with scipy --with numpy --with pandas --with rdkit --with gemmi --with matplotlib --with pillow --with markdown --with certifi --with pymupdf python "$script" || exit 1
done
```

Run the same interpreter command with `faers_pklr_analysis.py --self-test` to exercise the offline client checks.

## Analysis tables

| Files | Contents |
| --- | --- |
| [Genetics](pklr_genetic_variants.csv) · [Expression](geo_pklr_audit_results.csv) | Exact allele annotations, target associations, paired contrasts, normalization diagnostics and expression exclusions |
| [Reports](faers_pklr_results.csv) · [Co-reports](faers_pklr_ddi.csv) · [Labels](faers_pklr_label_audit.csv) | Counts, reporting odds, co-medication and case audits, product-specific SPL text |
| [Sites](pklr_pdb_sasa_summary.csv) · [Atoms and rays](pklr_pdb_atom_sasa.csv) · [Contacts](pklr_pdb_pocket_residues.csv) | Biological assembly 1, partitioned burial, mapped Cα comparisons and parent-vector geometry |
| [Compounds](pklr_activator_candidates.csv) | Source identities, descriptors, stereochemistry and ionization scenarios |

Blank inference cells indicate an unestimable or untested quantity. Some ligand atoms occupy several rows because they carry multiple screened parent C–H vectors. Count distinct site/atom keys for atom-only summaries. FDA report counts describe submitted cases and do not estimate clinical incidence.

Jacob M. Bailey · Independent Researcher · ORCID 0009-0000-6433-5772
