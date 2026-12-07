# Pyruvate kinase activation across hemoglobinopathies: paired erythroid expression, safety reporting and tetrameric ligand binding

<p class="byline">Jacob M. Bailey</p>
<p class="meta">Independent Researcher · <a href="https://orcid.org/0009-0000-6433-5772">ORCID 0009-0000-6433-5772</a> · <a href="mailto:jacob.michael.bailey@gmail.com">jacob.michael.bailey@gmail.com</a><br>Research preprint · 7 December 2026 · <a href="https://doi.org/10.5281/zenodo.24921525">DOI 10.5281/zenodo.24921525</a></p>

## Abstract

Mitapivat improves hemoglobin response in several inherited anemias. In the phase 3 RISE UP trial, the annualized pain-crisis endpoint remained inconclusive. We examined three distinct questions that bear on interpretation of the drug class: whether clinical state is associated with a blood glycolysis transcriptional signature, how product and reporting era affect safety comparisons, and which parts of the ligand are accessible in human pyruvate kinase structures.

Paired RNA-seq comparisons used 19 CD45+ leukocyte-enriched and 17 CD71+ erythroid donor pairs during vaso-occlusive episodes (VOE) and steady state. None of six prespecified pathways met a 5% false discovery rate. In an independent three-donor hemin experiment, erythroid PKLR expression decreased by 0.442 log₂ units (95% CI −0.681 to −0.203, q = 0.324). Among 22,314 voxelotor reports, death flags rose from 391/22,017 reports before withdrawal to 30/294 afterward (reporting odds ratio 6.29, 95% CI 4.25–9.29). The corresponding crisis-term odds ratio was 0.81 (0.65–1.03). Eight of 385 explicit Aqvesme reports and one of 160 Pyrukynd reports contained a liver-cluster term, giving a wide interval despite the product-specific boxed warning.

In the two mitapivat sites of the liver-PK tetramer, protein buried 92.90–93.71% of ligand surface. One C16–H direction cleared a prespecified distance threshold in both sites. Six stereodefined substitutions preserved the parent graph and increased calculated polar surface. The results delimit what these expression, reporting and structural data can establish independently of randomized clinical outcomes.

### Table 1. Clinical endpoints depend on indication and trial design

| Population and study | Prespecified outcome | Mitapivat compared with placebo |
| --- | --- | --- |
| Sickle cell disease, RISE UP [1, 2] | Hemoglobin response; annualized pain crises | 56/138 vs 2/69; 2.6 vs 3.1 crises/year, p = 0.1213 |
| Transfusion-dependent thalassemia, ENERGIZE-T [3] | Transfusion reduction response | 52/171 vs 11/87; adjusted difference 18 percentage points (95% CI 8–27) |
| Non-transfusion-dependent thalassemia, ENERGIZE [4] | Hemoglobin response | 55/130 vs 1/64; adjusted difference 41 percentage points (32–50) |
| PK deficiency, ACTIVATE [5] | Sustained hemoglobin response | 16/40 vs 0/40; adjusted difference 39.3 percentage points (24.1–54.6) |
| Regularly transfused PK deficiency, ACTIVATE-T [6] | At least one-third transfusion reduction | 10/27 (37%, 95% CI 19–58); single-arm study |

<div class="pagebreak"></div>

## Genotype and expression during vaso-occlusion

Open Targets ranked red-cell PK deficiency first for PKLR (score 0.862) and β-thalassemia and sickle cell disease first and second for HBB (0.842 and 0.813). We selected 12 ClinVar pathogenic or likely pathogenic alleles with NM_000298.6 HGVS, versioned VCV and dbSNP identifiers. Eleven missense substitutions had exact UniProt features. The nonsense allele E440* had no corresponding VAR feature. R490W had a conflicting aggregate classification, I90N lacked a retrievable ClinVar match in our allele search, and V320M lacked an exact UniProt variant feature. We included D331E, D390N and R498C instead. The CATH assignments for P30613 place Q421K in the phosphoenolpyruvate-binding domain and E440* in the C-terminal domain. Pfam coverage ends and starts inside these structural boundaries.

ACTIVATE and ACTIVATE-T excluded R479H homozygotes and patients with two non-missense alleles without a further missense allele. Compound genotype and enzyme abundance affect interpretation. The FDA labels and trials do not establish responsiveness for each heterozygous missense substitution [5–7].

<figure><img src="figures/fig1_pklr_genomics_geo.png" alt="Allele positions and donor-paired expression changes"><figcaption>Figure 1. Allele positions and paired expression effects. Teal and blue variants map to the CATH phosphoenolpyruvate-binding domain and C-terminal domain, respectively. VOE contrasts use matched steady-state donors within each enriched fraction.</figcaption></figure>

### Donor-level comparisons

GSE291257 (N = 414 libraries from 174 people; PMID 41797711) includes 293 steady-state, 84 VOE and 37 follow-up samples [8]. CD45 and CD71 fractions contain 215 and 199 libraries, respectively. Only 19 and 17 donors supplied both steady-state and VOE specimens in each fraction. We averaged repeated collections within donor, status and fraction. The primary contrast gives every paired donor equal weight. A sensitivity check adjusts donor differences for changes in library-preparation batch composition. The available age, sex, chronic pain, collection date and subject identifiers characterize the design. Pairing controls time-invariant differences; age, treatment and inflammatory state can change between collections.

<div class="pagebreak"></div>

## Transcriptomic methods and independent cohort

GSE302368 [9] provided 30 integer-count libraries from three patients. Nine hemin and nine PBS libraries represented three replicate cultures per donor and condition. The remaining 12 libraries involved additional compounds in one donor. All 30 contributed to normalization on the intersection of submitted gene identifiers. Only the matched hemin and PBS cultures contributed to the contrast. GSE309131 instead supplies fractional gene estimates and was excluded from this integer-count analysis. The hemin contrast addresses erythroid stress in culture and has a different estimand from a circulating-cell contrast during VOE.

For each count matrix, we calculated the mean log count per gene across all libraries with positive counts in every library. For each library we exponentiated the median log count minus the gene log mean, as in the default DESeq2 median-of-ratios estimator [10]. The size factors received no geometric-mean rescaling. We divided normalized counts by the cohort matrix’s arithmetic mean library size, multiplied by one million and transformed with log₂(1 + x). The maximum absolute deviations from conventional log₂(1 + CPM) were 1.470, 2.340 and 0.794 for CD45, CD71 and cultured progenitors.

A gene qualified with at least 10 counts in at least 25% of matrix libraries. For each pathway we averaged standardized expression over the retained genes. Lead-gene effects use the log₂ expression scale. We calculated two-sided t intervals on mean donor differences and applied Benjamini–Hochberg adjustment separately to the six pathways and 24 nominated genes per cohort and model. Within the clinical cohort the adjustment includes both fractions. The primary families comprised 12 pathway and 40 gene tests in blood and six pathway and 21 gene tests in progenitors. No primary test met q < 0.05. These families cover the nominated features only.

### Table 2. Selected paired contrasts and assay limits

| Contrast | Estimate (95% CI) | Interpretation |
| --- | --- | --- |
| CD45 glycolysis score, VOE minus steady state | 0.242 (−0.114 to 0.598) | q = 0.406; PKLR did not enter the score |
| CD71 glycolysis score, VOE minus steady state | −0.030 (−0.215 to 0.156) | q = 0.739; limited evidence for a fraction-wide shift |
| Progenitor PKLR, hemin minus PBS | −0.442 (−0.681 to −0.203) | Nominal p = 0.0154, q = 0.324; three donor differences |
| Progenitor neutrophil score, hemin minus PBS | −0.561 (−0.903 to −0.219) | q = 0.117; subset of expressed pathway genes |

PKLR had 100 reads across CD45 and 831 across CD71 libraries. Respectively, 0/215 and 19/199 libraries reached ten counts. For CD45, HBG2 also failed the threshold and HBG1 and CSF3 lacked matched rows. For CD71, NQO1 failed and CSF3 and VCAM1 lacked matched rows. In culture, TNF, CSF3 and VCAM1 failed the threshold despite totals of 19, 155 and eight reads. Each CSV row identifies its retained and excluded genes. Enriched blood fractions can change in composition. RNA abundance does not measure allosteric activation or ATP production in mature red cells [11–14].

<div class="pagebreak"></div>

## Product labels and adverse-event reporting

We queried openFDA drug events [15] using the union of ingredient, verbatim medicinal product and normalized brand fields. Approved generic glutamine and hydroxycarbamide spellings were included. Hydroxyurea additionally required a report-level SCD or thalassemia indication. The index was updated on 28 October 2026. The latest initial receipt in the study was 30 September 2026. We deduplicated by safetyreportid, retained the greatest numeric safetyreportversion, and reconciled every exposure count to its indexed total. Reversing drug retrieval and the order of records within pages yielded identical analytic records for all 33,885 unique IDs. Each pair of arms excludes all reports shared by that pair. A report can contribute to multiple distinct comparisons.

### Table 3. Source indexing and product context

| Exposure | Reports in full union | Missed by generic only | Label context |
| --- | ---: | ---: | --- |
| Mitapivat | 1,331 | 0 | Aqvesme, adult thalassemia; Pyrukynd, adult PK deficiency |
| Voxelotor | 22,314 | 3 | Historical Oxbryta SPL effective 26 Dec 2023; withdrawn Sep 2024 |
| Crizanlizumab | 1,418 | 21 | Adakveo; infusion-related reactions |
| Luspatercept | 2,655 | 41 | Reblozyl; thalassemia and myelodysplastic syndromes (MDS) |
| Hydroxyurea | 3,838 | 117 | Disease-restricted query; Droxia, Siklos and Hydrea have distinct indications |
| L-glutamine | 5,329 | 380 | Broad ingredient population; explicit Endari sensitivity in results |

Aqvesme’s 27 August 2026 SPL has a boxed warning for hepatocellular injury and a restricted REMS. It specifies baseline testing of ALT, AST, alkaline phosphatase and fractionated total bilirubin and repeat testing every four weeks for 24 weeks, then as clinically indicated. The 30 June 2026 Pyrukynd SPL has no boxed warning and describes acute hemolysis after abrupt interruption or discontinuation. Both US labels describe estradiol changes and CYP3A interactions. The EMA assessment separately reports a CYP19 aromatase IC₅₀ of 2.05 µM for mitapivat in human placental microsomes [16]. In the Pyrukynd clinical studies, reduced bone mineral density was already present in 64/80 and 20/27 participants at baseline. These figures describe disease burden at entry [5, 6, 17]. The label CSV preserves each complete boxed-warning field and identifies excerpts separately. A historical SPL can remain indexed after withdrawal.

The mitapivat union contained 1,248/1,331 study reports, compared with 863/22,314 for voxelotor. Consumer reporters accounted for 1,043/1,331 and 19,140/22,314, respectively. Six age units were harmonized for age under 18 and under six years. Independent local classification reproduced the indexed counts for all drugs: nine and two for mitapivat and 3,159 and 175 for voxelotor. Missing ages remain in these denominators.

We distinguished single MedDRA preferred terms, explicit multi-term composites and the death flag. Exact term membership is exported for each comparison. Two-sided Fisher tests used original counts. Reporting odds ratios (RORs) use log-Wald intervals with a 0.5 correction to all four cells for a zero cell. Proportion ratios have separate columns. Zero-event or empty-arm comparisons with no information have blank inferential fields. FDR is controlled across estimable contrasts in each of the reports and DDI tables.

<div class="pagebreak"></div>

## Reporting changed across the voxelotor withdrawal

Pfizer announced the voluntary worldwide withdrawal of voxelotor on 25 September 2024 after excess crises and deaths in clinical studies [18], followed by an FDA public safety alert on 26 September 2024 [19]. We used the initial receipt date to compare 1 January 2020 through 24 September 2024 with 25 September 2024 onward (matching the manufacturer withdrawal announcement day). Three earlier voxelotor reports fall outside this contrast. Death reporting was enriched after withdrawal, whereas the pure “Sickle cell anaemia with crisis” term occurred in 133/294 post-withdrawal and 11,087/22,017 pre-withdrawal reports. Drug utilization, stimulated reporting and which events were reported all changed across eras. The shift cannot estimate the effect of discontinuing voxelotor on mortality.

<figure><img src="figures/fig2_pklr_faers_forensics.png" alt="Index coverage, product-specific events and post-withdrawal reporting odds"><figcaption>Figure 2. FAERS ascertainment and era-specific reporting. Post/pre error bars show 95% confidence intervals. A death flag can accompany any reported reaction.</figcaption></figure>

Within SCD-indicated, disjoint voxelotor and hydroxyurea arms, the crisis-term ROR was 3.95 (95% CI 3.55–4.40). For death flags, the within-era voxelotor/hydroxyurea ROR changed from 0.28 (0.19–0.40) pre-withdrawal to 1.12 (0.53–2.35) post-withdrawal. Ear pain and dental caries served as negative-control outcomes; rare counts make their intervals wide. The SCD-stratified infusion-reaction contrast was 90/841 for crizanlizumab and 2/3,595 for hydroxyurea, which also differ in route of administration. For luspatercept, thromboembolism terms appeared in 8/203 thalassemia and 17/986 MDS reports (ROR 2.34, 0.995–5.49).

Only explicit verbatim brands entered the Aqvesme/Pyrukynd comparison. The liver-cluster ROR was 3.37 (0.42–27.20); for the single DILI term there were zero vs one report. Insomnia appeared in 79/385 vs 8/160. Co-reported iron chelators appeared in 72/1,331 mitapivat and 540/22,314 voxelotor reports. The selected CYP3A inhibitor list matched two and three reports, respectively. Co-reporting does not establish a pharmacokinetic DDI.

Of 421 voxelotor fatal reports, 51 were study reports, 67 listed multiple medicines, and 50 included infection, acute chest syndrome or a crisis term. Six reports shared exact nonempty company numbers. The median start-to-stop/initial-receipt duration was 207 days (138/421 with complete dates). This duration describes recorded exposure or reporting time; it does not establish time to a fatal event.

<div class="pagebreak"></div>

## Ligand burial in the biological tetramer

The Monjas paper appeared online on 24 September 2026 and in the 18 November 2026 issue (PMID 42877870). Its twelve structures, released on 14 October 2026 [20, 21], contain eight protein chains in the asymmetric unit. Assembly 1 uses four chains under the identity operator. The four erythrocyte structures contain four asymmetric-unit chains. We reconstructed the author-assigned biological assembly in every case. The liver construct deletes part of the mobile B domain. mmCIF alignment segments and the UniProt liver alternative N terminus map resolved residues to canonical erythrocyte numbering. The B-domain deletion, missing loops, B factors, alternate occupancy and resolutions of 1.806–3.074 Å limit direct comparisons.

We sampled 160 Fibonacci points per heavy atom with a 1.4 Å water probe and selected one occupancy-ranked alternate per residue. Ligand self-shielding defines the free surface in its deposited geometry. For each accessible point, a chain-specific occlusion mask gives unique and shared burial by the two largest contributors. Remaining chains are accounted for separately. Protein is the occluding environment; ions, solvent and other ligands are excluded. This is a coordinate ablation, without relaxation or a binding-energy model [20, 22].

<figure><img src="figures/fig3_pklr_pdb_2026_sasa.png" alt="Chain-level burial, mapped mutation distances and aligned pocket geometry"><figcaption>Figure 3. Deposited ligand poses and chain-resolved occlusion. Panel B maps erythrocyte-numbered mutation distances in 14CK. Structures 14CM–14CV include two fragments, activators and compounds described as binders. Only the published functional assays establish activation.</figcaption></figure>

Across 152 modeled sites, 24 were interfacial, 64 bound FBP, and 64 contained catalytic OXL or PGA. At the A-chain WV2 site, ΔSASA was 626.32 Å². Chains A and C uniquely buried 47.53 and 35.16 percentage points; another 11.01 were shared. The second pose lost 624.99 Å². In the A-chain site, erythrocyte R510 was 5.70 Å from WV2 and 14.25 Å from FBP, while R479 was 20.09 and 3.81 Å away. Mutation proximity alone cannot specify drug response.

Global Cα RMSD for 14CK versus erythrocyte wild type 2VGB was 0.433 Å (415 pairs). Independent local fits gave 0.233 Å for the two-chain interface (25 pairs), 0.198 Å for the FBP pocket and 0.164 Å for the catalytic pocket. Nearest N/O pairs within 3.50 Å are potential polar contacts. Ten protein–ligand atom pairs below 2.20 Å occurred in legacy 2VGG/2VGI sites. The liver interfacial sites had no such pairs. Deposited coordinates were retained for inspection.

<div class="pagebreak"></div>

## Molecular properties and a common exit direction

We retrieved the twelve ligand identities from the RCSB Chemical Component Dictionary and etavopivat, tebapivat and voxelotor from ChEMBL. Voxelotor is a hemoglobin-directed comparator. RDKit descriptors use the submitted, salt-free graphs; the 3/75 flag requires both cLogP above 3 and TPSA below 75 Å². Mitapivat’s cLogP was 3.2034 and TPSA was 82.61 Å², so the parent already fell outside that flag.

<figure class="chemistry"><img src="figures/fig4_pklr_activator_design.png" alt="Computed properties and six mitapivat structures with a common attachment atom"><figcaption>Figure 4. Template-aligned two-dimensional structures and calculated properties. Panel A displays 14 PDB/ChEMBL comparators (three CCD pairs share identical coordinates), mitapivat, and six C16 analogues (diastereomers PKLR-OPT-4 and PKLR-OPT-5 share identical 2D descriptors). The C16 center is stereodefined; PKLR-OPT-4 and PKLR-OPT-5 differ at the substituent stereocenter.</figcaption></figure>

Ideal CCD parent C–H vectors were mapped to each observed local bonded frame and sampled at 1.5, 3.0 and 4.5 Å. A vector passed if all probe centers were at least 2.20 Å from protein heavy atoms. Twelve of 52 WV2 vectors and nine of 32 WVO vectors passed across the two poses per ligand. C16–H13 passed in both WV2 poses, with a worst sampled clearance of 2.55 Å and minimum C16 bound SASA of 8.30 Å². All six substitutions were made at that atom and retained the 32-heavy-atom common parent core with chiral matching. Deeper anchors were left intact in the molecular graph.

### Table 4. Property ranges of the six C16 structures

| Measure | Mitapivat | Designed structures |
| --- | ---: | ---: |
| cLogP / TPSA (Å²) | 3.2034 / 82.61 | 1.9252–2.9544 / 102.84–123.07 |
| Fraction sp³ / rotatable bonds | 0.3333 / 6 | 0.3600–0.4074 / 7–9 |
| PAINS / Brenk alerts | 0 / 0 | 0 / 0 for each |

The pH 7.4 columns describe an independent-site scenario using functional-class mean pKa values [23]. The logD approximation assumes only the entirely uncharged microstate partitions into octanol. All six analogues have modeled net charge +1 under these assumptions. Physical ionization and logD require compound-specific measurements.

<div class="pagebreak"></div>

## Discussion and limitations

The leading PKLR result in this analysis is structural: a heavily buried dimer–dimer pocket still presents one common substitution direction in both mitapivat poses. Testing that observation would require analogue-specific binding, enzyme activation and selectivity measurements. These calculations include no analogue-specific 3D conformer docking. They do not measure CYP19A1 inhibition, CYP3A4 inhibition or induction, permeability, hepatocyte injury or clinical safety. Lower lipophilicity and higher polar surface motivate separate tests of those hypotheses. Mitapivat also satisfies the Veber criteria. Class-average ionization assumptions are particularly uncertain for the polyphenolic ligands, where sequential deprotonation events are coupled.

The blood expression analyses did not establish a pathway association after FDR control. Repeated sampling was uneven, fractionation selects different cell populations, and only three donors support the hemin contrast. DESeq2 size-factor estimation does not imply that a negative-binomial model was fit. PK enzyme activation can occur without transcriptional induction, consistent with prior erythrocyte biochemical and metabolomic studies [11–14, 24] alongside phase 2 clinical outcome studies [25, 26].

FAERS lacks exposure denominators and cannot establish causality or incidence. Report-level indication can refer to another drug. The tables therefore distinguish any-entry and target-entry indication, preserve overlapping treatment counts, and compare disjoint active comparator arms. A strong pre/post contrast can reflect notoriety bias, Weber effects, channeling, differential follow-up and changing market exposure. Latest indexed narratives may include later information on initially received cases. Patient identity is unavailable. We report company-number collisions and a separate heuristic based on complete country, sex, age/unit, target-drug start dates and concomitant names. Both false splits and false merges are possible. Duration analyses use the shortest valid target-entry interval per report. Missing dates and co-medication underreporting limit DDI interpretation.

The label-specific liver warning cannot be reconstructed from the small hepatotoxicity cluster. The earlier CFTR pharmacovigilance preprint used product-specific SPLs to interpret liver warnings and CYP3A co-reports. This is a shared surveillance method; target biology, indications and comparators differ [27].

### Table 5. Reproducibility files

File links point to the archived GitHub repository on the main branch (`jmbailey-bio/PKLR`).

| Analysis | Files |
| --- | --- |
| Genetics and expression | [geo_pklr_genomics_audit.py](https://github.com/jmbailey-bio/PKLR/blob/main/geo_pklr_genomics_audit.py) · [pklr_genetic_variants.csv](https://github.com/jmbailey-bio/PKLR/blob/main/pklr_genetic_variants.csv) · [geo_pklr_audit_results.csv](https://github.com/jmbailey-bio/PKLR/blob/main/geo_pklr_audit_results.csv) |
| Pharmacovigilance | [faers_pklr_analysis.py](https://github.com/jmbailey-bio/PKLR/blob/main/faers_pklr_analysis.py) · [faers_pklr_results.csv](https://github.com/jmbailey-bio/PKLR/blob/main/faers_pklr_results.csv) · [faers_pklr_ddi.csv](https://github.com/jmbailey-bio/PKLR/blob/main/faers_pklr_ddi.csv) · [faers_pklr_label_audit.csv](https://github.com/jmbailey-bio/PKLR/blob/main/faers_pklr_label_audit.csv) |
| Coordinates | [pdb_pklr_structure_sasa.py](https://github.com/jmbailey-bio/PKLR/blob/main/pdb_pklr_structure_sasa.py) · [pklr_pdb_sasa_summary.csv](https://github.com/jmbailey-bio/PKLR/blob/main/pklr_pdb_sasa_summary.csv) · [pklr_pdb_atom_sasa.csv](https://github.com/jmbailey-bio/PKLR/blob/main/pklr_pdb_atom_sasa.csv) · [pklr_pdb_pocket_residues.csv](https://github.com/jmbailey-bio/PKLR/blob/main/pklr_pdb_pocket_residues.csv) |
| Chemistry | [validate_pklr_activators_rdkit.py](https://github.com/jmbailey-bio/PKLR/blob/main/validate_pklr_activators_rdkit.py) · [pklr_activator_candidates.csv](https://github.com/jmbailey-bio/PKLR/blob/main/pklr_activator_candidates.csv) |
| Rendering | [make_pklr_figures.py](https://github.com/jmbailey-bio/PKLR/blob/main/make_pklr_figures.py) · [build_pdf.py](https://github.com/jmbailey-bio/PKLR/blob/main/build_pdf.py) |
| Figures | [Figure 1](https://github.com/jmbailey-bio/PKLR/blob/main/figures/fig1_pklr_genomics_geo.png) · [Figure 2](https://github.com/jmbailey-bio/PKLR/blob/main/figures/fig2_pklr_faers_forensics.png) · [Figure 3](https://github.com/jmbailey-bio/PKLR/blob/main/figures/fig3_pklr_pdb_2026_sasa.png) · [Figure 4](https://github.com/jmbailey-bio/PKLR/blob/main/figures/fig4_pklr_activator_design.png) |
| Manuscript | [MD](https://github.com/jmbailey-bio/PKLR/blob/main/PKLR_Translational_Pharmacology_Preprint.md) · [PDF](https://github.com/jmbailey-bio/PKLR/blob/main/PKLR_Translational_Pharmacology_Preprint.pdf) |
| Package | [README.md](https://github.com/jmbailey-bio/PKLR/blob/main/README.md) · [CITATION.cff](https://github.com/jmbailey-bio/PKLR/blob/main/CITATION.cff) · [LICENSE](https://github.com/jmbailey-bio/PKLR/blob/main/LICENSE) · [.gitignore](https://github.com/jmbailey-bio/PKLR/blob/main/.gitignore) |

<div class="pagebreak"></div>

## References

1. Andemariam B et al. Efficacy and safety of mitapivat in patients with sickle cell disease (RISE UP): a phase 3, double-blind, global, randomised, placebo-controlled trial. *Lancet* (2026). [PMID 42913682](https://pubmed.ncbi.nlm.nih.gov/42913682/) · [DOI 10.1016/S0140-6736(26)01480-7](https://doi.org/10.1016/S0140-6736(26)01480-7)

2. Knight-Madden J et al. Mitapivat in the RISE UP trial: a new therapy for sickle cell disease. *Lancet* (2026). [PMID 42913667](https://pubmed.ncbi.nlm.nih.gov/42913667/) · [DOI 10.1016/S0140-6736(26)02046-5](https://doi.org/10.1016/S0140-6736(26)02046-5)

3. Cappellini MD et al. Efficacy and safety of mitapivat in adults with transfusion-dependent α-thalassaemia or β-thalassaemia (ENERGIZE-T): a double-blind, randomised, multicentre, placebo-controlled, phase 3 trial. *Lancet* (2026). [PMID 42721980](https://pubmed.ncbi.nlm.nih.gov/42721980/) · [DOI 10.1016/S0140-6736(26)00874-3](https://doi.org/10.1016/S0140-6736(26)00874-3)

4. Taher AT et al. Mitapivat in adults with non-transfusion-dependent α-thalassaemia or β-thalassaemia (ENERGIZE): a phase 3, international, randomised, double-blind, placebo-controlled trial. *Lancet* (2025). [PMID 40544857](https://pubmed.ncbi.nlm.nih.gov/40544857/) · [DOI 10.1016/S0140-6736(25)00635-X](https://doi.org/10.1016/S0140-6736(25)00635-X)

5. Al-Samkari H et al. Mitapivat versus Placebo for Pyruvate Kinase Deficiency. *N Engl J Med* (2022). [PMID 35417638](https://pubmed.ncbi.nlm.nih.gov/35417638/) · [DOI 10.1056/NEJMoa2116634](https://doi.org/10.1056/NEJMoa2116634)

6. Glenthøj A et al. Mitapivat in adult patients with pyruvate kinase deficiency receiving regular transfusions (ACTIVATE-T): a multicentre, open-label, single-arm, phase 3 trial. *Lancet Haematol* (2022). [PMID 35988546](https://pubmed.ncbi.nlm.nih.gov/35988546/) · [DOI 10.1016/S2352-3026(22)00214-9](https://doi.org/10.1016/S2352-3026(22)00214-9)

7. Grace RF et al. Safety and Efficacy of Mitapivat in Pyruvate Kinase Deficiency. *N Engl J Med* (2019). [PMID 31483964](https://pubmed.ncbi.nlm.nih.gov/31483964/) · [DOI 10.1056/NEJMoa1902678](https://doi.org/10.1056/NEJMoa1902678)

8. Bhat V et al. Gene expression profiling identifies potential biomarkers for vaso-occlusive episodes in sickle cell disease. *JCI Insight* (2026). [PMID 41797711](https://pubmed.ncbi.nlm.nih.gov/41797711/) · [DOI 10.1172/jci.insight.193359](https://doi.org/10.1172/jci.insight.193359)

9. NCBI Gene Expression Omnibus. Human sickle cell disease series and supplementary integer counts. [GSE291257](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE291257) · [GSE302368](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302368)

10. Love MI et al. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* (2014). [PMID 25516281](https://pubmed.ncbi.nlm.nih.gov/25516281/) · [DOI 10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)

11. Kung C et al. AG-348 enhances pyruvate kinase activity in red blood cells from patients with pyruvate kinase deficiency. *Blood* (2017). [PMID 28760888](https://pubmed.ncbi.nlm.nih.gov/28760888/) · [DOI 10.1182/blood-2016-11-753525](https://doi.org/10.1182/blood-2016-11-753525)

12. Rab MAE et al. AG-348 (Mitapivat), an allosteric activator of red blood cell pyruvate kinase, increases enzymatic activity, protein stability, and ATP levels over a broad range of PKLR genotypes. *Haematologica* (2021). [PMID 31974203](https://pubmed.ncbi.nlm.nih.gov/31974203/) · [DOI 10.3324/haematol.2019.238865](https://doi.org/10.3324/haematol.2019.238865)


<div class="pagebreak"></div>

## References, continued


13. Rab MAE et al. Decreased activity and stability of pyruvate kinase in sickle cell disease: a novel target for mitapivat therapy. *Blood* (2021). [PMID 33690814](https://pubmed.ncbi.nlm.nih.gov/33690814/) · [DOI 10.1182/blood.2020008635](https://doi.org/10.1182/blood.2020008635)

14. D'Alessandro A et al. Functional and multi-omics signatures of mitapivat efficacy upon activation of pyruvate kinase in red blood cells from patients with sickle cell disease. *Haematologica* (2024). [PMID 38450513](https://pubmed.ncbi.nlm.nih.gov/38450513/) · [DOI 10.3324/haematol.2023.284831](https://doi.org/10.3324/haematol.2023.284831)

15. U.S. Food and Drug Administration. Drug adverse event reports and structured product labeling. [openFDA event fields](https://open.fda.gov/apis/drug/event/searchable-fields/) · [FDA labels](https://open.fda.gov/apis/drug/label/)

16. European Medicines Agency. Pyrukynd public assessment report, EMA/792328/2022, pp. 23 and 183. [Nonclinical aromatase findings and surveillance commitments](https://www.ema.europa.eu/en/documents/assessment-report/pyrukynd-epar-public-assessment-report_en.pdf)

17. Al-Samkari H et al. Bone mineral density in adult patients with pyruvate kinase deficiency on long-term mitapivat treatment. *Haematologica* (2024). [PMID 37731369](https://pubmed.ncbi.nlm.nih.gov/37731369/) · [DOI 10.3324/haematol.2023.282884](https://doi.org/10.3324/haematol.2023.282884)

18. Alkindi S et al. Rapid withdrawal of voxelotor can precipitate sickle cell disease related crisis. *Ann Hematol* (2025). [PMID 40627162](https://pubmed.ncbi.nlm.nih.gov/40627162/) · [DOI 10.1007/s00277-025-06503-x](https://doi.org/10.1007/s00277-025-06503-x)

19. U.S. Food and Drug Administration. Voluntary withdrawal of Oxbryta from the market due to safety concerns, 26 September 2024. [FDA communication](https://www.fda.gov/drugs/drug-safety-and-availability/fda-alerting-patients-and-health-care-professionals-about-voluntary-withdrawal-oxbryta-market-due)

20. Monjas L et al. Symmetry-guided fusion converts weak liver pyruvate kinase inhibitors into potent allosteric activators. *RSC Med Chem* (2026). [PMID 42877870](https://pubmed.ncbi.nlm.nih.gov/42877870/) · [DOI 10.1039/d6md00604c](https://doi.org/10.1039/d6md00604c)

21. RCSB Protein Data Bank. Liver and erythrocyte pyruvate kinase experimental structures. [PDB 14CK](https://www.rcsb.org/structure/14CK) · [PDB 14CP](https://www.rcsb.org/structure/14CP) · [PDB 2VGB](https://www.rcsb.org/structure/2VGB)

22. Valentini G et al. Structure and function of human erythrocyte pyruvate kinase. Molecular basis of nonspherocytic hemolytic anemia. *J Biol Chem* (2002). [PMID 11960989](https://pubmed.ncbi.nlm.nih.gov/11960989/) · [DOI 10.1074/jbc.M202107200](https://doi.org/10.1074/jbc.M202107200)

23. Ropp PJ et al. Dimorphite-DL: an open-source program for enumerating the ionization states of drug-like small molecules. *J Cheminform* (2019). [PMID 30767086](https://pubmed.ncbi.nlm.nih.gov/30767086/) · [DOI 10.1186/s13321-019-0336-9](https://doi.org/10.1186/s13321-019-0336-9)

24. van Dijk MJ et al. Metabolic blood profile and response to treatment with the pyruvate kinase activator mitapivat in patients with sickle cell disease. *Hemasphere* (2024). [PMID 38919958](https://pubmed.ncbi.nlm.nih.gov/38919958/) · [DOI 10.1002/hem3.109](https://doi.org/10.1002/hem3.109)

25. Idowu M et al. Safety and efficacy of mitapivat in sickle cell disease (RISE UP): results from the phase 2 portion of a global, double-blind, randomised, placebo-controlled trial. *Lancet Haematol* (2025). [PMID 39644907](https://pubmed.ncbi.nlm.nih.gov/39644907/) · [DOI 10.1016/S2352-3026(24)00319-3](https://doi.org/10.1016/S2352-3026(24)00319-3)

26. Kuppens GZL et al. Three-year safety, efficacy, and renal outcomes of mitapivat treatment in sickle cell disease: results from the phase 2 open-label study. *Haematologica* (2026). [PMID 41742872](https://pubmed.ncbi.nlm.nih.gov/41742872/) · [DOI 10.3324/haematol.2025.289105](https://doi.org/10.3324/haematol.2025.289105)

27. Bailey JM. Multi-modal translational atlas of cystic fibrosis in the post-TIMBERLINE and CF STORM era. Zenodo (2026). [DOI 10.5281/zenodo.24918550](https://doi.org/10.5281/zenodo.24918550)
