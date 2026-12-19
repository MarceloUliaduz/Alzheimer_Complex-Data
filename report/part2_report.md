# Part 2 — Bioinformatics

*Disease: Alzheimer's disease (AD), UMLS CUI `C0002395`.*
*All results below are reproducible from the scripts in `scripts/` with the pinned environment in `requirements.txt`.*

## 2.1 Disease genes

The provided cleaned disease–gene table contains **101 genes associated with AD (`C0002395`)**, with association scores from **0.30 to 0.90**. It uses DisGeNET association fields (`score`, evidence index `EI`, `NofPmids`, `NofSnps`); the reported sources are mainly CTD_human (95 entries), GENOMICS_ENGLAND (3), UNIPROT (2) and CTD_human;UNIPROT (1). We sorted the genes by association score and kept the full list in `data/part2/genes/ad_genes.csv` (`scripts/part2_1_disease_genes.py`).

**Table 2.1 — Representative AD genes and their biological link to the disease.**

| Gene | Association score | PMIDs / SNPs | Main link to AD |
|---|---:|---:|---|
| **APP** | 0.90 | 63 / 14 | Precursor of amyloid-β (Aβ); sequential β- and γ-secretase cleavage releases aggregation-prone Aβ42. Mutations cause early-onset familial AD. |
| **PSEN1** | 0.70 | 13 / 6 | Catalytic subunit of γ-secretase; mutations are the most common cause of autosomal-dominant early-onset AD. |
| **PSEN2** | 0.50 | 3 / 0 | Second presenilin paralogue of γ-secretase; rare mutations cause early-onset familial AD. |
| **APOE** | 0.70 | 9 / 5 | Apolipoprotein E, lipid transport and Aβ clearance; the ε4 allele is the strongest common genetic risk factor for late-onset AD. |
| **MAPT** | 0.70 | 7 / 1 | Encodes tau; hyperphosphorylated tau aggregates into neurofibrillary tangles, a hallmark of AD. |
| **TREM2** | 0.70 | 3 / 2 | Microglial receptor involved in clearance and neuroinflammation; rare variants increase AD risk. |
| **BACE1** | 0.60 | 1 / 0 | β-secretase, rate-limiting enzyme in amyloidogenic APP processing. |
| **ADAM10** | 0.70 | 1 / 1 | α-secretase; non-amyloidogenic APP cleavage that precludes Aβ formation. |
| **GSK3B** | 0.70 | 2 / 1 | Kinase that phosphorylates tau and promotes tau pathology. |
| **ACE** | 0.90 | 5 / 1 | Angiotensin-converting enzyme; contributes to Aβ degradation and vascular/cardiometabolic risk. |

For the sequence deliverable, we chose **APP**. Its canonical RefSeq mRNA **`NM_000484.4`** (3,583 nt) was retrieved from NCBI Nucleotide with E-utilities and saved as **`data/part2/genes/APP_NM_000484.fasta`**. APP is the most direct molecular entry point to the amyloid hypothesis and is also the protein studied in Section 2.2.

## 2.2 Proteins

### APP sequence, function and relationship to AD

We analysed the amyloid-beta precursor protein (**APP**, UniProt **`P05067`**, canonical length **770 aa**; `data/part2/protein/P05067.fasta`, `data/part2/protein/P05067_uniprot_info.json`). APP is a single-pass type I membrane glycoprotein that functions as a cell-surface receptor involved in neurite outgrowth, neuronal adhesion, synaptogenesis and copper homeostasis. Its link to AD lies in its processing: **BACE1** cleaves at residues 671–672 and **γ-secretase** at 711–714/713–714, releasing the **Aβ peptide (residues 672–713)**, which oligomerises and forms amyloid plaques. APP mutations and altered processing are central to the amyloid hypothesis of AD.

### Experimental versus predicted structures

UniProt cross-references **255 PDB entries** for `P05067`: **104 X-ray**, **89 cryo-EM**, **61 NMR** and **1 other** (`data/part2/protein/app_pdb_structures.csv`). No experimental structure covers full-length APP, because it is a membrane protein with long flexible regions. We selected two X-ray domain structures for comparison: **`4PWQ` (E1 domain, 1.40 Å)** and **`3UMH` (E2 domain, 2.00 Å)**.

The AlphaFold DB model **`AF-P05067-F1` (v6)** has a global **pLDDT of 67.38**. Its pLDDT distribution is 28.8% very high, 26.6% confident, 8.8% low and 35.7% very low (`data/part2/protein/app_alphafold_info.json`). In other words, about half of APP is predicted with good confidence (folded domains) while long disordered regions lower the global score. We mapped the experimental structures onto the UniProt sequence and superposed their Cα atoms onto the AlphaFold model (`data/part2/protein/app_structure_comparison.json`).

**Table 2.2 — Experimental coverage of APP domains and agreement with AlphaFold.**

| Structure | Method / resolution | Mapped residues | Sequence coverage | Mean pLDDT in covered region | Cα RMSD vs AlphaFold |
|---|---|---|---:|---:|---:|
| **4PWQ** (E1) | X-ray, 1.40 Å | 162 (residues 28–189) | 21.0% | 88.18 (95.7% ≥ 70) | **1.816 Å** over 162 Cα |
| **3UMH** (E2) | X-ray, 2.00 Å | 180 (residues 388–567) | 23.4% | 90.49 (100% ≥ 70) | **1.832 Å** over 180 Cα |

The folded domains agree closely with AlphaFold (RMSD < 2 Å; pLDDT ≈ 88–90), while the experimental structures cover only 21–23% of the full protein. This is not a disagreement but a complementarity: crystallography resolves ordered domains, whereas AlphaFold provides a full-length hypothesis including regions that remain experimentally unresolved.

![Figure 2.1 — AlphaFold pLDDT profile and experimental coverage of APP.](../figures/app_alphafold_plddt_coverage.png)

*Figure 2.1 — AlphaFold pLDDT per residue for `AF-P05067-F1` (global 67.38) with the regions resolved by PDB `4PWQ` and `3UMH`. The folded E1/E2 regions have high pLDDT, whereas the N- and C-terminal regions are mostly low-confidence/disordered.*

### Interactions, AlphaFold Server model and CB-Dock2 cavities

UniProt annotates binding sites in APP for:

- **Cu²⁺**: residues 147, 151, 168 and 677, 681, 684, 685;
- **Zn²⁺**: residues 183, 186, 187 and 677, 681, 684, 685;
- **heparin**: residues 96–110;
- **DNA/RNA**: no binding site is annotated, so no nucleic-acid entity was added.

An **AlphaFold Server** job was run for the APP protein alone (Job A, no ions). The server exports mmCIF models; the top model (`model_0`) was converted to PDB with `scripts/cif_to_pdb.py` (`data/part2/protein/alphafold_server_APP_protein.cif` → `data/part2/protein/alphafold_server_APP_protein.pdb`; 770 residues, chain A, 6,091 atoms, no HETATM). This protein-only PDB was submitted to **CB-Dock2** for blind cavity detection without a ligand. The click-by-click protocol is in `0-ressources/part2_manual_webservers.md`.

**Table 2.3 — CB-Dock2 cavities detected on the protein-only AlphaFold Server model.**

| Rank | Volume (Å³) | Centre x, y, z (Å) | Box size x × y × z (Å) | Contact residues |
|---:|---:|---|---|---:|
| **1** | **16,782** | −11.782, 3.438, −1.089 | 30 × 30 × 30 | 120 |
| **2** | **3,143** | −4.404, −0.102, 17.431 | 28 × 17 × 16 | 39 |
| **3** | **1,838** | 10.972, −7.543, −23.157 | 19 × 17 × 15 | 29 |
| 4 | 856 | 0.158, 2.344, −27.041 | 11 × 18 × 16 | 27 |
| 5 | 323 | 7.485, −5.179, −2.869 | 10 × 12 × 13 | 17 |

Full cavity records (including residue-level contacts) are saved in `data/part2/protein/APP_AlphaFoldServer_cavities.csv`; the raw CB-Dock2 output is `data/part2/protein/APP_AlphaFoldServer_CurPockets_info.txt`. The **largest cavity (rank 1, 16,782 Å³)** spans contacts across E1/E2 (e.g. residues 35–40, 146–178, 297–325 and 458–581) and is likely shaped by the open/disordered conformation of the model; it should not automatically be interpreted as a single druggable pocket. The smaller cavities **rank 2 (3,143 Å³; contacts including 208–217, 385–395, 447–468 and 503–526)** and **rank 3 (1,838 Å³; contacts including 122–129, 171–183 and 748–764)** are more pocket-like candidates. Because the model contains long low-confidence/disordered regions and was run without ions or a ligand, these cavities are **hypotheses to guide docking**, not validated binding sites.

A second AlphaFold Server job (**Job B**) was run with one **Zn²⁺** and one **Cu²⁺** to test the UniProt ion annotations (`data/part2/protein/alphafold_server_APP_with_ions.cif`, converted to `data/part2/protein/alphafold_server_APP_with_ions.pdb`; top model `model_0`, ranking score 0.79, mean protein pLDDT 64.0). Its protein chain differs substantially from the protein-only Job A model (Cα RMSD **33.6 Å** over the 770 equivalent Cα atoms), reflecting the large flexible/disordered regions of APP. The two ions are placed close together (1.7 Å apart) in a pocket lined by **His388, His457 and His507** (plus Trp210 and Met458), with ion pLDDT values of only ~67–68, rather than at the annotated E1 Cu²⁺/Zn²⁺ sites (residues 147–168/183–187; `data/part2/protein/alphafold_server_APP_with_ions_analysis.json`). This ion placement should therefore **not be over-interpreted biologically**; the unusually short 1.7 Å Zn–Cu separation also suggests a modelling artefact rather than a validated binuclear site. The protein-only Job A model remained the input for CB-Dock2 as specified.

## 2.3 Transcriptome

### Dataset and preprocessing

We used GEO dataset **GSE1297** (platform **GPL96**, Affymetrix Human Genome U133A array), which profiles hippocampal tissue from **31 donors**: **9 controls, 7 incipient AD, 8 moderate AD and 7 severe AD** (Blalock et al., 2004). The series matrix and GPL96 annotation were downloaded from NCBI GEO (`scripts/part2_3_transcriptome.py`; raw files in `0-ressources/rawData/geo/`).

Preprocessing steps:

1. Parse sample metadata (group, MMSE, Braak, NFT, age, sex, PMI) and verify the group counts.
2. Transform MAS5-like signal intensities with **log2(x + 1)** to stabilise variance.
3. Apply **quantile normalisation** across the 31 arrays so that every array shares the same intensity distribution; QC medians/IQRs are saved in `data/part2/transcriptome/geo_qc_summary.csv`.
4. Filter probes with mean log2 intensity **< 5** and retain probes annotated to a gene symbol in GPL96. This left **18,607 probes** corresponding to **12,021 unique genes**.

![Figure 2.2 — Per-sample log2 intensity distributions before and after quantile normalisation.](../figures/geo_qc_normalization.png)

*Figure 2.2 — QC of the 31 GSE1297 arrays. Quantile normalisation equalises the per-sample medians and interquartile ranges; the biological signal is analysed on the normalised log2 values.*

### Differential expression: AD versus control

We compared **all AD samples** (Incipient + Moderate + Severe, **n = 22**) with **controls (n = 9)** using a two-sided **Welch t-test** on log2-normalised values, with **Benjamini–Hochberg FDR** correction across 18,607 probes. Effect size is the difference in group means (`log2FC = mean_AD − mean_Control`).

- **No probe reached FDR < 0.05**; the smallest adjusted p-value was **0.147**. This reflects the limited sample size, inter-individual heterogeneity and the severity spectrum of the cohort.
- At a **nominal exploratory threshold** (`p < 0.05` and `|log2FC| ≥ 0.5`), **968 probes / 877 unique genes** were retained: **322 upregulated** and **591 downregulated** in AD. These are nominal associations, not FDR-confirmed discoveries.
- The strongest nominal signals are shown in Table 2.4; all 18,607 tested probes are in `data/part2/transcriptome/geo_de_results.csv`, and the best probe per gene is in `data/part2/transcriptome/geo_de_genes.csv`.

**Table 2.4 — Top genes by nominal p-value (AD vs control).**

| Gene | log2FC | p-value | BH-adjusted p |
|---|---:|---:|---:|
| PDC | −1.47 | 7.9 × 10⁻⁶ | 0.147 |
| B4GALT6 | −1.56 | 3.5 × 10⁻⁵ | 0.210 |
| MRPL15 | −0.70 | 4.8 × 10⁻⁵ | 0.210 |
| IL9R | +1.34 | 5.9 × 10⁻⁵ | 0.210 |
| FAR2 | −1.50 | 1.0 × 10⁻⁴ | 0.210 |
| MIIP | +0.65 | 1.2 × 10⁻⁴ | 0.210 |
| TUBG2 | −0.45 | 1.2 × 10⁻⁴ | 0.210 |
| EEF1D | −1.03 | 1.3 × 10⁻⁴ | 0.210 |

![Figure 2.3 — Volcano plot of AD versus control differential expression.](../figures/volcano_ad_vs_control.png)

*Figure 2.3 — Volcano plot for AD (n = 22) versus control (n = 9). Dashed lines mark p = 0.05 and |log2FC| = 0.5. Genes exceeding both nominal thresholds are coloured (blue = down in AD, red = up in AD); APP, APOE, GFAP and CLU are labelled for context but are not FDR-significant.*

![Figure 2.4 — Heatmap of the top 30 nominally significant genes.](../figures/heatmap_top_de_genes.png)

*Figure 2.4 — Z-scored expression of the top 30 nominally significant genes across the 31 donors, ordered by group (C = Control, I = Incipient, M = Moderate, S = Severe).*

### Functional enrichment

We submitted the **877 nominal genes** to **Enrichr** (GO Biological Process 2023 and KEGG 2021 Human) and also analysed the upregulated and downregulated subsets separately (`data/part2/transcriptome/geo_enrichment*.csv`).

**Table 2.5 — Selected Enrichr terms for the nominal AD gene set (all 877 genes).**

| Database | Term | Adjusted p |
|---|---|---:|
| GO BP | Chemical Synaptic Transmission (GO:0007268) | 1.71 × 10⁻⁴ |
| GO BP | Anterograde Trans-Synaptic Signaling (GO:0098916) | 1.71 × 10⁻⁴ |
| GO BP | Axon Guidance (GO:0007411) | 0.0114 |
| GO BP | Neurotransmitter Secretion (GO:0007269) | 0.0114 |
| KEGG | Calcium signaling pathway | 4.78 × 10⁻⁴ |
| KEGG | Long-term potentiation | 0.0188 |
| KEGG | Axon guidance | 0.0188 |
| KEGG | cAMP signaling pathway | 0.0188 |

The directional analysis showed that the **downregulated** genes drive the synaptic/neuronal signal: GO *Chemical Synaptic Transmission* (adjusted p = 8.7 × 10⁻⁸), *Neurotransmitter Secretion* (3.2 × 10⁻⁴) and KEGG *Pathways of neurodegeneration* (1.1 × 10⁻⁴), *Alzheimer disease* (0.0041), *Synaptic vesicle cycle* (0.0066) and *Calcium signaling* (6.0 × 10⁻⁵). Upregulated genes had much weaker enrichment (no GO BP term < 0.05; only KEGG *Hematopoietic cell lineage* at 0.047).

![Figure 2.5 — Top enriched GO BP and KEGG terms.](../figures/enrichment_top_terms.png)

*Figure 2.5 — Combined GO Biological Process 2023 and KEGG 2021 Human terms enriched among the 877 nominal genes. The bar length is −log10(adjusted p-value); full terms and gene lists are in `data/part2/transcriptome/geo_enrichment_go_bp.csv` and `data/part2/transcriptome/geo_enrichment_kegg.csv`.*

**Interpretation and limitations.** Even though no individual gene survives FDR correction, the nominal gene set is coherent: AD hippocampus shows a coordinated **downregulation of synaptic transmission, neurotransmitter secretion, calcium signalling and long-term potentiation** programmes, with KEGG neurodegeneration/Alzheimer disease terms among the downregulated genes. This agrees with synapse loss as an early feature of AD. These results are **hypothesis-generating**: the analysis is bulk tissue, cross-sectional and unadjusted for age, sex, PMI, Braak stage or NFT; the AD group mixes three severity stages; Enrichr was run on a nominal list. They should not be presented as validated AD biomarkers.

## Reproducibility and output files

```bash
source .venv/bin/activate
python scripts/part2_1_disease_genes.py
python scripts/part2_2_protein.py        # add --force to re-download source files
python scripts/part2_3_transcriptome.py
# AlphaFold Server mmCIF -> PDB (manual Job A output already converted)
python scripts/cif_to_pdb.py data/part2/protein/alphafold_server_APP_protein.cif data/part2/protein/alphafold_server_APP_protein.pdb
```

Key outputs: `data/part2/genes/ad_genes.csv`, `data/part2/genes/APP_NM_000484.fasta`, `data/part2/protein/P05067.fasta`, `data/part2/protein/app_pdb_structures.csv`, `data/part2/protein/app_structure_comparison.json`, `data/part2/protein/app_alphafold_plddt.csv`, `data/part2/protein/app_alphafold_info.json`, `data/part2/protein/alphafold_server_APP_protein.cif`, `data/part2/protein/alphafold_server_APP_protein.pdb`, `data/part2/protein/APP_AlphaFoldServer_cavities.csv`, `data/part2/protein/APP_AlphaFoldServer_CurPockets_info.txt`, `data/part2/transcriptome/geo_sample_metadata.csv`, `data/part2/transcriptome/geo_qc_summary.csv`, `data/part2/transcriptome/geo_de_results.csv`, `data/part2/transcriptome/geo_de_genes.csv`, `data/part2/transcriptome/geo_de_summary.json`, `data/part2/transcriptome/geo_enrichment*.csv`; figures in `figures/`. Scripts and small output files should be included in the supplementary zip; raw GEO/PDB downloads may stay excluded.

## References

1. NCBI GEO, **GSE1297** — *Incipient Alzheimer's Disease: Microarray Correlation Analyses*: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1297>
2. NCBI GEO, **GPL96** annotation: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96>
3. Blalock EM, Geddes JW, Chen KC, Porter NM, Markesbery WR, Landfield PW. Incipient Alzheimer's disease: microarray correlation analyses reveal major transcriptional and tumor suppressor responses. *PNAS* 2004;101(7):2173–2178. PMID: 14769913.
4. NCBI RefSeq, **NM_000484.4** (APP mRNA): <https://www.ncbi.nlm.nih.gov/nuccore/NM_000484.4>
5. UniProtKB, **P05067** (Amyloid-beta precursor protein): <https://www.uniprot.org/uniprotkb/P05067>
6. RCSB PDB, **4PWQ**: <https://www.rcsb.org/structure/4PWQ>; **3UMH**: <https://www.rcsb.org/structure/3UMH>
7. AlphaFold DB, **AF-P05067-F1**: <https://alphafold.ebi.ac.uk/entry/P05067>
8. Enrichr / GO Biological Process 2023 / KEGG 2021 Human: <https://maayanlab.cloud/Enrichr/>
9. AlphaFold Server: <https://alphafoldserver.com>; CB-Dock2: <https://cadd.labshare.cn/cb-dock2/php/index.php>
10. DisGeNET / CTD gene–disease associations (source fields of the provided disease–gene table): <https://www.disgenet.org/> and <https://ctdbase.org/>
