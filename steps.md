# Steps

Working order for the *Complex Data in Health* practical assignment on **Alzheimer's disease** (UMLS CUI `C0002395`). Tick as you go. The file/command in parentheses is a hint to the resource or expected output. Adapt it to the final layout.

> Deadline: **20 Dec 2026, 23:59** - Presentation: **22 Dec 2026, 15:00** (10 min, all members present).

## to get the environment :
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```
do this everytime, before you start working on the project (on the project root) :
```bash
source .venv/bin/activate
```
## Repository layout
What each folder contains:
- `scripts/` - Python/Bash scripts and notebooks that produce the results (one script per analysis step).
- `data/` - small, cleaned, shareable tables organised by part: `part2/genes/`, `part2/protein/`, `part2/transcriptome/`, `part3/network/` (add `part1/`, `part4/`, `part5/` as needed). Never commit large raw datasets, and document the data source (scripts or method).
- `figures/` - exported figures (PNG/SVG/PDF) referenced in the report. (sams, give the source)
- `report/` - report source and later, the final PDF.
- `supplementary/` - material bundled into the submission zip (FASTA, PDB, figures, scripts copy, etc.).

## 0. Prepare and frame
- [x] Disease chosen and justified: Alzheimer's disease (AD) - see `README.md`
- [x] UMLS CUI identified: `C0002395`
- [x] Disease hypotheses summarised (cholinergic vs amyloid) in `README.md`
- [x] Candidate imaging dataset found: Kaggle *Alzheimer's Multiclass Dataset* (`README.md`)
- [x] Confirm the group of 3 and the registration email sent on 27 Oct 2026
- [x] Create the working folders listed in **Repository layout** (`scripts/`, `data/`, `figures/`, `report/`, `supplementary/`)
- [x] Set up a reproducible Python environment (see **Python environment** below)
- [x] Write the preprocessing script (`scripts/preprocess_networks.py`) and commit **only small cleaned outputs** in `data/` (the raw files are ~42 MB total, so do not commit them)

### Python environment (same versions for everyone)
Commit a **dependency file**, never the virtualenv. Pick one tool:
- [x] **pip + venv**: pin exact versions with `pip freeze > requirements.txt`; commit it. Colleagues run `python -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt`.
- [x] Pin the Python version with a `.python-version` file (3.12.3) and mention it in `README.md`.
- [x] Add `.venv/`, `__pycache__/`, `.ipynb_checkpoints/` to `.gitignore`.
- [x] Required libraries: `pandas`, `networkx`, `scipy`, `statsmodels`, `matplotlib`, `requests`, `scikit-learn`.

## 1. Medical terminologies and semantic datasets (Part 1)
### 1.1 Disease general information
- [x] UMLS CUI: `C0002395`
- [x] Collect other codifications: MeSH, ICD-10/ICD-11, SNOMED CT, OMIM, MedGen
- [x] Pull rigorous information from official sources (NCBI MedGen, MeSH, GeneReviews, EMBL/Ensembl)
- [x] Write a well-cited disease-information paragraph (definition, epidemiology, aetiology)

### 1.2 SPARQL query
- [x] Pick a SPARQL endpoint (e.g. Wikidata, DBpedia, a biomedical endpoint) and inspect annotation properties for the CUI
- [x] Save the query and raw results (`scripts/sparql_ad.rq`, `data/part1/sparql_results.*`)
- [x] Write a **≤ 5-line** summary highlighting the key findings
- Note: Doubts to **Andrea Álvarez Pérez**

## 2. Bioinformatics (Part 2)
> Report draft: `report/part2_report.md` · Learning guide: `0-ressources/part2_learning_guide_fr.md` · Manual web servers: `0-ressources/part2_manual_webservers.md`
> Note: the UniProt accession used here is **APP / P05067** 
### 2.1 Disease genes
- [x] Query MedGen / DisGeNET for AD-associated genes and save the list (`data/part2/genes/ad_genes.csv`)
- [x] Select representative genes (e.g. `APP`, `PSEN1`, `PSEN2`, `APOE`, `MAPT`) and explain their link to AD
- [x] Retrieve one gene sequence in FASTA from NCBI Gene/Nucleotide (`data/part2/genes/APP_NM_000484.fasta`)
- [x] Keep the chosen gene FASTA in the supplementary material (`supplementary/APP_NM_000484.fasta`; protein `supplementary/P05067.fasta` also included)

### 2.2 Proteins
- [x] Record the assigned UniProt accession (e.g. APP `P05067`, APOE `P02649`, PSEN1 `P49768`)
- [x] Download the protein sequence (`data/part2/protein/P05067.fasta`)
- [x] Describe the protein function and its relationship to AD
- [x] Download the experimental PDB from RCSB and note the method (X-ray, NMR, Cryo-EM)
- [x] Fetch the AlphaFold model (AlphaFold DB / AlphaFold Server) and note confidence (pLDDT)
- [x] Compare experimental vs predicted structure (missing/disordered regions, coverage)
- [x] Check interactions with DNA/RNA/ligands/ions and include them in the AlphaFold Server query if relevant (Job B with Zn²⁺/Cu²⁺ done; no DNA/RNA annotated)
- [x] Run cavity detection on the AlphaFold PDB (without entity type) with **CB-Dock2** and save cavity centres/sizes

### 2.3 Transcriptome
- [x] Find an AD **GEO** dataset with expression values and sample annotations (e.g. brain tissue)
- [x] Download the expression matrix and metadata (`data/part2/transcriptome/geo_*`)
- [x] Preprocess: normalisation, log transform, QC
- [x] Differential expression AD vs control (`scripts/differential_expression.*`)
- [x] Functional enrichment (GO/KEGG) on the DE genes
- [x] Save result tables and figures (volcano, heatmap)
- [x] Doubts to **Paloma Tejera Nevado**

## 3. Network medicine (Part 3)
### 3.0 Preprocess the provided files
- [x] `disease_gene.tsv`: lowercase disease names; keep types that are **not** `group`/`phenotype`; keep diseases with **≥ 10 genes**
- [x] `drug_target.csv`: keep only `organism == Humans`; identify drugs by `Name`
- [x] `PPI.csv`: build the interactome, drop duplicates/self-loops, check symbol/ID mapping
- [x] Save all cleaned files in `data/` (compressed: `data/part3/network/disease_gene_clean.tsv.gz`, `data/part3/network/drug_target_human.csv.gz`, `data/part3/network/ppi_clean.csv.gz`)

### 3.1 Disease module
- [ ] Map AD genes onto the PPI and build the induced subgraph (largest connected component)
- [ ] Report the module size (genes, nodes, edges)
- [ ] Test significance against random size-matched modules (degree-preserving or random modules); compute z-score / p-value
- [ ] Plot the significance (histogram of random module sizes + observed value)
- [ ] Export the subgraph and render a clean figure (Gephi or Python/networkx)

### 3.2 Disease separation
- [ ] Choose an apparently overlapping disease (e.g. Parkinson's) and an apparently distant one; justify both
- [ ] Compute the separation between the two disease modules in the interactome
- [ ] Compare the values and discuss the implications

### 3.3 Disease–drug proximity
- [ ] Select drugs whose targets fall in/near the AD module
- [ ] Compute the proximity metric (closest/centre distance) for the candidates
- [ ] Rank repurposing opportunities and discuss them
- [ ] Doubts to **Lucía Prieto Santamaría**

## 4. Medical images - Data-Selection Dossier (Part 4, code-free)
### A. Disease justification
- [x] Disease relevance and hypotheses started (`README.md`)
- [ ] Write clinical relevance and imaging modalities (MRI, PET, CT)
- [ ] Describe characteristic visual features (e.g. hippocampal atrophy, ventricular enlargement)
- [ ] State the primary computational task (multi-class classification: AD / MCI / CN)

### B. Dataset audit
- [ ] List candidate datasets (Kaggle, OASIS, ADNI, TCIA, PhysioNet, Grand Challenge)
- [ ] Audit each: patient-level split, label origin/reliability, demographics, image quality, licence

### C. Dataset selection
- [x] Candidate selected: Kaggle *Alzheimer's Multiclass Dataset* (`README.md`)
- [ ] Justify the selection against the alternatives

### D. Risks
- [ ] Discuss the five principal risks (e.g. data leakage, dataset bias, shortcut learning, augmented-image leakage, licence/ethics)

### E. Evaluation strategy
- [ ] Define metrics (accuracy, sensitivity/specificity, F1, AUC, per-class, calibration)
- [ ] Define the validation protocol (patient-level split, cross-validation)
- [ ] Keep it code-free

## 5. NLP and LLMs (Part 5)
### 5.1 Biomedical NER
- [x] Select one PubMed abstract on AD and save the text (`data/part5/pubmed_abstract.txt`)
- [x] Apply basic NLP preprocessing (tokenisation, sentence splitting)
- [x] Run a biomedical NER tool/model (scispaCy, PubTator or a biomedical Transformer)
- [x] Extract diseases, genes, proteins and drugs with identifiers (UMLS/MeSH) where available — no named drugs in the abstract; drug classes recorded as out of scope
- [x] Evaluate: correct predictions, missed entities, errors

### 5.2 LLM-based knowledge extraction
- [ ] Design **two** prompting strategies (e.g. zero-shot vs few-shot / schema-constrained)
- [ ] Request structured JSON (entities, relationships, supporting evidence)
- [ ] Run both on the same abstract and save the outputs (`data/llm_*`)
- [ ] Verify **at least three** relationships against reliable sources (PubMed, UniProt, DrugBank, DisGeNET)
- [ ] Discuss accuracy, completeness and possible hallucinations
- Note: Doubts to **Lucía Prieto Santamaría**

## 6. Figures and reproducibility
- [ ] Save all figures in `figures/` with descriptive names and reference them in the report
- [ ] Make scripts runnable from a clean environment; record commands in `README.md` or a `log.md`
- [ ] Keep raw datasets out of git (`ressources/` is already ignored)

## 7. Report (PDF, ≤ 10 pages)
- [ ] Outline aligned with Parts 1–5
- [ ] Write each section with sources and methods clearly stated
- [ ] Insert supporting figures and tables
- [ ] Check the page limit (≤ 10 pages including figures)
- [ ] Proofread and export the final PDF (`report/CDiH_Alzheimer_Report.pdf`)

## 8. Supplementary zip
- [ ] Include scripts/notebooks, cleaned tables, FASTA/PDB files, SPARQL query/results, figures and NLP/LLM outputs
- [ ] Exclude raw large datasets, `ressources/`, `.git` and caches
- [ ] Verify the archive contents before submitting

## 9. Submission and presentation
- [ ] Upload one PDF + one zip to Moodle by **20 Dec 2026, 23:59**
- [ ] Prepare 10-minute slides; every member presents a part
- [ ] Rehearse and anticipate questions
- [ ] Present on **22 Dec 2026, 15:00**

## 10. Mapping to the assignment brief
| Brief section | Deliverable | File / folder |
|---|---|---|
| 1.1 Terminologies | Disease info + codes (CUI, MeSH, ICD) | `report/`, `data/` |
| 1.2 SPARQL | Query + ≤ 5-line summary | `scripts/sparql_ad.rq`, `data/` |
| 2.1 Genes | Gene list + explanation + FASTA | `data/part2/genes/` |
| 2.2 Proteins | FASTA + PDB + classical vs AlphaFold + cavities | `data/part2/protein/`, `figures/` |
| 2.3 Transcriptome | DE + enrichment + figures | `scripts/`, `data/part2/transcriptome/`, `figures/` |
| 3.1 Module | Size + significance + subgraph figure | `scripts/`, `figures/` |
| 3.2 Separation | Overlap vs distant disease comparison | `scripts/`, `figures/` |
| 3.3 Proximity | Repurposing candidates | `scripts/`, `data/` |
| 4 Images | Data-Selection Dossier + 5 risks + evaluation | `report/` |
| 5 NLP/LLM | NER evaluation + two prompting strategies | `scripts/`, `data/` |
