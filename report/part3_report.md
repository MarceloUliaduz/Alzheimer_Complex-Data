# Part 3 — Network medicine

*Disease: Alzheimer's disease (AD), UMLS CUI `C0002395`.*

> **Status.** Section **3.0 is complete** and is reported below from the cleaned files. Sections **3.1–3.3 are method-ready drafts**: their result tables and figures are marked `[TO COMPLETE]` and must be filled only after the corresponding analyses are run. No numerical result is invented here.

## 3.0 Preprocessing of the provided network files

### Inputs and rules

The three files provided for the Network Medicine part were processed with `scripts/preprocess_networks.py`:

1. **`disease_gene.tsv`**
   - Disease names were lowercased.
   - Associations whose `diseaseType` was `group` or `phenotype` were removed.
   - Only diseases with **at least 10 associated genes** were retained.
2. **`drug_target.csv`**
   - Only rows with `organism == Humans` were kept.
   - Drugs were identified by their **`Name`** field.
3. **`PPI.csv`**
   - The protein–protein interaction (PPI) table was converted into an undirected interactome.
   - Self-loops and duplicate edges were removed.
   - Gene symbols and Entrez IDs were checked for consistency.

All cleaned tables are stored in `data/part3/network/` as compressed files.

### Results

**Table 3.1 — Effect of preprocessing on the three provided files.**

| File | Input rows | Output rows | Key retained quantities |
|---|---:|---:|---|
| `disease_gene.tsv` | 84,038 | 44,959 | **972 diseases**; **101 AD genes** |
| `drug_target.csv` | 26,817 | 22,948 | **6,102 unique drugs**; 3,392 unique targets |
| `PPI.csv` | 332,749 | 322,163 edges | **18,453 proteins**; 5,764 self-loops and 216 duplicate edges removed |

Additional checks on the cleaned interactome:

- The PPI network has **18,453 nodes and 322,163 edges**.
- It contains **4 connected components**; the largest connected component (LCC) has **18,446 proteins (99.96% of all nodes)**.
- Of the **101 AD seed genes**, **91 are present in the PPI**. The 10 absent genes are mostly microRNAs (`MIR100`, `MIR146A`, `MIR296`, `MIR3622B`, `MIR375`, `MIR4467`, `MIR505`, `MIR708`, `MIR766`) plus `SNAR-I`; this is expected because the interactome contains protein-coding proteins, whereas the disease–gene table also includes non-coding genes.
- **6,102 drugs** are retained after the human filter; **3,392 distinct target proteins** are represented, and 21,868 drug–target rows point to a target present in the PPI.

### Interpretation

The cleaning steps remove non-specific disease categories, very small disease entries, non-human drug targets, and trivial PPI artefacts. The resulting interactome covers almost all proteins in one large component, so the AD module can be searched in a connected network. The fact that 91/101 AD genes map to the PPI is a good coverage for the module analysis; the missing microRNAs should be mentioned as a limitation rather than forced into the network.

### Output files

- `data/part3/network/disease_gene_clean.tsv.gz`
- `data/part3/network/drug_target_human.csv.gz`
- `data/part3/network/ppi_clean.csv.gz`
- `data/part3/network/preprocessing_summary.json`

---

## 3.1 Disease module

### Method

1. Take the **101 AD genes** from the cleaned disease–gene table and retain the **91 genes present in the PPI**.
2. Build the **induced subgraph** of the interactome on these seed proteins.
3. Extract its **largest connected component (LCC)**: this is the disease module.
4. Report:
   - number of mapped seed genes;
   - module size (nodes);
   - number of edges inside the module;
   - relative LCC size (`rLCC = LCC size / mapped seed genes`).
5. Test module significance against random size-matched modules:
   - draw random gene sets of the same size from the PPI;
   - preserve the degree distribution as far as possible (degree-matched sampling);
   - for each random set, compute the LCC size;
   - calculate the **z-score** `z = (observed − mean_random) / sd_random` and an empirical p-value.
6. Plot the distribution of random LCC sizes with the observed value as a vertical line.
7. Export the module as GraphML/CSV and draw a clean subgraph with NetworkX or Gephi.

### Results

**Table 3.2 — AD disease module and significance.** `[TO COMPLETE]`

| Quantity | Value |
|---|---:|
| AD genes in cleaned table | 101 |
| AD genes mapped to PPI | 91 |
| Module nodes (LCC) | `[TO COMPLETE]` |
| Module edges | `[TO COMPLETE]` |
| Relative LCC (`rLCC`) | `[TO COMPLETE]` |
| Mean random LCC size | `[TO COMPLETE]` |
| z-score | `[TO COMPLETE]` |
| Empirical p-value | `[TO COMPLETE]` |

**Figure 3.1 — Distribution of random module sizes and observed AD module.** `[TO COMPLETE]`
Expected file: `figures/part3_module_significance.png`.

**Figure 3.2 — AD disease module subgraph.** `[TO COMPLETE]`
Expected file: `figures/part3_ad_module.png`.

### Interpretation

`[TO COMPLETE]` — State whether the observed module is larger/more connected than expected by chance, how strong the z-score is, and what the module suggests biologically (e.g. amyloid/tau, synaptic, immune/inflammatory, vascular proteins). Mention that a large LCC does not by itself prove causality.

---

## 3.2 Disease separation

### Choice of diseases

- **Overlapping disease:** Parkinson's disease (neurodegenerative disease with shared ageing, synaptic and mitochondrial mechanisms).
- **Distant disease:** breast cancer (expected to have little molecular overlap with AD).

Both choices should be checked against the cleaned disease table before the final calculation. If one of these diseases has fewer than 10 genes after preprocessing, replace it with another well-populated disease and justify the replacement.

### Method

1. Build the disease module for each disease as in Section 3.1.
2. Compute the mean shortest path length:
   - `<d_AA>` within the AD module;
   - `<d_BB>` within the other disease module;
   - `<d_AB>` between proteins of the two modules.
3. Compute the separation:
   - `S_AB = <d_AB> − (<d_AA> + <d_BB>) / 2`.
   - `S_AB ≤ 0` indicates overlapping/close modules; larger positive values indicate separation.
4. Assess significance by comparing the observed separation with random modules of the same size; report z-score and empirical p-value.
5. Compare the overlapping candidate and the distant candidate.

### Results

**Table 3.3 — Separation between AD and the two selected diseases.** `[TO COMPLETE]`

| Disease | Genes in table | Mapped to PPI | Module size | `<d_AA>` | `<d_BB>` | `<d_AB>` | Separation `S_AB` | z-score | p-value |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Parkinson's disease | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` |
| Breast cancer | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` |

### Interpretation

`[TO COMPLETE]` — Explain whether AD is topologically closer to Parkinson's disease than to breast cancer, and what this means for shared molecular mechanisms versus disease specificity. Do not over-interpret a single distance value; mention network coverage, module size and randomisation.

---

## 3.3 Disease–drug proximity

### Method

1. Use the cleaned `drug_target_human.csv.gz` table.
2. Map each drug's target(s) to the PPI.
3. For each drug, compute its distance to the AD module:
   - **closest distance:** minimum shortest-path length between any AD protein and any drug target;
   - **mean/centre distance:** average shortest-path length from the AD module to the drug targets.
4. Rank drugs by proximity (smaller distance = closer to the AD module).
5. Exclude drugs already specifically indicated for AD, and highlight candidates whose targets are inside or directly adjacent to the module.
6. Discuss the top candidates as **repurposing hypotheses**, not validated treatments.

### Results

**Table 3.4 — Top repurposing candidates by proximity to the AD module.** `[TO COMPLETE]`

| Rank | Drug | Target(s) | Target in AD module? | Closest distance | Mean distance | Proximity score | Comment |
|---:|---|---|---|---:|---:|---:|---|
| 1 | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` |
| 2 | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` |
| 3 | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` | `[TO COMPLETE]` |

**Figure 3.3 — Proximity distribution and selected candidates.** `[TO COMPLETE]`
Expected file: `figures/part3_drug_proximity.png`.

### Interpretation

`[TO COMPLETE]` — Discuss whether the closest drugs target proteins already implicated in AD biology (e.g. amyloid/tau, synaptic, inflammatory or vascular pathways), and state clearly that proximity is a prioritisation signal, not evidence of clinical efficacy.

---

## Reproducibility and expected outputs

Planned commands once the 3.1–3.3 scripts are written:

```bash
source .venv/bin/activate
python scripts/preprocess_networks.py
python scripts/part3_1_module.py
python scripts/part3_2_separation.py
python scripts/part3_3_drug_proximity.py
```

Expected outputs:

- `data/part3/network/` — cleaned input tables;
- `data/part3/module/` — AD module nodes/edges and randomisation results;
- `data/part3/separation/` — separation values for the selected diseases;
- `data/part3/proximity/` — drug proximity rankings;
- `figures/part3_module_significance.png`, `figures/part3_ad_module.png`, `figures/part3_drug_proximity.png`.

## References

1. Menche J, Sharma A, Kitsak M, et al. Uncovering disease-disease relationships through the incomplete interactome. *Science* 2015;347(6224):1257601. <https://doi.org/10.1126/science.1257601>
2. Ghiassian SD, Menche J, Barabási A-L. A disease module detection (DIAMOnD) algorithm derived from a systematic analysis of connectivity patterns of disease proteins in the human interactome. *PLOS Computational Biology* 2015;11(4):e1004120. <https://doi.org/10.1371/journal.pcbi.1004120>
3. Guney E, Menche J, Vidal M, Barabási A-L. Network-based in silico drug efficacy screening. *Nature Communications* 2016;7:10331. <https://doi.org/10.1038/ncomms10331>
4. Barabási A-L, Gulbahce N, Loscalzo J. Network medicine: a network-based approach to human disease. *Nature Reviews Genetics* 2011;12:56–68. <https://doi.org/10.1038/nrg2918>
5. Course material: *Network medicine summary* and *CDH — Disease Networks* (provided in `0-ressources/slides_etc/`).
6. Provided data: `disease_gene.tsv`, `drug_target.csv`, `PPI.csv`; cleaned versions in `data/part3/network/`.
