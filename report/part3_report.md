# Part 3 — Network medicine

*Disease of interest: Alzheimer's disease (AD; UMLS CUI C0002395).* 

## 3.0 Data preparation

The supplied disease–gene and human drug–target tables were cleaned, and the PPI data were converted into an undirected interactome with duplicate edges and self-loops removed. The resulting network contains **18,453 proteins and 322,163 interactions** (LCC: 18,446 proteins); it includes **101 AD-associated genes**, of which **91** map to the interactome. The cleaned drug table contains 6,102 drugs and 3,392 distinct target proteins (21,674 unique drug–target pairs).

## 3.1 Alzheimer's disease module

The 91 mapped AD genes form an LCC of **46 proteins** (relative LCC = 46/91 = **0.505**). Against 1,000 random sets, the observed module is much larger than under full randomization (mean 4.64, SD 3.12; z = 13.25). More importantly, it remains larger under degree-preserving randomization (mean 26.95, SD 5.46; **z = 3.49, p = 0.0005**; normal approximation). This supports non-random clustering beyond the effect of protein degree. Prominent hubs include APP, PSEN1, A2M, MAPT and GSK3B; connectivity alone does not establish causality.

![Observed AD module compared with random LCC-size distributions](../Part3/figures/fig_3_1_significance.png)

![Largest connected component of the AD module](../Part3/figures/fig_3_1_module.png)

## 3.2 Disease separation

Parkinson disease was selected as a distinct neurodegenerative condition with molecular overlap; Polydactyly provides a contrasting condition. AD and Parkinson disease share **16 genes** (Jaccard = **0.094**), whereas AD and Polydactyly share none (Jaccard = **0**). Their mapped gene sets contain 91, 82 and 116 proteins respectively (AD, Parkinson disease and Polydactyly); the corresponding LCC sizes are 46, 40 and 51.

The separation score compares between-disease nearest-neighbour distances with within-disease distances (excluding each gene's distance to itself). The notebook uses all mapped genes, not only genes in each disease LCC. **AD–Parkinson: S = −0.217; AD–Polydactyly: S = +0.388.** The negative score is consistent with the shared genes and indicates topological proximity; the positive score indicates greater separation for Polydactyly. Molecular overlap can point to shared pathways or candidate shared targets and may motivate investigation of biological links between diseases. It does **not**, by itself, demonstrate clinical comorbidity, a common cause, or that a drug effective in one disease will work in the other. Conversely, network separation suggests fewer obvious shared targets in this interactome, not an absolute absence of biological connections.

Acute kidney insufficiency is a useful qualification: despite appearing clinically unrelated, it also shares 16 genes with AD (Jaccard ≈ **0.086**). Its overlap is close to Parkinson disease's, showing that gene-set overlap alone can reflect broad or non-specific annotations and should be interpreted with disease biology and network context. Its separation score was not calculated in this notebook, so it is not included in the separation comparison.

| Pair | Shared genes | Jaccard | Separation |
|---|---:|---:|---:|
| AD – Parkinson disease | 16 | 0.094 | −0.217 |
| AD – Polydactyly | 0 | 0.000 | +0.388 |

## 3.3 Drug repurposing candidates

Candidates were required to have at least one target in the 46-protein AD LCC, an exact approved status in the source table, and no more than 20 distinct targets; existing AD drugs were excluded, except donepezil as a positive control. With an exact approval match, **254** drugs are approved and **209** remain after the exclusions and target-count filter. The dataset does not specify the approved indication: this does not mean these drugs are approved to treat AD.

Proximity is the mean distance from each of the 91 mapped AD genes to its nearest drug target. The null distribution uses 1,000 degree-preserving random sets of 91 proteins; p-values are normal approximations. More negative z-scores indicate greater-than-expected proximity.

| Drug | Module-linked targets | Targets in PPI | Proximity | z | p (approx.) |
|---|---|---:|---:|---:|---:|
| Physostigmine | ACHE | 3 | 2.516 | −4.80 | <0.0001 |
| Lansoprazole | MAPT | 16 | 1.978 | −4.41 | <0.0001 |
| Canakinumab | IL1B | 1 | 2.341 | −4.18 | <0.0001 |
| Mecasermin | IGF1R, IGF2R, INSR | 10 | 1.934 | −3.81 | 0.0001 |
| Minocycline | CASP3, IL1B, VEGFA | 11 | 1.835 | −3.67 | 0.0002 |
| Donepezil (control) | ACHE, IL1B | 12 | 1.967 | −4.12 | <0.0001 |

![Drug–module proximity z-scores](../Part3/figures/fig_3_3_summary.png)

**What does the literature say?** Canakinumab has a biologically plausible anti-IL-1β rationale, but its phase 2 EXPLAIN-AD study was terminated early and did not show a significant cognitive benefit in the small evaluated sample ([trial summary](https://www.alzheimers.dev/trials/canakinumab-nct04795466)). Minocycline has anti-inflammatory and microglial effects in experimental models, but the 2-year MADE randomized trial found no slowing of cognitive or functional decline in mild AD ([Howard et al., 2020](https://www.ncbi.nlm.nih.gov/books/NBK556206/)). Mecasermin is recombinant IGF-1, making IGF signalling a plausible hypothesis, but evidence for IGF-1 supplementation in AD remains uncertain and is not direct evidence for mecasermin as an AD treatment ([review](https://pmc.ncbi.nlm.nih.gov/articles/PMC11790777/)). Lansoprazole has shown inhibition of AD-seed-dependent tau aggregation in cell and mouse models, but this remains preclinical evidence and other work reports potentially opposing effects on amyloid production ([2024 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11022852/); [amyloid study](https://pubmed.ncbi.nlm.nih.gov/23520537/)). Physostigmine has been studied clinically as an acetylcholinesterase inhibitor, but systematic review evidence finds limited benefit and frequent adverse effects ([Cochrane review](https://www.cochrane.org/evidence/CD001499_limited-evidence-effectiveness-physostigmine-symptomatic-treatment-alzheimers-disease)).

All five candidates have negative proximity z-scores, but this is not independent evidence of efficacy: candidate selection already requires a target inside the AD module, biasing the analysis towards proximity. The scores are therefore hypothesis-generating, not a therapeutic ranking. Network proximity does not establish target activation or inhibition, brain exposure, safety, or clinical benefit. Donepezil is a useful positive control, not a validation of the other candidates.

## Reproducibility

The analysis is implemented in the accompanying Google Colab notebook and uses 1,000 randomizations for the module and proximity analyses. The separation calculation excludes self-distances. No randomization test or p-value was computed for disease separation; those results are descriptive only.

## References

- Howard et al. (2020). *Minocycline 200 mg or 400 mg versus placebo for mild Alzheimer's disease: the MADE Phase II RCT*. NIHR. https://www.ncbi.nlm.nih.gov/books/NBK556206/
- Coelho Filho & Birks (2001). *Physostigmine for dementia due to Alzheimer's disease*. Cochrane Database of Systematic Reviews. https://www.cochrane.org/evidence/CD001499_limited-evidence-effectiveness-physostigmine-symptomatic-treatment-alzheimers-disease
- *Selection of lansoprazole from an FDA-approved drug library to inhibit Alzheimer's disease seed-dependent formation of tau aggregates* (2024). https://pmc.ncbi.nlm.nih.gov/articles/PMC11022852/
- *The proton-pump inhibitor lansoprazole enhances amyloid beta production* (2013). https://pubmed.ncbi.nlm.nih.gov/23520537/
- *Insulin-Like Growth Factor Signaling in Alzheimer's Disease: Pathophysiology and Therapeutic Strategies* (review). https://pmc.ncbi.nlm.nih.gov/articles/PMC11790777/
- EXPLAIN-AD, NCT04795466. https://www.alzheimers.dev/trials/canakinumab-nct04795466
