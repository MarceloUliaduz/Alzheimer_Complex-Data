# Part 5.1 — Biomedical text processing and named entity recognition

**Source.** Scheltens P, De Strooper B, Kivipelto M, Holstege H, Chételat G, Teunissen CE, Cummings J, van der Flier WM. *Alzheimer's disease.* Lancet 2021;397(10284):1577–1590. PMID **33667416**, DOI **10.1016/S0140-6736(20)32205-4**. The PubMed abstract was used as a single paragraph; the title was kept out of the NER input.

**Preprocessing.** The text was whitespace-normalized (1,294 characters), sentence-split with scispaCy's `en_core_sci_sm` into **8 sentences / 218 tokens**, and tokenized with the biomedical tokenizer. Case, Greek letters, hyphens, and punctuation were preserved; no stop-word removal, stemming, or lowercasing was applied before NER. All offsets refer to `data/part5/preprocessed/abstract_clean.txt`.

**Models and gold standard.** Four scispaCy pipelines were run independently on the same text: `en_core_sci_sm` (untyped baseline), `en_ner_bc5cdr_md` (`DISEASE`, `CHEMICAL`), `en_ner_bionlp13cg_md` (`GENE_OR_GENE_PRODUCT`, etc.), and `en_ner_jnlpba_md` (`PROTEIN`, `DNA`, etc.). A flat gold standard of **14 mentions** was annotated manually: 9 disease (AD ×7, dementia ×2), 1 gene (APOE), and 4 protein (amyloid β ×2, tau, phosphorylated tau). Drug-class phrases (`anti-amyloid β`, `anti-tau`, `anti-inflammatory strategies`), the anaphor `the disease`, and diagnostics/biomarkers were recorded as out of scope. Each model was scored only on the types it targets; BioNLP13CG's `GENE_OR_GENE_PRODUCT` was treated as a gene/protein supertype.

**Results.** Relaxed matching allows overlapping spans; exact matching requires identical boundaries.

| Model | Scored on | Gold | Pred | TP / FP / FN | P / R / F1 (relaxed) | P / R / F1 (exact) |
|---|---|---:|---:|---:|---|---|
| `en_core_sci_sm` | span-only, all types | 14 | 59 | 14 / 45 / 0 | 0.237 / 1.000 / 0.384 | 0.203 / 0.857 / 0.329 |
| `en_ner_bc5cdr_md` | `DISEASE` | 9 | 8 | 8 / 0 / 1 | 1.000 / 0.889 / 0.941 | 1.000 / 0.889 / 0.941 |
| `en_ner_bionlp13cg_md` | gene + protein | 5 | 4 | 2 / 2 / 3 | 0.500 / 0.400 / 0.444 | 0.250 / 0.200 / 0.222 |
| `en_ner_jnlpba_md` | `PROTEIN` | 4 | 3 | 1 / 2 / 3 | 0.333 / 0.250 / 0.286 | 0.333 / 0.250 / 0.286 |

**Examples.**

| Outcome | Model | Mention | Type / identifier | Comment |
|---|---|---|---|---|
| Correct | BC5CDR | Alzheimer's disease | Disease; UMLS `C0002395`, MeSH `D000544` | 6/7 AD and both dementia mentions correct |
| Correct | BC5CDR | dementia | Disease; MeSH `D003704` | distinct from AD |
| Correct | BioNLP13CG | APOE | Gene; NCBI Gene `348`, UniProt `P02649` | correct span; supertype label |
| Correct | JNLPBA | amyloid β | Protein; UniProt `P05067`, MeSH `D016229` | one of two amyloid mentions |
| Missed | all specialized | tau | Protein; UniProt `P10636`, MeSH `D016875` | no model detects tau |
| Missed | all specialized | phosphorylated tau | Protein; same | core splits it into two spans |
| Missed | BC5CDR | Alzheimer's disease in “AD-associated genetic risk loci” | Disease; `C0002395` / `D000544` | nested mention missed |
| Error | BC5CDR | APOE / amyloid β | `CHEMICAL` | correct span, wrong type |
| Error | JNLPBA | APOE alleles | `DNA` | wrong type and boundary |
| Error | JNLPBA | heritable factors | `PROTEIN` | spurious |
| Error | BioNLP13CG / JNLPBA | anti-amyloid, anti-tau | gene/protein | out-of-scope drug classes |

**Brief evaluation.** BC5CDR performed best on its target type: perfect disease precision and one miss, the AD mention nested in “AD-associated genetic risk loci”. Its `CHEMICAL` labels for APOE and amyloid β are type errors, not recognition failures. BioNLP13CG and JNLPBA were sparse and domain-shifted: between them they produced only one exact gene hit (APOE) and one exact protein hit (amyloid β), and neither found tau or phosphorylated tau. The core model found all 14 mentions at least partially but produced 45 non-gold spans; it is useful as a high-recall candidate generator, not as a typed NER system. The main error pattern is **type/schema confusion around genes and proteins**: BC5CDR calls APOE and amyloid β chemicals, BioNLP13CG merges genes and proteins, and JNLPBA calls APOE alleles DNA. No named drugs occur in the abstract, so drug NER cannot be assessed; only drug-class phrases are present.

**Limitations.** One review abstract, 14 gold mentions, a single annotator, flat annotations, and no automated identifier linking. The results illustrate model behaviour on this text rather than general NER performance.

**Reproducibility.**

```bash
source .venv-nlp/bin/activate
python scripts/part5_1_ner.py
```

Outputs: `data/part5/ner_gold.csv`, `ner_out_of_scope.csv`, `ner_predictions.csv`, `ner_evaluation_summary.csv`, `ner_evaluation_matches.csv`, `ner_errors.csv`, and `ner_out_of_schema.csv`; token/sentence tables are under `data/part5/preprocessed/`.
