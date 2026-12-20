# Part 5 — Biomedical text processing and LLM-based extraction

## 5.1 Biomedical named entity recognition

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

## 5.2 LLM-based biomedical knowledge extraction

**Prompting strategies.** The same abstract was processed with two prompts on `mistralai/mistral-5-flash` via OpenRouter: a **zero-shot** prompt containing only instructions and a JSON schema, and a **few-shot** prompt with three examples from other diseases (BRCA1–breast cancer, alpha-synuclein–Parkinson's disease, TDP-43–ALS). Both used the same system prompt, schema, model, and normal sampling (`top_p=1.0`); `temperature` was not sent because the model does not list it as a supported parameter. Each strategy was run three times. The schema required `entities`, `relationships`, `evidence`, and `confidence`, with a fixed predicate set; evidence had to be a verbatim substring. The few-shot examples were deliberately non-AD to prevent copying the target entities.

**Results.** All six runs returned valid JSON with 4 entities and the same 3 relations; all evidence quotes were valid substrings.

| Strategy | Valid runs | Entities | Relations | Prompt tokens/run | Completion tokens/run |
|---|---:|---:|---:|---:|---:|
| Zero-shot | 3/3 | 4 | 3 | 883 | 1,011–1,437 |
| Few-shot | 3/3 | 4 | 3 | 1,474 | 1,085–1,841 |

The semantic result was identical across all runs; only entity ordering/IDs differed, and one few-shot run used a shorter evidence quote. One few-shot attempt initially hit the 2,000-token limit and was truncated mid-JSON; increasing `max_tokens` to 8,000 and recording `finish_reason` resolved this. The final run summary reports `finish_reason = stop` for all six calls.

**Extracted relations and verification.** Entities were normalised to AD (`UMLS:C0002395`; MeSH `D000544`), APOE (NCBI Gene `348`; UniProt `P02649`), amyloid β (UniProt `P05067`; MeSH `D016229`), and tau (UniProt `P10636`; MeSH `D016875`).

| Relation | Evidence in the abstract | Verification |
|---|---|---|
| APOE — `risk_factor_for` — AD | “of which the APOE alleles have the strongest association with the disease” | UniProt `P02649` annotates APOE as “Alzheimer disease 2” (OMIM `104310`); PubMed `8346443` reports APOE-ε4 as a major late-onset AD risk factor |
| amyloid β — `accumulates_in` — AD | “accumulating amyloid β” in the earliest phase of AD | UniProt `P05067` (APP) is annotated as “Alzheimer disease 1” (OMIM `104300`) and describes amyloid-β peptides as major plaque constituents; MeSH `D016229` identifies amyloid β peptides |
| tau — `pathology_in` — AD | “the spread of tau pathology” | UniProt `P10636` describes hyperphosphorylated tau as the main component of Alzheimer paired helical filaments (PHF/AD P-TAU); MeSH `D016875` identifies tau proteins |

All three relations are therefore supported by both the abstract and independent biomedical sources (accessed 2026-12-20).

**Brief evaluation.** Accuracy was high: all three extracted relations are correct, complete for the chosen target set, and supported by external sources, with no extra entities or hallucinated relations in the final outputs. Evidence quotes were verbatim and high confidence throughout. Few-shot prompting did **not** improve accuracy or completeness on this short, explicit abstract; it only increased the prompt from 883 to 1,474 tokens. The main potential hallucination risks — adding APOE-ε4 when the text says only “APOE alleles”, naming specific anti-amyloid drugs, or overstating “promising treatments” as proven efficacy — were not observed, likely because the prompt restricted extraction to explicitly stated relations and required verbatim evidence. The initial truncated run was a token-budget problem, not a prompting error.

**Limitations.** A single review abstract, a small and explicit relation set, one model, three runs, and manual verification. The drug–disease relation could not be assessed because the abstract contains only drug classes, not named drugs.

**Reproducibility.**

```bash
python scripts/part5_2_llm.py --strategy both --runs 3
```

Outputs: prompts and examples in `data/part5/llm/`; raw/parsed runs, `relations.csv`, `validation.csv`, and `run_summary.csv` in `data/part5/llm/outputs/`.
