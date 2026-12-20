This file should contain general informations and resources links about the assignment

## UMLS CUI Code : C0002395
## Image Dataset
Link : https://www.kaggle.com/datasets/aryansinghal10/alzheimers-multiclass-dataset-equal-and-augmented
## Alzheimer's disease hypothesis
> [!info] Resumed by Claude from [NCBI](https://www.ncbi.nlm.nih.gov/books/NBK499922/) lastly updated on February 12, 2024
### 1. The cholinergic hypothesis

**The basic idea:** acetylcholine (ACh) is a neurotransmitter essential for memory and learning. In AD, there is too little of it.

- **Cause of the deficit:** the neurons that produce ACh, located in a region called the _nucleus basalis of Meynert_, die very early in the disease.
- **Role of beta-amyloid:** it makes things worse by destroying cholinergic synapses (the contact points between neurons) and disrupting ACh release.
- **Clinical argument:** anticholinergic drugs (which block ACh) impair memory in elderly people, which supports the idea that ACh is important for cognition.

Current medications such as donepezil, which increase ACh levels, are based on this hypothesis.

### 2. The amyloid hypothesis

This is the **most widely accepted** theory, especially for inherited forms of the disease.

**The mechanism, step by step:**

1. Neurons have a membrane protein called **APP** (amyloid precursor protein).
2. Normally, APP is cut by **alpha-secretase** or **beta-secretase**, and the small fragments produced are harmless.
3. But if APP is cut **sequentially by beta-secretase and then by gamma-secretase**, this produces a 42-amino-acid peptide: **Aβ42**.
4. Aβ42 tends to clump into fibrils rather than being degraded normally.
5. These aggregates build up (amyloid plaques) and become **toxic to neurons**.

### In summary

|                     | Cholinergic                             | Amyloid                    |
| ------------------- | --------------------------------------- | -------------------------- |
| **Central problem** | Lack of acetylcholine                   | Accumulation of toxic Aβ42 |
| **Origin**          | Death of neurons in the nucleus basalis | Faulty cleavage of APP     |
| **Consequence**     | Memory and cognitive impairment         | Neuronal death             |

The two hypotheses are not mutually exclusive: the text itself states that beta-amyloid contributes to the cholinergic deficit, so they can fit together in a single process.

## Environment
- Python: **3.12.3** (pinned in `.python-version`)
- Dependencies: pinned in `requirements.txt`
- Setup:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### Part 5 NLP environment
scispaCy requires Python `<3.13` and NumPy `<2`, so it uses a separate environment:

```bash
python3 -m venv .venv-nlp
source .venv-nlp/bin/activate
pip install -r requirements-nlp.txt
python scripts/part5_1_ner.py
```

### Part 5.2 LLM extraction
The LLM prompts and OpenRouter runner are in `data/part5/llm/` and `scripts/part5_2_llm.py`. Copy the template, fill in the key, then run the comparison:

```bash
cp .env.example .env
# edit .env and set OPENROUTER_API_KEY
python scripts/part5_2_llm.py --dry-run
python scripts/part5_2_llm.py --strategy both --runs 3
```

The runner loads `.env` automatically; an exported `OPENROUTER_API_KEY` still takes precedence.

The default model is `mistralai/mistral-5-flash`, with normal sampling (`--top-p 1.0`) and three runs per strategy. It does not send `temperature` because the model does not list it as supported. Use `--seed 42` to pin the sampler, or `--json-mode object` if the strict schema is rejected. Prompts, raw responses, parsed JSON, relation table and validation results are written under `data/part5/llm/outputs/`.