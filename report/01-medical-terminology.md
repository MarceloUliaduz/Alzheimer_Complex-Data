# 1 Medical terminologies and semantic datasets
## 1.1 General Information about Alzheimer's disease (AD)

AD is a neurodegenerative disease, which is the most common cause of dementia. [1] It leads to progressive decline in memory, comprehension, language and executive function. [2]
60-80% of the risk of AD can be ascribed to heritable factors, whereas lifestyle factors have no direct impact on it, but still can affect dementia symptoms. [3]
Usually the symptoms start to appear after age 65, which is called late-onset AD. When the disease occurs earlier, it's called early-onset AD.
In the last decade, new biomarkers could be developed. Those can in particular support earlier diagnosis.
In the earliest phase of the disease amyloid beta is accumulated, which induces the spread of tau pathology.
Modern biomarkers are obtained through amyloid and tau positron emission tomography (PET) and through measuring amyloid and tau-levels in plasma.
These discoveries lead to significant progress in the development of new medication that slows disease progression.

### Codifications in other terminologies

The same disease is referenced by different identifiers depending on the vocabulary. For the generic concept "Alzheimer's disease" (not the genetic subtypes) the key cross-references are:

| Terminology / vocabulary | Code | Source |
| --- | --- | --- |
| UMLS CUI | `C0002395` | [2] |
| MedGen (NCBI) | `1853` | [2] |
| MeSH | `D000544` | [4] |
| SNOMED CT | `26929004` | [2] |
| ICD-10 | `G30` (subtypes `G30.0` early-, `G30.1` late-onset) | [5] |
| ICD-11 | `8A20` | [6] |
| OMIM | `104300` | [7] |
| MONDO | `MONDO:0004975` | [2] |

## 1.2 SPARQL query
To retrieve the annotation property values, we use Ontobee, the default linked data server for Open Biological and Biomedical Ontology (OBO) Foundry library ontologies [8].
As an identifier for AD we use MONDO (see table above).
Cross-references (`oio:hasDbXref` + `skos:exactMatch`) include the codifications from the table above (e.g. UMLS, MedGen, MeSH, ICD-10/11) and add further vocabularies (ICD-9, DOID, HPO, GARD, EFO).
Two caveats: the SNOMED cross-reference is the related concept "Dementia due to Alzheimer's disease" (`142811000119104`), not "Alzheimer's disease" (`26929004`); and OMIM is absent from MONDO (taken from MedGen [2]).
The remaining annotation properties cover synonyms and term metadata.

### Sources

[1] https://www.ncbi.nlm.nih.gov/books/NBK499922/
[2] https://www.ncbi.nlm.nih.gov/medgen/1853
[3] https://www.thelancet.com/action/showPdf?pii=S0140-6736%2820%2932205-4
[4] https://meshb.nlm.nih.gov/record/ui?ui=D000544
[5] https://icd.who.int/browse10/2019/en#/G30
[6] https://icd.who.int/browse11/l-m/en#/http://id.who.int/icd/entity/1611724421
[7] https://omim.org/entry/104300
[8] https://ontobee.org/
