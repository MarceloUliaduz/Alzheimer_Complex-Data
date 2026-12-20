# Part 4 — Medical Imaging Data-Selection Dossier

**Disease:** Alzheimer's disease (AD)  
**Selected dataset:** OASIS-1 (original research cohort)  
**Proposed task:** Patient-level classification using structural T1-weighted MRI

## 4.1. Disease rationale and imaging task

Alzheimer's disease is a progressive neurodegenerative disorder and a major cause of dementia. It affects memory, orientation, language and everyday functioning, making earlier and more reliable assessment clinically important. Medical imaging can support the diagnostic process and help investigate disease-related brain changes, but an imaging classifier should not be considered a stand-alone diagnostic tool.

Structural magnetic resonance imaging (MRI), particularly T1-weighted MRI, is commonly used in the assessment of suspected dementia because it provides detailed anatomical information. Typical findings associated with AD include **hippocampal and medial temporal lobe atrophy**, widening of cortical sulci, cortical thinning and enlargement of the ventricles. These features are not specific to AD: normal ageing and other neurological conditions can also cause brain atrophy. MRI must therefore be interpreted alongside clinical history, cognitive assessment and, when appropriate, biomarker information ([Alzheimer's Association guideline](https://pmc.ncbi.nlm.nih.gov/articles/PMC12173843/); [Neuroimaging in dementia](https://pmc.ncbi.nlm.nih.gov/articles/PMC8397686/)).

Other imaging modalities can provide complementary information. T2-weighted and FLAIR MRI help identify white-matter lesions and vascular contributions, while PET can provide information about amyloid, tau or brain metabolism. For this dossier, however, the primary modality is **structural T1-weighted MRI**, because it is available in all three candidate resources considered below.

The proposed computational task is **binary classification of older cognitively normal participants versus participants clinically diagnosed with very mild to moderate AD**. Clinical Dementia Rating (CDR) can be considered as a secondary severity measure, but it should not automatically be treated as a definitive AD diagnosis. A multi-class severity task would require enough independent participants in every class; the number of images must not be confused with the number of patients.

## 4.2. Candidate datasets

Three publicly documented resources were considered.

| Dataset | Content and labels | Advantages | Main limitations |
|---|---|---|---|
| **Kaggle — Alzheimer's Disease Multiclass Images Dataset, Equal and Augmented** ([link](https://www.kaggle.com/datasets/aryansinghal10/alzheimers-multiclass-dataset-equal-and-augmented)) | Approximately 44,000 2D JPEG images in four folders: NonDemented, VeryMildDemented, MildDemented and ModerateDemented. Described by the distributor as skull-stripped and class-balanced. | Easy to access; large image count; convenient for introductory classification experiments. | No reliable patient-level manifest in the audited export; augmented/re-uploaded provenance; limited clinical and demographic metadata; near-duplicate images reported by an independent audit. |
| **OASIS-1 — original cohort** ([official page](https://sites.wustl.edu/oasisbrains/home/oasis-1/)) | Cross-sectional T1-weighted MRI from 416 participants aged 18–96 (434 MRI sessions). Each participant has 3–4 scans from one session; 100 participants over 60 were clinically diagnosed with very mild to moderate AD. | Participant identifiers and clinical/demographic information; documented research cohort; enables patient-level splitting. | Relatively small AD group; all participants are right-handed; cross-sectional design; access subject to data-use terms. |
| **ADNI** ([official access page](https://adni-lde.loni.usc.edu/data-samples/adni-data/)) | Large multicentre longitudinal resource with MRI, other imaging, clinical assessments, cognitive tests and biomarkers. | Rich clinical information, longitudinal follow-up and strong research infrastructure. | Application and approval required; Data Use Agreement; more complex to curate. |

OASIS-1 provides a manageable cohort with participant-level information and documented clinical assessments ([Marcus et al., 2007](https://doi.org/10.1162/jocn.2007.19.9.1498)). ADNI is a valuable larger-scale resource, but access is more restrictive ([ADNI access policy](https://adni-lde.loni.usc.edu/data-samples/adni-data/)).

### Important distinction concerning the Kaggle dataset

The selected resource is **the original OASIS-1 cohort obtained from the OASIS project**, not a Kaggle re-upload. This distinction matters because a 2026 *Scientific Reports* audit traced the 44,000-image augmented Kaggle collection (KAAD, including the `combined_images` export) through earlier Kaggle re-uploads to images originating from OASIS-1. For that anonymised augmented export, the authors estimated that approximately 19.1% of images were near-duplicates. This is evidence of substantial image redundancy, not proof that those pairs come from the same patient: patient-level overlap could not be established from its anonymised filenames. In a separate Kaggle OASIS export, filenames retained participant identifiers, and a naive image-level split placed images from the same participants in both training and test sets. Neither result should be misrepresented as a defect measured in the original OASIS repository itself. The audit is therefore relevant to the Kaggle alternative considered here, while the original OASIS files should be curated and split using their actual participant identifiers ([Santhoshkumar & Lanitha, 2026](https://doi.org/10.1038/s41598-026-77108-1)).

## 4.3. Dataset audit and selection

**Patient-level splitting.** OASIS-1 provides participant identifiers, allowing every scan and every derived slice from one person to be assigned to the same partition. This is essential: splitting individual slices randomly would allow a model to recognise participant-specific anatomy and inflate test performance. The audited Kaggle augmented export does not provide reliable patient identifiers, making a defensible patient-level split difficult.

**Labels.** OASIS-1 includes clinical assessments and documented diagnoses for a subset of participants. These labels are more traceable than the Kaggle folder names, but they are not equivalent to neuropathological confirmation or a modern biomarker-defined diagnosis. The target should therefore be described as *clinical AD status in the OASIS-1 cohort*. The Kaggle dataset provides four folder labels without sufficient patient-level diagnostic provenance in the distributed images.

**Demographic representation.** OASIS-1 covers a broad age range and includes men and women, but all participants are right-handed and the AD subgroup is limited to 100 people over 60. Age, sex and other available demographic factors should be examined because a model might learn age-related atrophy rather than AD-specific patterns. The Kaggle export lacks sufficient demographic metadata for a meaningful subgroup audit. ADNI has richer metadata, but its recruitment population must also be considered when assessing generalisability.

**Image quality and technical suitability.** Original OASIS-1 provides T1-weighted MRI volumes, preserving three-dimensional anatomical context and enabling consistent quality control. The audit should document acquisition details, voxel dimensions, orientation, missing scans and motion artefacts. The Kaggle dataset consists of preprocessed 2D JPEG slices; this is convenient but loses volumetric context and much acquisition information. ADNI provides extensive imaging documentation, although scanner and site differences require careful handling.

**Licensing and access.** OASIS is provided for research use subject to the OASIS access process and Data Use Agreement; the project terms must be followed and the data must not be redistributed contrary to those terms ([OASIS access terms](https://sites.wustl.edu/oasisbrains/home/access/)). ADNI also requires an application, approval and acceptance of its Data Use Agreement. The Kaggle page displays a licence for the re-upload, but the upstream provenance is not sufficiently documented to establish that the uploader had the right to relicense the underlying clinical images. A licence displayed on a derivative Kaggle page should therefore not be treated, by itself, as proof of permission to redistribute or reuse the original clinical data. This uncertainty is an additional reason to obtain OASIS-1 from the original project and follow its own terms.

### Selection decision

**OASIS-1 is selected.** Compared with the augmented Kaggle export, it offers participant-level identifiers, clinical information and original MRI volumes, making a reliable patient-independent evaluation possible. Compared with ADNI, it is a smaller and more manageable cohort with less restrictive access. Its limitations must nevertheless be acknowledged: the AD subgroup is modest, the cohort is demographically restricted and the cross-sectional design cannot establish future disease progression. This is a practical selection for the assignment, not a claim that OASIS-1 is universally the best AD imaging resource.

## 4.4. Five principal risks

1. **Patient-level data leakage.** Each OASIS-1 participant has 3–4 T1-weighted scans acquired during one session, and each volume can generate many slices. These are repeated measurements of the same person, not independent samples. If scans or slices from one participant appear in different partitions, the model may recognise individual anatomy rather than disease. All scans and derived images from one participant must remain in a single partition. The 2026 audit demonstrates how severe this can become in a Kaggle OASIS export, but its measured leakage result must not be transferred to the original cohort when a correct subject-level split is used.

2. **Cohort and demographic bias.** OASIS-1 includes only right-handed participants and a relatively small AD group. Its recruitment population may not represent all clinical populations. Performance should be examined by age and sex where sample sizes allow, and conclusions must be limited to the population represented.

3. **Label uncertainty.** Clinical diagnoses and CDR scores are useful reference information but are not perfect ground truth for AD pathology. Other conditions can cause cognitive impairment and atrophy. The analysis must distinguish clinical diagnosis from severity scoring and acknowledge diagnostic uncertainty.

4. **Age and acquisition confounding.** Normal ageing also causes brain atrophy. If AD participants are older than controls, a model may learn age rather than disease-specific features. Scanner, sequence and preprocessing differences can also act as shortcuts. Age-aware analysis and acquisition metadata review are therefore necessary.

5. **Shortcut learning and poor generalisation.** A classifier may exploit image borders, skull-stripping patterns, orientation, intensity or preprocessing artefacts instead of meaningful anatomy. Internal test performance does not guarantee performance on images from another hospital or scanner. Quality control, explainability checks and external validation are needed; saliency maps can help investigate attention but do not prove clinical reasoning.

## 4.5. Proposed evaluation strategy (no code)

The participant, not the image or slice, must be the independent sampling unit.

- **Predefine the target population and labels.** Compare eligible older cognitively normal participants with participants documented as having very mild to moderate clinical AD. Use the clinical diagnosis field—not folder names or CDR alone—to define the primary endpoint. Analyse CDR separately as an ordinal severity outcome, and report the number of unique participants in each class before extracting slices.
- **Use participant-grouped validation.** All scans and derived slices from one participant must stay together. Given the modest number of AD participants, repeated stratified group cross-validation (for example, five folds, with grouping by participant ID) is likely to use the cohort more efficiently than relying on a single small validation set. If a separate final test set can be reserved without making the training folds too small, keep it untouched until all model and threshold choices are complete. If nested cross-validation is feasible, use its inner folds for model selection and its outer folds for performance estimation; otherwise state clearly that estimates may be optimistic because of model selection.
- **Prevent preprocessing leakage.** Split participants before fitting any data-dependent operation. Normalisation parameters, feature selection, dimensionality reduction, imputation and any learned harmonisation must be fitted using training participants only and then applied unchanged to validation/test participants. Data augmentation must be performed only on training data, after the split.
- **Predefine image quality control and exclusions.** Specify objective exclusion rules before evaluating the model, such as unreadable/corrupted volumes, missing required sequences, failed registration or segmentation quality checks, and severe motion artefacts. Apply the same rules without looking at the model's predictions or test labels. Report the number of excluded participants and scans, with reasons, separately by class where possible.
- **Report metrics with participant-level uncertainty.** For binary classification, report sensitivity, specificity, balanced accuracy, macro-F1, ROC-AUC and a confusion matrix. Include class counts and confidence intervals obtained by resampling participants (not slices); a participant-level bootstrap is appropriate. Because the cohort is small, present uncertainty intervals and fold-to-fold variability rather than only a single best score. Accuracy alone can conceal poor sensitivity or class imbalance.
- **Choose the decision threshold without using the test data.** Select the operating threshold using training/validation data according to a prespecified clinical priority (for example, prioritising sensitivity if missing a possible AD case is considered especially costly). Lock this threshold before final testing, then report sensitivity and specificity at that threshold. Also assess calibration using a Brier score and a reliability/calibration plot; a model can rank cases well while producing unreliable probabilities.
- **Analyse errors and subgroups.** Review false positives and false negatives and investigate whether errors are associated with age, sex, education, image quality, scanner or acquisition characteristics. Where sample sizes permit, report subgroup metrics with confidence intervals; otherwise describe the analysis as exploratory and avoid strong conclusions. Since age-related atrophy can mimic disease-related patterns, compare age distributions between classes and consider age-matched sensitivity analyses or adjustment.
- **Assess external validity.** If compatible labels and approvals are available, evaluate the locked model on an independent cohort such as ADNI. Do not tune the model on this external cohort. Document differences in scanners, sites, recruitment, demographic composition and diagnostic criteria; external performance may fall even when internal validation is sound.
- **Report the protocol transparently.** Provide participant-level counts in each fold/partition, the grouping procedure, random seeds where relevant, exclusion criteria, missing-data handling, threshold-selection rule, confidence intervals and all metrics. The conclusion should concern generalisation to unseen participants from the studied population, not clinical diagnostic readiness.

## 4.6. Conclusion

The original OASIS-1 cohort is the most suitable choice among the three candidates for this dossier because it combines T1-weighted MRI, participant identifiers and clinical information. The augmented Kaggle dataset illustrates why a large, balanced image collection is not necessarily a reliable medical dataset: its provenance, missing patient identifiers and reported near-duplicates raise concerns about leakage and generalisation. ADNI is a strong alternative for future external validation, but access is more restrictive.

The key requirement is to keep every scan and derived image from a participant in one partition. Careful label definition, age-aware analysis, quality control, subgroup evaluation and external validation are necessary before drawing conclusions about MRI-based AD classification.


## Appendix A. Compact audit scorecard and evaluation checklist

The scorecard below summarises the relative suitability of the three candidate resources for this assignment. Ratings are qualitative and refer to the publicly documented versions reviewed here; they are not formal quality certifications.

| Audit criterion | Original OASIS-1 | Kaggle augmented export | ADNI |
|---|---|---|---|
| Participant-level identifiers for defensible splitting | **Good** — participant IDs available | **Weak** — no reliable patient manifest in the audited export | **Good** — participant-level study data |
| Clinical label traceability | **Good / moderate** — documented clinical assessments; not pathological ground truth | **Weak** — folder labels with limited provenance | **Good** — extensive clinical assessments; diagnostic definitions still require care |
| Demographic / clinical metadata | **Moderate** — useful metadata, but restricted cohort | **Weak** — insufficient metadata for subgroup audit | **Good** — extensive metadata |
| Original volumetric imaging and QC potential | **Good** — T1-weighted volumes | **Weak** — preprocessed 2D JPEG slices | **Good** — multiple modalities and acquisition information |
| Access practicality for this assignment | **Good / moderate** — research access and DUA required | **Good** — easy download, but provenance concerns | **Moderate / weak** — application and approval required |
| Overall suitability | **Selected** — best balance of traceability and feasibility | **Not selected** — high provenance and leakage uncertainty | **Strong alternative** — preferable for larger external or longitudinal work |

### Pre-evaluation checklist

- [ ] Define the eligible participants, clinical labels and primary endpoint before modelling.
- [ ] Verify participant IDs and ensure all scans and derived slices from one participant remain in one fold or partition.
- [ ] Reserve any final test set before model selection; do not use it to choose preprocessing, hyperparameters or thresholds.
- [ ] Fit normalisation, feature selection, harmonisation and other data-dependent preprocessing on training data only.
- [ ] Apply augmentation only to training data.
- [ ] Define image-quality exclusions in advance and report exclusions by participant, scan and reason.
- [ ] Compare age and sex distributions between classes; document scanner, sequence and acquisition differences.
- [ ] Report sensitivity, specificity, balanced accuracy, macro-F1, ROC-AUC and participant-level confidence intervals.
- [ ] Select and lock the decision threshold using validation data; assess calibration with Brier score and a reliability plot.
- [ ] Review false positives and false negatives, report subgroup limitations, and use an independent cohort for external validation if feasible.

## References

1. Marcus, D. S., et al. (2007). *Open Access Series of Imaging Studies (OASIS): Cross-Sectional MRI Data in Young, Middle Aged, Nondemented, and Demented Older Adults*. Journal of Cognitive Neuroscience, 19(9), 1498–1507. https://doi.org/10.1162/jocn.2007.19.9.1498
2. OASIS Brains. *OASIS-1: Cross-Sectional MRI Data*. https://sites.wustl.edu/oasisbrains/home/oasis-1/
3. OASIS Brains. *Access and Data Use Agreement*. https://sites.wustl.edu/oasisbrains/home/access/
4. Santhoshkumar, V., & Lanitha, B. (2026). Patient-level and duplicate-image data leakage inflate reported accuracy in OASIS and KAAD MRI benchmarks. *Scientific Reports*, Article in Press, published online 14 November 2026. https://doi.org/10.1038/s41598-026-77108-1
5. Alzheimer's Association. *Clinical practice guideline for the diagnostic evaluation of suspected Alzheimer's disease and related disorders*. https://pmc.ncbi.nlm.nih.gov/articles/PMC12173843/
6. *Neuroimaging in dementia*. https://pmc.ncbi.nlm.nih.gov/articles/PMC8397686/
7. Alzheimer's Disease Neuroimaging Initiative. *ADNI Data and Access Policy*. https://adni-lde.loni.usc.edu/data-samples/adni-data/
8. Kaggle. Aryan Singhal. *Alzheimer's Disease Multiclass Images Dataset, Equal and Augmented*. https://www.kaggle.com/datasets/aryansinghal10/alzheimers-multiclass-dataset-equal-and-augmented
