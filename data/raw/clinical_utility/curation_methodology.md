# Gene clinical utility table: curation methods

`gene_clinical_utility.csv` flags the clinical actions that a diagnosis in each gene leads to. `scripts/20_clinical_impact.R` reads this file as its only clinical utility input. The script uses the flags to compare testing strategies on the share of diagnosed probands whose result changes care, beyond genetic counselling.

## Sources

Primary source: Knoers N, et al. Genetic testing in the diagnosis of chronic kidney disease: recommendations for clinical practice. Nephrol Dial Transplant. 2022;37(2):239-254. doi:10.1093/ndt/gfab218.

We took the gene symbol and the "Diagnosis utility" column from its five supplementary tables, stored in `knoers_2022/`.

| Table | Disease group |
|---|---|
| S1 | Glomerulopathies |
| S2 | Tubulopathies |
| S3 | Complement-mediated disease |
| S4 | Congenital anomalies of the kidney and urinary tract (CAKUT) |
| S5 | Ciliopathies |

We cleaned the symbols. We stripped trailing asterisks, removed notes in brackets (`CASR (inactivating mutations)` became `CASR`), split entries that list several genes with slashes, and dropped non-standard structural variant entries. After we removed duplicates across tables, 273 Knoers genes remained. The simulation models 72 of them.

The simulation also models 27 genes that Knoers does not list. We call these extension genes and scored them from clinical literature and disease-specific management guidelines.

## Categories

A gene can belong to more than one category.

1. **Therapeutic** (`therapeutic`). The diagnosis leads to a gene-specific treatment decision. It has three sub-categories:
   - **Targeted drug** (`targeted_drug`). The diagnosis starts a gene-directed drug. Examples: tolvaptan for *PKD1* and *PKD2*, eculizumab for complement genes, coenzyme Q10 for *COQ* genes, and enzyme replacement therapy (ERT) for *GLA*.
   - **Avoid ineffective therapy** (`avoid_ineffective_therapy`). The diagnosis rules out a treatment the patient would otherwise receive. Examples: immunosuppression in hereditary steroid-resistant nephrotic syndrome (SRNS) or Alport syndrome, parathyroid surgery in familial hypocalciuric hypercalcaemia (FHH), and light-chain (AL) amyloidosis chemotherapy in hereditary amyloidosis.
   - **Supportive or dietary** (`supportive_dietary`). The diagnosis sets supportive or dietary care. Examples: diet in primary hyperoxaluria, electrolyte replacement in tubulopathies, and renin-angiotensin system (RAS) blockade in Alport syndrome.
2. **Extrarenal surveillance** (`extrarenal_surveillance`). The diagnosis starts a defined screening plan for a problem outside the kidney, such as hearing loss, eye disease, diabetes or tumours.
3. **Transplant and donor management** (`transplant_donor`). The diagnosis changes living donor evaluation, the risk of disease recurrence after transplant, or transplant timing.

`high_impact` is 1 when a gene belongs to at least one of the three categories.

We left out two candidate categories:

- **Genetic counselling and reproductive planning**, the fifth Knoers domain. It applies to every monogenic diagnosis, so it cannot separate the strategies.
- **Diagnostic reclassification.** A new diagnosis matters when it changes care, and the three categories already record that change. A separate category would count the same benefit twice.

## Scoring rules

We reviewed each gene by hand in a single pass.

Specific action phrases in the utility column counted as evidence for a category:

| Utility text | Category |
|---|---|
| "CoQ10 supplementation" | Targeted drug |
| "Differential diagnosis with hyperparathyroidism (avoid unnecessary surgery)" | Avoid ineffective therapy |
| "Adapted dietary management", "Prevention of recurrent nephrolithiasis" | Supportive or dietary |
| "Early detection and treatment of sensorineural hearing loss", "Ophthalmologic screening", "diabetes screening" | Extrarenal surveillance |
| "Predict risk of recurrence in the graft" | Transplant and donor management |

Generic phrases did not qualify a gene on their own. These were "adequation of treatment and follow-up", any form of "genetic counselling", "identification of female carriers", and "renal protection strategies" without a named intervention. Knoers uses the last phrase for nearly all glomerular and tubulopathy genes.

When the utility text was vague, we read the "Clinical benefit of genetic testing" section for that disease in the paper. That section confirmed RAS blockade for *COL4A3*, *COL4A4* and *COL4A5*, tolvaptan for *PKD1* and *PKD2*, and eculizumab for *CFH* and *C3*.

We checked each Knoers-based score against current clinical literature. Where current evidence disagreed with the 2022 utility text, we followed current evidence.

Genes without a direct clinical action scored 0. Examples: *APOL1* (common risk variants with no gene-specific therapy), *CUBN* (benign proteinuria), *SLC5A2* (benign renal glucosuria), and *COL4A6* alone.

Of the 27 extension genes, 16 scored as high impact. Examples: *GLA* (Fabry disease: ERT and surveillance), *TSC1* and *TSC2* (everolimus and tumour surveillance), *LDLR* (familial hypercholesterolaemia: lipid-lowering drugs), *VHL* and *FLCN* (tumour surveillance), *LMNA* (cardiac surveillance), and *FGA* and *APOA1* (hereditary amyloidosis: avoid AL chemotherapy). The other 11 scored 0 because we found too little evidence of a gene-specific action: *ADCY10*, *AMPD2*, *CHD1L*, *CUL7*, *DNASE1*, *LRP5*, *MAP2K2*, *PIGV*, *PODXL*, *RCAN1* and *SRCAP*.

## Columns

The file has 300 rows (273 Knoers genes and 27 extension genes) and 15 columns.

| Column | Type | Content |
|---|---|---|
| `gene_symbol` | text | HUGO Gene Nomenclature Committee (HGNC) symbol |
| `high_impact` | 0/1 | 1 if any of the three categories is 1 |
| `therapeutic` | 0/1 | 1 if any therapeutic sub-category is 1 |
| `targeted_drug` | 0/1 | Therapeutic sub-category |
| `avoid_ineffective_therapy` | 0/1 | Therapeutic sub-category |
| `supportive_dietary` | 0/1 | Therapeutic sub-category |
| `extrarenal_surveillance` | 0/1 | Category |
| `transplant_donor` | 0/1 | Category |
| `rationale` | text | Reason for the scores |
| `knoers_table` | text | Knoers source table(s); empty for extension genes |
| `knoers_utility_text` | text | Utility column text, copied verbatim; empty if absent |
| `notes` | text | Curator comments |
| `in_simulation` | TRUE/FALSE | The simulation models this gene |
| `needs_review` | TRUE/FALSE | Flagged for follow-up review |
| `disease_groups` | text | Knoers disease group(s); empty for extension genes |

`scripts/20_clinical_impact.R` derives a `source` value (`knoers_2022` or `extension`) from whether `knoers_table` is empty. Do not add a `source` column to the file.

## Checks at load

`scripts/20_clinical_impact.R` stops with an error if any of these fail:

1. Each category column holds only 0 or 1.
2. Each gene with `therapeutic = 1` has at least one therapeutic sub-category set to 1.
3. `high_impact` is 1 exactly when `therapeutic`, `extrarenal_surveillance` or `transplant_donor` is 1.
