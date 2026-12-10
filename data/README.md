# Synthetic hospital data

Each RDS contains one data frame with one row per synthetic observation and 20 columns in the stored order. The four source files use the same column names and storage types. The site numbers are anonymous labels. No mapping to actual hospitals is supplied.

| File | Rows |
|---|---:|
| synthetic_hospital1.rds | 19,670 |
| synthetic_hospital2.rds | 86,167 |
| synthetic_hospital3.rds | 26,134 |
| synthetic_hospital4.rds | 18,365 |

| Stored column | R storage | Interpretation |
|---|---|---|
| `charge` | double | Charge outcome; the manuscript describes allowed episode charges in dollars. |
| `tele_flag` | integer | Telemedicine visit indicator. |
| `AGE_ENC` | double | Age at encounter. |
| `GenderMale` | integer | Male sex indicator. |
| `Race_EthnicityAsian` | integer | Asian race/ethnicity indicator. |
| `Race_EthnicityHispanic` | integer | Hispanic ethnicity indicator. |
| `Race_EthnicityNon.Hispanic.Black` | integer | Non-Hispanic Black race/ethnicity indicator. |
| `Race_EthnicityOther.Unknown` | integer | Other or unknown race/ethnicity indicator. |
| `Marital_Status_newMarried` | integer | Married status indicator. |
| `Primary_Insurance_catMedicaid` | integer | Medicaid coverage indicator. |
| `Primary_Insurance_catMedicare` | integer | Medicare coverage indicator. |
| `Primary_Insurance_catSelf.Pay.Other` | integer | Self-pay or other insurance indicator. |
| `patient_portal_activated` | integer | Patient portal activation indicator. |
| `income_cat..50.000` | integer | Household income category at the $50,000 cutoff. |
| `income_cat...100.000` | integer | Household income category at the $100,000 cutoff. |
| `CCI_cat..3` | integer | Charlson Comorbidity Index category at the score of 3 cutoff. |
| `distance_cat..15.miles` | integer | Residence-to-hospital distance category at the 15-mile cutoff. |
| `distance_cat5.to.15.miles` | integer | Residence-to-hospital distance category for 5 to 15 miles. |
| `mental` | integer | Mental or behavioral health diagnosis group indicator. |
| `tele_flag_x_mental` | integer | Interaction of visit modality and the mental/behavioral health group. |

Field descriptions follow the stored names and the manuscript covariates. The original encoding dictionary, reference-level mapping, exact inclusivity of punctuation-encoded cutoffs and complete upstream cohort-construction program are unavailable. The clinical table scripts document the downstream design-matrix construction from cohort1.csv. The four files have no recorded clinical site key. See the root README for the study cohort, outcome transformation, access process and method input dimensions.

## Clinical-input facsimile

`synthetic_cohort_example.csv` is directly readable by the clinical scripts through `TARQET_COHORT_CSV`. It contains 8,000 synthetic encounters in 13 columns. The first 2,000 eligible rows in stored order from each numbered synthetic hospital file were transcribed to CSV. Rows with multiple active indicators in a mutually exclusive category or incompatible modality/mental-health interaction indicators were skipped. Charge and age were copied as stored. No clinical encounters or patient identifiers were used.

| CSV field | Type, units and facsimile coding |
|---|---|
| `Hospital_Name` | Text, Hospital 1 to Hospital 4, taken from the source file number. |
| `included_charges_30d` | Numeric dollar-valued synthetic outcome, copied from `charge`. |
| `tele_flag`, `AGE_ENC` | Integer 0/1 visit-modality indicator and numeric age in years. |
| `Gender`, `Marital_Status_new` | Text, Male/Female and Married/Not married, from the corresponding binary indicators. |
| `Race_Ethnicity` | Text, decoded from the four race indicators. All zero is assigned Non-Hispanic White. |
| `Primary_Insurance_cat` | Text, decoded from the three insurance indicators. All zero is assigned Commercial. |
| `patient_portal_activated` | Text, Yes/No from the synthetic 1/0 portal field. |
| `income_cat` | Text. The two flags designate the low and high income groups (below $50,000 and at least $100,000); all zero designates the middle group. |
| `CCI_cat` | Text. For this facsimile the single CCI flag designates “<3” and zero designates “>=3”. |
| `distance_cat` | Text. The two flags designate at least 15 miles and 5 to 15 miles. All zero designates under 5 miles. |
| `CCSR` | Text. The encoded mental-health flag supplies a representative `MBD002` for 1 and the artificial label `SYN_OTHER` for 0. Specific original diagnosis codes cannot be recovered from a binary group. |

The category choices above define this synthetic illustration. The restricted cohort’s source billing records, category crosswalk and individual diagnoses are outside the release.
