#!/usr/bin/env python3
# make_pool_sets_brca.py - Writes the pre-specified model-settings files (main and sensitivity versions) and the hypothesis table before model fitting.
# Part of the code for: Does tertiary education outweigh screening uptake in the district geography of Korean breast cancer care?. License: MIT.
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_BRCA.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 14 and P.notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
HYP = ["total_fertility_rate", "mean_maternal_age", "female_employment_rate", "tertiary_educated_share", "basic_livelihood_rate", "cancer_screen_rate", "general_hospitals_per_100k", "obesity_rate", "monthly_drinking_rate", "walking_rate"]
SENS = ["mean_age_first_marriage_wife", "fertility_rate_35_39", "single_person_household_share", "screening_uptake", "high_risk_drinking", "smoking_rate", "moderate_pa_rate"]
OTHER = ["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k", "obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake", "tertiary_educated_share"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
LAB = {"urban_population_share": "Urban population share (%)", "physicians_per_1000": "Physicians per 1,000", "sex_ratio": "Sex ratio (men per 100 women)", "fiscal_independence": "Fiscal independence (%)",
       "pop80_share": "Population aged 80+ (%)", "hit_and_run_rate": "Hit-and-run rate", "traffic_culture_index": "Traffic culture index", "fires_per_10000": "Fires per 10,000",
       "walking_rate": "Walking practice rate (%)", "moderate_pa_rate": "Moderate physical activity rate (%)", "obesity_rate": "Self-reported obesity (%)", "smoking_rate": "Current smoking (%)",
       "high_risk_drinking": "High-risk drinking (%)", "basic_livelihood_rate": "Basic livelihood security recipients (%)", "screening_uptake": "General health screening uptake (%)",
       "tertiary_educated_share": "Tertiary-educated share (%)", "total_fertility_rate": "Total fertility rate", "mean_maternal_age": "Mean maternal age at birth (years)", "female_employment_rate": "Female employment rate (%)",
       "cancer_screen_rate": "National cancer screening uptake (%)", "general_hospitals_per_100k": "General hospitals per 100,000", "monthly_drinking_rate": "Monthly drinking (%)",
       "mean_age_first_marriage_wife": "Mean age at first marriage, women (years)", "fertility_rate_35_39": "Fertility rate at ages 35-39", "single_person_household_share": "Single-person households (%)"}
EXP = {"total_fertility_rate": "- (higher parity, earlier and more births lower lifetime breast cancer risk)", "mean_maternal_age": "+ (later childbearing raises risk)",
       "female_employment_rate": "+ (delayed and fewer births, income and care access)", "tertiary_educated_share": "+ (socioeconomic gradient in breast cancer incidence and detection)",
       "basic_livelihood_rate": "- (deprivation: lower detection and lower reproductive-pattern risk; two-sided reading fixed)", "cancer_screen_rate": "+ (mammography detects prevalent and early disease)",
       "general_hospitals_per_100k": "+ (diagnostic and treatment access)", "obesity_rate": "+ (postmenopausal adiposity)", "monthly_drinking_rate": "+ (alcohol is an established risk factor)", "walking_rate": "- (physical activity, one factor among several)"}
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS 2023 resident registration total, integrated Changwon city (corrected 2023 population)"}]
SETS = {"S1_narrative_full": X(HYP), "S2_core": X(["total_fertility_rate", "mean_maternal_age", "tertiary_educated_share", "cancer_screen_rate", "obesity_rate", "monthly_drinking_rate"]),
        "S3_reproductive": X(["total_fertility_rate", "mean_maternal_age"]), "S4_socioeconomic": X(["female_employment_rate", "tertiary_educated_share", "basic_livelihood_rate"]),
        "S5_detection_access": X(["cancer_screen_rate", "general_hospitals_per_100k"]), "S6_lifestyle": X(["obesity_rate", "monthly_drinking_rate", "walking_rate"])}
ALLV = ["brca_cases", "brca_female_pop"] + FORCED + NEG + sorted(set(OTHER + HYP + SENS))
def make():
    return {"tag": "BRCA", "outcome_column": "ext__brca_cases", "outcome_label_en": "Women treated for breast cancer (ICD-10 C50), NHIS regional health care utilisation statistics, annual, 2011-2024",
            "disease_en": "Breast cancer (treated women)", "disease_ko": "BRCA", "pathway": "reproductive / female socioeconomic / detection and access / lifestyle (walking as one factor among several)",
            "offset": "ext__brca_female_pop", "exclude_years": [], "forced": X(FORCED), "negative_controls": X(NEG),
            "offset_E_column": "E_std", "offset_E_file": "BRCA_Estd.csv", "offset_E_label": "age-standardised expected treated women (indirect standardisation to national annual rates; reference dataset E)",
            "graph": "593-edge contact graph (ST_GRAPH)", "population_override": pov, "sensitivity_only_extra": X(SENS), "version": "main", "fixed_on": "fixed before model fitting",
            "sets": SETS, "transform": {XK(v): "none" for v in sorted(set(FORCED + NEG + OTHER + HYP + SENS))}, "expected_direction": {XK(k): v for k, v in EXP.items()},
            "rules": {"vif_action": "drop", "likelihood": "lower WAIC of Poisson / negative binomial with fixed controls only", "set_choice": "lowest WAIC; within 4, fewer variables", "credible": "95% CrI excludes 1", "vif_drop": 10, "multiverse_specs": 200,
                      "main_set": "S1_narrative_full", "main_model_note": "Principal model = S1_narrative_full (ten area factors + five fixed controls); sets are not changed after fitting.", "years": [2011, 2024], "windows": WIN, "covid_post_from": 2020, "windows_note": "three pre-specified periods"},
            "note": "BRCA = women treated for breast cancer (C50), female resident population denominator.", "extra_columns": {"ext__" + v: [POOL, v] for v in ALLV}}
VERS = {"main": None, "s577": ("graph: queen contiguity (577 edges)", {}), "s2": ("no aged-80+ fixed control", {"forced": X(FORCED[:4])}),
        "sc": ("crude expected counts (women x national annual rate)", {"offset_E_column": "E_crude", "offset_E_label": "crude E (women x national annual rate)"}),
        "x2021": ("2020-2021 excluded", {"exclude_years": [2020, 2021]}), "y1524": ("2015-2024 only", {"exclude_years": [2011, 2012, 2013, 2014]})}
H = []
for ver, spec in VERS.items():
    j = make()
    if spec:
        j["sens_note"] = spec[0]; j.update(spec[1]); j["version"] = ver
        if "forced" in spec[1]: j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
    fp = os.path.join(HERE, f"sets_BRCA_{ver}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1); H.append(f"sets_BRCA_{ver}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
rows = [dict(variable=XK(v), source_column=XK(v), label_en=LAB[v], label_ko=LAB[v], role=("forced_control" if v in FORCED else "negative_control" if v in NEG else "hypothesis" if v in HYP else "sensitivity"), expected_direction=EXP.get(v, ""))
        for v in FORCED + NEG + HYP + SENS]
hp = os.path.join(HERE, "hypothesis_table_BRCA.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
open(os.path.join(HERE, "sets_BRCA_sha256.txt"), "w").write("\n".join(H) + "\n"); print("\n".join(H))
