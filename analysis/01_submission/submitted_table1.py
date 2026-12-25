# Historical descriptive subset. For Table 1, use the entire cohort from 02_frames.
from pathlib import Path
import pandas as pd
INPUT = Path("00_inputs")

def fmt_mean_sd(x: pd.Series, digits=2) -> str:
    x = pd.to_numeric(x, errors="coerce").dropna()
    if x.empty:
        return ""
    return f"{x.mean():.{digits}f} ({x.std(ddof=1):.{digits}f})"


def fmt_median_iqr(x: pd.Series, digits=2, scale=1.0) -> str:
    x = pd.to_numeric(x, errors="coerce").dropna() * scale
    if x.empty:
        return ""
    q1, q3 = x.quantile([0.25, 0.75])
    return f"{x.median():.{digits}f} [{q1:.{digits}f}, {q3:.{digits}f}]"


def table1() -> pd.DataFrame:
    cog = pd.read_csv(INPUT / "adni_total_rebuilt_post_imaging_cognition_outcome_long.csv")
    cov = pd.read_csv(INPUT / "rerun_subject_covariates_dxsum_three_imaging_fixed5.csv")
    y = cog[cog["outcome"].eq("cdr_cdrsb")][["RID", "value"]].dropna()
    ids_with_y = set(y["RID"].astype(int))
    required = [
        "first_bag",
        "first_fwf_single_shell_b1000",
        "first_psmd",
        "first_dti_age",
        "female",
        "educ",
        "apoe4_carrier",
        "baseline_diagnosis_dxsum",
        "first_dti_time_from_dnam_years",
        "baseline_cdr_cdrsb",
    ]
    d = cov[cov["RID"].astype(int).isin(ids_with_y)].copy()
    missing = set(required + ["baseline_cog_ADNI_MEM"]) - set(cov)
    if missing:
        raise ValueError("Missing fields: " + ", ".join(sorted(missing)))
    if not cov.RID.is_unique or cov.RID.isna().any() or not ids_with_y.issubset(set(cov.RID)):
        raise ValueError("Invalid participant linkage")
    d = d.dropna(subset=required)
    if d.empty or not d[["female", "apoe4_carrier"]].isin([0,1]).all().all():
        raise ValueError("Empty subset or invalid coding")
    rows = []
    rows.append({"variable": "Participants", "n": len(d), "Mean (SD) or n (%)": f"{len(d)}", "Median [IQR]": ""})
    rows.append({"variable": "Age at first post-DNAm DTI", "n": d["first_dti_age"].notna().sum(), "Mean (SD) or n (%)": fmt_mean_sd(d["first_dti_age"]), "Median [IQR]": fmt_median_iqr(d["first_dti_age"])})
    female_n = int(pd.to_numeric(d["female"], errors="coerce").fillna(0).sum())
    rows.append({"variable": "Female", "n": len(d), "Mean (SD) or n (%)": f"{female_n} ({female_n/len(d)*100:.1f}%)", "Median [IQR]": ""})
    rows.append({"variable": "Education", "n": d["educ"].notna().sum(), "Mean (SD) or n (%)": fmt_mean_sd(d["educ"]), "Median [IQR]": fmt_median_iqr(d["educ"])})
    apoe_n = int(pd.to_numeric(d["apoe4_carrier"], errors="coerce").fillna(0).sum())
    rows.append({"variable": "APOE e4 carrier", "n": len(d), "Mean (SD) or n (%)": f"{apoe_n} ({apoe_n/len(d)*100:.1f}%)", "Median [IQR]": ""})
    for level in ["CN", "MCI", "Dementia", "Missing/unknown"]:
        n = int((d["baseline_diagnosis_dxsum"].fillna("Missing/unknown") == level).sum())
        rows.append({"variable": f"Baseline diagnosis: {level}", "n": len(d), "Mean (SD) or n (%)": f"{n} ({n/len(d)*100:.1f}%)", "Median [IQR]": ""})
    for col, label in [
        ("baseline_cdr_cdrsb", "Baseline CDR-SB"),
        ("baseline_cog_ADNI_MEM", "Baseline ADNI-MEM"),
        ("first_dti_time_from_dnam_years", "DNAm-to-DTI interval, years"),
        ("first_bag", "BAG"),
        ("first_fwf_single_shell_b1000", "FWF single-shell"),
    ]:
        rows.append({"variable": label, "n": d[col].notna().sum(), "Mean (SD) or n (%)": fmt_mean_sd(d[col]), "Median [IQR]": fmt_median_iqr(d[col])})
    rows.append({"variable": "PSMD x10^-4", "n": d["first_psmd"].notna().sum(), "Mean (SD) or n (%)": fmt_mean_sd(pd.to_numeric(d["first_psmd"], errors="coerce") * 1e4), "Median [IQR]": fmt_median_iqr(d["first_psmd"], scale=1e4)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    table1().to_csv("historical_subset.csv", index=False, mode="x")
