"""Independent exchangeable GEE and clock diagnostics on prepared inputs."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import norm, false_discovery_control

clocks = "horvath2013 hannum dnamphenoage grimage grimage2 dunedinpace skinandblood pcbrainage".split()
markers = ["first_bag", "first_fwf_single_shell_b1000", "first_psmd"]
core = "first_dti_age female educ apoe4_carrier first_dti_time_from_dnam_years".split()

def clock_checks(base, full):
    for d in (base, full):
        if d.RID.isna().any() or not d.RID.is_unique:
            raise ValueError("Invalid participant keys")
    cols = clocks + ["dnam_age_at_blood"]
    if not np.allclose(base[cols], full.set_index("RID").loc[base.RID, cols], atol=1e-10, rtol=0):
        raise ValueError("Clock or age linkage failed")
    for name, d in (("preselection",full), ("baseline",base)):
        c = d[clocks].dropna()
        if len(c) != len(d) or d.dnam_age_at_blood.isna().any():
            raise ValueError("Incomplete clock inputs")
        vif = np.diag(np.linalg.inv(c.corr()))
        for key, v in zip(clocks, vif):
            yield dict(sample=name, n=len(d), marker=key, VIF=v,
                       Pearson=d[key].corr(d.dnam_age_at_blood),
                       Spearman=d[key].corr(d.dnam_age_at_blood, "spearman"))

def gee(d, y, m):
    # Scale before dropping incomplete covariate rows. Participant blocks are contiguous.
    sd = d[m].std()
    if not np.isfinite(sd) or sd <= 0:
        raise ValueError("Invalid marker SD")
    cov = core + ["baseline_"+y]
    d = d.assign(z=(d[m]-d[m].mean())/sd)
    t = "time_from_first_dti_years"
    dx = "baseline_diagnosis_dxsum"
    a = d.dropna(subset=cov+[dx, t, "RID", "value", "z"]).sort_values(["RID",t])
    if set(a[dx]) != {"CN","MCI","Dementia"}:
        raise ValueError("Unexpected diagnosis levels")
    x = np.column_stack([np.ones(len(a)), a[t], a.z, a[t]*a.z, a[cov],
                         a[dx]=="MCI", a[dx]=="Dementia"]).astype(float)
    if np.linalg.matrix_rank(x) != x.shape[1]:
        raise ValueError("Rank deficient GEE")
    b = a.value.to_numpy()
    n = a.groupby("RID",sort=False).size().to_numpy()
    ix = np.cumsum(n)-n
    def sums(v):
        return np.add.reduceat(v,ix,axis=0)
    sx = sums(x)
    alpha = 0.
    for step in range(100):
        if not -1/(n.max()-1) < alpha < 1:
            raise ValueError("Invalid exchangeable working correlation")
        # Common scale drops out of the estimating equation and sandwich.
        wx = x-np.repeat((alpha/(1+(n-1)*alpha))[:,None]*sx,n,axis=0)
        bread = np.linalg.inv(wx.T@x)
        beta = bread@(wx.T@b)
        e = b-x@beta
        scale = e@e/len(e)
        new = (sums(e)@sums(e)-e@e)/(scale*(n@(n-1)))
        if abs(new-alpha)<1e-10:
            break
        alpha = new
    else:
        raise ArithmeticError("GEE iteration limit reached")
    score = sums(wx*e[:,None])
    se = np.linalg.norm(score@bread.T[:,3])
    if not np.isfinite(se) or se <= 0:
        raise ValueError("Invalid sandwich SE")
    return dict(outcome=y, marker=m, n=len(n), visits=len(e), beta=beta[3], robust_SE=se,
                lower=beta[3]-1.96*se,upper=beta[3]+1.96*se,p=2*norm.sf(abs(beta[3]/se)),alpha=alpha)

def main(folder):
    src = folder/"restricted"
    baseline = pd.read_csv(src/"baseline232.csv")
    full = pd.read_csv(src/"archived_inputs/main_cov.csv")
    pd.DataFrame(clock_checks(baseline,full)).to_csv(folder/"clock_diagnostics.csv",index=False,mode="x")
    fits = []
    for y in ("cdr_cdrsb", "cog_ADNI_MEM"):
        d = pd.read_csv(src/("long_"+y+".csv"))
        fits.extend(gee(d,y,m) for m in markers)
    tab = pd.DataFrame(fits)
    tab["q"] = tab.groupby("outcome").p.transform(false_discovery_control)
    tab.to_csv(folder/"gee_independent.csv",index=False,mode="x")

if __name__ == "__main__":
    main(Path(sys.argv[1]))
