# functions shared by the notebooks
import glob
import logging
import warnings

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from inmoose.pycombat import pycombat_norm
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from lifelines.utils import concordance_index
from scipy.stats import norm, rankdata, ttest_ind
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score, roc_curve

warnings.filterwarnings("ignore")
logging.disable(logging.WARNING)

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})

acolor = ["#808285", "#EC008C", "#00CC00", "#D8A03D", "#B741DC", "cyan"]
mcolor = {"GSVA": "#4C72B0", "ssGSEA": "#DD8452", "COMPASS": "#55A868"}

breast = {"OncotypeDX21": "Oncotype DX", "GGI": "GGI", "EndoPredict": "EndoPredict",
          "MammaPrint70": "MammaPrint 70", "Veridex76_ERpos": "Wang 76 (ER+)"}


# ---- reading files

def read_expression(path, samples=None):
    # large matrices are split in parts, e.g. "data/METABRIC/expression.part*"
    files = sorted(glob.glob(path))
    df = pd.concat([pd.read_csv(f, sep="\t", index_col=0, float_precision="round_trip") for f in files])
    df.index = df.index.astype(str)
    return df if samples is None else df[list(samples)]


def read_sepsis(gse):
    # one row per probe: average the probes of a gene
    df = pd.read_csv(f"data/sepsis_11gene/{gse}_expression.txt.gz", sep="\t", index_col=0, low_memory=False)
    df = df.drop(columns="Description", errors="ignore")
    df.index = df.index.astype(str).str.upper().str.strip()
    df = df[(df.index != "---") & (df.index.str.len() > 1)]
    return df.apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()


def read_signature(path):
    s = pd.read_csv(path, sep="\t")
    return s.Gene[s.Weight > 0].tolist(), s.Gene[s.Weight < 0].tolist()


def read_scores(name, **kw):
    # COMPASS scores of the paper, noise margin 0
    return pd.read_csv(f"data/compass_scores/{name}.csv", float_precision="round_trip", **kw)


def show(df):
    df = df.copy()
    for c in df.columns.intersection(["p", "q", "PH_p", "logrank_p"]):
        df[c] = df[c].map("{:.1e}".format)
    return df.round(3)


# ---- GSVA and ssGSEA

def enrichment(expr, sets, method):
    if not isinstance(sets, dict):
        sets = {"score": sets}
    sets = {k: [g for g in v if g in expr.index] for k, v in sets.items()}
    if method == "GSVA":
        r = gp.gsva(data=expr, gene_sets=sets, kcdf="Gaussian", min_size=1, max_size=5000, threads=8).res2d
        r = r.pivot(index="Name", columns="Term", values="ES")
    else:
        r = gp.ssgsea(data=expr, gene_sets=sets, min_size=1, max_size=5000, outdir=None, threads=8).res2d
        r = r.pivot(index="Name", columns="Term", values="NES")
    r = r.astype(float).loc[expr.columns]
    return r["score"] if list(sets) == ["score"] else r


# ---- statistics

def compare(df, ref, group, col="COMPASS"):
    # AUC and Welch t test of group vs ref
    x, y = df[col][df.group == ref], df[col][df.group == group]
    return {"ref": ref, "group": group, "n_ref": len(x), "n_group": len(y),
            "AUC": roc_auc_score([0] * len(x) + [1] * len(y), np.r_[x, y]),
            "p": ttest_ind(x, y, equal_var=False).pvalue}


def auc_ci(y, score):
    # DeLong 95% CI
    y, score = np.asarray(y).astype(bool), np.asarray(score, float)
    pos, neg = score[y], score[~y]
    m, n = len(pos), len(neg)
    r = rankdata(np.r_[pos, neg])
    v1 = (r[:m] - rankdata(pos)) / n
    v0 = 1 - (r[m:] - rankdata(neg)) / m
    auc = v1.mean()
    se = np.sqrt(v1.var(ddof=1) / m + v0.var(ddof=1) / n)
    return auc, max(0, auc - norm.ppf(0.975) * se), min(1, auc + norm.ppf(0.975) * se)


def bootstrap(scores, y, n_boot=1000, seed=123):
    # cases and controls resampled separately; direction and Youden cut-off fixed on the full data
    np.random.seed(seed)
    y = np.asarray(y).astype(int)
    case, control = np.where(y == 1)[0], np.where(y == 0)[0]
    x, cut = {}, {}
    for m in scores.columns:
        v = scores[m].to_numpy(float)
        x[m] = -v if roc_auc_score(y, v) < 0.5 else v
        fpr, tpr, thr = roc_curve(y, x[m])
        cut[m] = thr[np.argmax(tpr - fpr)]
    rows = []
    for i in range(n_boot):
        b = np.r_[np.random.choice(case, len(case)), np.random.choice(control, len(control))]
        np.random.shuffle(b)
        for m in x:
            v, yb = x[m][b], y[b]
            rows.append((m, roc_auc_score(yb, v), np.mean(v[yb == 1] >= cut[m]), np.mean(v[yb == 0] < cut[m])))
    return pd.DataFrame(rows, columns=["method", "AUC", "Sensitivity", "Specificity"])


def ccc(x, y):
    # Lin's concordance correlation coefficient
    return 2 * np.mean((x - x.mean()) * (y - y.mean())) / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def ccc_ci(x, y, n_boot=2000, seed=0):
    x, y = np.asarray(x), np.asarray(y)
    rng = np.random.default_rng(seed)
    b = [rng.integers(0, len(x), len(x)) for _ in range(n_boot)]
    lo, hi = np.percentile([ccc(x[i], y[i]) for i in b], [2.5, 97.5])
    return ccc(x, y), lo, hi


# ---- survival (columns time, event; index = sample)

def censor(surv, tmax):
    s = surv.copy()
    s["event"] = np.where(s.time > tmax, 0, s.event)
    s["time"] = np.minimum(s.time, tmax)
    return s


def split_survival(surv, score, threshold, tmax):
    # high vs low score at the StepMiner threshold; Cox model with a ridge penalty of 0.01
    d = censor(surv[["time", "event"]], tmax)
    d["high"] = (score.loc[d.index] >= threshold).astype(int)
    h, l = d[d.high == 1], d[d.high == 0]
    cph = CoxPHFitter(penalizer=0.01).fit(d, "time", "event")
    ci = np.exp(cph.confidence_intervals_.loc["high"])
    return d, {"high": len(h), "low": len(l), "HR": np.exp(cph.params_["high"]), "lower": ci.iloc[0], "upper": ci.iloc[1],
               "logrank_p": logrank_test(h.time, l.time, h.event, l.event).p_value}


def cox_per_sd(surv, score, covariates=None):
    d = surv[["time", "event"]].copy()
    d["score"] = score.reindex(d.index)
    if covariates is not None:
        d = d.join(covariates)
    d = d.dropna()
    d["score"] = (d.score - d.score.mean()) / d.score.std()
    cph = CoxPHFitter().fit(d, "time", "event")
    s = cph.summary.loc["score"]
    return {"n": len(d), "events": int(d.event.sum()), "HR": s["exp(coef)"], "lower": s["exp(coef) lower 95%"],
            "upper": s["exp(coef) upper 95%"], "p": s["p"],
            "C-index": concordance_index(d.time, -cph.predict_partial_hazard(d), d.event),
            "PH_p": proportional_hazard_test(cph, d, time_transform="rank").summary.loc["score", "p"]}


# ---- batch correction and PCA

def combat(expr, batch, condition):
    return pd.DataFrame(np.asarray(pycombat_norm(expr, list(batch), covar_mod=pd.DataFrame({"condition": list(condition)}))),
                        index=expr.index, columns=expr.columns)


def run_pca(expr, n_top=2000):
    if expr.max().max() > 50:
        expr = np.log2(expr.clip(lower=0) + 1)
    top = expr.loc[expr.var(axis=1).sort_values(ascending=False).index[:n_top]]
    z = top.sub(top.mean(axis=1), axis=0).div(top.std(axis=1, ddof=0), axis=0)
    pca = PCA(3, svd_solver="full")
    pc = pd.DataFrame(pca.fit_transform(z.T), index=expr.columns, columns=["PC1", "PC2", "PC3"])
    return pc, pca.explained_variance_ratio_ * 100


def variance_share(pc, explained, label):
    # eta squared of a label on each PC, weighted by the variance the PC explains
    eta = []
    for c in pc:
        grand = pc[c].mean()
        g = pc[c].groupby(label.loc[pc.index].values)
        eta.append((g.size() * (g.mean() - grand) ** 2).sum() / ((pc[c] - grand) ** 2).sum())
    return 100 * np.average(eta, weights=explained)


# ---- plots

def box_plot(ax, df, order, title="", col="COMPASS"):
    sns.boxplot(data=df, x="group", y=col, order=order, color="white", showfliers=False, width=0.6, linewidth=0.8, ax=ax)
    sns.stripplot(data=df, x="group", y=col, order=order, hue="group", hue_order=order,
                  palette=acolor[:len(order)], size=3, legend=False, ax=ax)
    ax.set(xlabel="", ylabel="Composite score", title=title)
    ax.tick_params(axis="x", rotation=30)


def roc_plot(ax, y, scores, title=""):
    for m in scores.columns:
        fpr, tpr, _ = roc_curve(y, scores[m])
        ax.plot(fpr, tpr, color=mcolor[m], label=f"{m} {roc_auc_score(y, scores[m]):.2f}")
    ax.plot([0, 1], [0, 1], "--", color="grey", lw=0.8)
    ax.set(xlabel="1 - Specificity", ylabel="Sensitivity", title=title)
    ax.legend(loc="best")


def boot_plot(ax, boot, x):
    order = list(mcolor)
    sns.stripplot(data=boot, x=x, y="AUC", hue="method", hue_order=order, palette=mcolor, dodge=True, size=1, alpha=0.3, legend=False, ax=ax)
    sns.barplot(data=boot, x=x, y="AUC", hue="method", hue_order=order, palette=mcolor, errorbar="sd", alpha=0.6, err_kws={"linewidth": 1}, ax=ax)
    ax.set(xlabel="", ylabel="ROC AUC")
    ax.tick_params(axis="x", rotation=35)
    ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1))


def km_plot(ax, d, s, title="", xlabel="Months"):
    for g, name, c in [(1, "High", "red"), (0, "Low", "blue")]:
        k = d[d.high == g]
        KaplanMeierFitter().fit(k.time, k.event, label=f"{name} (n = {len(k)})").plot_survival_function(ax=ax, color=c)
    ax.set(xlabel=xlabel, ylabel="Survival probability",
           title=f"{title}\nHR {s['HR']:.2f} ({s['lower']:.2f} to {s['upper']:.2f}), p = {s['logrank_p']:.1e}")
