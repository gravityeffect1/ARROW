"""Data loading and uncertainty estimation shared by all figure scripts.

Nothing here is hard-coded: every number comes from results/archiveii/*,
which scripts/run_archiveii.py produces from data/archiveii.csv.

Uncertainty
-----------
ArchiveII records are not independent: several records can come from the
same organism (e.g. 1,149 5S rRNA records from ~780 organisms) and
homologous sequences share structure. A naive per-record bootstrap would
therefore give over-narrow intervals. We use a *cluster* (organism-level)
percentile bootstrap: organisms are resampled with replacement and all of
their records are carried along. The organism key is parsed from the record
ID (see ``organism_key``); it is a proxy and does NOT account for homology
across organisms, so intervals remain descriptive, not confirmatory.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "archiveii"
STATS_DIR = ROOT / "figures" / "stats"

N_BOOT = 4000
SEED = 20261201
TIE_TOL = 1e-9  # |ΔF1| below this counts as a tie


def organism_key(record_id: str, family: str) -> str:
    """Organism-level cluster key parsed from ArchiveII record IDs.

    5S_rRNA-Haloarcula-marismortui-1          -> Haloarcula-marismortui
    tRNA-tdbR00000444-Saccharomyces_cerevisiae-4932-Thr-IGU -> Saccharomyces_cerevisiae
    SRP-Baci.mega._D11414                     -> Baci.mega.
    RNaseP-S.bayanus                          -> S.bayanus
    """
    body = record_id.split("-", 1)[1] if "-" in record_id else record_id
    if family == "tRNA":
        parts = body.split("-")
        return parts[1] if len(parts) > 1 else body
    if family == "SRP":
        return body.split("_")[0]
    if family == "5S_rRNA":
        return re.sub(r"-\d+$", "", body)
    return body


def load_predictions() -> pd.DataFrame:
    df = pd.read_csv(RESULTS / "predictions.csv")
    df["cluster"] = [organism_key(i, f) for i, f in zip(df["id"], df["family"])]
    return df


def load_manifest() -> dict:
    return json.loads((RESULTS / "manifest.json").read_text())


def load_exclusions() -> pd.DataFrame:
    return pd.read_csv(RESULTS / "exclusions.csv")


def paired_deltas(df: pd.DataFrame) -> pd.DataFrame:
    """Long table of per-record ΔF1 = F1(estimator) − F1(MFE) on identical records."""
    wide = df.pivot_table(index=["id", "family", "cluster"], columns="method", values="f1").dropna()
    rows = []
    for m in ("Centroid", "MEA"):
        d = (wide[m] - wide["MFE"]).rename("delta").reset_index()
        d["contrast"] = f"{m} − MFE"
        d["method"] = m
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def _cluster_index(clusters: pd.Series):
    codes, uniq = pd.factorize(clusters)
    return codes, len(uniq)


def cluster_bootstrap_ratio(num: np.ndarray, den: np.ndarray, clusters: pd.Series,
                            n_boot: int = N_BOOT, seed: int = SEED) -> tuple[float, float, float]:
    """Point estimate and 95 % percentile CI of sum(num)/sum(den), resampling clusters.

    With den = 1 this is a cluster-bootstrapped mean.
    """
    codes, k = _cluster_index(clusters)
    num_c = np.bincount(codes, weights=num, minlength=k)
    den_c = np.bincount(codes, weights=den, minlength=k)
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, k, size=(n_boot, k))
    counts = np.apply_along_axis(np.bincount, 1, draws, minlength=k)
    boot = (counts @ num_c) / (counts @ den_c)
    est = num.sum() / den.sum()
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return float(est), float(lo), float(hi)


def cluster_bootstrap_mean(x: np.ndarray, clusters: pd.Series, **kw):
    x = np.asarray(x, float)
    return cluster_bootstrap_ratio(x, np.ones_like(x), clusters, **kw)


def cluster_bootstrap_spearman(x, y, clusters: pd.Series, n_boot: int = 2000, seed: int = SEED):
    x, y = np.asarray(x, float), np.asarray(y, float)
    codes, k = _cluster_index(clusters)
    members = [np.flatnonzero(codes == c) for c in range(k)]
    rng = np.random.default_rng(seed)
    est = spearmanr(x, y).statistic
    boot = np.empty(n_boot)
    for b in range(n_boot):
        idx = np.concatenate([members[c] for c in rng.integers(0, k, size=k)])
        boot[b] = spearmanr(x[idx], y[idx]).statistic
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return float(est), float(lo), float(hi)


def write_stats(df: pd.DataFrame, name: str, note: str) -> Path:
    """Write the exact numbers plotted in a figure next to the figure outputs."""
    STATS_DIR.mkdir(parents=True, exist_ok=True)
    p = STATS_DIR / f"{name}.csv"
    with p.open("w", encoding="utf-8", newline="") as fh:
        for line in note.strip().splitlines():
            fh.write(f"# {line}\n")
        df.to_csv(fh, index=False)
    return p
