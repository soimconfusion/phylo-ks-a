"""Extra tests for the KS / A domain phylogeny report.

Run from the folder that holds `results/` (for example ~/tese):

    python extra_tests.py

1. Block-permutation version of the nearest-neighbour test. Genus labels are permuted
   between taxon identifiers and BGC-class labels between BGCs, so that domains from the
   same organism (or the same BGC) keep the same label in the null, as in the real data.
2. For the A dataset: are the 14 flagged domains nearest neighbours of each other, and
   are they over-represented among the taxa with the highest SplitsTree Q-residual?

Output: a table printed to the screen and saved to results/extra_tests.csv
"""
import json
import sys
from pathlib import Path

import dendropy
import numpy as np
import pandas as pd

BASE = Path("results/phylogeny_sequences")
RUNS = {
    "KS_primary": ("KS", Path("results/phylo_KS_primary")),
    "KS_plus_actino": ("KS", Path("results/phylo_KS_plus_actino")),
    "A_main": ("A", Path("results/phylo_A_none_no_exclude")),
    "A_strict": ("A", Path("results/phylo_A_none_strict")),
}
N_PERM = 10000
SEED = 42
QRES_REPORT = Path("results/splitstree/A_delta_WAG_gamma.txt")   # SplitsTree report (WAG + gamma), optional
TOP_Q = 15


def load_run(domain, folder):
    meta = pd.read_csv(BASE / f"{domain}_subsample_map.csv", dtype={"taxid": str}).set_index("seq_id")
    meta["genus"] = (meta["organism"].fillna("unknown").str.replace(r"[\[\]'\"]", "", regex=True)
                     .str.split().str[0])
    tree = dendropy.Tree.get(path=folder / "ml.treefile", schema="newick", preserve_underscores=True)
    pdm = tree.phylogenetic_distance_matrix()
    tips = [lf.taxon for lf in tree.leaf_node_iter() if not lf.taxon.label.startswith("OG_")]
    labs = [t.label for t in tips]
    n = len(tips)
    D = np.array([[pdm.distance(a, b) if a is not b else np.inf for b in tips] for a in tips])
    bgc = np.array([str(meta.loc[l, "accession"]) for l in labs])
    D_other = D.copy()
    D_other[bgc[:, None] == bgc[None, :]] = np.inf
    return meta, labs, D.argmin(axis=1), D_other.argmin(axis=1), bgc


def block_test(meta, labs, nn, unit_of_tip, label_of_unit, rng):
    """Permute the labels of the units (taxon identifiers or BGCs) and recompute the statistic."""
    units = sorted(set(unit_of_tip))
    unit_index = {u: i for i, u in enumerate(units)}
    tip_unit = np.array([unit_index[u] for u in unit_of_tip])
    labels = [label_of_unit[u] for u in units]
    codes = {lab: i for i, lab in enumerate(sorted(set(labels)))}
    unit_codes = np.array([codes[l] for l in labels])
    tip_codes = unit_codes[tip_unit]
    obs = float(np.mean(tip_codes == tip_codes[nn]))
    null = np.empty(N_PERM)
    for k in range(N_PERM):
        perm = rng.permutation(unit_codes)
        t = perm[tip_unit]
        null[k] = np.mean(t == t[nn])
    p = (1 + np.sum(null >= obs)) / (N_PERM + 1)
    return obs, float(null.mean()), p


def main():
    rows = []
    rng = np.random.default_rng(SEED)
    for name, (domain, folder) in RUNS.items():
        if not (folder / "ml.treefile").exists():
            print("skip", name, "(no ml.treefile)")
            continue
        meta, labs, nn_all, nn_oth, bgc = load_run(domain, folder)
        taxid = [str(meta.loc[l, "taxid"]) for l in labs]
        genus_of_taxid = {t: meta.loc[l, "genus"] for t, l in zip(taxid, labs)}
        class_of_bgc = {b: meta.loc[l, "class_group"] for b, l in zip(bgc, labs)}
        for version, nn in (("all neighbours", nn_all), ("other BGC only", nn_oth)):
            o, m, p = block_test(meta, labs, nn, taxid, genus_of_taxid, rng)
            rows.append({"run": name, "grouping": "genus (permuted between taxon ids)", "version": version,
                         "tips": len(labs), "observed": round(o, 3), "null_mean": round(m, 3), "p": round(p, 4)})
            o, m, p = block_test(meta, labs, nn, list(bgc), class_of_bgc, rng)
            rows.append({"run": name, "grouping": "BGC class (permuted between BGCs)", "version": version,
                         "tips": len(labs), "observed": round(o, 3), "null_mean": round(m, 3), "p": round(p, 4)})

        if name == "A_main":
            dec = pd.read_csv(BASE / "A_decisions.csv").set_index("seq_id")["decision"]
            flag = set(dec[dec == "flag"].index)
            is_flag = np.array([l in flag for l in labs])
            idx = np.where(is_flag)[0]
            obs = float(np.mean(is_flag[nn_oth[idx]]))
            # null: the flag labels are permuted over all tips, and the statistic is computed on the permuted flagged tips
            null = []
            for _ in range(N_PERM):
                pf = rng.permutation(is_flag)
                ii = np.where(pf)[0]
                null.append(np.mean(pf[nn_oth[ii]]))
            null = np.array(null)
            p = (1 + np.sum(null >= obs)) / (N_PERM + 1)
            rows.append({"run": name, "grouping": f"{int(is_flag.sum())} flagged domains: nearest neighbour is also flagged",
                         "version": "other BGC only", "tips": len(labs), "observed": round(obs, 3),
                         "null_mean": round(float(null.mean()), 3), "p": round(p, 4)})

            if QRES_REPORT.exists():
                q = {}
                for line in QRES_REPORT.read_text().splitlines():
                    parts = line.split()
                    if len(parts) == 4 and parts[0].isdigit() and parts[1].startswith("A"):
                        q[parts[1]] = float(parts[3])
                ids = [l for l in labs if l in q]
                qv = np.array([q[l] for l in ids])
                fl = np.array([l in flag for l in ids])
                top = np.argsort(-qv)[:TOP_Q]
                obs_top = int(fl[top].sum())
                null_top = np.array([rng.permutation(fl)[top].sum() for _ in range(N_PERM)])
                p = (1 + np.sum(null_top >= obs_top)) / (N_PERM + 1)
                rows.append({"run": name,
                             "grouping": f"flagged domains among the {TOP_Q} taxa with the highest Q-residual (WAG + gamma)",
                             "version": "-", "tips": len(ids), "observed": obs_top,
                             "null_mean": round(float(null_top.mean()), 2), "p": round(p, 4)})
                rows.append({"run": name, "grouping": "median Q-residual: flagged / not flagged (WAG + gamma)",
                             "version": "-", "tips": len(ids), "observed": round(float(np.median(qv[fl])), 4),
                             "null_mean": round(float(np.median(qv[~fl])), 4), "p": np.nan})
            else:
                print("Q-residual report not found:", QRES_REPORT, "(skipping that test)")

    out = pd.DataFrame(rows)
    pd.set_option("display.width", 200, "display.max_colwidth", 90)
    print(out.to_string(index=False))
    Path("results").mkdir(exist_ok=True)
    out.to_csv("results/extra_tests.csv", index=False)
    print("\nSaved results/extra_tests.csv. p-values are (b + 1) / (N + 1) with N =", N_PERM,
          f"(floor {1 / (N_PERM + 1):.5f}).")


if __name__ == "__main__":
    main()
