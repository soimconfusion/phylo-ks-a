"""Delta-score null for the KS / A domain report, with many more simulations than the notebook.

Run from the folder that holds `results/` (for example ~/tese):

    python delta_null.py            # 200 simulations per run
    python delta_null.py 500        # or another number

For each run: the observed delta is computed from the trimmed alignment, and N alignments are
simulated along the ML tree (IQ-TREE AliSim, LG+G4, same length) and analysed with the SAME
distance (20-state Jukes-Cantor-type distance with gamma rates, pairwise deletion of gaps, p capped
at 98% of its maximum) on 100,000 random quartets. Output: results/delta_null_200.csv
"""
import shutil
import subprocess
import sys
import json
from pathlib import Path

import dendropy
import numpy as np
import pandas as pd

N_SIM = int(sys.argv[1]) if len(sys.argv) > 1 else 200
SEED = 42
N_QUARTETS = 100_000
AA = "ACDEFGHIKLMNPQRSTVWY"
RUNS = {
    "KS_primary": ("KS", Path("results/phylo_KS_primary")),
    "KS_plus_actino": ("KS", Path("results/phylo_KS_plus_actino")),
    "A_main": ("A", Path("results/phylo_A_none_no_exclude")),
    "A_strict": ("A", Path("results/phylo_A_none_strict")),
}
IQTREE = shutil.which("iqtree3") or shutil.which("iqtree2") or shutil.which("iqtree")


def read_fasta(path):
    seqs, k = {}, None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            k = line[1:]
            seqs[k] = []
        elif k:
            seqs[k].append(line)
    return {a: "".join(b) for a, b in seqs.items()}


def read_phylip(path):
    lines = Path(path).read_text().strip().splitlines()
    n = int(lines[0].split()[0])
    seqs = {}
    for ln in lines[1:n + 1]:
        p = ln.split()
        seqs[p[0]] = "".join(p[1:])
    return seqs


def to_int(seqs):
    idx = {a: i for i, a in enumerate(AA)}
    return np.array([[idx.get(c, -1) for c in s] for s in seqs.values()])


def gamma_jc_dist(M, alpha):
    n = M.shape[0]
    b = 19 / 20
    D = np.zeros((n, n))
    capped = 0
    total = 0
    for i in range(n):
        valid = (M[i] >= 0) & (M >= 0)
        diff = (M != M[i]) & valid
        p = diff.sum(axis=1) / np.maximum(valid.sum(axis=1), 1)
        capped += int(np.sum(p[np.arange(n) != i] >= 0.98 * b))
        total += n - 1
        p = np.minimum(p, 0.98 * b)
        D[i] = alpha * b * ((1 - p / b) ** (-1 / alpha) - 1)
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0)
    return D, capped / total


def mean_delta(D, rng):
    n = D.shape[0]
    q = rng.integers(0, n, size=(4, int(N_QUARTETS * 1.1)))
    ok = (q[0] != q[1]) & (q[0] != q[2]) & (q[0] != q[3]) & (q[1] != q[2]) & (q[1] != q[3]) & (q[2] != q[3])
    a, b, c, d = q[:, ok][:, :N_QUARTETS]
    s = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]], axis=1)
    s.sort(axis=1)
    den = s[:, 2] - s[:, 0]
    good = den > 0
    return float(np.mean((s[good, 2] - s[good, 1]) / den[good]))


def main():
    if not IQTREE:
        sys.exit("iqtree3 not found in PATH (conda activate tese)")
    rows = []
    for name, (domain, folder) in RUNS.items():
        trim = folder / f"{domain}.trim.fasta"
        tree_file = folder / "ml.treefile"
        summ = folder / "summary.json"
        if not (trim.exists() and tree_file.exists() and summ.exists()):
            print("skip", name, "(missing trim / treefile / summary.json)")
            continue
        alpha = json.loads(summ.read_text())["gamma_alpha"]
        sim_dir = folder / "delta_null_sims"
        if sim_dir.exists():
            shutil.rmtree(sim_dir)
        sim_dir.mkdir()
        aln = read_fasta(trim)
        L = len(next(iter(aln.values())))
        tree = dendropy.Tree.get(path=tree_file, schema="newick", preserve_underscores=True)
        tree.write(path=sim_dir / "tree_clean.nwk", schema="newick", suppress_internal_node_labels=True)
        r = subprocess.run([IQTREE, "--alisim", str(sim_dir / "sim"), "-m", "LG+G4", "-t", str(sim_dir / "tree_clean.nwk"),
                            "--length", str(L), "--num-alignments", str(N_SIM), "--seed", str(SEED)],
                           capture_output=True, text=True)
        sims = sorted(sim_dir.glob("sim*.phy"))
        if len(sims) != N_SIM:
            print(r.stderr[-800:])
            sys.exit(f"{name}: expected {N_SIM} simulated alignments, found {len(sims)}")
        rng = np.random.default_rng(SEED)
        D_obs, frac_cap = gamma_jc_dist(to_int(aln), alpha)
        obs = mean_delta(D_obs, rng)
        null = np.array([mean_delta(gamma_jc_dist(to_int(read_phylip(f)), alpha)[0], rng) for f in sims])
        p = (1 + np.sum(null >= obs)) / (1 + len(null))
        rows.append({"run": name, "taxa": len(aln), "columns": L, "alpha": alpha, "n_sim": len(null),
                     "observed": round(obs, 3), "null_mean": round(float(null.mean()), 3),
                     "null_sd": round(float(null.std(ddof=1)), 4),
                     "null_min": round(float(null.min()), 3), "null_max": round(float(null.max()), 3),
                     "excess": round(obs - float(null.mean()), 3),
                     "z": round((obs - float(null.mean())) / float(null.std(ddof=1)), 1),
                     "p": round(p, 4), "capped_pairs_real": round(frac_cap, 4)})
        shutil.rmtree(sim_dir)
        print(pd.DataFrame(rows).tail(1).to_string(index=False, header=(len(rows) == 1)))
    out = pd.DataFrame(rows)
    out.to_csv("results/delta_null_200.csv", index=False)
    print("\n", out.to_string(index=False))
    print("\nSaved results/delta_null_200.csv (p = (b + 1) / (N + 1); floor =", round(1 / (N_SIM + 1), 4), ")")


if __name__ == "__main__":
    main()
