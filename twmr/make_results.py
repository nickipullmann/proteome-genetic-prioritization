#!/usr/bin/env python3
"""
make_results.py  (final version, 2026-12-02)
Turns the estimates into the gene lists for the follow-up analyses and into the final gene table.
  python3 twmr/make_results.py lists <run folder> <results folder>
      writes significant_genes.txt, het_excluded_genes.txt (genes that meet the significance threshold but were
      excluded because heterogeneity persisted) and followup_genes.txt (both lists together).
      Significance threshold = 0.05 / number of genes tested, that is, every gene in the input list
      (all rows of <run folder>/status.tsv), including genes later excluded (Porcu et al. 2019 count all genes tested).
  python3 twmr/make_results.py table <run folder> <results folder>
      writes gene_table.tsv: one row per input gene, with its stage, estimate, heterogeneity, and, for the genes in
      followup_genes.txt, the Steiger and colocalization results (results/steiger.tsv, results/coloc.tsv).
"""
import sys, os, csv
def read(p): return list(csv.DictReader(open(p), delimiter="\t"))
def analyzed(E): return [r for r in E if r["status"] == "ok" and r["alpha"] not in ("NA", "")]
def threshold(run): return 0.05 / len(read(os.path.join(run, "status.tsv")))
def lists(run, out):
    E = read(os.path.join(out, "estimates.tsv")); A = analyzed(E); thr = threshold(run)
    sig = sorted(r["gene"] for r in A if float(r["P"]) < thr)
    hx = sorted(r["gene"] for r in E if r["status"].startswith("heterogeneity") and r["alpha"] not in ("NA", "") and float(r["P"]) < thr)
    os.makedirs(out, exist_ok=True)
    for name, L in (("significant_genes.txt", sig), ("het_excluded_genes.txt", hx), ("followup_genes.txt", sig + hx)):
        with open(os.path.join(out, name), "w") as fh: fh.write("".join(g + "\n" for g in L))
    print("genes tested: %d | Bonferroni threshold: %.3g | genes analyzed: %d | significant: %d | meeting the threshold but excluded for heterogeneity: %d" % (round(0.05 / thr), thr, len(A), len(sig), len(hx)))
def table(run, out):
    E = dict((r["gene"], r) for r in read(os.path.join(out, "estimates.tsv"))); thr = threshold(run)
    ST = dict((r["gene"], r) for r in read(os.path.join(out, "steiger.tsv"))) if os.path.exists(os.path.join(out, "steiger.tsv")) else {}
    CO = dict((r["gene"], r) for r in read(os.path.join(out, "coloc.tsv"))) if os.path.exists(os.path.join(out, "coloc.tsv")) else {}
    na = lambda x: "" if x in ("NA", "", None) else x
    cols = ["gene", "symbol", "stage", "analyzed", "alpha", "SE", "P", "significant", "direction", "Nsnps", "Ngene", "P_het", "P_het_uncalibrated", "heterogeneity",
            "snps_removed", "genes_filtered", "genes_indistinguishable", "note", "steiger", "steiger_ratio", "coloc", "PP_H4", "PP_H3", "lead_eQTL", "lead_T2D"]
    rows = []
    for s in read(os.path.join(run, "status.tsv")):
        g = s["gene"]; r = E.get(g); d = dict((c, "") for c in cols); d.update(gene=g, symbol=s["symbol"], analyzed="no")
        if r is None: d["stage"] = "no usable instruments"
        else:
            mf = os.path.join(run, "genes", g + ".model.tsv")
            d["genes_filtered"] = sum(1 for m in read(mf) if m["decision"] == "dropped" and m["reason"].startswith("correlated"))
            d["genes_indistinguishable"] = len([x for x in (r.get("genes_collinear") or "").split(";") if x and x != "NA"])
            d["snps_removed"] = len([x for x in (r["snps_removed"] or "").split(";") if x and x != "NA"]); d["Nsnps"], d["Ngene"] = r["Nsnps"], r["Ngene"]
            if r["status"].startswith("untestable"): d["stage"] = "cannot be distinguished from another gene in the model"
            elif r["alpha"] in ("NA", ""): d["stage"] = r["status"]
            else:
                d.update(alpha=r["alpha"], SE=r["SE"], P=r["P"], direction="protective" if float(r["alpha"]) < 0 else "risk-increasing", P_het=na(r["P_het"]), P_het_uncalibrated=na(r["P_het_standard"]))
                d["heterogeneity"] = "untestable" if d["P_het"] == "" else ("flagged" if float(d["P_het"]) < 1e-4 else "not flagged")
                if r["status"].startswith("heterogeneity"):
                    d["stage"] = "excluded (heterogeneity persists)"
                    if float(r["P"]) < thr: d["note"] = "Meets the significance threshold but excluded by the heterogeneity test"
                else:
                    d["stage"] = "analyzed"; d["analyzed"] = "yes"; d["significant"] = "yes" if float(r["P"]) < thr else "no"
                    if r["Nsnps"] == "1" and d["significant"] == "yes": d["note"] = "Single instrument"
        if g in ST: d["steiger"], d["steiger_ratio"] = ST[g]["direction_supported"], ST[g]["ratio"]
        if g in CO: d.update(coloc=CO[g]["verdict"], PP_H4=CO[g]["PP.H4"], PP_H3=CO[g]["PP.H3"], lead_eQTL=CO[g]["lead_eQTL"], lead_T2D=CO[g]["lead_T2D"])
        rows.append(d)
    with open(os.path.join(out, "gene_table.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
    sig = [d for d in rows if d["significant"] == "yes"]; col = [d for d in sig if d["coloc"] == "colocalized"]
    print("genes tested: %d | analyzed: %d | significant: %d (%d protective) | Steiger supported: %d | colocalized: %d" % (
        len(rows), sum(d["analyzed"] == "yes" for d in rows), len(sig), sum(d["direction"] == "protective" for d in sig), sum(d["steiger"] == "yes" for d in sig), len(col)))
    print("shortlist (significant, protective, Steiger supported, colocalized):", ", ".join(sorted(d["symbol"] for d in col if d["direction"] == "protective" and d["steiger"] == "yes")) or "none")
if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "lists": lists(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 4 and sys.argv[1] == "table": table(sys.argv[2], sys.argv[3])
    else: sys.exit(__doc__)
