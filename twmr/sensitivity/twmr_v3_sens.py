#!/usr/bin/env python3
"""
twmr_v3_sens.py  (2026-12-02)  SENSITIVITY COPY of twmr_v3.py. Use only for sensitivity runs.
With no settings it writes exactly the same models as twmr_v3.py (checked by the "base" variant).
Settings (environment): TWMR_MIN_SHARED (default 3), TWMR_NEIGHBOR_ORDER most|fewest (default most),
TWMR_SHARED_SET independent|all (default independent), TWMR_PRUNE_PRIORITY focal|strength (default focal).
build takes --tag NAME and writes to genes_NAME/ and status_NAME.tsv; it reuses the run's database and COJO results.

Builds each gene's TWMR model in the order described by Porcu et al. 2019
(Nat Commun 10:3300; Methods and Fig. 1a), then writes the per-gene input files
(<gene>.matrix, <gene>.n, <gene>.ld) that the estimator (MR_v5.R) reads.

Order of steps
  prep (once per run)
    P1. SNPs are restricted BEFORE any selection to those that can be used: autosomal,
        outside the MHC (chr6:26.2-33.8 Mb), not strand-ambiguous (A/T, C/G), present in the
        LD panel and in the outcome GWAS with the same two alleles as eQTLGen, and
        polymorphic in the LD panel.
  build (per focal gene)
    1. Independent eQTLs of the focal gene: GCTA-COJO stepwise selection on its significant
       cis-eQTLs (conditional P < 1e-3).
    2. Exposures: every other gene for which one of those SNPs is a significant eQTL.
    3. Gene-correlation filter: a gene is removed when the Z-scores of its eQTLs correlate
       at r2 >= 0.4 with those of the focal gene or of a gene already kept, over the
       independent eQTLs the two genes share (at least 3 shared eQTLs needed).
    4. Instruments: the independent eQTLs of the focal gene and of every kept gene.
    5. Pruning of the combined instruments to pairwise r2 < 0.1 (focal-gene instruments
       are considered first, then the others, each group by increasing eQTL P).
    6. Effects: a SNP-gene entry is the standardized eQTL effect Z/sqrt(N + Z^2) when the
       pair is a significant eQTL, otherwise 0. Outcome effects are standardized the same
       way and expressed for the eQTLGen assessed allele. LD is the signed correlation
       between assessed alleles in the panel.

Usage (from the pipeline folder)
  python3 twmr/twmr_v3.py prep  --run runs/NAME --outcome FILE [--eqtl FILE] [--panel DIR]
  python3 twmr/twmr_v3.py build --run runs/NAME --genes FILE [--jobs N]
Outcome file columns (tab or space): SNP EffectAllele NonEffectAllele Beta SE Neff
"""
import sys, os, gzip, math, sqlite3, subprocess, argparse, shutil, time, glob
from multiprocessing import Pool

COJO_P = 1e-3; COJO_COLLINEAR = 0.9; WINDOW_KB = 10000; PRUNE_R2 = 0.1
R2_GENE = 0.4; MIN_SHARED = int(os.environ.get("TWMR_MIN_SHARED", "3"))
ORDER = os.environ.get("TWMR_NEIGHBOR_ORDER", "most"); SHARED = os.environ.get("TWMR_SHARED_SET", "independent"); PRIORITY = os.environ.get("TWMR_PRUNE_PRIORITY", "focal")
assert ORDER in ("most", "fewest") and SHARED in ("independent", "all") and PRIORITY in ("focal", "strength")
GDIR = "genes"
MHC = ("6", 26200000, 33800000)
PAL = ({"A", "T"}, {"C", "G"})
PLINK = os.environ.get("TWMR_PLINK", "plink"); GCTA = os.environ.get("TWMR_GCTA", "gcta")

def openf(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
def sh(cmd):
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return r.returncode
def log(*a): print(time.strftime("[%H:%M:%S]"), *a, flush=True)

# ------------------------------------------------------------------ prep
def prep(a):
    run = a.run; os.makedirs(run, exist_ok=True)
    for d in ("panel", "cojo", "genes", "work"): os.makedirs(os.path.join(run, d), exist_ok=True)
    dbp = os.path.join(run, "twmr.sqlite")
    if os.path.exists(dbp): sys.exit("ERROR: %s already exists; use a new run name" % dbp)
    cnt = {}
    log("reading eQTLGen SNPs:", a.eqtl)
    snp = {}                                  # rs -> (chr, pos, assessed, other)
    with openf(a.eqtl) as fh:
        h = fh.readline().rstrip("\n").split("\t"); ix = dict((k, i) for i, k in enumerate(h))
        iS, iC, iP, iA, iO = ix["SNP"], ix["SNPChr"], ix["SNPPos"], ix["AssessedAllele"], ix["OtherAllele"]
        for line in fh:
            p = line.split("\t", max(iS, iC, iP, iA, iO) + 1); s = p[iS]
            if s not in snp: snp[s] = (p[iC], int(p[iP]), p[iA].upper(), p[iO].upper())
    cnt["SNPs in eQTLGen (significant cis-eQTLs)"] = len(snp)
    ok = {}
    for s, (c, pos, A, O) in snp.items():
        if not c.isdigit() or not 1 <= int(c) <= 22: cnt["dropped: not autosomal"] = cnt.get("dropped: not autosomal", 0) + 1; continue
        if c == MHC[0] and MHC[1] <= pos <= MHC[2]: cnt["dropped: in the MHC"] = cnt.get("dropped: in the MHC", 0) + 1; continue
        if {A, O} in PAL: cnt["dropped: strand-ambiguous"] = cnt.get("dropped: strand-ambiguous", 0) + 1; continue
        if len(A) != 1 or len(O) != 1: cnt["dropped: not a single-base SNP"] = cnt.get("dropped: not a single-base SNP", 0) + 1; continue
        ok[s] = (c, pos, A, O)
    log("reading outcome:", a.outcome)
    out = {}
    with openf(a.outcome) as fh:
        h = fh.readline().split(); ix = dict((k, i) for i, k in enumerate(h))
        for k in ("SNP", "EffectAllele", "NonEffectAllele", "Beta", "SE", "Neff"):
            if k not in ix: sys.exit("ERROR: outcome file lacks column " + k)
        for line in fh:
            p = line.split(); s = p[ix["SNP"]]
            if s not in ok: continue
            try: b, se, n = float(p[ix["Beta"]]), float(p[ix["SE"]]), float(p[ix["Neff"]])
            except ValueError: continue
            if not (se > 0 and n > 0): continue
            out[s] = (p[ix["EffectAllele"]].upper(), p[ix["NonEffectAllele"]].upper(), b, se, n)
    use = {}
    for s, v in ok.items():
        if s not in out: cnt["dropped: not in the outcome GWAS"] = cnt.get("dropped: not in the outcome GWAS", 0) + 1; continue
        E, N_ = out[s][0], out[s][1]
        if {E, N_} != {v[2], v[3]}: cnt["dropped: outcome alleles differ from eQTLGen"] = cnt.get("dropped: outcome alleles differ from eQTLGen", 0) + 1; continue
        use[s] = v
    log("matching to the LD panel:", a.panel)
    freq = {}
    for c in [str(i) for i in range(1, 23)]:
        pre = os.path.join(a.panel, "chr" + c)
        bypos = {}
        for s, v in use.items():
            if v[0] == c: bypos.setdefault(v[1], []).append(s)
        if not bypos: continue
        if not os.path.exists(pre + ".bim"): sys.exit("ERROR: no panel file " + pre + ".bim")
        ren = {}; taken = set(); dup = set()
        with open(pre + ".bim") as fh:
            for line in fh:
                p = line.split(); pos = int(p[3])
                if pos not in bypos: continue
                for s in bypos[pos]:
                    if {p[4].upper(), p[5].upper()} == {use[s][2], use[s][3]}:
                        if s in taken or p[1] in ren: dup.add(s); continue
                        ren[p[1]] = s; taken.add(s)
        for s in dup: taken.discard(s)
        ren = dict((k, v) for k, v in ren.items() if v in taken)
        w = os.path.join(run, "work", "chr" + c)
        with open(w + ".ids", "w") as fh: fh.write("\n".join(ren) + "\n")
        with open(w + ".ren", "w") as fh: fh.write("".join("%s %s\n" % kv for kv in ren.items()))
        sh([PLINK, "--bfile", pre, "--extract", w + ".ids", "--make-bed", "--out", w + "_a"])
        o = os.path.join(run, "panel", "chr" + c)
        sh([PLINK, "--bfile", w + "_a", "--update-name", w + ".ren", "--make-bed", "--out", o])
        sh([PLINK, "--bfile", o, "--freq", "--out", o])
        if not os.path.exists(o + ".frq"): sys.exit("ERROR: plink failed building the panel for chr" + c)
        with open(o + ".frq") as fh:
            fh.readline()
            for line in fh:
                p = line.split()
                if p[4] == "NA": continue
                maf = float(p[4]); A = use[p[1]][2]
                f = maf if p[2].upper() == A else 1 - maf
                if 0 < f < 1: freq[p[1]] = f
        for f in glob.glob(w + "*"): os.remove(f)
        log("  chr%s: %d SNPs in panel" % (c, len(ren)))
    cnt["dropped: not in the LD panel (or alleles differ, or monomorphic)"] = len(use) - len(freq)
    cnt["usable SNPs"] = len(freq)
    log("writing database")
    db = sqlite3.connect(dbp)
    db.executescript("""CREATE TABLE snp(snp TEXT PRIMARY KEY, chr TEXT, pos INTEGER, a1 TEXT, a2 TEXT, freq REAL, gz REAL, gn REAL);
        CREATE TABLE eqtl(snp TEXT, gene TEXT, z REAL, n REAL, p REAL);
        CREATE TABLE gene(gene TEXT PRIMARY KEY, symbol TEXT, chr TEXT);
        CREATE TABLE meta(k TEXT, v TEXT);""")
    rows = []
    for s, f in freq.items():
        c, pos, A, O = use[s]; E, N_, b, se, n = out[s]
        z = (b / se) * (1.0 if E == A else -1.0)
        rows.append((s, c, pos, A, O, f, z / math.sqrt(n + z * z), n))
    db.executemany("INSERT INTO snp VALUES (?,?,?,?,?,?,?,?)", rows)
    genes = {}; n_e = 0; batch = []
    with openf(a.eqtl) as fh:
        h = fh.readline().rstrip("\n").split("\t"); ix = dict((k, i) for i, k in enumerate(h))
        for line in fh:
            p = line.rstrip("\n").split("\t"); g = p[ix["Gene"]]
            if g not in genes: genes[g] = (p[ix["GeneSymbol"]], p[ix["GeneChr"]])
            if p[ix["SNP"]] not in freq: continue
            batch.append((p[ix["SNP"]], g, float(p[ix["Zscore"]]), float(p[ix["NrSamples"]]), float(p[ix["Pvalue"]]))); n_e += 1
            if len(batch) >= 200000: db.executemany("INSERT INTO eqtl VALUES (?,?,?,?,?)", batch); batch = []
    if batch: db.executemany("INSERT INTO eqtl VALUES (?,?,?,?,?)", batch)
    db.executemany("INSERT INTO gene VALUES (?,?,?)", [(g, v[0], v[1]) for g, v in genes.items()])
    db.execute("CREATE INDEX eg ON eqtl(gene)"); db.execute("CREATE INDEX es ON eqtl(snp)")
    cnt["significant eQTL pairs kept (usable SNPs)"] = n_e
    cnt["genes in eQTLGen"] = len(genes)
    meta = dict(cnt); meta.update({"eqtl_file": os.path.abspath(a.eqtl), "outcome_file": os.path.abspath(a.outcome), "panel_dir": os.path.abspath(a.panel),
        "panel_n": sum(1 for _ in open(os.path.join(run, "panel", "chr%s.fam" % rows[0][1]))), "cojo_p": COJO_P, "cojo_collinear": COJO_COLLINEAR,
        "window_kb": WINDOW_KB, "prune_r2": PRUNE_R2, "gene_r2": R2_GENE, "min_shared": MIN_SHARED, "prepared": time.strftime("%Y-%m-%d %H:%M:%S")})
    db.executemany("INSERT INTO meta VALUES (?,?)", [(k, str(v)) for k, v in meta.items()])
    db.commit(); db.close()
    with open(os.path.join(run, "settings.txt"), "w") as fh:
        for k, v in meta.items(): fh.write("%s=%s\n" % (k, v))
    for k, v in cnt.items(): log("  %-62s %s" % (k, v))
    log("prep done")

# ------------------------------------------------------------------ build helpers
RUN = None; DB = None
def init(run):
    global RUN, DB
    RUN = run; DB = sqlite3.connect("file:%s?mode=ro" % os.path.join(run, "twmr.sqlite"), uri=True)
def init2(run, gdir):
    global GDIR
    init(run); GDIR = gdir
def eqtls(gene): return DB.execute("SELECT e.snp, e.z, e.n, e.p, s.chr, s.pos, s.a1, s.a2, s.freq FROM eqtl e JOIN snp s ON s.snp = e.snp WHERE e.gene = ?", (gene,)).fetchall()
def cojo_path(gene): return os.path.join(RUN, "cojo", gene + ".txt")
def read_cojo(gene):
    p = cojo_path(gene)
    return [l.strip() for l in open(p) if l.strip()] if os.path.exists(p) else None

def run_cojo(gene):
    """Independent eQTLs of one gene (GCTA-COJO); result cached in cojo/<gene>.txt."""
    if os.path.exists(cojo_path(gene)): return gene, len(read_cojo(gene))
    rows = eqtls(gene); sel = []
    if rows:
        chrs = set(r[4] for r in rows)
        c = max(chrs, key=lambda x: sum(1 for r in rows if r[4] == x)); rows = [r for r in rows if r[4] == c]
        w = os.path.join(RUN, "work", "cojo_" + gene)
        with open(w + ".ma", "w") as fh:
            fh.write("SNP A1 A2 freq b se p N\n")
            for s, z, n, p, _, _, a1, a2, f in rows:
                d = math.sqrt(2 * f * (1 - f) * (n + z * z)); fh.write("%s %s %s %.6g %.8g %.8g %.6g %d\n" % (s, a1, a2, f, z / d, 1 / d, p, n))
        with open(w + ".snps", "w") as fh: fh.write("\n".join(r[0] for r in rows) + "\n")
        sh([GCTA, "--bfile", os.path.join(RUN, "panel", "chr" + c), "--extract", w + ".snps", "--cojo-file", w + ".ma", "--cojo-slct",
            "--cojo-p", str(COJO_P), "--cojo-wind", str(WINDOW_KB), "--cojo-collinear", str(COJO_COLLINEAR), "--out", w])
        if os.path.exists(w + ".jma.cojo"):
            with open(w + ".jma.cojo") as fh:
                fh.readline(); sel = [l.split()[1] for l in fh if l.strip()]
        for f in glob.glob(w + ".*"): os.remove(f)
    tmp = cojo_path(gene) + ".tmp%d" % os.getpid()
    with open(tmp, "w") as fh: fh.write("\n".join(sel) + ("\n" if sel else ""))
    os.replace(tmp, cojo_path(gene))
    return gene, len(sel)

def neighbors(gene):
    I = read_cojo(gene) or []
    if not I: return gene, []
    q = "SELECT DISTINCT gene FROM eqtl WHERE snp IN (%s) AND gene != ?" % ",".join("?" * len(I))
    return gene, [r[0] for r in DB.execute(q, I + [gene])]

def pearson_r2(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    sxx = sum((v - mx) ** 2 for v in x); syy = sum((v - my) ** 2 for v in y)
    if sxx == 0 or syy == 0: return None
    return (sum((u - mx) * (v - my) for u, v in zip(x, y)) ** 2) / (sxx * syy)

def build_gene(gene):
    """Steps 1-6 for one focal gene. Returns (gene, status, detail)."""
    try:
        out = os.path.join(RUN, GDIR, gene)
        for e in (".matrix", ".n", ".ld", ".model.tsv"):
            if os.path.exists(out + e): os.remove(out + e)
        Ig = read_cojo(gene)
        if not Ig: return gene, "untestable_no_instruments", "no independent eQTL among usable SNPs"
        E = {}                                            # gene -> {snp: (z, n, p)}
        def load(g):
            if g not in E: E[g] = dict((r[0], (r[1], r[2], r[3])) for r in eqtls(g))
            return E[g]
        load(gene); cand = neighbors(gene)[1]
        I = {gene: set(Ig)}
        for h in cand: I[h] = set(read_cojo(h) or []); load(h)
        share = dict((h, sum(1 for s in Ig if s in E[h])) for h in cand)
        cand.sort(key=lambda h: ((-share[h], h) if ORDER == "most" else (share[h], h)))
        # LD (signed r between assessed alleles) among every independent eQTL of the focal gene and its neighbors
        Uall = set(Ig)
        for h in cand: Uall |= I[h]
        pos = dict((r[0], (r[1], r[2])) for r in DB.execute("SELECT snp, pos, a1 FROM snp WHERE snp IN (%s)" % ",".join("?" * len(Uall)), list(Uall)))
        chrom = DB.execute("SELECT chr FROM snp WHERE snp = ?", (Ig[0],)).fetchone()[0]
        w = os.path.join(RUN, "work", "s_" + gene)
        order = sorted(Uall, key=lambda s: pos[s][0])
        if len(Uall) > 1:
            with open(w + ".snps", "w") as fh: fh.write("\n".join(Uall) + "\n")
            with open(w + ".a1", "w") as fh: fh.write("".join("%s %s\n" % (s, pos[s][1]) for s in Uall))
            sh([PLINK, "--bfile", os.path.join(RUN, "panel", "chr" + chrom), "--extract", w + ".snps", "--a1-allele", w + ".a1", "2", "1",
                "--r", "square", "--make-just-bim", "--out", w])
            if not os.path.exists(w + ".ld") or not os.path.exists(w + ".bim"): return gene, "error_ld", "plink LD failed"
            order = [l.split()[1] for l in open(w + ".bim")]
            L = [[float(x) for x in l.split()] for l in open(w + ".ld") if l.strip()]
            for f in glob.glob(w + ".*"): os.remove(f)
            if len(L) != len(order) or set(order) != Uall: return gene, "error_ld", "LD matrix size mismatch"
            if any(v != v for row in L for v in row): return gene, "error_ld", "LD matrix has missing values"
        else: L = [[1.0]]
        idx = dict((s, i) for i, s in enumerate(order))
        def prune(ranked):
            keep = []
            for s in ranked:
                if all(L[idx[s]][idx[t]] ** 2 < PRUNE_R2 for t in keep): keep.append(s)
            return keep
        # step 3: gene-correlation filter, over shared eQTLs that are independent of each other
        def r2(a, b):
            S = [s for s in (I[a] | I[b]) if s in E[a] and s in E[b]]
            if SHARED == "independent": S = prune(sorted(S, key=lambda s: (-(E[a][s][0] ** 2 + E[b][s][0] ** 2), s)))
            if len(S) < MIN_SHARED: return None, len(S)
            return pearson_r2([E[a][s][0] for s in S], [E[b][s][0] for s in S]), len(S)
        kept = [gene]; info = []
        for h in cand:
            if not I[h]: info.append((h, "dropped", "no independent eQTL", "", "")); continue
            hit = None; last = ("", "")
            for k in kept:
                v, ns = r2(h, k)
                if k == gene: last = ("" if v is None else "%.3f" % v, ns)
                if v is not None and v >= R2_GENE: hit = (k, v, ns); break
            if hit: info.append((h, "dropped", "correlated with %s" % hit[0], "%.3f" % hit[1], hit[2]))
            else: kept.append(h); info.append((h, "kept", "", last[0], last[1]))
        # step 4: instruments of the focal gene and of every kept gene; step 5: pruning
        U = set()
        for k in kept: U |= I[k]
        def minp(s): return min(E[k][s][2] for k in kept if s in E[k])
        rank = sorted(I[gene], key=lambda s: (E[gene][s][2], -abs(E[gene][s][0]), s)) + sorted(U - I[gene], key=lambda s: (minp(s), s))
        if PRIORITY == "strength": rank = sorted(U, key=lambda s: (-max(E[k][s][0] ** 2 for k in kept if s in E[k]), s))
        keep = prune(rank)
        keep.sort(key=lambda s: idx[s])
        # step 6: matrix, sample sizes, LD
        genes = [k for k in kept if any(s in E[k] for s in keep)]
        if gene not in genes: return gene, "untestable_no_instruments", "focal gene has no instrument after pruning"
        gz = dict((r[0], (r[1], r[2])) for r in DB.execute("SELECT snp, gz, gn FROM snp WHERE snp IN (%s)" % ",".join("?" * len(keep)), keep))
        with open(out + ".matrix", "w") as fm, open(out + ".n", "w") as fn:
            fm.write("GENES " + " ".join(genes) + " BETA_GWAS\n"); fn.write("GENES " + " ".join(genes) + " N_GWAS\n")
            for s in keep:
                ns = [E[k][s][1] for k in genes if s in E[k]]; fill = max(ns)
                b = ["%.10g" % (E[k][s][0] / math.sqrt(E[k][s][1] + E[k][s][0] ** 2)) if s in E[k] else "0" for k in genes]
                n = ["%.10g" % (E[k][s][1] if s in E[k] else fill) for k in genes]
                fm.write(" ".join([s] + b + ["%.10g" % gz[s][0]]) + "\n"); fn.write(" ".join([s] + n + ["%.10g" % gz[s][1]]) + "\n")
        with open(out + ".ld", "w") as fh:
            for s in keep: fh.write(" ".join("%.6g" % L[idx[s]][idx[t]] for t in keep) + "\n")
        with open(out + ".model.tsv", "w") as fh:
            fh.write("gene\trole\tdecision\treason\tr2\tshared_eQTLs\tindependent_eQTLs\tinstruments_after_pruning\n")
            fh.write("\t".join([gene, "focal", "kept", "", "", "", str(len(I[gene])), str(sum(1 for s in keep if s in E[gene]))]) + "\n")
            for h, dec, why, v, ns in info:
                fh.write("\t".join([h, "neighbor", dec if (dec == "dropped" or h in genes) else "dropped", why if dec == "dropped" else ("" if h in genes else "no instrument left after pruning"),
                                    str(v), str(ns), str(len(I[h])), str(sum(1 for s in keep if s in E[h]))]) + "\n")
        nd = sum(1 for x in info if x[1] == "dropped" and x[2].startswith("correlated"))
        return gene, "ok", "%d instruments (%d before pruning; %d from the focal gene's selection), %d gene(s) in model, %d neighbor(s) found, %d removed as correlated" % (
            len(keep), len(U), sum(1 for s in keep if s in I[gene]), len(genes), len(cand), nd)
    except Exception as e:
        return gene, "error", "%s: %s" % (type(e).__name__, e)

def pmap(fn, items, jobs, run, label):
    res = []; t0 = time.time()
    with Pool(jobs, initializer=init2, initargs=(run, GDIR)) as pool:
        for i, r in enumerate(pool.imap_unordered(fn, items, chunksize=4), 1):
            res.append(r)
            if i % 500 == 0 or i == len(items): log("  %s: %d of %d (%.0f s)" % (label, i, len(items), time.time() - t0))
    return res

def build(a):
    global GDIR
    run = a.run; init(run); GDIR = "genes_" + a.tag; os.makedirs(os.path.join(run, GDIR), exist_ok=True)
    genes = [l.strip() for l in open(a.genes) if l.strip()]; genes = list(dict.fromkeys(genes))
    known = set(r[0] for r in DB.execute("SELECT gene FROM gene"))
    log("focal genes:", len(genes), "| in eQTLGen:", sum(1 for g in genes if g in known))
    log("step 1: independent eQTLs of the focal genes")
    pmap(run_cojo, genes, a.jobs, run, "COJO")
    log("step 2: neighboring genes")
    nb = pmap(neighbors, genes, a.jobs, run, "neighbors")
    extra = sorted(set(h for _, hs in nb for h in hs) - set(genes))
    log("  distinct neighboring genes not in the list:", len(extra))
    pmap(run_cojo, extra, a.jobs, run, "COJO (neighbors)")
    log("steps 3-6: models")
    res = pmap(build_gene, genes, a.jobs, run, "models")
    sym = dict(DB.execute("SELECT gene, symbol FROM gene").fetchall())
    res.sort()
    with open(os.path.join(run, "status_%s.tsv" % a.tag), "w") as fh:
        fh.write("gene\tsymbol\tstatus\tdetail\n")
        for g, st, det in res: fh.write("\t".join([g, sym.get(g, ""), st if g in known else "untestable_no_eqtls", det if g in known else "gene not in eQTLGen significant cis-eQTLs"]) + "\n")
    c = {}
    for g, st, det in res:
        st = st if g in known else "untestable_no_eqtls"; c[st] = c.get(st, 0) + 1
    log("status:", ", ".join("%s %d" % kv for kv in sorted(c.items())))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd")
    p = sp.add_parser("prep"); p.add_argument("--run", required=True); p.add_argument("--outcome", required=True)
    p.add_argument("--eqtl", default="data/cis-eQTL_significant_20181017.txt.gz"); p.add_argument("--panel", default="ref/cache")
    b = sp.add_parser("build"); b.add_argument("--run", required=True); b.add_argument("--genes", required=True); b.add_argument("--jobs", type=int, default=8); b.add_argument("--tag", required=True)
    a = ap.parse_args()
    if a.cmd == "prep": prep(a)
    elif a.cmd == "build": build(a)
    else: ap.print_help()
