#!/usr/bin/env python3
"""
make_outcome_file.py  (final version, 2026-12-02)
Builds the outcome file used by twmr_v3.py from the T2D GWAS as downloaded.
The GWAS file identifies variants by chromosome and position; eQTLGen identifies them by rs ID. Each GWAS row is given
the rs ID of the eQTLGen SNP at the same chromosome and position (GRCh37) with the same two alleles (in either order).
GWAS rows that match no eQTLGen SNP are left out. Rows keep the order and the exact values of the GWAS file.
Usage: python3 twmr/inputs/make_outcome_file.py <eQTLGen significant cis-eQTL file> <full T2D file> <out.tsv> [--compare existing.tsv]
"""
import sys, gzip
def openf(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
if len(sys.argv) not in (4, 6): sys.exit(__doc__)
eq, t2d, out = sys.argv[1:4]; cmpf = sys.argv[5] if len(sys.argv) == 6 and sys.argv[4] == "--compare" else None
snp = {}; seen = set()
with openf(eq) as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = dict((k, i) for i, k in enumerate(h))
    for line in fh:
        p = line.split("\t", max(ix["SNP"], ix["SNPChr"], ix["SNPPos"], ix["AssessedAllele"], ix["OtherAllele"]) + 1); s = p[ix["SNP"]]
        if s in seen: continue
        seen.add(s); snp.setdefault((p[ix["SNPChr"]], p[ix["SNPPos"]]), []).append((frozenset((p[ix["AssessedAllele"]].upper(), p[ix["OtherAllele"]].upper())), s))
print("eQTLGen SNPs:", len(seen), flush=True)
n_in = n_out = 0; used = set()
with openf(t2d) as fh, open(out, "w") as fo:
    h = fh.readline().split(); ix = dict((k, i) for i, k in enumerate(h))
    for k in ("Chromsome", "Position", "EffectAllele", "NonEffectAllele"):
        if k not in ix: sys.exit("ERROR: the T2D file lacks column " + k)
    fo.write("SNP\t" + "\t".join(h) + "\n")
    for line in fh:
        p = line.split(); n_in += 1
        c = snp.get((p[ix["Chromsome"]], p[ix["Position"]]))
        if not c: continue
        al = frozenset((p[ix["EffectAllele"]].upper(), p[ix["NonEffectAllele"]].upper()))
        for a, s in c:
            if a == al: fo.write(s + "\t" + "\t".join(p) + "\n"); n_out += 1; used.add(s)
print("T2D rows read: %d | rows written: %d | distinct eQTLGen SNPs matched: %d" % (n_in, n_out, len(used)))
if cmpf:
    A = [l.rstrip("\n") for l in open(out)]; B = [l.rstrip("\n") for l in open(cmpf)]
    if A == B: print("COMPARE: identical to", cmpf)
    else:
        sa, sb = set(A), set(B)
        print("COMPARE: NOT identical | rows only in the new file: %d | rows only in the existing file: %d | same rows, different order: %s" % (len(sa - sb), len(sb - sa), "yes" if sa == sb else "no"))
        for lab, d in (("only new", sorted(sa - sb)[:5]), ("only existing", sorted(sb - sa)[:5])):
            for l in d: print("   %s: %s" % (lab, l))
