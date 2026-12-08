#!/usr/bin/env python3
"""
make_gene_list.py  (final version, 2026-12-02)
Builds the list of genes to analyze from the gene symbols of the CM proteins.
Each symbol is mapped to an Ensembl gene ID. Candidate IDs, in order of preference:
  0. the ID given for the symbol in the manual map (symbols that no database rule resolves; each was checked
     against the protein's UniProt accession);
  1. the HGNC Ensembl ID of the symbol, when it is an approved symbol;
  2. the ID of the gene that eQTLGen itself lists under that symbol (eQTLGen uses older gene names);
  3. the same two look-ups for the symbols HGNC links to it: the previous symbols of an approved symbol, or, when
     the symbol is itself a previous symbol, the approved symbol that replaced it and that symbol's other previous symbols.
The first candidate with at least one significant cis-eQTL in eQTLGen is used. Symbols with no such ID are left out.
Output: one Ensembl ID per line, sorted, no duplicates; and a key file (<out>_key.tsv) saying how each gene was reached.
Usage: python3 twmr/inputs/make_gene_list.py <CM symbols.txt> <hgnc_complete_set.txt> <eQTLGen significant cis-eQTL file> <manual map.tsv> <out.txt> [--compare existing.txt]
"""
import sys, gzip
if len(sys.argv) not in (6, 8): sys.exit(__doc__)
cmf, hgncf, eqf, manf, out = sys.argv[1:6]; cmpf = sys.argv[7] if len(sys.argv) == 8 and sys.argv[6] == "--compare" else None
def openf(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
cm = sorted(set(l.strip() for l in open(cmf) if l.strip()))
def multi(v): return [x.strip() for x in v.strip('"').split("|") if x.strip()]
appr = {}; from_prev = {}; prev_of = {}
with open(hgncf, encoding="utf-8", errors="replace") as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = dict((k, i) for i, k in enumerate(h))
    for line in fh:
        p = line.rstrip("\n").split("\t"); p += [""] * (len(h) - len(p))
        s = p[ix["symbol"]]; appr[s] = p[ix["ensembl_gene_id"]].strip(); prev_of[s] = multi(p[ix["prev_symbol"]])
        for x in prev_of[s]: from_prev.setdefault(x, []).append(s)
eq_ids = set(); eq_by_sym = {}
with openf(eqf) as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = dict((k, i) for i, k in enumerate(h))
    if "Gene" not in ix or "GeneSymbol" not in ix: sys.exit("ERROR: the eQTLGen file lacks the columns Gene and GeneSymbol")
    ig, isym = ix["Gene"], ix["GeneSymbol"]; m = max(ig, isym) + 1
    for line in fh:
        p = line.rstrip("\n").split("\t", m)
        if p[ig] not in eq_ids: eq_ids.add(p[ig]); eq_by_sym.setdefault(p[isym], set()).add(p[ig])
manual = {}
with open(manf) as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = dict((k, i) for i, k in enumerate(h))
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) > 1 and p[0].strip(): manual[p[ix["symbol"]]] = p[ix["ensembl_gene_id"]]
key = {}; route_n = {}; nomap = []
ROUTES = ("manual map", "HGNC ID of the symbol", "eQTLGen's ID for the symbol", "HGNC ID via linked symbol", "eQTLGen's ID via linked symbol")
for s in cm:
    hit = None
    if s in manual and manual[s] in eq_ids: hit = ("manual map", [manual[s]])
    names = [s]
    if s in appr: names += prev_of.get(s, [])
    elif s in from_prev: names += from_prev[s] + [x for a in from_prev[s] for x in prev_of.get(a, [])]
    for n in names:
        if hit: break
        for name, ids in (("HGNC ID of the symbol" if n == s else "HGNC ID via linked symbol", [appr[n]] if appr.get(n) else []),
                          ("eQTLGen's ID for the symbol" if n == s else "eQTLGen's ID via linked symbol", sorted(eq_by_sym.get(n, ())))):
            ids = [e for e in ids if e in eq_ids]
            if ids: hit = (name, ids); break
    if not hit: nomap.append(s); continue
    route_n[hit[0]] = route_n.get(hit[0], 0) + 1
    for e in hit[1]: key.setdefault(e, []).append("%s (%s)" % (s, hit[0]))
genes = sorted(key)
with open(out, "w") as fh: fh.write("".join(g + "\n" for g in genes))
with open(out.rsplit(".", 1)[0] + "_key.tsv", "w") as fh: fh.write("".join("%s\t%s\n" % (g, "; ".join(key[g])) for g in genes))
print("genes with a significant cis-eQTL in eQTLGen: %d" % len(eq_ids))
print("CM symbols: %d | with a significant cis-eQTL: %d | without: %d | genes written: %d" % (len(cm), len(cm) - len(nomap), len(nomap), len(genes)))
for k in ROUTES: print("   mapped by %s: %d" % (k, route_n.get(k, 0)))
if cmpf:
    old = set(l.strip() for l in open(cmpf) if l.strip()); new = set(genes)
    print("COMPARE with %s: %s | only in the new list: %d | only in the existing list: %d" % (cmpf, "identical" if old == new else "NOT identical", len(new - old), len(old - new)))
    for g in sorted(new - old)[:40]: print("   only new: %s  from %s" % (g, "; ".join(key[g])))
    for g in sorted(old - new)[:40]: print("   only existing:", g)
