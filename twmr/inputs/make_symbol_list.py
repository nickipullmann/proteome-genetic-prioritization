#!/usr/bin/env python3
"""
make_symbol_list.py  (final version, 2026-12-02)
Builds the list of gene symbols of the proteins detected in the conditioned medium (CM) from the proteomics results workbook.
A protein group is included when
  - it is not flagged as a contaminant (column Contaminant), and
  - it has a quantity in at least one of the two technical replicates of the CM sample
    (the first columns named Log2_ADSC-CCM_1_Quantity and Log2_ADSC-CCM_2_Quantity).
Protein groups detected only in the other sample of the submission (ATCC MSC) are left out.
The Genes field of each included group is split at ";" and every symbol is kept once. Output: one symbol per line, sorted.
Usage: python3 twmr/inputs/make_symbol_list.py <results workbook .xlsx> <out.txt> [--compare existing.txt]
Needs the Python package openpyxl.
"""
import sys
if len(sys.argv) not in (3, 5): sys.exit(__doc__)
import openpyxl
xlsx, out = sys.argv[1:3]; cmpf = sys.argv[4] if len(sys.argv) == 5 and sys.argv[3] == "--compare" else None
ws = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)["Proteins"]
rows = list(ws.iter_rows(values_only=True)); h = [str(x) for x in rows[0]]
ig, ic = h.index("Genes"), h.index("Contaminant")
q = [h.index("Log2_ADSC-CCM_1_Quantity"), h.index("Log2_ADSC-CCM_2_Quantity")]            # index() gives the first column of each name
def num(x):
    try: float(x); return True
    except (TypeError, ValueError): return False
n_all = len(rows) - 1; n_cm = n_cm_clean = n_other = 0; syms = set(); nogene = 0
for r in rows[1:]:
    cont = str(r[ic]).strip().lower() == "true"; in_cm = any(num(r[c]) for c in q)
    n_cm += in_cm
    if cont: continue
    if not in_cm: n_other += 1; continue
    n_cm_clean += 1
    g = [s.strip() for s in str(r[ig] or "").split(";") if s.strip()]
    if not g: nogene += 1
    syms.update(g)
with open(out, "w") as fh: fh.write("".join(s + "\n" for s in sorted(syms)))
print("protein groups in the workbook: %d" % n_all)
print("protein groups identified in the CM sample: %d" % n_cm)
print("  after removing contaminants: %d (of which without a gene symbol: %d)" % (n_cm_clean, nogene))
print("  unique gene symbols: %d" % len(syms))
print("non-contaminant protein groups found only in the other sample (left out): %d" % n_other)
if cmpf:
    old = set(l.strip() for l in open(cmpf) if l.strip())
    print("COMPARE with %s: %s | only in the new list: %d | only in the existing list: %d" % (cmpf, "identical" if old == syms else "NOT identical", len(syms - old), len(old - syms)))
    if old - syms: print("   only existing:", " ".join(sorted(old - syms)))
    if syms - old: print("   only new:", " ".join(sorted(syms - old)))
