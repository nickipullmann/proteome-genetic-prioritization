#!/usr/bin/env python3
"""STRING interaction partners for HSD17B12 and ARG1 (human, 9606), with per-channel evidence,
plus PubMed co-mention titles for partners supported by text mining.

Steps
  1. Resolve symbols to STRING IDs (get_string_ids) and record the STRING version.
  2. interaction_partners, limit 20 per gene (STRING ranks partners by combined score).
     Channels as returned by the API (each already combines direct + transferred evidence):
       score = combined, tscore = text mining, escore = experiments, dscore = databases,
       ascore = coexpression, nscore = neighborhood, fscore = gene fusion, pscore = co-occurrence.
     "dominant_channel" = the channel with the highest score among the four main ones.
  3. Text-mining-supported partners: tscore > 0.4. For each pair, PubMed (NCBI E-utilities) search
     "<GENE>"[tiab] AND "<PARTNER>"[tiab]; total hit count and up to 15 most relevant titles,
     saved for reading. STRING's own text-mining corpus (PubMed abstracts + full texts) is not
     downloadable via the API, so this co-mention search is a proxy for it.

Outputs (this folder)
  string_ids.tsv, string_partners_top20.tsv, string_textmining_partners.tsv,
  pubmed_comention_titles.tsv, string_run_info.json

Usage: python3 string_partners_HSD17B12_ARG1.py
Only the gene symbols are sent to STRING/NCBI; the client identifies itself generically.
"""
import csv, json, time, urllib.parse, urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent
GENES = ["HSD17B12", "ARG1"]
SPECIES = 9606
LIMIT = 20
TM_CUTOFF = 0.4
STRING = "https://string-db.org/api"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
CALLER = "analysis_script"
CHANNELS = [("score", "combined"), ("tscore", "textmining"), ("escore", "experiments"),
            ("dscore", "databases"), ("ascore", "coexpression"), ("nscore", "neighborhood"),
            ("fscore", "fusion"), ("pscore", "cooccurrence")]
MAIN4 = ["textmining", "experiments", "databases", "coexpression"]


def get(url, params, fmt="json"):
    q = urllib.parse.urlencode(params, safe="%")
    req = urllib.request.Request(f"{url}?{q}", headers={"User-Agent": CALLER})
    with urllib.request.urlopen(req, timeout=60) as r:
        data = r.read().decode()
    return json.loads(data) if fmt == "json" else data


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# 1. identifiers + version -----------------------------------------------------
version = get(f"{STRING}/json/version", {})[0]
ids = get(f"{STRING}/json/get_string_ids",
          {"identifiers": "%0d".join(GENES), "species": SPECIES, "limit": 1, "echo_query": 1,
           "caller_identity": CALLER})
idmap = {r["queryItem"]: r for r in ids}
assert set(idmap) == set(GENES), idmap.keys()
assert all(idmap[g]["preferredName"] == g for g in GENES), [(g, idmap[g]["preferredName"]) for g in GENES]
write_tsv(OUT / "string_ids.tsv", ids, ["queryItem", "stringId", "preferredName", "annotation"])

# 2. partners ------------------------------------------------------------------
rows = []
for g in GENES:
    time.sleep(1)
    res = get(f"{STRING}/json/interaction_partners",
              {"identifiers": idmap[g]["stringId"], "species": SPECIES, "limit": LIMIT,
               "caller_identity": CALLER})
    res.sort(key=lambda r: -r["score"])
    for rank, r in enumerate(res, 1):
        row = {"query": g, "rank": rank, "partner": r["preferredName_B"], "partner_string_id": r["stringId_B"]}
        for k, name in CHANNELS:
            row[name] = round(float(r[k]), 3)
        row["dominant_channel"] = max(MAIN4, key=lambda c: row[c])
        row["textmining_gt_0.4"] = row["textmining"] > TM_CUTOFF
        row["textmining_only"] = row["textmining"] > TM_CUTOFF and all(row[c] <= TM_CUTOFF for c in MAIN4[1:])
        rows.append(row)
fields = ["query", "rank", "partner", "partner_string_id"] + [n for _, n in CHANNELS] + \
         ["dominant_channel", "textmining_gt_0.4", "textmining_only"]
write_tsv(OUT / "string_partners_top20.tsv", rows, fields)

# partner annotations (one call) for the text-mining table
tm = [r for r in rows if r["textmining_gt_0.4"]]
ann = {}
if tm:
    time.sleep(1)
    res = get(f"{STRING}/json/get_string_ids",
              {"identifiers": "%0d".join(sorted({r["partner_string_id"] for r in tm})), "species": SPECIES,
               "limit": 1, "caller_identity": CALLER})
    ann = {r["stringId"]: r["annotation"].split(";")[0] for r in res}

# 3. PubMed co-mentions ------------------------------------------------------------
title_rows = []
for r in tm:
    term = f'"{r["query"]}"[tiab] AND "{r["partner"]}"[tiab]'
    time.sleep(0.4)
    es = get(f"{EUTILS}/esearch.fcgi", {"db": "pubmed", "term": term, "retmax": 15, "sort": "relevance",
                                        "retmode": "json", "tool": CALLER})["esearchresult"]
    r["partner_description"] = ann.get(r["partner_string_id"], "")
    r["pubmed_query"] = term
    r["pubmed_comention_hits"] = int(es["count"])
    pmids = es["idlist"]
    if pmids:
        time.sleep(0.4)
        sm = get(f"{EUTILS}/esummary.fcgi", {"db": "pubmed", "id": ",".join(pmids), "retmode": "json",
                                             "tool": CALLER})["result"]
        for p in pmids:
            title_rows.append({"query": r["query"], "partner": r["partner"], "pmid": p,
                               "year": sm[p].get("pubdate", "")[:4], "journal": sm[p].get("source", ""),
                               "title": sm[p].get("title", "")})
write_tsv(OUT / "string_textmining_partners.tsv", tm,
          ["query", "rank", "partner", "partner_description", "combined", "textmining", "experiments",
           "databases", "coexpression", "dominant_channel", "textmining_only", "pubmed_comention_hits", "pubmed_query"])
write_tsv(OUT / "pubmed_comention_titles.tsv", title_rows, ["query", "partner", "pmid", "year", "journal", "title"])

json.dump({"string_version": version, "species": SPECIES, "limit": LIMIT, "textmining_cutoff": TM_CUTOFF,
           "run_date": time.strftime("%Y-%m-%d"), "string_ids": {g: idmap[g]["stringId"] for g in GENES}},
          open(OUT / "string_run_info.json", "w"), indent=2)

# console summary
for g in GENES:
    print(f"\n== {g} ({idmap[g]['stringId']}) top {LIMIT} partners, STRING {version['string_version']}")
    print(f"{'#':>2} {'partner':<10} {'comb':>5} {'text':>5} {'exp':>5} {'db':>5} {'coex':>5}  dominant")
    for r in rows:
        if r["query"] == g:
            print(f"{r['rank']:>2} {r['partner']:<10} {r['combined']:>5} {r['textmining']:>5} {r['experiments']:>5} "
                  f"{r['databases']:>5} {r['coexpression']:>5}  {r['dominant_channel']}{'  <- TM>0.4' if r['textmining_gt_0.4'] else ''}")
print(f"\nText-mining > {TM_CUTOFF}: {len(tm)} pairs; PubMed titles saved: {len(title_rows)}")
