#!/usr/bin/env python3
"""Formal Open Targets disease-target download for MONDO_0005416.
Rules set before this query: all associated targets, no score floor.
"""
import json, time, sys, urllib.request
from datetime import datetime
from pathlib import Path

import sys
sys.path.insert(0, "config")
from config import ROOT, FIG_ROOT, VINA_BIN  # noqa: E402
OUT = ROOT / "05_results/netpharm_stage4_20261216"
OUT.mkdir(parents=True, exist_ok=True)
URL = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASE = "MONDO_0005416"
PAGE_SIZE = 100

QUERY = """
query DiseaseTargets($efoId: String!, $index: Int!, $size: Int!) {
  meta { dataVersion { year month } apiVersion { x y z } }
  disease(efoId: $efoId) {
    id
    name
    associatedTargets(page: {index: $index, size: $size}) {
      count
      rows {
        score
        datatypeScores { id score }
        target {
          id
          approvedSymbol
          approvedName
        }
      }
    }
  }
}
"""

def post(variables):
    payload = json.dumps({"query": QUERY, "variables": variables}).encode()
    req = urllib.request.Request(URL, data=payload, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return json.loads(resp.read().decode())

start = datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %z")
print("START", start, flush=True)

first = post({"efoId": DISEASE, "index": 0, "size": PAGE_SIZE})
if "errors" in first:
    print("ERRORS", first["errors"], flush=True)
    sys.exit(1)

meta = first["data"]["meta"]
disease = first["data"]["disease"]
total = disease["associatedTargets"]["count"]
print("meta", meta, "disease", disease["id"], disease["name"], "count", total, flush=True)

rows = list(disease["associatedTargets"]["rows"])
n_pages = (total + PAGE_SIZE - 1) // PAGE_SIZE
for i in range(1, n_pages):
    data = post({"efoId": DISEASE, "index": i, "size": PAGE_SIZE})
    if "errors" in data:
        print("ERRORS page", i, data["errors"], flush=True)
        sys.exit(1)
    chunk = data["data"]["disease"]["associatedTargets"]["rows"]
    rows.extend(chunk)
    print(f"page {i}/{n_pages-1} got {len(chunk)} cumulative {len(rows)}", flush=True)
    time.sleep(0.15)

assert len(rows) == total, (len(rows), total)

# Save raw JSON
raw_path = OUT / "OpenTargets_MONDO_0005416_all_associations_raw_20261216.json"
with raw_path.open("w") as f:
    json.dump({
        "query_start_Asia_Shanghai": start,
        "query_end_Asia_Shanghai": datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %z"),
        "meta": meta,
        "disease_id": disease["id"],
        "disease_name": disease["name"],
        "count": total,
        "page_size": PAGE_SIZE,
        "rows": rows,
    }, f)
print("wrote", raw_path, flush=True)

# TSV/CSV-friendly table
import csv
tsv_path = OUT / "OpenTargets_MONDO_0005416_all_targets_20261216.csv"
with tsv_path.open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["ensembl_id", "approved_symbol", "approved_name", "overall_score",
                "datatype_scores_json"])
    for r in rows:
        t = r["target"]
        w.writerow([
            t["id"],
            t["approvedSymbol"],
            t.get("approvedName") or "",
            r["score"],
            json.dumps(r.get("datatypeScores") or [], ensure_ascii=False),
        ])
print("wrote", tsv_path, "n=", len(rows), flush=True)

# summary
scores = [r["score"] for r in rows]
symbols = [r["target"]["approvedSymbol"] for r in rows]
uniq_sym = sorted(set(symbols))
print("n_rows", len(rows), "n_unique_symbols", len(uniq_sym),
      "score_min", min(scores), "score_max", max(scores), flush=True)
for thr in [0.1, 0.2, 0.3, 0.5]:
    n = sum(1 for s in scores if s >= thr)
    print(f"score>={thr}: {n}", flush=True)

meta_path = OUT / "OpenTargets_query_meta_20261216.txt"
with meta_path.open("w") as f:
    f.write(f"query_start_Asia_Shanghai: {start}\n")
    f.write(f"query_end_Asia_Shanghai: {datetime.now().astimezone().strftime('%Y-%m-%d %H:%M:%S %z')}\n")
    f.write(f"disease_id: {disease['id']}\n")
    f.write(f"disease_name: {disease['name']}\n")
    f.write(f"dataVersion: {meta['dataVersion']['year']}.{meta['dataVersion']['month']}\n")
    f.write(f"apiVersion: {meta['apiVersion']['x']}.{meta['apiVersion']['y']}.{meta['apiVersion']['z']}\n")
    f.write(f"n_associations: {total}\n")
    f.write(f"n_unique_approved_symbol: {len(uniq_sym)}\n")
    f.write("main_analysis: all associations, no score floor\n")
print("DONE", flush=True)
