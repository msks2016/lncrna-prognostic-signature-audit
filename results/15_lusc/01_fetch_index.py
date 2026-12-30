
import json, urllib.request, csv, sys

def post(endpoint, payload):
    req = urllib.request.Request(endpoint, data=json.dumps(payload).encode(),
                                 headers={'Content-Type': 'application/json'})
    return json.load(urllib.request.urlopen(req, timeout=120))

# --- files: STAR counts, TCGA-LUSC ---
filt = {"op":"and","content":[
  {"op":"=","content":{"field":"cases.project.project_id","value":"TCGA-LUSC"}},
  {"op":"=","content":{"field":"data_type","value":"Gene Expression Quantification"}},
  {"op":"=","content":{"field":"analysis.workflow_type","value":"STAR - Counts"}}]}
files = []
frm = 0
while True:
    p = {"filters":filt,"format":"JSON","size":600,"from":frm,
         "fields":"file_id,file_name,cases.submitter_id,cases.samples.sample_type"}
    r = post("https://api.gdc.cancer.gov/files", p)
    hits = r["data"]["hits"]
    files.extend(hits)
    frm += len(hits)
    if frm >= r["data"]["pagination"]["total"] or not hits: break
print("files:", len(files))
with open("lusc_files.csv","w",newline="") as fh:
    w = csv.writer(fh); w.writerow(["file_id","case_id","sample_type"])
    for h in files:
        case = h["cases"][0]["submitter_id"] if h.get("cases") else ""
        st = ""
        try: st = h["cases"][0]["samples"][0]["sample_type"]
        except Exception: pass
        w.writerow([h["file_id"], case, st])

# --- clinical ---
cfilt = {"op":"=","content":{"field":"project.project_id","value":"TCGA-LUSC"}}
p = {"filters":cfilt,"format":"JSON","size":600,"expand":"diagnoses,demographic",
     "fields":"submitter_id,diagnoses.days_to_death,diagnoses.vital_status,diagnoses.age_at_diagnosis,diagnoses.ajcc_pathologic_stage,demographic.gender"}
r = post("https://api.gdc.cancer.gov/cases", p)
cases = r["data"]["hits"]
print("cases:", len(cases))
with open("lusc_clinical.csv","w",newline="") as fh:
    w = csv.writer(fh); w.writerow(["case_id","vital","days_to_death","days_to_last_follow","stage","age_days","gender"])
    for c in cases:
        d = (c.get("diagnoses") or [{}])[0]
        g = (c.get("demographic") or {})
        w.writerow([c["submitter_id"], d.get("vital_status",""), d.get("days_to_death",""),
                    d.get("days_to_last_follow_up",""), d.get("ajcc_pathologic_stage",""),
                    d.get("age_at_diagnosis",""), g.get("gender","")])
print("wrote clinical")