
import json, urllib.request, csv
filt = {"op":"=","content":{"field":"project.project_id","value":"TCGA-LUSC"}}
payload = {"filters":filt,"format":"JSON","size":600,"expand":"diagnoses,demographic"}
req = urllib.request.Request("https://api.gdc.cancer.gov/cases", data=json.dumps(payload).encode(),
                             headers={'Content-Type':'application/json'})
cases = json.load(urllib.request.urlopen(req, timeout=120))["data"]["hits"]
rows = []
for c in cases:
    d = (c.get("diagnoses") or [{}])[0]; g = c.get("demographic") or {}
    rows.append([c["submitter_id"], g.get("vital_status") or "",
                 g.get("days_to_death") if g.get("days_to_death") is not None else "",
                 d.get("days_to_last_follow_up") if d.get("days_to_last_follow_up") is not None else "",
                 d.get("ajcc_pathologic_stage") or "",
                 d.get("age_at_diagnosis") if d.get("age_at_diagnosis") is not None else "",
                 g.get("sex_at_birth") or ""])
with open("lusc_clinical.csv","w",newline="") as fh:
    w = csv.writer(fh); w.writerow(["case_id","vital","days_to_death","days_to_last_follow","stage","age_days","sex"]); w.writerows(rows)
dead = sum(1 for r in rows if str(r[1]).lower()=="dead")
print("cases:", len(rows), "| vital=Dead:", dead, "| vital=Alive:", sum(1 for r in rows if str(r[1]).lower()=="alive"),
      "| other:", sum(1 for r in rows if str(r[1]).lower() not in ("dead","alive")))
