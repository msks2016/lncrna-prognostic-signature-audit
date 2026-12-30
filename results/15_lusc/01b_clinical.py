
import json, urllib.request, csv
filt = {"op":"=","content":{"field":"project.project_id","value":"TCGA-LUSC"}}
payload = {"filters":filt,"format":"JSON","size":600,"expand":"diagnoses,demographic"}
req = urllib.request.Request("https://api.gdc.cancer.gov/cases", data=json.dumps(payload).encode(),
                             headers={'Content-Type':'application/json'})
cases = json.load(urllib.request.urlopen(req, timeout=120))["data"]["hits"]
print("cases:", len(cases))
c0 = cases[0]
print("keys:", sorted(c0.keys()))
print("diagnosis keys:", sorted((c0.get("diagnoses") or [{}])[0].keys())[:20])
with open("lusc_clinical.csv","w",newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["case_id","vital","days_to_death","days_to_last_follow","stage","age_days","gender"])
    for c in cases:
        d = (c.get("diagnoses") or [{}])[0]; g = (c.get("demographic") or {})
        w.writerow([c["submitter_id"], d.get("vital_status") or "", d.get("days_to_death") if d.get("days_to_death") is not None else "",
                    d.get("days_to_last_follow_up") if d.get("days_to_last_follow_up") is not None else "",
                    d.get("ajcc_pathologic_stage") or "", d.get("age_at_diagnosis") if d.get("age_at_diagnosis") is not None else "",
                    g.get("gender") or ""])
print("rewrote clinical")
