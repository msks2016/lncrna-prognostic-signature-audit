
import json, urllib.request
filt = {"op":"=","content":{"field":"project.project_id","value":"TCGA-LUSC"}}
payload = {"filters":filt,"format":"JSON","size":3,"expand":"diagnoses,demographic"}
req = urllib.request.Request("https://api.gdc.cancer.gov/cases", data=json.dumps(payload).encode(),
                             headers={'Content-Type':'application/json'})
cases = json.load(urllib.request.urlopen(req, timeout=120))["data"]["hits"]
d = (cases[0].get("diagnoses") or [{}])[0]
g = cases[0].get("demographic") or {}
print("ALL diagnosis keys:", sorted(d.keys()))
print("DEmographic keys:", sorted(g.keys()))
print("sample diagnosis:", {k: d.get(k) for k in ["vital_status","days_to_death","days_to_last_follow_up","ajcc_pathologic_stage"]})
print("sample demographic:", {k: g.get(k) for k in ["vital_status","days_to_death","gender","race","ethnicity"]})
