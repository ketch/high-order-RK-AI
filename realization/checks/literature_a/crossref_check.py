"""Item 6: look up every DOI listed in the three notes on Crossref and print title, authors, venue, year,
volume, pages. Usage: python3 crossref_check.py > crossref_check.log"""
import json, subprocess, urllib.parse

DOIS = [
    "10.1007/BFb0089234", "10.1093/imanum/10.4.463", "10.1137/0732002", "10.1016/0168-9274(95)00071-2",
    "10.1007/BF02139473", "10.1137/0730061", "10.1137/0912054", "10.1093/oso/9780198534327.001.0001",
    "10.1007/BFb0060019", "10.1016/S0168-9274(96)00028-1", "10.1090/S0025-5718-1972-0305608-0",
    "10.1023/A:1019176422613", "10.1137/S1064827598332497",
    "10.1016/0168-9274(93)90145-H", "10.1007/BF01396335", "10.1007/BF01396178", "10.1093/imanum/2.1.83",
    "10.1007/BF01995113",
]
for doi in DOIS:
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="/:")
    r = subprocess.run(["curl", "-s", "-m", "20", "-A", "literature-check/1.0", url], capture_output=True, text=True)
    try:
        m = json.loads(r.stdout)["message"]
    except Exception:
        print(f"{doi}: NOT FOUND / error: {r.stdout[:80]!r}")
        continue
    au = "; ".join(f"{a.get('given', '')} {a.get('family', '')}".strip() for a in m.get("author", []))
    yr = (m.get("issued", {}).get("date-parts") or [[None]])[0]
    print(f"{doi}\n   title: {m.get('title', [''])[0]}\n   authors: {au}\n   venue: {(m.get('container-title') or [''])[0]}"
          f" vol {m.get('volume')} issue {m.get('issue')} pages {m.get('page')} issued {yr}")
