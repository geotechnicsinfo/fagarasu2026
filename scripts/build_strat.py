#!/usr/bin/env python3
"""Făgărașu Nou 2026 – stratificația geotehnică interpretată, secțiunea și comparația cu Dăeni -> strat.json.

Utilizare (din folderul aplicației):
  python3 scripts/build_strat.py --csv csv --data data.json --out strat.json [--dxf "<dxf_data_rev2.json>"] [--offline]

- straturile geotehnice sunt cele introduse în CPeT-IT (secțiunea „Typical Geotech. Section”), definite în LAYERS;
- statistici pe strat din valorile filtrate (csv/<ID>_prelucrat.csv); zona de refuz nu intră în mediile stratului de deasupra;
- încadrarea pe diagrama Begemann rev. 2 (BBCGEOTECHNIC, iunie 2026) a fiecărei citiri -> distribuția consistenței pe strat;
- cotele terenului: EU-DEM 25 m (OpenTopoData), memorate în scripts/cote_eudem.json (cu --offline se folosește doar memoria);
- comparația cu Dăeni: scripts/daeni_ref.json (extras din github.com/geotechnicsinfo/rport-daeni-boti).
"""
import argparse, json, math, os, time, urllib.request, datetime
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
L10 = math.log10

DEF = [
    dict(cod=1, nume="Praf argilos (loess), zonă superficială afânată (include solul vegetal)", scurt="Loess afânat (suprafață)", culoare="#E9DDB4"),
    dict(cod=2, nume="Praf argilos (loess), plastic vârtos", scurt="Loess plastic vârtos", culoare="#C9A46B"),
    dict(cod=3, nume="Praf argilos (loess) umed, plastic consistent – vârtos – zonă de contact cu roca", scurt="Loess umed, zonă de contact", culoare="#9C9A86"),
    dict(cod=4, nume="Șisturi verzi alterate (roca de bază) – refuz", scurt="Șist verde (refuz)", culoare="#5E7F5A"),
]
# limitele = cele din CPeT-IT (adâncime corectată cu înclinarea, m)
LAYERS = {
    "CPT-2":  [(1, 0.00, 0.75), (2, 0.75, 14.61)],
    "CPT-7":  [(1, 0.00, 0.75), (2, 0.75, 14.59)],
    "CPT-12": [(1, 0.00, 0.75), (2, 0.75, 11.25), (3, 11.25, 12.36), (4, 12.36, 12.40)],
    "CPT-14": [(1, 0.00, 1.50), (2, 1.50, 6.50), (4, 6.50, 6.86)],
    "CPT-16": [(1, 0.00, 1.75), (2, 1.75, 8.00), (3, 8.00, 9.37), (4, 9.37, 9.60)],
}
ORDINE_SECTIUNE = ["CPT-2", "CPT-7", "CPT-12", "CPT-14", "CPT-16"]
CONS = ["curgator", "moale", "consistent", "vartos", "tare"]


# ---------------- Begemann rev. 2 (copie a classify_v2 din app CPT/05_Diagrama validata/scripturi/score_v2.py) ----------
def make_classifier(g):
    def interp_x(pts, q):
        P = sorted(pts, key=lambda p: p[1]); ly = L10(max(q, 1e-3))
        lys = [L10(p[1]) for p in P]; xs = [p[0] for p in P]
        i = 0 if ly <= lys[0] else (len(P) - 2 if ly >= lys[-1] else max(j for j in range(len(P) - 1) if lys[j] <= ly))
        t = (ly - lys[i]) / (lys[i + 1] - lys[i]); return xs[i] + t * (xs[i + 1] - xs[i])
    def qc_at(line, rf):
        (x1, q1), (x2, q2) = line[0], line[-1]
        t = (rf - x1) / (x2 - x1); return 10 ** (L10(q1) + t * (L10(q2) - L10(q1)))
    PL_B = [(2.12, 0.85), (3.01, 10.34), (3.68, 52.41)]
    SP = sorted(g["splines"], key=lambda s: max(p[1] for p in s["pts"]))
    SP_TURBA, SP_ORG = SP[0]["pts"], SP[1]["pts"]
    def find(q1):
        for l in g["lines"]:
            if abs(l["pts"][0][1] - q1) < 0.02 and l["pts"][0][0] > 2: return l["pts"]
    VART, CONSL, MOAL, CURG = find(7.1475), find(1.4667), find(0.6794), find(0.3376)
    STUB = [l["pts"] for l in g["lines"] if abs(l["pts"][0][0] - 2.528) < .01 and abs(l["pts"][0][1] - 0.3376) < .01][0]
    def cons(rf, qc):
        if qc < qc_at(CURG, rf): return "curgator"
        if qc < qc_at(MOAL, rf): return "moale"
        if qc < qc_at(CONSL, rf): return "consistent"
        if qc < qc_at(VART, rf): return "vartos"
        return "tare"
    def classify(rf, qc):
        rf = min(max(rf, 0), 8); qc = min(max(qc, 0.2), 100)
        if rf >= interp_x(SP_TURBA, qc) and qc <= 1.8: return "turba", None
        if rf >= interp_x(SP_ORG, qc) and qc <= 5.3: return "argile_organice", None
        bl = interp_x(STUB, qc) if qc <= STUB[1][1] else interp_x(PL_B, qc)
        if rf >= bl: return "pamanturi_fine", cons(rf, qc)
        if rf < 0.556: return ("pietrisuri", None) if qc >= 1.549 else ("pamanturi_prafoase", None)
        if rf < 2.0:
            if qc < 1.1769: return "pamanturi_prafoase", None
            return "nisip", None
        if qc < 0.85: return "pamanturi_prafoase", cons(rf, qc)
        return "tranzitie", None
    return classify


def hav(a, b, c, d):
    R, t = 6371000, math.pi / 180
    h = math.sin((c - a) * t / 2) ** 2 + math.cos(a * t) * math.cos(c * t) * math.sin((d - b) * t / 2) ** 2
    return 2 * R * math.asin(math.sqrt(h))


def dem(points, cache_path, offline):
    cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
    key = lambda p: f"{p[0]:.6f},{p[1]:.6f}"
    need = [p for p in points if key(p) not in cache]
    if need and not offline:
        for k in range(0, len(need), 90):
            chunk = need[k:k + 90]
            url = "https://api.opentopodata.org/v1/eudem25m?locations=" + "|".join(key(p) for p in chunk)
            r = json.load(urllib.request.urlopen(url, timeout=30))
            for p, res in zip(chunk, r["results"]):
                cache[key(p)] = round(res["elevation"], 2)
            time.sleep(1.1)
        json.dump(cache, open(cache_path, "w"), indent=0)
    return [cache.get(key(p)) for p in points]


def st(a):
    a = np.asarray(a, float); a = a[np.isfinite(a)]
    if not len(a): return None
    return a


def r(v, d=2):
    return None if v is None or not np.isfinite(v) else round(float(v), d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="csv"); ap.add_argument("--data", default="data.json"); ap.add_argument("--out", default="strat.json")
    ap.add_argument("--dxf", default=os.path.expanduser("~/mnt/app CPT/05_Diagrama validata/rev 2/dxf_data_rev2.json"))
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args()
    D = json.load(open(a.data, encoding="utf-8"))
    pos = {t["id"]: t for t in D["teste"]}
    dxf_local = os.path.join(HERE, "dxf_data_rev2.json")
    if os.path.exists(a.dxf):
        g = json.load(open(a.dxf, encoding="utf-8")); json.dump(g, open(dxf_local, "w"))
    else:
        g = json.load(open(dxf_local, encoding="utf-8"))
    classify = make_classifier(g)

    cote = dem([(pos[i]["lat"], pos[i]["lon"]) for i in ORDINE_SECTIUNE], os.path.join(HERE, "cote_eudem.json"), a.offline)
    cota = dict(zip(ORDINE_SECTIUNE, cote))

    teste, pool = [], {d["cod"]: dict(qc=[], fs=[], Rf=[], Ic=[], g=[], cons=[], zone=[], gros=[], ids=[]) for d in DEF}
    for cid, lay in LAYERS.items():
        d = pd.read_csv(os.path.join(a.csv, f"{cid}_prelucrat.csv"), sep=";", decimal=",")
        out = []
        for cod, z1, z2 in lay:
            m = (d.z >= z1) & (d.z < z2 if cod != 4 else d.z <= z2 + 1e-6)
            s = d[m]
            q, f, rf, ic, gm = st(s.qc), st(s.fs), st(s.Rf), st(s.Ic), st(s.gamma)
            row = dict(cod=cod, de_la=z1, pana_la=z2, gros=round(z2 - z1, 2), n=int(m.sum()))
            if q is not None:
                row.update(qc_med=r(q.mean()), qc_min=r(q.min()), qc_max=r(q.max()), qc_sd=r(q.std(ddof=1) if len(q) > 1 else 0),
                           fs_med=r(f.mean(), 1) if f is not None else None, Rf_med=r(np.median(rf)) if rf is not None else None,
                           Ic_med=r(np.median(ic)) if ic is not None else None, gamma_med=r(np.median(gm), 1) if gm is not None else None)
            if cod != 4:
                cl = [classify(rr, qq) for rr, qq in zip(s.Rf, s.qc) if np.isfinite(rr) and np.isfinite(qq) and qq > 0]
                cc = [c for _, c in cl if c]; zz = [z for z, _ in cl]
                row["beg_cons"] = {k: round(100 * cc.count(k) / len(cc), 1) for k in CONS if cc and cc.count(k)}
                row["beg_fine"] = round(100 * zz.count("pamanturi_fine") / len(zz), 1) if zz else None
                P = pool[cod]
                P["qc"] += list(q); P["fs"] += list(f); P["Rf"] += list(rf); P["Ic"] += list(ic); P["g"] += list(gm); P["cons"] += cc; P["zone"] += zz
            pool[cod]["gros"].append(z2 - z1); pool[cod]["ids"].append(cid)
            out.append(row)
        t = pos[cid]
        ref = next((x for x in lay if x[0] == 4), None)
        teste.append(dict(id=cid, lat=t["lat"], lon=t["lon"], adancime=t["adancime_corectata"], refuz=t["refuz"], cota=cota[cid],
                          sist_adancime=ref[1] if ref else None, sist_cota=r(cota[cid] - ref[1], 1) if ref and cota[cid] else None,
                          baza_cota=r(cota[cid] - t["adancime_corectata"], 1) if cota[cid] else None, straturi=out))

    sint = []
    for dd in DEF:
        P = pool[dd["cod"]]
        row = dict(cod=dd["cod"], n_cpt=len(P["ids"]), cpt=P["ids"], gros_min=r(min(P["gros"])) if P["gros"] else None, gros_max=r(max(P["gros"])) if P["gros"] else None)
        if dd["cod"] != 4 and P["qc"]:
            q = np.array(P["qc"]); row.update(n=len(q), qc_med=r(q.mean()), qc_sd=r(q.std(ddof=1)), qc_cv=r(q.std(ddof=1) / q.mean(), 2),
                qc_p10=r(np.percentile(q, 10)), qc_p90=r(np.percentile(q, 90)), fs_med=r(np.mean(P["fs"]), 1), Rf_med=r(np.median(P["Rf"])),
                Ic_med=r(np.median(P["Ic"])), gamma_med=r(np.median(P["g"]), 1),
                beg_cons={k: round(100 * P["cons"].count(k) / len(P["cons"]), 1) for k in CONS if P["cons"].count(k)},
                beg_fine=round(100 * P["zone"].count("pamanturi_fine") / len(P["zone"]), 1))
        sint.append(row)

    # secțiunea: lungimi în lungul traseului 2-7-12-14-16 + profilul terenului la ~10 m
    ids = ORDINE_SECTIUNE; x = [0.0]
    for i in range(1, len(ids)):
        p, q = pos[ids[i - 1]], pos[ids[i]]
        x.append(x[-1] + hav(p["lat"], p["lon"], q["lat"], q["lon"]))
    prof_pts, prof_x = [], []
    for i in range(1, len(ids)):
        p, q = pos[ids[i - 1]], pos[ids[i]]; L = x[i] - x[i - 1]; n = max(2, int(L / 10))
        for k in range(n + (1 if i == len(ids) - 1 else 0)):
            t = k / n; prof_pts.append((p["lat"] + t * (q["lat"] - p["lat"]), p["lon"] + t * (q["lon"] - p["lon"]))); prof_x.append(x[i - 1] + t * L)
    prof_z = dem(prof_pts, os.path.join(HERE, "cote_eudem.json"), a.offline)
    sect = dict(ordine=ids, puncte=[dict(id=i, x=round(xx, 1), cota=cota[i]) for i, xx in zip(ids, x)], lungime=round(x[-1], 1),
                teren=[[round(xx, 1), zz] for xx, zz in zip(prof_x, prof_z) if zz is not None])

    # Dăeni
    DR = json.load(open(os.path.join(HERE, "daeni_ref.json"), encoding="utf-8"))
    for f in DR["foraje"]:
        f["sist_cota"] = r(f["cota"] - f["sist"], 1) if f["sist"] is not None and f["cota"] else None
    q2 = np.array(pool[2]["qc"]); 
    fn_loess = dict(interval="stratul 2 (loess plastic vârtos), toate CPT-urile", n=len(q2), qc_med=r(np.median(q2)), qc_p10=r(np.percentile(q2, 10)),
                    qc_p90=r(np.percentile(q2, 90)), Rf_med=r(np.median(pool[2]["Rf"])), Ic_med=r(np.median(pool[2]["Ic"])))
    daeni = dict(sursa=DR["sursa"], loess_cpt=DR["loess_cpt"], fn_loess=fn_loess,
                 foraje_sist=[f for f in DR["foraje"] if f["sist"] is not None or f["frag"] is not None],
                 foraje_apropiate=DR["foraje"][:8], foraje_all=[dict(id=f["id"], lat=f["lat"], lon=f["lon"], sist=f["sist"], frag=f["frag"], dist_km=f["dist_km"]) for f in DR["foraje"]], n_foraje=len(DR["foraje"]), n_sist=sum(f["sist"] is not None for f in DR["foraje"]),
                 dist_min=DR["foraje"][0]["dist_km"], dist_max=max(f["dist_km"] for f in DR["foraje"]))

    S = dict(meta=dict(generat=datetime.date.today().isoformat(), cote_sursa="EU-DEM 25 m (Copernicus) prin OpenTopoData – cote aproximative, ±2–3 m; punctele nu au fost nivelate",
                       begemann="Diagrama Begemann rev. 2 (adaptare Schmertmann 1978, validată BBCGEOTECHNIC iunie 2026 pe 658 puncte laborator↔CPT, inclusiv Dăeni)",
                       metoda="Straturile sunt cele introduse în CPeT-IT (Typical Geotech. Section), alese pe profilele qc/fs/Ic filtrate; consistența este estimată din CPT, fără probe de laborator pe amplasament."),
             straturi_def=DEF, teste=teste, sinteza=sint, sectiune=sect, daeni=daeni)
    json.dump(S, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, separators=(",", ":"))
    print("ok", a.out, os.path.getsize(a.out))

if __name__ == "__main__":
    main()
