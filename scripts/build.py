#!/usr/bin/env python3
"""Făgărașu Nou 2026 – prelucrare CPT din fișierele brute Geo-Explorer și generarea datelor aplicației.

Utilizare:
  python3 scripts/build.py --raw "<folder raw data>" --kmz "<plan.kmz>" --poze "<folder poze>" --out . [--csv <folder>] [--png <folder>]

Rezultă: cpt.json (serii complete, pas 1 cm, brut + filtrat), data.json (sumar, poziții, poze),
csv/<ID>_prelucrat.csv, csv/<ID>_straturi.csv, photos/<ID>/NN.jpg + t_NN.jpg.

FILTRAREA VALORILOR ABERANTE (declarată; datele brute se păstrează neschimbate în cpt.json și în CSV):
  F1 valori imposibile fizic: qc <= 0 sau fs < 0  -> eliminate (fără valoare);
  F2 artefact la adăugarea tijei (oprire: viteză < 1 cm/s): qc la citirea opririi și la cea dinainte,
     fs de la citirea dinaintea opririi până la 5 cm după ea -> înlocuite prin interpolare liniară;
  F3 vârfuri izolate (filtru Hampel): fereastră ±10 cm, abatere > 3 x 1,4826 x MAD față de mediana locală
     și peste pragul minim (qc: 0,30 MPa; fs: 15 kPa), numai grupuri de cel mult 3 citiri consecutive (3 cm)
     -> înlocuite prin interpolare liniară; abaterile mai lungi sunt tratate ca strat subțire real și rămân.
  Zona de refuz de la bază (de la ultima citire cu qc < 5 MPa până la capăt, la sondajele cu qc > 20 MPa pe
  ultimele citiri), plus 5 cm deasupra ei, nu se filtrează cu F3; F2 se aplică acolo doar la qc și doar pentru căderile nete.

IPOTEZE: qt = qc (con fără u2); fără nivel hidrostatic în adâncimea investigată; γ estimat (Robertson & Cabal 2010),
limitat la 14–21 kN/m³; Ic Robertson (2009) iterativ; adâncimea corectată cu înclinarea.
"""
import argparse, glob, json, os, re, zipfile, datetime
import numpy as np, pandas as pd

PA = 100.0
SBT = {1: "sensibil, fin", 2: "organic / turbă", 3: "argilă – argilă prăfoasă", 4: "praf argilos – argilă prăfoasă",
       5: "nisip prăfos – praf nisipos", 6: "nisip – nisip prăfos", 7: "nisip îndesat – nisip cu pietriș",
       8: "nisip foarte îndesat / cimentat", 9: "fin, foarte rigid (supraconsolidat)"}
SBT_COL = {1: "#B5B5B5", 2: "#8B6B4E", 3: "#A8814D", 4: "#C9A46B", 5: "#E4C27C", 6: "#F3D36B", 7: "#F0B35B", 8: "#D98F3E", 9: "#9C8C78"}

# Date de teren citite de pe eticheta fotografiată la fiecare punct (poze/cptNN): poziție GPS (DMS) și dată.
TEREN = {
    "CPT-2":  dict(fisier="81-02.csv", n="44°51'43.0\"", e="28°15'53.5\"", data="2026-11-27", poze="cpt2"),
    "CPT-7":  dict(fisier="81-07.csv", n="44°51'47.6\"", e="28°15'54.2\"", data="2026-11-29", poze="cpt7"),
    "CPT-12": dict(fisier="81-12.csv", n="44°51'51.8\"", e="28°15'54.8\"", data="2026-11-29", poze="cpt12"),
    "CPT-14": dict(fisier="81-14.csv", n="44°51'51.2\"", e="28°15'47.0\"", data="2026-11-30", poze="cpt14",
                   nota="Fișierul Geo-Explorer are numărul de test „14b” (a doua încercare în punctul CPT-14); "
                        "data de pe eticheta fotografiată este 30.11.2026."),
    "CPT-16": dict(fisier="81-16.csv", n="44°51'54.0\"", e="28°15'43.7\"", data="2026-11-30", poze="cpt16"),
}


def dms(s):
    d, m, sec = re.match(r"(\d+)°(\d+)'([\d.]+)\"", s).groups()
    return round(int(d) + int(m) / 60 + float(sec) / 3600, 7)


def dist_m(a, b, c, d):
    R, t = 6371000, np.pi / 180
    h = np.sin((c - a) * t / 2) ** 2 + np.cos(a * t) * np.cos(c * t) * np.sin((d - b) * t / 2) ** 2
    return float(2 * R * np.arcsin(np.sqrt(h)))


def citeste(path):
    L = open(path, encoding="latin-1").read().splitlines()
    i = next(k for k, l in enumerate(L) if l.startswith('"Depth"'))
    meta, zs = {}, {}
    sect = None
    for l in L[:i]:
        if "Zeroshifts before" in l: sect = "inainte"; continue
        if "Zeroshifts after" in l: sect = "dupa"; continue
        m = re.match(r"Channel (\d)\s*:\s*(-?\d+)\s*mV(?:\s*\(=\s*(-?[\d.]+))?", l)
        if m and sect:
            zs.setdefault(sect, {})[int(m.group(1))] = dict(mV=int(m.group(2)), val=float(m.group(3)) if m.group(3) else None)
            continue
        if ":" in l:
            k, v = l.split(":", 1); meta[k.strip()] = v.strip()
    rows = [[c.strip('"') for c in l.split("\t")] for l in L[i + 3:] if l.strip()]
    d = pd.DataFrame(rows).iloc[:, [0, 1, 2, 4, 5, 9]]
    d.columns = ["z_brut", "qc_brut", "fs_brut", "ix", "iy", "v"]
    return d.apply(pd.to_numeric, errors="coerce").reset_index(drop=True), meta, zs


def hampel(x, k=10, nsig=3.0, prag=0.0, maxlen=3):
    s = pd.Series(x)
    med = s.rolling(2 * k + 1, center=True, min_periods=5).median()
    mad = (s - med).abs().rolling(2 * k + 1, center=True, min_periods=5).median()
    dev = (s - med).abs()
    f = ((dev > nsig * 1.4826 * mad) & (dev > prag)).fillna(False).to_numpy().copy()
    # doar vârfuri izolate: grupurile de peste `maxlen` citiri consecutive sunt considerate strat subțire real și se păstrează
    i = 0
    while i < len(f):
        if f[i]:
            j = i
            while j < len(f) and f[j]: j += 1
            if j - i > maxlen: f[i:j] = False
            i = j
        else:
            i += 1
    return f


def filtreaza(d):
    """Întoarce qc, fs filtrate + codul filtrului pe fiecare citire (0 = nemodificat)."""
    n = len(d)
    qc, fs = d.qc_brut.to_numpy(float).copy(), d.fs_brut.to_numpy(float).copy()
    fq, ff = np.zeros(n, int), np.zeros(n, int)
    # F1
    inv_q, inv_f = qc <= 0, fs < 0
    fq[inv_q] = 1; ff[inv_f] = 1
    # zona de refuz de la bază (qc > 20 MPa pe ultimele citiri): de la ultima citire cu qc < 5 MPa până la capăt
    r0 = n
    if np.nanmax(qc[-5:]) > 20:
        sub = np.where(qc < 5)[0]
        r0 = int(sub[-1]) + 1 if len(sub) else 0
    # F2 – opriri pentru adăugarea tijei
    opriri = [i for i in range(n) if d.v[i] < 1.0 and d.z_brut[i] > 0.05]
    for i in opriri:
        for j in range(max(i - 1, 0), min(i + 1, n)):
            if fq[j] != 0: continue
            if j >= r0:      # în zona de refuz doar căderile nete (sub ambii vecini)
                if not (0 < j < n - 1 and qc[j] < min(qc[j - 1], qc[j + 1])): continue
            fq[j] = 2
        for j in range(max(i - 1, 0), min(i + 6, n)):
            if ff[j] == 0 and j < r0: ff[j] = 2
    # F3 – Hampel pe valorile rămase (nu se aplică în zona de refuz)
    q_tmp, f_tmp = qc.copy(), fs.copy()
    q_tmp[fq > 0] = np.nan; f_tmp[ff > 0] = np.nan
    q_tmp = pd.Series(q_tmp).interpolate(limit_direction="both").to_numpy()
    f_tmp = pd.Series(f_tmp).interpolate(limit_direction="both").to_numpy()
    in_refuz = np.arange(n) >= r0 - 5
    hq = hampel(q_tmp, prag=0.30) & (fq == 0) & ~in_refuz
    hf = hampel(f_tmp, prag=15.0) & (ff == 0) & ~in_refuz
    fq[hq] = 3; ff[hf] = 3
    # înlocuire: F2/F3 prin interpolare liniară între vecinii valizi; F1 rămâne fără valoare
    qf, ffil = qc.copy(), fs.copy()
    qf[fq > 0] = np.nan; ffil[ff > 0] = np.nan
    qi = pd.Series(qf).interpolate(limit_area="inside").to_numpy()
    fi = pd.Series(ffil).interpolate(limit_area="inside").to_numpy()
    qf = np.where(fq == 1, np.nan, np.where(fq > 0, qi, qf))
    ffil = np.where(ff == 1, np.nan, np.where(ff > 0, fi, ffil))
    return qf, ffil, fq, ff, opriri, r0


def zona(ic):
    return np.select([ic > 3.6, ic > 2.95, ic > 2.6, ic > 2.05, ic > 1.31], [2, 3, 4, 5, 6], 7)


def prelucreaza(d):
    tilt = np.degrees(np.arctan(np.sqrt(np.tan(np.radians(d.ix)) ** 2 + np.tan(np.radians(d.iy)) ** 2)))
    dz = np.diff(d.z_brut, prepend=d.z_brut.iloc[0])
    d["incl"] = tilt
    d["z"] = np.cumsum(dz * np.cos(np.radians(tilt)))
    qf, ff, fq, ffl, opriri, r0 = filtreaza(d)
    d.attrs['r0'] = r0
    d["qc"], d["fs"], d["f_qc"], d["f_fs"] = qf, ff, fq, ffl
    qt = pd.Series(qf).interpolate(limit_direction="both").clip(lower=0.01) * 1000   # kPa, doar pentru σv0
    fsg = pd.Series(ff).interpolate(limit_direction="both").clip(lower=0.1)
    rf_g = (fsg / qt * 100).clip(lower=0.1)
    d["gamma"] = (10 * (0.27 * np.log10(rf_g) + 0.36 * np.log10(qt / PA) + 1.236)).clip(14, 21)
    d["sv0"] = np.cumsum(d.gamma * np.diff(d.z, prepend=0.0))
    sv_ef = d.sv0.clip(lower=1.0)                       # fără nivel hidrostatic
    ok = d.qc.notna() & d.fs.notna() & (d.qc > 0)
    qn = (d.qc * 1000 - d.sv0).clip(lower=1.0)
    d["Rf"] = np.where(ok, d.fs / (d.qc * 1000) * 100, np.nan)
    Fr = (d.fs / qn * 100).clip(lower=1e-3)
    n = np.ones(len(d))
    for _ in range(200):
        Q = ((qn / PA) * (PA / sv_ef) ** n).clip(lower=1e-3)
        ic = np.sqrt((3.47 - np.log10(Q)) ** 2 + (np.log10(Fr) + 1.22) ** 2)
        n_new = np.clip(0.381 * ic + 0.05 * (sv_ef / PA) - 0.15, None, 1.0)
        if np.nanmax(np.abs(n_new - n)) < 1e-4: n = n_new; break
        n = n_new
    d["Qtn"] = np.where(ok, Q, np.nan); d["Fr"] = np.where(ok, Fr, np.nan); d["Ic"] = np.where(ok, ic, np.nan)
    d["SBTn"] = np.where(ok, zona(d.Ic.fillna(2.6)), 0)
    return d, opriri


def straturi(d, fereastra=0.20, hmin=0.50):
    """Straturi de comportament deasupra zonei de refuz + (dacă există) zona de refuz ca strat separat (sbt = 0)."""
    r0 = d.attrs.get("r0", len(d))
    out = _straturi(d.iloc[:r0].reset_index(drop=True), fereastra, hmin) if r0 > 10 else []
    if r0 < len(d):
        x = d.iloc[r0:]
        out.append(dict(de_la=round(float(x.z.iloc[0]), 2), pana_la=round(float(x.z.iloc[-1]), 2), sbt=0, nume="strat tare la bază – refuz",
                        qc_med=r2(x.qc.mean()), qc_min=r2(x.qc.min()), qc_max=r2(x.qc.max()), fs_med=r1(x.fs.mean()),
                        Rf_med=r2(x.Rf.mean()), Ic_med=r2(x.Ic.mean()), gamma_med=r1(x.gamma.mean())))
    return out


def _straturi(d, fereastra, hmin):
    k = max(1, int(round(fereastra / 0.01)))
    ics = d.Ic.interpolate(limit_direction="both").rolling(k, center=True, min_periods=1).median()
    zs = zona(ics)
    seg, s = [], 0
    for i in range(1, len(d) + 1):
        if i == len(d) or zs[i] != zs[s]:
            seg.append([s, i - 1, int(zs[s])]); s = i
    schimb = True
    while schimb and len(seg) > 1:
        schimb = False
        for j, (a, b, zz) in enumerate(seg):
            if d.z.iloc[b] - d.z.iloc[a] < hmin:
                t = j - 1 if j > 0 else j + 1
                seg[t][0] = min(seg[t][0], a); seg[t][1] = max(seg[t][1], b)
                seg.pop(j); schimb = True; break
        m = [seg[0]]
        for a, b, zz in seg[1:]:
            if zz == m[-1][2]: m[-1][1] = b
            else: m.append([a, b, zz])
        seg = m
    out = []
    for a, b, zz in seg:
        x = d.iloc[a:b + 1]
        out.append(dict(de_la=round(float(x.z.iloc[0]), 2), pana_la=round(float(x.z.iloc[-1]), 2), sbt=zz, nume=SBT[zz],
                        qc_med=r2(x.qc.mean()), qc_min=r2(x.qc.min()), qc_max=r2(x.qc.max()), fs_med=r1(x.fs.mean()),
                        Rf_med=r2(x.Rf.mean()), Ic_med=r2(x.Ic.mean()), gamma_med=r1(x.gamma.mean())))
    return out


def r1(v): return None if v is None or not np.isfinite(v) else round(float(v), 1)
def r2(v): return None if v is None or not np.isfinite(v) else round(float(v), 2)
def r3(v): return None if v is None or not np.isfinite(v) else round(float(v), 3)
def lst(s, f): return [f(v) for v in s]


def benzi(d):
    out = []
    for m in range(int(np.floor(d.z.max())) + 1):
        x = d[(d.z >= m) & (d.z < m + 1)]
        if len(x) < 5: continue
        out.append(dict(de_la=m, pana_la=round(min(m + 1, float(d.z.max())), 2), qc_med=r2(x.qc.mean()), qc_min=r2(x.qc.min()),
                        qc_max=r2(x.qc.max()), fs_med=r1(x.fs.mean()), Rf_med=r2(x.Rf.mean()), Ic_med=r2(x.Ic.mean()),
                        sbt=int(zona(np.array([x.Ic.mean()]))[0]) if np.isfinite(x.Ic.mean()) else None))
    return out


def plan_kmz(path):
    t = zipfile.ZipFile(path).read(zipfile.ZipFile(path).namelist()[0]).decode("utf-8")
    out = {}
    for m in re.finditer(r"<Placemark>.*?<name>(.*?)</name>.*?<coordinates>(.*?)</coordinates>", t, re.S):
        lon, lat = m.group(2).strip().split(",")[:2]
        out[m.group(1).strip()] = (round(float(lat), 7), round(float(lon), 7))
    return out


def poze(src, dst, pid):
    from PIL import Image
    os.makedirs(dst, exist_ok=True)
    out = []
    for k, f in enumerate(sorted(glob.glob(os.path.join(src, "*.jp*g"))), 1):
        im = Image.open(f).convert("RGB")
        m = re.search(r"(\d{4}-\d{2}-\d{2}) at (\d+)\.(\d+)\.(\d+) ([AP]M)", os.path.basename(f))
        ts = None
        if m:
            h = int(m.group(2)) % 12 + (12 if m.group(5) == "PM" else 0)
            ts = f"{m.group(1)} {h:02d}:{m.group(3)}"
        big = im.copy(); big.thumbnail((1400, 1400)); big.save(os.path.join(dst, f"{k:02d}.jpg"), quality=82)
        th = im.copy(); th.thumbnail((420, 420)); th.save(os.path.join(dst, f"t_{k:02d}.jpg"), quality=75)
        out.append(dict(src=f"photos/{pid}/{k:02d}.jpg", thumb=f"photos/{pid}/t_{k:02d}.jpg", original=os.path.basename(f),
                        w=big.width, h=big.height, trimisa=ts))
    return out


def figura(d, st, titlu, path):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 5, figsize=(15, 10), sharey=True, gridspec_kw=dict(width_ratios=[3, 3, 2.2, 2.2, 1.2]))
    ax[0].plot(d.qc_brut, d.z, color="#b9c2cc", lw=0.8, label="brut"); ax[0].plot(d.qc, d.z, color="#0A2F4F", lw=0.9, label="filtrat")
    ax[0].set_xlabel("qc [MPa]"); ax[0].legend(loc="lower right", fontsize=8)
    ax[1].plot(d.fs_brut, d.z, color="#e3c3c3", lw=0.8); ax[1].plot(d.fs, d.z, color="#a23b3b", lw=0.9); ax[1].set_xlabel("fs [kPa]")
    ax[2].plot(d.Rf, d.z, color="#3b7a57", lw=0.9); ax[2].set_xlabel("Rf [%]"); ax[2].set_xlim(0, 10)
    ax[3].plot(d.Ic, d.z, color="k", lw=0.9); ax[3].set_xlabel("Ic [-]"); ax[3].set_xlim(1, 4)
    for v in (1.31, 2.05, 2.6, 2.95, 3.6): ax[3].axvline(v, color="grey", lw=0.5, ls="--")
    for r in st:
        ax[4].axhspan(r["de_la"], r["pana_la"], color=SBT_COL.get(r["sbt"], "#5A5A5A"), ec="k", lw=0.4)
        if r["sbt"]: ax[4].text(0.5, (r["de_la"] + r["pana_la"]) / 2, str(r["sbt"]), ha="center", va="center", fontsize=9)
    ax[4].set_xticks([]); ax[4].set_xlabel("SBTn"); ax[4].xaxis.set_label_position("top")
    for a in ax[:4]:
        a.grid(True, lw=0.3, alpha=0.6); a.xaxis.set_label_position("top"); a.xaxis.tick_top()
    ax[0].set_xlim(left=0); ax[1].set_xlim(left=min(0, float(np.nanmin(d.fs_brut))))
    zmax = int(np.ceil(d.z.max()))
    ax[0].set_ylabel("Adâncime [m]"); ax[0].set_ylim(zmax, 0); ax[0].set_yticks(range(0, zmax + 1))
    fig.suptitle(titlu, fontsize=12, y=0.995); fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--raw", required=True); p.add_argument("--kmz", required=True); p.add_argument("--poze")
    p.add_argument("--out", default="."); p.add_argument("--csv"); p.add_argument("--png")
    a = p.parse_args()
    plan = plan_kmz(a.kmz)
    try:
        from pyproj import Transformer
        tr = Transformer.from_crs(4326, 3844, always_xy=True)
    except Exception:
        tr = None
    csvdir = a.csv or os.path.join(a.out, "csv"); os.makedirs(csvdir, exist_ok=True)
    if a.png: os.makedirs(a.png, exist_ok=True)
    full, sumar = [], []
    for nr, (pid, T) in enumerate(TEREN.items(), 1):
        d0, meta, zs = citeste(os.path.join(a.raw, T["fisier"]))
        d, opriri = prelucreaza(d0)
        st = straturi(d)
        lat, lon = dms(T["n"]), dms(T["e"])
        pl = plan.get(pid)
        s70 = None
        if tr:
            x, y = tr.transform(lon, lat); s70 = dict(est=round(x, 1), nord=round(y, 1))
        hms = lambda s: sum(int(v) * k for v, k in zip(s.split(":"), (3600, 60, 1)))
        durata = None
        if meta.get("Time Start") and meta.get("Time at penetration depth"):
            durata = round((hms(meta["Time at penetration depth"]) - hms(meta["Time Start"])) / 60, 1)
        refuz = bool(d.qc_brut.iloc[-5:].max() > 20)
        dn = d.iloc[:d.attrs['r0']]
        filt = dict(
            qc_F1=int((d.f_qc == 1).sum()), qc_F2=int((d.f_qc == 2).sum()), qc_F3=int((d.f_qc == 3).sum()),
            fs_F1=int((d.f_fs == 1).sum()), fs_F2=int((d.f_fs == 2).sum()), fs_F3=int((d.f_fs == 3).sum()),
            n=len(d), opriri=len(opriri),
            qc_pct=round(100 * float((d.f_qc > 0).mean()), 2), fs_pct=round(100 * float((d.f_fs > 0).mean()), 2),
            dqc_max=r2(np.nanmax(np.abs(d.qc - d.qc_brut))), dfs_max=r1(np.nanmax(np.abs(d.fs - d.fs_brut))))
        vfara = d[(d.z_brut > 0.05)]
        t = dict(
            id=pid, nr=nr, tip="CPT", fisier=T["fisier"], test_nr=meta.get("TestNumber"), job=meta.get("Job Number"),
            con=meta.get("ConeNumber"), operator=meta.get("Operator"), data=T["data"], durata_min=durata,
            adancime=round(float(d.z_brut.max()), 2), adancime_corectata=round(float(d.z.max()), 2), pre_drill=float(meta.get("Pre Drill", 0)),
            incl_max=r2(d.incl.max()), lat=lat, lon=lon, gps_dms=[T["n"], T["e"]], stereo70=s70,
            coord_sursa="GPS teren (eticheta fotografiată la punct)",
            plan=dict(lat=pl[0], lon=pl[1], dist=round(dist_m(lat, lon, pl[0], pl[1]), 1)) if pl else None,
            nota=T.get("nota"), refuz=refuz,
            oprire=(f"Oprit la {d.z_brut.max():.2f} m prin refuz: qc crește la {d.qc_brut.max():.1f} MPa pe ultimii centimetri."
                    if refuz else f"Oprit la {d.z_brut.max():.2f} m, fără refuz (qc la bază {d.qc_brut.iloc[-1]:.2f} MPa)."),
            zero=dict(qc_MPa=zs.get("dupa", {}).get(1, {}).get("val"), fs_MPa=zs.get("dupa", {}).get(2, {}).get("val")),
            viteza=dict(n_afara=int(((vfara.v < 1.5) | (vfara.v > 2.5)).sum()), n=len(vfara)),
            filtru=filt, straturi_sbt=st, benzi_1m=benzi(d),
            # mediile se referă la pământul de deasupra zonei de refuz; qc_max_brut = maximul întregii înregistrări
            sumar=dict(qc_med=r2(dn.qc.mean()), qc_max=r2(dn.qc.max()), qc_max_brut=r2(d.qc_brut.max()), fs_med=r1(dn.fs.mean()),
                       Rf_med=r2(dn.Rf.mean()), Ic_med=r2(dn.Ic.mean()), gamma_med=r1(dn.gamma.mean())),
            refuz_de_la=round(float(d.z.iloc[d.attrs["r0"]]), 2) if d.attrs["r0"] < len(d) else None,
        )
        sumar.append(dict(t))
        tf = dict(t)
        tf.update(z=lst(d.z, r2), qc=lst(d.qc, r2), fs=lst(d.fs, r1), qc_brut=lst(d.qc_brut, r2), fs_brut=lst(d.fs_brut, r1),
                  f_qc=lst(d.f_qc, int), f_fs=lst(d.f_fs, int), Rf=lst(d.Rf, r2), Ic=lst(d.Ic, r3), v=lst(d.v, r2), incl=lst(d.incl, r2))
        full.append(tf)
        exp = d[["z_brut", "z", "qc_brut", "fs_brut", "f_qc", "f_fs", "qc", "fs", "Rf", "Ic", "SBTn", "gamma", "sv0", "v", "incl"]].round(4)
        exp.to_csv(os.path.join(csvdir, f"{pid}_prelucrat.csv"), index=False, sep=";", decimal=",")
        pd.DataFrame(st).to_csv(os.path.join(csvdir, f"{pid}_straturi.csv"), index=False, sep=";", decimal=",")
        if a.png:
            figura(d, st, f"{pid} – Făgărașu Nou – {T['data']} – con {meta.get('ConeNumber')} (fără u2) – brut și filtrat", os.path.join(a.png, f"{pid}_diagrama.png"))
        print(f"{pid}: {t['adancime']} m | refuz={refuz} | filtru qc {filt['qc_F1']}/{filt['qc_F2']}/{filt['qc_F3']} fs {filt['fs_F1']}/{filt['fs_F2']}/{filt['fs_F3']}"
              f" | Δqc max {filt['dqc_max']} Δfs max {filt['dfs_max']} | plan {t['plan']['dist'] if t['plan'] else None} m | straturi {[(s['de_la'], s['pana_la'], s['sbt']) for s in st]}")
    gal, acces = {}, []
    if a.poze:
        for pid, T in TEREN.items():
            gal[pid] = poze(os.path.join(a.poze, T["poze"]), os.path.join(a.out, "photos", pid), pid)
        acces = poze(os.path.join(a.poze, "acces"), os.path.join(a.out, "photos", "acces"), "acces")
    azi = datetime.date.today().isoformat()
    date = sorted(t["data"] for t in sumar)
    meta = dict(
        titlu="Penetrări statice CPT – Făgărașu Nou 2026", amplasament="Făgărașu Nou, jud. Tulcea", generat=azi, nr=len(sumar),
        ml=round(sum(t["adancime"] for t in sumar), 2), perioada=dict(de_la=date[0], pana_la=date[-1]),
        echipament="Penetrometru static Pagani pe șenile; sistem de achiziție Geo-Explorer v2.0; con electric S10-CFI.2030 (10 cm²), fără măsurarea presiunii apei din pori (u₂)",
        ipoteze="qt = qc (fără u₂); fără nivel hidrostatic în adâncimea investigată (ipoteză); γ estimat din CPT (Robertson & Cabal 2010), limitat la 14–21 kN/m³; Ic și SBTn după Robertson (2009), iterativ; adâncimea corectată cu înclinarea.",
        filtru=[
            dict(cod="F1", nume="Valori imposibile fizic", regula="qc ≤ 0 sau fs < 0", actiune="eliminate (fără valoare)"),
            dict(cod="F2", nume="Artefact la adăugarea tijei", regula="oprire (viteză < 1 cm/s): qc la citirea opririi și la cea dinainte; fs de la citirea dinaintea opririi până la 5 cm după ea", actiune="interpolare liniară"),
            dict(cod="F3", nume="Vârfuri izolate (filtru Hampel)", regula="fereastră ±10 cm; abatere > 3 × 1,4826 × MAD față de mediana locală și peste pragul minim (qc 0,30 MPa; fs 15 kPa); numai grupuri de cel mult 3 citiri consecutive (3 cm)", actiune="interpolare liniară"),
        ],
        filtru_nota="Zona de refuz de la bază (de la ultima citire cu qc < 5 MPa până la capăt, la sondajele cu qc > 20 MPa pe ultimele citiri), plus 5 cm deasupra ei, nu se filtrează cu F3; F2 se aplică acolo doar la qc și doar pentru căderile nete. Abaterile de peste 3 cm sunt tratate ca strat subțire real și rămân nemodificate. Datele brute se păstrează alături de cele filtrate.",
        sbt={str(k): v for k, v in SBT.items()}, sbt_culori={str(k): v for k, v in SBT_COL.items()})
    for t in sumar: t["poze"] = gal.get(t["id"], [])
    json.dump(dict(meta=meta, teste=sumar, acces=acces), open(os.path.join(a.out, "data.json"), "w", encoding="utf-8"), ensure_ascii=False, separators=(",", ":"))
    json.dump(dict(meta=meta, teste=full), open(os.path.join(a.out, "cpt.json"), "w", encoding="utf-8"), ensure_ascii=False, separators=(",", ":"))
    print("total", meta["ml"], "m;", meta["perioada"])


if __name__ == "__main__":
    main()
