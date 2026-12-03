# Penetrări statice CPT – Făgărașu Nou 2026 (jud. Tulcea)

Aplicație web statică (fără backend) pentru raportarea penetrărilor statice CPT executate de **BBCGEOTECHNIC** pentru
**GEO-TECH SRL Gheorgheni** la Făgărașu Nou, între 27.11.2026 și 30.11.2026: 5 teste (CPT-2, CPT-7, CPT-12, CPT-14, CPT-16),
58,09 m în total, con electric S10-CFI.2030 fără u<sub>2</sub>, achiziție Geo-Explorer v2.0, operator ing. Oana Boți.

- **Sinteză** – hartă (GPS teren + plan KMZ), fișe CPT, stratificația pe scurt, documente, observații, ipoteze.
- **Stratificație** – straturile geotehnice interpretate (cele din CPeT-IT), secțiunea geotehnică CPT-2 → 7 → 12 → 14 → 16 cu
  cote EU-DEM și q<sub>c</sub> lângă fiecare coloană, statistici pe strat și pe CPT, consistența după diagrama Begemann rev. 2,
  comparația cu Dăeni (loess în CPT, foraje oprite în șist verde, hartă).
- **CPT** – pentru fiecare test: q<sub>c</sub> și f<sub>s</sub> brute și filtrate, R<sub>f</sub>, I<sub>c</sub>, SBTn (Robertson 2009),
  coloana stratului geotehnic, medii pe benzi de 1 m, deriva de zero, poziția GPS, fotografiile de teren.
- **Filtrare**, **Foto**, **Tabel** (centralizator + CSV + documente).

## Structura

```
index.html                aplicația (HTML + CSS + JS, un singur fișier)
data.json                 sumar pe test, poziții, straturi SBTn, benzi, poze (generat de build.py)
cpt.json                  seriile complete, pas 1 cm: brut, cod filtru, filtrat, Rf, Ic (generat, încărcat la cerere)
strat.json                stratificația interpretată, secțiunea, comparația cu Dăeni (generat de build_strat.py)
csv/                      <ID>_prelucrat.csv, <ID>_straturi.csv (separator „;”, virgulă zecimală)
photos/<ID>/, photos/acces/   poze de teren (NN.jpg + t_NN.jpg)
assets/logo_bbcgeotechnic.png
docs/                     raportul CPeT-IT (PDF, tipărit prin Print → Microsoft Print to PDF) și Excelul cu datele brute și filtrate
scripts/build.py          parser Geo-Explorer + filtrare + Ic/SBT + generatorul data.json / cpt.json / csv / poze
scripts/build_strat.py    straturi geotehnice (LAYERS = cele din CPeT-IT), statistici, Begemann rev. 2, cote EU-DEM, secțiune, Dăeni
scripts/cote_eudem.json   cotele EU-DEM 25 m (OpenTopoData) memorate
scripts/dxf_data_rev2.json geometria diagramei Begemann rev. 2 (copie din app CPT/05_Diagrama validata/rev 2)
scripts/daeni_ref.json    extras din github.com/geotechnicsinfo/rport-daeni-boti (foraje, șist verde, statistica loessului în CPT)
```

## Surse de date (Google Drive office.geotehnica, `Work\2026\Geo Tech\Fagarasu nou 2026`)

- CPT: `raw data\81-02.csv`, `81-07.csv`, `81-12.csv`, `81-14.csv` (nr. test „14b”), `81-16.csv` (export Geo-Explorer 2.0, pas 1 cm).
- Plan: `Kmz\FĂGĂRAȘU NOU - 2026- CPT.kmz`.
- Poze: `poze\cpt2` … `cpt16`, `acces` (WhatsApp). Poziția GPS și data fiecărui test sunt citite de pe eticheta fotografiată la punct.
- CPeT-IT: `CPeT-IT\Fagarasu Nou 2026 - CPT.cpt` (fișierele de import în `CPeT-IT\input\`, antet BBCGEOTECHNIC).
- Excel: `prelucrare date\Fagarasu Nou 2026 - CPT date brute si filtrate.xlsx` (generat de `prelucrare date\excel_cpt.py`).

## Regenerarea datelor

```bash
cd raportare/html/raport-fagarasu-nou
python3 scripts/build.py --raw "../../../raw data" --kmz "../../../Kmz/FĂGĂRAȘU NOU - 2026- CPT.kmz" --poze "../../../poze" --out .
python3 scripts/build_strat.py            # adaugă --offline ca să folosească doar cotele memorate
```

Necesită `numpy`, `pandas` (+ `Pillow` pentru poze, `pyproj` pentru Stereo 70, `matplotlib` doar cu `--png <folder>`).

## Filtrarea valorilor aberante

Datele brute se păstrează neschimbate (coloanele `qc_brut`, `fs_brut`); `f_qc` / `f_fs` dau codul filtrului pe fiecare citire.

- **F1** – valori imposibile fizic (q<sub>c</sub> ≤ 0, f<sub>s</sub> < 0): eliminate.
- **F2** – artefact la adăugarea tijei (oprire, viteză < 1 cm/s): interpolare liniară.
- **F3** – vârfuri izolate (Hampel, fereastră ±10 cm, 3 × 1,4826 × MAD, prag minim 0,30 MPa / 15 kPa, cel mult 3 citiri
  consecutive): interpolare liniară. Abaterile mai lungi sunt tratate ca strat subțire real.
- Zona de refuz de la bază (CPT-12, CPT-14, CPT-16) nu se filtrează cu F3 și apare ca strat separat.

## Observații

- Ceasul aparatului nu era reglat (fișierele au data 27-09-2026); datele de execuție sunt cele de pe etichete.
- Refuz pe șist verde alterat: CPT-14 de la 6,50 m, CPT-16 de la 9,37 m, CPT-12 de la 12,36 m. CPT-2 și CPT-7 oprite la 14,6 m fără refuz.
- Consistența straturilor este estimată din CPT (Begemann rev. 2); pe amplasament nu există foraje sau laborator.
- Cotele sunt din EU-DEM 25 m (±2–3 m), nu din nivelment. Nivelul apei subterane nu a fost măsurat.

## Rulare locală / publicare

`python3 -m http.server` în folderul aplicației, apoi `http://localhost:8000`. Publicarea se face pe GitHub Pages
la fiecare push pe `main` (`.github/workflows/pages.yml`).
