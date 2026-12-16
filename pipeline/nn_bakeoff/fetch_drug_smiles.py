"""Fetch & locally cache canonical SMILES for BeatAML2 + FIMM AML inhibitors via PubChem REST API."""
from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request

# Curated fallback synonyms / canonical names for BeatAML drug strings with parenthetical codes
NAME_CLEAN = {
    "Quizartinib (AC220)": "Quizartinib",
    "Selumetinib (AZD6244)": "Selumetinib",
    "Vemurafenib (PLX-4720)": "Vemurafenib",
    "Alisertib (MLN8237)": "Alisertib",
    "Palbociclib": "Palbociclib",
    "Trametinib (GSK1120212)": "Trametinib",
    "Entospletinib (GS-9973)": "Entospletinib",
    "Panobinostat": "Panobinostat",
    "Venetoclax": "Venetoclax",
    "Gilteritinib": "Gilteritinib",
    "Midostaurin": "Midostaurin",
    "Sorafenib": "Sorafenib",
    "Dasatinib": "Dasatinib",
    "Imatinib": "Imatinib",
    "Nilotinib": "Nilotinib",
    "Ponatinib": "Ponatinib",
    "Ruxolitinib": "Ruxolitinib",
    "Idelalisib": "Idelalisib",
    "Ibrutinib": "Ibrutinib",
    "Bortezomib": "Bortezomib",
    "Cytarabine": "Cytarabine",
    "Azacitidine": "Azacitidine",
    "Decitabine": "Decitabine",
    "Lenalidomide": "Lenalidomide",
    "Crenolanib": "Crenolanib",
    "Sunitinib": "Sunitinib",
    "Cabozantinib": "Cabozantinib",
    "Foretinib (XL880)": "Foretinib",
    "Tofacitinib (CP-690550)": "Tofacitinib",
    "Barasertib (AZD1152-HQPA)": "Barasertib",
    "Doramapimod (BIRB 796)": "Doramapimod",
    "Volasertib (BI 6727)": "Volasertib",
    "Pevonedistat (MLN4924)": "Pevonedistat",
    "Navitoclax (ABT-263)": "Navitoclax",
    "Birinapant (TL32711)": "Birinapant",
    "Cediranib (AZD2171)": "Cediranib",
    "Linifanib (ABT-869)": "Linifanib",
    "Motesanib (AMG-706)": "Motesanib",
    "Pelitinib (EKB-569)": "Pelitinib",
    "Vatalanib (PTK787)": "Vatalanib",
    "Flavopiridol": "Alvocidib",
    "JNJ-28312141": "JNJ-28312141",
    "RAF265 (CHIR-265)": "RAF265",
    "GDC-0941": "Pictilisib",
    "BEZ235": "Dactolisib",
    "PI-103": "PI-103",
    "INK-128": "Sapanisertib",
    "AZD1480": "AZD1480",
    "TG100-115": "TG100-115",
    "LY-333531": "Ruboxistaurin",
    "NF-kB Activation Inhibitor": "6-Amino-4-(4-phenoxyphenylethylamino)quinazoline",
    "17-AAG (Tanespimycin)": "Tanespimycin",
    "SNS-032 (BMS-387032)": "SNS-032",
    "AT7519": "AT7519",
    "CYT387": "Momelotinib",
    "JQ1": "(+)-JQ1",
    "GSK-1838705A": "GSK1838705A",
    "GW-2580": "GW2580",
    "SGX-523": "SGX523",
    "STO-609": "STO-609",
    "VX-745": "Neflamapimod",
    "PD173955": "PD173955",
    "PP242": "Torkinib",
    "KW-2449": "KW-2449",
    "A-674563": "A-674563",
    "GDC-0879": "GDC-0879",
    "PHA-665752": "PHA-665752",
    "KI20227": "Ki20227",
    "BMS-345541": "BMS-345541",
    "Nutlin 3a": "Nutlin-3a",
    "PRT062607": "PRT062607",
    "Bay 11-7085": "BAY 11-7085",
}


def _query_pubchem(name: str) -> str | None:
    candidates = []
    if name in NAME_CLEAN:
        candidates.append(NAME_CLEAN[name])
    base = re.sub(r"\s*\([^)]*\)", "", name).strip()
    if base and base not in candidates:
        candidates.append(base)
    m = re.search(r"\(([^)]+)\)", name)
    if m and m.group(1).strip() not in candidates:
        candidates.append(m.group(1).strip())
    if name not in candidates:
        candidates.append(name)

    for q in candidates:
        enc = urllib.parse.quote(q)
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{enc}/property/CanonicalSMILES,ConnectivitySMILES/JSON"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "MOSAIC-AML-Bakeoff/1.0"})
            with urllib.request.urlopen(req, timeout=10) as r:
                data = json.loads(r.read().decode("utf-8"))
            props = data.get("PropertyTable", {}).get("Properties", [])
            if props:
                smi = props[0].get("CanonicalSMILES") or props[0].get("ConnectivitySMILES") or props[0].get("SMILES")
                if smi:
                    return str(smi)
        except Exception:
            pass
    return None


def fetch_smiles_map(drug_names: list[str], cache_path: str) -> dict[str, str]:
    cache: dict[str, str | None] = {}
    if os.path.exists(cache_path):
        try:
            cache = json.loads(open(cache_path, encoding="utf-8").read())
        except Exception:
            cache = {}

    changed = False
    for name in drug_names:
        if name in cache and cache[name]:
            continue
        smi = _query_pubchem(name)
        cache[name] = smi
        changed = True
        time.sleep(0.22)  # stay well under PubChem 5 req/sec limit

    if changed:
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        with open(cache_path, "w", encoding="utf-8") as f:
            json.dump(cache, f, indent=2, sort_keys=True)
    return {k: v for k, v in cache.items() if v}
