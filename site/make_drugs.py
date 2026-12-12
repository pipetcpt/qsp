#!/usr/bin/env python3
"""Make site/drugs.json, the drug lexicon of the website.

    python3 site/make_drugs.py

Every single-substance name in the WHO ATC index is looked for in the model code
(the mrgsolve model and the Shiny app of each folder). Names that are found are
written to drugs.json with their ATC codes, together with the hand-written
entries below: synonyms (aspirin, cyclosporine ...), combination products named
by one component, and drugs that are not in the ATC index yet. Names that are
also body substances (insulin, norepinephrine, estradiol ...) count only when a
dose is written within a few words of them (see find_drugs in build.py), and
some (glucose, collagen ...) never count.

The ATC index comes from the WHO Collaborating Centre for Drug Statistics
Methodology, as scraped in https://github.com/fabkury/atcd (non-commercial use).
Only the codes and names of the drugs found are kept in drugs.json.

Run it again after models gain drugs that the site does not show; the build
(site/build.py) reads drugs.json and never needs the ATC table itself.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import re
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ATC_URL = "https://raw.githubusercontent.com/fabkury/atcd/master/WHO%20ATC-DDD%202026-04-25.csv"
ATC_VERSION = "WHO ATC index as of 25 April 2026"
CACHE = HERE.parent / ".site-cache" / "atc-2026-04-25.csv"

# ATC names that are body substances, nutrients or everyday words in these models: never a drug here.
EXCLUDE = {
    "glucose", "collagen", "oxygen", "albumin iodinated (125i) human", "food", "aldosterone", "interferon",
    "fibrinogen (125i)", "thrombin", "glutathione", "electrolytes", "glycine", "ethanol", "amino acids",
    "tryptophan", "calcium phosphate", "nitrogen", "protein c", "erythrocytes", "fructose", "pepsin", "iodine",
    "galactose", "lactic acid", "acetic acid", "animals", "blood plasma", "carbon dioxide", "carbon monoxide",
    "cholinesterase", "dermatan sulfate", "hyaluronic acid", "inositol", "lysine", "phospholipids", "secretin",
    "sorbitol", "trypsin", "urate oxidase", "betacarotene", "2-(4-chlorphenoxy)-ethanol", "isopropanol",
    "estrone", "estriol", "calcifediol", "cholic acid", "lactobacillus", "paraoxon", "fluorescein",
    "sodium chloride", "fibrinogen, human", "human fibrinogen", "insulin (beef)", "insulin (pork)",
    "feather",  # an allergen extract in ATC; in the models, the FEATHER trial of febuxostat
}
# Body substances that are also given as drugs: count only next to a dose word.
CONTEXT = {
    "insulin (human)", "norepinephrine", "epinephrine", "dopamine", "vasopressin (argipressin)", "oxytocin",
    "glucagon", "erythropoietin", "calcitriol", "adenosine", "nitric oxide", "angiotensin ii", "somatostatin",
    "parathyroid hormone", "melatonin", "caffeine", "nicotine", "albumin", "estradiol", "testosterone",
    "progesterone", "glutamine", "retinol (vit a)", "ascorbic acid (vit c)", "riboflavin (vit b2)",
    "pyridoxine (vit b6)", "thiamine (vit b1)", "capsaicin", "collagenase", "hyaluronidase", "dextran",
    "glycerol", "betaine", "salicylic acid", "aminolevulinic acid", "urokinase", "antithrombin iii",
    "von willebrand factor", "coagulation factor viii", "coagulation factor ix", "calcitonin (salmon synthetic)",
    "calcitonin (human synthetic)", "calcitonin (pork natural)", "ascorbic acid", "retinol", "riboflavin",
    "sodium phosphate", "colecalciferol", "phytomenadione", "histamine", "heparin", "prostacyclin",
    "epoprostenol", "alteplase", "acetylcholine", "interferon gamma",
}
# Extra terms for ATC names: synonyms, US names, common abbreviations. A term in CONTEXT_TERMS needs a dose word.
SYNONYMS = {
    "acetylsalicylic acid": ["aspirin", "asa"],
    "paracetamol": ["acetaminophen"],
    "ciclosporin": ["cyclosporine", "cyclosporin"],
    "glibenclamide": ["glyburide"],
    "rifampicin": ["rifampin"],
    "valproic acid": ["valproate", "sodium valproate", "divalproex"],
    "mycophenolic acid": ["mycophenolate", "mycophenolate mofetil", "mmf", "mycophenolate sodium"],
    "hydroxycarbamide": ["hydroxyurea"],
    "ursodeoxycholic acid": ["ursodiol", "udca"],
    "levothyroxine sodium": ["levothyroxine", "l thyroxine"],
    "liothyronine sodium": ["liothyronine"],
    "erythropoietin": ["epoetin", "epoetin alfa", "epoetin beta"],
    "immunoglobulins, normal human, for intravascular adm.": ["ivig", "intravenous immunoglobulin",
                                                              "intravenous immune globulin"],
    "colecalciferol": ["cholecalciferol", "vitamin d3"],
    "phytomenadione": ["vitamin k", "vitamin k1", "phytonadione"],
    "colestyramine": ["cholestyramine"],
    "methylthioninium chloride": ["methylene blue"],
    "norepinephrine": ["noradrenaline"],
    "epinephrine": ["adrenaline"],
    "fluorouracil": ["5 fu", "5 fluorouracil"],
    "mercaptopurine": ["6 mercaptopurine", "6 mp"],
    "tretinoin": ["atra", "all trans retinoic acid"],
    "alendronic acid": ["alendronate"],
    "zoledronic acid": ["zoledronate"],
    "risedronic acid": ["risedronate"],
    "pamidronic acid": ["pamidronate"],
    "ibandronic acid": ["ibandronate"],
    "thiamazole": ["methimazole"],
    "sirolimus": ["rapamycin"],
    "alteplase": ["tpa", "t pa", "rtpa"],
    "benzylpenicillin": ["penicillin g"],
    "coagulation factor viii": ["factor viii", "fviii"],
    "coagulation factor ix": ["factor ix", "fix concentrate"],
    "hydroxychloroquine": ["hcq"],
    "methotrexate": ["mtx"],
    "acetylcysteine": ["n acetylcysteine", "nac"],
    "amfetamine": ["amphetamine"],
    "mesalazine": ["mesalamine", "5 asa"],
    "dabigatran etexilate": ["dabigatran"],
    "patiromer calcium": ["patiromer"],
    "botulinum toxin": ["botox", "onabotulinumtoxina"],
    "octreotide": ["sandostatin"],
    "salbutamol": ["albuterol"],
    "glyceryl trinitrate": ["nitroglycerin"],
    "isoprenaline": ["isoproterenol"],
    "brentuximab vedotin": ["brentuximab"],
    "inotuzumab ozogamicin": ["inotuzumab"],
    "polatuzumab vedotin": ["polatuzumab"],
    "tisotumab vedotin": ["tisotumab"],
    "enfortumab vedotin": ["enfortumab"],
    "dinutuximab beta": ["dinutuximab"],
    "axicabtagene ciloleucel": ["axicabtagene", "axi cel"],
    "onasemnogene abeparvovec": ["onasemnogene"],
    "trastuzumab deruxtecan": ["t dxd"],
    "epoprostenol": ["prostacyclin"],
    "ethinylestradiol": ["ethinyl estradiol", "ethinyl oestradiol"],
}
CONTEXT_TERMS = {"prostacyclin", "vitamin k", "vitamin k1", "vitamin d3", "cholecalciferol", "tpa", "t pa", "fviii",
                 "factor viii", "factor ix", "epoetin", "asa", "nac"}
# Display names, where the ATC name is not the one readers know.
DISPLAY = {
    "acetylsalicylic acid": "Aspirin (acetylsalicylic acid)",
    "paracetamol": "Paracetamol (acetaminophen)",
    "ciclosporin": "Ciclosporin (cyclosporine)",
    "glibenclamide": "Glibenclamide (glyburide)",
    "rifampicin": "Rifampicin (rifampin)",
    "valproic acid": "Valproic acid (valproate)",
    "mycophenolic acid": "Mycophenolate (mycophenolic acid)",
    "hydroxycarbamide": "Hydroxycarbamide (hydroxyurea)",
    "ursodeoxycholic acid": "Ursodeoxycholic acid (ursodiol)",
    "levothyroxine sodium": "Levothyroxine",
    "liothyronine sodium": "Liothyronine",
    "erythropoietin": "Epoetin (erythropoietin)",
    "immunoglobulins, normal human, for intravascular adm.": "Immune globulin, intravenous (IVIG)",
    "colecalciferol": "Colecalciferol (vitamin D3)",
    "phytomenadione": "Phytomenadione (vitamin K1)",
    "colestyramine": "Colestyramine (cholestyramine)",
    "methylthioninium chloride": "Methylene blue (methylthioninium chloride)",
    "tretinoin": "Tretinoin (all-trans retinoic acid)",
    "alendronic acid": "Alendronate (alendronic acid)",
    "risedronic acid": "Risedronate (risedronic acid)",
    "pamidronic acid": "Pamidronate (pamidronic acid)",
    "ibandronic acid": "Ibandronate (ibandronic acid)",
    "thiamazole": "Thiamazole (methimazole)",
    "amfetamine": "Amfetamine (amphetamine)",
    "mesalazine": "Mesalazine (mesalamine)",
    "dabigatran etexilate": "Dabigatran etexilate",
    "patiromer calcium": "Patiromer",
    "insulin (human)": "Insulin (human)",
    "vasopressin (argipressin)": "Vasopressin (argipressin)",
    "calcitonin (salmon synthetic)": "Calcitonin",
    "thiamine (vit b1)": "Thiamine (vitamin B1)",
    "pyridoxine (vit b6)": "Pyridoxine (vitamin B6)",
    "riboflavin (vit b2)": "Riboflavin (vitamin B2)",
    "ascorbic acid (vit c)": "Ascorbic acid (vitamin C)",
    "retinol (vit a)": "Retinol (vitamin A)",
    "dornase alfa (desoxyribonuclease)": "Dornase alfa",
    "coagulation factor viii": "Coagulation factor VIII",
    "coagulation factor ix": "Coagulation factor IX",
    "antithrombin iii": "Antithrombin III",
    "angiotensin ii": "Angiotensin II",
    "benzylpenicillin": "Benzylpenicillin (penicillin G)",
    "salbutamol": "Salbutamol (albuterol)",
    "glyceryl trinitrate": "Glyceryl trinitrate (nitroglycerin)",
    "isoprenaline": "Isoprenaline (isoproterenol)",
    "norepinephrine": "Norepinephrine (noradrenaline)",
    "epinephrine": "Epinephrine (adrenaline)",
    "botulinum toxin": "Botulinum toxin",
}
# Drugs named by one component of an ATC combination, or not in the ATC index at all.
EXTRA = {
    "sacubitril-valsartan": {"name": "Sacubitril/valsartan", "terms": ["sacubitril", "sacubitril valsartan",
                                                                      "entresto"], "atc": ["C09DX04"]},
    "co-trimoxazole": {"name": "Co-trimoxazole (sulfamethoxazole/trimethoprim)",
                       "terms": ["co trimoxazole", "cotrimoxazole", "tmp smx", "smx tmp"], "atc": ["J01EE01"]},
    "elexacaftor": {"name": "Elexacaftor", "terms": ["elexacaftor"], "atc": ["R07AX32"]},
    "tezacaftor": {"name": "Tezacaftor", "terms": ["tezacaftor"], "atc": ["R07AX31", "R07AX32"]},
    "lumacaftor": {"name": "Lumacaftor", "terms": ["lumacaftor"], "atc": ["R07AX30"]},
    "ledipasvir": {"name": "Ledipasvir", "terms": ["ledipasvir"], "atc": ["J05AP51"]},
    "velpatasvir": {"name": "Velpatasvir", "terms": ["velpatasvir"], "atc": ["J05AP55"]},
    "glecaprevir": {"name": "Glecaprevir", "terms": ["glecaprevir"], "atc": ["J05AP57"]},
    "pibrentasvir": {"name": "Pibrentasvir", "terms": ["pibrentasvir"], "atc": ["J05AP57"]},
    "relatlimab": {"name": "Relatlimab", "terms": ["relatlimab"], "atc": ["L01FY02"]},
    "carbidopa": {"name": "Carbidopa", "terms": ["carbidopa"], "atc": ["N04BA02"]},
    "tenofovir": {"name": "Tenofovir", "terms": ["tenofovir"], "atc": ["J05AF07", "J05AF13"]},
    "interferon-alfa": {"name": "Interferon alfa", "terms": ["interferon alfa", "interferon alpha", "ifn alfa"],
                        "atc": ["L03AB04", "L03AB05"]},
    "ferric-carboxymaltose": {"name": "Ferric carboxymaltose", "terms": ["ferric carboxymaltose"], "atc": ["B03AC"]},
    "iron-sucrose": {"name": "Iron sucrose", "terms": ["iron sucrose"], "atc": ["B03AC"]},
    # not in the ATC index (investigational, or approved too recently)
    "neridronate": {"name": "Neridronate", "terms": ["neridronate", "neridronic acid"], "class": "Bisphosphonate"},
    "pegargiminase": {"name": "Pegargiminase", "terms": ["pegargiminase", "adi peg 20"],
                      "class": "Arginine-depleting enzyme"},
    "cotoretigene-toliparvovec": {"name": "Cotoretigene toliparvovec", "terms": ["cotoretigene toliparvovec",
                                                                                 "cotoretigene"],
                                  "class": "AAV gene therapy (RPGR)"},
    "fidrisertib": {"name": "Fidrisertib", "terms": ["fidrisertib"], "class": "ALK2 (ACVR1) kinase inhibitor"},
    "zilurgisertib": {"name": "Zilurgisertib", "terms": ["zilurgisertib"], "class": "ALK2 (ACVR1) kinase inhibitor"},
    "saracatinib": {"name": "Saracatinib", "terms": ["saracatinib"], "class": "Src family kinase inhibitor"},
    "linsitinib": {"name": "Linsitinib", "terms": ["linsitinib"], "class": "IGF-1 receptor kinase inhibitor"},
    "obicetrapib": {"name": "Obicetrapib", "terms": ["obicetrapib"], "class": "CETP inhibitor"},
    "tideglusib": {"name": "Tideglusib", "terms": ["tideglusib"], "class": "GSK-3 inhibitor"},
    "varespladib": {"name": "Varespladib", "terms": ["varespladib"], "class": "Secretory phospholipase A2 inhibitor"},
    "bimagrumab": {"name": "Bimagrumab", "terms": ["bimagrumab"], "class": "Activin type II receptor antibody"},
    "clazakizumab": {"name": "Clazakizumab", "terms": ["clazakizumab"], "class": "IL-6 antibody"},
    "ziltivekimab": {"name": "Ziltivekimab", "terms": ["ziltivekimab"], "class": "IL-6 antibody"},
    "felzartamab": {"name": "Felzartamab", "terms": ["felzartamab"], "class": "CD38 antibody"},
    "fresolimumab": {"name": "Fresolimumab", "terms": ["fresolimumab"], "class": "TGF-β antibody"},
    "garetosmab": {"name": "Garetosmab", "terms": ["garetosmab"], "class": "Activin A antibody"},
    "gosuranemab": {"name": "Gosuranemab", "terms": ["gosuranemab"], "class": "Tau antibody"},
    "tilavonemab": {"name": "Tilavonemab", "terms": ["tilavonemab"], "class": "Tau antibody"},
    "ianalumab": {"name": "Ianalumab", "terms": ["ianalumab"], "class": "BAFF receptor antibody"},
    "latozinemab": {"name": "Latozinemab", "terms": ["latozinemab"], "class": "Sortilin antibody"},
    "ponsegromab": {"name": "Ponsegromab", "terms": ["ponsegromab"], "class": "GDF-15 antibody"},
    "setrusumab": {"name": "Setrusumab", "terms": ["setrusumab"], "class": "Sclerostin antibody"},
    "simtuzumab": {"name": "Simtuzumab", "terms": ["simtuzumab"], "class": "LOXL2 antibody"},
    "atacicept": {"name": "Atacicept", "terms": ["atacicept"], "class": "BAFF/APRIL inhibitor (TACI-Fc fusion protein)"},
    "fazirsiran": {"name": "Fazirsiran", "terms": ["fazirsiran"], "class": "siRNA against alpha-1 antitrypsin"},
    "lademirsen": {"name": "Lademirsen", "terms": ["lademirsen"], "class": "Antisense oligonucleotide against miR-21"},
    "lepodisiran": {"name": "Lepodisiran", "terms": ["lepodisiran"], "class": "siRNA against lipoprotein(a)"},
    "olpasiran": {"name": "Olpasiran", "terms": ["olpasiran"], "class": "siRNA against lipoprotein(a)"},
    "zerlasiran": {"name": "Zerlasiran", "terms": ["zerlasiran"], "class": "siRNA against lipoprotein(a)"},
    "pelacarsen": {"name": "Pelacarsen", "terms": ["pelacarsen"],
                   "class": "Antisense oligonucleotide against lipoprotein(a)"},
    "olezarsen": {"name": "Olezarsen", "terms": ["olezarsen"], "class": "Antisense oligonucleotide against apoC-III"},
    "plozasiran": {"name": "Plozasiran", "terms": ["plozasiran"], "class": "siRNA against apoC-III"},
    "tominersen": {"name": "Tominersen", "terms": ["tominersen"], "class": "Antisense oligonucleotide against huntingtin"},
    "zorevunersen": {"name": "Zorevunersen", "terms": ["zorevunersen"],
                     "class": "Antisense oligonucleotide raising SCN1A (Nav1.1)"},
    "anamorelin": {"name": "Anamorelin", "terms": ["anamorelin"], "class": "Ghrelin receptor agonist"},
    "relamorelin": {"name": "Relamorelin", "terms": ["relamorelin"], "class": "Ghrelin receptor agonist"},
    "livoletide": {"name": "Livoletide", "terms": ["livoletide"], "class": "Unacylated ghrelin analogue"},
    "davunetide": {"name": "Davunetide", "terms": ["davunetide"], "class": "Microtubule-stabilising neuropeptide"},
    "eneboparatide": {"name": "Eneboparatide", "terms": ["eneboparatide"], "class": "PTH1 receptor agonist"},
    "larazotide": {"name": "Larazotide", "terms": ["larazotide"], "class": "Tight-junction regulator"},
    "navepegritide": {"name": "Navepegritide", "terms": ["navepegritide", "transcon cnp"],
                      "class": "C-type natriuretic peptide prodrug"},
    "bardoxolone": {"name": "Bardoxolone methyl", "terms": ["bardoxolone", "bardoxolone methyl"],
                    "class": "Nrf2 activator"},
    "espindolol": {"name": "Espindolol", "terms": ["espindolol"], "class": "Beta-blocker with 5-HT1A partial agonism"},
    "ridinilazole": {"name": "Ridinilazole", "terms": ["ridinilazole"], "class": "Narrow-spectrum antibacterial"},
    "celgosivir": {"name": "Celgosivir", "terms": ["celgosivir"], "class": "Host alpha-glucosidase inhibitor"},
    "cinaciguat": {"name": "Cinaciguat", "terms": ["cinaciguat"], "class": "Soluble guanylate cyclase activator"},
    "sepranolone": {"name": "Sepranolone", "terms": ["sepranolone"], "class": "GABA-A modulating steroid antagonist"},
    "ravuconazole": {"name": "Ravuconazole", "terms": ["ravuconazole"], "class": "Triazole antifungal"},
}
# Phrases that only look like a drug (longest match wins, so these hide the shorter name inside them).
BLOCK = [
    "norepinephrine precursor", "dopamine precursor", "insulin dependent", "insulin independent", "rfix albumin", "fix albumin", "albumin fusion",
    "insulin resistance", "insulin sensitivity", "insulin secretion", "insulin receptor", "insulin like",
    "insulin signaling", "insulin signalling", "insulin action", "insulin deficiency", "insulin level",
    "insulin levels", "insulin production", "insulin clearance", "insulin release", "insulin sensitizer",
    "insulin sensitizers", "insulin secretagogue", "vitamin k antagonist", "vitamin k antagonists",
    "vitamin k dependent", "vitamin k epoxide", "vitamin k cycle", "albumin creatinine", "albumin excretion",
    "serum albumin", "albumin synthesis", "albumin bound", "dopamine receptor", "dopamine agonist",
    "dopamine agonists", "dopamine antagonist", "dopamine transporter", "glucagon like", "calcitonin gene",
    "parathyroid hormone related", "angiotensin ii receptor", "angiotensin ii type", "angiotensin ii receptors",
    "vasopressin receptor", "vasopressin v2", "vasopressin antagonist", "oxytocin receptor", "somatostatin analogue",
    "somatostatin analogues", "somatostatin analog", "somatostatin analogs", "somatostatin receptor",
    "erythropoietin receptor", "melatonin receptor", "adenosine receptor", "adenosine deaminase",
    "nitric oxide synthase", "estradiol receptor", "progesterone receptor", "testosterone receptor",
    "histamine receptor", "heparin induced", "heparan", "epinephrine receptor", "norepinephrine transporter",
    "norepinephrine reuptake", "factor viii inhibitor", "factor viii inhibitors", "factor ix inhibitor",
]


ISOTOPE = re.compile(r"\(\d+m?[a-z]{1,2}\)")  # radiolabelled forms: "sodium iodide (131i)"


def norm(text: str) -> str:
    return " ".join(re.sub(r"[^a-z0-9]+", " ", text.lower()).split())


def sentence(name: str) -> str:
    """ATC levels 1-3 are written in capitals; write them in sentence case, keeping acronyms."""
    if not name.isupper():
        return name
    out = name.capitalize()
    for word in ("ACE", "HIV", "HMG", "II", "III", "VIII", "IX", "DNA", "RNA", "TNF", "CoA", "Parkinson"):
        out = re.sub(rf"\b{word}\b", word, out, flags=re.I)
    return out


def load_atc() -> list[dict]:
    if not CACHE.exists():
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        print(f"downloading {ATC_URL}", file=sys.stderr)
        urllib.request.urlretrieve(ATC_URL, CACHE)
    return list(csv.DictReader(CACHE.open(encoding="utf-8")))


def low_rank(name: str) -> int:
    """Order of preference when two ATC names share a key: the human, unqualified form first."""
    return 0 if "(human)" in name or "(" not in name else 1


def slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")


def main() -> None:
    rows = load_atc()
    names: dict[str, str] = {}
    substances: dict[str, set[str]] = {}
    for r in rows:
        code, name = r["atc_code"], r["atc_name"]
        names.setdefault(code, name)
        if len(code) == 7:
            low = name.lower()
            if " and " in low or "combination" in low or low.startswith(("various", "other")):
                continue
            substances.setdefault(low, set()).add(code)

    drugs: dict[str, dict] = {}
    for low, codes in sorted(substances.items(), key=lambda kv: (low_rank(kv[0]), kv[0])):
        if low in EXCLUDE or ISOTOPE.search(low):
            continue
        terms = {norm(low)}
        base = re.sub(r"\s*\(.*?\)", "", low).strip()
        if base and base != low and not all(c.startswith("J07") for c in codes):  # not "papillomavirus" for a vaccine
            terms.add(norm(base))
        terms |= {norm(t) for t in SYNONYMS.get(low, [])}
        terms = {t for t in terms if len(t) >= 4 or t in {norm(x) for x in SYNONYMS.get(low, [])}}
        if not terms:
            continue
        ctx = set(terms) if low in CONTEXT else {t for t in terms if t in CONTEXT_TERMS}
        name = DISPLAY.get(low) or (low[:1].upper() + low[1:])
        entry = {"name": name, "terms": sorted(terms), "atc": sorted(codes)}
        if ctx:
            entry["context"] = sorted(ctx)
        key = slug(re.sub(r"\s*\(.*?\)", "", DISPLAY.get(low, low)))
        if key in drugs:  # e.g. "riboflavin" and "riboflavin (vit b2)": one drug with both codes
            old = drugs[key]
            old["atc"] = sorted(set(old["atc"]) | codes)
            old["terms"] = sorted(set(old["terms"]) | terms)
            if ctx or "context" in old:
                old["context"] = sorted(set(old.get("context", [])) | ctx | (terms if low in CONTEXT else set()))
            if low in DISPLAY:
                old["name"] = DISPLAY[low]
            continue
        drugs[key] = entry
    for key, e in EXTRA.items():
        e = dict(e)
        e["terms"] = sorted({norm(t) for t in e["terms"]})
        drugs[key] = e

    # keep the drugs that some model names
    spec = importlib.util.spec_from_file_location("build", HERE / "build.py")
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)  # it loads the old drugs.json; swap in the full lexicon
    build.DRUGS_DATA = {"drugs": drugs, "atc": {}, "block": [norm(b) for b in BLOCK]}
    build.DRUGS = drugs
    build.TERM_INDEX, build.TERM_FIRST, build.TERM_LEN = build.drug_terms()
    used: dict[str, int] = {}
    for folder in build.model_folders():
        f = build.find_files(folder)
        for key in build.find_drugs(build.read(f["model"]) + "\n" + build.read(f["shiny"])):
            used[key] = used.get(key, 0) + 1
    kept = {k: drugs[k] for k in sorted(drugs) if k in used}

    atc: dict[str, str] = {}
    for d in kept.values():
        for code in d.get("atc", []):
            for n in (1, 3, 4, 5, 7):
                if len(code) >= n and code[:n] in names:
                    atc[code[:n]] = sentence(names[code[:n]])
    doc = {
        "about": "Drug lexicon of the QSP Disease Model Library website, made by site/make_drugs.py. ATC codes and "
                 f"names: {ATC_VERSION}, WHO Collaborating Centre for Drug Statistics Methodology, Oslo; used for "
                 "non-commercial purposes. Drugs without 'atc' are not in the ATC index; their class is the "
                 "library's own.",
        "atc_version": ATC_VERSION,
        "block": sorted(norm(b) for b in BLOCK),
        "atc": dict(sorted(atc.items())),
        "drugs": kept,
    }
    out = HERE / "drugs.json"
    out.write_text(json.dumps(doc, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"{len(kept)} drugs named in the models ({sum(1 for d in kept.values() if 'atc' not in d)} not in ATC); "
          f"{len(atc)} ATC codes; written to {out.relative_to(HERE.parent)}", file=sys.stderr)


if __name__ == "__main__":
    main()
