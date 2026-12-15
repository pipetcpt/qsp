# Validation report — *Clostridioides difficile* infection (CDI) QSP model

**Date (UTC):** 2026-12-15
**Validated by:** Claude Code · `claude-opus-5-5` (Claude Opus 5.5)
**Position in queue:** alphabetical #104 of 416 (`clostridioides-difficile-infection/`)
**Verdict:** **PARTIAL → PASS** (model repaired in place; 82/82 checks pass; 4 misses recorded)

---

## 1. What was checked

| Area | Method | Result |
|---|---|---|
| References | `python3 scripts/validate_refs.py` — every PMID fetched from PubMed E-utilities, title compared with the citation | **129/129 verified, 0 wrong, 0 fabricated** — no change needed |
| ODEs | units, fixed point, mass balance, parameter traceability | one structural defect found and fixed (§3.4); baseline is an exact fixed point |
| Code | `Rscript cdi_mrgsolve_model.R` end to end, R 4.3.3 / mrgsolve 2.0.1 | compiles and runs; 61 compartments, 241 parameters |
| Calibration | compared against the trials the model names as anchors | three quantitative failures found and fixed (§3.1–3.3) |
| Shiny | all 19 outputs in `shiny::testServer` across 12 input configurations, then launched and viewed in headless Chromium | one display defect found and fixed (§3.5) |
| Map | direction and inhibition semantics, consistency with the ODEs | 242 nodes, 20 clusters, 88 inhibition edges, all correctly `arrowhead = tee`; one missing edge added and the map re-rendered |
| New | `cdi_validation.R` — 82 automated checks in four groups | **82/82 pass** |

The model was **not rebuilt**. Its structure — a six-guild ecological layer, a
bile-acid germination switch, a spore reservoir, PaLoc-regulated toxin output
and a barrier/immunity layer — survived scrutiny and is a good account of the
disease. What failed was quantitative: the drug PD was set so that no drug
could actually clear the organism.

---

## 2. What was already right

- **The healthy baseline is a genuine fixed point, not an assumed one.**
  `$MAIN` solves the colonic steady state algebraically from the parameters,
  including the closed-form root of the Michaelis–Menten balance for cholate
  and chenodeoxycholate. Maximum drift over 90 drug-free days is
  **< 1 × 10⁻⁴ %** in all 17 state variables checked.
- **References are clean.** 129/129 PMIDs resolve and match their cited
  titles. This is the first model in this validation series to need no
  reference work at all.
- **Bile-acid mass balance closes** at the fixed point to < 10⁻⁶ µM/d, and
  oral vancomycin mass balance (eliminated / given) is 0.993.
- **The mechanistic argument is sound and is carried in the equations, not
  in the comments:** `KILLCD` (how fast the organism dies) and the
  guild-specific kill rates are genuinely separate quantities, and the
  narrow-versus-broad-spectrum result falls out of the re-seeding term
  rather than being asserted.
- **Nutrient competition correctly excludes Bacteroidetes** — they *liberate*
  sialic acid rather than consume it (Ng 2013), which is exactly why
  Bacteroides-sparing vancomycin still leaves the niche open.

---

## 3. Defects found and fixed

### 3.1 No antibacterial could clear *C. difficile* (critical)

`MUCDMAX` (maximum growth, 14/d) was set equal to `EMAXV` (vancomycin maximal
kill, 14/d), and the mucosa-adherent population had a growth advantage
(`FMUCADV` 1.6) while receiving only 65 % of the kill (`FMUCPEN`). On an
emptied niche the mucosal population therefore grew at ≈ 15.6/d against a kill
of ≈ 9.5/d — **net positive growth while sitting in 930 µg/g of faecal
vancomycin**, roughly 1000× the MIC.

The consequences propagated through every clinical read-out:

| | v1 | repaired | reality |
|---|---|---|---|
| luminal *C. difficile* on day 18 of vancomycin | 10^5.7 CFU/g | 10^2.8 CFU/g | stool cultures go negative |
| mucosa-adherent *C. difficile* on day 18 | 10^6.6 CFU/g | 10^1.1 CFU/g | — |
| unformed stools/day on day 18 (still on drug) | 2.9 | 0.81 | resolved |
| day of relapse | 19 (**1 day after the last dose**) | 25 (6 days after) | median 1–3 weeks after |
| peak stools over 90 days, vancomycin | **8.7** | 4.1 | — |
| peak stools over 90 days, **untreated** | 7.9 | 7.9 | — |
| days meeting IDSA severity, vancomycin | **7** | 0 | — |
| days meeting IDSA severity, untreated | 3 | 3 | — |

The last four rows are the diagnostic: **v1 said that treating CDI with
vancomycin produced a worse 90-day course than not treating it at all.** The
relapse was not an ecological relapse at all — it was a treatment failure
being mislabelled as one, because the drug never cleared the organism in the
first place.

**Fix.** The maximal kill rates were raised so that at full target engagement
kill exceeds the maximum attainable growth rate, and mucosal penetration was
raised, because the drug-proof refuge in CDI is the *spore*, not the adherent
vegetative cell:

| | v1 | repaired |
|---|---|---|
| `EMAXV` vancomycin | 14.0 | 30.0 /d |
| `EMAXF` fidaxomicin | 13.0 | 28.0 /d |
| `EMAXM` metronidazole | 12.0 | 22.0 /d |
| `EMAXD` ridinilazole | 13.0 | 28.0 /d |
| `EMAXR` rifaximin | 6.0 | 12.0 /d |
| `FMUCPEN` | 0.65 | 0.85 |

These are **assumptions, not measurements**, and are labelled as such: they
are not read off a time-kill curve but constrained by the requirement that a
drug at 1000× its MIC must sterilise the lumen, which is what is observed.

After the fix the recurrence loop runs the way the model's own documentation
says it should: the drug clears the organism, the spore reservoir survives it
(10^5.4 CFU/g at the end of a vancomycin course), and whether relapse follows
depends on whether the bai⁺ guild came back first. Falsifier D confirms this —
deleting the spore reservoir, or deleting the microbiome collateral damage,
each abolishes the relapse on its own.

### 3.2 Fidaxomicin and OP-1118 faecal concentrations ~2× too low

Faecal fidaxomicin came out at 630 µg/g and OP-1118 at 288 µg/g against
Sears 2012 CID (1433 and 1042 µg/g). Three elimination constants were
recalibrated to those measurements: `KEXF` 2.00 → 0.70, `KMETF` 1.00 → 0.70,
`KEXOP` 1.80 → 0.87. Model now gives **1358 and 853 µg/g**.

### 3.3 Metronidazole's microbiome damage was routed only through the lumen

v1 made every metronidazole effect — on *C. difficile* and on the commensal
guilds alike — proportional to its *faecal* concentration, which the model
(correctly) keeps low because metronidazole reaches the lumen mainly by
secretion across inflamed mucosa. The result was that metronidazole came out
as the most microbiome-sparing of the three established drugs, with an RRI of
0.14 against vancomycin's 0.31 — i.e. **the model predicted that
metronidazole has the lowest recurrence rate of the standard agents**, where
the pooled trials (Johnson 2014) put it level with or slightly above
vancomycin.

**Fix.** Metronidazole is a *systemic* anaerobicide: absorbed drug reaches the
mucosa-associated and biliary-recycled anaerobes whether or not it reaches the
lumen. A plasma-driven term was added for the guild kill only —

```c
#define FMS  (CMTZS / (EC50MS + CMTZS))          // CMTZS = MTZ_C / VMTZ
#define FMG  (1.0 - (1.0 - FM)*(1.0 - FMS))      // independent action
```

— with `EC50MS` = 8 mg/L, and the four `KM_*` guild terms switched from `FM`
to `FMG`. The *C. difficile* kill still runs on luminal drug alone. This
asymmetry is the mechanistic statement of metronidazole's clinical problem:
**it damages the ecology from the blood and attacks the organism only from the
lumen.** Metronidazole's RRI is now 0.356, just above vancomycin's 0.313, and
the anchor ordering is correct.

### 3.4 `GERMR / KGERM` — division by a parameter (structural)

The mucosal spore reservoir re-germinated at `KGERMB * GERMR / KGERM`, which
is `0/0` when `KGERM = 0` and silently poisons any sensitivity analysis on
`KGERM`. The germination *signal* (dimensionless, 0–1) is now a quantity of
its own and the rate is derived from it:

```c
double GERMSIG = pos(BA_TCA) / (KTCA*(1 + CDCA/KICDCA + UDCA/KIUDCA) + BA_TCA)
                 / (1 + SBA2/KI2GERM);
double GERMR   = KGERM * GERMSIG;
```

The reservoir now re-germinates on `KGERMB * GERMSIG`. Falsifier
"`KGERM = 0` → no infection" returned `NaN` before this fix and returns 0 after.

### 3.5 Shiny: `≥` rendered as `<U+2265>`

`output$course_txt` embedded a literal `≥` in a `renderText()` string. Under a
non-UTF-8 locale (the container runs `LC_CTYPE=C`) R escapes the multibyte
character, so the summary line under tab 1 read "Days with `<U+2265>`3 unformed
stools". An escape in the source does not help — the escaping happens on the
way out through `renderText`, not at parse time — so the plain-text field now
uses ASCII `>=`. The same symbol inside HTML and plot labels is unaffected and
was left alone.

### 3.6 Map: missing edge

The map drew metronidazole's collateral damage only from `DR_MTZ_COL`. With
§3.3 the systemic compartment also drives it, so
`DR_MTZ_SYS -> DR_COLLAT [label = "systemic anaerobicide"]` was added and the
map re-rendered to SVG and 150 dpi PNG. Everything else in the map was
checked and is consistent: 242 nodes, 20 clusters, and all 88 inhibition
edges use `arrowhead = tee` against red for inhibition / green for a
protective block.

---

## 4. Calibration after repair

| Quantity | Model | Observed | Source |
|---|---|---|---|
| Faecal vancomycin, 125 mg qid | 1041 µg/g | ~1000+ | Gonzales 2010 |
| Faecal fidaxomicin, 200 mg bid | 1358 µg/g | 1433 | Sears 2012 |
| Faecal OP-1118 | 853 µg/g | 1042 | Sears 2012 |
| Faecal metronidazole, watery stool | 11.0 µg/g | 9.3 | Bolton 1986 |
| Faecal metronidazole, formed stool | < 0.01 µg/g | 1.2 | Bolton 1986 |
| Plasma metronidazole | 14.3 mg/L | Cmax 12–20 | — |
| Faecal ridinilazole | 902 µg/g | ~1000 | Vickers 2015 |
| Plasma bezlotoxumab Cmax | 227 mg/L | ~185 | label / Yee 2019 |
| Bezlotoxumab t½ | 15.7 d | 19 d | label |
| Time to resolution, vancomycin | 3 d | median 3 d | Louie 2011 |
| Time to resolution, fidaxomicin | 3 d | median 3 d | Louie 2011 |

Recurrence mapping, refitted at run time to the six phase-3 anchors:

```
logit(p) = −2.278 + 2.792 × RRI        (n = 6, R² = 0.605)
```

| Arm | RRI | observed | predicted |
|---|---|---|---|
| metronidazole | 0.356 | 23.0 % | 21.7 % |
| vancomycin | 0.313 | 25.3 % | 19.7 % |
| fidaxomicin | 0.259 | 15.4 % | 17.4 % |
| vancomycin + bezlotoxumab | 0.264 | 16.5 % | 17.7 % |
| vancomycin → FMT | 0.150 | 9.0 % | 13.5 % |
| vancomycin → SER-109 | 0.000 | 12.0 % | 9.3 % |

Every anchor lands within 7 percentage points of its trial, and the ordering
is correct apart from the FMT/SER-109 pair (§5.1).

---

## 5. Misses recorded, not tuned away

### 5.1 The FMT and SER-109 anchors are inverted in the data itself

van Nood 2013 reports 9 % recurrence after FMT and Feuerstadt 2022 reports
12 % after SER-109, but SER-109 restores the bai⁺ guild more completely in the
model (99.7 % of normal at the end of therapy, against 21.2 % for FMT, because
the modelled FMT is a single infusion and SER-109 is dosed over three days).
No monotone mapping from RRI can reproduce both. This caps R² at about 0.61
and it is a property of the anchors, not of the model: the two trials enrolled
different populations (both recurrent-CDI, with different baseline risk from
the first-episode arms). **Not fitted around.**

### 5.2 Bezlotoxumab's benefit is under-predicted

MODIFY I/II found 26.6 % → 16.5 % (10.1 points absolute). The model gives
19.7 % → 17.7 % (2.0 points). The reason is visible in the structure:
bezlotoxumab reaches the lumen by transudation across a *leaky* mucosa, so by
the time the recurrence index is read — three days after the end of therapy,
with the mucosa healed — there is very little luminal antibody left to count,
even though plasma levels are still high. Scoring the index against the
circulating pool instead was tried and over-corrected (predicted 12.6 % against
an observed 16.5 %, and R² fell to 0.48), so the luminal form was kept and the
shortfall is recorded here instead.

### 5.3 Vancomycin taper/pulse is over-predicted

S16 ends with a spore reservoir of 10^0.3 CFU/g and an RRI of ~10⁻⁵, i.e. the
model says a 9-week taper very nearly sterilises the reservoir and essentially
never relapses. Real sustained cure after taper/pulse is around 61 %. The
model has no mechanism for the between-pulse germination that the taper is
actually exploiting, and the long low-dose tail reads to it as pure
suppression with time for the guild to re-seed. This limitation was already
declared in the directory README and the validation confirms it is real.

### 5.4 There is no treatment-failure arm

Metronidazole cures every deterministic run in 4 days; the trials give it a
72.7 % cure rate against vancomycin's 81.1 % (Johnson 2014). A deterministic
single-patient model either cures or does not, and the model's cure/no-cure
boundary is not calibrated — only its *recurrence* axis is, through the RRI
mapping. Initial cure rate is therefore outside what this model can claim.

---

## 6. The check suite

`cdi_validation.R` writes `cdi_validation_output.txt` and
`cdi_validation_results.csv`. **82 / 82 pass.**

| Group | n | pass | What it is |
|---|---|---|---|
| A structural | 26 | 26 | fixed point, drift, mass balance, non-negativity, solver convergence at 10× tighter tolerance |
| B calibration | 22 | 22 | the PK and trial targets the parameters were set against |
| C held out | 25 | 25 | behaviour nobody tuned — guild collapse and recovery, bile-acid dynamics, Enterobacteriaceae bloom, relapse timing, severity markers, toxin lagging the bacterial peak |
| D falsifiers | 9 | 9 | break a mechanism and confirm the model notices |

The falsifiers are the load-bearing ones. Each of these abolishes the
relapse **on its own**, which is what makes the recurrence loop a mechanism
rather than a narrative:

- removing the spore reservoir (`FSPORB = 0`, `KCLRB = 50`)
- removing the microbiome collateral damage (`KV_* = 0`)

and separately: no taurocholate germination signal → no infection at all; an
intact microbiota resists the same spore inoculum; a non-toxigenic strain
colonises to 10^7.4 CFU/g without causing CDI; the VRE flag abolishes
vancomycin's *Enterococcus* kill (132× higher on-therapy abundance); and
doubling the vancomycin dose does **not** improve the recurrence index, which
is the model reproducing Fekety 1989 without having been asked to.

---

## 7. Files changed

| File | Change |
|---|---|
| `cdi_mrgsolve_model.R` | §3.1 kill rates and mucosal penetration; §3.2 fidaxomicin/OP-1118 PK; §3.3 systemic metronidazole guild term (`EC50MS`, `FMS`, `FMG`); §3.4 `GERMSIG` refactor |
| `cdi_shiny_app.R` | §3.5 `≥` escape in `course_txt` |
| `cdi_qsp_model.dot` / `.svg` / `.png` | §3.6 systemic-metronidazole edge; re-rendered |
| `cdi_references.md` | unchanged — 129/129 already verified |
| `README.md` | PK, acute-phase, end-of-therapy-ecology and recurrence-mapping tables updated to the repaired numbers |
| `cdi_validation.R` | new — 82-check suite |
| `cdi_validation_output.txt`, `cdi_validation_results.csv`, `cdi_model_output.txt` | new — recorded output |

## 8. How to reproduce

```bash
Rscript cdi_mrgsolve_model.R     # 18 scenarios + report
Rscript cdi_validation.R         # 82 checks -> csv + stdout
R -e 'shiny::runApp("cdi_shiny_app.R")'
dot -Tsvg cdi_qsp_model.dot -o cdi_qsp_model.svg
dot -Tpng -Gdpi=150 cdi_qsp_model.dot -o cdi_qsp_model.png
python3 scripts/validate_refs.py clostridioides-difficile-infection/cdi_references.md
```

Environment used: R 4.3.3, mrgsolve 2.0.1, shiny, dplyr, tidyr, ggplot2,
Graphviz `dot` 2.42.2, headless Chromium via Playwright.
