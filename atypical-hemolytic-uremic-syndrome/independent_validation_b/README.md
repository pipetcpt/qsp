# aHUS — independent second validation (B)

On 2026-12-12 the aHUS model was validated **twice, independently**: two Claude
Code sessions, both running `claude-opus-5-5`, picked up the same model in the
alphabetical queue without knowing about each other, each diagnosed v1 and each
rebuilt it from scratch.

The rebuild in the parent directory is **validation A**, which was pushed first
and is the model of record. Everything in this directory is **validation B**,
kept intact because two independent rebuilds that agree are stronger evidence
than either alone — and where they disagree, that disagreement is itself a
finding.

Read [`ahus_validation_report.md`](ahus_validation_report.md) for B's full
report. B's files are self-contained: its Shiny app sources the model file next
to it, so

```bash
cd independent_validation_b
Rscript ahus_mrgsolve_model.R
R -e 'shiny::runApp("ahus_shiny_app.R", port=8080)'
```

runs B rather than A. (The 150 dpi PNG of B's map is not kept here to save
space; the SVG is.)

## Where the two agree

Both sessions reached these conclusions separately, from the same v1 source:

| Finding | A | B |
|---|---|---|
| v1 could not be loaded: malformed `@annotated` `$PARAM` block, every compartment repeated in `$CAPTURE` | yes | yes |
| Every scenario crashed on its dosing records | yes | yes |
| No steady state anywhere — platelets reached 4,635 ×10⁹/L, haemoglobin 76 g/dL and GFR returned to 90 mL/min in the **untreated** arm | yes | yes (identical numbers) |
| All four drugs shared one compartment and acted through constants chosen by a scenario integer, with no dose and no concentration | yes | yes |
| The reference list was unusable | yes | yes |
| Rebuild in days, ~25 ODE states | 24 | 26 |
| Incomplete penetrance must be a property of the equations — a sublytic MAC threshold that a trigger lowers, so a carrier stays well until something tips them | yes | yes |
| Ravulizumab needs its own disposition, not just a different schedule | yes | yes |
| Complete C5 blockade appears around a free-antibody concentration of 50 mg/L | yes | yes |
| The renal trial endpoints (dialysis discontinuation, creatinine improvement) and the penalty for treating late are reproducible | yes | yes |

The convergence on the **threshold structure** is the most interesting of these.
Neither session was told that the model needed to be bistable; both concluded
independently that a model which cannot represent a well carrier cannot
represent aHUS, and both implemented it as a steep sublytic-MAC threshold
modulated by the trigger. A reached it as an eigenvalue condition on the
regulator defect; B used two nested Hill thresholds (MAC → injury, injury →
thrombosis).

## Where the two disagree

| Question | A | B |
|---|---|---|
| Anti-C5 binding stoichiometry | 1:1, flagged as an assumption; the 50 mg/L blockade threshold then **follows** from molar stoichiometry against 395 nM C5 | bivalent, 2 C5 per antibody, because 1:1 made the maintenance dose smaller than the implied C5 synthesis rate |
| Ravulizumab's long interval | slower clearance | slower clearance **plus** pH-dependent C5 release with FcRn recycling (`FREC = 0.75`) |
| Eculizumab elimination | parallel linear and Michaelis-Menten | linear plus explicit target-mediated disposition |
| Renal module | three components (fast, slow, irreversible) | acute injury plus scarring driven by the fraction of surviving nephrons still injured |
| Checks | 76/78 | 40/45 |

Both reproduce the observed eculizumab and ravulizumab troughs, so **the trough
data do not discriminate between 1:1 and bivalent binding**. That is worth
recording: the stoichiometry is not identifiable from the exposure data these
models are calibrated against, and A's derivation of the 50 mg/L threshold from
molar stoichiometry depends on the 1:1 assumption it flags.

## Where both rebuilds miss the same thing

Both over-predict haematological normalisation — A misses 2-year haematological
normalisation, B normalises platelets and LDH in 88–95 % of surviving virtual
patients against the trials' 64–84 %. Two independent implementations failing
the same way suggests this is not an implementation artefact but a limit of the
modelling frame: a model in which every patient's disease is complement-mediated
and nothing else has no way to produce the real non-responders, who have sepsis,
transplants, malignant hypertension, DGKE disease or a different diagnosis
altogether.

## One finding about the repository's own tooling

`scripts/validate_refs.py` infers the title as the second full-stop-delimited
chunk of each entry, which assumes the layout `Authors. Title. Journal.`
v1's list used `**Authors.** (Year). Title. *Journal*,` — so the script read
`(Year)` as the title and reported **0/55** correct. An independent check that
compared each PMID's real PubMed title with the cited title found that **14 of
the 55 were in fact correct** and 41 were wrong (one entry cited a paper with no
PMID that does not appear in PubMed at all).

So v1's references were badly broken, but not quite as uniformly broken as the
tool reported, and a validation that quotes the tool's count without checking
the parse will overstate the damage. B's list is written in the
`Authors. Title. Journal. Year;volume:pages` layout the script expects and
verifies 49/49.
