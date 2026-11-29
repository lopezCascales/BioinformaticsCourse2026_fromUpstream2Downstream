# 03 · Metadata: Content Information in your Dataset

---

## 1. Metadata: the real bottleneck

The real bottleneck in public bioinformatics data isn't the model → **it's metadata**.

*Figure:* tangled data next to a table with **missing headers** and **different headers**.

> **Data Without Metadata Is Useless.**

## 2. Metadata Gives Your Data Context

| Field | Question it answers |
|---|---|
| **Tissue** | What sample type? |
| **Disease / disease stage** | Where in progression? |
| **Timepoint** | When was it collected? |

> No metadata = no context = no insight.

## 3. Messy Metadata Kills Reproducibility

**Public data is a goldmine — but every study speaks a different language.**

- `"Stage II"` vs `"stage_2"`. `"Female"` vs `"F"` vs missing. Semantic chaos is real.
- Try merging five datasets on tumor stage:
  - The challenge isn't sequencing depth.
  - It's semantic chaos.

## 4. The Future is AI + Human

1. **AI assists** — flags inconsistencies, suggests mappings, spots typos.
2. **Human validates** — domain experts curate and confirm every mapping.

## 5. Two Rules for Your Own Data

1. **Tie metadata to a LIMS from day one.** Laboratory Information Management Systems (LIMS) keep samples traceable.
2. **Involve bioinformaticians in metadata design.** If we can't map sample to annotation, the data stays in limbo.

## 6. The Next Breakthroughs Start With Metadata — Take-home messages

- **Metadata first** — not an afterthought; the key to usability.
- **AI + human** — assist, but always validate.
- **LIMS + curation** — scalable, future-proof research.

---

## 📝 Study notes

- **Controlled vocabularies / ontologies** that solve the "semantic chaos": UBERON (tissues), Cell Ontology (CL), Disease Ontology / MONDO, EFO (experimental factors), NCBI Taxonomy. Map to ontology IDs instead of free text.
- **Standards**: MINSEQE (minimum information for sequencing experiments), the BioSample/GEO *sample attributes*, and the **FAIR** principles (Findable, Accessible, Interoperable, Reusable).
- Rule of thumb: the `sample_id` in the metadata table must match the column names of the count matrix **exactly**; always check before analysing (`stopifnot(all(colnames(counts) == meta$sample_id))`).
- Exercises: `exercises/03_metadata/`.
