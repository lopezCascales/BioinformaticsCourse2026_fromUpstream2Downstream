# 00 · Bioinformatics — Basic Tips

*Maria Teresa Lopez Cascales*

---

## 1. Linear algebra is so important

**Matrices are everywhere in Bioinformatics**

| Data type      | Matrix                                   |
|----------------|------------------------------------------|
| RNA-seq        | Gene × sample matrix with read counts    |
| Single-cell    | Gene × cell matrix with read counts      |
| ChIP-seq       | Peak × sample, reads per peak            |
| Drug response  | Drug × sample with IC50 values           |

## 2. Matrices power every workflow

- **PCA**: dimensionality reduction
- **Clustering**: visualization of cell populations
- **Matrix factorization**: applied to scRNA-seq data

> *Figure:* a cloud of points projected by PCA onto fewer dimensions ("PCA dimensionality reduction").

---

## 3. Functional Programming

- **Functions over loops** — take inputs, return outputs
- **Readable code** — be clear, explain your objective
- **Fewer bugs** — simple logic means less to break

## 4. Why it matters in bioinformatics

- Many datasets, many projects
- Faster execution
- Easier maintenance

## 5. Meet `purrr::map()`

The `{purrr}` package replaces loops with functional mapping.

❌ **Instead of this**

```r
results <- list()
for (i in 1:length(samples)) {
  results[[i]] <- analyze_sample(samples[i])
}
```

✅ **Do this**

```r
results <- purrr::map(samples, analyze_sample)
```

**Resources**

- Best tutorial: <https://jennybc.github.io/purrr-tutorial/>
- Official docs: <https://purrr.tidyverse.org>
- `map()` cheatsheet: <https://r4ds.had.co.nz/iteration.html>

## 6. Your Action Item 🚀

> Rewrite one `for` loop with `map()`. It will change how you code in R forever.

*Try it today — share this post with a fellow R coder who needs it!*

---

## 7. Bioinformatics is not a *Push-button* Job

- The reality behind every figure in a paper is far more complex than it looks.

## 8. What we actually do BEFORE every ANALYSIS

1. Understand the biology
2. Assess experimental design
3. QC raw sequencing data
4. Clean messy metadata
5. Only then does analysis begin.
   - Raw data is always messy (*figure: tangled data → sorted → sorted → clean*)

## 9. Data cleaning — Raw Data Is *Always* Messy

| | |
|---|---|
| Adapter contamination | Low-quality reads |
| Batch effects | Incomplete metadata |

QC & preprocessing can take **longer** than the analysis itself.

## 10. Experimental design — Bad Design = Misleading Results

- → Were replicates included?
- → Any confounding variables?
- → Is the dataset properly controlled?

> **Bad input = bad output.**

## 11. The process — Analysis Is *Never* a Straight Line

Iterative cycle:

- **QC** — validate data quality and flag issues
- **Normalization** — standardize formats and scale values
- **Exploratory analysis** — discover patterns and assess assumptions
- **Refine models** — tune models and incorporate insights

We tweak pipelines **constantly** based on feedback.

## 12. Collaboration — The Wet-Lab Feedback Loop Is *Essential*

## 13. Quality vs. speed — High-Quality Data Still Takes Time to Analyze

Generating great sequencing data is hard. Analyzing it takes just as long — if not longer.

> **Digging deep is what leads to real biological insights.**

## 14. Remember This Next Time You See a Figure ⏳

| | |
|---|---|
| **Not push-button automation** | Bioinformatics requires deep expertise at every step. |
| **QC & design are critical** | Garbage in, garbage out — always. |
| **Iterative, not one-and-done** | Pipelines are refined continuously. |
| **Collaboration is key** | Wet-lab partnerships sharpen every model. |

*Share this with someone who thinks it's just pressing a button.* 🔁

## 15. "Just do a quick analysis."

If you're a bioinformatician, you've heard this before. Here's the truth:

> **There's no such thing as a quick analysis.**
> - → Quality Control
> - → Data Cleaning
> - → Understanding the Data
>
> Even the prep work takes serious time.

## 16. New datasets come with surprises

- Scripts break
- Assumptions fail
- Metadata is messy

Even familiar analyses hit unexpected walls with new data.

## 17. A "promising" new tool. The install alone took hours.

Motif clustering. Brand new tool. Looked great on paper.

> Reality: hours lost before a single line of analysis ran.

## 18. Cryptic errors. Unhelpful docs. Deep in GitHub issues.

| | |
|---|---|
| **Fixed paths** | Checked inputs. Still broken. |
| **Docs failed** | No clear answers anywhere. |
| **GitHub rabbit hole** | Debugging in the dark. |

## 19. Death by a thousand edits

> "Can you just tweak the figure color?" "Change the cutoff?"

Small requests eat time and focus. They add up fast.

## 20. AI might help — but it's not a silver bullet

| ✅ Helps with | ❌ Still struggles |
|---|---|
| Code generation, plots, formatting | Setup errors, nuanced bugs |

Use AI where helpful — but always double-check its work.

## 21. Wet lab work is HARD. Much respect.

Generating high-quality data is not easy. This isn't a rant — it's recognition.

> **Both sides of the bench deserve deep respect.**

## 22. Deep, reproducible analysis takes time. Full stop.

> There is no "quick" version of doing it well.

*Figure: quadrant of Planning (x) vs Rigor (y)*

| | Low planning | High planning |
|---|---|---|
| **High rigor** | Quick fix — rushed, brittle result | Quality analysis — planned, validated |
| **Low rigor** | Reproducible process — documented, repeatable | Ad-hoc triage — temporary, unreproducible |

*(Labels transcribed as they appear on the slide.)*

## 23. Key Takeaways

1. **Expect the unexpected** — new datasets and tools always surprise.
2. **Small tasks add up** — every "quick" edit costs real focus.
3. **Good analysis takes time** — respect both data generation and analysis.

---

## Notas de estudio

- El paquete se llama **`purrr`**. Variantes útiles: `map()` devuelve lista, `map_dbl()` / `map_chr()` / `map_dfr()` devuelven vector o data frame del tipo indicado.
- En Python el equivalente idiomático es una *list comprehension* (`[f(x) for x in xs]`), `map(f, xs)` o, con pandas, `df.apply(f)`.
- En la diapositiva 22 las etiquetas del cuadrante no encajan del todo con los ejes (p. ej. "Reproducible process" aparece en *low rigor*). Si es tu material, merece revisar la colocación.
- Ejercicios asociados: `ejercicios/00_intro/`.
