---
title: Artemis Spatial Workbench · GBM
emoji: 🧠
colorFrom: red
colorTo: indigo
sdk: static
app_file: index.html
pinned: false
license: cc-by-4.0
---

# Artemis Spatial Workbench · Glioblastoma

**Lasso the region you can see; get the statistics you can publish.** A spatial
omics workbench by [Artemis Biolabs](https://artemislabs.bio), configured for
glioblastoma: 126,738 Xenium cells rendered in WebGL with a *real* statistics
engine running in a browser worker — Wilcoxon + BH differential expression,
exact hypergeometric composition, permutation neighbourhood enrichment, Pearson
co-expression. No install, no server, no upload.

![Distance-to-hypoxia zones across section AT4-FO-2, with UMAP](assets/shots/hero-hypoxia.png)

## What you can do in it

- **Paint the core-to-rim axis** — every cell annotated by distance to the
  nearest hypoxic zone, as a first-class, testable annotation level.
- **Lasso → statistics in under a second** — draw freehand on tissue or UMAP
  (press `L`, add a second region with `B`); the engine tests all 315 genes and
  the cell-type composition on the spot. Core-vs-edge recovers the known
  biology (VEGFA, HILPDA, IGFBP3 up in core; SLC17A7, AQP4 at the edge).
- **Ask in English** — `compare Hypoxic vs Astrocytes` answers with computed
  figures, not prose. An optional Claude mode plans multi-step analyses through
  the same audited tools; the model writes only the wording around engine
  results.

  ![Live volcano computed by the Ask panel](assets/shots/ask-volcano.svg)

- **Drop in your own data** — drag any `.h5ad` onto the window; it parses
  locally with WebAssembly and **never leaves your browser**.
- **Export everything** — every pane and chat figure exports as editable SVG
  with citation and scale bar baked in.

## Run it

Hosted: ask Artemis Biolabs for a link, or serve this repo over any static
HTTP server (`python3 -m http.server`) and open `/?skip` to skip the intro.
Portals like this one are generated per lab from any GEO accession or AnnData
file: `artemis workbench pack GSE… → new → deploy` (verified end-to-end before
anything ships — a bundle that fails verification does not deploy).

**Want one for your dataset?** → [artemislabs.bio](https://artemislabs.bio)

## Datasets

| `?ds=` | dataset | what it is |
|---|---|---|
| `gbm` (default) | **GBM-Space Xenium** — de Jong et al. 2026, BioImage Archive S-BIAD2898, CC BY 4.0 | Focus section AT4-FO-2 (126,738 cells × 315 genes, single-cell resolution) with the authors' 17 predicted cell types, plus an all-sections overview (17 sections, 4.35M cells). The *Compartment* level (malignant-like / immune & vascular / non-malignant) is an **editorial Artemis grouping** of the author labels, and the *Region* (core/edge) and *Distance to hypoxia* levels come from Artemis's GliaBench spatial calls — none of these three are author annotations. |
| `greenwald` | **Greenwald et al. GBM Visium** — Cell 2024, GEO GSE237183, sample MGH258 | 2,397 spots × 2,000 top-detected genes, packed end-to-end from GEO with `pipeline/pack.py from-geo`. GEO ships raw spaceranger output only, so the paint level is **Leiden clusters computed by Artemis, explicitly not author annotation**. |

Every count, citation and label in the UI is derived from the bundle manifests at load
time. The Ask panel's figures and numbers are live computations in the browser; the optional
Claude mode writes only the surrounding wording and acts only through the same audited
tools, sending tool results (gene names, counts) to Anthropic when enabled.

## Data credits

- de Jong et al. (2026). *GBM-Space* Xenium cohort. BioImage Archive S-BIAD2898, CC BY 4.0.
- Greenwald, A. C., et al. (2024). Integrative spatial analysis reveals a multi-layered organization of glioblastoma. *Cell*. GEO GSE237183.

Built by Artemis Biolabs · public data only.

### Added analysis levels (all Artemis-computed, never author annotation)

- **BANKSY spatial domains** on the four de Jong sections — neighbourhood-aware clustering (banksy_py, λ=0.8, k=15), resolution chosen per section for 5–7 domains; small clusters merged as "minor".
- **Tangram dominant type** on MGH258 — Visium spots mapped to the de Jong Xenium cell types (Tangram cluster mode, 285 shared genes); spots are mixtures, so the dominant type is a call, not a measurement.
- **H&E underlay** on MGH258 — the low-res 10x spaceranger tissue image as deposited on GEO; spot alignment by Artemis from the deposited scalefactors.
