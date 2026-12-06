# DESI DR1 BAO — astra-theme live example

[![ASTRA validity](https://github.com/EiffL/myst_proto/raw/astra-badges/validity.svg)](https://github.com/EiffL/myst_proto/actions/workflows/astra.yml)
[![ASTRA data](https://github.com/EiffL/myst_proto/raw/astra-badges/data.svg)](https://github.com/EiffL/myst_proto/actions/workflows/astra.yml)
[![ASTRA repository](https://github.com/EiffL/myst_proto/raw/astra-badges/repo.svg)](https://github.com/EiffL/myst_proto/actions/workflows/astra.yml)

This project renders the real DESI DR1 BAO analysis through **astra-theme**,
authored with the [MySTRA](https://github.com/LightconeResearch/MySTRA) plugin
(`@astra-spec/mystra`).

It is an **ASTRA 0.1** example (`spec_version: 0.1.0`, written to
astra-spec 0.1.0rc3): the root `astra.yaml` declares the `reconstruction` and
`clustering` sub-analyses and the universes (`baseline`, and the
`no_imaging_weights` null test). Check it with
[astra-tools](https://github.com/astra-project/astra-tools) 0.3.0rc5 or later,
the first release that reads astra-spec 0.1.0rc3:

```bash
astra validate      # the specification is valid
astra status        # how each result's provenance record stands
```

The figures and tables under `results/` were precomputed outside an ASTRA
runner, so they have no provenance records yet: `astra status` reports those
records as missing.

## Run it

The theme is built on MyST Theme 2, which needs mystmd 1.15 or later:

```bash
npm install -g mystmd@latest
myst start                             # → http://localhost:3000  (or pass --port 3111)
```

MyST downloads the theme once into `_build/templates/`. The URL in
`site.template` names the release, so a newer one is picked up by changing the
tag in it.

Materialized outputs use ASTRA's deterministic artifact layout:
`results/<universe>/<output_id>.<format>`. Path-backed analyses use the same
layout beside their own `astra.yaml`; for example, clustering artifacts live
under `analyses/clustering/results/baseline/`.

How it's wired (see `myst.yml`):
- `project.plugins:` — `plugins/mystra.mjs`, a MySTRA bundle built from
  [`09d7ff8`](https://github.com/astra-project/MySTRA/commit/09d7ff8fa2d511a20d7638f45a47219b747ebb6f)
  until a MySTRA release reads astra-spec 0.1.0rc3. It emits the neutral `astra-*` markers + the per-page resolved store.
- `site.template:` — `astra-article-theme.zip` from the
  [`v0.1.0rc1` release](https://github.com/astra-project/astra-theme/releases/tag/v0.1.0rc1)
  of [astra-theme](https://github.com/astra-project/astra-theme), the ASTRA
  article theme. The URL pins that release. Releases up to `v0.0.16` predate
  MyST Theme 2 and render the ASTRA content as plain MyST.

The full rich experience renders here: inline hover preview cards, the interactive decision
panel, output figures with provenance drawers, finding/insight cards, registry tables, and live
value tokens.

---

The rest of this README is a quick tour of the **ASTRA authoring grammar** used
in this project. The authoritative guide is the
[MySTRA documentation](https://github.com/LightconeResearch/MySTRA/tree/main/docs).

## Authoring grammar

Every reference is a **dot-separated path** that mirrors `astra.yaml`
(collections = `inputs outputs decisions findings prior_insights analyses
universes`; a sub-analysis id may be written directly, `analyses.` implied).
Paths always resolve from the **root analysis**, on every page. One name —
`astra` — is both a role (inline) and a directive (block).

Block embeds (`:::{astra} <path>`):

```markdown
:::{astra} decisions.covariance_source
:::
:::{astra} outputs.bao_fit_plot
:::
:::{astra} findings.bao_detected_post_recon
:::
:::{astra} prior_insights.spline_broadband_fiducial
:::
:::{astra} inputs
:::                                   # full inputs registry table (root scope)
:::{astra} clustering.outputs
:::                                   # outputs registry, clustering sub-analysis
:::{astra} reconstruction
:::                                   # nav card to the sub-analysis page
```

Inline references (the `{astra}` role) — each renders inline as a **label**
(neutral text; a rich theme like `astra-theme` adds the kind glyph and a hover
**preview card** built from the resolved store).

```markdown
{astra}`decisions.covariance_source`              ◇ Decision
{astra}`outputs.hubble_diagram_plot`              ◆ Output
{astra}`findings.subpercent_alpha_iso_precision`  ● Finding
{astra}`prior_insights.recon_reduces_bao_damping` ◈ Prior insight
{astra}`reconstruction`                           ◐ Sub-analysis (bare path)
```

**Neutral by design.** The plugin emits *only* a semantic span + a join key — no
glyphs, colours, or card markup are baked into the AST. The theme builds the card
from the resolved store, keyed by `data.astra`:

```
span.astra-ref.astra-ref--<kind>[ .astra-ref--<subtype>]   children: [ text(label) ]
  data.astra: { kind, id, path }
```

**Display text** — MyST's `text <path>` override (the card still shows the
element's own label/claim):

```markdown
{astra}`few-fold precision loss <prior_insights.precision_loss_factor_three>`
```

**Numbered cross-references** — label a placed ASTRA block and use MyST's
standard `{ref}` role:

```markdown
:::{astra} outputs.bao_fit_plot
:label: fig-bao-fit
:::

{ref}`fig-bao-fit`                         → Figure 1
{ref}`see Fig. %s <fig-bao-fit>`
```

Inline **value interpolation** — never hard-type a measured number; pull it
live from a result product. The body is the path; the selection is expressed as
**role options** (MyST inline options):

```markdown
{astra:value col=DV_over_rd where="tracer=lrg3_elg1" pm=true}`outputs.bao_distance_table`  → 19.88 ± 0.17
{astra:value col=alpha1_mean where="tracer=lrg3_elg1 recon=Post" err=alpha1_std}`outputs.bao_alpha_values`
{astra:value col=alpha1_std where="tracer=elg1 recon=Pre"}`outputs.bao_alpha_values`       → 0.0696
{astra:value}`decisions.smoothing_radius`                                                  → the selected option
```

Options: `col=<column>`, `where="<key>=<val> …"` (row filters), `pm=true`
(append `± <col>_std`), `err=<column>` (explicit uncertainty column),
`sig=<N>` (significant figures). Metric outputs interpolate directly with no
options. `index.md` uses this for every number in the prose, so nothing is
hand-typed.

Extras:

- `:::{astra} outputs.<id>` **figures** carry the `output-<id>` anchor; **tables**
  render as a clean numbered `container[table]`. Findings accept `:compact:`
  (claim + notes + scope, no evidence), and outputs accept `:caption:`.
- A path that stops at a collection (`outputs`, `clustering.inputs`) renders the
  whole **registry**; children are addressable too, with the child collection
  implied (`decisions.<id>.<option>`, `findings.<id>.<evidence>`).
- **Citations**: `{astra:cite}` / `{astra:cite:t}` turn DOI-backed evidence into
  real author–year citations through MyST's bibliography pipeline.

**Scoping.** A sub-analysis is a path segment
(`reconstruction.decisions.algorithm`, `clustering.outputs.xi_multipoles_plot`)
and paths mean the same thing on every page. A page's *store scope* follows the
dotted-filename convention (`reconstruction.md` → the `reconstruction`
sub-analysis); cross-page links use plain MyST anchors (`[](#output-<id>)`).


