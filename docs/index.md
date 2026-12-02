# AGEL HST pipeline

Reduction and products pipeline for the HST imaging of the AGEL gravitational-lens sample. It takes raw
WFC3/IR (`_flt`) and ACS / WFC3-UVIS (`_flc`) exposures through screening, drizzling, cross-filter astrometric
alignment, lenstronomy-ready cutouts and postage stamps, one target at a time or as a resumable batch, from the
command line or a small GUI.

![Pipeline decision tree](images/pipeline_decision_tree.png)

*How each observation is handled (blue: WFC3/IR path, orange: UV / optical path). See {doc}`workflow`.*

```{toctree}
:maxdepth: 2
:caption: Getting started

quickstart
workflow
```

```{toctree}
:maxdepth: 2
:caption: Using the pipeline

inputs
outputs
cli
gui
products
```

```{toctree}
:maxdepth: 2
:caption: Reference

configuration
reduction
defects
troubleshooting
api
```
