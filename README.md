# SlicerVentricleIndices

> **Status: pre-release (v0.3.0), not validated. Do not use for clinical decisions.**

Automated linear and volumetric ventricular indices from a T1-weighted brain MRI
segmentation (FreeSurfer, FastSurfer or SynthSeg label conventions):

| Measure | Definition used here |
|---|---|
| Evans index (EI) | maximal frontal-horn width / maximal inner intracranial width (any axial slice) in an AC-PC-like frame. Frontal horn = lateral ventricle anterior to the foramen of Monro; an axial slice is searched only if both horns reach ≥ 10 mm anterior to Monro on it (`min_frontal_extent_mm`, see below) |
| Semi-Evans index (L, R) | distance from the intracranial midline to the lateral wall of each frontal horn on the EI line / half the maximal inner width |
| Semi-Evans, Arslan & Ünal Özdemir (2020) | `semi_evans_{left,right}_arslan`: frontal-horn width from the septum to the lateral wall on the EI line / maximal distance from the falx line to the inner table on the EI slice. Falx line = robust line fitted to the midpoints of the intracranial mask on the EI slice |
| Septum shift | septum-pellucidum midpoint − intracranial midline on the EI line (mm, + = right); `septum_shift_falx_mm`: septum − falx line |
| Frontal-horn asymmetry | AI on the EI line, from the intracranial midline and from the septum |
| z-Evans index | maximal cranio-caudal frontal-horn height / maximal intracranial height in the same coronal plane |
| Callosal angle | angle between lines fitted to the medial roofs of the lateral ventricles, mean over PC ± 2 mm; semi-callosal angles per side |
| Volumes | lateral (frontal / body / atrium-occipital), temporal horn, 3rd, 4th ventricles (mL, % ICV) and left-right asymmetry index per region |

**Asymmetry index (all measures):** volBrain convention, `AI = (R − L) / ((R + L) / 2) × 100`; negative = left larger.

Arslan G, Ünal Özdemir NB. Neurol India 2020;68:1367–1373 (doi 10.4103/0028-3886.304115). The `_arslan` fields follow their c/d and e/f definitions as closely as a segmentation allows; the other semi-Evans and semi-callosal fields are our own variants.

Landmarks are approximated from the segmentation: the anterior end of the
upper quarter of the third ventricle stands for the foramen of Monro, the
posterior end of the third ventricle for the PC level.

### Frontal-horn slice rule (v0.2)
Up to v0.1.x every axial slice on which both lateral ventricles appeared
anterior to the Monro row was searched. On slices above the frontal horns the
diverging ventricular bodies (cella media) were then measured on the Monro row
itself. In a 36-case test set (IXI, OASIS) this happened in 2 cases (IXI213,
IXI585; EI 0.118 → 0.114 and 0.192 → 0.166); in all other cases the EI line lay
≥ 10.5 mm anterior to Monro and the rule changes nothing. The 10 mm threshold
was chosen on this same set (5 mm did not correct IXI585) and still needs
validation against manual measurements. If no slice meets it, no EI is
reported ("frontal horns not found").

## 3D Slicer module

`Slicer/VentricleIndices/VentricleIndices.py` (category *Quantification → Ventricle Indices*).

* **Input:** an aseg-style label volume (FreeSurfer, FastSurfer, SynthSeg) **or a T1 image**.
  A T1 is first segmented with SynthSeg 2.0 through the
  [SynthSeg extension](https://github.com/niyaziacer/SlicerSynthSeg) (install it from the Extensions
  Manager and run it once to set it up); inputs finer than 1 mm are resampled to 1 mm first.
* **Output:** results table, measurement lines (Markups), ventricle outlines on the slice views,
  slice views aligned to the measurement frame, export to Excel (`.xlsx`: a Results sheet and a
  one-row sheet for pooling subjects) or JSON.

Manual installation until it is in the Extensions Manager:
*Edit → Application Settings → Modules → Additional module paths* → add the folder
`Slicer/VentricleIndices` (not `ventricle_indices`), restart Slicer.

## Reference values from the literature

> **Read this first.** These cut-offs were derived from *manual* measurements on CT or MRI,
> each with its own slice choice. This tool measures automatically (maximal frontal-horn width
> on any qualifying axial slice of an AC-PC-like frame, see above) and has **not yet been
> validated against manual measurements**, so its values may be systematically higher or lower.
> Ventricle size rises with age and is larger in men; a single threshold does not fit everyone.
> The values below are for orientation only, not for diagnosis.

| Measure | Value | Population / meaning | Source |
|---|---|---|---|
| Evans index | > 0.30 | classical threshold for ventricular enlargement; part of iNPH criteria | Evans 1942; Relkin et al. 2005 |
| Evans index | mean 0.28 (SD 0.04), range 0.11–0.46; 20.6 % > 0.30 | population sample aged ≥ 70 y (CT, n = 1235); men ≥ 80 y: mean 0.30 | Jaraj et al. 2017 |
| Evans index, upper normal limit (mean + 2 SD), men / women | 65–69 y: 0.34 / 0.32 · 70–74 y: 0.36 / 0.33 · 75–79 y: 0.37 / 0.34 · 80–84 y: 0.37 / 0.36 | healthy elderly (MRI, n = 308); 29 % of them had EI ≥ 0.30 | Brix et al. 2017 |
| z-Evans index | > 0.42 | proposed for iNPH (tap-test responders) | Yamada et al. 2015 |
| Callosal angle | < 90° | iNPH vs Alzheimer disease (90° = control mean − 2 SD); controls 112 ± 11°, AD 104 ± 15°, iNPH 66 ± 14°; coronal plane through the posterior commissure, perpendicular to the AC-PC plane | Ishii et al. 2008 |
| Evans index; semi-Evans right / left | 0.2868; 0.3077 / 0.3088 | cut-offs separating hydrocephalus from asymmetric lateral ventricles (MRI; 93 hydrocephalus, 80 asymmetric, 83 controls); asymmetric ventricles have lower values and more often an off-midline septum | Arslan & Ünal Özdemir 2020 |

**This tool's own test set (not reference values):** 26 IXI adults (age 21–86 y) median EI 0.260,
8 OASIS adults (63–90 y) median EI 0.313; EI correlated with age (Spearman ρ = 0.65, n = 34), lateral-ventricle
asymmetry did not (ρ = 0.12).

References
* Evans WA Jr. An encephalographic ratio for estimating ventricular enlargement and cerebral atrophy. *Arch Neurol Psychiatry* 1942;47:931–937.
* Relkin N, et al. Diagnosing idiopathic normal-pressure hydrocephalus. *Neurosurgery* 2005;57(3 Suppl):S4–16. doi:10.1227/01.neu.0000168185.29659.c5
* Jaraj D, et al. Estimated ventricle size using Evans index: reference values from a population-based sample. *Eur J Neurol* 2017;24:468–474. doi:10.1111/ene.13226
* Brix MK, et al. The Evans' Index revisited: new cut-off levels for use in radiological assessment of ventricular enlargement in the elderly. *Eur J Radiol* 2017;95:28–32. doi:10.1016/j.ejrad.2017.07.013
* Yamada S, Ishikawa M, Yamamoto K. Optimal diagnostic indices for idiopathic normal pressure hydrocephalus based on the 3D quantitative volumetric analysis for the cerebral ventricle and subarachnoid space. *AJNR Am J Neuroradiol* 2015;36:2262–2269. doi:10.3174/ajnr.A4440
* Ishii K, et al. Clinical impact of the callosal angle in the diagnosis of idiopathic normal pressure hydrocephalus. *Eur Radiol* 2008;18:2678–2683. doi:10.1007/s00330-008-1044-4
* Arslan G, Ünal Özdemir NB. Quantification of the asymmetry between right and left cerebral lateral ventricles by indexing methods. *Neurol India* 2020;68:1367–1373. doi:10.4103/0028-3886.304115

## Example: the same person, 2020 vs 2026

T1 MPRAGE/TFE, 3 T, two different scanners (Philips Achieva 2020, Siemens Vida 2026);
SynthSeg 2.0, no external intracranial mask. Shown with the author's permission (his own scans).

| | 2020 | 2026 |
|---|---|---|
| Evans index (same slice) | 0.268 | 0.273 |
| Semi-Evans L / R (Arslan) | 0.276 / 0.260 | 0.283 / 0.261 |
| Septum shift from falx line | 0.4 mm | 0.8 mm |
| z-Evans index | 0.220 | 0.237 |
| Callosal angle | 109° | 103° |
| Lateral ventricle AI | −37.8 % | −37.3 % |
| Total ventricular volume | 37.8 mL | 43.9 mL |
| Intracranial volume | 1516 mL | 1518 mL |

Ventricular volume rose by 16 % while the Evans index changed by 0.005: a linear index on one
slice is insensitive to a change that volumetry picks up. The left-larger asymmetry is stable over
six years and is not explained by a septal shift.

![2026 QC](docs/example_2026.png)

*QC picture (2026): Evans line (yellow) and maximal inner skull width (blue) on the axial slice;
z-Evans on the coronal slice; ventricles outlined in red; callosal angle plane at PC.*

## Use (command line)

```bash
pip install numpy scipy nibabel matplotlib
python -m ventricle_indices --seg aseg.mgz --icv brainmask.mgz \
       --xfm transforms/talairach.xfm --t1 T1.mgz --out subj01
```

Outputs: `subj01_indices.json` and, with `--t1`, `subj01_qc.png` showing the
three measurement planes. Always inspect the QC picture.

### Intracranial mask (denominator of EI and z-EI)
* `--icv` given: that mask is used (e.g. FreeSurfer `brainmask.mgz`).
* not given: all non-zero labels of the segmentation. This approximates the
  intracranial cavity for **SynthSeg** (which labels extra-cerebral CSF) but
  **underestimates it** for FreeSurfer / FastSurfer `aseg`, inflating EI.

### Orientation
* `--xfm talairach.xfm`: rotation part of the FreeSurfer transform.
* otherwise: mid-sagittal plane from left/right label centroids and the
  lateral-ventricle long axis as AC-PC proxy (experimental).

## Known limitations
* Not yet validated against manual measurements.
* Callosal angle is sensitive to the coronal plane; the range over PC ± 2 mm is reported.
* Linear asymmetry on the EI line is noisy (1 mm ≈ 5 % AI); prefer regional volumetric AI.

## Roadmap
1. Validation: manual EI / semi-EI on 20–30 cases, ICC and Bland–Altman.
2. Normative ranges by age and sex (IXI).
3. 3D Slicer Extensions Index submission (CMake packaging, icon, self-test); the module itself works (manual install above).

## Citation of SynthSeg
When a T1 is segmented with SynthSeg, cite: Billot B, et al. SynthSeg: Segmentation of brain MRI scans of any contrast and resolution without retraining. *Med Image Anal* 2023;86:102789; and Billot B, et al. Robust machine learning segmentation for large-scale analysis of heterogeneous clinical brain MRI datasets. *PNAS* 2023;120(9):e2216399120.

## License
MIT
