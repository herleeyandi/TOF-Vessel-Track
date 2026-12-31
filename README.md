# TOF vessel tracking baseline

Convert original TOF DICOM slices to an unnormalized `tof.nii.gz`, segment bright connected structures, and visualize progression along those structures. No training or web server.

- `track_tof.py`: the original conversion and tracking pipeline.
- `test_track_tof.py`: automated software correctness checks; it does not produce the dataset results.
- `test_segment_tof.py`: the requested runnable brain-mask experiment. Despite the `test_` filename, this runs the pipeline on an export, using shared functions from `track_tof.py`.
- `test_assisted_tof.py`: a second experiment that uses the imperfect exported vessel mask as bounded threshold assistance, with local contrast checks.

**A single TOF scan does not contain a blood-flow time series.** The animation is geometric propagation from a chosen point, not measured circulation, velocity, arrival time, or confirmed feeding arteries. Its direction comes from your seed choice. Bright structures may include veins, fat, artifacts, or other tissues; slow/in-plane/turbulent blood may have weak signal. This is an exploratory method, not a validated clinical feeder detector.

## Run

From this repository in your existing Python environment:

```powershell
python track_tof.py
```

The working environment found on this machine can also be invoked directly:

```powershell
& C:/ProgramData/anaconda3/envs/newpc/python.exe track_tof.py
```

Defaults: input `static/export_565cbd4/dicoms`, output `static/output/export_565cbd4/unmasked`. The first run has been moved there. To rerun, use a new folder:

```powershell
python track_tof.py --out static/output/export_565cbd4/unmasked_run2
```

Output folders must be empty to avoid mixing old paths and new segmentations. `requirements.txt` lists the libraries, including SimpleITK for mask resampling; all are available in the environment above. For another environment, install only if needed: `python -m pip install -r requirements.txt`.

## Brain-restricted tracking

```powershell
python test_segment_tof.py --input static/export_dca61f5
```

Or use `& C:/ProgramData/anaconda3/envs/newpc/python.exe test_segment_tof.py` on this machine. The completed run is in `static/output/export_dca61f5/brain_masked`. For another run with a different margin:

```powershell
python test_segment_tof.py --input static/export_dca61f5 --margin-mm 3 --out static/output/export_dca61f5/brain_margin3
```

The new export's actual files are `nii/segmentation/brain_mask.nii.gz` and `nii/segmentation/match_dkt_basic.nii.gz`. The script also recognizes `process/segmentation` and the alternate name `match_basic_dkt.nii.gz`.

1. Select **brain label 1**. The supplied brain mask contains labels 0, 1, 2, 3; it must not be treated as simply `> 0`. Class 1 overlaps about 97% of the nonzero atlas region, consistent with the requested brain selection.
2. Select **all atlas labels except 0**, also excluding any labels explicitly named `BG`, `Background`, or `Unknown` in its sibling `_SegLUT.json`. In this export the only excluded atlas label is 0 (`Unknown`).
3. Resample both selected binary masks onto the **original TOF grid** using SimpleITK nearest neighbor, with zero outside the source field. The T2-space masks are 512 × 512 × 26 at 0.5078 × 0.5078 × 3 mm; raw TOF is 512 × 512 × 52 at 0.5078 × 0.5078 × 1.5 mm. Matching array dimensions alone would not align them.
4. The saved `nii/allign/transform/tof.tfm` maps aligned T2 coordinates to original TOF coordinates. Its **inverse** maps each output TOF sampling point back into the mask's space. The saved forward transform was checked against the exported aligned TOF and reproduces it exactly. The raw TOF intensities are not resampled.
5. Combine the resampled masks with **OR**, then dilate by a Euclidean **2 mm** radius by default. This accounts for unequal voxel spacing and is clipped to the TOF field of view.
6. Run the same segmentation and tracing inside that ROI. Percentiles use positive intensities inside the ROI only. The ROI is applied **before** connected-component segmentation, so exterior structures cannot bridge interior vessel components. A supplied `--vessel-mask` is also intersected with the ROI.

For this run the union contains 2,328,002 voxels, the 2 mm margin expands it to 2,560,359 voxels, and the default thresholds 82/103 produce 24,488 candidate vessel voxels. These values are specific to this export and do not measure segmentation accuracy.

Additional files, all on the raw TOF grid:

| File | Meaning |
| --- | --- |
| `brain_class1_tof.nii.gz` | Resampled brain class 1 |
| `atlas_foreground_tof.nii.gz` | Resampled non-background atlas |
| `brain_union.nii.gz` | OR of the two masks before dilation |
| `brain_roi.nii.gz` | Union plus the requested margin |
| `tof_brain.nii.gz` | Original intensity values inside the ROI, zero outside |
| `brain_mask_preview.png` | Source-slice overlays: cyan union, yellow margin |

The usual `tof.nii.gz`, `vessels.nii.gz`, `connected_vessels.nii.gz`, distance map, progression NIfTI/GIF, and report are in the same run folder. Open `brain_mask_preview.png` to check mask alignment, then load `tof_brain.nii.gz` as a Volume and `vessels.nii.gz` as a Segmentation in Slicer. Use `tof.nii.gz` with `brain_roi.nii.gz` to inspect excluded boundary anatomy. The preview and GIF use the brain-restricted image as their background.

All tracking options, including `--seed-ras`, `--target-ras`, `--low`, `--high`, and `--frames`, work with the new script. `--brain-mask` and `--atlas-mask` override mask paths. `--alignment-transform` must have the same aligned-space-to-original-TOF direction described above. Only use `--masks-in-tof-space` when the masks already share raw TOF **physical space**; it still resamples different voxel grids. Resampling does not estimate a missing registration.

Results are grouped under one output root:

```text
static/output/
  export_565cbd4/
    unmasked/            # previous main results, moved intact
    verification_route/  # previous software-only route test
  export_dca61f5/
    brain_masked/        # new OR + margin workflow
    unmasked/            # original workflow on the same new export
    vessel_assisted/     # imperfect vessel prior + local contrast
```

See [SimpleITK resampling documentation](https://simpleitk.org/doxygen/latest/html/classitk_1_1simple_1_1ResampleImageFilter.html) for reference-image geometry and nearest-neighbor label interpolation.

## Using the imperfect vessel mask

```powershell
python test_assisted_tof.py --input static/export_dca61f5
```

The completed run is in `static/output/export_dca61f5/vessel_assisted`. It uses the same raw DICOM conversion, brain union, 2 mm brain margin, and geometric tracker. `segmentation/vessel_mask.nii.gz` is **assistance**, not an accepted segmentation. In this export its values are 0/255, and its grid is aligned T2 space. It is converted to a binary mask and sampled onto raw TOF with the verified inverse transform and nearest neighbor.

The refinement works as follows:

1. Compute a local background with a Gaussian sigma of **2 mm**, accounting for voxel spacing. Local contrast is `raw TOF - background`. This is computed before masking the raw image, so the brain ROI edge does not create an artificial bright boundary. The original TOF values are preserved.
2. Estimate a contrast cutoff from the median and `1.4826 * MAD` of local residuals inside the positive-signal brain ROI. The default multiplier is 2.5. This robust spread is a heuristic contrast scale, not measured scanner noise or a probability.
3. Keep strong cores with `raw >= high` (103 in this run). They do not need to occur in the prior or pass the contrast gate, avoiding automatic rejection of broad bright structures. Small disconnected components are still filtered.
4. For weaker voxels, the usual lower threshold is 82. Inside the imported prior it can fall to 65, the ROI 97th percentile. Assistance fades linearly to zero over **1 mm** outside the prior. The exact threshold is `low - weight * (low - assist_low)`; weight is bounded between 0 and 1.
5. Every weaker voxel must also be brighter than its local background by the contrast cutoff (about 12.37 raw units here). Retain only candidate components connected to a strong core and containing at least 20 voxels. Thus a bad mask patch alone cannot create a vessel, and a weak isolated patch is not accepted solely because the prior contains it. Strong evidence can survive outside the prior.

This run produces **25,823 candidate voxels**, compared with 24,488 in the previous brain-only method: 3,374 added and 2,039 removed. Of 40,630 imported-prior voxels inside the brain ROI, 19,414 are excluded. These are change counts, not confirmed corrections or accuracy measurements. A bright non-vessel structure can still survive, and a real weak vessel can still be missed. The method does not prove vessel identity or flow direction.

Open **`comparison.png`** first: imported prior, previous intensity baseline, and refined result, with the same display window. Then inspect actual slices in Slicer:

- `vessels.nii.gz`: refined candidate segmentation used for tracking.
- `baseline_vessels.nii.gz`: previous brain-only segmentation for comparison.
- `refinement_changes.nii.gz`: load as a Segmentation; **1 = kept**, **2 = added**, **3 = removed** relative to the baseline. These names describe changes, not correctness.
- `vessel_prior_tof.nii.gz`: imported mask on the raw TOF grid, including portions outside the brain ROI for inspection. The algorithm restricts it to the ROI.
- `prior_weight.nii.gz`: bounded threshold-assistance weight, not a vessel probability.
- `local_contrast.nii.gz`: local residual in raw intensity units, displayed as zero outside the ROI.
- `tof_windowed.nii.gz`: display-only 0–1 windowed brain image.
- `propagation.gif`, `propagation_steps.nii.gz`, and `report.json`: the usual geometric animation and complete parameter record.

## Window/level versus segmentation preprocessing

Window/level changes visibility, not the underlying anatomy. A linear window preserves ordering inside the window; clipping below/above it discards distinctions. It does not identify which bright structures are blood vessels. The new script uses local background contrast for segmentation and keeps the windowed image **out of the algorithm**.

For this export the suggested display settings are **level/center 108.5, width 111** (raw range 53–164), computed from the brain ROI's 50th and 99.9th percentiles. In Slicer, select `tof_brain`, open **Volumes → Display**, disable automatic window/level, and enter those values. For `tof_windowed`, use level 0.5 and width 1. Slicer's [Volumes module](https://slicer.readthedocs.io/en/latest/user_guide/modules/volumes.html) controls these display settings. The comparison PNG uses this window; the standard tracker GIF keeps its existing automatic display scaling.

To try a different display window and a stricter local-contrast requirement in a new folder:

```powershell
python test_assisted_tof.py --contrast-sigma 3 --window-center 100 --window-width 140 --out static/output/export_dca61f5/assisted_stricter
```

Useful controls:

| Option | Default | Effect |
| --- | --- | --- |
| `--vessel-prior` | Exported `vessel_mask.nii.gz` | Select another imperfect aligned label mask |
| `--assist-low` | ROI 97th percentile, capped at `low` | Higher gives less assistance; lower may admit false positives |
| `--prior-margin-mm` | 1 mm | How far threshold assistance extends; 0 limits it to the prior |
| `--background-mm` | 2 mm | Gaussian background sigma; changing it changes the feature scale |
| `--contrast-sigma` | 2.5 | Higher rejects more weak local contrast; may remove small vessels |
| `--window-center`, `--window-width` | Automatic | Display only; always provide both |

The inherited `--margin-mm` still controls the separate **brain boundary** margin. All normal seed, target, and intensity options remain available. Use `--vessel-prior` here, not `--vessel-mask` (the latter means an authoritative edited segmentation in the original pipeline).

The background filter uses [SciPy's multidimensional Gaussian filter](https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.gaussian_filter.html). Local/adaptive intensity methods are motivated by varying vessel contrast in TOF; see [A Fast and Fully Automatic Method for Cerebrovascular Segmentation on TOF MRA](https://pmc.ncbi.nlm.nih.gov/articles/PMC3138936/). This script is a simple heuristic experiment, not an implementation or validation of that paper. [Multiscale vesselness](https://examples.itk.org/src/filtering/imagefeature/segmentbloodvessels/documentation) is another possible enhancement, but is not used in this experiment.

## What was found in this export

- Original `AXI 3D TOF`: 46 slices, 512 × 512, spacing 0.5078 × 0.5078 × 1.5 mm; intensity range 0–681. Also present: T2 and radiotherapy objects. The other dataset under `static/41693361_TOF` is not used.
- The web-generated TOF NIfTI spans 0–255. In `static/generate_mri.py`, `dicom_to_nii_file_list()` applies the modality LUT, then global min/max scaling and a `uint8` cast. That quantizes the original values. Global linear scaling alone would preserve intensity ordering; retaining raw precision does **not** create flow information.
- RT structures include `TV` and `*Skull`. No verified AVM nidus or arterial seed was supplied, so these are not used to label feeders.
- The default run uses raw thresholds 153/168, produces 105,900 candidate voxels in 153 components, and propagates through 48,399 voxels in the largest component. These counts describe algorithm output, not segmentation accuracy. The MIP visibly includes non-vessel bright structures.

All source data and generated results under `static/` are ignored by Git. The original converter is unchanged.

## Method

1. **Select the original TOF series.** Group by DICOM SeriesInstanceUID; require a unique TOF match. For ambiguity, run `python track_tof.py --list-series`, then pass `--series-uid UID`. Derived/MIP images are rejected.
2. **Preserve intensities and geometry.** Apply DICOM modality LUT/slope/intercept only; save float32 without display windowing, normalization, resampling, or 8-bit conversion. Here there is no rescale transform, so values equal stored pixels. Sort slices by position projected onto their orientation normal. Use measured slice spacing, correct row/column spacing, and convert DICOM LPS coordinates to a NIfTI RAS affine. Duplicate/irregular positions and mixed orientations fail explicitly. This small converter supports classic single-frame magnitude MR, not enhanced multiframe DICOM.
3. **3D hysteresis segmentation.** Take the 99th and 99.5th percentiles of positive raw voxels as initial lower/upper thresholds. Retain lower-threshold 26-connected components that contain an upper-threshold voxel; remove components smaller than 20 voxels. No smoothing, gap filling, or per-slice brightest-point hopping. These defaults are a starting point for review, not universal tissue thresholds. MR intensities are scanner-dependent arbitrary units.
4. **Seed a vessel.** A user-selected RAS point selects its connected component. Points may snap up to 2 mm onto the mask; actual coordinates and snap distances are recorded. Without a seed, use a bright inferior point in the largest component for a clearly labeled demo; it is not an identified feeder.
5. **Track connectivity.** Use Dijkstra shortest paths on a 26-neighbour vessel-voxel graph. Each edge costs its physical length in mm, accounting for anisotropic spacing. This follows the segmented lumen; it is not a fitted centerline. Optional seed-to-target output is one shortest connected route, not an enumeration of all feeders. Touching vessels or false mask bridges can create wrong routes.
6. **Make progression frames.** At each distance level, reveal the connected voxels within that path distance of the seed. Frame index is dimensionless; the NIfTI time unit is unspecified. The final frame equals the connected mask. GIF playback speed is only for display.

This keeps the method understandable. A future vesselness filter could suppress some non-tubular structures, but it also needs scale tuning and may suppress the tangled nidus; it is not required for this baseline.

## Open and inspect the results

First open `preview.png` and `propagation.gif` in the relevant `static/output/<export>/<run>/` folder. Both are source-plane maximum-intensity projections; projection overlap can hide false connections. They do not replace slice review.

For proper spatial review, use [3D Slicer](https://www.slicer.org/):

1. Drag `tof.nii.gz` into Slicer as a **Volume**. Use the four-up layout and adjust window/level to show bright vessels.
2. Add `vessels.nii.gz`; in the Add Data dialog choose **Segmentation** in the Description column. In Segment Editor, use `tof` as the source volume. Scroll through all three planes, checking small branches, gaps, scalp/fiducial artifacts, and apparent vessel crossings. Use **Show 3D** for a surface view.
3. Add `connected_vessels.nii.gz` the same way to inspect just the component used for propagation. Add `candidate_path.nii.gz` similarly when you have run with a target.
4. Drag `propagation_steps.nii.gz` in as a **Volume Sequence** (not a segmentation). Use the **Sequences** module/browser play controls to browse the 24 steps. This is a growing binary volume; `propagation.gif` is the easiest quick playback.
5. `distance_mm.nii.gz` is a scalar map: 0 at the seed, positive geometric distance inside the component, and -1 outside. `report.json` records geometry, thresholds, seed, arguments, and frame distance levels.

Slicer documents [NIfTI segmentation import and 4D sequence loading](https://slicer.readthedocs.io/en/latest/user_guide/modules/segmentations.html) and [sequence playback](https://slicer.readthedocs.io/en/latest/user_guide/modules/sequences.html).

## Inspect a possible route to the AVM

Use source slices and expert anatomical review to place one point in a known arterial branch and a second point on a visible vessel near the suspected nidus. Do not place the target in the center of an unsegmented mass. A connection supports anatomical continuity only: it cannot establish artery versus vein, actual flow direction, direct versus en-passage supply, or exclude an undetected feeder. Feeder assessment needs appropriate dynamic imaging and specialist review.

In Slicer, create two one-point Markups nodes and name them `seed` and `target`. Open **View → Python Interactor** and obtain world RAS coordinates in mm:

```python
p = [0., 0., 0.]
slicer.util.getNode('seed').GetNthControlPointPositionWorld(0, p)
print('seed RAS:', p)
slicer.util.getNode('target').GetNthControlPointPositionWorld(0, p)
print('target RAS:', p)
```

Insert those six numbers into this template (replace the uppercase placeholders):

```text
python track_tof.py --out static/output/export_565cbd4/route --seed-ras R A S --target-ras R A S
```

The optional outputs are `candidate_path.nii.gz` and `candidate_path.csv` (voxel indices, RAS coordinates, and accumulated mm). No route can cross a mask gap. An unreachable target fails instead of inventing a connection; absence of a route does not prove absence of a feeder. Even a successful route needs source-slice review.

For a stricter intensity starting point, for example:

```powershell
python track_tof.py --low 168 --high 200 --out static/output/export_565cbd4/stricter
```

Raising thresholds can reduce false positives and disconnect real weak vessels. Lowering them can restore continuity and merge tissue/vessels incorrectly. For more reliable tracing, correct the mask in Slicer, export only the vessel segment as a binary NIfTI labelmap using `tof` as its reference geometry, then use:

```text
python track_tof.py --vessel-mask static/reviewed_vessels.nii.gz --out static/output/export_565cbd4/reviewed --seed-ras R A S --target-ras R A S
```

The edited mask must contain only 0/1 and match the raw TOF shape and affine exactly. It replaces threshold segmentation. Do not substitute a mask in a separately registered T2/web-export space without checking alignment.

## References and checks

- [Principles of Magnetic Resonance Angiography Techniques (2021)](https://i-mri.org/DOIx.php?id=10.13104%2Fimri.2021.25.4.209): TOF inflow enhancement and signal loss for slow/in-plane flow explain why bright voxels are useful but incomplete vessel evidence.
- [Evaluation of Non-contrast Dynamic MRA in Intracranial AVM: Comparison with TOF and DSA](https://pmc.ncbi.nlm.nih.gov/articles/PMC4143232/): dynamic information helps distinguish feeding arteries and draining veins. Static TOF cannot provide that temporal separation.
- [3D cerebrovascular segmentation combining fuzzy vessel enhancement and level-sets (2013)](https://www.sciencedirect.com/science/article/pii/S0730725X12002846): malformed/small TOF vessels require more than simple brightness classification; enhancement and segmentation remain imperfect. This script implements a simpler, manually reviewable baseline, not that paper's algorithm.
- [NiBabel DICOM orientation explanation](https://nipy.org/nibabel/dicom/dicom_orientation.html): array-axis, pixel-spacing, and patient-coordinate conventions used by the converter.

Run correctness checks with `python -m unittest -v test_track_tof`. They cover oblique sorting, unequal pixel spacing, RAS coordinates, rescale precision, duplicate/missing slices, hysteresis, physical graph distances, disconnected paths, point selection, ROI-restricted thresholds/connectivity, nearest-neighbor label selection with an inverse transform and flipped axes, physical-mm dilation, rejection of unsupported prior patches, bounded prior assistance, and display-window independence. These are software checks, not validation of medical accuracy.
