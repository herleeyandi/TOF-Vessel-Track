"""Experiment: imperfect vessel-mask assistance plus local TOF contrast, then tracking.

The prior can relax a threshold; it cannot manufacture intensity evidence or flow.
"""
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi

from test_segment_tof import (build_brain_parser, configure_brain_args, find_mask,
                              get_mask_transform, prepare_brain_roi, resample_selected_labels)
from track_tof import CONNECTIVITY, prepare_run, run_tracking, save_nifti, segment


def assisted_segment(raw, roi, prior, spacing, low, high, assist_low,
                     prior_margin_mm=1., background_mm=2., contrast_sigma=2.5,
                     min_voxels=20):
    """Keep strong cores; grow through locally bright, threshold-supported neighbours."""
    if raw.shape != roi.shape or raw.shape != prior.shape:
        raise ValueError('Raw image, ROI, and resampled prior must share a grid.')
    if not np.isfinite([low, high, assist_low, prior_margin_mm, background_mm, contrast_sigma]).all():
        raise ValueError('Refinement parameters must be finite.')
    if not 0 < assist_low <= low <= high:
        raise ValueError('Need 0 < assist-low <= low <= high, in raw intensity units.')
    if prior_margin_mm < 0 or background_mm <= 0 or contrast_sigma <= 0 or min_voxels < 1:
        raise ValueError('Require nonnegative prior margin, positive background/contrast scales and min-voxels.')
    prior = prior.astype(bool) & roi
    if not prior.any():
        raise ValueError('The vessel prior has no foreground inside the brain ROI.')
    # Compute on the full raw image, BEFORE zeroing outside the ROI, to avoid artificial edges.
    background = ndi.gaussian_filter(raw.astype(np.float32),
                                     sigma=background_mm / np.asarray(spacing), mode='reflect')
    contrast = raw - background
    residuals = contrast[roi & (raw > 0)]
    if residuals.size == 0:
        raise ValueError('No positive raw signal inside the ROI.')
    center = float(np.median(residuals))
    robust_scale = float(1.4826 * np.median(np.abs(residuals - center)))
    # A robust spread of local residuals, not a calibrated MRI noise estimate.
    floor = max(float(np.ptp(raw[roi])) * 1e-6, np.finfo(np.float32).eps)
    contrast_min = max(0., center) + contrast_sigma * max(robust_scale, floor)
    if prior_margin_mm == 0:
        weight = prior.astype(np.float32)
    else:
        distance = ndi.distance_transform_edt(~prior, sampling=spacing)
        weight = np.clip(1. - distance / prior_margin_mm, 0., 1.).astype(np.float32)
    weight[~roi] = 0
    local_threshold = low - weight * (low - assist_low)
    strong = roi & (raw >= high)
    weak_supported = roi & (raw >= local_threshold) & (contrast >= contrast_min)
    candidates = strong | weak_supported
    labels, _ = ndi.label(candidates, structure=CONNECTIVITY)
    sizes = np.bincount(labels.ravel())
    keep = np.zeros(len(sizes), bool)
    keep[np.unique(labels[strong])] = True
    keep &= sizes >= min_voxels
    keep[0] = False
    mask = keep[labels]
    if not mask.any():
        raise ValueError('Refinement is empty; inspect source slices and thresholds.')
    info = {
        'method': 'bounded prior-assisted intensity hysteresis with local contrast',
        'low': low, 'high': high, 'assist_low': assist_low,
        'background_gaussian_sigma_mm': background_mm, 'contrast_sigma_multiplier': contrast_sigma,
        'local_residual_median': center, 'local_residual_robust_scale': robust_scale,
        'minimum_weak_voxel_contrast': contrast_min, 'prior_margin_mm': prior_margin_mm,
        'prior_weight': '1 inside prior, linear falloff to 0 at margin; not a probability',
        'strong_core_rule': 'raw >= high; contrast gate waived to retain broad bright structures',
        'weak_rule': 'raw >= low - weight*(low-assist_low), and raw-background >= contrast_min',
        'component_rule': '26-connected to a strong raw core and at least min_voxels',
        'min_voxels': min_voxels, 'components': int(keep.sum()), 'voxels': int(mask.sum()),
        'prior_voxels_inside_roi': int(prior.sum()),
        'prior_voxels_kept': int((prior & mask).sum()),
        'prior_voxels_rejected': int((prior & ~mask).sum()),
        'voxels_kept_outside_prior': int((mask & ~prior).sum()),
    }
    return mask, info, contrast, weight


def window_image(raw, roi, center=None, width=None):
    """Display-only linear window. This result is never used by assisted_segment."""
    if (center is None) != (width is None):
        raise ValueError('Supply both window-center and window-width, or neither.')
    if center is None:
        lo, hi = np.percentile(raw[roi & (raw > 0)], [50, 99.9])
        center, width = float((lo + hi) / 2), float(hi - lo)
    if not np.isfinite([center, width]).all() or width <= 0:
        raise ValueError('Window center must be finite and width must be positive.')
    lower, upper = center - width / 2, center + width / 2
    display = np.clip((raw - lower) / width, 0, 1).astype(np.float32)
    display[~roi] = 0
    return display, {'center': center, 'width': width, 'lower': lower, 'upper': upper,
                     'purpose': 'display only; does not change raw TOF or segmentation'}


def comparison_preview(out, display, prior, baseline, refined):
    from PIL import Image, ImageDraw
    grey = (display.max(axis=2).T * 255).astype(np.uint8)
    background = np.repeat(grey[:, :, None], 3, axis=2)
    height, width = grey.shape
    canvas = Image.new('RGB', (width * 3, height + 42))
    for panel, (mask, title) in enumerate([
        (prior, 'Imported prior inside brain ROI'),
        (baseline, 'Previous brain-only intensity method'),
        (refined, 'Prior-assisted local-contrast experiment'),
    ]):
        rgb = background.copy()
        selected = mask.max(axis=2).T.astype(bool)
        rgb[selected] = (rgb[selected] * 0.4 + np.array([255, 80, 30]) * 0.6).astype(np.uint8)
        canvas.paste(Image.fromarray(rgb), (panel * width, 42))
        ImageDraw.Draw(canvas).text((panel * width + 8, 5), title + '\nMIP only: review source slices for correctness.', fill='white')
    canvas.save(out / 'comparison.png')


def main():
    parser = build_brain_parser(__doc__, run_name='vessel_assisted')
    parser.add_argument('--vessel-prior', type=Path, help='Imperfect aligned vessel mask; nonzero labels are foreground.')
    parser.add_argument('--assist-low', type=float, help='Lower raw threshold inside prior; default ROI 97th percentile.')
    parser.add_argument('--prior-margin-mm', type=float, default=1,
                        help='Distance over which prior assistance fades to zero (default 1 mm).')
    parser.add_argument('--background-mm', type=float, default=2,
                        help='Gaussian background sigma in physical mm (default 2).')
    parser.add_argument('--contrast-sigma', type=float, default=2.5,
                        help='Robust residual-spread multiplier for weak voxels (default 2.5).')
    parser.add_argument('--window-center', type=float, help='Display only, in raw intensity units.')
    parser.add_argument('--window-width', type=float, help='Display only; use with window-center.')
    args = parser.parse_args()
    configure_brain_args(args, parser)
    if args.vessel_mask:
        parser.error('Use --vessel-prior for this experiment; --vessel-mask means an authoritative edited mask.')
    if (not np.isfinite([args.prior_margin_mm, args.background_mm, args.contrast_sigma]).all()
            or args.prior_margin_mm < 0 or args.background_mm <= 0 or args.contrast_sigma <= 0):
        parser.error('Need finite nonnegative prior margin and positive background/contrast parameters.')
    if (args.window_center is None) != (args.window_width is None):
        parser.error('Supply both window-center and window-width, or neither.')
    if args.window_center is not None and (not np.isfinite([args.window_center, args.window_width]).all()
                                          or args.window_width <= 0):
        parser.error('Window center must be finite and width must be positive.')
    loaded = prepare_run(args, parser)
    if loaded is None:
        return
    raw, affine, entries = loaded
    roi, roi_report = prepare_brain_roi(args, raw, affine)
    transform, transform_info = get_mask_transform(args)
    prior_path = args.vessel_prior or find_mask(args.input, ('vessel_mask.nii.gz',))
    prior, prior_info = resample_selected_labels(prior_path,
                       sitk.ReadImage(str(args.out / 'tof.nii.gz')), transform)
    baseline, base_info = segment(raw, args.low, args.high, args.low_percentile,
                                  args.high_percentile, args.min_voxels, roi)
    assist_low = args.assist_low
    if assist_low is None:
        assist_low = min(base_info['low'], float(np.percentile(raw[roi & (raw > 0)], 97)))
    refined, info, contrast, weight = assisted_segment(
        raw, roi, prior, nib.affines.voxel_sizes(affine), base_info['low'], base_info['high'],
        assist_low, args.prior_margin_mm, args.background_mm, args.contrast_sigma, args.min_voxels)
    display, window = window_image(raw, roi, args.window_center, args.window_width)
    changes = np.zeros(raw.shape, np.uint8)
    changes[baseline & refined] = 1
    changes[refined & ~baseline] = 2
    changes[baseline & ~refined] = 3
    for name, data, desc in [
        ('vessel_prior_tof', prior.astype(np.uint8), 'Imported imperfect vessel prior resampled onto raw TOF'),
        ('prior_weight', weight, 'Threshold assistance weight; NOT vessel probability'),
        ('local_contrast', np.where(roi, contrast, 0), 'Raw minus Gaussian local background; raw intensity units'),
        ('tof_windowed', display, 'DISPLAY ONLY linear window 0-1; NOT used for segmentation'),
        ('baseline_vessels', baseline.astype(np.uint8), 'Brain-only intensity baseline for comparison'),
        ('refinement_changes', changes, '1 kept; 2 added; 3 removed versus baseline; NOT accuracy labels'),
    ]:
        save_nifti(args.out / f'{name}.nii.gz', data, affine, desc)
    comparison_preview(args.out, display, prior & roi, baseline, refined)
    info.update({'prior_source': prior_info, 'prior_transform': transform_info,
                 'baseline': base_info, 'added_voxels': int((changes == 2).sum()),
                 'removed_voxels': int((changes == 3).sum()), 'display_window': window})
    print(f'Refinement: {baseline.sum()} -> {refined.sum()} candidate voxels; '
          f'+{info["added_voxels"]} / -{info["removed_voxels"]}', flush=True)
    run_tracking(args, raw, affine, entries, roi, roi_report, segmentation_result=(refined, info))


if __name__ == '__main__':
    main()
