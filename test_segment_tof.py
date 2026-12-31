"""Run TOF tracking inside (brain class 1 OR non-background DKT), plus a mm margin.

Despite its requested filename, this is a runnable experiment, not a unit-test file.
"""
import json
from pathlib import Path

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi

from track_tof import build_parser, prepare_run, run_tracking, save_nifti


def find_mask(export, names):
    matches = [export / folder / name
               for folder in ('nii/segmentation', 'process/segmentation')
               for name in names if (export / folder / name).is_file()]
    if len(matches) != 1:
        raise ValueError(f'Expected one of {names} under {export}; found {len(matches)}. '
                         'Specify --brain-mask or --atlas-mask explicitly.')
    return matches[0]


def resample_selected_labels(path, reference, output_to_input, brain=False):
    """Select labels before sampling; SimpleITK handles origins/directions in LPS mm."""
    image = sitk.ReadImage(str(path))
    if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError(f'Expected a scalar 3D label image: {path}')
    values = sitk.GetArrayFromImage(image)
    if not np.isfinite(values).all() or not np.equal(values, np.rint(values)).all():
        raise ValueError(f'Mask must contain finite integer labels: {path}')
    labels = np.unique(values).astype(int).tolist()
    background = {0}
    if brain:
        if 1 not in labels:
            raise ValueError('Brain class 1 is absent; inspect the source labels.')
        selected = values == 1
    else:
        lut_path = path.with_name(path.name.removesuffix('.nii.gz') + '_SegLUT.json')
        if lut_path.exists():
            lut = json.loads(lut_path.read_text(encoding='utf-8'))
            for label, entry in lut.get('labels', {}).items():
                if str(entry.get('name', '')).strip().lower() in {'bg', 'background', 'unknown'}:
                    background.add(int(label))
        selected = ~np.isin(values, list(background))
    binary = sitk.GetImageFromArray(selected.astype(np.uint8))
    binary.CopyInformation(image)
    sampled = sitk.Resample(binary, reference, output_to_input,
                            sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)
    # SimpleITK arrays are (z,y,x); the shared tracker uses NIfTI (x,y,z).
    mask = sitk.GetArrayFromImage(sampled).transpose(2, 1, 0).astype(bool)
    if not mask.any():
        raise ValueError(f'No selected mask voxels overlap the raw TOF: {path}. '
                         'Check registration and transform direction.')
    return mask, {
        'path': str(path), 'source_size_xyz': list(image.GetSize()),
        'source_spacing_mm': list(image.GetSpacing()), 'source_labels': labels,
        'selection': 'label == 1' if brain else 'all labels except background',
        'excluded_labels': [v for v in labels if v != 1] if brain else sorted(background),
        'source_selected_voxels': int(selected.sum()), 'resampled_voxels': int(mask.sum()),
    }


def dilate_mm(mask, spacing, margin_mm):
    """Euclidean margin measured in mm, not a fixed number of anisotropic voxels."""
    if not np.isfinite(margin_mm) or margin_mm < 0:
        raise ValueError('margin-mm must be finite and nonnegative.')
    if not mask.any():
        raise ValueError('Cannot dilate an empty brain region.')
    if margin_mm == 0:
        return mask.copy()
    return ndi.distance_transform_edt(~mask, sampling=spacing) <= margin_mm


def mask_preview(out, raw, union, margin):
    """Source-slice overlays to check resampling; no clinical interpretation."""
    from PIL import Image, ImageDraw
    scale = np.percentile(raw[raw > 0], 99.9)
    width, height = raw.shape[:2]
    canvas = Image.new('RGB', (width * 3, height + 40))
    draw = ImageDraw.Draw(canvas)
    for panel, k in enumerate(np.linspace(0, raw.shape[2] - 1, 5, dtype=int)[1:4]):
        grey = (np.clip(raw[:, :, k].T / scale, 0, 1) * 255).astype(np.uint8)
        rgb = np.repeat(grey[:, :, None], 3, axis=2)
        for region, color in [(union[:, :, k].T, [0, 220, 255]),
                              ((margin & ~union)[:, :, k].T, [255, 190, 0])]:
            rgb[region] = (rgb[region] * 0.65 + np.array(color) * 0.35).astype(np.uint8)
        canvas.paste(Image.fromarray(rgb), (panel * width, 40))
        draw.text((panel * width + 8, 5), f'Source slice k={k}\nCyan: union; yellow: margin', fill='white')
    canvas.save(out / 'brain_mask_preview.png')


def get_mask_transform(args):
    """Return the output-TOF to input-mask sampling transform and its provenance."""
    if args.masks_in_tof_space:
        output_to_input = sitk.Transform(3, sitk.sitkIdentity)
        transform_info = {'mode': 'identity; masks explicitly declared in raw TOF physical space'}
    else:
        transform_path = args.alignment_transform or args.input / 'nii/allign/transform/tof.tfm'
        if not transform_path.is_file():
            raise ValueError('Missing aligned-space-to-raw-TOF transform. Supply --alignment-transform, '
                             'or --masks-in-tof-space only if masks already use raw TOF physical space.')
        saved_transform = sitk.ReadTransform(str(transform_path))
        # Saved registration maps fixed/aligned T2 coordinates -> moving/raw TOF.
        # Sampling T2-space masks on raw TOF requires the opposite mapping.
        output_to_input = saved_transform.GetInverse()
        transform_info = {'path': str(transform_path),
                          'saved_direction': 'aligned T2 physical LPS -> raw TOF physical LPS',
                          'resampling_direction': 'raw TOF physical LPS -> aligned T2 physical LPS',
                          'used_inverse': True}
    return output_to_input, transform_info


def prepare_brain_roi(args, volume, affine):
    brain_path = args.brain_mask or find_mask(args.input, ('brain_mask.nii.gz',))
    atlas_path = args.atlas_mask or find_mask(args.input, ('match_dkt_basic.nii.gz',
                                                         'match_basic_dkt.nii.gz'))
    reference = sitk.ReadImage(str(args.out / 'tof.nii.gz'))
    output_to_input, transform_info = get_mask_transform(args)
    brain, brain_info = resample_selected_labels(brain_path, reference, output_to_input, brain=True)
    atlas, atlas_info = resample_selected_labels(atlas_path, reference, output_to_input)
    union = brain | atlas
    roi = dilate_mm(union, nib.affines.voxel_sizes(affine), args.margin_mm)
    for name, data, desc in [
        ('brain_class1_tof', brain, 'Brain label 1 resampled onto raw TOF; nearest neighbour'),
        ('atlas_foreground_tof', atlas, 'DKT non-background resampled onto raw TOF; nearest neighbour'),
        ('brain_union', union, 'Brain class 1 OR non-background DKT on raw TOF grid'),
        ('brain_roi', roi, 'Brain union plus physical-mm margin; tracking region'),
    ]:
        save_nifti(args.out / f'{name}.nii.gz', data.astype(np.uint8), affine, desc)
    save_nifti(args.out / 'tof_brain.nii.gz', np.where(roi, volume, 0), affine,
               'Unnormalized raw TOF inside brain ROI; zero outside')
    mask_preview(args.out, volume, union, roi)
    report = {'brain': brain_info, 'atlas': atlas_info, 'transform': transform_info,
              'interpolation': 'nearest neighbour; outside source field = 0',
              'operation': 'resample each mask -> OR -> Euclidean dilation in mm',
              'margin_mm': args.margin_mm, 'union_voxels': int(union.sum()),
              'roi_voxels': int(roi.sum()), 'added_margin_voxels': int((roi & ~union).sum()),
              'atlas_additions_to_brain_voxels': int((atlas & ~brain).sum())}
    print(f'Brain union: {union.sum()} voxels; with {args.margin_mm:g} mm margin: {roi.sum()}', flush=True)
    return roi, report


def build_brain_parser(description=__doc__, run_name='brain_masked'):
    parser = build_parser(description)
    parser.set_defaults(dicoms=None, run_name=run_name)
    parser.add_argument('--input', type=Path, default=Path('static/export_dca61f5'),
                        help='Export folder containing dicoms and segmentation/alignment files.')
    parser.add_argument('--brain-mask', type=Path, help='Override brain_mask.nii.gz location.')
    parser.add_argument('--atlas-mask', type=Path, help='Override aligned DKT atlas location.')
    parser.add_argument('--margin-mm', type=float, default=2, help='Brain boundary margin (default 2 mm).')
    transform_options = parser.add_mutually_exclusive_group()
    transform_options.add_argument('--alignment-transform', type=Path,
                                   help='Saved SimpleITK registration: aligned T2 -> raw TOF. Its inverse is used.')
    transform_options.add_argument('--masks-in-tof-space', action='store_true',
                                   help='Use identity physical transform for masks already in raw TOF space.')
    return parser


def configure_brain_args(args, parser):
    if not np.isfinite(args.margin_mm) or args.margin_mm < 0:
        parser.error('margin-mm must be finite and nonnegative.')
    if args.dicoms is None:
        args.dicoms = args.input / 'dicoms'
    if args.out is None:
        args.out = Path('static/output') / args.input.resolve().name / args.run_name


def main():
    parser = build_brain_parser()
    args = parser.parse_args()
    configure_brain_args(args, parser)
    loaded = prepare_run(args, parser)
    if loaded is not None:
        volume, affine, entries = loaded
        roi, report = prepare_brain_roi(args, volume, affine)
        run_tracking(args, volume, affine, entries, roi=roi, roi_report=report)


if __name__ == '__main__':
    main()
