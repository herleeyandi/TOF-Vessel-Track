"""Raw TOF conversion and geometric vessel tracing, NOT measured blood flow."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path

import nibabel as nib
import numpy as np
import pydicom
from pydicom.pixel_data_handlers.util import apply_modality_lut
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra


CONNECTIVITY = np.ones((3, 3, 3), dtype=bool)


def discover_series(folder):
    groups = {}
    for path in sorted(Path(folder).rglob('*')):
        if not path.is_file():
            continue
        try:
            ds = pydicom.dcmread(path, stop_before_pixels=True)
        except pydicom.errors.InvalidDicomError:
            continue
        if getattr(ds, 'Modality', '') != 'MR':
            continue
        uid = str(ds.SeriesInstanceUID)
        groups.setdefault(uid, []).append((path, ds))
    return groups


def convert_series(entries):
    """Classic single-frame DICOM -> (column, row, slice), RAS-mm affine."""
    first = entries[0][1]
    orientation = np.asarray(first.ImageOrientationPatient, dtype=float)
    xdir, ydir = orientation[:3], orientation[3:]
    normal = np.cross(xdir, ydir)
    if not np.allclose(np.stack([xdir, ydir, normal]) @
                       np.stack([xdir, ydir, normal]).T, np.eye(3), atol=1e-4):
        raise ValueError('Invalid DICOM orientation.')
    spacing = np.asarray(first.PixelSpacing, dtype=float)
    if np.any(spacing <= 0):
        raise ValueError('Invalid pixel spacing.')
    for _, ds in entries:
        if int(getattr(ds, 'NumberOfFrames', 1)) != 1:
            raise ValueError('Enhanced/multiframe DICOM is not supported by this small converter.')
        if (ds.Rows, ds.Columns) != (first.Rows, first.Columns):
            raise ValueError('Mixed image dimensions in one series.')
        if not np.allclose(ds.ImageOrientationPatient, orientation, atol=1e-5):
            raise ValueError('Mixed slice orientations; select a single source series.')
        if not np.allclose(ds.PixelSpacing, spacing):
            raise ValueError('Mixed pixel spacing.')
        if str(getattr(ds, 'PhotometricInterpretation', '')) != 'MONOCHROME2':
            raise ValueError('Expected MONOCHROME2 magnitude MR images.')
        if any(str(t).upper() in {'DERIVED', 'MIP', 'PROJECTION'}
               for t in getattr(ds, 'ImageType', [])):
            raise ValueError('Use original source slices, not derived/MIP images.')
    entries = sorted(entries, key=lambda entry:
                     np.dot(np.asarray(entry[1].ImagePositionPatient, float), normal))
    positions = np.asarray([ds.ImagePositionPatient for _, ds in entries], float)
    if len(entries) < 2:
        raise ValueError('Need at least two slices for a 3D volume.')
    gaps = np.diff(positions @ normal)
    dz = float(np.median(gaps))
    if dz <= 0 or not np.allclose(gaps, dz, atol=0.01, rtol=0.001):
        raise ValueError('Duplicate positions, missing slices, or irregular spacing.')
    if not np.allclose(np.diff(positions, axis=0), normal * dz, atol=0.01):
        raise ValueError('Sheared slice grid is not supported; do not silently distort it.')
    for _, ds in entries:
        stated = getattr(ds, 'SpacingBetweenSlices', None)
        if stated is not None and not np.isclose(abs(float(stated)), dz, atol=0.01):
            raise ValueError('Slice positions disagree with SpacingBetweenSlices.')
    affine_lps = np.eye(4)
    affine_lps[:3, 0] = xdir * spacing[1]  # columns, not PixelSpacing[0]
    affine_lps[:3, 1] = ydir * spacing[0]
    affine_lps[:3, 2] = normal * dz
    affine_lps[:3, 3] = positions[0]
    affine = np.diag([-1., -1., 1., 1.]) @ affine_lps
    volume = np.empty((int(first.Columns), int(first.Rows), len(entries)), np.float32)
    for k, (path, _) in enumerate(entries):
        ds = pydicom.dcmread(path)
        # Retain modality values; no windowing, clipping, max scaling, or uint8 conversion.
        volume[:, :, k] = apply_modality_lut(ds.pixel_array, ds).astype(np.float32).T
    if not np.isfinite(volume).all():
        raise ValueError('Nonfinite DICOM intensities.')
    return volume, affine


def save_nifti(path, data, affine, description):
    image = nib.Nifti1Image(data, affine)
    image.set_sform(affine, code=1)
    image.set_qform(affine, code=1)
    image.header.set_xyzt_units('mm', 'unknown')
    image.header['descrip'] = description[:79].encode('ascii')
    if data.ndim == 4:
        image.header['pixdim'][4] = 1  # dimensionless display steps, NOT seconds
    nib.save(image, path)


def segment(volume, low=None, high=None, low_percentile=99, high_percentile=99.5,
            min_voxels=20, roi=None):
    allowed = np.ones(volume.shape, bool) if roi is None else np.asarray(roi, dtype=bool)
    if allowed.shape != volume.shape:
        raise ValueError('ROI must match the TOF grid.')
    positive = volume[(volume > 0) & allowed]
    if positive.size == 0 or np.ptp(positive) == 0:
        raise ValueError('No intensity contrast for segmentation.')
    low = float(np.percentile(positive, low_percentile) if low is None else low)
    high = float(np.percentile(positive, high_percentile) if high is None else high)
    if not np.isfinite([low, high]).all() or not 0 < low <= high:
        raise ValueError('Thresholds must satisfy 0 < low <= high, in raw intensity units.')
    labels, _ = ndi.label((volume >= low) & allowed, structure=CONNECTIVITY)
    sizes = np.bincount(labels.ravel())
    keep = np.zeros(len(sizes), bool)
    keep[np.unique(labels[(volume >= high) & allowed])] = True
    keep &= sizes >= min_voxels
    keep[0] = False
    mask = keep[labels]
    if not mask.any():
        raise ValueError('Empty candidate mask; inspect the TOF and adjust thresholds.')
    return mask, {'low': low, 'high': high, 'min_voxels': min_voxels,
                  'threshold_population': 'positive voxels inside ROI' if roi is not None else 'all positive voxels',
                  'components': int(keep.sum()), 'voxels': int(mask.sum())}


def select_point(mask, affine, ras, max_snap_mm):
    ijk_float = nib.affines.apply_affine(np.linalg.inv(affine), ras)
    if np.any(ijk_float < -0.5) or np.any(ijk_float > np.array(mask.shape) - 0.5):
        raise ValueError('Selected RAS point is outside the image.')
    points = np.argwhere(mask)
    world = nib.affines.apply_affine(affine, points)
    distances = np.linalg.norm(world - ras, axis=1)
    nearest = int(np.argmin(distances))
    if distances[nearest] > max_snap_mm:
        raise ValueError(f'No candidate vessel within {max_snap_mm:g} mm of the point. '
                         'Inspect the mask/thresholds; no gap is filled automatically.')
    return tuple(points[nearest]), float(distances[nearest])


def build_vessel_graph(mask, affine):
    """26-neighbour voxel graph; edge weights are physical distance in mm."""
    points = np.argwhere(mask)
    ids = np.full(mask.shape, -1, np.int32)
    ids[tuple(points.T)] = np.arange(len(points), dtype=np.int32)
    rows, cols, weights = [], [], []
    for offset in product((-1, 0, 1), repeat=3):
        if offset <= (0, 0, 0):  # one half, then explicitly add reverse edges
            continue
        neighbours = points + offset
        valid = np.all((neighbours >= 0) & (neighbours < mask.shape), axis=1)
        source = np.flatnonzero(valid)
        target = ids[tuple(neighbours[valid].T)]
        valid_target = target >= 0
        source, target = source[valid_target], target[valid_target]
        length = np.linalg.norm(affine[:3, :3] @ np.asarray(offset))
        rows.extend([source, target])
        cols.extend([target, source])
        weights.extend([np.full(len(source), length), np.full(len(source), length)])
    graph = coo_matrix((np.concatenate(weights),
                        (np.concatenate(rows), np.concatenate(cols))),
                       shape=(len(points), len(points))).tocsr()
    return points, graph, ids


def geometric_distances(mask, affine, seed):
    points, graph, ids = build_vessel_graph(mask, affine)
    distances, previous = dijkstra(graph, directed=False, indices=int(ids[seed]),
                                   return_predecessors=True)
    return points, distances, previous, ids


def preview(out, volume, mask, progression):
    """Quick MIP QC; the saved 3D volumes must also be checked slice by slice."""
    from PIL import Image, ImageDraw
    scale = float(np.percentile(volume[volume > 0], 99.9))
    mip = volume.max(axis=2).T
    grey = (np.clip(mip / scale, 0, 1) * 255).astype(np.uint8)
    background = np.repeat(grey[:, :, None], 3, axis=2)

    def overlay(binary, title):
        rgb = background.copy()
        selected = binary.max(axis=2).T.astype(bool)
        rgb[selected] = (0.4 * rgb[selected] + 0.6 * np.array([255, 70, 20])).astype(np.uint8)
        canvas = Image.new('RGB', (rgb.shape[1], rgb.shape[0] + 42))
        canvas.paste(Image.fromarray(rgb), (0, 42))
        ImageDraw.Draw(canvas).text((8, 5), title, fill='white')
        return canvas

    overlay(mask, 'Candidate vessels / source-plane MIP\nReview source slices; brightness is not proof of blood.').save(out / 'preview.png')
    frames = [overlay(progression[..., k],
                      f'Geometric propagation {k + 1}/{progression.shape[3]}\nNOT measured blood flow; display steps have no time units.')
              for k in range(progression.shape[3])]
    frames[0].save(out / 'propagation.gif', save_all=True, append_images=frames[1:],
                   duration=150, loop=0)


def build_parser(description=__doc__):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--dicoms', type=Path, default=Path('static/export_565cbd4/dicoms'))
    parser.add_argument('--out', type=Path,
                        help='Default: static/output/<input-folder>/<run-name>. Must be empty.')
    parser.set_defaults(run_name='unmasked')
    parser.add_argument('--list-series', action='store_true')
    parser.add_argument('--series-uid', help='Required if multiple original TOF series exist.')
    parser.add_argument('--low', type=float, help='Lower hysteresis threshold in raw intensity units.')
    parser.add_argument('--high', type=float, help='Bright seed threshold in raw intensity units.')
    parser.add_argument('--low-percentile', type=float, default=99)
    parser.add_argument('--high-percentile', type=float, default=99.5)
    parser.add_argument('--min-voxels', type=int, default=20)
    parser.add_argument('--vessel-mask', type=Path,
                        help='Optional manually corrected binary NIfTI on the exact raw TOF grid.')
    parser.add_argument('--seed-ras', nargs=3, type=float, metavar=('R', 'A', 'S'))
    parser.add_argument('--target-ras', nargs=3, type=float, metavar=('R', 'A', 'S'),
                        help='Optional vessel point near the nidus; exports a candidate route.')
    parser.add_argument('--snap-mm', type=float, default=2,
                        help='Maximum point-to-mask snapping distance (default 2 mm).')
    parser.add_argument('--frames', type=int, default=24)
    return parser


def prepare_run(args, parser):
    """Validate options, select the DICOM series, and write raw TOF once."""
    if args.out is None:
        source = args.dicoms.resolve()
        export_name = source.parent.name if source.name.lower() == 'dicoms' else source.name
        args.out = Path('static/output') / export_name / args.run_name
    if not (0 < args.low_percentile <= args.high_percentile <= 100):
        parser.error('Percentiles must satisfy 0 < low <= high <= 100.')
    if args.frames < 2 or args.min_voxels < 1 or not np.isfinite(args.snap_mm) or args.snap_mm < 0:
        parser.error('Need frames >= 2, min-voxels >= 1, and a finite nonnegative snap-mm.')
    if args.target_ras and not args.seed_ras:
        parser.error('Provide --seed-ras with --target-ras; do not use a demo seed for a candidate route.')
    if any(point is not None and not np.isfinite(point).all()
           for point in [args.seed_ras, args.target_ras]):
        parser.error('RAS coordinates must be finite.')
    groups = discover_series(args.dicoms)
    if args.list_series:
        for uid, entries in groups.items():
            print(uid, '|', getattr(entries[0][1], 'SeriesDescription', ''), '|', len(entries), 'files')
        return
    if args.series_uid:
        candidates = [args.series_uid] if args.series_uid in groups else []
    else:
        candidates = [uid for uid, entries in groups.items()
                      if 'TOF' in str(getattr(entries[0][1], 'SeriesDescription', '')).upper()
                      and 'DERIVED' not in getattr(entries[0][1], 'ImageType', [])]
    if len(candidates) != 1:
        parser.error('Need exactly one original TOF series. Use --list-series then --series-uid.')
    # Prevent stale results from an earlier run being mistaken for current outputs.
    if args.out.exists() and any(args.out.iterdir()):
        parser.error('Output folder is not empty. Choose a new --out folder for this run.')
    args.out.mkdir(parents=True, exist_ok=True)
    entries = groups[candidates[0]]
    print('Converting original TOF slices...', flush=True)
    volume, affine = convert_series(entries)
    save_nifti(args.out / 'tof.nii.gz', volume, affine, 'TOF modality intensities; no normalization')
    return volume, affine, entries


def run_tracking(args, volume, affine, entries, roi=None, roi_report=None,
                 segmentation_result=None):
    """Shared tracking pipeline; an optional ROI constrains segmentation before graph building."""
    if segmentation_result is not None:
        supplied_mask, segmentation = segmentation_result
        if supplied_mask.shape != volume.shape or not np.isin(supplied_mask, [0, 1]).all():
            raise ValueError('Prepared segmentation must be binary and match the raw TOF grid.')
        mask = np.asarray(supplied_mask, dtype=bool).copy()
        if roi is not None:
            mask &= roi
        if not mask.any():
            raise ValueError('Prepared segmentation is empty inside the ROI.')
    elif args.vessel_mask:
        edited = nib.load(args.vessel_mask)
        if edited.shape != volume.shape or not np.allclose(edited.affine, affine, atol=1e-4):
            raise ValueError('Edited mask must use the exact raw TOF shape and RAS affine.')
        edited_data = np.asarray(edited.dataobj)
        if not np.isin(edited_data, [0, 1]).all() or not edited_data.any():
            raise ValueError('Edited mask must be nonempty and binary (0/1).')
        mask = edited_data.astype(bool)
        if roi is not None:
            mask &= roi
        if not mask.any():
            raise ValueError('No edited vessel voxels remain inside the ROI.')
        segmentation = {'method': 'user supplied mask', 'voxels': int(mask.sum())}
    else:
        mask, segmentation = segment(volume, args.low, args.high, args.low_percentile,
                                     args.high_percentile, args.min_voxels, roi=roi)
    save_nifti(args.out / 'vessels.nii.gz', mask.astype(np.uint8), affine, 'Candidate bright vessels; unvalidated segmentation')
    print('Segmentation:', segmentation, flush=True)
    labels, _ = ndi.label(mask, structure=CONNECTIVITY)
    if args.seed_ras:
        seed, snap = select_point(mask, affine, args.seed_ras, args.snap_mm)
        seed_mode = 'user selected; direction is an assumption'
    else:
        counts = np.bincount(labels.ravel()); counts[0] = 0
        points = np.argwhere(labels == np.argmax(counts))
        superior = nib.affines.apply_affine(affine, points)[:, 2]
        inferior_points = points[np.isclose(superior, superior.min(), atol=0.01)]
        seed = tuple(inferior_points[np.argmax(volume[tuple(inferior_points.T)])])
        snap, seed_mode = 0., 'automatic inferior point in largest component; DEMO ONLY'
    connected = labels == labels[seed]
    del labels
    seed_world = nib.affines.apply_affine(affine, seed)
    print('Seed RAS (mm):', seed_world.tolist(), '|', seed_mode, flush=True)
    print('Computing geometric distances inside the seed component...', flush=True)
    points, distances, previous, ids = geometric_distances(connected, affine, seed)
    if not np.isfinite(distances).all():
        raise ValueError('Unexpected disconnected graph.')
    distance_map = np.full(volume.shape, -1, np.float32)
    distance_map[tuple(points.T)] = distances
    save_nifti(args.out / 'connected_vessels.nii.gz', connected.astype(np.uint8), affine,
               'Candidate vessels connected to selected seed')
    save_nifti(args.out / 'distance_mm.nii.gz', distance_map, affine,
               'Geometric path distance in mm; -1 outside; NOT arrival time')
    route_info = None
    if args.target_ras:
        target, target_snap = select_point(connected, affine, args.target_ras, args.snap_mm)
        index = int(ids[target]); route = [index]
        while previous[index] >= 0:
            index = int(previous[index]); route.append(index)
        route = np.asarray(route[::-1])
        route_points = points[route]
        route_mask = np.zeros(volume.shape, np.uint8)
        route_mask[tuple(route_points.T)] = 1
        save_nifti(args.out / 'candidate_path.nii.gz', route_mask, affine,
                   'Shortest connected route; NOT a confirmed feeder or centerline')
        with (args.out / 'candidate_path.csv').open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['i', 'j', 'k', 'R_mm', 'A_mm', 'S_mm', 'distance_mm'])
            for point, world, distance in zip(route_points,
                    nib.affines.apply_affine(affine, route_points), distances[route]):
                writer.writerow([*point, *world, distance])
        route_info = {'target_ras_mm': nib.affines.apply_affine(affine, target).tolist(),
                      'snap_mm': target_snap, 'length_mm': float(distances[route[-1]])}
    levels = np.linspace(0, float(distances.max()), args.frames)
    progression = np.empty(volume.shape + (args.frames,), dtype=np.uint8)
    for k, level in enumerate(levels):
        progression[..., k] = connected & (distance_map <= level + 1e-4)
    save_nifti(args.out / 'propagation_steps.nii.gz', progression, affine,
               'Synthetic geometric propagation; steps NOT seconds; NOT blood flow')
    preview(args.out, volume if roi is None else np.where(roi, volume, 0), mask, progression)
    report = {
        'meaning': 'Research baseline. Geometric connectivity, NOT measured flow or feeder diagnosis.',
        'series_description': str(getattr(entries[0][1], 'SeriesDescription', '')),
        'shape_ijk': list(volume.shape), 'spacing_mm': nib.affines.voxel_sizes(affine).tolist(),
        'axis_codes': list(nib.aff2axcodes(affine)), 'affine_ras_mm': affine.tolist(),
        'raw_intensity_range': [float(volume.min()), float(volume.max())],
        'intensity_handling': 'DICOM modality LUT/slope/intercept only; float32, no normalization',
        'segmentation': segmentation, 'seed_mode': seed_mode,
        'region_of_interest': roi_report,
        'seed_ijk': [int(v) for v in seed], 'seed_ras_mm': seed_world.tolist(),
        'seed_snap_mm': snap, 'connected_voxels': int(connected.sum()),
        'candidate_route': route_info, 'propagation_distance_levels_mm': levels.tolist(),
        'frame_units': 'dimensionless display step; no acquired temporal information',
        'command_arguments': {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
    }
    (args.out / 'report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print('Done:', args.out.resolve())
    print('Open tof.nii.gz with vessels.nii.gz in 3D Slicer; propagation.gif is a geometric demo.')


def main():
    parser = build_parser()
    args = parser.parse_args()
    loaded = prepare_run(args, parser)
    if loaded is not None:
        run_tracking(args, *loaded)


if __name__ == '__main__':
    main()
