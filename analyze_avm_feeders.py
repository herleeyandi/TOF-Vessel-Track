"""Find AVM-contacting candidate vessel territories; NOT confirmed arterial feeders."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path
import textwrap

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from scipy import ndimage as ndi
from scipy.sparse.csgraph import dijkstra

from test_segment_tof import find_mask, get_mask_transform
from track_tof import CONNECTIVITY, build_vessel_graph, save_nifti


def resample_labels(path, reference, transform):
    """Keep integer territory IDs; do not binarize or use linear interpolation."""
    image = sitk.ReadImage(str(path))
    if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError(f'Expected a scalar 3D label image: {path}')
    values = sitk.GetArrayFromImage(image)
    if (not np.isfinite(values).all() or not np.equal(values, np.rint(values)).all()
            or values.min() < 0 or values.max() > 65535):
        raise ValueError('Expected finite nonnegative integer mask labels <= 65535.')
    output = sitk.Resample(sitk.Cast(image, sitk.sitkUInt16), reference, transform,
                           sitk.sitkNearestNeighbor, 0, sitk.sitkUInt16)
    return sitk.GetArrayFromImage(output).transpose(2, 1, 0)


def arterial_entry(name):
    lower = name.lower()
    if any(word in lower for word in ('background', 'unknown', 'ventricle', 'vein', 'venous')):
        return False
    return any(word in lower for word in ('arter', 'choroidal', 'lenticulostriate',
                                         'thalamoperf', 'basilar', 'cerebellar'))


def analyze_contacts(vessels, avm, territories, affine, lut, min_contact_voxels=3,
                     min_support_voxels=10, min_path_mm=5., max_path_mm=30., min_outside_mm=3.):
    """One representative exterior route per territory, with explicit evidence categories."""
    if vessels.shape != avm.shape or vessels.shape != territories.shape:
        raise ValueError('All masks must share the raw TOF grid.')
    if not avm.any():
        raise ValueError('AVM mask has no foreground on the raw TOF grid.')
    inside = vessels & avm
    outside = vessels & ~avm
    # Strict voxel adjacency to actual vessel voxels inside AVM; no gap filling/dilation of AVM.
    contacts = outside & ndi.binary_dilation(inside, structure=CONNECTIVITY)
    points, graph, _ = build_vessel_graph(outside, affine)
    labels_at_nodes = territories[tuple(points.T)]
    contact_nodes = contacts[tuple(points.T)]
    euclidean = ndi.distance_transform_edt(~avm, sampling=nib.affines.voxel_sizes(affine))
    outside_distance = euclidean[tuple(points.T)]
    rows, routes = [], {}
    for label, entry in sorted(lut.items()):
        if label == 0:
            continue
        named = territories == label
        direct_count = int((named & contacts).sum())
        row = {'label': label, 'name': entry['name'], 'arterial_lut_entry': arterial_entry(entry['name']),
               'avm_overlap_voxels': int((named & avm).sum()),
               'avm_vessel_overlap_voxels': int((named & inside).sum()),
               'outside_vessel_voxels': int((named & outside).sum()),
               'direct_contact_voxels': direct_count, 'external_support_voxels': 0,
               'status': 'no_detected_contact', 'representative_path_mm': None,
               'unlabeled_path_fraction': None, 'path_file': None}
        if not row['arterial_lut_entry']:
            row['status'] = 'excluded_nonarterial_label'
            rows.append(row)
            continue
        # Other named territories cannot be used as a bridge into this territory.
        allowed = (labels_at_nodes == label) | (labels_at_nodes == 0)
        global_ids = np.flatnonzero(allowed)
        own_contacts = contact_nodes & (labels_at_nodes == label)
        starts = own_contacts if own_contacts.any() else contact_nodes & (labels_at_nodes == 0)
        start_local = np.flatnonzero(starts[global_ids])
        if row['avm_overlap_voxels']:
            row['status'] = 'avm_overlap_only'
        if direct_count:
            row['status'] = 'boundary_contact_insufficient_external_support'
        if start_local.size and np.any(labels_at_nodes[global_ids] == label):
            subgraph = graph[global_ids][:, global_ids]
            distances, previous, _ = dijkstra(subgraph, directed=False, indices=start_local,
                                              min_only=True, return_predecessors=True,
                                              limit=max_path_mm)
            support = ((labels_at_nodes[global_ids] == label) & np.isfinite(distances)
                       & (distances >= min_path_mm) & (outside_distance[global_ids] >= min_outside_mm))
            row['external_support_voxels'] = int(support.sum())
            if support.any() and not direct_count:
                row['status'] = 'connected_via_unlabeled_contact_only'
            if direct_count >= min_contact_voxels and support.sum() >= min_support_voxels:
                row['status'] = 'direct_contact_candidate'
                eligible = np.flatnonzero(support)
                index = int(eligible[np.argmax(distances[eligible])])
                chain = [index]
                while previous[index] >= 0:
                    index = int(previous[index]); chain.append(index)
                route = points[global_ids[np.asarray(chain)]]  # outside -> AVM boundary
                boundary = route[-1]
                neighbours = np.array([boundary + offset for offset in product((-1, 0, 1), repeat=3)])
                valid = np.all((neighbours >= 0) & (neighbours < vessels.shape), axis=1)
                neighbours = neighbours[valid]
                neighbours = neighbours[inside[tuple(neighbours.T)]]
                lengths = np.linalg.norm((neighbours - boundary) @ affine[:3, :3].T, axis=1)
                terminal = neighbours[np.argmin(lengths)]
                route = np.vstack([route, terminal])
                path_mm = np.linalg.norm(np.diff(route, axis=0) @ affine[:3, :3].T, axis=1).sum()
                row['representative_path_mm'] = float(path_mm)
                row['unlabeled_path_fraction'] = float(np.mean(territories[tuple(route[:-1].T)] == 0))
                row['path_file'] = f'candidate_path_{label:02d}.nii.gz'
                routes[label] = route
        rows.append(row)
    priority = {'direct_contact_candidate': 0, 'boundary_contact_insufficient_external_support': 1,
                'connected_via_unlabeled_contact_only': 2, 'avm_overlap_only': 3,
                'no_detected_contact': 4, 'excluded_nonarterial_label': 5}
    rows.sort(key=lambda row: (priority[row['status']], -row['direct_contact_voxels'], row['label']))
    return rows, routes, contacts


def preview_candidates(out, raw, avm, routes, lut):
    from PIL import Image, ImageDraw
    image = raw.max(axis=2).T
    grey = np.uint8(np.clip(image / np.percentile(raw[raw > 0], 99.9), 0, 1) * 255)
    rgb = np.repeat(grey[:, :, None], 3, axis=2)
    avm_projection = avm.any(axis=2).T
    outline = avm_projection & ~ndi.binary_erosion(avm_projection)
    rgb[outline] = [255, 40, 190]
    for label, route in routes.items():
        rgb[route[:, 1], route[:, 0]] = lut[label].get('rgba', [255, 220, 0, 255])[:3]
    canvas = Image.new('RGB', (rgb.shape[1] + 410, max(rgb.shape[0] + 45, 120 + len(routes) * 58)))
    canvas.paste(Image.fromarray(rgb), (0, 45))
    draw = ImageDraw.Draw(canvas)
    draw.text((8, 5), 'Candidate AVM-contacting routes; NOT confirmed feeders\nPink: AVM outline. Colored lines: geometric paths. MIP only.', fill='white')
    y = 55
    for label in routes:
        name = '\n'.join(textwrap.wrap(f'{label}: {lut[label]["name"]}', width=49))
        color = tuple(lut[label].get('rgba', [255, 220, 0, 255])[:3])
        draw.text((rgb.shape[1] + 12, y), name, fill=color)
        y += 58
    canvas.save(out / 'candidate_routes.png')


def write_summary(out, rows, routes):
    lines = ['# Candidate AVM-contacting territories', '',
             'These are geometric candidates from supplied masks, **not confirmed feeders**. '
             'Contact count is not confidence or flow contribution. Names come verbatim from the SegLUT.', '',
             '| ID | Territory name | Boundary voxels | External support voxels | Route mm |',
             '| --- | --- | ---: | ---: | ---: |']
    for row in rows:
        if row['status'] == 'direct_contact_candidate':
            lines.append(f'| {row["label"]} | {row["name"]} | {row["direct_contact_voxels"]} | '
                         f'{row["external_support_voxels"]} | {row["representative_path_mm"]:.2f} |')
    if not routes:
        lines.append('\nNo territories meet the configured contact/support criteria. This does not exclude feeders.')
    lines += ['', '## Other boundary-contact evidence', '',
              'These labels contact the AVM but do not meet the configured external-support criteria. '
              '**They are not ruled out as supplying territories.** Review the AVM extent, vessel continuity, '
              'territory assignments, and distance/count thresholds.', '',
              '| ID | Territory name | Boundary voxels | External support voxels |',
              '| --- | --- | ---: | ---: |']
    for row in rows:
        if row['status'] == 'boundary_contact_insufficient_external_support':
            lines.append(f'| {row["label"]} | {row["name"]} | {row["direct_contact_voxels"]} | '
                         f'{row["external_support_voxels"]} |')
    lines += ['', 'Open the original `tof.nii.gz` from the tracking folder as a Volume in 3D Slicer. '
              'Load `avm_tof.nii.gz`, `vessel_territories_tof.nii.gz`, and individual `candidate_path_XX.nii.gz` '
              'as Segmentations. Inspect the actual slices; `candidate_routes.png` is only a projection.', '',
              'Paths run from an exterior point to one adjacent vessel voxel inside the AVM mask for display; '
              'this ordering is not measured flow. See `territory_evidence.csv` and `report.json` for all labels, '
              'including overlap-only and insufficient-support findings.', '',
              'Feeder identity and direction need anatomical review and appropriate dynamic imaging. '
              '[TOF versus time-resolved MRA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5036458/).']
    (out / 'candidate_territories.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=Path('static/export_dca61f5'))
    parser.add_argument('--tracking-dir', type=Path, help='Completed raw-TOF tracking run; default vessel_assisted.')
    parser.add_argument('--out', type=Path, help='Default static/output/<export>/avm_candidates; must be empty.')
    parser.add_argument('--territory-mask', type=Path)
    parser.add_argument('--territory-lut', type=Path)
    parser.add_argument('--avm-mask', type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--alignment-transform', type=Path)
    group.add_argument('--masks-in-tof-space', action='store_true')
    parser.add_argument('--min-contact-voxels', type=int, default=3)
    parser.add_argument('--min-support-voxels', type=int, default=10)
    parser.add_argument('--min-path-mm', type=float, default=5)
    parser.add_argument('--max-path-mm', type=float, default=30)
    parser.add_argument('--min-outside-mm', type=float, default=3)
    args = parser.parse_args()
    if (args.min_contact_voxels < 1 or args.min_support_voxels < 1
            or not np.isfinite([args.min_path_mm, args.max_path_mm, args.min_outside_mm]).all()
            or not 0 < args.min_path_mm < args.max_path_mm or args.min_outside_mm <= 0):
        parser.error('Use positive counts/distances and min-path-mm < max-path-mm.')
    root = Path('static/output') / args.input.resolve().name
    args.tracking_dir = args.tracking_dir or root / 'vessel_assisted'
    args.out = args.out or root / 'avm_candidates'
    raw_path = args.tracking_dir / 'tof.nii.gz'
    if not raw_path.is_file() or not (args.tracking_dir / 'vessels.nii.gz').is_file():
        parser.error('Run test_assisted_tof.py first, or select a completed --tracking-dir.')
    raw_image = nib.load(raw_path)
    raw, affine = np.asarray(raw_image.dataobj), raw_image.affine
    vessel_image = nib.load(args.tracking_dir / 'vessels.nii.gz')
    vessel_data = np.asarray(vessel_image.dataobj)
    if (vessel_image.shape != raw.shape or not np.allclose(vessel_image.affine, affine)
            or not np.isin(vessel_data, [0, 1]).all()):
        parser.error('Tracking vessel mask must be binary and match the raw TOF grid.')
    vessels = vessel_data.astype(bool)
    territory_path = args.territory_mask or find_mask(args.input,
                        ('vessel_terrytory_mask.nii.gz', 'vessel_territory_mask.nii.gz'))
    avm_path = args.avm_mask or find_mask(args.input, ('avm_mask.nii.gz',))
    lut_path = args.territory_lut or territory_path.with_name(
                        territory_path.name.removesuffix('.nii.gz') + '_SegLUT.json')
    # SegLUT keys are actual voxel IDs; source_label may be a different atlas ID.
    lut = {int(key): value for key, value in json.loads(lut_path.read_text(encoding='utf-8'))['labels'].items()}
    transform, transform_info = get_mask_transform(args)
    reference = sitk.ReadImage(str(raw_path))
    territories = resample_labels(territory_path, reference, transform)
    avm = resample_labels(avm_path, reference, transform) > 0
    missing = set(np.unique(territories).tolist()) - set(lut) - {0}
    if missing:
        parser.error(f'Territory labels absent from the LUT: {sorted(missing)}')
    rows, routes, contacts = analyze_contacts(vessels, avm, territories, affine, lut,
        args.min_contact_voxels, args.min_support_voxels, args.min_path_mm,
        args.max_path_mm, args.min_outside_mm)
    if args.out.exists() and any(args.out.iterdir()):
        parser.error('Output folder must be empty; choose another --out.')
    args.out.mkdir(parents=True, exist_ok=True)
    for name, data, desc in [
        ('avm_tof', avm.astype(np.uint8), 'Imported AVM mask on raw TOF; not independently verified'),
        ('vessel_territories_tof', territories, 'Imported vessel territory IDs; named by supplied SegLUT'),
        ('avm_vessel_overlap', (avm & vessels).astype(np.uint8), 'Candidate vessel voxels inside supplied AVM mask'),
        ('avm_boundary_contacts', contacts.astype(np.uint8), 'Exterior vessel voxels adjacent to AVM vessel voxels'),
    ]:
        save_nifti(args.out / f'{name}.nii.gz', data, affine, desc)
    for label, route in routes.items():
        route_mask = np.zeros(raw.shape, np.uint8)
        route_mask[tuple(route.T)] = 1
        save_nifti(args.out / f'candidate_path_{label:02d}.nii.gz', route_mask, affine,
                   f'Territory {label} exterior contact route; NOT confirmed feeder or flow')
        world = nib.affines.apply_affine(affine, route)
        cumulative = np.r_[0, np.cumsum(np.linalg.norm(np.diff(world, axis=0), axis=1))]
        with (args.out / f'candidate_path_{label:02d}.csv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream)
            writer.writerow(['i', 'j', 'k', 'R_mm', 'A_mm', 'S_mm', 'path_mm', 'territory_id', 'inside_avm'])
            for point, xyz, distance in zip(route, world, cumulative):
                writer.writerow([*point, *xyz, distance, int(territories[tuple(point)]), int(avm[tuple(point)])])
    with (args.out / 'territory_evidence.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else ['label', 'name', 'status'])
        writer.writeheader(); writer.writerows(rows)
    report = {
        'meaning': 'Candidate AVM-contacting territories only. No confirmed feeder, artery/vein, or flow classification.',
        'sources': {'raw_tof': str(raw_path), 'vessels': str(args.tracking_dir / 'vessels.nii.gz'),
                    'avm': str(avm_path), 'territories': str(territory_path), 'lut': str(lut_path)},
        'transform': transform_info, 'shape_ijk': list(raw.shape),
        'avm_voxels': int(avm.sum()), 'avm_vessel_voxels': int((avm & vessels).sum()),
        'boundary_contact_voxels': int(contacts.sum()),
        'unlabeled_boundary_contact_voxels': int((contacts & (territories == 0)).sum()),
        'parameters': {key: str(value) if isinstance(value, Path) else value for key, value in vars(args).items()},
        'criteria': 'Direct named exterior contacts plus supported extension outside AVM. No interior shortcuts or cross-territory bridges.',
        'sort_order': 'Evidence category, then contact voxel count; NOT probability or flow contribution.',
        'limitations': ['Masks and anatomical territory names may be wrong.',
                        'A contacting route can be an artery, draining vein, or false segmentation connection.',
                        'No route may mean limited coverage, signal loss, segmentation gaps, or search limits.',
                        'One representative route per territory; multiple true feeders per territory are possible.',
                        'Atlas territory names do not establish a vessel parent artery or direct/en-passage supply.'],
        'territories': rows,
    }
    (args.out / 'report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    write_summary(args.out, rows, routes)
    preview_candidates(args.out, raw, avm, routes, lut)
    for row in rows:
        if row['status'] == 'direct_contact_candidate':
            print(f'{row["label"]}: {row["name"]} | contacts={row["direct_contact_voxels"]}, '
                  f'external support={row["external_support_voxels"]}')
    print(f'Done: {args.out.resolve()} ({len(routes)} candidate territories; not confirmed feeders)')


if __name__ == '__main__':
    main()
