"""Geometry/intensity and graph correctness checks; these do not validate clinical accuracy."""
import tempfile
import unittest
import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pydicom
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian, MRImageStorage, generate_uid

from track_tof import convert_series, geometric_distances, save_nifti, segment, select_point


class TrackingTests(unittest.TestCase):
    def test_oblique_order_spacing_rescale_and_ras(self):
        # Oblique slices, unequal row/column spacing, reverse input order,
        # fractional modality scaling: exposes transposes and quantization.
        with tempfile.TemporaryDirectory() as temp:
            entries = []
            root = np.sqrt(0.5)
            xdir = np.array([root, 0, root])
            ydir = np.array([0, 1, 0])
            normal = np.cross(xdir, ydir)
            origin = np.array([10, 20, 30])
            arrays = []
            for k in range(3):
                meta = FileMetaDataset()
                meta.TransferSyntaxUID = ExplicitVRLittleEndian
                meta.MediaStorageSOPClassUID = MRImageStorage
                meta.MediaStorageSOPInstanceUID = generate_uid()
                path = Path(temp) / f'{k}.dcm'
                ds = FileDataset(str(path), {}, file_meta=meta, preamble=b'\0' * 128)
                ds.SOPClassUID = meta.MediaStorageSOPClassUID
                ds.SOPInstanceUID = meta.MediaStorageSOPInstanceUID
                ds.Modality = 'MR'
                ds.Rows, ds.Columns = 2, 3
                ds.ImageOrientationPatient = [*xdir, *ydir]
                ds.ImagePositionPatient = list(origin + normal * 2.5 * k)
                ds.PixelSpacing = [0.7, 0.4]
                ds.SpacingBetweenSlices = 2.5
                ds.PhotometricInterpretation = 'MONOCHROME2'
                ds.SamplesPerPixel = 1
                ds.BitsAllocated = ds.BitsStored = 16
                ds.HighBit = 15
                ds.PixelRepresentation = 0
                ds.RescaleSlope, ds.RescaleIntercept = 0.5, -2
                pixels = np.arange(6, dtype=np.uint16).reshape(2, 3) + k * 1000
                arrays.append(pixels)
                ds.PixelData = pixels.tobytes()
                ds.save_as(path)
                entries.append((path, pydicom.dcmread(path, stop_before_pixels=True)))
            raw, affine = convert_series(entries[::-1])
            self.assertEqual(raw.shape, (3, 2, 3))
            for k in range(3):
                np.testing.assert_array_equal(raw[:, :, k], arrays[k].T * 0.5 - 2)
            world_lps = origin + xdir * 0.4 * 2 + ydir * 0.7 + normal * 2.5 * 2
            np.testing.assert_allclose(nib.affines.apply_affine(affine, [2, 1, 2]),
                                       world_lps * [-1, -1, 1])
            outfile = Path(temp) / 'raw.nii.gz'
            save_nifti(outfile, raw, affine, 'test')
            saved = nib.load(outfile)
            np.testing.assert_array_equal(np.asarray(saved.dataobj), raw)
            np.testing.assert_allclose(saved.affine, affine, atol=1e-5)
            with self.assertRaisesRegex(ValueError, 'Duplicate'):
                convert_series(entries + entries[:1])
            with self.assertRaisesRegex(ValueError, 'SpacingBetweenSlices'):
                convert_series(entries[::2])

    def test_hysteresis_requires_bright_seed_and_size(self):
        volume = np.zeros((10, 10, 10), np.float32)
        volume[1:5, 1, 1] = [200, 100, 100, 100]
        volume[7:9, 7, 7] = 100  # no high-intensity seed
        volume[7, 1, 7] = 200  # isolated noise
        mask, _ = segment(volume, low=90, high=150, min_voxels=3)
        self.assertEqual(int(mask.sum()), 4)
        self.assertTrue(mask[4, 1, 1])

    def test_graph_uses_mm_respects_gaps_and_traces_predecessors(self):
        mask = np.zeros((5, 5, 5), bool)
        mask[1, 1, 0:3] = True
        mask[2, 2, 3] = True
        mask[4, 4, 0] = True  # disconnected
        affine = np.diag([0.5, 0.7, 2., 1.])
        points, distances, previous, ids = geometric_distances(mask, affine, (1, 1, 0))
        target_id = ids[2, 2, 3]
        self.assertAlmostEqual(distances[target_id], 4 + np.sqrt(0.5**2 + 0.7**2 + 2**2))
        self.assertTrue(np.isinf(distances[ids[4, 4, 0]]))
        path = [int(target_id)]
        while previous[path[-1]] >= 0:
            path.append(int(previous[path[-1]]))
        np.testing.assert_array_equal(points[path[-1]], [1, 1, 0])
        self.assertEqual(len(path), 4)
        ras = nib.affines.apply_affine(affine, [1, 1, 0])
        point, snap = select_point(mask, affine, ras, 0)
        self.assertEqual(point, (1, 1, 0))
        self.assertEqual(snap, 0)
        with self.assertRaisesRegex(ValueError, 'outside'):
            select_point(mask, affine, [-50, 0, 0], 2)
        with self.assertRaisesRegex(ValueError, 'No candidate vessel'):
            select_point(mask, affine, [0, 0, 0], 0.1)

    def test_roi_restricts_threshold_population_and_connectivity(self):
        volume = np.full((9, 9, 9), 10000, np.float32)
        roi = np.zeros(volume.shape, bool)
        roi[2:6, 2, 2] = True
        volume[roi] = [200, 100, 100, 100]
        mask, info = segment(volume, low_percentile=1, high_percentile=99,
                             min_voxels=3, roi=roi)
        np.testing.assert_array_equal(mask, roi)
        self.assertLess(info['high'], 201)  # exterior bright tissue cannot set the threshold
        # An exterior bridge must not connect an interior low-only island to a seed.
        roi[7, 2, 2] = True
        volume[7, 2, 2] = 100
        mask, _ = segment(volume, low=90, high=150, min_voxels=1, roi=roi)
        self.assertFalse(mask[7, 2, 2])
        self.assertFalse(mask[6, 2, 2])

    def test_mask_resampling_labels_and_inverse_transform(self):
        import SimpleITK as sitk
        from test_segment_tof import resample_selected_labels
        with tempfile.TemporaryDirectory() as temp:
            values = np.zeros((5, 5, 5), np.uint8)
            values[2, 2, 2] = 1
            values[2, 1, 4] = 2  # DKT foreground, but not brain class 1
            values[2, 4, 2] = 9  # named background in this test atlas LUT
            image = sitk.GetImageFromArray(values)
            image.SetSpacing((2., 2., 2.))
            image.SetOrigin((-2., 0., 0.))
            path = Path(temp) / 'atlas.nii.gz'
            sitk.WriteImage(image, str(path))
            path.with_name('atlas_SegLUT.json').write_text(
                json.dumps({'labels': {'0': {'name': 'Unknown'}, '9': {'name': 'BG'}}}))
            reference = sitk.Image([9, 9, 5], sitk.sitkUInt8)
            reference.SetOrigin((8., 0., 0.))
            reference.SetDirection((-1., 0., 0., 0., 1., 0., 0., 0., 1.))
            reference.SetSpacing((1., 1., 2.))
            registration = sitk.TranslationTransform(3, (1., 0., 0.))
            brain, _ = resample_selected_labels(path, reference, registration.GetInverse(), brain=True)
            atlas, info = resample_selected_labels(path, reference, registration.GetInverse())
            self.assertEqual(brain.shape, (9, 9, 5))
            self.assertTrue(brain[5, 4, 2])  # source LPS x=2 -> raw x=3 -> flipped index=5
            self.assertFalse(brain[1, 2, 2])
            self.assertTrue(atlas[1, 2, 2])  # class 2 is kept in atlas
            self.assertFalse(atlas[5, 8, 2])  # named background excluded
            self.assertEqual(info['excluded_labels'], [0, 9])
            self.assertFalse(atlas[0, 0, 0])
            self.assertTrue((brain | atlas)[1, 2, 2])

    def test_dilation_uses_physical_mm(self):
        from test_segment_tof import dilate_mm
        mask = np.zeros((13, 9, 5), bool)
        mask[6, 4, 2] = True
        margin = dilate_mm(mask, [0.5, 1., 3.], 2.)
        self.assertTrue(margin[10, 4, 2])  # four x voxels = 2 mm
        self.assertTrue(margin[6, 6, 2])   # two y voxels = 2 mm
        self.assertFalse(margin[6, 4, 3])  # one z voxel = 3 mm
        self.assertFalse(margin[10, 6, 2])  # diagonal outside Euclidean radius
        np.testing.assert_array_equal(dilate_mm(mask, [0.5, 1., 3.], 0), mask)

    def test_imperfect_prior_requires_signal_and_connection(self):
        from test_assisted_tof import assisted_segment, window_image
        raw = np.full((24, 24, 24), 10, np.float32)
        roi = np.ones(raw.shape, bool)
        prior = np.zeros(raw.shape, bool)
        raw[5, 5, 5] = 200
        raw[6:9, 5, 5] = 60  # weak branch requires prior assistance
        prior[6:10, 5, 5] = True  # includes a bad voxel with background intensity
        prior[18:20, 18:20, 18:20] = True  # erroneous background patch
        raw[15, 5, 5] = 60
        prior[15, 5, 5] = True  # plausible weak signal, but no strong connected core
        raw[5, 15, 5] = 200  # true strong evidence absent from prior
        raw[0, 0, 0] = 300
        roi[0, 0, 0] = False
        before = raw.copy()
        refined, _, _, weight = assisted_segment(
            raw, roi, prior, [0.5, 1., 1.5], 80, 100, 40, min_voxels=1)
        self.assertTrue(refined[8, 5, 5])
        self.assertFalse(refined[9, 5, 5])
        self.assertFalse(refined[18:20, 18:20, 18:20].any())
        self.assertFalse(refined[15, 5, 5])
        self.assertTrue(refined[5, 15, 5])
        self.assertFalse(refined[0, 0, 0])
        self.assertEqual(weight[14, 5, 5], 0.5)  # 0.5 mm from isolated prior
        self.assertEqual(weight[13, 5, 5], 0)  # 1 mm from prior
        window_image(raw, roi, center=100, width=100)
        window_image(raw, roi, center=30, width=20)
        np.testing.assert_array_equal(raw, before)
        repeated, _, _, _ = assisted_segment(
            raw, roi, prior, [0.5, 1., 1.5], 80, 100, 40, min_voxels=1)
        np.testing.assert_array_equal(repeated, refined)

    def test_window_is_display_only_and_has_explicit_units(self):
        from test_assisted_tof import window_image
        raw = np.array([0, 50, 100, 150, 200], dtype=np.float32).reshape(5, 1, 1)
        roi = np.ones(raw.shape, bool)
        display, settings = window_image(raw, roi, center=100, width=100)
        np.testing.assert_array_equal(display[:, 0, 0], [0, 0, 0.5, 1, 1])
        np.testing.assert_array_equal(raw[:, 0, 0], [0, 50, 100, 150, 200])
        self.assertEqual(settings['lower'], 50)
        self.assertEqual(settings['upper'], 150)
        with self.assertRaises(ValueError):
            window_image(raw, roi, center=100)
        with self.assertRaises(ValueError):
            window_image(raw, roi, center=100, width=0)

    def test_avm_routes_do_not_cross_other_territories_or_avm_interior(self):
        from analyze_avm_feeders import analyze_contacts
        vessels = np.zeros((24, 7, 7), bool)
        vessels[1:22, 3, 3] = True
        avm = np.zeros(vessels.shape, bool)
        avm[1:5, 2:5, 2:5] = True
        territories = np.zeros(vessels.shape, np.uint16)
        territories[5:11, 3, 3] = 1
        territories[11:22, 3, 3] = 2  # reachable only through another named territory
        territories[2:4, 3, 3] = 3  # AVM overlap alone cannot establish a candidate
        territories[4, 3, 3] = 31
        lut = {1: {'name': 'Anterior cerebral artery left', 'source_label': 100},
               2: {'name': 'Anterior cerebral artery right'},
               3: {'name': 'Basilar right'}, 31: {'name': 'Lateral ventricle right'}}
        rows, routes, contacts = analyze_contacts(
            vessels, avm, territories, np.diag([0.5, 1., 1.5, 1.]), lut,
            min_contact_voxels=1, min_support_voxels=1, min_path_mm=1,
            max_path_mm=10, min_outside_mm=0.5)
        by_id = {row['label']: row for row in rows}
        self.assertEqual(set(routes), {1})
        self.assertEqual(by_id[3]['status'], 'avm_overlap_only')
        self.assertEqual(by_id[31]['status'], 'excluded_nonarterial_label')
        self.assertEqual(by_id[2]['external_support_voxels'], 0)
        path = routes[1]
        self.assertTrue(vessels[tuple(path.T)].all())
        self.assertFalse(avm[tuple(path[:-1].T)].any())
        self.assertTrue(avm[tuple(path[-1])])
        self.assertTrue(contacts[tuple(path[-2])])
        self.assertTrue((territories[tuple(path[:-1].T)] == 1).all())

    def test_avm_mask_does_not_fill_a_vessel_gap(self):
        from analyze_avm_feeders import analyze_contacts
        vessels = np.zeros((16, 5, 5), bool)
        vessels[1:5, 2, 2] = True
        vessels[6:14, 2, 2] = True  # gap at x=5
        avm = np.zeros(vessels.shape, bool)
        avm[:6] = True  # includes gap, but cannot turn gap into vessel evidence
        territories = vessels.astype(np.uint16)
        rows, routes, contacts = analyze_contacts(vessels, avm, territories, np.eye(4),
            {1: {'name': 'Posterior cerebral artery right'}}, min_contact_voxels=1,
            min_support_voxels=1, min_path_mm=1, max_path_mm=10, min_outside_mm=1)
        self.assertFalse(contacts.any())
        self.assertFalse(routes)
        self.assertEqual(rows[0]['status'], 'avm_overlap_only')

    def test_territory_resampling_keeps_original_integer_ids(self):
        import SimpleITK as sitk
        from analyze_avm_feeders import resample_labels
        with tempfile.TemporaryDirectory() as temp:
            original = np.array([0, 18, 22, 31], np.uint16).reshape(1, 1, 4)
            path = Path(temp) / 'territory.nii.gz'
            sitk.WriteImage(sitk.GetImageFromArray(original), str(path))
            reference = sitk.Image([13, 1, 1], sitk.sitkUInt16)
            reference.SetSpacing((0.25, 1., 1.))
            sampled = resample_labels(path, reference, sitk.Transform(3, sitk.sitkIdentity))
            self.assertEqual(sampled.shape, (13, 1, 1))
            np.testing.assert_array_equal(sampled[::4, 0, 0], original.ravel())
            self.assertTrue(np.isin(sampled, [0, 18, 22, 31]).all())


if __name__ == '__main__':
    unittest.main()
