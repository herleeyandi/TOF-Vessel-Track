"""Geometry/intensity and graph correctness checks; these do not validate clinical accuracy."""
import tempfile
import unittest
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


if __name__ == '__main__':
    unittest.main()
