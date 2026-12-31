import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from fastapi import HTTPException
from fastapi.testclient import TestClient
import nibabel as nib
import numpy as np

from backend import app as api
from track_tof import save_nifti


class ApiTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.static = Path(self.temp.name)
        self.export = self.static / 'export_test'
        (self.export / 'dicoms').mkdir(parents=True)
        self.run = self.static / 'output/export_test/unmasked'
        self.run.mkdir(parents=True)
        affine = np.diag([-1., -1., 1.5, 1.])
        raw = np.arange(8 * 8 * 4, dtype=np.float32).reshape(8, 8, 4)
        mask = (raw > 200).astype(np.uint8)
        save_nifti(self.run / 'tof.nii.gz', raw, affine, 'test')
        save_nifti(self.run / 'vessels.nii.gz', mask, affine, 'test')
        save_nifti(self.run / 'propagation_steps.nii.gz', np.stack([mask * 0, mask], -1), affine, 'test')
        (self.run / 'report.json').write_text('{"raw_intensity_range":[0,255],"propagation_distance_levels_mm":[0,10]}')
        self.patches = [patch.object(api, 'STATIC', self.static), patch.object(api, 'OUTPUT', self.static / 'output'),
                        patch.dict(os.environ, {'VIEWER_API_TOKEN': 'test-access'})]
        for item in self.patches: item.start()
        self.client = TestClient(api.app)
        self.headers = {'X-Viewer-Token': 'test-access'}

    def tearDown(self):
        for item in self.patches: item.stop()
        self.temp.cleanup()

    def test_catalog_manifest_and_asset_delivery(self):
        with patch.object(api, 'confined', side_effect=lambda p, root=None: safe_path(p, root or self.static)):
            catalog = self.client.get('/api/experiments', headers=self.headers).json()
            self.assertEqual(catalog['experiments'][0]['algorithms'], ['unmasked'])
            response = self.client.get('/api/experiments/export_test/runs/unmasked/manifest', headers=self.headers)
            self.assertEqual(response.status_code, 200)
            data = response.json()
            self.assertEqual(data['frames'], 2)
            self.assertEqual([l['id'] for l in data['layers']], ['tof', 'vessels', 'flow'])
            file_response = self.client.get(data['layers'][0]['url'], headers=self.headers)
            self.assertEqual(file_response.status_code, 200)
            self.assertEqual(file_response.content, (self.run / 'tof.nii.gz').read_bytes())

    def test_access_control_and_path_confinement(self):
        self.assertEqual(self.client.get('/api/health').status_code, 200)
        self.assertEqual(self.client.get('/api/experiments').status_code, 403)
        self.assertEqual(self.client.get('/api/experiments', headers={'X-Viewer-Token': 'wrong'}).status_code, 403)
        with self.assertRaises(HTTPException): api.confined(self.static / '../outside', self.static)
        with self.assertRaises(HTTPException): api.identifier('../outside')

    def test_folder_upload_preserves_structure_rejects_traversal(self):
        response = self.client.post('/api/import', headers=self.headers, files=[
            ('files', ('sample/dicoms/slice.dcm', b'dicom test bytes', 'application/octet-stream')),
            ('files', ('sample/process/config.json', b'{}', 'application/json'))])
        self.assertEqual(response.status_code, 200)
        root = self.static / response.json()['experiment']
        self.assertEqual((root / 'dicoms/slice.dcm').read_bytes(), b'dicom test bytes')
        invalid = self.client.post('/api/import', headers=self.headers,
            files=[('files', ('sample/../../outside', b'bad', 'application/octet-stream'))])
        self.assertEqual(invalid.status_code, 400)

    def test_compute_rejects_unavailable_algorithms_and_invalid_parameters(self):
        with patch.object(api, 'experiment_path', return_value=self.export):
            r = self.client.post('/api/jobs', headers=self.headers,
                                json={'experiment': 'export_test', 'algorithm': 'territory'})
            self.assertEqual(r.status_code, 400)
        r = self.client.post('/api/jobs', headers=self.headers,
                            json={'experiment': 'export_test', 'frames': 0})
        self.assertEqual(r.status_code, 422)


def safe_path(path, root):
    result = Path(path).resolve()
    if not result.is_relative_to(root.resolve()): raise HTTPException(400, 'Outside workspace')
    return result


if __name__ == '__main__':
    unittest.main()
