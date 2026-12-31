"""Local workstation API. All data and generated files stay in this repository's static/ tree."""
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import subprocess
import sys
import threading
import uuid
from urllib.parse import quote

import nibabel as nib
import numpy as np
import SimpleITK as sitk
from fastapi import FastAPI, HTTPException, Request, UploadFile, File
from fastapi.responses import FileResponse, JSONResponse
from pydantic import BaseModel, Field

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from analyze_avm_feeders import resample_labels
from track_tof import save_nifti

STATIC = ROOT / 'static'
OUTPUT = STATIC / 'output'
ALGORITHMS = [
    {'id': 'territory', 'name': 'Territory-assisted + AVM candidates', 'description': 'Refined vessels, propagation, and candidate territory connections'},
    {'id': 'assisted', 'name': 'Vessel-prior assisted', 'description': 'Brain region + vessel prior + local contrast'},
    {'id': 'brain', 'name': 'Brain-restricted', 'description': 'Brain class 1 OR DKT, with a physical margin'},
    {'id': 'unmasked', 'name': 'Raw TOF baseline', 'description': 'Intensity hysteresis and geometric propagation'},
]
app = FastAPI(title='TOF Vessel Studio', docs_url=None, redoc_url=None)
jobs = {}
job_lock = threading.Lock()
cache_lock = threading.Lock()


@app.middleware('http')
async def local_token(request: Request, call_next):
    expected = os.environ.get('VIEWER_API_TOKEN', '')
    if request.url.path != '/api/health' and expected:
        if not secrets.compare_digest(request.headers.get('x-viewer-token', ''), expected):
            return JSONResponse({'detail': 'Viewer access token required.'}, status_code=403)
    response = await call_next(request)
    response.headers['Cache-Control'] = 'no-store'
    return response


def confined(path, root=STATIC):
    resolved = Path(path).resolve()
    if not resolved.is_relative_to(root.resolve()):
        raise HTTPException(400, 'Path must stay inside the experiment workspace.')
    return resolved


def identifier(value):
    if not re.fullmatch(r'[A-Za-z0-9_-]+', value):
        raise HTTPException(400, 'Invalid experiment or run identifier.')
    return value


def experiment_path(name):
    path = confined(STATIC / identifier(name))
    if not path.is_dir() or not (path / 'dicoms').is_dir():
        raise HTTPException(404, 'Export folder not found.')
    return path


def read_json(path, default=None):
    try:
        return json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {} if default is None else default


def asset_url(path):
    return '/api/files/' + quote(confined(path).relative_to(STATIC.resolve()).as_posix(), safe='/')


def report_kind(report):
    if 'territories' in report:
        return 'territory'
    if 'prior_source' in report.get('segmentation', {}):
        return 'assisted'
    return 'brain' if report.get('region_of_interest') else 'unmasked'


def runs_for(name):
    parent = OUTPUT / name
    runs = []
    if parent.is_dir():
        for path in parent.iterdir():
            if path.name.startswith('.') or not (path / 'report.json').is_file():
                continue
            report = read_json(path / 'report.json')
            runs.append({'id': path.name, 'algorithm': report_kind(report),
                         'modified': (path / 'report.json').stat().st_mtime})
    return sorted(runs, key=lambda r: (r['algorithm'] == 'territory', r['modified']), reverse=True)


def mask_file(export, *names):
    for folder in ['nii/segmentation', 'process/segmentation']:
        for name in names:
            candidate = export / folder / name
            if candidate.is_file():
                return candidate
    return None


@app.get('/api/health')
def health():
    return {'service': 'tof-vessel-studio', 'python': sys.executable, 'workspace': str(ROOT)}


@app.get('/api/experiments')
def experiments():
    items = []
    for path in sorted(STATIC.iterdir()):
        if path.is_dir() and (path / 'dicoms').is_dir() and re.fullmatch(r'[A-Za-z0-9_-]+', path.name):
            has_brain = bool(mask_file(path, 'brain_mask.nii.gz') and mask_file(path, 'match_dkt_basic.nii.gz', 'match_basic_dkt.nii.gz'))
            available = ['unmasked']
            if has_brain:
                available.append('brain')
                if mask_file(path, 'vessel_mask.nii.gz'):
                    available.append('assisted')
                    if mask_file(path, 'avm_mask.nii.gz') and mask_file(path, 'vessel_terrytory_mask.nii.gz', 'vessel_territory_mask.nii.gz'):
                        available.append('territory')
            items.append({'id': path.name, 'name': path.name, 'runs': runs_for(path.name), 'algorithms': available})
    territory_runs = [(r['modified'], e['id']) for e in items for r in e['runs'] if r['algorithm'] == 'territory']
    preferred = max(territory_runs)[1] if territory_runs else None
    return {'experiments': items, 'algorithms': ALGORITHMS, 'default_experiment': preferred or (items[0]['id'] if items else None)}


def label_entries(path, values, binary=False, title='', color=None):
    lut_path = path.with_name(path.name.removesuffix('.nii.gz') + '_SegLUT.json')
    lut = read_json(lut_path).get('labels', {})
    labels = []
    for value in np.unique(values):
        value = int(value)
        if value == 0:
            continue
        entry = lut.get(str(value), {})
        fallback = [70 + value * 43 % 170, 80 + value * 71 % 160, 95 + value * 37 % 150, 255]
        labels.append({'id': value, 'name': title if binary else entry.get('name', f'Label {value}'),
                       'rgba': color or entry.get('rgba', fallback)})
    return labels


def aligned_layer(export, source, raw_path, cache_dir, name, binary=False):
    transform_path = export / 'nii/allign/transform/tof.tfm'
    if not transform_path.is_file():
        raise ValueError(f'{name}: missing saved registration; overlay was not guessed.')
    signature = '|'.join(f'{p.resolve()}:{p.stat().st_mtime_ns}:{p.stat().st_size}' for p in [source, raw_path, transform_path])
    digest = hashlib.sha256((signature + str(binary)).encode()).hexdigest()[:16]
    target = cache_dir / f'{name}_{digest}.nii.gz'
    with cache_lock:
        if not target.exists():
            reference = sitk.ReadImage(str(raw_path))
            transform = sitk.ReadTransform(str(transform_path)).GetInverse()
            values = resample_labels(source, reference, transform)
            if binary:
                values = (values > 0).astype(np.uint8)
            cache_dir.mkdir(parents=True, exist_ok=True)
            save_nifti(target, values, nib.load(raw_path).affine, 'Viewer label overlay resampled to raw TOF; nearest neighbour')
    return target


@app.get('/api/experiments/{name}/runs/{run}/manifest')
def manifest(name: str, run: str):
    export = experiment_path(name)
    run_dir = confined(OUTPUT / name / identifier(run))
    report_path = run_dir / 'report.json'
    if not report_path.is_file():
        raise HTTPException(404, 'Completed run not found.')
    report = read_json(report_path)
    kind = report_kind(report)
    tracking_dir = run_dir
    if kind == 'territory':
        tracking_dir = confined(ROOT / report['sources']['raw_tof']).parent
        if not tracking_dir.is_relative_to((OUTPUT / name).resolve()):
            raise HTTPException(400, 'Candidate report refers to another experiment.')
    tracking_report = read_json(tracking_dir / 'report.json')
    raw_path = tracking_dir / 'tof.nii.gz'
    if not raw_path.is_file():
        raise HTTPException(404, 'Raw TOF for this run is missing.')
    raw_image = nib.load(raw_path)
    shape = raw_image.shape
    spacing = raw_image.header.get_zooms()[:3]
    seg = tracking_report.get('segmentation', {})
    window = seg.get('display_window') or {}
    ranges = tracking_report.get('raw_intensity_range', [0, 365])
    layers = []
    warnings = []
    base = tracking_dir / 'tof_brain.nii.gz'
    if not base.is_file():
        base = raw_path

    def add(layer_id, title, path, color=None, opacity=0.5, visible=False, binary=True, label_source=None, frames=1):
        im = nib.load(path)
        if im.shape[:3] != shape or not np.allclose(im.affine, raw_image.affine, atol=1e-4):
            warnings.append(f'{title}: grid mismatch; layer skipped.')
            return
        labels = []
        if layer_id not in ('tof', 'flow'):
            labels = label_entries(label_source or path, np.asarray(im.dataobj), binary, title, color)
        elif layer_id == 'flow':
            labels = [{'id': 1, 'name': 'Reached vessel', 'rgba': [255, 100, 30, 255]}]
        layers.append({'id': layer_id, 'name': title, 'url': asset_url(path), 'opacity': opacity,
                       'visible': visible, 'labels': labels, 'frames': frames,
                       'color': color or [160, 140, 255, 255], 'kind': 'scalar' if layer_id == 'tof' else 'labels'})

    add('tof', 'TOF anatomy', base, opacity=0.16, visible=True)
    if (tracking_dir / 'vessels.nii.gz').exists():
        add('vessels', 'Refined vessels', tracking_dir / 'vessels.nii.gz', [75, 220, 230, 255], 0.24, True)
    cache_dir = OUTPUT / name / '.viewer_cache' / run
    specifications = [
        ('atlas', 'DKT atlas', ('match_dkt_basic.nii.gz', 'match_basic_dkt.nii.gz'), False, None, 0.22),
        ('territory', 'Arterial territories', ('match_arterial_basic.nii.gz',), False, None, 0.3),
        ('vessel_territory', 'Vessel territories', ('vessel_terrytory_mask.nii.gz', 'vessel_territory_mask.nii.gz'), False, None, 0.65),
        ('avm', 'AVM', ('avm_mask.nii.gz',), True, [255, 75, 163, 255], 0.28),
    ]
    for layer_id, title, names, binary, color, opacity in specifications:
        source = mask_file(export, *names)
        if source:
            try:
                target = aligned_layer(export, source, raw_path, cache_dir, layer_id, binary)
                add(layer_id, title, target, color, opacity, layer_id == 'avm', binary, source)
            except (ValueError, RuntimeError) as exc:
                warnings.append(str(exc))
    if kind == 'territory':
        for row in report.get('territories', []):
            if row.get('path_file'):
                path = confined(run_dir / row['path_file'])
                if path.is_file():
                    add(f'path_{row["label"]}', f'Path {row["label"]} · {row["name"]}', path,
                        [255, 220, 85, 255], 0.9, False)
    frame_path = tracking_dir / 'propagation_steps.nii.gz'
    frames = 0
    if frame_path.is_file():
        frame_image = nib.load(frame_path)
        frames = frame_image.shape[3] if len(frame_image.shape) == 4 else 1
        add('flow', 'Propagation', frame_path, [255, 100, 30, 255], 1., True, frames=frames)
    return {'experiment': name, 'run': run, 'algorithm': kind, 'layers': layers,
            'shape': list(shape), 'spacing': [float(x) for x in spacing], 'range': ranges,
            'window': {'center': window.get('center', 108.5), 'width': window.get('width', 111)},
            'frames': frames, 'distance_levels': tracking_report.get('propagation_distance_levels_mm', []),
            'seed_ras': tracking_report.get('seed_ras_mm'), 'seed_mode': tracking_report.get('seed_mode'),
            'candidate_territories': report.get('territories', []), 'warnings': warnings,
            'report_url': asset_url(report_path), 'meaning': 'Geometric propagation · steps are not seconds'}


@app.get('/api/files/{file_path:path}')
def files(file_path: str):
    path = confined(STATIC / file_path)
    if not path.is_file() or not any(path.name.endswith(ext) for ext in ('.nii.gz', '.nii', '.png', '.gif', '.json', '.csv', '.md')):
        raise HTTPException(404, 'Viewer asset not found.')
    media = 'application/octet-stream' if path.name.endswith(('.nii.gz', '.nii')) else None
    return FileResponse(path, media_type=media)


@app.post('/api/import')
async def import_export(files: list[UploadFile] = File(...)):
    if not files or len(files) > 10000:
        raise HTTPException(400, 'Choose one exported experiment folder (at most 10,000 files).')
    paths = []
    for file in files:
        relative = PurePosixPath((file.filename or '').replace('\\', '/'))
        if relative.is_absolute() or '..' in relative.parts or len(relative.parts) < 2 or ':' in str(relative):
            raise HTTPException(400, 'Upload requires relative paths from one export folder.')
        paths.append(relative)
    if len({p.parts[0] for p in paths}) != 1:
        raise HTTPException(400, 'Choose exactly one export folder.')
    name = re.sub(r'[^A-Za-z0-9_-]', '_', paths[0].parts[0])[:70] or 'export'
    name = name + '_' + uuid.uuid4().hex[:8]
    destination = STATIC / name
    if not any(p.parts[1] == 'dicoms' for p in paths):
        raise HTTPException(400, 'Folder must include dicoms/ from the web export.')
    written = set()
    total = 0
    for file, relative in zip(files, paths):
        path = confined(destination.joinpath(*relative.parts[1:]), destination)
        if path in written:
            raise HTTPException(400, 'Duplicate file paths in upload.')
        written.add(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('wb') as target:
            while chunk := await file.read(1024 * 1024):
                total += len(chunk)
                if total > 8 * 1024**3:
                    raise HTTPException(413, 'Export exceeds the 8 GB import limit.')
                target.write(chunk)
        await file.close()
    return {'experiment': name, 'files': len(files), 'bytes': total}


class ComputeRequest(BaseModel):
    experiment: str
    algorithm: str = 'territory'
    frames: int = Field(default=24, ge=2, le=60)
    margin_mm: float = Field(default=2, ge=0, le=10, allow_inf_nan=False)
    contrast_sigma: float = Field(default=2.5, gt=0, le=10, allow_inf_nan=False)


def run_job(job_id, payload):
    job = jobs[job_id]
    export = experiment_path(payload.experiment)
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S') + '_' + job_id[:6]
    parent = OUTPUT / payload.experiment
    segmentation_run = ('assisted' if payload.algorithm == 'territory' else payload.algorithm) + '_' + stamp
    target = parent / segmentation_run
    script = {'unmasked': 'track_tof.py', 'brain': 'test_segment_tof.py',
              'assisted': 'test_assisted_tof.py', 'territory': 'test_assisted_tof.py'}[payload.algorithm]
    command = [sys.executable, '-u', str(ROOT / script), '--out', str(target), '--frames', str(payload.frames)]
    if payload.algorithm == 'unmasked':
        command += ['--dicoms', str(export / 'dicoms')]
    else:
        command += ['--input', str(export), '--margin-mm', str(payload.margin_mm)]
        if payload.algorithm in ('assisted', 'territory'):
            command += ['--contrast-sigma', str(payload.contrast_sigma)]
    commands = [command]
    final_run = segmentation_run
    if payload.algorithm == 'territory':
        final_run = 'territory_' + stamp
        commands.append([sys.executable, '-u', str(ROOT / 'analyze_avm_feeders.py'), '--input', str(export),
                         '--tracking-dir', str(target), '--out', str(parent / final_run)])
    try:
        job.update(status='running', progress=5)
        for i, command in enumerate(commands):
            job['stage'] = 'Computing vessels and propagation' if i == 0 else 'Analyzing AVM territory contacts'
            job['progress'] = 8 if i == 0 else 75
            with subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  text=True, encoding='utf-8', errors='replace',
                                  creationflags=subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0) as process:
                for line in process.stdout:
                    job['log'] = (job['log'] + [line.rstrip()])[-40:]
                    if 'Segmentation:' in line:
                        job['progress'] = 45
                    if 'Computing geometric' in line:
                        job['progress'] = 60
                if process.wait() != 0:
                    raise RuntimeError('Computation failed. See the job log for the input or algorithm error.')
        job.update(status='done', progress=100, stage='Ready', run=final_run)
    except Exception as exc:
        job.update(status='error', error=str(exc), stage='Failed')


@app.post('/api/jobs', status_code=202)
def compute(payload: ComputeRequest):
    experiment_path(payload.experiment)
    entry = next(e for e in experiments()['experiments'] if e['id'] == payload.experiment)
    if payload.algorithm not in entry['algorithms']:
        raise HTTPException(400, 'This export does not contain the masks required by that algorithm.')
    with job_lock:
        if any(j['status'] in ('queued', 'running') for j in jobs.values()):
            raise HTTPException(409, 'Another computation is running. Wait for it to finish.')
        job_id = uuid.uuid4().hex
        jobs[job_id] = {'id': job_id, 'experiment': payload.experiment, 'status': 'queued',
                        'progress': 0, 'stage': 'Queued', 'log': [], 'run': None}
        threading.Thread(target=run_job, args=(job_id, payload), daemon=True).start()
    return jobs[job_id]


@app.get('/api/jobs/{job_id}')
def job_status(job_id: str):
    if job_id not in jobs:
        raise HTTPException(404, 'Job not found (the API may have restarted).')
    return jobs[job_id]
