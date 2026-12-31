import { useEffect, useRef, useState } from 'react';
import { Activity, Box, Layers, FolderOpen, Upload, Play, Pause, SkipBack, SkipForward,
  ChevronLeft, ChevronRight, RotateCcw, Camera, LoaderCircle, FlaskConical, Eye, EyeOff,
  Settings2, CircleHelp, ScanLine, ArrowUpRight, ChevronDown, X } from 'lucide-react';
import VolumeViewer from './VolumeViewer.jsx';

async function api(path, options) {
  const response = await fetch('/api' + path, options);
  const body = await response.json();
  if (!response.ok) throw new Error(typeof body.detail === 'string' ? body.detail : JSON.stringify(body.detail || body));
  return body;
}
const algorithmNames = { territory: 'Territory-assisted + AVM', assisted: 'Vessel-prior assisted', brain: 'Brain-restricted', unmasked: 'Raw TOF baseline' };

function Slider({ label, value, min = 0, max = 1, step = 0.01, onChange, suffix = '', decimals = 0 }) {
  return <label className="control-row"><span>{label}</span><input aria-label={label} type="range" min={min} max={max} step={step} value={value} onChange={e => onChange(Number(e.target.value))}/><output>{Number(value).toFixed(decimals)}{suffix}</output></label>;
}

export default function App() {
  const [catalog, setCatalog] = useState({ experiments: [], algorithms: [] });
  const [experiment, setExperiment] = useState('');
  const [run, setRun] = useState('');
  const [algorithm, setAlgorithm] = useState('territory');
  const [manifest, setManifest] = useState(null);
  const [controls, setControls] = useState({});
  const [display, setDisplay] = useState({ center: 108.5, width: 111, gamma: 1 });
  const [mode, setMode] = useState('render');
  const [frame, setFrame] = useState(0);
  const [playing, setPlaying] = useState(false);
  const [fps, setFps] = useState(5);
  const [loop, setLoop] = useState(true);
  const [ready, setReady] = useState(false);
  const [status, setStatus] = useState('Connecting to local API…');
  const [error, setError] = useState('');
  const [job, setJob] = useState(null);
  const [importing, setImporting] = useState(false);
  const [expanded, setExpanded] = useState('');
  const [labelSearch, setLabelSearch] = useState('');
  const [location, setLocation] = useState('');
  const [parameters, setParameters] = useState({ frames: 24, margin_mm: 2, contrast_sigma: 2.5 });
  const viewer = useRef(null);
  const folderInput = useRef(null);
  const selected = catalog.experiments.find(e => e.id === experiment);
  const busy = job && ['queued', 'running'].includes(job.status);

  async function refresh(preferredExperiment, preferredRun) {
    const next = await api('/experiments');
    setCatalog(next);
    const chosen = preferredExperiment || experiment || next.default_experiment || '';
    setExperiment(chosen);
    const item = next.experiments.find(e => e.id === chosen);
    setRun(preferredRun || item?.runs[0]?.id || '');
    const available = item?.algorithms || [];
    setAlgorithm(['territory', 'assisted', 'brain', 'unmasked'].find(a => available.includes(a)) || 'unmasked');
  }
  useEffect(() => { refresh().catch(e => { setError(e.message); setStatus('API unavailable'); }); }, []);

  useEffect(() => {
    let current = true;
    setPlaying(false); setReady(false); setManifest(null); setFrame(0); setError('');
    if (!experiment || !run) { setStatus('Choose an experiment or compute a new run'); return; }
    setStatus('Preparing aligned layers…');
    api(`/experiments/${encodeURIComponent(experiment)}/runs/${encodeURIComponent(run)}/manifest`).then(next => {
      if (!current) return;
      setManifest(next);
      setControls(Object.fromEntries(next.layers.map(l => [l.id, { visible: l.visible, opacity: l.opacity, hidden: [] }])));
      setDisplay({ ...next.window, gamma: 1 });
      setMode('render');
    }).catch(e => { if (current) { setError(e.message); setStatus('Could not load experiment'); } });
    return () => { current = false; };
  }, [experiment, run]);

  useEffect(() => {
    if (!playing || !ready || !manifest?.frames) return;
    const timer = setInterval(() => setFrame(previous => {
      if (previous + 1 < manifest.frames) return previous + 1;
      if (loop) return 0;
      setPlaying(false); return previous;
    }), 1000 / fps);
    return () => clearInterval(timer);
  }, [playing, ready, fps, loop, manifest?.frames]);

  useEffect(() => {
    if (!busy) return;
    let active = true;
    const timer = setInterval(async () => {
      try {
        const result = await api(`/jobs/${job.id}`);
        if (!active) return;
        setJob(result);
        if (result.status === 'done') await refresh(result.experiment, result.run);
        if (result.status === 'error') setError(result.error);
      } catch (e) { if (active) { setError(e.message); setJob(j => ({ ...j, status: 'error' })); } }
    }, 1200);
    return () => { active = false; clearInterval(timer); };
  }, [job?.id, busy]);

  function chooseExperiment(id) {
    const item = catalog.experiments.find(e => e.id === id);
    setExperiment(id); setRun(item?.runs[0]?.id || '');
    setAlgorithm(['territory', 'assisted', 'brain', 'unmasked'].find(a => item?.algorithms.includes(a)) || 'unmasked');
  }
  function layerChange(id, changes) { setControls(current => ({ ...current, [id]: { ...current[id], ...changes } })); }
  async function compute() {
    setError('');
    try { setJob(await api('/jobs', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ experiment, algorithm, ...parameters }) })); }
    catch (e) { setError(e.message); }
  }
  async function importFolder(event) {
    const files = Array.from(event.target.files || []);
    if (!files.length) return;
    setImporting(true); setError('');
    const data = new FormData();
    files.forEach(file => data.append('files', file, file.webkitRelativePath || file.name));
    try {
      const result = await api('/import', { method: 'POST', body: data });
      await refresh(result.experiment);
    } catch (e) { setError(e.message); }
    finally { setImporting(false); event.target.value = ''; }
  }
  function brightPreset() {
    setDisplay(d => ({ ...d, center: Math.min(manifest?.range[1] || 365, 140), width: 150, gamma: 1.3 }));
    if (controls.vessels) layerChange('vessels', { visible: true, opacity: 0.7 });
    layerChange('tof', { visible: true, opacity: 0.2 });
  }
  const frames = manifest?.frames || 0;
  const candidates = manifest?.candidate_territories?.filter(r => r.status === 'direct_contact_candidate') || [];
  const uncertain = manifest?.candidate_territories?.filter(r => r.status === 'boundary_contact_insufficient_external_support') || [];

  return <div className="app-shell">
    <header className="topbar">
      <div className="flex items-center gap-3"><div className="brand-mark"><Activity size={23}/></div><div><h1>Vessel Studio <span className="text-[var(--muted)] font-normal">/ TOF</span></h1><p className="text-[10px] tracking-[.15em] text-[var(--muted)] uppercase">AVM research workspace</p></div></div>
      <div className="hidden md:flex items-center gap-2 text-xs text-[var(--secondary)]"><FolderOpen size={14}/>{experiment || 'No experiment'}<ChevronRight size={13}/><span className="text-[var(--accent)]">{algorithmNames[manifest?.algorithm] || 'Explorer'}</span></div>
      <span className="pill"><span className="h-1.5 w-1.5 rounded-full bg-emerald-400"/>Local workspace</span>
    </header>
    <main className="workspace">
      <aside className="side-panel left-panel">
        <div className="section-heading"><FolderOpen size={15}/><h2>Experiment</h2><span className="section-index">01</span></div>
        <label className="field-label" htmlFor="experiment">Export folder</label>
        <select id="experiment" value={experiment} onChange={e => chooseExperiment(e.target.value)}><option value="" disabled>Select an export</option>{catalog.experiments.map(e => <option key={e.id} value={e.id}>{e.name}</option>)}</select>
        <button className="button secondary w-full mt-2" onClick={() => folderInput.current.click()} disabled={importing}>{importing ? <LoaderCircle className="animate-spin" size={14}/> : <Upload size={14}/>} {importing ? 'Importing export…' : 'Browse export folder'}</button>
        <input className="hidden" ref={folderInput} type="file" webkitdirectory="" directory="" multiple onChange={importFolder} aria-label="Import exported experiment"/>
        <p className="hint mt-2">Choose a web export containing dicoms, nii, and process folders. Files stay on this workstation.</p>
        <label className="field-label mt-5" htmlFor="run">Saved experiment</label>
        <select id="run" value={run} onChange={e => setRun(e.target.value)}><option value="">No saved run selected</option>{selected?.runs.map(r => <option key={r.id} value={r.id}>{r.id}</option>)}</select>
        {manifest && <div className="stat-grid mt-3"><div><span>VOLUME</span><strong>{manifest.shape.join(' × ')}</strong></div><div><span>SPACING · MM</span><strong>{manifest.spacing.map(x => x.toFixed(2)).join(' / ')}</strong></div></div>}
        <div className="divider"/>
        <div className="section-heading"><FlaskConical size={15}/><h2>Compute</h2><span className="section-index">02</span></div>
        <label className="field-label" htmlFor="algorithm">Algorithm</label>
        <select id="algorithm" value={algorithm} onChange={e => setAlgorithm(e.target.value)}>{catalog.algorithms.filter(a => selected?.algorithms.includes(a.id)).map(a => <option key={a.id} value={a.id}>{a.name}</option>)}</select>
        <p className="hint mt-2">{catalog.algorithms.find(a => a.id === algorithm)?.description}</p>
        <div className="mt-4 space-y-3">
          <label className="number-row">Propagation steps<input type="number" min={2} max={60} value={parameters.frames} onChange={e => setParameters(p => ({ ...p, frames: +e.target.value }))}/></label>
          {algorithm !== 'unmasked' && <label className="number-row">Brain margin · mm<input type="number" min={0} max={10} step={0.5} value={parameters.margin_mm} onChange={e => setParameters(p => ({ ...p, margin_mm: +e.target.value }))}/></label>}
          {['territory', 'assisted'].includes(algorithm) && <label className="number-row">Local contrast factor<input type="number" min={0.1} max={10} step={0.1} value={parameters.contrast_sigma} onChange={e => setParameters(p => ({ ...p, contrast_sigma: +e.target.value }))}/></label>}
        </div>
        <button className="button primary w-full mt-4" onClick={compute} disabled={!experiment || busy || importing}>{busy ? <LoaderCircle size={15} className="animate-spin"/> : <Play size={14}/>} {busy ? 'Computing…' : 'Compute new experiment'}</button>
        {job && <div className="job-card mt-3"><div className="flex justify-between text-xs"><span>{job.stage}</span><span>{job.progress}%</span></div><div className="progress-track"><div style={{ width: `${job.progress}%` }}/></div><details><summary className="hint cursor-pointer">Computation log</summary><pre>{job.log.join('\n')}</pre></details></div>}
        <div className="divider"/>
        <div className="section-heading"><Settings2 size={15}/><h2>TOF display</h2><span className="section-index">03</span></div>
        <div className="space-y-3">
          <Slider label="Window" min={1} max={Math.max(365, manifest?.range[1] || 365)} step={1} value={display.width} onChange={width => setDisplay(d => ({ ...d, width }))}/>
          <Slider label="Level" min={0} max={Math.max(365, manifest?.range[1] || 365)} step={0.5} value={display.center} decimals={1} onChange={center => setDisplay(d => ({ ...d, center }))}/>
          <Slider label="Gamma" min={0.3} max={2.5} step={0.1} value={display.gamma} decimals={1} onChange={gamma => setDisplay(d => ({ ...d, gamma }))}/>
        </div>
        <div className="flex gap-2 mt-4"><button className="button secondary flex-1" disabled={!manifest} onClick={brightPreset}><Activity size={13}/>Bright vessels</button><button className="icon-button" title="Reset display" aria-label="Reset display" disabled={!manifest} onClick={() => setDisplay({ ...manifest.window, gamma: 1 })}><RotateCcw size={14}/></button></div>
        <p className="hint mt-2">Window and level control displayed intensity. Layer opacity controls transparency. Raw values stay unchanged.</p>
      </aside>

      <section className="center-panel">
        <div className="viewer-toolbar"><div className="view-tabs">{[['render', Box, '3D'], ['multi', Layers, 'Slices + 3D'], ['axial', ScanLine, 'Axial']].map(([id, Icon, text]) => <button key={id} className={mode === id ? 'active' : ''} onClick={() => setMode(id)}><Icon size={13}/>{text}</button>)}</div><div className="flex gap-1"><button className="icon-button" title="Reset camera" aria-label="Reset camera" onClick={() => viewer.current?.reset()}><RotateCcw size={15}/></button><button className="icon-button" title="Save viewer image" aria-label="Save viewer image" onClick={() => viewer.current?.snapshot()}><Camera size={15}/></button></div></div>
        {error && <div className="error-banner" role="alert"><span>{error}</span><button onClick={() => setError('')} aria-label="Dismiss error"><X size={15}/></button></div>}
        <div className="viewer-area">
          {manifest ? <VolumeViewer key={`${experiment}/${run}`} ref={viewer} manifest={manifest} controls={controls} display={display} frame={frame} mode={mode} onStatus={setStatus} onReady={setReady} onLocation={setLocation} onError={setError}/> : <div className="empty-view"><Box size={56} strokeWidth={.8}/><h2>{run ? 'Preparing your experiment' : 'Your vessel workspace'}</h2><p>{run ? 'Aligning overlays to the original TOF grid…' : 'Open a saved run or choose an export and compute an experiment.'}</p>{run && <LoaderCircle className="animate-spin mt-4" size={22}/>}</div>}
          <div className="viewer-badge"><span className="dot"/>Geometric propagation <span className="text-[var(--muted)]">· not measured flow</span></div>
          {manifest && <div className="viewer-caption"><span>{mode === 'render' ? 'Drag to rotate · scroll to zoom' : 'Click to inspect · right-drag for window/level'}</span><span className="truncate max-w-[65%]">{location}</span></div>}
          {!ready && manifest && <div className="loading-badge"><LoaderCircle size={14} className="animate-spin"/>{status}</div>}
        </div>
        <div className="playback">
          <div className="flex justify-between items-center mb-3"><div className="flex items-center gap-2"><Activity size={14} className="text-orange-300"/><h2>Propagation playback</h2><span className="pill small">{frames ? `${frame + 1} / ${frames}` : 'No sequence'}</span></div><span className="distance">{manifest?.distance_levels[frame]?.toFixed(1) || '0.0'} mm <span>from seed</span></span></div>
          <div className="flex items-center gap-2"><button className="icon-button" aria-label="First step" disabled={!ready || !frames} onClick={() => { setPlaying(false); setFrame(0); }}><SkipBack size={15}/></button><button className="icon-button" aria-label="Previous step" disabled={!ready || frame === 0} onClick={() => { setPlaying(false); setFrame(f => Math.max(0, f - 1)); }}><ChevronLeft size={17}/></button><button className="play-button" aria-label={playing ? 'Pause propagation' : 'Play propagation'} disabled={!ready || !frames} onClick={() => { if (!playing && frame === frames - 1) setFrame(0); setPlaying(v => !v); }}>{playing ? <Pause size={18} fill="currentColor"/> : <Play size={18} fill="currentColor"/>}</button><button className="icon-button" aria-label="Next step" disabled={!ready || frame >= frames - 1} onClick={() => { setPlaying(false); setFrame(f => Math.min(frames - 1, f + 1)); }}><ChevronRight size={17}/></button><button className="icon-button" aria-label="Last step" disabled={!ready || !frames} onClick={() => { setPlaying(false); setFrame(frames - 1); }}><SkipForward size={15}/></button><input className="timeline" aria-label="Propagation step" type="range" min={0} max={Math.max(0, frames - 1)} value={frame} disabled={!ready || !frames} onChange={e => { setPlaying(false); setFrame(+e.target.value); }}/></div>
          <div className="flex justify-between items-center mt-3"><p className="hint">Cumulative segmentation steps · playback speed is for display only</p><div className="flex items-center gap-3 text-[11px]"><label className="flex items-center gap-1.5"><input type="checkbox" checked={loop} onChange={e => setLoop(e.target.checked)}/>Loop</label><select className="speed-select" aria-label="Playback speed" value={fps} onChange={e => setFps(+e.target.value)}>{[1, 2, 5, 8, 12].map(n => <option key={n} value={n}>{n} steps/s</option>)}</select></div></div>
        </div>
        <footer className="statusbar"><span className="flex items-center gap-2"><span className={`status-dot ${ready ? 'ready' : ''}`}/>{status}</span><span>Niivue · native TOF grid · RAS</span></footer>
      </section>

      <aside className="side-panel right-panel">
        <div className="section-heading"><Layers size={15}/><h2>Layers</h2><span className="pill small">{manifest?.layers.length || 0}</span></div>
        <p className="hint mb-4">Overlay the anatomy. Control each layer independently.</p>
        <div className="space-y-2">{manifest?.layers.map(layer => {
          const control = controls[layer.id]; if (!control) return null;
          return <div className={`layer-card ${control.visible ? 'selected' : ''}`} key={layer.id}>
            <div className="flex items-center gap-2"><button className="visibility" aria-label={`Toggle ${layer.name}`} aria-pressed={control.visible} onClick={() => layerChange(layer.id, { visible: !control.visible })}>{control.visible ? <Eye size={14}/> : <EyeOff size={14}/>}</button><span className="swatch" style={{ background: layer.id === 'tof' ? '#bbc0d2' : `rgb(${layer.color.slice(0, 3).join(',')})` }}/><span className="layer-name" title={layer.name}>{layer.name}</span>{layer.labels.length > 1 && <button className="visibility ml-auto" aria-label={`Labels for ${layer.name}`} onClick={() => { setExpanded(expanded === layer.id ? '' : layer.id); setLabelSearch(''); }}><ChevronDown size={14}/></button>}</div>
            <label className="opacity-row"><span>Opacity</span><input aria-label={`${layer.name} opacity`} type="range" min={0} max={1} step={0.01} value={control.opacity} onChange={e => layerChange(layer.id, { opacity: +e.target.value })}/><output>{Math.round(control.opacity * 100)}%</output></label>
            {expanded === layer.id && <div className="label-list"><input type="search" aria-label="Search labels" placeholder="Find a region…" value={labelSearch} onChange={e => setLabelSearch(e.target.value)}/><div className="flex gap-3 my-2 text-[10px]"><button onClick={() => layerChange(layer.id, { hidden: [] })}>Show all</button><button onClick={() => layerChange(layer.id, { hidden: layer.labels.map(l => l.id) })}>Hide all</button></div>{layer.labels.filter(l => l.name.toLowerCase().includes(labelSearch.toLowerCase())).map(label => <label key={label.id} className="label-choice"><input type="checkbox" checked={!control.hidden.includes(label.id)} onChange={e => layerChange(layer.id, { hidden: e.target.checked ? control.hidden.filter(id => id !== label.id) : [...control.hidden, label.id] })}/><span className="swatch" style={{ background: `rgb(${label.rgba.slice(0, 3).join(',')})` }}/><span>{label.id} · {label.name}</span></label>)}</div>}
          </div>;
        })}</div>
        {!!manifest?.warnings.length && <div className="note mt-3">{manifest.warnings.map(w => <p key={w}>{w}</p>)}</div>}
        <div className="divider"/>
        <div className="section-heading"><ScanLine size={15}/><h2>AVM contacts</h2></div>
        <p className="hint mb-3">Candidate territory connections, not confirmed feeders.</p>
        {candidates.map(row => <button key={row.label} className="candidate-card" onClick={() => layerChange(`path_${row.label}`, { visible: true, opacity: 1 })}><span className="candidate-number">{row.label}</span><span><strong>{row.name}</strong><small>{row.direct_contact_voxels} boundary voxels · {row.representative_path_mm?.toFixed(1)} mm route</small></span><ArrowUpRight size={13}/></button>)}
        {!candidates.length && <p className="hint">{manifest?.algorithm === 'territory' ? 'No territories meet this run’s contact criteria.' : 'Choose a territory-analysis run to inspect candidate paths.'}</p>}
        {!!uncertain.length && <details className="mt-4"><summary className="hint cursor-pointer">Other contacts needing review ({uncertain.length})</summary>{uncertain.map(row => <p className="hint mt-2" key={row.label}>{row.label} · {row.name}<br/>{row.direct_contact_voxels} contacts · insufficient exterior support</p>)}</details>}
        {manifest && <a className="report-link" href={manifest.report_url} target="_blank" rel="noreferrer">Open experiment report<ArrowUpRight size={13}/></a>}
        <div className="note mt-4"><CircleHelp size={14}/><p>Static TOF shows vessel anatomy. This animation follows geometric distance from a selected seed; it does not measure blood velocity or direction.</p></div>
      </aside>
    </main>
  </div>;
}
