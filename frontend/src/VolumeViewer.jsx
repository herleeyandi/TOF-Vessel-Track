import { forwardRef, useEffect, useImperativeHandle, useRef, useState } from 'react';
import { Niivue, NVImage, SLICE_TYPE } from '@niivue/niivue';

function labelMap(layer, hidden) {
  const entries = [{ id: 0, name: 'Background', rgba: [0, 0, 0, 0] }, ...layer.labels];
  return {
    I: entries.map(e => e.id), R: entries.map(e => e.rgba[0]), G: entries.map(e => e.rgba[1]),
    B: entries.map(e => e.rgba[2]), A: entries.map(e => hidden?.includes(e.id) ? 0 : e.rgba[3] ?? 255),
    labels: entries.map(e => e.name),
  };
}

const VolumeViewer = forwardRef(function VolumeViewer({ manifest, controls, display, frame, mode, onStatus, onReady, onLocation, onError }, ref) {
  const canvasRef = useRef(null);
  const nvRef = useRef(null);
  const volumes = useRef(new Map());
  const loading = useRef(new Set());
  const latest = useRef({ controls, display, frame, mode });
  latest.current = { controls, display, frame, mode };
  const [ready, setReady] = useState(false);
  const [revision, setRevision] = useState(0);
  const callbacks = useRef({ onStatus, onReady, onLocation, onError });
  callbacks.current = { onStatus, onReady, onLocation, onError };

  useImperativeHandle(ref, () => ({
    reset: () => { nvRef.current?.setRenderAzimuthElevation(120, 20); nvRef.current?.drawScene(); },
    snapshot: () => {
      const link = document.createElement('a');
      link.download = `${manifest.experiment}-${manifest.run}.png`;
      nvRef.current?.drawScene();
      link.href = canvasRef.current.toDataURL('image/png'); link.click();
    },
  }), [manifest]);

  useEffect(() => {
    let active = true;
    const nv = new Niivue({ backColor: [0.025, 0.02, 0.045, 1], isColorbar: false,
      dragAndDropEnabled: false, isRadiologicalConvention: true, isOrientCube: true,
      show3Dcrosshair: false, crosshairWidth: 1, isAlphaClipDark: true,
      renderOverlayBlend: 1, isNearestInterpolation: true });
    nvRef.current = nv;
    volumes.current.clear(); loading.current.clear();
    const resize = nv.resizeListener.bind(nv);
    nv.resizeListener = event => {
      const rect = event?.contentRect || event || canvasRef.current?.getBoundingClientRect();
      if (rect?.width && rect?.height) resize(rect);
    };
    nv.onLocationChange = value => callbacks.current.onLocation?.(value?.string || '');
    (async () => {
      try {
        callbacks.current.onStatus('Loading TOF anatomy…');
        await nv.attachToCanvas(canvasRef.current);
        if (!active) return;
        const base = manifest.layers.find(l => l.id === 'tof');
        await nv.loadVolumes([{ url: base.url, name: `${base.id}.nii.gz`, colormap: 'gray', opacity: 0.16,
          cal_min: manifest.window.center - manifest.window.width / 2,
          cal_max: manifest.window.center + manifest.window.width / 2, trustCalMinMax: true }]);
        if (!active) return;
        volumes.current.set('tof', nv.volumes[0]);
        nv.setSliceType(SLICE_TYPE.RENDER);
        nv.setRenderAzimuthElevation(120, 20);
        setReady(true);
        callbacks.current.onStatus('Loading visible layers…');
      } catch (error) {
        if (active) callbacks.current.onError(`Viewer: ${error.message}`);
      }
    })();
    return () => {
      active = false;
      nvRef.current = null;
      nv.cleanup();
      callbacks.current.onReady(false);
    };
  }, [manifest]);

  // Load optional label volumes only when selected. Keep the camera and loaded volumes in place.
  useEffect(() => {
    const nv = nvRef.current;
    if (!ready || !nv) return;
    for (const layer of manifest.layers) {
      if (layer.id === 'tof' || !controls[layer.id]?.visible || volumes.current.has(layer.id) || loading.current.has(layer.id)) continue;
      loading.current.add(layer.id);
      callbacks.current.onStatus(`Loading ${layer.name.toLowerCase()}…`);
      callbacks.current.onReady(false);
      NVImage.loadFromUrl({ url: layer.url, name: `${layer.id}.nii.gz`, opacity: controls[layer.id].opacity,
        cal_min: 0, cal_max: Math.max(1, ...layer.labels.map(l => l.id)), trustCalMinMax: true }).then(volume => {
        if (nvRef.current !== nv) return;
        volume.setColormapLabel(labelMap(layer, latest.current.controls[layer.id]?.hidden));
        volume.colorbarVisible = false;
        nv.addVolume(volume);
        volumes.current.set(layer.id, volume);
        const flow = volumes.current.get('flow');
        if (flow) nv.moveVolumeToTop(flow);
        setRevision(v => v + 1);
      }).catch(error => {
        if (nvRef.current === nv) callbacks.current.onError(`Could not load ${layer.name}: ${error.message}`);
      }).finally(() => {
        if (nvRef.current !== nv) return;
        loading.current.delete(layer.id);
        if (!loading.current.size) {
          callbacks.current.onStatus('Ready');
          callbacks.current.onReady(!manifest.frames || volumes.current.has('flow'));
        }
      });
    }
    if (!loading.current.size) {
      callbacks.current.onStatus('Ready');
      callbacks.current.onReady(!manifest.frames || volumes.current.has('flow'));
    }
  }, [ready, controls, manifest]);

  useEffect(() => {
    const nv = nvRef.current;
    if (!ready || !nv) return;
    for (const layer of manifest.layers) {
      const volume = volumes.current.get(layer.id);
      const control = controls[layer.id];
      if (!volume || !control) continue;
      if (layer.id !== 'tof') volume.setColormapLabel(labelMap(layer, control.hidden));
      // Apply the whole layer stack before one GPU update (setOpacity redraws each time).
      volume.opacity = control.visible ? control.opacity : 0;
    }
    const base = volumes.current.get('tof');
    if (base) {
      base.cal_min = display.center - display.width / 2;
      base.cal_max = display.center + display.width / 2;
    }
    if (nv.scene.gamma !== display.gamma) nv.setGamma(display.gamma);
    else nv.updateGLVolume();
  }, [ready, revision, controls, display, manifest]);

  useEffect(() => {
    const nv = nvRef.current;
    const flow = volumes.current.get('flow');
    if (nv && flow) nv.setFrame4D(flow.id, Math.min(frame, manifest.frames - 1));
  }, [frame, revision, ready, manifest.frames]);

  useEffect(() => {
    const nv = nvRef.current;
    if (!ready || !nv) return;
    const types = { render: SLICE_TYPE.RENDER, multi: SLICE_TYPE.MULTIPLANAR,
      axial: SLICE_TYPE.AXIAL, coronal: SLICE_TYPE.CORONAL, sagittal: SLICE_TYPE.SAGITTAL };
    nv.setSliceType(types[mode]);
    nv.drawScene();
  }, [mode, ready]);

  return <canvas ref={canvasRef} className="h-full w-full outline-none" aria-label="Niivue 3D vessel viewer" tabIndex={0} />;
});
export default VolumeViewer;
