<template>
  <div class="wm-demo-card">
    <div class="wm-demo-header">
      <div class="wm-demo-title">{{ title }}</div>
      <div class="wm-demo-status">{{ statusText }}</div>
    </div>

    <div v-if="errorText" class="wm-demo-error">
      <strong>WebAssembly WasmGC demo unavailable:</strong> {{ errorText }}
    </div>

    <div v-show="!errorText" class="wm-demo-stage">
      <div v-if="presets.length > 0" class="wm-demo-presets">
        <button
          v-for="p in presets"
          :key="p.id"
          type="button"
          class="wm-demo-preset-btn"
          :class="{ active: activePreset === p.id }"
          @click="applyPreset(p.id)"
        >
          {{ p.label }}
        </button>
      </div>

      <div class="wm-demo-canvas-wrap">
        <canvas
          ref="canvasRef"
          :class="{ draggable: hasCamera }"
        ></canvas>
        <span v-if="hasCamera" class="wm-demo-hint">Drag to orbit · Scroll to zoom</span>
      </div>

      <div v-if="sliders.length > 0" class="wm-demo-controls">
        <label v-for="ctl in sliders" :key="ctl.id" class="wm-demo-ctrl">
          <span class="wm-demo-ctrl-head">
            <span>{{ ctl.label }}</span>
            <span class="wm-demo-ctrl-val">{{ formatVal(ctl) }}</span>
          </span>
          <input
            type="range"
            :min="ctl.min"
            :max="ctl.max"
            :step="ctl.step"
            :value="values[ctl.id]"
            @input="onSliderInput(ctl.id, $event)"
          />
        </label>
      </div>

      <div class="wm-demo-footer">
        <div class="wm-demo-toggles">
          <label v-for="ctl in toggles" :key="ctl.id" class="wm-demo-check">
            <input
              type="checkbox"
              :checked="(values[ctl.id] ?? 0) >= 0.5"
              @change="onToggleChange(ctl, $event)"
            />
            <span>{{ ctl.label }}</span>
          </label>
        </div>
        <button class="wm-demo-btn" type="button" @click="resetAll">
          Reset Defaults
        </button>
      </div>
    </div>
  </div>
</template>

<script setup lang="ts">
import { computed, onBeforeUnmount, onMounted, reactive, ref } from 'vue'
import fontsUrl from '../wasm_dist/wasmmakie-fonts.json?url'
import {
  canvas2d_fonts_ready,
  canvas2d_frame_presenter,
  canvas2d_imports,
  canvas2d_load_fonts,
  canvas2d_setup_hidpi,
} from '../wasm_dist/wasmmakie-glue.js'

interface CameraSpec {
  az: number
  el: number
  zoom: number
}

interface ControlSpec {
  id: string
  kind: 'slider' | 'toggle'
  label: string
  unit: string
  min: number
  max: number
  step: number
  default: number
  decimals: number
  group: string
}

interface PresetSpec {
  id: string
  label: string
  values: Record<string, number>
}

interface DemoMeta {
  name: string
  title: string
  exportName: string
  width: number
  height: number
  camera: CameraSpec | null
  controls: ControlSpec[]
  presets: PresetSpec[]
}

const props = defineProps<{
  name: string
  preset?: string
}>()

const wasmModules = import.meta.glob('../wasm_dist/*.wasm', {
  query: '?url',
  import: 'default',
}) as Record<string, () => Promise<string>>

const metaModules = import.meta.glob('../wasm_dist/*.meta.json', {
  import: 'default',
}) as Record<string, () => Promise<DemoMeta>>

const canvasRef = ref<HTMLCanvasElement | null>(null)
const statusText = ref('Loading WasmGC module...')
const errorText = ref('')
const title = ref('Interactive WasmGC Demo')
const hasCamera = ref(false)
const controls = ref<ControlSpec[]>([])
const presets = ref<PresetSpec[]>([])
const activePreset = ref('')
const values = reactive<Record<string, number>>({})

const sliders = computed(() => controls.value.filter((c) => c.kind === 'slider'))
const toggles = computed(() => controls.value.filter((c) => c.kind === 'toggle'))

let meta: DemoMeta | null = null
let az = 230.0
let el = 22.5
let zoom = 100.0
let dpr = 1
let presenter: ReturnType<typeof canvas2d_frame_presenter> | null = null
let renderFn: ((...args: number[]) => void) | null = null
let rafId: number | null = null
let disposed = false
let dragging = false
let lastX = 0
let lastY = 0

function formatVal(ctl: ControlSpec): string {
  const v = values[ctl.id] ?? ctl.default
  const num = ctl.decimals > 0 ? v.toFixed(ctl.decimals) : String(Math.round(v))
  return ctl.unit ? `${num} ${ctl.unit}` : num
}

function ensureHiDpi(canvas: HTMLCanvasElement, width: number, height: number): void {
  const currentDpr = (typeof window !== 'undefined' && window.devicePixelRatio) || 1
  const expectedW = Math.max(1, Math.round(width * currentDpr))
  const expectedH = Math.max(1, Math.round(height * currentDpr))
  if (dpr !== currentDpr || canvas.width !== expectedW || canvas.height !== expectedH) {
    dpr = canvas2d_setup_hidpi(canvas, width, height, currentDpr)
  }
}

function syncBackBuffer(): HTMLCanvasElement | OffscreenCanvas | null {
  if (!presenter || !meta) return null
  if (canvasRef.value) {
    ensureHiDpi(canvasRef.value, meta.width, meta.height)
  }
  const target = presenter.target as HTMLCanvasElement | OffscreenCanvas
  const ctx = target.getContext('2d') as
    | CanvasRenderingContext2D
    | OffscreenCanvasRenderingContext2D
    | null
  if (ctx) {
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
    ctx.clearRect(0, 0, meta.width, meta.height)
  }
  return target
}

function drawNow() {
  rafId = null
  if (disposed || !renderFn || !presenter || !meta) return
  syncBackBuffer()
  const args = meta.controls.map((c) => values[c.id] ?? c.default)
  if (meta.camera) {
    args.push(az, el, zoom)
  }
  const t0 = performance.now()
  renderFn(...args)
  const dt = performance.now() - t0
  presenter.present()
  if (canvasRef.value) {
    canvasRef.value.dataset.wasmmakieDone = '1'
  }
  statusText.value = meta.camera
    ? `WasmGC: ${dt.toFixed(1)} ms · az=${az.toFixed(0)}° el=${el.toFixed(0)}° zoom=${zoom.toFixed(0)}%`
    : `WasmGC: ${dt.toFixed(1)} ms`
}

function scheduleDraw() {
  if (rafId === null && !disposed) {
    rafId = requestAnimationFrame(drawNow)
  }
}

function onSliderInput(id: string, event: Event) {
  const target = event.target as HTMLInputElement
  values[id] = Number(target.value)
  activePreset.value = ''
  scheduleDraw()
}

function onToggleChange(ctl: ControlSpec, event: Event) {
  const target = event.target as HTMLInputElement
  const checked = target.checked
  if (!checked && ctl.group) {
    const othersActive = controls.value.some(
      (c) => c.kind === 'toggle' && c.group === ctl.group && c.id !== ctl.id && (values[c.id] ?? 0) >= 0.5,
    )
    if (!othersActive) {
      target.checked = true
      values[ctl.id] = 1.0
      return
    }
  }
  values[ctl.id] = checked ? 1.0 : 0.0
  if (!ctl.group) {
    activePreset.value = ''
  }
  scheduleDraw()
}

function applyPreset(presetId: string) {
  if (!meta) return
  const found = meta.presets.find((p) => p.id === presetId)
  if (!found) return
  for (const [k, v] of Object.entries(found.values)) {
    values[k] = v
  }
  activePreset.value = found.id
  scheduleDraw()
}

function resetAll() {
  if (!meta) return
  for (const ctl of meta.controls) {
    values[ctl.id] = ctl.default
  }
  if (meta.camera) {
    az = meta.camera.az
    el = meta.camera.el
    zoom = meta.camera.zoom
  }
  activePreset.value = ''
  if (props.preset) {
    applyPreset(props.preset)
    return
  }
  scheduleDraw()
}

function onPointerDown(e: PointerEvent) {
  if (!hasCamera.value) return
  const canvas = canvasRef.value
  if (!canvas) return
  dragging = true
  lastX = e.clientX
  lastY = e.clientY
  canvas.setPointerCapture(e.pointerId)
}

function onPointerMove(e: PointerEvent) {
  if (!dragging || !hasCamera.value) return
  const dx = e.clientX - lastX
  const dy = e.clientY - lastY
  lastX = e.clientX
  lastY = e.clientY
  az = (((az - dx * 0.45) % 360) + 360) % 360
  el = Math.max(-80, Math.min(80, el + dy * 0.35))
  scheduleDraw()
}

function onPointerUp() {
  dragging = false
}

function onWheel(e: WheelEvent) {
  if (!hasCamera.value) return
  e.preventDefault()
  const factor = e.deltaY < 0 ? 1.08 : 1 / 1.08
  zoom = Math.max(55, Math.min(200, zoom * factor))
  scheduleDraw()
}

function onResize() {
  if (!meta || !canvasRef.value) return
  const currentDpr = (typeof window !== 'undefined' && window.devicePixelRatio) || 1
  if (currentDpr !== dpr) {
    scheduleDraw()
  }
}

onMounted(async () => {
  const canvas = canvasRef.value
  if (!canvas) return

  canvas.addEventListener('pointerdown', onPointerDown)
  canvas.addEventListener('pointermove', onPointerMove)
  canvas.addEventListener('pointerup', onPointerUp)
  canvas.addEventListener('pointercancel', onPointerUp)
  canvas.addEventListener('wheel', onWheel, { passive: false })
  window.addEventListener('resize', onResize)

  try {
    const metaLoader = metaModules[`../wasm_dist/${props.name}.meta.json`]
    const wasmLoader = wasmModules[`../wasm_dist/${props.name}.wasm`]
    if (!metaLoader || !wasmLoader) {
      throw new Error(`Unknown Wasm demo "${props.name}"`)
    }

    const [loadedMeta, wasmAssetUrl] = await Promise.all([metaLoader(), wasmLoader()])
    if (disposed) return

    meta = loadedMeta
    title.value = loadedMeta.title
    hasCamera.value = loadedMeta.camera !== null
    controls.value = loadedMeta.controls
    presets.value = loadedMeta.presets

    for (const ctl of loadedMeta.controls) {
      values[ctl.id] = ctl.default
    }
    if (loadedMeta.camera) {
      az = loadedMeta.camera.az
      el = loadedMeta.camera.el
      zoom = loadedMeta.camera.zoom
    }
    if (props.preset) {
      const p = loadedMeta.presets.find((item) => item.id === props.preset)
      if (p) {
        for (const [k, v] of Object.entries(p.values)) {
          values[k] = v
        }
        activePreset.value = p.id
      }
    }

    dpr = canvas2d_setup_hidpi(canvas, loadedMeta.width, loadedMeta.height)
    presenter = canvas2d_frame_presenter(canvas)

    const [wasmResp, fontsResp] = await Promise.all([
      fetch(wasmAssetUrl),
      fetch(fontsUrl),
    ])
    if (!wasmResp.ok) throw new Error(`Failed to fetch Wasm (${wasmResp.status})`)
    const [bytes, faces] = await Promise.all([
      wasmResp.arrayBuffer(),
      fontsResp.ok ? fontsResp.json() : Promise.resolve([]),
    ])

    if (!canvas2d_fonts_ready(faces)) {
      await canvas2d_load_fonts(faces).catch(() => {})
    }
    if (disposed) return

    const target = syncBackBuffer()
    const dartStubs = {
      stackTraceGetCurrent: () => new Error().stack || '',
      stackTraceToString: (t: unknown) => String(t),
      print: (s: unknown) => console.log(s),
      stringFromAsciiBytes: () => '',
      stringFromCharCodeArray: () => '',
    }

    const mod = await (WebAssembly as unknown as {
      instantiate: (
        buf: ArrayBuffer,
        imports: Record<string, unknown>,
        opts?: { builtins?: string[] },
      ) => Promise<WebAssembly.WebAssemblyInstantiatedSource>
    }).instantiate(
      bytes,
      {
        canvas2d: canvas2d_imports(target),
        dart: dartStubs,
        Math: { pow: Math.pow },
        io: new Proxy({}, { get: () => () => {} }),
      },
      { builtins: ['js-string'] },
    )

    if (disposed) return
    const fn = mod.instance.exports[loadedMeta.exportName]
    if (typeof fn !== 'function') {
      throw new Error(`Missing Wasm export "${loadedMeta.exportName}"`)
    }
    renderFn = fn as (...args: number[]) => void
    drawNow()
  } catch (err) {
    errorText.value = err instanceof Error ? err.message : String(err)
    statusText.value = 'Error loading WasmGC'
  }
})

onBeforeUnmount(() => {
  disposed = true
  if (rafId !== null) {
    cancelAnimationFrame(rafId)
    rafId = null
  }
  window.removeEventListener('resize', onResize)
  const canvas = canvasRef.value
  if (canvas) {
    canvas.removeEventListener('pointerdown', onPointerDown)
    canvas.removeEventListener('pointermove', onPointerMove)
    canvas.removeEventListener('pointerup', onPointerUp)
    canvas.removeEventListener('pointercancel', onPointerUp)
    canvas.removeEventListener('wheel', onWheel)
  }
})
</script>

<style scoped>
.wm-demo-card {
  border: 1px solid var(--vp-c-divider);
  border-radius: 12px;
  background: var(--vp-c-bg-soft);
  padding: 14px;
  margin: 16px 0;
}

.wm-demo-header {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: baseline;
  gap: 8px;
  margin-bottom: 10px;
}

.wm-demo-title {
  font-size: 0.95rem;
  font-weight: 600;
  color: var(--vp-c-text-1);
}

.wm-demo-status {
  font-family: var(--vp-font-family-mono);
  font-size: 0.78rem;
  color: var(--vp-c-text-2);
}

.wm-demo-error {
  padding: 12px;
  border-radius: 8px;
  border: 1px solid var(--vp-c-danger-2, #e5484d);
  background: var(--vp-c-bg);
  color: var(--vp-c-text-1);
  font-size: 0.88rem;
}

.wm-demo-presets {
  display: flex;
  flex-wrap: wrap;
  gap: 8px;
  margin-bottom: 10px;
}

.wm-demo-preset-btn {
  border: 1px solid var(--vp-c-divider);
  background: var(--vp-c-bg);
  color: var(--vp-c-text-1);
  border-radius: 999px;
  padding: 4px 12px;
  font-size: 0.8rem;
  font-weight: 600;
  cursor: pointer;
}

.wm-demo-preset-btn.active {
  border-color: var(--vp-c-brand-1);
  background: var(--vp-c-brand-soft, rgba(59, 130, 246, 0.14));
  color: var(--vp-c-brand-1);
}

.wm-demo-canvas-wrap {
  position: relative;
  background: #ffffff;
  border: 1px solid var(--vp-c-divider);
  border-radius: 8px;
  overflow: hidden;
}

.wm-demo-canvas-wrap canvas {
  display: block;
  width: 100%;
  height: auto;
  touch-action: none;
  user-select: none;
}

.wm-demo-canvas-wrap canvas.draggable {
  cursor: grab;
}

.wm-demo-canvas-wrap canvas.draggable:active {
  cursor: grabbing;
}

.wm-demo-hint {
  position: absolute;
  top: 8px;
  right: 8px;
  font-size: 0.75rem;
  color: #475569;
  background: rgba(255, 255, 255, 0.92);
  border: 1px solid #e2e8f0;
  border-radius: 999px;
  padding: 2px 10px;
  pointer-events: none;
}

.wm-demo-controls {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(185px, 1fr));
  gap: 10px;
  margin-top: 12px;
}

.wm-demo-ctrl {
  display: flex;
  flex-direction: column;
  gap: 4px;
  background: var(--vp-c-bg);
  border: 1px solid var(--vp-c-divider);
  border-radius: 8px;
  padding: 8px 10px;
}

.wm-demo-ctrl-head {
  display: flex;
  justify-content: space-between;
  font-size: 0.8rem;
  font-weight: 600;
  color: var(--vp-c-text-1);
}

.wm-demo-ctrl-val {
  font-family: var(--vp-font-family-mono);
  color: var(--vp-c-brand-1);
}

.wm-demo-ctrl input[type='range'] {
  width: 100%;
  accent-color: var(--vp-c-brand-1);
}

.wm-demo-footer {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 10px;
  margin-top: 10px;
}

.wm-demo-toggles {
  display: flex;
  flex-wrap: wrap;
  gap: 14px;
}

.wm-demo-check {
  display: inline-flex;
  align-items: center;
  gap: 6px;
  font-size: 0.84rem;
  color: var(--vp-c-text-1);
  cursor: pointer;
}

.wm-demo-btn {
  border: 1px solid var(--vp-c-divider);
  background: var(--vp-c-bg);
  color: var(--vp-c-text-1);
  border-radius: 6px;
  padding: 5px 12px;
  font-size: 0.82rem;
  font-weight: 600;
  cursor: pointer;
}

.wm-demo-btn:hover {
  border-color: var(--vp-c-brand-1);
  color: var(--vp-c-brand-1);
}
</style>
