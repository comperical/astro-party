"use strict";

const el = (id) => document.getElementById(id);
const text = (id, value) => { el(id).textContent = value; };
const form = el("sampling");
const names = {
  explorer: "Statistical Explorer", library: "Data Library", compression: "Compression", budget: "Archive Budget",
  noise: "Detector Noise", models: "Scene Models",
};
const researchPages = ["compression", "budget", "noise", "models"];
const capabilityPages = ["noise", "budget"];
const bandNames = {u: "u · ultraviolet", g: "g · green", r: "r · red", i: "i · far red", z: "z · near-infrared"};
const sources = {observation: "Original observations", scene: "Scene products",
  derived: "Derived mosaics", support: "Supporting files"};
const imageLabels = {observation: "Original observation", scene: "Scene product",
  derived: "Derived mosaic", support: "Stored image"};
const state = {files: [], fileById: new Map(), datasets: [], datasetById: new Map(),
  archiveDatasets: new Set(),
  selected: null, preview: null, result: null, roi: null, view: null,
  libraryPage: 0, activePage: "explorer", project: null, dragging: null};
const count = (value) => Number(value).toLocaleString("en-US");
const number = (value, precision = 4) => {
  if (!Number.isFinite(value)) return "—";
  if (value === 0) return "0";
  if (Math.abs(value) < 0.001 || Math.abs(value) >= 100000) return value.toExponential(2);
  return Number(value.toPrecision(precision)).toLocaleString("en-US", {maximumFractionDigits: 8});
};
const bytes = (value) => value >= 1e9 ? `${(value / 1e9).toFixed(2)} GB`
  : value >= 1e6 ? `${(value / 1e6).toFixed(1)} MB`
  : value >= 1e3 ? `${(value / 1e3).toFixed(1)} KB` : `${count(value)} B`;
const pct = (value, digits = 1) => Number.isFinite(value) ? `${value.toFixed(digits)}%` : "—";
const signed = (value) => Number.isFinite(value) ? (value > 0 ? "+" : "") + number(value) : "—";
const downloadURL = (id) => "/api/file/" + id.split("/").map(encodeURIComponent).join("/");

function element(tag, props = {}, children = []) {
  const node = document.createElement(tag);
  for (const [key, value] of Object.entries(props)) {
    if (key === "class") node.className = value;
    else if (key === "text") node.textContent = value;
    else if (key === "click") node.addEventListener("click", value);
    else node.setAttribute(key, value);
  }
  node.append(...children);
  return node;
}

function options(select, values, selection) {
  select.replaceChildren(...values.map(([key, value]) => new Option(value, key)));
  if (values.some(([key]) => key === selection)) select.value = selection;
}

async function requestJSON(url, options = {}) {
  const response = await fetch(url, options);
  let body;
  try { body = await response.json(); }
  catch (_) { throw new Error(`The server returned HTTP ${response.status}. Start the Astro explorer Flask app to use the data API.`); }
  if (!response.ok) throw new Error(body.error || `Request failed (HTTP ${response.status}).`);
  return body;
}

function status(message, style = "") {
  el("form-status").className = "form-status" + (style ? " " + style : "");
  text("form-status", message);
}

async function route() {
  const target = location.hash.slice(1);
  const available = !capabilityPages.includes(target) || state.views?.includes(target);
  const page = Object.hasOwn(names, target) && available ? target : "explorer";
  if (page !== state.activePage) window.scrollTo(0, 0);
  state.activePage = page;
  const section = researchPages.includes(page) ? "research" : page;
  el("research-workspace").hidden = section !== "research";
  for (const key in names) el("page-" + key).hidden = key !== page;
  for (const link of document.querySelectorAll("[data-section], [data-page]")) {
    const selected = link.dataset.section === section || link.dataset.page === page;
    link.classList.toggle("selected", selected);
    if (selected) link.setAttribute("aria-current", "page");
    else link.removeAttribute("aria-current");
  }
  text("crumb", names[page]);
  document.title = `${names[page]} · Astro Lab`;
  if (page === "library") renderLibrary();
  if (page === "compression" || page === "models") await showProject();
  if (page === "noise") renderNoise();
  if (page === "budget") await showBudget();
  if (page === "explorer") {
    requestAnimationFrame(() => { layoutPreview(); drawCharts(); });
    if (state.selected && !state.result && !state.analysisRequest) runAnalysis();
  }
}
window.addEventListener("hashchange", route);

function filterDatasets(source, selection) {
  el("source-kind").value = source;
  const available = new Set(state.files.filter((item) => item.sampleable && item.provenance === source)
    .map((item) => item.dataset));
  options(el("dataset"), state.datasets.filter((item) => available.has(item.id))
    .map((item) => [item.id, item.label]), selection);
}

function updateDataset(key, band, frameId) {
  el("dataset").value = key;
  const entries = state.files.filter((item) => item.dataset === key && item.provenance === el("source-kind").value
    && item.sampleable);
  const bands = [...new Set(entries.map((item) => item.band).filter(Boolean))].sort((a, b) => "ugriz".indexOf(a) - "ugriz".indexOf(b));
  options(el("band"), [["all", "All bands"], ...bands.map((value) => [value, bandNames[value]])],
    band || (bands.includes("r") ? "r" : "all"));
  const runs = [...new Set(entries.filter((item) => item.run !== null)
    .map((item) => item.run))].sort((a, b) => a - b);
  options(el("run-filter"), [["0", "All runs"], ...runs.map((run) => [String(run), `Run ${run}`])]);
  updateFrames(frameId);
}

function updateFrames(preferred) {
  const dataset = el("dataset").value;
  const band = el("band").value;
  const entries = state.files.filter((item) => item.sampleable && item.dataset === dataset
    && item.provenance === el("source-kind").value
    && (band === "all" || item.band === band));
  options(el("frame"), entries.map((item) => [item.id, item.name]), preferred || el("frame").value);
  chooseFrame(el("frame").value);
}

function chooseFrame(id) {
  state.simulationRequest?.abort();
  state.simulation = null;
  state.simulationMessage = "";
  state.selected = state.fileById.get(id) || null;
  el("inspect-coding").disabled = !state.selected?.calibration || !state.archiveDatasets.has(state.selected.dataset);
  state.preview = null;
  state.view = null;
  setROI(null);
  options(el("plane"), []);
  el("plane").hidden = true;
  el("frame-image").hidden = true;
  el("download-frame").disabled = !state.selected;
  el("run").disabled = !state.selected || Boolean(state.analysisRequest);
  for (const option of el("representation").options) {
    option.disabled = option.value !== "flux" && !state.selected?.calibration;
  }
  if (el("representation").selectedOptions[0]?.disabled) el("representation").value = "flux";
  const current = state.selected;
  text("source-image-label", imageLabels[current?.provenance] || "Source image");
  const related = current?.calibration ? state.files.filter((item) =>
    item.calibration && item.dataset === current.dataset && item.id !== current.id) : [];
  const distance = (item) => (item.run !== current.run ? 10000 : 0)
    + (item.camera !== current.camera ? 1000 : 0) + Math.abs(item.field - current.field);
  related.sort((a, b) => distance(a) - distance(b));
  options(el("reference"), [["", "No comparison"], ...related.map((item) => [item.id, item.name])]);
  updateScope();
  if (!current) {
    text("frame-caption", "No sampleable frames match the selected filter.");
  } else {
    text("frame-caption", current.run !== null
      ? `Run ${current.run} / Camera ${current.camera} / Field ${current.field} / ${current.band} band`
      : current.name);
  }
  drawSample();
  refreshPreview();
}

function openFile(id) {
  const item = state.fileById.get(id);
  if (!item?.sampleable) return;
  filterDatasets(item.provenance, item.dataset);
  updateDataset(item.dataset, item.band || "all", id);
  form.elements.scope.value = "frame";
  updateScope();
  location.hash = "explorer";
  runAnalysis();
}

function setROI(roi) {
  state.roi = roi;
  for (const [i, key] of ["x0", "y0", "x1", "y1"].entries()) form.elements[key].value = roi ? roi[i] : "";
  updateROI();
}

function updateROI() {
  const r = state.preview;
  const roi = state.roi;
  const outline = el("roi-outline");
  outline.hidden = !r || !roi;
  if (r && roi) {
    const [vx, vy, ex, ey] = viewBounds();
    const w = ex - vx, h = ey - vy;
    outline.style.left = 100 * (roi[0] - vx) / w + "%";
    outline.style.top = 100 * (roi[1] - vy) / h + "%";
    outline.style.width = 100 * (roi[2] - roi[0]) / w + "%";
    outline.style.height = 100 * (roi[3] - roi[1]) / h + "%";
  }
  el("focus-region").disabled = !r || !roi;
  el("focus-region").textContent = state.view ? "Full frame" : "Focus region";
  if (state.view) el("focus-region").disabled = false;
  el("reset-region").disabled = !roi && !state.view;
  text("view-region", roi
    ? `Region  x ${roi[0]}–${roi[2]} · y ${roi[1]}–${roi[3]} · ${count((roi[2] - roi[0]) * (roi[3] - roi[1]))} pixels`
    : "Drag on the image to select a detector region.");
}

function viewBounds() {
  return state.view || [0, 0, state.preview.width, state.preview.height];
}

function layoutPreview() {
  if (!state.preview || !el("viewport").clientWidth) return;
  const viewport = el("viewport");
  const stage = el("frame-stage");
  const image = el("frame-image");
  const [x0, y0, x1, y1] = viewBounds();
  const relative = (x1 - x0) / (y1 - y0);
  const width = Math.min(viewport.clientWidth, viewport.clientHeight * relative);
  stage.style.width = width + "px";
  stage.style.height = width / relative + "px";
  image.style.width = 100 * state.preview.width / (x1 - x0) + "%";
  image.style.height = 100 * state.preview.height / (y1 - y0) + "%";
  image.style.left = -100 * x0 / (x1 - x0) + "%";
  image.style.top = -100 * y0 / (y1 - y0) + "%";
  updateROI();
  drawSample(width, width / relative);
}

function unpackPixels(encoded) {
  return new DataView(Uint8Array.from(atob(encoded), (character) => character.charCodeAt(0)).buffer);
}

function drawSample(width, height) {
  const canvas = el("sample-image");
  const synthetic = el("sample-mode").value === "synthetic";
  text("sample-image-label", synthetic ? "Synthetic exposure" : "Sampled pixels");
  el("sample-locations-label").hidden = synthetic;
  el("synthetic-stars-label").hidden = !synthetic;
  el("synthetic-spikes-label").hidden = !synthetic;
  el("synthetic-spikes").disabled = !el("synthetic-stars").checked;
  el("synthetic-extended-label").hidden = !synthetic;
  el("generate-exposure").hidden = !synthetic;
  el("synthetic-stage").hidden = true;
  el("download-synthetic").hidden = true;
  if (synthetic) {
    canvas.hidden = true;
    el("view-sampled-frame").hidden = true;
    const simulation = state.simulation;
    const shown = Boolean(simulation && state.preview);
    el("sample-placeholder").hidden = shown;
    el("synthetic-stage").hidden = !shown;
    text("sample-message", state.simulationMessage || "Generate an exposure from the fitted scene.");
    const stars = simulation?.parameters.star_map ? ` · ${count(simulation.parameters.point_sources)} Gaia sources` : "";
    const extended = simulation?.parameters.extended_map ? ` · ${count(simulation.parameters.extended_sources)} extended sources` : "";
    text("sample-caption", shown
      ? `${simulation.model} scene · seed ${simulation.parameters.seed}${stars}${extended} · sky noise ${number(simulation.parameters.sky_sigma_counts)} detector counts · shared intensity scale`
      : "Uses the sampling seed. Draws every detector pixel.");
    if (shown && width && height) {
      const stage = el("synthetic-stage"), image = el("synthetic-image"), original = el("frame-image");
      stage.style.width = width + "px";
      stage.style.height = height + "px";
      for (const name of ["width", "height", "left", "top"]) image.style[name] = original.style[name];
      el("download-synthetic").href = simulation.download;
      el("download-synthetic").hidden = false;
    }
    return;
  }
  const sample = state.result?.image_sample;
  const preview = state.preview;
  const highlight = el("sample-locations").checked;
  const matches = sample && preview && sample.id === state.selected?.id && sample.plane === preview.plane;
  canvas.hidden = !matches;
  el("sample-placeholder").hidden = Boolean(matches);
  el("view-sampled-frame").hidden = !sample || sample.id === state.selected?.id;
  text("sample-message", sample && sample.id !== state.selected?.id
    ? "The last run displays a sample from another frame." : "Run analysis to sample this image plane.");
  text("sample-caption", matches
    ? `${count(sample.count)} sampled pixels · ${state.result.frames.length > 1 ? "one frame from the batch · " : ""}${highlight ? "locations highlighted" : "shared intensity scale"}`
    : "Both panes use the same pixel coordinates.");
  if (!matches || !width || !height) return;

  const [x0, y0, x1, y1] = viewBounds();
  const scale = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = Math.max(1, Math.round(width * scale));
  canvas.height = Math.max(1, Math.round(height * scale));
  canvas.style.width = width + "px";
  canvas.style.height = height + "px";
  const context = canvas.getContext("2d");
  const image = context.createImageData(canvas.width, canvas.height);
  const [lo, hi] = preview.limits;
  const colors = preview.colors;
  const indices = state.sampleIndices, intensities = state.sampleIntensities;
  for (let i = 0; i < sample.count; i++) {
    const index = indices.getUint32(i * 4, true);
    const x = index % sample.width, y = Math.floor(index / sample.width);
    if (x < x0 || x >= x1 || y < y0 || y >= y1) continue;
    const dx = Math.floor((x - x0) * canvas.width / (x1 - x0));
    const dy = Math.floor((y - y0) * canvas.height / (y1 - y0));
    const pixel = (dy * canvas.width + dx) * 4;
    const value = intensities.getFloat64(i * 8, true);
    const t = Number.isFinite(value) ? Math.min(1, Math.max(0, (value - lo) / Math.max(hi - lo, 1e-15))) : 0;
    const stretched = preview.stretch === "asinh" ? Math.asinh(t * 12) / Math.asinh(12)
      : preview.stretch === "sqrt" ? Math.sqrt(t) : t;
    const position = stretched * (colors.length - 1);
    const a = Math.min(colors.length - 2, Math.floor(position)), blend = position - a;
    const rgb = highlight ? [112, 239, 210] : colors[a].map((channel, j) => channel + blend * (colors[a + 1][j] - channel));
    if (image.data[pixel + 3] && image.data[pixel] > rgb[0]) continue;
    image.data.set([...rgb, 255], pixel);
  }
  context.putImageData(image, 0, 0);
}

async function refreshSimulation() {
  state.simulationRequest?.abort();
  state.simulation = null;
  state.simulationMessage = "";
  if (el("sample-mode").value !== "synthetic") { layoutPreview(); return; }
  const current = state.selected;
  if (!current?.calibration || !["m51", "m101"].includes(current.dataset)) {
    state.simulationMessage = "Choose an original M51 or M101 frame to use a fitted scene.";
    drawSample();
    return;
  }
  const seed = form.elements.seed;
  if (!seed.checkValidity()) {
    state.simulationMessage = "Enter a valid random seed under Sampling controls.";
    drawSample();
    return;
  }
  const controller = new AbortController();
  state.simulationRequest = controller;
  state.simulationMessage = "Drawing a full detector exposure…";
  drawSample();
  const query = new URLSearchParams({id: current.id, seed: seed.value,
    stretch: el("stretch").value, palette: el("palette").value,
    stars: el("synthetic-stars").checked ? "on" : "off",
    spikes: el("synthetic-spikes").checked ? "on" : "off",
    extended: el("synthetic-extended").checked ? "on" : "off"});
  try {
    const simulation = await requestJSON("/api/simulate?" + query, {signal: controller.signal});
    if (state.simulationRequest !== controller || state.selected !== current) return;
    query.set("format", "fits");
    state.simulation = {...simulation, download: "/api/simulate?" + query};
    el("synthetic-image").src = simulation.image;
    layoutPreview();
  } catch (error) {
    if (error.name === "AbortError") return;
    state.simulationMessage = error.message;
    drawSample();
  }
}

async function refreshPreview() {
  state.previewRequest?.abort();
  const current = state.selected;
  const placeholder = el("image-placeholder");
  if (!current) {
    placeholder.hidden = false;
    placeholder.textContent = "Select a numeric image from the Data Library.";
    return;
  }
  const controller = new AbortController();
  state.previewRequest = controller;
  placeholder.hidden = false;
  placeholder.textContent = "Loading detector image…";
  const query = new URLSearchParams({id: current.id, stretch: el("stretch").value,
    palette: el("palette").value});
  if (el("plane").value) query.set("plane", el("plane").value);
  try {
    const data = await requestJSON("/api/preview?" + query, {signal: controller.signal});
    if (state.previewRequest !== controller) return;
    state.preview = data;
    const image = el("frame-image");
    image.src = data.image;
    image.hidden = false;
    placeholder.hidden = true;
    options(el("plane"), data.planes.map((plane) => [plane.id, plane.label]), data.plane);
    el("plane").hidden = data.planes.length < 2;
    text("dimensions", `${count(data.width)} × ${count(data.height)} px · ${data.planes.find((p) => p.id === data.plane)?.label || "image"}`);
    if (current.calibration && data.header["DATE-OBS"]) {
      const exposure = Number(data.header.EXPTIME);
      const duration = Number.isFinite(exposure) ? ` · ${number(exposure)} s` : "";
      text("frame-caption", `Run ${current.run} / Camera ${current.camera} / Field ${current.field} / ${current.band} band · ${data.header["DATE-OBS"]}${duration}`);
    }
    text("stretch-limits", `${number(data.limits[0])} → ${number(data.limits[1])}`);
    el("legend-gradient").style.background = {
      indigo: "linear-gradient(90deg,#070b1b,#486dd8,#a2c7ff,#fff)",
      heat: "linear-gradient(90deg,#080712,#a93b74,#f48462,#fff1b5)",
      gray: "linear-gradient(90deg,#05070d,#8a8a95,#fefeff)",
    }[el("palette").value];
    layoutPreview();
    refreshSimulation();
  } catch (error) {
    if (error.name === "AbortError") return;
    state.preview = null;
    placeholder.textContent = error.message;
    el("frame-image").hidden = true;
  }
}

function nativePoint(event) {
  const rect = el("frame-stage").getBoundingClientRect();
  const [x0, y0, x1, y1] = viewBounds();
  return [
    Math.round(x0 + Math.max(0, Math.min(1, (event.clientX - rect.left) / rect.width)) * (x1 - x0)),
    Math.round(y0 + Math.max(0, Math.min(1, (event.clientY - rect.top) / rect.height)) * (y1 - y0)),
  ];
}

const stage = el("frame-stage");
stage.addEventListener("pointerdown", (event) => {
  if (!state.preview || event.button !== 0) return;
  state.dragging = nativePoint(event);
  stage.setPointerCapture(event.pointerId);
  event.preventDefault();
});
stage.addEventListener("pointermove", (event) => {
  if (!state.preview) return;
  const point = nativePoint(event);
  el("coordinate").hidden = false;
  text("coordinate", `x ${point[0]}  y ${point[1]}`);
  if (!state.dragging) return;
  const [x, y] = state.dragging;
  const [a, b] = point;
  if (Math.abs(x - a) < 2 || Math.abs(y - b) < 2) return;
  setROI([Math.min(a, x), Math.min(b, y), Math.max(a, x), Math.max(b, y)]);
  markEdited();
});
for (const name of ["pointerup", "pointercancel"]) stage.addEventListener(name, () => { state.dragging = null; });
stage.addEventListener("pointerleave", () => { el("coordinate").hidden = true; });
el("focus-region").addEventListener("click", () => {
  state.view = state.view ? null : [...state.roi];
  layoutPreview();
});
el("reset-region").addEventListener("click", () => { state.view = null; setROI(null); layoutPreview(); markEdited(); });
el("roi-fields").addEventListener("change", () => {
  const fields = ["x0", "y0", "x1", "y1"].map((key) => form.elements[key].value);
  if (fields.every((value) => value === "")) {
    state.roi = null;
  } else if (fields.every((value) => value !== "") && +fields[0] < +fields[2] && +fields[1] < +fields[3]) {
    state.roi = fields.map(Number);
  }
  updateROI();
});

function updateScope() {
  el("batch-field").hidden = form.elements.scope.value !== "batch";
  el("batch-filters").hidden = el("batch-field").hidden;
  form.elements.frame_count.disabled = el("batch-field").hidden;
  el("pair-controls").hidden = !el("batch-field").hidden || !state.selected?.calibration;
  const batch = form.querySelector('input[value="batch"]');
  batch.disabled = state.selected?.provenance !== "observation";
  if (batch.disabled && batch.checked) {
    form.elements.scope.value = "frame";
    updateScope();
  }
}

function markEdited() {
  if (state.result && !state.analysisRequest) status("Settings changed · run analysis to update.");
}

el("dataset").addEventListener("change", () => updateDataset(el("dataset").value));
el("source-kind").addEventListener("change", () => {
  filterDatasets(el("source-kind").value);
  updateDataset(el("dataset").value);
});
el("band").addEventListener("change", () => updateFrames());
el("frame").addEventListener("change", () => chooseFrame(el("frame").value));
for (const target of ["stretch", "palette"]) el(target).addEventListener("change", refreshPreview);
el("sample-locations").addEventListener("change", layoutPreview);
el("sample-mode").addEventListener("change", refreshSimulation);
el("synthetic-stars").addEventListener("change", refreshSimulation);
el("synthetic-spikes").addEventListener("change", refreshSimulation);
el("synthetic-extended").addEventListener("change", refreshSimulation);
el("generate-exposure").addEventListener("click", refreshSimulation);
el("view-sampled-frame").addEventListener("click", () => {
  const sample = state.result?.image_sample;
  const item = state.fileById.get(sample?.id);
  if (!item) return;
  filterDatasets(item.provenance, item.dataset);
  updateDataset(item.dataset, item.band || "all", item.id);
  status("Showing the saved sample for this batch frame.", "ready");
});
el("plane").addEventListener("change", () => { state.view = null; setROI(null); refreshPreview(); markEdited(); });
el("download-frame").addEventListener("click", () => {
  if (state.selected) window.location.assign(downloadURL(state.selected.id));
});
form.addEventListener("change", () => { updateScope(); markEdited(); });
form.addEventListener("submit", (event) => { event.preventDefault(); runAnalysis(); });

function settings() {
  const fields = new FormData(form);
  const scope = fields.get("scope");
  const selected = ["x0", "y0", "x1", "y1"].map((key) => fields.get(key));
  const any = selected.some((value) => value !== "");
  if (any && selected.some((value) => value === "")) throw new Error("Fill in all four detector region coordinates.");
  const roi = any ? selected.map(Number) : null;
  if (roi && (roi[0] >= roi[2] || roi[1] >= roi[3])) throw new Error("Region maxima must exceed the minima.");
  const plane = scope === "frame" && !el("plane").hidden ? el("plane").value || null : null;
  return {id: state.selected.id, plane, band: fields.get("band"),
    representation: fields.get("representation"), method: fields.get("method"), scope,
    points: +fields.get("points"), frame_count: +fields.get("frame_count") || 1,
    histogram_range: fields.get("histogram_range"), bins: +fields.get("bins"), seed: +fields.get("seed"), roi,
    reference: fields.get("reference") || null, alignment: fields.get("alignment"),
    run: +fields.get("run"), camera: +fields.get("camera"),
    field_min: +fields.get("field_min"), field_max: +(fields.get("field_max") || 9999)};
}

async function runAnalysis() {
  if (!state.selected || !form.checkValidity()) return;
  state.analysisRequest?.abort();
  let config;
  try { config = settings(); }
  catch (error) { status(error.message, "error"); return; }
  const controller = new AbortController();
  state.analysisRequest = controller;
  const button = el("run");
  button.disabled = true;
  button.setAttribute("aria-busy", "true");
  button.textContent = "Sampling…";
  status("Reading native pixels and measuring their distribution…");
  try {
    const result = await requestJSON("/api/sample", {
      method: "POST", headers: {"Content-Type": "application/json"},
      body: JSON.stringify(config), signal: controller.signal,
    });
    if (state.analysisRequest !== controller) return;
    state.result = result;
    if (result.image_sample) {
      state.sampleIndices = unpackPixels(result.image_sample.indices_u32le);
      state.sampleIntensities = unpackPixels(result.image_sample.values_f64le);
    }
    renderResult();
    layoutPreview();
    const frameLabel = result.frames.length === 1 ? "frame" : "frames";
    const coverage = result.omitted_nonfinite ? ` · ${count(result.omitted_nonfinite)} nonfinite` : "";
    const skipped = result.skipped.length ? ` · ${result.skipped.length} skipped` : "";
    status(`${count(result.summary.count)} finite pixels across ${result.frames.length} ${frameLabel}${coverage}${skipped}`, "ready");
  } catch (error) {
    if (error.name === "AbortError") return;
    status(error.message, "error");
  } finally {
    if (state.analysisRequest === controller) {
      state.analysisRequest = null;
      button.disabled = !state.selected;
      button.removeAttribute("aria-busy");
      button.textContent = "▸  Run analysis";
    }
  }
}

function rows(target, data) {
  target.replaceChildren(...data.map((values) => element("tr", {}, values.map((value, index) => {
    const cell = element("td", {class: index ? "number" : ""});
    cell.append(value instanceof Node ? value : String(value));
    return cell;
  }))));
}

function renderResult() {
  const result = state.result;
  const s = result.summary;
  text("metric-count", count(s.count));
  text("metric-median", number(s.median));
  text("metric-mad", number(1.4826 * s.mad));
  text("metric-lag", number(result.lags.find((item) => item.axis === "x" && item.lag === 1)?.r, 3));
  text("metric-coverage", `${result.frames.length} ${result.frames.length === 1 ? "frame" : "frames"} · seed ${result.settings.seed}`);
  document.querySelectorAll(".metric-unit").forEach((target) => { target.textContent = result.unit; });
  text("hist-tag", `${result.histogram.counts.length} BINS`);
  const tails = result.histogram.below + result.histogram.above;
  text("hist-range", `${result.unit} · ${tails ? count(tails) + " samples outside visible range" : "all sampled values shown"}`);
  rows(el("summary-table"), [
    ["Mean", number(s.mean)], ["Standard deviation", number(s.std)], ["Median", number(s.median)],
    ["Median absolute deviation", number(s.mad)], ["Interquartile range", number(s.percentiles.p75 - s.percentiles.p25)],
    ["P01 / P99", `${number(s.percentiles.p01)} / ${number(s.percentiles.p99)}`],
    ["Minimum / maximum", `${number(s.min)} / ${number(s.max)}`],
    ["Exact zeros", pct(100 * s.zero_fraction, 2)], ["Nonfinite values", count(result.omitted_nonfinite)],
  ]);
  rows(el("frame-table"), result.frames.map((entry) => {
    const name = state.fileById.get(entry.id)?.name || entry.id;
    return [element("button", {class: "text-button", text: name, click: () => openFile(entry.id)}),
      count(entry.summary?.count || 0), number(entry.summary?.median), number(entry.summary?.mad)];
  }));
  const bandRows = Object.entries(result.bands).filter(([, item]) => item);
  el("band-panel").hidden = bandRows.length < 2;
  rows(el("band-table"), bandRows.map(([band, item]) => [band, count(item.count),
    number(item.median), number(item.mad), number(item.percentiles.p05), number(item.percentiles.p95)]));
  const pair = result.comparison;
  el("comparison-panel").hidden = !pair;
  if (pair) {
    const src = state.fileById.get(result.frames[0].id);
    const ref = state.fileById.get(result.settings.reference);
    const alignment = result.settings.alignment === "sky" ? "sky aligned" : "detector aligned";
    text("comparison-caption", `X: ${src.name} · Y: ${ref.name} · ${alignment}`);
    text("pair-tag", `${count(pair.count)} PAIRS`);
    text("pair-summary", pair.count
      ? `${pair.unit} · Pearson r ${number(pair.pearson)} · Spearman ρ ${number(pair.spearman)} · median Y−X ${signed(pair.median_difference)} · up to 1,600 points shown`
      : "The sampled pixels have no finite overlap with the comparison frame.");
  }
  el("export-json").disabled = false;
  el("export-csv").disabled = false;
  drawCharts();
}

function paint(canvas) {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (!width || !height) return null;
  const scale = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = width * scale;
  canvas.height = height * scale;
  const ctx = canvas.getContext("2d");
  ctx.scale(scale, scale);
  ctx.font = "10px SFMono-Regular, Consolas, monospace";
  return {ctx, left: 47, right: width - 12, top: 12, bottom: height - 22};
}

function axes(area, values, position, format) {
  const {ctx, left, right} = area;
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  for (const value of values) {
    const y = position(value);
    ctx.strokeStyle = "#30384d";
    ctx.beginPath(); ctx.moveTo(left, y); ctx.lineTo(right, y); ctx.stroke();
    ctx.fillStyle = "#99a7bf";
    ctx.fillText(format(value), left - 6, y);
  }
}

function drawCharts() {
  if (!state.result) return;
  const h = paint(el("histogram"));
  if (!h) return;
  const series = state.result.histogram;
  const values = series.counts;
  const max = Math.max(...values);
  const logarithmic = el("hist-scale").value === "log";
  const scaled = logarithmic ? Math.log1p : (value) => value;
  const unscaled = logarithmic ? Math.expm1 : (value) => value;
  const y = (value) => h.bottom - (h.bottom - h.top) * scaled(value) / scaled(max);
  const ticks = new Set([0, .25, .5, .75, 1].map((fraction) =>
    Math.round(unscaled(scaled(max) * fraction))));
  axes(h, ticks, y, (value) => number(value, 3));
  const w = (h.right - h.left) / values.length;
  const gradient = h.ctx.createLinearGradient(0, h.top, 0, h.bottom);
  gradient.addColorStop(0, "#b5a8ff");
  gradient.addColorStop(1, "#6d59d0");
  h.ctx.fillStyle = gradient;
  for (const [index, value] of values.entries()) {
    const upper = y(value);
    h.ctx.fillRect(h.left + index * w + .5, upper, Math.max(1,w - 1), h.bottom - upper);
  }
  h.ctx.fillStyle = "#a0afc6"; h.ctx.textAlign = "center"; h.ctx.textBaseline = "top";
  for (const i of [0, 1, 2, 3, 4]) {
    const position = Math.round(values.length * i / 4);
    const label = number(series.edges[position], 3);
    h.ctx.fillText(label, Math.min(h.right - 10, Math.max(h.left + 5, h.left + position * w)), h.bottom + 6);
  }
  el("histogram").onpointermove = (event) => {
    const index = Math.floor((event.offsetX - h.left) / w);
    const tip = el("hist-plot").querySelector(".plot-tip");
    tip.hidden = index < 0 || index >= values.length;
    if (!tip.hidden) tip.textContent = `${number(series.edges[index])}–${number(series.edges[index + 1])} · ${count(values[index])} pixels`;
  };
  el("histogram").onpointerleave = () => { el("hist-plot").querySelector(".plot-tip").hidden = true; };

  const a = paint(el("lag-chart"));
  if (!a) return;
  const lags = state.result.lags;
  const mode = el("lag-mode").value;
  const finite = lags.map((item) => item[mode]).filter(Number.isFinite);
  const low = Math.min(0, ...finite);
  const high = Math.max(mode === "r" ? .04 : 1e-12, ...finite);
  const scale = high - low;
  const chartY = (v) => a.bottom - (a.bottom - a.top) * (v - low) / scale;
  axes(a, [0, .25, .5, .75, 1].map((p) => low + scale * p), chartY, (v) => number(v, 2));
  const xpos = (index) => a.left + (a.right - a.left) * (index + .17) / 3.34;
  for (const [axis, color] of [["x", "#a99bff"], ["y", "#60dec9"]]) {
    const line = lags.filter((item) => item.axis === axis);
    a.ctx.beginPath(); a.ctx.lineWidth = 2; a.ctx.strokeStyle = color;
    let started = false;
    line.forEach((item, index) => {
      if (!Number.isFinite(item[mode])) { started = false; return; }
      if (started) a.ctx.lineTo(xpos(index), chartY(item[mode]));
      else a.ctx.moveTo(xpos(index), chartY(item[mode]));
      started = true;
    });
    a.ctx.stroke();
    line.forEach((item, index) => {
      if (!Number.isFinite(item[mode])) return;
      a.ctx.beginPath(); a.ctx.fillStyle = color;
      a.ctx.arc(xpos(index), chartY(item[mode]), 3.4, 0, Math.PI * 2); a.ctx.fill();
    });
  }
  a.ctx.fillStyle = "#a0afc6"; a.ctx.textAlign = "center"; a.ctx.textBaseline = "top";
  [1, 2, 4, 8].forEach((lag, index) => a.ctx.fillText(`${lag} px`, xpos(index), a.bottom + 6));
  el("lag-chart").onpointermove = (event) => {
    const tip = el("lag-plot").querySelector(".plot-tip");
    const i = Math.round((event.offsetX - a.left) / (a.right - a.left) * 3.34 - .17);
    const lag = [1, 2, 4, 8][i];
    tip.hidden = !lag;
    if (lag) {
      const values = lags.filter((item) => item.lag === lag);
      tip.textContent = `${lag} px · x ${number(values[0]?.[mode])} · y ${number(values[1]?.[mode])}`;
    }
  };
  el("lag-chart").onpointerleave = () => { el("lag-plot").querySelector(".plot-tip").hidden = true; };
  drawPair();
}

function drawPair() {
  const pair = state.result.comparison;
  if (!pair) return;
  const area = paint(el("pair-chart"));
  if (!area) return;
  const {ctx, left, right, top, bottom} = area;
  const points = pair.points;
  if (!points.length) {
    ctx.fillStyle = "#a2aec4";
    ctx.fillText("No matched pixels", left, top + 14);
    return;
  }
  const domain = (index) => {
    const values = points.map((point) => point[index]);
    const low = Math.min(...values), high = Math.max(...values);
    const margin = high > low ? (high - low) * .02 : .5;
    return [low - margin, high + margin];
  };
  const [x0, x1] = domain(0), [y0, y1] = domain(1);
  const x = (v) => left + (right - left) * (v - x0) / (x1 - x0);
  const y = (v) => bottom - (bottom - top) * (v - y0) / (y1 - y0);
  axes(area, [0, .25, .5, .75, 1].map((p) => y0 + p * (y1 - y0)), y, (v) => number(v, 3));
  ctx.fillStyle = "#a798ff87";
  for (const [a, b] of points) ctx.fillRect(x(a) - 1, y(b) - 1, 2, 2);
  ctx.fillStyle = "#a0afc6"; ctx.textAlign = "center"; ctx.textBaseline = "top";
  for (const p of [0, .25, .5, .75, 1]) {
    const value = x0 + p * (x1 - x0);
    ctx.fillText(number(value, 3), Math.min(right - 10, x(value)), bottom + 6);
  }
}
el("lag-mode").addEventListener("change", () => {
  text("lag-description", el("lag-mode").value === "r" ? "Per-frame centered Pearson r by pixel separation"
    : "Half the mean squared pixel difference by separation");
  drawCharts();
});
el("hist-scale").addEventListener("change", drawCharts);

function exportFile(contents, type, filename) {
  const url = URL.createObjectURL(new Blob([contents], {type}));
  const link = element("a", {href: url, download: filename});
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
  document.querySelector(".export-menu").open = false;
}

el("export-json").addEventListener("click", () => {
  if (state.result) exportFile(JSON.stringify(state.result, null, 2) + "\n", "application/json", "astro-analysis.json");
});
el("export-csv").addEventListener("click", () => {
  if (!state.result) return;
  const {counts, edges} = state.result.histogram;
  const csv = counts.map((value, index) => `${edges[index]},${edges[index + 1]},${value}`);
  exportFile(["lower,upper,count", ...csv].join("\n") + "\n", "text/csv", "astro-histogram.csv");
});
new ResizeObserver(() => { layoutPreview(); drawCharts(); }).observe(el("viewport"));

function renderLibrary() {
  const query = el("library-search").value.toLowerCase().trim();
  const dataset = el("library-dataset").value;
  const kind = el("library-kind").value;
  const source = el("library-source").value;
  const files = state.files.filter((item) => (!dataset || item.dataset === dataset)
    && (!kind || item.kind === kind) && (!source || item.provenance === source)
    && (!query || item.id.toLowerCase().includes(query)));
  const limit = 24;
  const pages = Math.max(1, Math.ceil(files.length / limit));
  state.libraryPage = Math.min(pages - 1, Math.max(0, state.libraryPage));
  const subset = files.slice(state.libraryPage * limit, (state.libraryPage + 1) * limit);
  text("file-count", `${count(files.length)} matching files · ${bytes(files.reduce((sum, item) => sum + item.bytes, 0))}`);
  text("library-page", `Page ${state.libraryPage + 1} of ${pages}`);
  el("previous-files").disabled = state.libraryPage === 0;
  el("next-files").disabled = state.libraryPage + 1 >= pages;
  const body = el("library-table");
  body.replaceChildren(...subset.map((item) => element("tr", {}, [
    element("td", {text: item.id}), element("td", {text: state.datasetById.get(item.dataset)?.label || item.dataset}),
    element("td", {text: sources[item.provenance]}),
    element("td", {text: item.kind}), element("td", {class: "number", text: bytes(item.bytes)}),
    element("td", {}, [
      ...(item.sampleable ? [element("button", {class: "text-button", text: "Inspect", click: () => openFile(item.id)})] : []),
      element("a", {class: "text-button", href: downloadURL(item.id), text: "Download"}),
    ]),
  ])));
  if (!subset.length) body.append(element("tr", {}, [element("td", {colspan: "6", text: "No files match these filters."})]));
}
for (const field of ["library-search", "library-dataset", "library-kind", "library-source"]) {
  el(field).addEventListener("input", () => { state.libraryPage = 0; renderLibrary(); });
}
el("previous-files").addEventListener("click", () => { state.libraryPage--; renderLibrary(); });
el("next-files").addEventListener("click", () => { state.libraryPage++; renderLibrary(); });

function statStrip(metrics) {
  return element("div", {class: "summary-strip"}, metrics.map(([label, value, caption, accent]) =>
    element("div", {}, [element("span", {class: "metric-label", text: label}),
      element("strong", {class: accent ? "accent" : "", text: value}),
      element("small", {text: caption})])));
}

function panel(title, caption, content) {
  return element("article", {class: "panel"}, [
    element("div", {class: "panel-header"}, [element("div", {}, [
      element("h2", {text: title}), element("p", {text: caption}),
    ])]), ...content,
  ]);
}

function researchTable(headers, data) {
  const body = element("tbody");
  rows(body, data);
  return element("div", {class: "table-wrap"}, [element("table", {}, [
    element("thead", {}, [element("tr", {}, headers.map((name) => element("th", {text: name})))]), body,
  ])]);
}

function bar(name, value, max, winner = false, format = bytes) {
  const fill = element("span", {class: winner ? "winner" : ""});
  fill.style.width = `${Math.max(0,Math.min(100,100 * value / max))}%`;
  return element("div", {}, [
    element("div", {class: "bar-name"}, [element("span", {text: name}), element("strong", {text: format(value)})]),
    element("div", {class: "track"}, [fill]),
  ]);
}

function fileLink(id, label) {
  return element("a", {class: "button secondary small", href: downloadURL(id), text: label});
}

const componentNames = {counts: "Detector count stream", overlap: "Overlap differences",
  metadata: "FITS metadata", corrections: "Exact-word corrections", header: "Entry headers",
  zip: "ZIP framing", spatial: "Previous spatial codec", shared_model: "Shared detector weights"};

function frameCodingPanel(targets) {
  const dataset = element("select");
  const band = element("select");
  const frame = element("select");
  const layer = element("select");
  const message = element("div", {class: "empty", role: "status"});
  const body = element("div");
  const field = (title, control) => {
    control.setAttribute("aria-label", title);
    return element("label", {class: "field"}, [title, control]);
  };
  const preferred = state.fileById.get(state.codingFrame);
  options(dataset, Object.entries(targets).map(([key, item]) => [key, item.label]), preferred?.dataset || "m51");
  let active;

  function updateFrames(preferredFrame) {
    const items = state.files.filter((item) => item.dataset === dataset.value && item.calibration
      && (band.value === "all" || band.value === item.band));
    options(frame, items.map((item) => [item.id, item.name]), preferredFrame);
    loadFrame("sky");
  }

  function updateDataset(preferredFrame) {
    options(band, [["all", "All filters"], ...Object.keys(targets[dataset.value].bands).sort((a,b) =>
      "ugriz".indexOf(a) - "ugriz".indexOf(b)).map((key) => [key, bandNames[key]])],
    state.fileById.get(preferredFrame)?.band || "r");
    updateFrames(preferredFrame);
  }

  async function loadFrame(requestedLayer) {
    active?.abort();
    const controller = new AbortController();
    active = controller;
    layer.disabled = true;
    body.replaceChildren();
    message.hidden = false;
    message.textContent = "Reading detector calibration and archive entry…";
    if (!frame.value) {
      message.textContent = "No matching frames in the data library.";
      return;
    }
    const query = new URLSearchParams({id: frame.value, layer: requestedLayer});
    try {
      const data = await requestJSON("/api/compression/frame?" + query, {signal: controller.signal});
      state.codingFrame = data.frame;
      options(layer, data.layers.map((item) => [item.id, item.label]), requestedLayer);
      layer.disabled = false;
      message.hidden = true;
      drawFrame(data, controller);
    } catch (error) {
      if (error.name !== "AbortError") message.textContent = error.message;
    }
  }

  function drawFrame(data, controller) {
    const readout = element("output", {class: "coding-readout", "aria-live": "polite",
      text: "Select either preview to read the original flux and detector values at that pixel."});
    const makeImage = (title, url, range, unit) => {
      const preview = element("img", {src: url, alt: title, width: data.width, height: data.height});
      const button = element("button", {type: "button", class: "coding-image", "aria-label": `Probe ${title}`,
        click: async (event) => {
          const bounds = preview.getBoundingClientRect();
          const x = event.detail ? Math.min(data.width - 1, Math.max(0,
            Math.floor(data.width * (event.clientX - bounds.left) / bounds.width))) : Math.floor(data.width / 2);
          const y = event.detail ? Math.min(data.height - 1, Math.max(0,
            Math.floor(data.height * (event.clientY - bounds.top) / bounds.height))) : Math.floor(data.height / 2);
          readout.textContent = `Reading x ${x}, y ${y}…`;
          const query = new URLSearchParams({id: data.frame, x, y});
          try {
            const pixel = await requestJSON("/api/compression/frame?" + query, {signal: controller.signal});
            const values = [`x ${pixel.x}, y ${pixel.y}`, `Flux ${number(pixel.flux)} nMgy`,
              `Sky ${number(pixel.sky)} counts`, `Counts ${number(pixel.counts)}`,
              `Scale ${number(pixel.scale)} nMgy / count`];
            if ("prediction" in pixel) values.push(`Prediction ${number(pixel.prediction)}`, `Residual ${number(pixel.residual)}`);
            if ("context" in pixel) values.push(`Context ${pixel.context ?? "anchor / overlap"}`);
            if ("noise-context" in pixel) values.push(`Noise context ${pixel["noise-context"] ?? "overlap"}`);
            if ("columns" in pixel) values.push(`Column section ${pixel.columns + 1}`);
            readout.textContent = values.join(" · ");
          } catch (error) {
            if (error.name !== "AbortError") readout.textContent = error.message;
          }
        }}, [preview]);
      return element("figure", {}, [element("figcaption", {text: title}), button,
        element("small", {text: `${number(range[0])} to ${number(range[1])} ${unit}`})]);
    };
    const histogram = data.histogram;
    const max = Math.max(1, ...histogram.frequencies);
    const bars = histogram.frequencies.map((value, i) => {
      const start = histogram.low + i * (histogram.high - histogram.low) / histogram.frequencies.length;
      const column = element("span", {title: `${number(start)} · ${count(value)} pixels`});
      column.style.height = `${100 * value / max}%`;
      return column;
    });
    const prior = data.previous_components;
    const componentRows = prior && Object.entries(data.components).map(([key, value]) => [
      componentNames[key], bytes(prior[key] || 0), bytes(value), count((prior[key] || 0) - value),
    ]);
    body.replaceChildren(
      element("div", {class: "coding-images"}, [
        makeImage("Original calibrated observation", data.original, data.original_limits, "nMgy / pixel"),
        makeImage(data.label, data.image, data.limits, data.unit),
      ]), readout,
      element("figure", {class: "coding-histogram"}, [
        element("figcaption", {text: `${data.label} distribution`}),
        element("div", {class: "coding-histogram-bars", role: "img",
          "aria-label": `Histogram of ${data.label} with ${histogram.frequencies.length} bins`}, bars),
        element("small", {text: `${number(histogram.low)} to ${number(histogram.high)} ${data.unit} · ${count(histogram.outside)} pixels outside range`}),
      ]),
      element("div", {class: "coding-frame-meta"}, [
        element("strong", {text: data.model}),
        element("span", {text: `${bytes(data.entry_bytes)} payload / ${bytes(data.downloaded_bytes)} downloaded · ${number(data.entry_bytes * 8 / (data.width * data.height))} bits / pixel`}),
        element("span", {text: data.overlap_rows ? `${data.overlap_rows} rows use the preceding field` : "Independent frame"}),
        ...(data.referenced_calibration ? [element("span", {text: "Sky grid and calibration reuse the preceding field"})] : []),
        ...(data.header_template ? [element("span", {text: "FITS header template applied"})] : []),
        element("button", {class: "button secondary small", text: "Open in Statistical Explorer", click: () => openFile(data.frame)}),
        ...(data.noise_view ? [element("button", {class: "button secondary small", text: "Inspect detector noise", click: () => {
          state.noiseFrame = data.frame;
          location.hash = "noise";
        }})] : []),
      ]),
      element("div", {class: "compression-bars"}, Object.entries(data.components).map(([key, value]) =>
        bar(componentNames[key], value, data.entry_bytes, key === "counts"))),
      ...(componentRows ? [researchTable(["Stream", "Previous", "Current", "Bytes saved"], componentRows)] : []),
      ...(data.header_comparison ? [headerCardsPanel(data.frame, controller.signal)] : []),
    );
  }

  dataset.addEventListener("change", () => updateDataset());
  band.addEventListener("change", () => updateFrames());
  frame.addEventListener("change", () => loadFrame("sky"));
  layer.addEventListener("change", () => loadFrame(layer.value));
  updateDataset(preferred?.id);
  return panel("Frame coding inspector", "Compare the original exposure with quantities the detector codec constructs or reads from FITS.", [
    element("div", {class: "coding-filters"}, [field("Dataset", dataset), field("Filter", band),
      field("Exposure", frame), field("Detector layer", layer)]), message, body,
  ]);
}

function headerCardsPanel(frame, signal) {
  const content = element("div", {class: "header-comparison-content"});
  const details = element("details", {class: "header-comparison"}, [
    element("summary", {text: "Compare primary FITS header cards"}), content,
  ]);
  details.addEventListener("toggle", async () => {
    if (!details.open || content.childNodes.length) return;
    content.textContent = "Reading primary FITS headers…";
    try {
      const query = new URLSearchParams({id: frame});
      const result = await requestJSON("/api/compression/header?" + query, {signal});
      const changes = result.cards.filter((card) => card.changed);
      const filter = element("input", {type: "checkbox", checked: ""});
      const table = element("div");
      const cardText = (text, neighbor) => element("code", {}, [...text].map((char, index) =>
        char === neighbor[index] ? char : element("mark", {text: char})));
      const fill = () => {
        const cards = filter.checked ? changes : result.cards;
        table.replaceChildren(researchTable(["Keyword", "Preceding field", "Current field", "Bytes changed"], cards.map((card) => [
          card.key, cardText(card.preceding, card.current), cardText(card.current, card.preceding), count(card.changed),
        ])));
      };
      filter.addEventListener("change", fill);
      fill();
      content.replaceChildren(
        element("p", {class: "coding-explanation", text: `${count(changes.length)} of ${count(result.cards.length)} primary cards differ from ${result.preceding}. Archived FITS metadata uses ${count(result.metadata_bytes)} bytes, compared with ${count(result.previous_metadata_bytes)} in the preceding codec.`}),
        element("label", {class: "header-filter"}, [filter, "Show changed cards"]), table,
      );
    } catch (error) {
      if (error.name !== "AbortError") content.textContent = error.message;
    }
  });
  return details;
}

function renderCompression(project) {
  const root = el("compression-content");
  if (!project.compression || !Object.keys(project.compression.targets).length) {
    root.replaceChildren(element("div", {class: "panel empty", text: "No archive report is available in this data root."}));
    return;
  }
  const {targets, total, collection, side_streams: sideStreams} = project.compression;
  const datasets = Object.values(targets);
  const reduction = (now, before) => pct(100 * (1 - now / before), 2);
  const components = {};
  datasets.forEach((dataset) => Object.entries(dataset.components).forEach(([key, n]) => {
    components[key] = (components[key] || 0) + n;
  }));
  const measuredComponents = project.compression.components || components;
  root.replaceChildren(
    statStrip([
      ["ARCHIVE SIZE", bytes(total.archive_bytes), `${count(total.frames)} original exposures`, true],
      ["VS DOWNLOADED", reduction(total.archive_bytes, total.downloaded_bytes), "Relative to the SDSS bzip2 files"],
      ["SAVED THIS ROUND", bytes(total.previous_bytes - total.archive_bytes), "Relative to the preceding archives"],
      ["FITS VERIFIED", total.verified_frames === undefined ? "Pending" : `${count(total.verified_frames)} / ${count(total.frames)}`,
        "Byte-for-byte comparison of decoded FITS"],
    ]),
    element("div", {class: "research-grid"}, [
      panel("Full archive codelength", "Stored bytes include model data and archive framing.", [
        element("div", {class: "compression-bars"}, [
          bar("Downloaded bzip2", total.downloaded_bytes, total.downloaded_bytes),
          bar("Previous archives", total.previous_bytes, total.downloaded_bytes),
          bar("Current lossless archive", total.archive_bytes, total.downloaded_bytes, true),
        ]), element("div", {class: "research-actions"}, [
          ...(collection ? [fileLink(collection, "↓ Full archive")] : []),
          fileLink(collection?.replace(/[^/]+$/, "summary.json") || "archive-study/summary.json", "↓ Exact byte counts"),
          ...(state.views?.includes("budget") ? [element("a", {href: "#budget", class: "button secondary small", text: "Explore signal budget"})] : []),
        ]),
      ]),
      panel("Archive composition", "Measured payload and ZIP costs across all included datasets.", [
        element("div", {class: "compression-bars"}, Object.entries(measuredComponents).sort((a, b) => b[1] - a[1]).map(([key, n]) =>
          bar(componentNames[key], n, total.archive_bytes, key === "counts"))),
      ]),
    ]),
    panel("Dataset coverage", "Native corrected SDSS frames by observation set. Download the standalone ZIP for each dataset.", [
      researchTable(["Dataset", "Frames", "Downloaded", "Archive", "Reduction", ""], datasets.map((item) => [
        item.label, count(item.frames), bytes(item.downloaded_bytes), bytes(item.archive_bytes),
        reduction(item.archive_bytes, item.downloaded_bytes), fileLink(item.archive, "Download"),
      ])),
    ]),
    ...(project.compression.shared_weights ? [panel("Shared detector weights", "A single archived weight block supplies the fixed-point neural predictor.", [
      element("p", {class: "coding-formula", text: "one stored weight block + a two-byte reference per neural body"}),
      element("p", {class: "coding-explanation",
        text: `${count(project.compression.shared_weights.frame_copies_replaced)} entries reference one shared block. All original count streams and FITS metadata retain the same values after the decoder restores the weights.`}),
    ])] : []),
    ...(sideStreams ? [panel("Probability tables and sky calibration", "The archive stores the same probabilities and sky values in fewer bytes.", [
      researchTable(["Stream", "Updated exposures", "Bytes saved"], [
        ["Residual probability tables", count(sideStreams.tables.frames), count(sideStreams.tables.saved_bytes)],
        ["FITS calibration metadata", count(sideStreams.metadata.frames), count(sideStreams.metadata.saved_bytes)],
      ]),
      element("p", {class: "coding-explanation",
        text: "Each exposure can bundle its residual tables to share patterns across contexts. The calibration codec can store the sky grid in separate bit planes."}),
    ])] : []),
    frameCodingPanel(targets),
    element("div", {class: "research-grid coding-equations"}, [
      panel("From flux to detector counts", "SDSS stores a calibration vector and a coarser sky grid in each frame.", [
        element("p", {class: "coding-formula", text: "counts ≈ round(flux / calibration[x] + sky[x, y])"}),
        element("p", {class: "coding-explanation", text: "Bilinear interpolation of the embedded grid gives the sky value at each pixel. Exact-word corrections preserve any remaining differences in the published FITS values."}),
      ]),
      panel("From predictor to stored residual", "The count model estimates the detector background and local structure.", [
        element("p", {class: "coding-formula", text: "residual = counts − prediction"}),
        element("p", {class: "coding-explanation", text: "Patch models store an integer background grid. The neural predictor refines it using pixels already decoded. The range coder assigns shorter codes to more frequent residuals."}),
      ]),
    ]),
    archiveMeasurements(targets),
    ...(Object.keys(project.codelength_experiments || {}).length
      ? [experimentPanel(project.codelength_experiments, targets, project.partition_selection)] : []),
    ...(Object.keys(project.repeat_observations || {}).length ? [repeatObservations(project.repeat_observations, targets)] : []),
  );
}

function anchorSpreadPanel(data) {
  const tile = element("select", {"aria-label": "Anchor tile size", class: "coding-measurements-select"});
  options(tile, Object.keys(data.spread).map((key) => [key, key.replace("x", " × ") + " pixels"]), "64x64");
  const chart = element("div", {class: "compression-bars"});
  function draw() {
    const {pixels, relative_width: width} = data.spread[tile.value];
    const classes = ["Lower anchor variance", "Middle anchor variance", "Higher anchor variance"];
    chart.replaceChildren(...classes.map((label, index) => bar(
      label, width[index] || 0, Math.max(1.05, ...width), index === 2,
      (value) => pixels[index] ? `${value.toFixed(3)}× · ${count(pixels[index])} pixels` : "No pixels",
    )));
  }
  tile.addEventListener("change", draw);
  draw();
  return panel("Does early noise predict later residuals?",
    `Each bar shows later faint-pixel standard deviation relative to the full faint-pixel spread in the same exposure. ${count(data.frames)} exposures.`,
    [tile, chart]);
}

function experimentPanel(experiments, targets, partitionSelection) {
  const study = element("select", {"aria-label": "Codelength experiment"});
  const dataset = element("select", {"aria-label": "Experiment dataset"});
  const split = element("select", {"aria-label": "Experiment split"});
  const content = element("div");
  const experimentsInfo = {
    metadata: {name: "FITS metadata", baseline: "baseline",
      formula: "header residual[i] = current[i] XOR preceding[i]",
      labels: {preset3: "LZMA level 3", preset6: "LZMA level 6", xx: "Extra horizontal sky difference",
        yy: "Extra vertical sky difference", xxyy: "Extra differences on both axes",
        "header-template": "Previous FITS header and LZMA level 1",
        "header-template6": "Previous FITS header and LZMA level 6", "one-by-frame": "Per-frame selection"}},
    tables: {name: "Count alphabets", baseline: "baseline",
      formula: "gap[i] = symbol[i] − symbol[i − 1] − 1",
      labels: {"varint-raw": "Variable-length gaps and counts", "varint-deflate": "Deflate on variable-length gaps and counts",
        "varint-lzma": "LZMA on variable-length gaps and counts", best: "Per-table selection"}},
    tails: {name: "Large residuals", baseline: "reference",
      formula: "excess = |count residual| − threshold − 1",
      labels: Object.fromEntries([16, 24, 32, 48, 64, 96, 128, 256].flatMap((limit) => [
        [`independent-${limit}`, `Separate tail above ${limit} counts`],
        [`spatial-${limit}`, `Predict tail neighbors above ${limit} counts`],
      ]))},
    partitions: {name: "Faint residual contexts", baseline: "baseline", file: "partition-study/screen.json",
      formula: "estimated bytes = −Σ log₂ p(residual | context) / 8 + table and header bytes",
      labels: {"columns-2": "Two column sections", "columns-4": "Four column sections", "columns-8": "Eight column sections",
        "coarse-vs-fine": "Coarse and fine passes", "four-phases": "Four pixel phases",
        "rows-4": "Four row sections", "rows-8": "Eight row sections", "grid-4x4": "Four-by-four detector regions",
        "local-pedestal": "Local sky level", "predictor-shift": "Sign of predictor correction"}},
    preimages: {name: "Equivalent detector counts", baseline: "baseline", file: "preimage-study/screen.json",
      formula: "count = closest integer to the causal prediction that recreates the published FITS word",
      labels: {candidate: "Nearest equivalent count"}},
    calibration_layout: {name: "Sky calibration layout", baseline: "current", file: "calibration-layout-study/screen.json",
      formula: "bit plane b contains bit b of every transformed sky grid word",
      labels: {raw: "Raw LZMA2", "row-literals": "LZMA2 without position classes", "bit-literals": "LZMA2 without literal contexts",
        bits: "Row-order bit planes", "bits-zero-context": "Row-order bit planes with simpler LZMA2 contexts",
        columns: "Column-order bytes", "column-bits": "Column-order bit planes", selected: "Per-exposure selection"}},
    table_bundles: {name: "Grouped residual tables", baseline: "current", file: "probability-table-study/screen.json",
      formula: "frequency difference[i] = frequency[i] − frequency[i − 1]",
      labels: {deflate: "Frequencies with DEFLATE", lzma: "Frequencies with LZMA2",
        "delta-deflate": "Frequency differences with DEFLATE", "delta-lzma": "Frequency differences with LZMA2",
        selected: "Per-exposure selection"}},
    anchor_variance: {name: "Noise from decoded anchors", baseline: "current", file: "detector-variance-study/screen.json",
      formula: "estimated bytes = −Σ log₂ p(residual | context) / 8 + packed tables + selector",
      labels: {"fine-phases": "Separate fine phases", "mean-2048x32": "Mean correction in detector column strips",
        "mean-32x2048": "Mean correction in detector row strips",
        ...Object.fromEntries([32, 64, 128].flatMap((size) => [
          [`mean-${size}x${size}`, `Anchor mean correction · ${size} × ${size}`],
          [`variance-${size}x${size}`, `Anchor variance classes · ${size} × ${size}`],
          [`mean-variance-${size}x${size}`, `Anchor mean and variance · ${size} × ${size}`],
        ]))}},
  };

  function draw() {
    const data = experiments[study.value][dataset.value][split.value];
    const {labels, formula, baseline, file} = experimentsInfo[study.value];
    const previous = data[baseline];
    const format = (value) => `${value < 0 ? "−" : value > 0 ? "+" : ""}${count(Math.abs(value))}`;
    const rows = Object.entries(labels).filter(([name]) => name in data).map(([key, label]) => ({label, value: data[key]}));
    rows.sort((a, b) => a.value - b.value);
    const scale = Math.max(1, ...rows.map((row) => Math.abs(row.value - previous)));
    const baselineRow = ["Baseline", count(previous), "0"];
    const selected = study.value === "partitions" && partitionSelection?.[dataset.value];
    content.replaceChildren(
      element("p", {class: "coding-formula", text: formula}),
      researchTable(["Candidate", "Bytes", "Bytes saved"], [baselineRow, ...rows.map((row) => [
        row.label, count(row.value), element("div", {class: "study-delta"}, [
          element("span", {class: previous >= row.value ? "saving" : "regression",
            style: `--magnitude:${100 * Math.abs(previous - row.value) / scale}%`, text: format(previous - row.value)}),
        ]),
      ])]),
      element("div", {class: "research-actions"}, [fileLink(file || `residual-study/${study.value}.json`, "↓ Full study data")]),
      ...(data.spread && Object.keys(data.spread).length ? [anchorSpreadPanel(data)] : []),
      ...(selected ? [panel("Selected in the verified archive", "Packed byte savings for the full dataset.", [
        researchTable(["Faint context", "Changed exposures", "Bytes saved"], [
          ["Coarse and fine passes", count(selected.frames["1"] || 0), count(selected.bytes_saved["1"] || 0)],
          ["Local sky level", count(selected.frames["2"] || 0), count(selected.bytes_saved["2"] || 0)],
          ["Sign of predictor correction", count(selected.frames["3"] || 0), count(selected.bytes_saved["3"] || 0)],
        ]),
      ])] : []),
    );
  }

  function selectSplit() {
    const labels = {holdout: "Held-out exposures", development: "Development exposures", all: "All eligible exposures"};
    const available = experiments[study.value][dataset.value];
    options(split, Object.entries(labels).filter(([key]) => key in available), split.value || "holdout");
    draw();
  }

  function selectDataset() {
    options(dataset, Object.keys(experiments[study.value]).map((key) => [key, targets[key]?.label || key]), dataset.value || "m51");
    selectSplit();
  }

  options(study, Object.keys(experiments).map((key) => [key, experimentsInfo[key].name]), "metadata");
  study.addEventListener("change", selectDataset);
  dataset.addEventListener("change", selectSplit);
  split.addEventListener("change", draw);
  selectDataset();
  return panel("Codelength experiments", "Compare candidate costs on the same exposures. Positive values save bytes.", [
    element("div", {class: "study-controls"}, [
      element("label", {class: "field"}, ["Experiment", study]), element("label", {class: "field"}, ["Dataset", dataset]),
      element("label", {class: "field"}, ["Split", split]),
    ]), content,
  ]);
}

function repeatObservations(results, targets) {
  const selection = element("select", {"aria-label": "Repeat observation dataset"});
  const data = element("div");
  options(selection, Object.keys(results).map((key) => [key, targets[key]?.label || key]));
  function draw() {
    const report = results[selection.value];
    const {base, best_gated} = report.totals;
    const ranked = [...report.frames].sort((a, b) => b.bytes_saved - a.bytes_saved || b.coverage - a.coverage);
    data.replaceChildren(
      element("p", {class: "coding-explanation", text: `${count(report.eligible)} eligible preceding exposures. ${count(report.frames.length)} high-overlap pairs measured. Best blend estimates save ${count(base - best_gated)} bytes out of ${count(base)}.`}),
      researchTable(["Exposure", "Preceding same-band guide", "Coverage", "Estimated bytes saved"], ranked.map((frame) => [
        element("button", {class: "text-button", text: frame.id.split("/").at(-1), click: () => openFile(frame.id)}),
        frame.donor, pct(100 * frame.coverage), count(frame.bytes_saved),
      ])),
    );
  }
  selection.addEventListener("change", draw);
  draw();
  return panel("Registered repeat observations", "The FITS world coordinate system projects an earlier same-band exposure onto the current detector grid.", [
    element("label", {class: "field coding-measurements-select"}, ["Dataset", selection]), data,
    element("div", {class: "research-actions"}, [fileLink("residual-study/repeat-observations.json", "↓ Per-frame alignment results")]),
  ]);
}

function archiveMeasurements(targets) {
  const selector = element("select", {"aria-label": "Measurement dataset"});
  options(selector, Object.entries(targets).map(([key, item]) => [key, item.label]), "m51");
  const content = element("div", {class: "research-grid"});
  const update = () => {
    const dataset = targets[selector.value];
    const bands = Object.entries(dataset.bands).sort((a, b) => "ugriz".indexOf(a[0]) - "ugriz".indexOf(b[0]));
    content.replaceChildren(
      researchTable(["Filter", "Frames", "Downloaded", "Entry payload"], bands.map(([band, row]) => [
        band, count(row.frames), bytes(row.downloaded_bytes), bytes(row.payload_bytes),
      ])),
      element("div", {class: "compression-bars"}, Object.entries(dataset.modes).sort((a, b) => b[1] - a[1]).map(([mode, n]) =>
        bar(mode, n, dataset.frames, true, (value) => `${count(value)} frames`))),
    );
  };
  selector.addEventListener("change", update);
  update();
  return panel("Measured coding by dataset", "Filter payloads and the number of frames encoded with each count model.", [
    element("label", {class: "field coding-measurements-select"}, ["Measurement dataset", selector]),
    content,
    element("div", {class: "research-actions"}, [
      fileLink("archive-study/heldout.json", "↓ Held-out predictor results"),
      fileLink("archive-study/metadata-overlaps.json", "↓ Calibration overlap measurements"),
    ]),
  ]);
}

const signalColors = ["#3a4c92", "#5574c9", "#659fe2", "#57b8bf", "#54cfad", "#b6d396", "#f2ce82"];

async function showBudget() {
  const root = el("budget-content");
  root.replaceChildren(element("div", {class: "panel empty", role: "status", text: "Reading the measured archive budget…"}));
  try {
    const data = await requestJSON("/api/compression/budget");
    if (state.activePage === "budget") renderBudget(data, root);
  } catch (error) {
    root.replaceChildren(element("div", {class: "panel empty", role: "status", text: error.message}));
  }
}

function renderBudget(report, root) {
  const dataset = element("select", {"aria-label": "Budget dataset"});
  const run = element("select", {"aria-label": "Budget run"});
  const band = element("select", {"aria-label": "Budget filter"});
  const cutoff = element("select", {"aria-label": "Bright signal threshold"});
  const order = element("select", {"aria-label": "Rank exposures by"});
  const result = element("div");
  const attribution = report.collection.replace(/[^/]+$/, "attribution.json");
  const costs = report.collection.replace(/[^/]+$/, "body-costs.json");
  const edges = report.thresholds;
  const limits = edges.slice(0, -1);
  const labels = limits.map((low, i) => edges[i + 1] === null ? `≥ ${low}σ` : `${low}–${edges[i + 1]}σ`);
  const sum = (values) => values.reduce((total, n) => total + n, 0);
  const allFrames = Object.values(report.targets).flatMap((item) => Object.entries(item.frames));
  options(dataset, [["all", "All observations"], ...Object.entries(report.targets).map(([key, item]) => [key, item.label])]);
  options(cutoff, limits.slice(1).map((low, i) => [String(i + 1), `≥ ${low}σ`]), "4");
  options(order, [["bright", "Bright-region bits"], ["bpp", "Ideal bits per pixel"], ["bytes", "Packed count-body bytes"]]);

  const datasetFrames = () => dataset.value === "all" ? allFrames : Object.entries(report.targets[dataset.value].frames);
  const runFrames = () => datasetFrames().filter(([, row]) => run.value === "all" || String(row.run) === run.value);
  function selectFilters() {
    const filters = [...new Set(runFrames().map(([, value]) => value.band))].sort((a, b) => "ugriz".indexOf(a) - "ugriz".indexOf(b));
    options(band, [["all", "All filters"], ...filters.map((filter) => [filter, bandNames[filter]])], band.value);
    draw();
  }

  function selectRuns() {
    const runs = [...new Set(datasetFrames().map(([, row]) => row.run).filter(Number.isFinite))].sort((a, b) => a - b);
    run.parentElement.hidden = !runs.length;
    options(run, [["all", "All runs"], ...runs.map((value) => [String(value), `Run ${value}`])], run.value);
    selectFilters();
  }

  function draw() {
    const frames = runFrames().filter(([, row]) => band.value === "all" || row.band === band.value);
    const pixels = limits.map((_, i) => sum(frames.map(([, row]) => row.pixels[i])));
    const bits = limits.map((_, i) => sum(frames.map(([, row]) => row.bits[i])));
    const frameBytes = sum(frames.map(([, row]) => row.count_body_bytes));
    const totalPixels = sum(pixels), totalBits = sum(bits);
    const selected = Number(cutoff.value);
    const brightPixelShare = 100 * sum(pixels.slice(selected)) / totalPixels;
    const brightBitShare = 100 * sum(bits.slice(selected)) / totalBits;
    const signalText = `Signal ≥ ${limits[selected]}σ accounts for ${pct(brightPixelShare, 3)} of pixels and ${pct(brightBitShare, 3)} of ideal bits.`;
    const ordered = frames.map(([id, row]) => ({id, row, bright: sum(row.bits.slice(selected)), bpp: sum(row.bits) / sum(row.pixels)}));
    const ranking = (entry) => order.value === "bytes" ? entry.row.count_body_bytes : entry[order.value];
    ordered.sort((a, b) => ranking(b) - ranking(a));
    const costLabels = {range_coded: "Range-coded residuals", tables: "Residual alphabets", pedestal: "Patch pedestal grids",
      weights: report.source_components?.shared_model ? "Weight references or local weights" : "Neural weights", framing: "Body framing"};
    const measured = dataset.value === "all" ? Object.values(report.body_costs || {}) : [report.body_costs?.[dataset.value]].filter(Boolean);
    const storage = run.value === "all"
      ? measured.map((part) => band.value === "all" ? part.summary : part.by_band[band.value])
      : frames.map(([, row]) => row.storage);
    const modelBytes = Object.entries(costLabels).map(([key, label]) => [label,
      sum(storage.map((part) => part?.[key] || 0))]);
    const sideCosts = measured.length ? [panel("Exact count-body byte budget", "Measured stream lengths for the selected observations.", [
      researchTable(["Stream", "Stored bytes", "Share of count bodies"], modelBytes.map(([label, n]) => [label, count(n), pct(100 * n / frameBytes, 3)])),
      element("div", {class: "research-actions"}, [fileLink(state.fileById.has(costs) ? costs : attribution,
        "↓ Exact lengths by dataset and filter")]),
    ])] : [];
    result.replaceChildren(
      statStrip([
        ["EXPOSURES", count(frames.length), `${count(totalPixels)} body pixels`],
        ["PACKED COUNT BODIES", bytes(frameBytes), `${number(frameBytes * 8 / totalPixels)} bits per body pixel`, true],
        ["IDEAL RESIDUAL COST", bytes(totalBits / 8), `${number(totalBits / totalPixels)} bits per body pixel`],
        ["TABLES, MODEL & CODER", bytes(frameBytes - totalBits / 8), "Packed body length minus ideal cost"],
      ]),
      panel("Codelength by signal level", "Predicted signal above the median, measured in units of each frame’s central residual width.", [
        element("p", {class: "budget-insight", text: signalText}),
        element("div", {class: "budget-bars"}, [budgetStack("Share of pixels", labels, pixels), budgetStack("Share of ideal bits", labels, bits)]),
        researchTable(["Signal level", "Pixels", "Share of pixels", "Share of ideal bits", "Ideal bits / pixel"], labels.map((label, i) => [
          element("span", {class: "budget-bin"}, [element("i", {style: `--signal:${signalColors[i]}`, "aria-hidden": "true"}), label]),
          count(pixels[i]), pct(100 * pixels[i] / totalPixels, 3), pct(100 * bits[i] / totalBits, 3), number(bits[i] / pixels[i]),
        ])),
      ]),
      panel("Largest frame contributions", "Open an exposure to locate the high-cost structures on its detector image.", [
        researchTable(["Exposure", "Packed count body", "Above signal threshold", "Ideal bits / pixel"], ordered.slice(0, 12).map(({id, row, bright, bpp}) => [
          element("button", {class: "text-button", text: id.split("/").at(-1), click: () => {
            state.noiseFrame = id;
            location.hash = "noise";
          }}), bytes(row.count_body_bytes), bytes(bright / 8), number(bpp),
        ])),
      ]),
      ...sideCosts,
    );
  }
  dataset.addEventListener("change", selectRuns);
  run.addEventListener("change", selectFilters);
  for (const control of [band, cutoff, order]) control.addEventListener("change", draw);
  root.replaceChildren(
    element("div", {class: "panel budget-controls"}, [
      element("label", {class: "field"}, ["Dataset", dataset]), element("label", {class: "field"}, ["Filter", band]),
      element("label", {class: "field"}, ["Run", run]),
      element("label", {class: "field"}, ["Bright signal threshold", cutoff]), element("label", {class: "field"}, ["Rank exposures by", order]),
    ]), result,
    element("div", {class: "research-grid budget-method"}, [
      panel("How the bits are attributed", "Every body pixel is measured with its archived residual distribution.", [
        element("p", {class: "coding-formula", text: "ideal bits(pixel) = −log₂ p(residual | archive group)"}),
        element("p", {class: "coding-explanation", text: "The estimate uses empirical symbol frequencies. Metadata, the separate field overlap, and exact-word corrections have their own streams. The packed count body includes the prediction and probability model data."}),
        element("div", {class: "research-actions"}, [fileLink(attribution, "↓ Frame and filter measurements")]),
      ]),
      panel("Bright structures decode coarse to fine", "Pass order for one repeating 4 × 4 detector cell.", [
        element("div", {class: "pyramid-grid", role: "img", "aria-label": "First row passes 1, 6, 3, 6. Second row 7, 5, 7, 5. Third row 4, 6, 2, 6. Fourth row 7, 5, 7, 5."},
          [1, 6, 3, 6, 7, 5, 7, 5, 4, 6, 2, 6, 7, 5, 7, 5].map((phase) => element("span", {style: `--signal:${signalColors[phase - 1]}`, text: String(phase)}))),
        element("p", {class: "coding-explanation", text: "Passes 1–4 establish and refine anchor pixels. Passes 5–7 fill the full grid. The bright-region predictor interpolates from already decoded samples and stores exact signed residuals."}),
        element("div", {class: "research-actions"}, [fileLink("pyramid-study/screen.json", "↓ Matched predictor screen")]),
      ]),
    ]),
  );
  selectRuns();
}

function budgetStack(title, labels, values) {
  const sum = values.reduce((total, value) => total + value, 0);
  return element("div", {}, [
    element("div", {class: "bar-name", text: title}),
    element("div", {class: "budget-stack", role: "img", "aria-label": `${title}. ${labels.map((label, i) => `${label} ${pct(100 * values[i] / sum, 3)}`).join(". ")}`},
      values.map((value, i) => element("span", {style: `width:${100 * value / sum}%;--signal:${signalColors[i]}`, title: `${labels[i]} · ${pct(100 * value / sum, 3)}`}))),
  ]);
}

function renderNoise() {
  const container = el("noise-content");
  const observations = state.files.filter((file) => file.calibration && file.name.endsWith(".fits.bz2")
    && state.archiveDatasets.has(file.dataset));
  if (!observations.length) {
    container.replaceChildren(element("div", {class: "panel empty", text: "No original SDSS frames were found."}));
    return;
  }
  const body = element("div");
  const progress = element("div", {class: "empty", role: "status"});
  const field = (label, id) => element("label", {class: "field"}, [label, element("select", {id, "aria-label": label})]);
  const controls = element("div", {class: "noise-controls"}, [
    field("Noise dataset", "noise-dataset"), field("Filter", "noise-band"), field("Exposure", "noise-frame"),
    field("Map", "noise-map"), field("Tile width", "noise-tile"),
  ]);
  container.replaceChildren(panel("Detector residuals", "Compare the original exposure with residuals and local coding cost.", [
    controls, progress, body,
  ]));
  const dataset = el("noise-dataset"), band = el("noise-band"), frame = el("noise-frame");
  const map = el("noise-map"), tile = el("noise-tile");
  const available = [...new Set(observations.map((item) => item.dataset))];
  const proposed = state.fileById.get(state.noiseFrame) || state.selected;
  const preferred = observations.includes(proposed) ? proposed : observations[0];
  options(dataset, available.map((key) => [key, state.datasetById.get(key)?.label || key]), preferred.dataset);
  options(tile, [16, 32, 64, 128].map((value) => [String(value), `${value} pixels`]), "64");
  let active;

  function selectFrames(preferredFrame) {
    const files = observations.filter((item) => item.dataset === dataset.value && item.band === band.value);
    options(frame, files.map((item) => [item.id, item.name]), preferredFrame);
    options(map, [["spread", "Local residual spread"]]);
    loadFrame();
  }

  function selectBand(preferredFrame) {
    const filters = [...new Set(observations.filter((item) => item.dataset === dataset.value).map((item) => item.band))];
    filters.sort((a, b) => "ugriz".indexOf(a) - "ugriz".indexOf(b));
    options(band, filters.map((value) => [value, bandNames[value]]), state.fileById.get(preferredFrame)?.band || "r");
    selectFrames(preferredFrame);
  }

  async function loadFrame() {
    active?.abort();
    active = new AbortController();
    const controller = active;
    const params = new URLSearchParams({id: frame.value, tile: tile.value, map: map.value});
    progress.hidden = false;
    progress.textContent = "Measuring the encoded residual field…";
    body.replaceChildren();
    try {
      const data = await requestJSON("/api/compression/noise?" + params, {signal: controller.signal});
      if (controller !== active) return;
      state.noiseFrame = data.frame;
      options(map, Object.entries(data.maps), params.get("map"));
      progress.hidden = true;
      drawNoise(data, body);
    } catch (error) {
      if (error.name !== "AbortError") progress.textContent = error.message;
    }
  }

  dataset.addEventListener("change", () => selectBand());
  band.addEventListener("change", () => selectFrames());
  frame.addEventListener("change", () => {
    map.value = "spread";
    loadFrame();
  });
  map.addEventListener("change", loadFrame);
  tile.addEventListener("change", loadFrame);
  selectBand(preferred.id);
  container.append(noiseStudyPanel());
}

function drawNoise(data, body) {
  const readout = element("output", {class: "coding-readout", "aria-live": "polite",
    text: "Select either image to measure the same detector tile in both views."});
  const outlines = [];
  function figure(title, source, caption) {
    const image = element("img", {src: source, alt: title, width: data.width, height: data.height});
    const outline = element("span", {class: "noise-outline", hidden: ""});
    outlines.push(outline);
    const button = element("button", {type: "button", class: "coding-image noise-image", "aria-label": `Measure ${title}`,
      click: (event) => {
        const bounds = image.getBoundingClientRect();
        const x = event.detail ? Math.max(0, Math.min(data.width - 1,
          Math.floor(data.width * (event.clientX - bounds.left) / bounds.width))) : Math.floor(data.width / 2);
        const y = event.detail ? Math.max(0, Math.min(data.height - 1,
          Math.floor(data.height * (event.clientY - bounds.top) / bounds.height))) : Math.floor(data.height / 2);
        if (y < data.skip) {
          outlines.forEach((node) => { node.hidden = true; });
          readout.textContent = `x ${x}, y ${y} · This pixel is in the separately encoded field overlap.`;
          return;
        }
        const column = Math.floor(x / data.tile), row = Math.floor((y - data.skip) / data.tile);
        const left = column * data.tile, top = data.skip + row * data.tile;
        for (const node of outlines) {
          node.hidden = false;
          node.style.left = `${100 * left / data.width}%`;
          node.style.top = `${100 * top / data.height}%`;
          node.style.width = `${100 * Math.min(data.tile, data.width - left) / data.width}%`;
          node.style.height = `${100 * Math.min(data.tile, data.height - top) / data.height}%`;
        }
        readout.textContent = `x ${left}–${Math.min(data.width - 1, left + data.tile - 1)} · y ${top}–${Math.min(data.height - 1, top + data.tile - 1)} · Spread ${number(data.spread[row][column])} counts · Ideal code ${number(data.tile_bits[row][column])} bits / pixel`;
      }}, [image, outline]);
    return element("figure", {}, [element("figcaption", {text: title}), button, element("small", {text: caption})]);
  }
  const range = ({low, high}) => high === null ? `≥ ${low}σ` : `${low}–${high}σ`;
  const change = data.absolute_error_change || data.ideal_cost_change;
  const mapCaption = `${number(data.limits[0])} to ${number(data.limits[1])} ${data.unit}`;
  body.replaceChildren(
    statStrip([
      ["PACKED DETECTOR BODY", number(data.packed_bpp), "bits per body pixel · includes model data", true],
      ["IDEAL EMPIRICAL CODE", number(data.ideal_bpp), "bits per body pixel · −log₂ p(residual | context)"],
      ["CENTRAL RESIDUAL WIDTH", number(data.sigma), "detector counts · (p84 − p16) / 2"],
      ["GAUSSIAN REFERENCE", number(data.gaussian_bpp), "bits per pixel · same central width"],
    ]),
    element("div", {class: "coding-images"}, [
      figure("Original calibrated observation", data.original, data.model),
      figure(data.map_label, data.image, change ? `${mapCaption} · orange increased · teal reduced` : mapCaption),
    ]), readout,
    ...(data.absolute_error_change ? [element("p", {class: "coding-explanation", text: `${count(data.absolute_error_change.improved)} pixels have lower error and ${count(data.absolute_error_change.worsened)} have higher error. Mean absolute error reduction is ${signed(data.absolute_error_change.mean)} detector counts across the body.`})] : []),
    ...(data.ideal_cost_change ? [element("p", {class: "coding-explanation",
      text: `Mean ideal cost reduction is ${signed(data.ideal_cost_change.mean)} bits per pixel against the baseline archive. Each residual is priced using the probability model of its own archive.`})] : []),
    ...(data.faint_partition ? [element("p", {class: "coding-explanation",
      text: `Faint residuals use separate probability tables based on ${data.faint_partition.toLowerCase()}.`})] : []),
    element("div", {class: "research-grid noise-tables"}, [
      panel("Residuals by predicted brightness", "Brightness above the median prediction in units of the frame’s central residual width.", [
        researchTable(["Signal", "Pixels", "Central width (counts)", "Ideal bits / pixel"], data.brightness.map((item) => [
          range(item), count(item.pixels), number(item.spread), number(item.bits),
        ])),
      ]),
      panel("Background correlations", "Pearson correlation of faint pixel pairs. Extreme residuals beyond four central widths are excluded.", [
        researchTable(["Lag (pixels)", "Horizontal r", "Vertical r", "Pair count x / y"], data.lags.map((item) => [
          item.lag, signed(item.x.correlation), signed(item.y.correlation), `${count(item.x.pairs)} / ${count(item.y.pairs)}`,
        ])),
      ]),
    ]),
    element("p", {class: "coding-explanation", text: "The Gaussian reference uses ½ log₂(2πeσ²). The ideal empirical code prices each actual residual with its archive probability group. Tile spread clips extreme residuals to six central widths before measuring standard deviation."}),
  );
}

function noiseStudyPanel() {
  const content = element("div", {class: "empty", text: "Loading the held-out model comparison…"});
  requestJSON("/api/file/noise-study/screen.json").then((result) => {
    content.className = "";
    content.replaceChildren(researchTable(["Dataset", "Frames", "Causal brightness", "Brightness and contrast", "16-pixel tail map"], Object.entries(result).map(([key, target]) => {
      const {summary, frames} = target.holdout;
      return [state.datasetById.get(key)?.label || key, count(Object.keys(frames).length),
        count(summary.baseline - summary["causal-brightness"]), count(summary.baseline - summary["causal-nearby"]),
        count(summary.baseline - summary["tails-16"])];
    })), element("div", {class: "research-actions"}, [
      fileLink("noise-study/screen.json", "↓ Full held-out data"),
      ...(state.fileById.has("noise-study/lag-dependence.json")
        ? [fileLink("noise-study/lag-dependence.json", "↓ Faint residual lag tests")] : []),
    ]));
  }).catch(() => { content.textContent = "Held-out comparison unavailable in this data root."; });
  return panel("Held-out context comparison", "Estimated bytes saved per dataset after probability tables and any label map.", [content]);
}

function repeatScenePanel(report, detectorStudy) {
  const region = element("select", {"aria-label": "Stripe 82 region"});
  const band = element("select", {"aria-label": "Stripe 82 filter"});
  const blend = element("select", {"aria-label": "Registered sky weight"});
  const content = element("div");
  options(region, [["m2", "M2 core"], ["comparison", "Nearby comparison field"]]);
  options(blend, [["0.25", "25%"], ["0.5", "50%"], ["1.0", "100%"]], "0.5");
  const cost = (row, guide) => row.baseline.estimated_bytes - row[guide][blend.value].estimated_bytes;
  const draw = () => {
    const scene = report[region.value];
    const selected = scene.bands[band.value];
    const frames = Object.entries(selected.frames);
    const seeing = Boolean(frames[0]?.[1].seeing);
    const summaryHeaders = ["Filter", "Matched pixels", "Baseline bytes", "Saved with one guide", "Saved with median sky"];
    const frameHeaders = ["Held-out exposure", "Matched pixels", "Baseline error (counts)", "Median sky error (counts)", "Estimated bytes saved"];
    if (seeing) {
      summaryHeaders.push("Saved with seeing match");
      frameHeaders.push("PSF width (arcsec)", "Sharper donors", "Saved with seeing match");
    }
    content.replaceChildren(
      element("p", {class: "coding-formula",
        text: `blended prediction = baseline + round(${blend.value} × (registered sky − baseline))`}),
      element("p", {class: "coding-explanation",
        text: `Median sky uses runs ${scene.training_runs.join(", ")}. The measured native pixels come from ${scene.holdout_runs.length} other runs. The guide contributes where its predicted signal exceeds two central noise widths. Estimates cover the matched patch and its residual tables.`}),
      ...(seeing ? [element("p", {class: "coding-explanation", text:
        "Seeing matching blurs sharper exposures to the target PSF width. A pixel uses the matched median when at least two donor exposures cover it."})] : []),
      researchTable(summaryHeaders, Object.entries(scene.bands).map(([key, result]) => {
        const rows = Object.values(result.frames);
        return [key, count(rows.reduce((n, row) => n + row.pixels, 0)),
          count(rows.reduce((n, row) => n + row.baseline.estimated_bytes, 0)),
          count(rows.reduce((n, row) => n + cost(row, "single"), 0)),
          count(rows.reduce((n, row) => n + cost(row, "stack"), 0)),
          ...(seeing ? [count(rows.reduce((n, row) => n + cost(row, "seeing"), 0))] : [])];
      })),
      element("div", {class: "research-actions"}, [
        element("button", {class: "button secondary small", text: "Explore median sky", click: () => openFile(selected.scene)}),
        fileLink(selected.scene, "↓ Median FITS"),
        fileLink(seeing ? "stripe82-m2/seeing-screen.json" : "stripe82-m2/repeat-screen.json", "↓ Per-run results"),
        ...(seeing ? [fileLink("stripe82-m2/seeing.json", "↓ SDSS observing metadata")] : []),
      ]),
      researchTable(frameHeaders, frames.map(([name, row]) => [
        element("button", {class: "text-button", text: name, click: () => openFile(`stripe82-m2/${name}`)}),
        count(row.pixels), number(row.baseline.mae_counts), number(row.stack[blend.value].mae_counts), count(cost(row, "stack")),
        ...(seeing ? [number(row.psf_width_arcsec), count(row.psf_matched_donors), count(cost(row, "seeing"))] : []),
      ])),
    );
  };
  options(band, Object.keys(report.m2.bands).map((key) => [key, bandNames[key]]), "g");
  region.addEventListener("change", draw);
  band.addEventListener("change", draw);
  blend.addEventListener("change", draw);
  draw();
  return panel("Repeated sky around M2", "Compare held-out detector predictions using registered exposures from independent runs.", [
    element("div", {class: "study-controls"}, [
      element("label", {class: "field"}, ["Region", region]),
      element("label", {class: "field"}, ["Filter", band]),
      element("label", {class: "field"}, ["Guide weight", blend]),
    ]), content,
    ...(detectorStudy ? [panel("Full-frame detector screen", "Estimated bytes for independent frames, including probability tables and reconstruction side data.", [
      researchTable(["Split", "Frames", "Downloaded bytes", "Coarse-to-fine estimate", "Estimated reduction"],
        Object.entries(detectorStudy).map(([split, result]) => [
          split === "holdout" ? "Held-out runs" : "Development", count(Object.keys(result.frames).length),
          count(result.summary.downloaded_bytes), count(result.summary.coarse_to_fine_estimate),
          pct(100 * (1 - result.summary.coarse_to_fine_estimate / result.summary.downloaded_bytes), 2),
        ])),
      element("div", {class: "research-actions"}, [fileLink("stripe82-m2/count-screen.json", "↓ Full-frame estimates")]),
    ])] : []),
  ]);
}

function renderModels(project) {
  const root = el("models-content");
  const key = el("model-target").value;
  if (key === "stripe82-m2" && project.stripe82_repeat) {
    root.replaceChildren(repeatScenePanel(project.stripe82_repeat, project.stripe82_count_screen));
    return;
  }
  const target = project.models?.[key];
  if (!target) { root.replaceChildren(element("div", {class: "panel empty", text: "No saved fit for this target in the current data root."})); return; }
  const report = target.evaluation;
  const testRows = [];
  for (const [label, groups] of [["Spatial holdout", report.test], ["Repeat exposure", report.independent_run]]) {
    for (const [region, data] of Object.entries(groups?.[report.selected] || {})) {
      const base = groups.circular?.[region]?.bands.r?.median_absolute_error;
      const fitted = data.bands.r?.median_absolute_error;
      testRows.push([`${region} · ${label}`, count(data.pixels), number(base), number(fitted),
        base ? pct(100 * (1 - fitted / base)) : "—"]);
    }
  }
  const components = target.model.components.filter((item) => item.kind === "galaxy");
  const psf = report.point_sources || {};
  const psfRows = Object.keys(psf.metrics?.moffat || {}).map((band) => [
    band, psf.preferred_by_band[band], number(psf.metrics.gaussian[band]?.median_mae_over_sky_sigma),
    number(psf.metrics.moffat[band]?.median_mae_over_sky_sigma),
    number(psf.metrics.moffat[band]?.median_fwhm_arcsec),
  ]);
  const starValidation = target.star_validation;
  const starRows = Object.entries(starValidation?.by_band || {}).flatMap(([band, groups]) => {
    const result = groups.all;
    return result ? [[band, count(result.measurements), number(result.median_unpropagated_error),
      number(result.median_centroid_error), pct(100 * result.median_paired_peak_error_reduction)]] : [];
  });
  root.replaceChildren(statStrip([
    ["GALAXY COMPONENTS", count(components.length), "Fitted geometry and per-band intensities"],
    ["TRAINING PIXELS", count(report.pixels.training), "Spatially partitioned grid"],
    ["REPEAT PIXELS", count(report.pixels.independent_run), "Locations with independent exposures"],
    ["POINT SOURCES", count(psf.sources || 0), "Held-out detector measurements"],
  ]), element("div", {class: "research-grid"}, [
    panel("Fitted components", `Selected configuration: ${report.selected.replaceAll("_"," ")}`, [
      researchTable(["Object", "Axis ratio", "Angle", "Modes"], components.map((row) => [
        row.name, number(row.axis_ratio), `${number(row.angle_deg)}°`, row.harmonics.join(", ") || "Radial",
      ])), element("div", {class: "research-actions"}, [
        fileLink(`${key}-scene/model.json`, "↓ Model configuration"),
        fileLink(`${key}-scene/model-evaluation.json`, "↓ Validation results"),
        ...(key === "m51" && state.fileById.has("m51-scene/m51-scene-diagnostics.png")
          ? [fileLink("m51-scene/m51-scene-diagnostics.png", "↓ Diagnostic image")] : []),
      ]),
    ]),
    panel("Seeing profiles", "Held-out error in sky-noise units",
      [researchTable(["Band", "Preferred", "Gaussian", "Moffat", "Moffat FWHM ″"], psfRows)]),
  ]), panel("Galaxy validation", "Median absolute r-band error in nanomaggies per native pixel",
    [researchTable(["Region / split", "Pixels", "Circular", "Fitted", "Reduction"], testRows)]),
  ...(starRows.length ? [element("div", {class: "band-panel"}, [
    panel("Gaia star map validation", `Whole-run holdouts across ${starValidation.frames} exposures. Peak errors are paired against a scene with zero stellar signal.`, [
      researchTable(["Band", "Clean detections", "J2016 centroid error (px)", "Epoch-corrected (px)", "Peak error reduction"], starRows),
      ...(starValidation.bright_held_out?.measurements ? [element("p", {class: "empty", text:
        `Bright-star profiles · ${count(starValidation.bright_held_out.measurements)} held-out measurements · ${pct(100 * starValidation.bright_held_out.median_peak_reduction)} median peak-error reduction`})] : []),
      element("div", {class: "research-actions"}, [
        fileLink(`star-maps/${key}-stars.json`, "↓ Fitted star map"),
        fileLink(`star-maps/${key}-validation.json`, "↓ Validation statistics"),
      ]),
    ]),
  ])] : []));
}

async function showProject() {
  const page = state.activePage;
  const target = el(`${page}-content`);
  if (!state.project) target.replaceChildren(element("div", {class: "panel empty", text: "Loading saved research results…"}));
  try {
    if (!state.project || page === "compression") state.project = await requestJSON("/api/project");
    if (state.activePage !== page) return;
    if (page === "compression") renderCompression(state.project);
    if (page === "models") renderModels(state.project);
  } catch (error) {
    target.replaceChildren(element("div", {class: "panel empty", text: error.message}));
  }
}

el("model-target").addEventListener("change", () => { if (state.project) renderModels(state.project); });
el("inspect-coding").addEventListener("click", () => {
  state.codingFrame = state.selected.id;
  location.hash = "compression";
});

async function initialize() {
  updateScope();
  try {
    const catalog = await requestJSON("/api/catalog");
    state.files = catalog.files;
    state.datasets = catalog.datasets;
    state.fileById = new Map(state.files.map((item) => [item.id, item]));
    state.datasetById = new Map(state.datasets.map((item) => [item.id, item]));
    state.views = catalog.views || [];
    state.archiveDatasets = new Set(catalog.archive_datasets || [".", "m51", "m101"]);
    if (state.fileById.has("stripe82-m2/repeat-screen.json") || state.fileById.has("stripe82-m2/seeing-screen.json")) {
      el("model-target").append(new Option("Stripe 82 · M2", "stripe82-m2"));
    }
    for (const id of capabilityPages) document.querySelector(`[data-page="${id}"]`).hidden = !state.views.includes(id);
    el("connection").className = "top-status live";
    el("connection").replaceChildren(element("span"), " Local data connected");
    text("sidebar-size", `${count(state.files.length)} files · ${bytes(catalog.total_bytes)}`);
    options(el("source-kind"), Object.entries(sources).filter(([key]) =>
      state.files.some((item) => item.sampleable && item.provenance === key)));
    filterDatasets(el("source-kind").value);
    options(el("library-source"), [["", "All sources"], ...Object.entries(sources)]);
    options(el("library-dataset"), [["", "All datasets"], ...state.datasets.map((item) => [item.id, item.label])]);
    options(el("library-kind"), [["", "All types"], ...[...new Set(state.files.map((item) => item.kind))].sort().map((kind) => [kind, kind])]);
    el("dataset-cards").replaceChildren(...state.datasets.map((item) =>
      element("button", {class: "panel dataset-card", click: () => {
        el("library-dataset").value = item.id;
        state.libraryPage = 0; renderLibrary();
      }}, [element("h2", {text: item.label}), element("p", {text: item.description}),
        element("span", {text: `${count(item.files)} files · ${bytes(item.bytes)}`})])));
    const requested = new URLSearchParams(location.search).get("frame");
    const preferred = state.fileById.get(requested) || state.fileById.get("m51/frame-r-003699-6-0100.fits.bz2");
    if (preferred?.sampleable) {
      filterDatasets(preferred.provenance, preferred.dataset);
      updateDataset(preferred.dataset, preferred.band || "all", preferred.id);
    } else if (el("dataset").value) updateDataset(el("dataset").value, "all");
    await route();
  } catch (error) {
    el("connection").className = "top-status error";
    el("connection").replaceChildren(element("span"), " Data unavailable");
    text("image-placeholder", error.message);
    status(error.message, "error");
  }
}

initialize();
