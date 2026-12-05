const percent = (value, digits = 2) => (100 * value).toFixed(digits) + "%";
const pageUrl = number => "star.html?star=" + number;

function element(tag, text, className) {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  if (className) node.className = className;
  return node;
}

function stamp(star, row, column, label) {
  const panel = element("div", undefined, "stamp");
  const photo = element("img");
  photo.src = "star-" + String(star.number).padStart(2, "0") + ".png";
  photo.alt = label;
  photo.style.left = (-100 * column) + "%";
  photo.style.top = (-100 * row) + "%";
  panel.append(photo);
  return panel;
}

function median(values) {
  const sorted = [...values].sort((a, b) => a - b);
  const half = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[half] : (sorted[half - 1] + sorted[half]) / 2;
}

function overview(report) {
  const summaries = Object.entries(report.models).map(([model, name]) => {
    const errors = report.stars.map(star => star.results[model].heldout_error);
    return { name, median: median(errors), worst: Math.max(...errors) };
  });
  const maximum = Math.max(...summaries.map(item => item.median));
  const performance = document.querySelector("#model-performance");
  for (const item of summaries) {
    const row = element("div", undefined, "model-row");
    const track = element("div", undefined, "model-track");
    track.setAttribute("aria-hidden", "true");
    const bar = element("span");
    bar.style.width = percent(item.median / maximum);
    track.append(bar);
    row.append(element("span", item.name), track, element("strong", percent(item.median)));
    performance.append(row);
  }
  const best = [...summaries].sort((a, b) => a.median - b.median)[0];
  const repeat = median(report.stars.map(star => star.empirical_repeat.heldout_error));
  const maxFlux = Math.max(...report.stars.map(star => Math.abs(star.results.empirical.flux_error)));
  document.querySelector("#summary").textContent =
    best.name + " had the lowest median error (" + percent(best.median) +
    "), with a worst-star error of " + percent(best.worst) +
    ". The learned profile’s median was " + percent(repeat) +
    " with a second split. Its aperture flux error stayed within " + percent(maxFlux) +
    " on all ten stars.";
  const gallery = document.querySelector("#gallery");
  for (const star of report.stars) {
    const link = element("a", undefined, "thumb");
    link.href = pageUrl(star.number);
    link.append(stamp(star, 0, 0, "Observed cutout for star " + star.number),
                element("strong", "Star " + star.number),
                element("small", "Gaia G " + star.gaia_g.toFixed(2)),
                element("small", "Best fit " + percent(star.results[star.best].heldout_error)));
    gallery.append(link);
  }
}

function detail(report) {
  const parameter = new URLSearchParams(location.search).get("star");
  const index = parameter === null ? 1 : Number(parameter);
  const star = report.stars.find(item => item.number === index);
  if (!star) throw new Error("Choose a star from the ten-star overview.");
  const title = "Star " + star.number;
  document.title = title + " · Astro Party";
  document.querySelector("#star-title").textContent = title;
  document.querySelector("#star-meta").textContent =
    "Gaia DR3 " + star.source_id + " · G " + star.gaia_g.toFixed(2) +
    " · detector pixel (" + star.x + ", " + star.y + ") · " + report.date +
    " · " + report.source;
  const select = document.querySelector("#model-select");
  const models = Object.entries(report.models);
  for (const [key, name] of models) {
    const option = element("option", name);
    option.value = key;
    select.append(option);
  }
  select.value = star.best;
  const panels = document.querySelector("#panels");
  const scores = document.querySelector("#score-rows");
  function update() {
    const row = models.findIndex(([key]) => key === select.value);
    panels.replaceChildren(...["Observation", "Model fit", "Synthetic exposure", "Residual"].map((label, column) => {
      const panel = element("div");
      panel.append(stamp(star, row, column, label + " for " + title.toLowerCase()),
                   element("span", label, "panel-label"));
      return panel;
    }));
    scores.replaceChildren(...models.map(([key, name]) => {
      const result = star.results[key];
      const line = element("tr", undefined, key === select.value ? "selected" : "");
      const heading = element("th", name);
      heading.scope = "row";
      const sign = result.flux_error > 0 ? "+" : "";
      line.append(heading, element("td", percent(result.heldout_error)),
                  element("td", sign + percent(result.flux_error)),
                  element("td", result.wing_rmse.toFixed(4)));
      return line;
    }));
    const result = star.results[select.value];
    document.querySelector("#noise-floor").textContent =
      "Estimated core error from sky and photon noise: " + percent(result.noise_floor) + ".";
  }
  select.addEventListener("change", update);
  update();
  const nav = document.querySelector("#star-nav");
  for (const offset of [-1, 1]) {
    if (index + offset < 1 || index + offset > report.stars.length) continue;
    const link = element("a", offset < 0 ? "Previous star" : "Next star");
    link.href = pageUrl(index + offset);
    nav.append(link);
  }
}

fetch("measurements.json").then(response => {
  if (!response.ok) throw new Error("Star measurements are unavailable.");
  return response.json();
}).then(report => {
  if (document.querySelector("main").dataset.page === "overview") overview(report);
  else detail(report);
}).catch(error => { document.querySelector("#error").textContent = error.message; });
