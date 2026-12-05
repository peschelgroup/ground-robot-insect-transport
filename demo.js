"use strict";

const ROWS = 6;
const COLUMNS = 12;
const field = Array.from({ length: ROWS * COLUMNS }, (_, id) => ({
  id, row: Math.floor(id / COLUMNS), column: id % COLUMNS,
}));
const corridors = { interior: [2, 3], edge: [0, 5], alternating: [0, 2, 4] };
const colors = {
  background: "#f2eee1", row: "#dfd4b7", plant: "#8a805f",
  visit: "#135940", inspect: "#ac5a19", route: "#9bb7a6", robot: "#18372a",
};

function routeFor(name) {
  return corridors[name].flatMap((row, index) => {
    const rowSites = field.filter(site => site.row === row);
    return index % 2 === 0 ? rowSites : rowSites.reverse();
  });
}

function evenlySpaced(sites, count) {
  return Array.from({ length: count }, (_, index) =>
    sites[Math.floor((index + 0.5) * sites.length / count)]);
}

function inspectionPlan(route, count, priority) {
  return new Set(evenlySpaced(priority ? route : field, count).map(site => site.id));
}

const elements = Object.fromEntries([
  "field", "route", "budget", "budget-value", "plan-description", "reset", "step",
  "step-label", "play", "speed", "visited-count", "overlap-count", "outside-count", "completed",
].map(id => [id, document.getElementById(id)]));
const canvas = elements.field;
const context = canvas.getContext("2d");
const choices = [...document.querySelectorAll('input[name="plan"]')];
let route = routeFor("interior");
let inspections = new Set();
let step = 0;
let animation = null;
let lastStepTime = null;

function render() {
  const visited = new Set(route.slice(0, step).map(site => site.id));
  const overlapping = [...inspections].filter(id => visited.has(id)).length;
  elements["step-label"].value = "Step " + step + " of " + route.length;
  elements.step.value = step;
  elements["visited-count"].textContent = visited.size;
  elements["overlap-count"].textContent = overlapping;
  elements["outside-count"].textContent = inspections.size - overlapping;
  if (!context) return;

  const { width, height } = canvas.getBoundingClientRect();
  if (!width || !height) return;
  const pixelRatio = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = Math.round(width * pixelRatio);
  canvas.height = Math.round(height * pixelRatio);
  context.setTransform(pixelRatio, 0, 0, pixelRatio, 0, 0);
  const cellWidth = width / (COLUMNS + 1);
  const cellHeight = height / (ROWS + 1);
  const mark = Math.min(cellWidth, cellHeight);
  const position = site => [cellWidth * (site.column + 1), cellHeight * (site.row + 1)];
  context.fillStyle = colors.background;
  context.fillRect(0, 0, width, height);

  for (let row = 0; row < ROWS; row++) {
    context.fillStyle = colors.row;
    context.fillRect(cellWidth * 0.5, cellHeight * (row + 0.78), width - cellWidth, cellHeight * 0.44);
  }

  context.beginPath();
  route.forEach((site, index) => {
    const [x, y] = position(site);
    if (index === 0) context.moveTo(x, y);
    else context.lineTo(x, y);
  });
  context.strokeStyle = colors.route;
  context.lineWidth = 2;
  context.stroke();

  for (const site of field) {
    const [x, y] = position(site);
    const isVisited = visited.has(site.id);
    const isInspected = inspections.has(site.id);
    const radius = isVisited ? mark * 0.16 : mark * 0.09;
    context.beginPath();
    context.arc(x, y, radius, 0, Math.PI * 2);
    context.fillStyle = isVisited ? colors.visit : colors.plant;
    context.fill();
    if (isInspected) {
      const half = mark * 0.29;
      context.beginPath();
      context.moveTo(x, y - half);
      context.lineTo(x + half, y);
      context.lineTo(x, y + half);
      context.lineTo(x - half, y);
      context.closePath();
      context.lineWidth = isVisited ? 3 : 2;
      context.strokeStyle = colors.inspect;
      context.stroke();
    }
  }

  if (step > 0) {
    const [x, y] = position(route[step - 1]);
    context.strokeStyle = colors.robot;
    context.lineWidth = 2.5;
    context.strokeRect(x - mark * 0.37, y - mark * 0.37, mark * 0.74, mark * 0.74);
  }
}

function pause() {
  if (animation !== null) window.cancelAnimationFrame(animation);
  animation = null;
  lastStepTime = null;
  elements.play.textContent = "Play";
}

function updateSettings(restart = false) {
  pause();
  route = routeFor(elements.route.value);
  const count = Number(elements.budget.value);
  const priority = choices.find(choice => choice.checked).value === "targeted";
  inspections = inspectionPlan(route, count, priority);
  elements["budget-value"].value = count;
  elements["plan-description"].textContent = priority
    ? "The inspection plan concentrates on locations along the selected route."
    : "The inspection plan spreads locations across the field, including areas beyond the selected route.";
  elements.step.max = route.length;
  step = restart ? 0 : Math.min(step, route.length);
  elements.completed.textContent = "";
  render();
}

function animate(timestamp) {
  if (lastStepTime === null) lastStepTime = timestamp;
  if (timestamp - lastStepTime >= 250 / Number(elements.speed.value)) {
    step++;
    lastStepTime = timestamp;
    render();
  }
  if (step >= route.length) {
    pause();
    elements.completed.textContent = "Route complete. The final inspection coverage is shown below the map.";
    return;
  }
  animation = window.requestAnimationFrame(animate);
}

elements.play.addEventListener("click", () => {
  if (animation !== null) {
    pause();
    return;
  }
  if (step >= route.length) step = 0;
  elements.completed.textContent = "";
  render();
  elements.play.textContent = "Pause";
  animation = window.requestAnimationFrame(animate);
});
elements.step.addEventListener("input", () => {
  pause();
  step = Number(elements.step.value);
  render();
});
elements.route.addEventListener("change", () => updateSettings(true));
elements.budget.addEventListener("input", () => updateSettings());
choices.forEach(choice => choice.addEventListener("change", () => updateSettings()));
elements.reset.addEventListener("click", () => {
  elements.route.value = "interior";
  elements.budget.value = 8;
  elements.speed.value = 1;
  choices[0].checked = true;
  updateSettings(true);
});
new ResizeObserver(render).observe(canvas);
updateSettings(true);
