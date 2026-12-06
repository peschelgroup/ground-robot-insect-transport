"use strict";

const ROWS = 10;
const COLS = 20;
const SIZE = ROWS * COLS;
const FINAL_DAY = 104;
const number = new Intl.NumberFormat("en-US", { maximumFractionDigits: 1 });

const route = Array.from({ length: SIZE }, (_, position) => {
  const row = Math.floor(position / COLS);
  const offset = position % COLS;
  return row * COLS + (row % 2 === 0 ? offset : COLS - 1 - offset);
});
const neighbors = new Array(SIZE);
for (let i = 0; i < SIZE; i++) {
  const col = i % COLS;
  neighbors[i] = [
    col > 0 ? i - 1 : i, col < COLS - 1 ? i + 1 : i,
    i >= COLS ? i - COLS : i, i < SIZE - COLS ? i + COLS : i,
  ];
}

function initialField() {
  const population = new Float64Array(SIZE);
  for (const [row, col, aphids] of [[2, 4, 55], [2, 5, 30], [3, 4, 20], [6, 13, 65], [6, 14, 38], [7, 13, 24]]) {
    population[row * COLS + col] = aphids;
  }
  return population;
}

function biology(population, day) {
  const next = new Float64Array(SIZE);
  population.forEach((count, i) => {
    const grown = count * (1 + 0.12 * (1 - count / 180) - 0.02);
    const walkers = grown * (grown >= 126 ? 0.03 : 0.01);
    const winged = grown >= 144 ? grown * 0.025 : 0;
    next[i] += grown - walkers - winged;
    neighbors[i].forEach((target, j) => { next[target] += walkers * (j < 2 ? 1 / 3 : 1 / 6); });
    next[(i * 37 + day * 19 + 43) % SIZE] += winged;
  });
  return next;
}

function robotPass(population, contact, transferDays, day) {
  let load = 0;
  for (const i of route) {
    const count = population[i];
    if (count >= 1) {
      const collected = count * 0.08 * contact;
      population[i] -= collected;
      load += collected;
    } else if (load >= 1) {
      const released = load * 0.55 * contact;
      population[i] += released;
      load -= released;
      if (population[i] >= 1) transferDays[i] = day;
    }
  }
}

function metrics(population, pastExposure = 0) {
  let plants = 0;
  let aphids = 0;
  for (const count of population) {
    if (count >= 1) plants++;
    aphids += count;
  }
  return { plants, aphids, exposure: pastExposure + aphids / SIZE };
}

function runScenario(arrival, interval) {
  let control = initialField();
  let robot = control.slice();
  let controlExposure = 0;
  let robotExposure = 0;
  const transferDays = new Int16Array(SIZE).fill(-1);
  const passCount = Math.floor((FINAL_DAY - arrival) / interval);
  const history = [];
  for (let day = arrival; day <= FINAL_DAY; day++) {
    const elapsed = day - arrival;
    const pass = elapsed % interval === 0 && elapsed / interval < passCount;
    const contact = Math.max(0, Math.min(1, (day - 48) / 24));
    const beforePass = pass ? robot.slice() : null;
    if (day > arrival && pass && contact > 0) robotPass(robot, contact, transferDays, day);
    const controlStats = metrics(control, controlExposure);
    const robotStats = metrics(robot, robotExposure);
    history.push({ day, pass, contact, beforePass, control: control.slice(), robot: robot.slice(),
      transferred: [...transferDays].map(mark => mark === day), controlStats, robotStats });
    controlExposure = controlStats.exposure;
    robotExposure = robotStats.exposure;
    if (day === arrival && pass && contact > 0) robotPass(robot, contact, transferDays, day);
    if (day < FINAL_DAY) {
      control = biology(control, day + 1);
      robot = biology(robot, day + 1);
    }
  }
  return history;
}

const elements = Object.fromEntries([...document.querySelectorAll("[id]")].map(el => [el.id, el]));
let history = [];
let current = 0;
let passProgress = 1;
let frame = null;
let startTime = null;
const shade = ["#a1a48f", "#e28b28", "#a94725", "#662522"];

function canvasSurface(canvas) {
  const { width, height } = canvas.getBoundingClientRect();
  const ctx = canvas.getContext("2d");
  if (!ctx || !width || !height) return null;
  const scale = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = Math.round(width * scale);
  canvas.height = Math.round(height * scale);
  ctx.setTransform(scale, 0, 0, scale, 0, 0);
  return { ctx, width, height };
}

function drawRobotRoute(ctx, width, xStep, yStep, size) {
  const left = xStep / 2;
  const right = width - left;
  const vertices = [];
  for (let row = 0; row < ROWS; row++) {
    const aisle = (row + 1.5) * yStep;
    const [start, end] = row % 2 === 0 ? [left, right] : [right, left];
    vertices.push([start, aisle], [end, aisle]);
  }

  let remaining = passProgress * (ROWS * (right - left) + (ROWS - 1) * yStep);
  let [x, y] = vertices[0];
  let heading = 0;
  ctx.beginPath();
  ctx.moveTo(x, y);
  for (const [nextX, nextY] of vertices.slice(1)) {
    const dx = nextX - x;
    const dy = nextY - y;
    const length = Math.hypot(dx, dy);
    const distance = Math.min(remaining, length);
    x += dx * distance / length;
    y += dy * distance / length;
    heading = Math.atan2(dy, dx);
    ctx.lineTo(x, y);
    if (remaining <= length) break;
    remaining -= length;
  }
  ctx.strokeStyle = "#477d9d";
  ctx.lineWidth = Math.max(1.1, size * 0.1);
  ctx.lineJoin = "round";
  ctx.stroke();

  ctx.save();
  ctx.translate(x, y);
  ctx.rotate(heading);
  ctx.fillStyle = "#173a54";
  ctx.fillRect(-size * 0.29, -size * 0.13, size * 0.58, size * 0.26);
  ctx.restore();
}

function drawField(canvas, population, path, marks) {
  const surface = canvasSurface(canvas);
  if (!surface) return;
  const { ctx, width, height } = surface;
  const xStep = width / (COLS + 2);
  const yStep = height / (ROWS + 1);
  const size = Math.min(xStep, yStep);
  const point = i => [xStep * (i % COLS + 1.5), yStep * (Math.floor(i / COLS) + 1)];
  ctx.fillStyle = "#f2eee1";
  ctx.fillRect(0, 0, width, height);
  ctx.fillStyle = "#ded4b7";
  for (let row = 1; row <= ROWS; row++) ctx.fillRect(xStep, row * yStep - size * 0.22, width - 2 * xStep, size * 0.44);
  if (path) drawRobotRoute(ctx, width, xStep, yStep, size);
  population.forEach((count, i) => {
    const level = count < 1 ? 0 : count < 25 ? 1 : count < 150 ? 2 : 3;
    const [x, y] = point(i);
    ctx.beginPath();
    ctx.arc(x, y, size * [0.13, 0.21, 0.27, 0.33][level], 0, Math.PI * 2);
    ctx.fillStyle = shade[level];
    ctx.fill();
    if (marks?.[i] && passProgress >= 1) {
      ctx.strokeStyle = "#173a54";
      ctx.lineWidth = 1;
      ctx.stroke();
    }
  });
}

function drawTrend() {
  const surface = canvasSurface(elements.trend);
  if (!surface) return;
  const { ctx, width, height } = surface;
  const left = 31;
  const right = width - 20;
  const bottom = height - 22;
  const top = 12;
  const max = Math.max(20, Math.ceil(Math.max(...history.map(item => Math.max(item.controlStats.plants, item.robotStats.plants))) / 20) * 20);
  const x = i => left + i * (right - left) / (history.length - 1);
  const y = value => bottom - value * (bottom - top) / max;
  ctx.font = "11px system-ui";
  ctx.fillStyle = "#4e6357";
  ctx.strokeStyle = "#d6dfd6";
  for (const value of [0, max / 2, max]) {
    ctx.beginPath();
    ctx.moveTo(left, y(value));
    ctx.lineTo(right, y(value));
    ctx.stroke();
    ctx.fillText(value, 3, y(value) + 4);
  }
  ctx.fillText(history[0].day, left, height - 5);
  ctx.fillText(FINAL_DAY, right - 18, height - 5);
  ctx.strokeStyle = "#687465";
  ctx.beginPath();
  ctx.moveTo(x(current), top);
  ctx.lineTo(x(current), bottom);
  ctx.stroke();

  for (const [key, color, dash] of [["controlStats", "#216552", [4, 4]], ["robotStats", "#a94725", []]]) {
    ctx.beginPath();
    ctx.setLineDash(dash);
    ctx.strokeStyle = color;
    ctx.lineWidth = 2;
    for (let i = 0; i <= current; i++) {
      const coord = [x(i), y(history[i][key].plants)];
      if (i === 0) ctx.moveTo(...coord);
      else ctx.lineTo(...coord);
    }
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.beginPath();
    ctx.arc(x(current), y(history[current][key].plants), 2.8, 0, 2 * Math.PI);
    ctx.fillStyle = color;
    ctx.fill();
  }
}

function render() {
  const state = history[current];
  elements.day.value = state.day;
  elements.day.setAttribute("aria-valuetext", "Day " + state.day + " after planting");
  elements["day-label"].value = "Day " + state.day + " after planting";
  elements["pass-label"].textContent = current === 0
    ? "Aphids arrive. Both fields have the same starting infestation."
    : state.pass
      ? (state.contact === 0 ? "Robot pass before canopy contact. Natural dispersal continues in both fields." : "Robot pass through the canopy. Outlined plants indicate new colonies established during this pass.")
      : "No robot pass today. Aphids grow and spread naturally in both fields.";
  for (const group of ["control", "robot"]) {
    for (const key of ["plants", "aphids", "exposure"]) {
      elements[group + "-" + key].textContent = number.format(state[group + "Stats"][key]);
    }
  }
  const displayedRobot = state.pass && passProgress < 1 ? state.beforePass : state.robot;
  drawField(elements["control-map"], state.control, false);
  drawField(elements["robot-map"], displayedRobot, state.pass, state.transferred);
  drawTrend();
}

function stopPlayback() {
  if (frame !== null) cancelAnimationFrame(frame);
  frame = startTime = null;
  passProgress = 1;
  elements.play.textContent = "Play";
}

function announce() {
  const state = history[current];
  elements.announcement.textContent = "Day " + state.day + ". Control: " + state.controlStats.plants
    + " infested plants. Robot field: " + state.robotStats.plants + " infested plants.";
}

function tick(now) {
  if (startTime === null) startTime = now;
  const activePass = history[current].pass;
  const elapsed = (now - startTime) * Number(elements.speed.value);
  const duration = activePass ? 760 : 155;
  if (activePass && passProgress < 1) {
    passProgress = Math.min(1, elapsed / 570);
    render();
  }
  if (elapsed >= duration) {
    if (current === history.length - 1) {
      stopPlayback();
      render();
      announce();
      return;
    }
    current++;
    startTime = now;
    passProgress = history[current].pass ? 0 : 1;
    render();
  }
  frame = requestAnimationFrame(tick);
}

function applyScenario() {
  stopPlayback();
  const arrival = Number(elements.arrival.value);
  history = runScenario(arrival, Number(elements.interval.value));
  elements.day.min = arrival;
  current = 0;
  render();
  announce();
}

elements.play.addEventListener("click", () => {
  if (frame !== null) {
    stopPlayback();
    render();
    announce();
    return;
  }
  if (current === history.length - 1) current = 0;
  elements.play.textContent = "Pause";
  if (current === 0 && history[0].pass) passProgress = 0;
  render();
  frame = requestAnimationFrame(tick);
});
elements.day.addEventListener("input", () => {
  stopPlayback();
  current = Number(elements.day.value) - Number(elements.day.min);
  render();
  announce();
});
elements.arrival.addEventListener("change", applyScenario);
elements.interval.addEventListener("change", applyScenario);
elements.reset.addEventListener("click", () => {
  elements.arrival.value = "30";
  elements.interval.value = "7";
  elements.speed.value = "1";
  applyScenario();
});

const observer = new ResizeObserver(render);
for (const id of ["control-map", "robot-map", "trend"]) observer.observe(elements[id]);
applyScenario();
