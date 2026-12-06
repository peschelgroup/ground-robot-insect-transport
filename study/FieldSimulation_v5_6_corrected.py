# Local corrected copy: conservative collection and daily extinction.
# ============================================================
#  Field Simulation – v5.6
#  NEW in v5.6: wingless (walking) dispersal revised to match the literature:
#    1. Baseline walking at every density: each day WALK_BASE_RATE (default
#       1 %) of the aphids on each infested plant walk to a neighbouring plant
#       (walking rate independent of density: Lombaert et al. 2006).
#    2. Crowding adds WALK_CROWD_EXTRA (2 %) when N/K >= 0.7 (Zhang 2002).
#    3. Direction: WALK_WITHIN_ROW_SHARE (2/3) of walkers go to the two
#       neighbours in the same row, the rest to the six plants in the adjacent
#       rows (Univ. of Maine potato aphid study: most movement within rows,
#       up to one-third between rows).
#    4. Whole aphids: the number of walkers and of winged emigrants is drawn
#       as a whole number by stochastic rounding (same mean), so fractions of
#       an aphid can no longer start colonies.
#    5. CROSS_ROW_SURVIVAL (default 1.0): share of between-row walkers that
#       survive the walk over bare soil.
#  NEW in v5.5: season timeline in days after planting (DAP), soybean
#    (average stage durations, UMN Extension):
#      aphid arrival     default 30 DAP (≈V3)   – simulation starts here
#      contact start     default 49 DAP (≈V8)   – robot begins touching plants
#      full contact      default 72 DAP         – canopy closure, 30-in. rows
#      season end        default 104 DAP (≈R6.5) – simulation stops here
#    The share of plants the robot touches rises linearly from 0 at contact
#    start to 1 at full contact. Untouched plants cannot give or receive
#    insects. Rounds per cycle follow from the season length and pass
#    interval. Replaces the v5.4 "contact from day" setting.
#  NEW in v5.4:
#    1. Default plant spacing 0.17 ft (≈6 plants per foot of 30-in. row,
#       ≈102,000 plants/acre – the recommended soybean stand).
#    2. Robot detachment probability entered PER FOOT of travel (h_ft) and
#       converted to the per-plant value used by the release equation:
#           h_plant = 1 − (1 − h_ft) ** plant_spacing
#       so release distances in feet stay the same at any plant spacing.
#       h_ft = 0.36 reproduces the previous h = 0.2 at 0.5-ft spacing.
#    3. Cell size of the field display chosen automatically so both fields
#       fit on screen.
#    4. Default initial conditions set to the thesis design:
#       30 infested plants, 100–1,000 insects per plant.
#  CHANGED in v5.3: dispersal thresholds swapped to match the biology —
#       walking (neighbour) dispersal starts first, at N/K >= 0.7;
#       winged dispersal only under heavier crowding, at N/K >= 0.8.
#  NEW in v5.2:
#    1. Damage color scale from Mensah et al. (2005, Crop Science 45:2228-2233)
#       soybean aphid rating scale: 0 | 1–100 | 101–300 | 301–800 | >800
#       aphids per plant.
#    2. Damage index (DI, 0–100 %) per field, Mensah et al. (2005):
#       DI = Σ(rating × plants in rating) / (4 × total plants) × 100
#    3. Cumulative aphid-days (CAD) per plant, and number of plants whose CAD
#       exceeds the economic injury level of ≈5,560 CAD (Ragsdale et al. 2007,
#       as summarized by Hodgson, Iowa State Univ.).
#  FIXES in v5.1:
#    1. Dispersal no longer double-counts the existing population of
#       plants that receive dispersing aphids (neighbour + winged).
#    2. Robot load is conserved: each drop takes aphids from what the
#       robot is carrying (max 5–50 per drop) and subtracts them.
#  NEW in v5: per-plant carrying capacity. Each plant gets its own
#       K drawn uniformly from [K·(1−v), K·(1+v)] (default v = 20%).
#       The same K map is shared by the Control and Robot fields
#       within a Monte Carlo run, and redrawn for each new MC run.
#  v4: GUI controls for insect range per plant, row spacing,
#       and plant spacing within rows.
#  FEATURES: Dual fields (Control vs Robot), logistic reproduction,
#            neighbor dispersal, winged insect dispersal,
#            damage color scale, realistic aphid distribution patterns,
#            patch-based initial infection for >20 infections.
# ============================================================

from PIL import ImageGrab
import tkinter as tk
from tkinter import ttk, filedialog
import random
import math
import json
import os
import copy

# ── Biological constants ─────────────────────────────────────
K   = 1000    # Mean carrying capacity per plant
r   = 0.12    # Intrinsic reproduction rate
M   = 0.02    # Natural mortality term coefficient
K_VARIATION_DEFAULT = 20.0   # ± % variation of K between plants (0 = uniform K)
WALK_THRESHOLD = 0.7   # N/K at which wingless aphids start walking to neighbouring plants
WING_THRESHOLD = 0.8   # N/K at which winged aphids appear and fly to random plants
WING_RATE      = 0.03  # share of aphids leaving as winged emigrants per day when crowded

# ── Wingless (walking) dispersal, v5.6 ───────────────────────
WALK_BASE_RATE        = 0.01      # share walking to a neighbour per day, any density
WALK_CROWD_EXTRA      = 0.02      # extra share per day when N/K >= WALK_THRESHOLD
WALK_WITHIN_ROW_SHARE = 2.0 / 3   # share of walkers staying in the same row
CROSS_ROW_SURVIVAL    = 1.0       # share of between-row walkers that survive the crossing


def whole_aphids(expected):
    """Stochastic rounding: a whole number of aphids with the given mean
    (e.g. 2.3 → 2 with probability 0.7, 3 with probability 0.3)."""
    if expected <= 0:
        return 0
    n = int(expected)
    return n + (1 if random.random() < expected - n else 0)
H_FT_DEFAULT   = 0.36  # robot detachment probability per foot of travel
# ── Season timeline, days after planting (DAP) ──────────────
ARRIVAL_DAP_DEFAULT       = 30    # aphids arrive (≈V3)
CONTACT_START_DAP_DEFAULT = 49    # robot starts touching plants (≈V8)
CONTACT_FULL_DAP_DEFAULT  = 72    # canopy closure in 30-in. rows: robot touches every plant
SEASON_END_DAP_DEFAULT    = 104   # ≈R6.5: aphids no longer affect yield


def contact_probability(dap, start, full):
    """Share of plants the robot touches on a pass at day `dap` after planting:
    0 before `start`, 1 from `full` on, rising linearly in between."""
    if dap < start:
        return 0.0
    if dap >= full:
        return 1.0
    return (dap - start) / float(full - start)


def h_per_plant(h_ft, plant_spacing):
    """Convert a per-foot detachment probability to the per-plant value
    for a given plant spacing (ft): h_plant = 1 − (1 − h_ft) ** spacing."""
    return 1.0 - (1.0 - h_ft) ** plant_spacing

# ── Damage scale (Mensah et al. 2005, soybean aphid) ─────────
#  rating 0: 0 aphids            – no aphids, plant normal and healthy
#  rating 1: 1–100               – plant normal and healthy
#  rating 2: 101–300             – aphids on young leaves/top stem, plant normal
#  rating 3: 301–800             – leaves slightly curly and shiny, young leaves
#                                  and stems covered with aphids
#  rating 4: >800                – plants stunted, leaves severely curled,
#                                  yellow, sooty mold and cast skins
DAMAGE_BREAKS = (100, 300, 800)
DAMAGE_COLORS = ("white", "#90EE90", "#FFFF00", "#FF4444", "#9932CC")
DAMAGE_LABELS = ("0 (clean)", "1–100", "101–300", "301–800", ">800")

# Economic injury level expressed as cumulative aphid-days per plant
# (≈675 aphids/plant or 5,560 CAD; Ragsdale et al. 2007, J. Econ. Entomol.)
CAD_EIL = 5560.0


def damage_rating(n):
    """Mensah et al. (2005) rating 0–4 for a plant with n aphids."""
    if n <= 0:
        return 0
    for i, brk in enumerate(DAMAGE_BREAKS):
        if n <= brk:
            return i + 1
    return 4


def damage_color(n):
    """Return cell fill color based on insect count (Mensah et al. 2005 scale)."""
    return DAMAGE_COLORS[damage_rating(n)]


def logistic_step(N, days=1, Kp=K):
    """
    Apply logistic growth with mortality for `days` days.
    dN/dt = r*N*(1 - N/Kp) - M*N   (Kp = this plant's carrying capacity)
    Euler integration, one step per day.
    """
    for _ in range(days):
        dN = r * N * (1.0 - N / Kp) - M * N
        N = max(0.0, N + dN)
    return N


class FieldCanvas:
    """Manages one field grid (control or robot)."""

    def __init__(self, parent, rows, cols, cell_size, label_text):
        self.rows      = rows
        self.cols      = cols
        self.cell_size = cs = cell_size

        frame = ttk.LabelFrame(parent, text=label_text)
        frame.pack(side="left", padx=6, pady=6)

        self.canvas = tk.Canvas(
            frame,
            width=(cols + 2) * cs,
            height=rows * cs + cs // 2,
            bg="#f2eee1"
        )
        self.canvas.pack()

        self.stat_var = tk.StringVar(value="Infected: 0 | Total insects: 0")
        ttk.Label(frame, textvariable=self.stat_var).pack()

        self.plants = []
        radius = cs * 0.24
        for r in range(rows):
            y = (r + 0.5) * cs
            self.canvas.create_rectangle(
                cs, y - radius, (cols + 1) * cs, y + radius,
                outline="", fill="#ded4b7"
            )
            row = []
            for c in range(cols):
                x = (c + 1.5) * cs
                row.append(self.canvas.create_oval(
                    x - radius, y - radius, x + radius, y + radius,
                    outline="gray" if cs >= 6 else "", fill=DAMAGE_COLORS[0]
                ))
            self.plants.append(row)

        # Draw each pass in an aisle and connect the aisles beyond the row ends.
        self.row_ends = left, right = 0.5 * cs, (cols + 1.5) * cs
        route = []
        for r in range(rows):
            y = (r + 1) * cs
            start, end = (left, right) if r % 2 == 0 else (right, left)
            route.extend((start, y, end, y))
        self.route = self.canvas.create_line(
            *route, fill="#477d9d", state="hidden"
        )
        self.indicator = self.canvas.create_rectangle(
            0, 0, 0, 0, fill="#173a54", outline="", state="hidden"
        )
        self.turn_frame = None
        self.canvas.bind("<Destroy>", self._cancel_turn)
        self.update_indicator(0, 0)

    def show_indicator(self):
        self.canvas.itemconfig(self.route, state="normal")
        self.canvas.itemconfig(self.indicator, state="normal")

    def update_indicator(self, col, row, step_ms=0):
        self._cancel_turn()
        cs = self.cell_size
        cx, cy = (col + 1.5) * cs, (row + 1) * cs
        self._draw_indicator(cx, cy)

        last_col = self.cols - 1 if row % 2 == 0 else 0
        if col == last_col and row < self.rows - 1 and step_ms >= 48:
            edge = self.row_ends[1 - row % 2]
            self._animate_turn(cx, cy, edge, step_ms)

    def _draw_indicator(self, cx, cy, vertical=False):
        cs = self.cell_size
        half_width = cs * 0.34
        half_height = max(0.5, cs * 0.17)
        if vertical:
            half_width, half_height = half_height, half_width
        self.canvas.coords(self.indicator, cx - half_width, cy - half_height,
                           cx + half_width, cy + half_height)

    def _cancel_turn(self, _event=None):
        if self.turn_frame is not None:
            self.canvas.after_cancel(self.turn_frame)
            self.turn_frame = None

    def _animate_turn(self, x, y, edge, step_ms):
        # Fit the display frames inside the existing interval between encounters.
        frame_ms = max(8, step_ms // 18)
        cs = self.cell_size

        def draw_frame(elapsed):
            self.turn_frame = None
            progress = 3 * elapsed / step_ms
            if progress < 1:
                self._draw_indicator(x + (edge - x) * progress, y)
            elif progress < 2:
                self._draw_indicator(edge, y + cs * (progress - 1), vertical=True)
            else:
                self._draw_indicator(edge + (x - edge) * (progress - 2), y + cs)
            if elapsed + frame_ms < step_ms:
                self.turn_frame = self.canvas.after(frame_ms, draw_frame, elapsed + frame_ms)

        self.turn_frame = self.canvas.after(frame_ms, draw_frame, frame_ms)

    def color_cell(self, col, row, color):
        self.canvas.itemconfig(self.plants[row][col], fill=color)

    def refresh_all(self, infestations):
        """Redraw every cell according to damage scale."""
        for r in range(self.rows):
            for c in range(self.cols):
                n = infestations.get((c, r), 0)
                self.color_cell(c, r, damage_color(n))

    def update_stats(self, infestations):
        infected = sum(1 for v in infestations.values() if v > 0)
        total    = int(sum(infestations.values()))
        self.stat_var.set(f"Infected: {infected} | Total insects: {total:,}")

    def grab_image(self):
        x = self.canvas.winfo_rootx()
        y = self.canvas.winfo_rooty()
        return ImageGrab.grab(bbox=(x, y,
                                    x + self.canvas.winfo_width(),
                                    y + self.canvas.winfo_height()))


class FieldSimulation:
    def __init__(self, root):
        self.root = root
        self.root.title("Field Simulation – v5.6  (Control vs Robot + Variable K + Mensah damage scale)")

        # ── Parameter panel ─────────────────────────────────
        top = ttk.Frame(root)
        top.pack(fill="x", padx=8, pady=6)

        def add_entry(row_idx, label, col, default, width=7):
            ttk.Label(top, text=label).grid(row=row_idx, column=col, sticky="e", padx=3)
            e = ttk.Entry(top, width=width)
            e.insert(0, default)
            e.grid(row=row_idx, column=col + 1, padx=3)
            return e

        # ── Row 0: field geometry & infestation ─────────────
        self.length_entry  = add_entry(0, "Length (ft):",        0, "50")
        self.width_entry   = add_entry(0, "Width (ft):",          2, "50")
        self.infest_entry  = add_entry(0, "Init. Infestations:",  4, "30")
        self.days_entry    = add_entry(0, "Days/round:",          6, "3")
        self.h_entry       = add_entry(0, "h per ft (detachment):", 8, str(H_FT_DEFAULT))

        # ── Row 1: simulation control ────────────────────────
        self.mc_runs_entry = add_entry(1, "MC Runs:",             0, "1")
        self.cycles_entry  = add_entry(1, "Cycles/Run:",          2, "3")
        self.arrival_entry = add_entry(1, "Aphid arrival (DAP):", 4, str(ARRIVAL_DAP_DEFAULT))
        self.speed_entry   = add_entry(1, "Speed (ms):",          6, "5")
        self.kvar_entry    = add_entry(1, "K variation (±%):",    8, str(K_VARIATION_DEFAULT))
        # ── Row 4: robot–plant contact timeline (days after planting) ──
        self.contact_start_entry = add_entry(4, "Contact start, V8 (DAP):",    0, str(CONTACT_START_DAP_DEFAULT))
        self.contact_full_entry  = add_entry(4, "Full contact, canopy (DAP):", 2, str(CONTACT_FULL_DAP_DEFAULT))
        self.season_end_entry    = add_entry(4, "Season end, R6.5 (DAP):",     4, str(SEASON_END_DAP_DEFAULT))
        # ── Row 5: wingless (walking) dispersal, v5.6 ──
        self.walk_base_entry   = add_entry(5, "Walking/day, any density (%):", 0, f"{100 * WALK_BASE_RATE:g}")
        self.walk_within_entry = add_entry(5, "Walkers staying in row (%):",   2, f"{100 * WALK_WITHIN_ROW_SHARE:.0f}")
        self.cross_surv_entry  = add_entry(5, "Survive row crossing (%):",     4, f"{100 * CROSS_ROW_SURVIVAL:g}")

        # ── Row 2: NEW spatial & biological parameters ───────
        ttk.Separator(top, orient="horizontal").grid(
            row=2, column=0, columnspan=12, sticky="ew", pady=4)

        self.row_spacing_entry   = add_entry(3, "Row spacing (ft):",     0, "2.5")
        self.plant_spacing_entry = add_entry(3, "Plant spacing (ft):",   2, "0.17")

        # Insect range per plant: min and max
        ttk.Label(top, text="Insects/plant range:").grid(
            row=3, column=4, sticky="e", padx=3)
        self.insect_min_entry = ttk.Entry(top, width=5)
        self.insect_min_entry.insert(0, "100")
        self.insect_min_entry.grid(row=3, column=5, padx=2)
        ttk.Label(top, text="–").grid(row=3, column=6)
        self.insect_max_entry = ttk.Entry(top, width=5)
        self.insect_max_entry.insert(0, "1000")
        self.insect_max_entry.grid(row=3, column=7, padx=2)

        # Live hint label
        self.spacing_hint = tk.StringVar(value="")
        ttk.Label(top, textvariable=self.spacing_hint, foreground="gray").grid(
            row=3, column=8, columnspan=4, sticky="w", padx=6)

        # Buttons
        btn = ttk.Frame(root)
        btn.pack(fill="x", padx=8, pady=2)
        ttk.Button(btn, text="Generate Fields", command=self.generate_fields).pack(side="left", padx=4)
        ttk.Button(btn, text="▶ Start",          command=self.start_simulation).pack(side="left", padx=4)
        ttk.Button(btn, text="⏹ Stop",           command=self.stop).pack(side="left", padx=4)
        ttk.Button(btn, text="Save Folder",       command=self.select_save_folder).pack(side="left", padx=4)
        ttk.Button(btn, text="Load State",        command=self.load_state).pack(side="left", padx=4)

        # ── Status bar ──────────────────────────────────────
        self.status_var = tk.StringVar(value="Generate a field to begin.")
        ttk.Label(root, textvariable=self.status_var, relief="sunken", anchor="w").pack(
            fill="x", padx=8, pady=2)

        # ── Dual canvas area ────────────────────────────────
        self.field_frame = ttk.Frame(root)
        self.field_frame.pack(fill="both", expand=True, padx=8, pady=4)

        # ── Log ─────────────────────────────────────────────
        log_frame = ttk.Frame(root)
        log_frame.pack(fill="x", padx=8, pady=4)
        self.log = tk.Text(log_frame, height=8, width=120,
                           state="disabled", font=("Courier", 9))
        sb = ttk.Scrollbar(log_frame, command=self.log.yview)
        self.log.configure(yscrollcommand=sb.set)
        self.log.pack(side="left", fill="x", expand=True)
        sb.pack(side="right", fill="y")

        # ── Legend ──────────────────────────────────────────
        leg = ttk.Frame(root)
        leg.pack(pady=2)
        ttk.Label(leg, text="Aphids/plant (Mensah et al. 2005):").pack(side="left", padx=4)
        for color, label in list(zip(DAMAGE_COLORS, DAMAGE_LABELS)) + [("orange", "Robot visited")]:
            f = tk.Frame(leg, bg=color, width=18, height=18, relief="solid", bd=1)
            f.pack(side="left", padx=2)
            ttk.Label(leg, text=label).pack(side="left", padx=2)

        # ── Runtime vars ────────────────────────────────────
        self.cell_size     = 12
        self.plant_spacing = 0.17  # default, overridden by GUI
        self.row_spacing   = 2.5   # default, overridden by GUI
        self.insect_min    = 100   # default, overridden by GUI
        self.insect_max    = 1000  # default, overridden by GUI
        self.k_variation   = K_VARIATION_DEFAULT   # ±%, overridden by GUI
        self.K_map         = {}    # {(c, r): carrying capacity of that plant}
        self.rows = self.cols = 0
        self.ctrl_fc  = None   # FieldCanvas control
        self.robot_fc = None   # FieldCanvas robot

        self.save_folder = os.path.abspath("saved_fields")
        os.makedirs(self.save_folder, exist_ok=True)

        self._reset_sim_state()

    # ── Reset ────────────────────────────────────────────────
    def _reset_sim_state(self):
        self.ctrl_inf   = {}   # control field infestations  {(c,r): float}
        self.robot_inf  = {}   # robot field infestations
        self.detached   = {}
        self.robot_insects     = 0
        self.steps_since_infest = 0
        self.running    = False
        self.row = self.col = 0
        self.direction  = 1
        self.cumulative_infected_ctrl  = 0
        self.cumulative_infected_robot = 0
        self.round_data = []  # Store data for all rounds: [(cycle, round, ctrl_status, robot_status), ...]
        self.cad_ctrl   = {}  # cumulative aphid-days per plant, control field {(c,r): CAD}
        self.cad_robot  = {}  # cumulative aphid-days per plant, robot field

    # ── Display size ───────────────────────────────────────
    def _auto_cell_size(self, cols):
        """Largest cell size (2–12 px) that fits both fields side by side."""
        try:
            screen = int(self.root.winfo_screenwidth())
        except Exception:
            screen = 1600
        return max(2, min(12, (screen - 120) // max(1, 2 * cols)))

    # ── Generate fields ─────────────────────────────────────
    def generate_fields(self):
        try:
            self.L              = float(self.length_entry.get())
            self.W              = float(self.width_entry.get())
            self.initial_infest = int(self.infest_entry.get())
            self.h_ft           = float(self.h_entry.get())   # per foot of travel

            # ── NEW: read spatial and insect-range parameters ──
            self.row_spacing   = float(self.row_spacing_entry.get())
            self.plant_spacing = float(self.plant_spacing_entry.get())
            self.insect_min    = int(self.insect_min_entry.get())
            self.insect_max    = int(self.insect_max_entry.get())
            self.k_variation   = float(self.kvar_entry.get())

            if not 0 <= self.k_variation < 100:
                raise ValueError("K variation must be between 0 and 99 %")
            if self.row_spacing   <= 0: raise ValueError("Row spacing must be > 0")
            if self.plant_spacing <= 0: raise ValueError("Plant spacing must be > 0")
            if not 0 < self.h_ft < 1:  raise ValueError("h per ft must be between 0 and 1")
            self.h = h_per_plant(self.h_ft, self.plant_spacing)   # used by the robot
            if self.insect_min    <  1: raise ValueError("Insect min must be >= 1")
            if self.insect_max    <= self.insect_min:
                raise ValueError("Insect max must be > insect min")

        except ValueError as exc:
            self.log_msg(f"⚠ Invalid field parameters: {exc}")
            return

        self.rows = max(1, int(self.W / self.row_spacing))
        self.cols = max(1, int(self.L / self.plant_spacing))

        # Update hint
        self.spacing_hint.set(
            f"→ {self.rows} rows × {self.cols} plants  "
            f"| insects/plant: {self.insect_min}–{self.insect_max} "
            f"| h per plant = {self.h:.4f}"
        )
        self.cell_size = self._auto_cell_size(self.cols)

        # Destroy old canvases
        for w in self.field_frame.winfo_children():
            w.destroy()

        self.ctrl_fc  = FieldCanvas(self.field_frame, self.rows, self.cols,
                                    self.cell_size, "CONTROL (no robot)")
        self.robot_fc = FieldCanvas(self.field_frame, self.rows, self.cols,
                                    self.cell_size, "ROBOT")
        self.robot_fc.show_indicator()

        self._reset_sim_state()
        self._generate_K_map()
        self._place_shared_infestations()
        self.log_msg(f"Fields generated: {self.rows}r × {self.cols}c | "
                     f"{self.initial_infest} infestations | h={self.h_ft}/ft → {self.h:.4f}/plant | "
                     f"row spacing={self.row_spacing}ft | plant spacing={self.plant_spacing}ft | "
                     f"insects/plant: {self.insect_min}–{self.insect_max} | "
                     f"K={K}±{self.k_variation:g}%, r={r}, M={M}")
        self.status_var.set("Fields ready. Press ▶ Start.")

    # ── Per-plant carrying capacity ──────────────────────────
    def _generate_K_map(self):
        """
        Draw one carrying capacity per plant, uniformly in
        [K·(1−v), K·(1+v)], where v = k_variation / 100.
        The SAME map is used by both the Control and Robot fields,
        so differences between the fields come only from the robot.
        """
        v = self.k_variation / 100.0
        lo, hi = K * (1.0 - v), K * (1.0 + v)
        self.K_map = {
            (c, rv): random.uniform(lo, hi)
            for c in range(self.cols) for rv in range(self.rows)
        }
        ks = list(self.K_map.values())
        if ks:
            self.log_msg(f"K map drawn: ±{self.k_variation:g}% → "
                         f"min={min(ks):.0f}, mean={sum(ks)/len(ks):.0f}, max={max(ks):.0f}")

    def _K(self, pos):
        """Carrying capacity of the plant at `pos` (falls back to mean K)."""
        return self.K_map.get(pos, K)

    def _place_shared_infestations(self):
        """Generate one set of positions and copy to both fields.
        If initial_infest > 20, distribute as patches of 5-10 plants."""
        
        if self.initial_infest <= 20:
            # Original behavior: random individual plants
            self.log_msg(f"Using individual plant distribution for {self.initial_infest} initial infections")
            seed_inf = {}
            while len(seed_inf) < self.initial_infest:
                c = random.randint(0, self.cols - 1)
                rv = random.randint(0, self.rows - 1)
                if (c, rv) not in seed_inf:
                    seed_inf[(c, rv)] = float(random.randint(self.insect_min, self.insect_max))
        else:
            # Patch-based distribution for higher infection counts
            self.log_msg(f"Using patch-based distribution for {self.initial_infest} initial infections (patches of 5-10 plants)")
            seed_inf = {}
            self._create_infection_patches(seed_inf)

        self.ctrl_inf  = copy.deepcopy(seed_inf)
        self.robot_inf = copy.deepcopy(seed_inf)
        self.detached  = {}
        self.cad_ctrl  = {}   # new infestation → restart cumulative aphid-days
        self.cad_robot = {}

        self.ctrl_fc.refresh_all(self.ctrl_inf)
        self.robot_fc.refresh_all(self.robot_inf)
        self.ctrl_fc.update_stats(self.ctrl_inf)
        self.robot_fc.update_stats(self.robot_inf)

    def _create_infection_patches(self, field):
        """Create patches of 5-10 infected plants in random positions."""
        remaining_infections = self.initial_infest
        max_attempts = 100  # Prevent infinite loop in small fields
        attempts = 0
        
        while remaining_infections > 0 and attempts < max_attempts:
            attempts += 1
            
            # Determine patch size (5-10 plants)
            patch_size = min(random.randint(5, 10), remaining_infections)
            
            # Find a suitable center position for the patch
            # Leave border space if field is large enough
            min_border = min(2, self.cols // 4, self.rows // 4)
            max_col = max(min_border, self.cols - 1 - min_border)
            max_row = max(min_border, self.rows - 1 - min_border)
            
            center_col = random.randint(min_border, max_col)
            center_row = random.randint(min_border, max_row)
            
            # Create patch around center position
            patch_positions = self._generate_patch_positions(
                center_col, center_row, patch_size
            )
            
            # Count how many new positions we can actually infect
            new_infections = 0
            for col, row in patch_positions:
                if (col, row) not in field:  # Avoid re-infecting
                    field[(col, row)] = float(random.randint(self.insect_min, self.insect_max))
                    new_infections += 1
                    remaining_infections -= 1
                    if remaining_infections <= 0:
                        break
            
            # If we couldn't place any new infections in this patch,
            # fall back to individual placement to avoid infinite loop
            if new_infections == 0:
                self._place_remaining_individually(field, remaining_infections)
                break

    def _generate_patch_positions(self, center_col, center_row, patch_size):
        """Generate positions for a patch of infected plants around a center."""
        positions = [(center_col, center_row)]  # Start with center
        candidates = []
        
        # Generate candidate positions in a 5x5 area around center
        search_radius = 2
        for dc in range(-search_radius, search_radius + 1):
            for dr in range(-search_radius, search_radius + 1):
                if dc == 0 and dr == 0:
                    continue  # Skip center (already added)
                    
                col = center_col + dc
                row = center_row + dr
                
                # Check bounds
                if 0 <= col < self.cols and 0 <= row < self.rows:
                    # Calculate distance from center (prefer closer positions)
                    dist = abs(dc) + abs(dr)  # Manhattan distance
                    candidates.append((col, row, dist))
        
        # Sort by distance (closer positions first) and add some randomness
        candidates.sort(key=lambda x: (x[2], random.random()))
        
        # Add positions to patch, preferring closer ones
        for col, row, dist in candidates:
            if len(positions) >= patch_size:
                break
            positions.append((col, row))
        
        return positions[:patch_size]

    def _place_remaining_individually(self, field, remaining):
        """Place remaining infections individually if patch placement fails."""
        all_positions = [(c, r) for c in range(self.cols) for r in range(self.rows)]
        available_positions = [pos for pos in all_positions if pos not in field]
        random.shuffle(available_positions)
        
        for i in range(min(remaining, len(available_positions))):
            col, row = available_positions[i]
            field[(col, row)] = float(random.randint(self.insect_min, self.insect_max))

    # ── Simulation control ───────────────────────────────────
    def start_simulation(self):
        if not self.ctrl_fc:
            self.log_msg("⚠ Generate fields first.")
            return
        try:
            self.total_mc_runs    = max(1, int(self.mc_runs_entry.get()))
            self.total_cycles     = max(1, int(self.cycles_entry.get()))
            self.speed            = max(1, int(self.speed_entry.get()))
            self.days_between     = max(1, int(self.days_entry.get()))
            self.k_variation      = float(self.kvar_entry.get())
            self.arrival_dap       = int(self.arrival_entry.get())
            self.contact_start_dap = int(self.contact_start_entry.get())
            self.contact_full_dap  = int(self.contact_full_entry.get())
            self.season_end_dap    = int(self.season_end_entry.get())
            self.walk_base         = float(self.walk_base_entry.get()) / 100.0
            self.within_row        = float(self.walk_within_entry.get()) / 100.0
            self.cross_survival    = float(self.cross_surv_entry.get()) / 100.0
            if not (0 <= self.walk_base <= 1 and 0 <= self.within_row  <= 1
                    and 0 <= self.cross_survival <= 1):
                raise ValueError
            if not 0 <= self.k_variation < 100:
                raise ValueError
            if self.season_end_dap <= self.arrival_dap:
                raise ValueError
            if self.contact_full_dap < self.contact_start_dap:
                raise ValueError
            # Passes from aphid arrival to season end; leftover days follow the last pass
            season = self.season_end_dap - self.arrival_dap
            self.rounds_per_cycle = max(1, season // self.days_between)
            self.tail_days = season - self.rounds_per_cycle * self.days_between
        except ValueError:
            self.log_msg("⚠ Invalid simulation parameters (check the season timeline: "
                         "season end > aphid arrival, full contact ≥ contact start).")
            return

        self.log_msg(f"Season: aphids arrive day {self.arrival_dap}, contact from day "
                     f"{self.contact_start_dap}, full contact from day {self.contact_full_dap}, "
                     f"end day {self.season_end_dap} → {self.rounds_per_cycle} passes per cycle")
        self.current_mc    = 1
        self.current_cycle = 1
        self.current_round = 1
        self.cumulative_infected_ctrl  = 0
        self.cumulative_infected_robot = 0

        self._generate_K_map()          # fresh K map for MC run 1
        self._place_shared_infestations()
        self._start_round()

    def stop(self):
        self.running = False
        self.log_msg("⏹ Stopped by user.")

    # ── Round lifecycle ──────────────────────────────────────
    def _start_round(self):
        # Day after planting at this pass (each cycle restarts at aphid arrival)
        self.current_dap = self.arrival_dap + (self.current_round - 1) * self.days_between
        self.contact_prob = contact_probability(self.current_dap, self.contact_start_dap,
                                                self.contact_full_dap)
        self.row = self.col = 0
        self.direction = 1
        self.robot_insects = 0
        self.steps_since_infest = 0
        self.running = True
        self._update_status()
        self.move()

    def _end_round(self):
        self.running = False

        days = self.days_between
        if self.current_round == self.rounds_per_cycle:
            days += getattr(self, "tail_days", 0)   # run on to the end of the season

        # ── Apply daily processes to BOTH fields ─────────────
        if days > 0:
            self._apply_daily_processes(self.ctrl_inf,  days, is_robot=False)
            self._apply_daily_processes(self.robot_inf, days, is_robot=True)

        # Refresh visuals
        self.ctrl_fc.refresh_all(self.ctrl_inf)
        self.robot_fc.refresh_all(self.robot_inf)
        self.ctrl_fc.update_stats(self.ctrl_inf)
        self.robot_fc.update_stats(self.robot_inf)

        # Count infected
        inf_ctrl  = sum(1 for v in self.ctrl_inf.values()  if v > 0)
        inf_robot = sum(1 for v in self.robot_inf.values() if v > 0)
        self.cumulative_infected_ctrl  += inf_ctrl
        self.cumulative_infected_robot += inf_robot

        # Store round data for final summary
        ctrl_status = self._count_plants_by_status(self.ctrl_inf, self.cad_ctrl)
        robot_status = self._count_plants_by_status(self.robot_inf, self.cad_robot)
        self.round_data.append((self.current_cycle, self.current_round, ctrl_status, robot_status))

        self.log_msg(
            f"MC {self.current_mc}/{self.total_mc_runs} | "
            f"Cycle {self.current_cycle}/{self.total_cycles} | "
            f"Round {self.current_round}/{self.rounds_per_cycle} | "
            f"CTRL infected={inf_ctrl} DI={ctrl_status['damage_index']:.1f}%  "
            f"ROBOT infected={inf_robot} DI={robot_status['damage_index']:.1f}%"
        )

        self._save_state(inf_ctrl, inf_robot)
        try:
            self._save_picture()
        except Exception as e:
            self.log_msg(f"⚠ Image save: {e}")

        # Advance counters
        self.current_round += 1
        if self.current_round > self.rounds_per_cycle:
            self.current_round = 1
            self.current_cycle += 1
            if self.current_cycle > self.total_cycles:
                # Finished all cycles - generate final summary
                self._save_final_summary_report()
                self.current_cycle = 1
                self.current_mc   += 1
                if self.current_mc > self.total_mc_runs:
                    self.log_msg(
                        f"✅ Simulation complete. "
                        f"Cumulative CTRL={self.cumulative_infected_ctrl} | "
                        f"ROBOT={self.cumulative_infected_robot}"
                    )
                    self.status_var.set("✅ Done.")
                    return
                self.log_msg(f"▶ MC run {self.current_mc} starting…")
                self.cumulative_infected_ctrl  = 0
                self.cumulative_infected_robot = 0
                self.round_data = []  # Reset for new MC run
                self._generate_K_map()  # new K map for each MC run
            self._place_shared_infestations()

        self._start_round()

    # ── Daily biological processes ───────────────────────────
    def _apply_daily_processes(self, inf, days, is_robot=False):
        """
        For each day:
          1. Logistic reproduction on each plant (using that plant's own K).
          2. Walking dispersal at every density (v5.6): a whole number of
             aphids with mean (base rate + crowding extra above N/Kp >= 0.7) × N
             walk to neighbours, 2/3 within the row, 1/3 to adjacent rows.
          3. Winged dispersal when N/Kp >= 0.8 (3 % of N, whole aphids) to one
             random plant in the field.
        Runs for `days` days.  Kp = carrying capacity of the plant (self.K_map).
        At the end of each day, the day's aphids are added to that plant's
        cumulative aphid-days (CAD).
        """
        cad = self.cad_robot if is_robot else self.cad_ctrl
        for _ in range(days):
            new_inf = {}   # accumulate arrivals without mutating while iterating

            for pos, N in list(inf.items()):
                if N <= 0:
                    continue

                Kp = self._K(pos)   # this plant's carrying capacity

                # 1. Logistic growth + mortality
                dN = r * N * (1.0 - N / Kp) - M * N
                N  = max(0.0, N + dN)
                inf[pos] = N

                c, rv = pos

                # 2. Walking (wingless) dispersal at every density  [v5.6]
                rate = getattr(self, "walk_base", WALK_BASE_RATE)
                if N / Kp >= WALK_THRESHOLD:
                    rate += getattr(self, "walk_crowd", WALK_CROWD_EXTRA)
                walkers = min(int(N), whole_aphids(N * rate))
                if walkers > 0:
                    inf[pos] = max(0.0, inf[pos] - walkers)
                    within = [(c + dc, rv) for dc in (-1, 1) if 0 <= c + dc < self.cols]
                    across = [(c + dc, rv + dr) for dr in (-1, 1) for dc in (-1, 0, 1)
                              if 0 <= c + dc < self.cols and 0 <= rv + dr < self.rows]
                    share = getattr(self, "within_row", WALK_WITHIN_ROW_SHARE)
                    surv  = getattr(self, "cross_survival", CROSS_ROW_SURVIVAL)
                    for _ in range(walkers):
                        if within and (not across or random.random() < share):
                            nb = random.choice(within)
                        elif across:
                            if surv < 1.0 and random.random() >= surv:
                                continue        # died crossing bare soil
                            nb = random.choice(across)
                        else:
                            continue
                        # accumulate ARRIVALS only (existing population added in merge)
                        new_inf[nb] = new_inf.get(nb, 0.0) + 1.0

                # 3. Winged dispersal (N/Kp >= 0.8), whole aphids  [v5.6]
                winged = (float(min(int(inf[pos]), whole_aphids(N * WING_RATE)))
                          if N / Kp >= WING_THRESHOLD else 0.0)
                if winged > 0:
                    inf[pos]  = max(0.0, inf[pos] - winged)
                    # Land on a random plant anywhere in the field
                    tc = random.randint(0, self.cols - 1)
                    tr = random.randint(0, self.rows - 1)
                    tpos = (tc, tr)
                    new_inf[tpos] = new_inf.get(tpos, 0.0) + winged   # FIX v5.1 (arrivals only)

            # Merge arrivals back into inf
            for pos, extra in new_inf.items():
                inf[pos] = min(self._K(pos) * 1.5, inf.get(pos, 0.0) + extra)

            # Cumulative aphid-days: one day of exposure at today's density
            for pos, N in inf.items():
                if N > 0:
                    cad[pos] = cad.get(pos, 0.0) + N

            # Apply the extinction threshold at the end of every simulated day.
            for pos in [p for p, v in inf.items() if v < 0.5]:
                del inf[pos]

    # ── Robot movement ───────────────────────────────────────
    def move(self):
        if not self.running:
            return

        self.robot_fc.update_indicator(self.col, self.row, self.speed)

        pos = (self.col, self.row)

        # Does the robot touch this plant? (canopy development, v5.5)
        p_c = getattr(self, "contact_prob", 1.0)
        if p_c >= 1.0:
            touched = True
        elif p_c <= 0.0:
            touched = False
        else:
            touched = random.random() < p_c

        if pos in self.robot_inf and self.robot_inf[pos] > 0 and not touched:
            # Infested plant passed without contact: nothing collected
            if self.robot_insects > 0:
                self.steps_since_infest += 1
        elif pos in self.robot_inf and self.robot_inf[pos] > 0:
            # Collect 1 % of insects
            N        = self.robot_inf[pos]
            # Limit collection to the amount available above the donor reserve.
            captured = min(max(1.0, N * 0.01), max(0.0, N - 1.0))
            self.robot_insects     += captured
            self.robot_inf[pos]     = N - captured
            # Color by new insect count
            self.robot_fc.color_cell(self.col, self.row, "orange")
            self.steps_since_infest = 0
        else:
            if self.robot_insects > 0:
                self.steps_since_infest += 1
                k    = self.steps_since_infest
                prob = ((1 - self.h) ** k) * self.h
                if touched and random.random() < prob and pos not in self.robot_inf:
                    # FIX v5.1: the robot can only drop aphids it is carrying.
                    drop = min(self.robot_insects, float(random.randint(5, 50)))
                    if drop >= 1.0:
                        self.robot_insects  -= drop
                        self.robot_inf[pos]  = drop
                        self.detached[pos]   = drop
                        self.robot_fc.color_cell(self.col, self.row,
                                                 damage_color(drop))
            else:
                self.steps_since_infest = 0

        # Boustrophedon advance
        self.col += self.direction
        if self.col >= self.cols:
            self.col = self.cols - 1
            self.row += 1
            self.direction = -1
        elif self.col < 0:
            self.col = 0
            self.row += 1
            self.direction = 1

        if self.row >= self.rows:
            self._end_round()
            return

        self.root.after(self.speed, self.move)

    # ── Helpers ─────────────────────────────────────────────
    def _update_status(self):
        self.status_var.set(
            f"MC {self.current_mc}/{self.total_mc_runs}  |  "
            f"Cycle {self.current_cycle}/{self.total_cycles}  |  "
            f"Round {self.current_round}/{self.rounds_per_cycle}  |  "
            f"Days/round: {self.days_between}  |  "
            f"Day {getattr(self, 'current_dap', 0)} after planting: "
            f"robot touches {100 * getattr(self, 'contact_prob', 1.0):.0f}% of plants"
        )

    def select_save_folder(self):
        f = filedialog.askdirectory(title="Select save folder")
        if f:
            self.save_folder = f
            self.log_msg(f"Save folder → {f}")

    def _save_picture(self):
        tag = f"mc{self.current_mc}_cy{self.current_cycle}_r{self.current_round}"
        for label, fc in [("ctrl", self.ctrl_fc), ("robot", self.robot_fc)]:
            img = fc.grab_image()
            img.save(os.path.join(self.save_folder, f"{tag}_{label}.png"))

    def _count_plants_by_status(self, infestations, cad=None):
        """
        Count plants by Mensah et al. (2005) damage rating and compute:
          damage_index : DI = Σ(rating × plants) / (4 × total plants) × 100  (0–100 %)
          cad_mean     : mean cumulative aphid-days per plant (all plants)
          cad_over_eil : plants whose CAD exceeds CAD_EIL (≈5,560 aphid-days)
        Keys 'white'..'purple' = ratings 0..4 (0 | 1–100 | 101–300 | 301–800 | >800).
        """
        total_plants = self.rows * self.cols
        counts = [0, 0, 0, 0, 0]
        for n in infestations.values():
            counts[damage_rating(n)] += 1
        counts[0] += total_plants - sum(counts)          # plants never infested

        di = (sum(rating * c for rating, c in enumerate(counts))
              / (4.0 * total_plants) * 100.0) if total_plants else 0.0
        cad = cad or {}
        return {
            'white': counts[0],
            'green': counts[1],
            'yellow': counts[2],
            'red': counts[3],
            'purple': counts[4],
            'total': total_plants,
            'total_insects': int(sum(v for v in infestations.values() if v > 0)),
            'damage_index': di,
            'cad_mean': (sum(cad.values()) / total_plants) if total_plants else 0.0,
            'cad_over_eil': sum(1 for v in cad.values() if v > CAD_EIL),
        }

    def _save_final_summary_report(self):
        """Generate a single comprehensive summary report for all cycles and rounds."""
        tag = f"mc{self.current_mc}_FINAL_SUMMARY"
        fname = os.path.join(self.save_folder, f"{tag}.txt")
        
        try:
            with open(fname, "w") as f:
                f.write(f"=" * 120 + "\n")
                f.write(f"FINAL SUMMARY REPORT - MC Run {self.current_mc}\n")
                f.write(f"=" * 120 + "\n\n")
                
                # Group data by cycle
                cycles = {}
                for cycle, round_num, ctrl_status, robot_status in self.round_data:
                    if cycle not in cycles:
                        cycles[cycle] = []
                    cycles[cycle].append((round_num, ctrl_status, robot_status))
                
                # Per-field tables (Mensah et al. 2005 damage ratings)
                hdr = (f"{'Round':<7} {'0 (clean)':>11} {'1-100':>9} {'101-300':>9} "
                       f"{'301-800':>9} {'>800':>9} {'Infested':>10} {'Insects':>11} "
                       f"{'DI %':>7} {'CAD/plant':>11} {'>EIL CAD':>9}\n")
                for title, idx in (("CONTROL FIELD (no robot)", 0), ("ROBOT FIELD", 1)):
                    f.write("\n" + "=" * 120 + "\n")
                    f.write(title + "   (plants per Mensah et al. 2005 rating; "
                            "DI = damage index; CAD = cumulative aphid-days)\n")
                    f.write("=" * 120 + "\n\n")
                    for cycle in sorted(cycles.keys()):
                        f.write(f"cycle {cycle}/{self.total_cycles}\n")
                        f.write(hdr)
                        f.write("-" * 120 + "\n")
                        for row in cycles[cycle]:
                            round_num, st_ = row[0], row[1 + idx]
                            infested = st_['green'] + st_['yellow'] + st_['red'] + st_['purple']
                            f.write(f"  {round_num:<5} "
                                    f"{st_['white']:>11} {st_['green']:>9} {st_['yellow']:>9} "
                                    f"{st_['red']:>9} {st_['purple']:>9} {infested:>10} "
                                    f"{st_['total_insects']:>11,} {st_['damage_index']:>7.2f} "
                                    f"{st_['cad_mean']:>11.1f} {st_['cad_over_eil']:>9}\n")
                        f.write("\n")

                # Comparison summary
                f.write("\n" + "=" * 120 + "\n")
                f.write("COMPARISON SUMMARY  (Robot − Control; positive = robot field worse)\n")
                f.write("=" * 120 + "\n\n")
                for cycle in sorted(cycles.keys()):
                    f.write(f"Cycle {cycle}:\n")
                    f.write(f"  {'Round':<7} {'Infested C/R':>15} {'Diff':>7} "
                            f"{'Insects C/R':>23} {'Ratio':>7} {'DI % C/R':>15} "
                            f"{'>EIL CAD C/R':>14}\n")
                    f.write("  " + "-" * 110 + "\n")
                    for round_num, cs, rs in cycles[cycle]:
                        ci = cs['green'] + cs['yellow'] + cs['red'] + cs['purple']
                        ri = rs['green'] + rs['yellow'] + rs['red'] + rs['purple']
                        ratio = (rs['total_insects'] / cs['total_insects']) if cs['total_insects'] else float('nan')
                        f.write(f"  {round_num:<7} "
                                f"{ci:>7}/{ri:<7} {ri - ci:>+7} "
                                f"{cs['total_insects']:>11,}/{rs['total_insects']:<11,} {ratio:>7.2f} "
                                f"{cs['damage_index']:>7.2f}/{rs['damage_index']:<7.2f} "
                                f"{cs['cad_over_eil']:>6}/{rs['cad_over_eil']:<7}\n")
                    f.write("\n")

                f.write("=" * 120 + "\n")
                f.write(f"Simulation Parameters:\n")
                f.write(f"  Field size: {self.rows} rows × {self.cols} cols = {self.rows * self.cols} plants\n")
                f.write(f"  Row spacing: {self.row_spacing} ft | Plant spacing: {self.plant_spacing} ft\n")
                f.write(f"  Initial insects/plant range: {self.insect_min}–{self.insect_max}\n")
                f.write(f"  Initial infestations: {self.initial_infest}\n")
                f.write(f"  Days per round: {self.days_between}\n")
                f.write(f"  Season (days after planting): aphid arrival {self.arrival_dap}, "
                        f"contact start {self.contact_start_dap}, full contact {self.contact_full_dap}, "
                        f"end {self.season_end_dap}; {self.rounds_per_cycle} passes per cycle\n")
                f.write(f"  Detachment probability: h = {getattr(self, 'h_ft', float('nan'))} per ft "
                        f"→ {self.h:.4f} per plant at {self.plant_spacing} ft spacing\n")
                f.write(f"  Biological parameters: K={K} (mean), r={r}, M={M}\n")
                f.write(f"  Walking: {100 * getattr(self, 'walk_base', WALK_BASE_RATE):g}%/day at any density, "
                        f"+{100 * WALK_CROWD_EXTRA:g}%/day when N/K >= {WALK_THRESHOLD}; "
                        f"{100 * getattr(self, 'within_row', WALK_WITHIN_ROW_SHARE):.0f}% stay in the row; "
                        f"{100 * getattr(self, 'cross_survival', CROSS_ROW_SURVIVAL):g}% survive row crossing\n")
                f.write(f"  Winged: {100 * WING_RATE:g}%/day when N/K >= {WING_THRESHOLD}, to a random plant\n")
                f.write(f"  Damage scale: Mensah et al. (2005) ratings 0 | 1–100 | 101–300 | 301–800 | >800 aphids/plant\n")
                f.write(f"  Economic injury level used for CAD: {CAD_EIL:,.0f} aphid-days/plant (Ragsdale et al. 2007)\n")
                ks = list(self.K_map.values())
                if ks:
                    f.write(f"  Per-plant K variation: ±{self.k_variation:g}% (uniform) → "
                            f"min={min(ks):.0f}, mean={sum(ks)/len(ks):.0f}, max={max(ks):.0f}\n")
                f.write("=" * 120 + "\n")
            
            self.log_msg(f"✅ Final summary report saved: {os.path.basename(fname)}")
        except Exception as e:
            self.log_msg(f"⚠ Final summary error: {e}")

    def _save_state(self, inf_ctrl, inf_robot):
        tag   = f"mc{self.current_mc}_cy{self.current_cycle}_r{self.current_round}"
        fname = os.path.join(self.save_folder, f"{tag}.json")
        state = {
            "mc": self.current_mc, "cycle": self.current_cycle,
            "round": self.current_round, "rows": self.rows, "cols": self.cols,
            "infected_ctrl": inf_ctrl, "infected_robot": inf_robot,
            "cumulative_ctrl":  self.cumulative_infected_ctrl,
            "cumulative_robot": self.cumulative_infected_robot,
            "ctrl_inf":  {f"{c},{r}": v for (c, r), v in self.ctrl_inf.items()},
            "robot_inf": {f"{c},{r}": v for (c, r), v in self.robot_inf.items()},
            "detached":  {f"{c},{r}": v for (c, r), v in self.detached.items()},
            "cad_ctrl":  {f"{c},{r}": v for (c, r), v in self.cad_ctrl.items()},
            "cad_robot": {f"{c},{r}": v for (c, r), v in self.cad_robot.items()},
            "k_variation": self.k_variation,
            "K_map":     {f"{c},{r}": v for (c, r), v in self.K_map.items()},
        }
        try:
            with open(fname, "w") as f:
                json.dump(state, f, indent=2)
        except Exception as e:
            self.log_msg(f"⚠ Save error: {e}")

    def load_state(self):
        path = filedialog.askopenfilename(
            title="Load state",
            filetypes=[("JSON", "*.json"), ("All", "*.*")]
        )
        if not path:
            return
        try:
            with open(path) as f:
                state = json.load(f)

            self.rows = state["rows"]
            self.cols = state["cols"]
            self.cell_size = self._auto_cell_size(self.cols)

            # Rebuild canvases
            for w in self.field_frame.winfo_children():
                w.destroy()
            self.ctrl_fc  = FieldCanvas(self.field_frame, self.rows, self.cols,
                                        self.cell_size, "CONTROL (no robot)")
            self.robot_fc = FieldCanvas(self.field_frame, self.rows, self.cols,
                                        self.cell_size, "ROBOT")
            self.robot_fc.show_indicator()

            def parse(d):
                return {tuple(map(int, k.split(","))): float(v) for k, v in d.items()}

            self.ctrl_inf  = parse(state.get("ctrl_inf", {}))
            self.robot_inf = parse(state.get("robot_inf", {}))
            self.detached  = parse(state.get("detached", {}))

            self.cad_ctrl  = parse(state.get("cad_ctrl", {}))
            self.cad_robot = parse(state.get("cad_robot", {}))

            # Per-plant K (files from v4 have none → uniform K)
            self.k_variation = float(state.get("k_variation", 0.0))
            self.K_map = parse(state.get("K_map", {})) or {
                (c, rv): float(K) for c in range(self.cols) for rv in range(self.rows)
            }

            self.ctrl_fc.refresh_all(self.ctrl_inf)
            self.robot_fc.refresh_all(self.robot_inf)
            self.ctrl_fc.update_stats(self.ctrl_inf)
            self.robot_fc.update_stats(self.robot_inf)

            self.log_msg(f"Loaded {os.path.basename(path)} — "
                         f"MC={state.get('mc','?')} Cycle={state.get('cycle','?')} "
                         f"Round={state.get('round','?')}")
        except Exception as e:
            self.log_msg(f"⚠ Load error: {e}")

    def log_msg(self, text):
        self.log.config(state="normal")
        self.log.insert("end", text + "\n")
        self.log.config(state="disabled")
        self.log.see("end")


# ── Entry point ──────────────────────────────────────────────
if __name__ == "__main__":
    root = tk.Tk()
    FieldSimulation(root)
    root.mainloop()
