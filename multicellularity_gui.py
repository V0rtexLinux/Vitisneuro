#!/usr/bin/env python3
"""
Vitisneuro Phagochimeris — Multicelularidade Verdadeira & Evolução da Espécie
GUI: Pygame + OpenGL  |  Dados: lidos dinamicamente dos arquivos gerados por gene.py

Fases:
  0  Título
  1  Célula Progenitora única (pulsação vital)
  2  Divisões Mitóticas — células permanecem unidas
  3  Diferenciação Celular — cada gene assume papel específico
  4  Multicelularidade Verdadeira — organismo integrado, movimento coletivo
  5  Linha do Tempo Evolutiva — driven pelos dados reais do genoma

Controles:
  ESPAÇO / → — avançar fase manualmente
  ESC        — sair
"""

import sys
import os
import math
import random
import time

import pygame
from pygame.locals import DOUBLEBUF, OPENGL, QUIT, KEYDOWN, K_ESCAPE, K_SPACE, K_RIGHT

from OpenGL.GL import (
    glViewport, glMatrixMode, glLoadIdentity, glOrtho,
    GL_PROJECTION, GL_MODELVIEW,
    glEnable, glDisable, glBlendFunc,
    GL_BLEND, GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_DEPTH_TEST,
    GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER,
    GL_LINEAR, GL_RGBA, GL_UNSIGNED_BYTE,
    glClearColor, glClear, GL_COLOR_BUFFER_BIT,
    glBegin, glEnd, glVertex2f, glColor4f, glColor3f,
    GL_TRIANGLE_FAN, GL_QUADS, GL_LINES, GL_LINE_LOOP, GL_POINTS,
    glGenTextures, glBindTexture, glTexParameteri, glTexImage2D,
    glDeleteTextures,
)
import numpy as np

W, H = 1280, 720
FPS  = 60

# ──────────────────────────────────────────────────────────────────────────────
# 1. CARREGAMENTO DINÂMICO DO GENOMA
# ──────────────────────────────────────────────────────────────────────────────

def load_cds_summary(path="Vitisneuro_CDS_Summary.txt"):
    genes = []
    cur = {}
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip()
            if line.startswith("[CDS]"):
                if cur:
                    genes.append(cur)
                cur = {"name": line[6:].strip()}
            elif "AA length" in line:
                cur["aa_len"] = int(line.split(":")[1].split()[0])
            elif "DNA length" in line:
                cur["dna_len"] = int(line.split(":")[1].split()[0])
            elif "RNA length" in line:
                cur["rna_len"] = int(line.split(":")[1].split()[0])
            elif "Fwd oligo" in line:
                cur["fwd"] = line.split(":", 1)[1].strip()
            elif "Rev oligo" in line:
                cur["rev"] = line.split(":", 1)[1].strip()
            elif "Stop codons" in line:
                cur["stop_ok"] = "0" in line
    if cur:
        genes.append(cur)
    return genes


def load_proteins(path="Vitisneuro_Proteins.faa"):
    proteins = {}
    name = None
    buf = []
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if line.startswith(">"):
                if name:
                    proteins[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            elif line:
                buf.append(line)
    if name:
        proteins[name] = "".join(buf)
    return proteins


def _infer_role(name):
    ROLES = {
        "Vinha_Cortex":          "Camada Cortical Protetora",
        "Vinha_Camuflagem":      "Camuflagem Adaptativa",
        "Neuro_Dopamine":        "Sinalização Dopaminérgica",
        "Neuro_Wipeout":         "Inibição Neural Seletiva",
        "Bombinha_Motor":        "Locomoção & Motor Flagelar",
        "Estomato_Vapor":        "Transporte de Água (Aquaporina)",
        "Adesao_Concreto":       "Adesão & Estrutura Matricial",
        "Sensor_Osmotico":       "Sensor de Pressão Osmótica",
        "Viral_Integrase":       "Integração de DNA Viral",
        "Reverse_Transcriptase": "Retrotranscrição Genômica",
        "Morfogenese_Vinha":     "Morfogênese & Crescimento",
        "Lise_Celular_Saida":    "Lise Celular Controlada",
        "Esporo_Infeccioso":     "Formação de Esporo Infeccioso",
        "CRISPR_Cas9_Cutter":    "Edição Gênica (CRISPR/Cas9)",
        "DNA_Ligase_K":          "Reparo & Ligação de DNA",
    }
    return ROLES.get(name, name.replace("_", " "))


def aa_to_color(seq):
    """Deriva cor RGBA biologicamente a partir da composição de aminoácidos."""
    if len(seq) < 3:
        return (0.5, 0.9, 0.5, 0.9)
    n = len(seq)
    hydrophobic = sum(1 for a in seq if a in "VILMFW")  / n
    polar       = sum(1 for a in seq if a in "STNQ")    / n
    charged_pos = sum(1 for a in seq if a in "KRH")     / n
    charged_neg = sum(1 for a in seq if a in "DE")      / n
    aromatic    = sum(1 for a in seq if a in "YFW")     / n
    glycine     = sum(1 for a in seq if a == "G")       / n

    r = min(1.0, charged_neg * 5.0 + aromatic * 2.5)
    g = min(1.0, polar * 4.5 + glycine * 3.0)
    b = min(1.0, hydrophobic * 3.5 + charged_pos * 2.5)

    mx = max(r, g, b, 0.35)
    return (r / mx, g / mx, b / mx, 0.90)


def build_cell_types(genes, proteins):
    types = []
    for g in genes:
        name  = g["name"]
        seq   = proteins.get(name, "MGA")
        color = aa_to_color(seq)
        aa    = g.get("aa_len", 100)
        size  = max(9.0, min(22.0, 9.0 + aa / 180.0))
        types.append({
            "name":    name,
            "role":    _infer_role(name),
            "seq":     seq,
            "aa_len":  aa,
            "dna_len": g.get("dna_len", 0),
            "rna_len": g.get("rna_len", 0),
            "fwd":     g.get("fwd", ""),
            "color":   color,
            "size":    size,
        })
    return types


# ──────────────────────────────────────────────────────────────────────────────
# 2. FÍSICA & ORGANISMO
# ──────────────────────────────────────────────────────────────────────────────

class Cell:
    __slots__ = ["x", "y", "vx", "vy", "ctype", "r", "alpha", "pulse", "age"]

    def __init__(self, x, y, ctype, radius):
        self.x, self.y    = float(x), float(y)
        self.vx, self.vy  = random.uniform(-0.5, 0.5), random.uniform(-0.5, 0.5)
        self.ctype        = ctype
        self.r            = float(radius)
        self.alpha        = 0.0
        self.pulse        = random.uniform(0.0, 2 * math.pi)
        self.age          = 0.0


class Organism:
    def __init__(self, cell_types):
        self.cells      = []
        self.bonds      = []
        self.cell_types = cell_types
        self._type_idx  = 0

    def spawn_progenitor(self, cx, cy):
        proto = {
            "name":   "Progenitor",
            "role":   "Célula Progenitora Original",
            "color":  (0.30, 1.00, 0.45, 1.0),
            "size":   20.0,
            "aa_len": 0,
        }
        c = Cell(cx, cy, proto, proto["size"])
        c.alpha = 1.0
        self.cells.append(c)

    def divide(self, parent_idx):
        parent = self.cells[parent_idx]
        if self._type_idx < len(self.cell_types):
            ctype = self.cell_types[self._type_idx]
            self._type_idx += 1
        else:
            ctype = random.choice(self.cell_types)

        angle = random.uniform(0, 2 * math.pi)
        dist  = parent.r * 2.4
        child = Cell(
            parent.x + math.cos(angle) * dist,
            parent.y + math.sin(angle) * dist,
            ctype,
            ctype["size"],
        )
        child.vx = math.cos(angle) * 2.5
        child.vy = math.sin(angle) * 2.5

        new_idx = len(self.cells)
        self.cells.append(child)
        self.bonds.append((parent_idx, new_idx))

    def update(self, dt, phase):
        cells = self.cells
        n     = len(cells)
        if n == 0:
            return

        # Spring forces along bonds
        for i, j in self.bonds:
            if i >= n or j >= n:
                continue
            ci, cj = cells[i], cells[j]
            dx = cj.x - ci.x
            dy = cj.y - ci.y
            d  = math.sqrt(dx * dx + dy * dy) + 1e-6
            rest  = (ci.r + cj.r) * 1.6
            force = (d - rest) * 0.07
            fx, fy = (dx / d) * force, (dy / d) * force
            ci.vx += fx;  ci.vy += fy
            cj.vx -= fx;  cj.vy -= fy

        # Pairwise repulsion (skip for very large colonies for speed)
        check_n = min(n, 40)
        for i in range(check_n):
            for j in range(i + 1, check_n):
                ci, cj = cells[i], cells[j]
                dx = cj.x - ci.x
                dy = cj.y - ci.y
                d2    = dx * dx + dy * dy + 1e-6
                mind  = (ci.r + cj.r) * 1.25
                if d2 < mind * mind:
                    d = math.sqrt(d2)
                    f = (mind - d) * 0.18
                    fx, fy = (dx / d) * f, (dy / d) * f
                    ci.vx -= fx;  ci.vy -= fy
                    cj.vx += fx;  cj.vy += fy

        # Soft center-of-mass attraction
        cx = sum(c.x for c in cells) / n
        cy = sum(c.y for c in cells) / n
        for c in cells:
            c.vx += (cx - c.x) * 0.0015
            c.vy += (cy - c.y) * 0.0015

        # Phase 4+: collective organism drift
        if phase >= 4:
            tv  = time.time() * 0.25
            for c in cells:
                c.vx += math.sin(tv + c.age * 0.3) * 0.08
                c.vy += math.cos(tv * 1.4 + c.age * 0.2) * 0.06

        # Integrate
        for c in cells:
            c.vx *= 0.82
            c.vy *= 0.82
            c.x  += c.vx * dt * 60.0
            c.y  += c.vy * dt * 60.0
            c.age   += dt
            c.pulse += dt * 2.8
            if c.alpha < 1.0:
                c.alpha = min(1.0, c.alpha + dt * 1.8)

        # Keep inside window with soft walls
        for c in cells:
            margin = 60.0
            if c.x < margin:       c.vx += 0.5
            if c.x > W - margin:   c.vx -= 0.5
            if c.y < margin:       c.vy += 0.5
            if c.y > H - margin:   c.vy -= 0.5


# ──────────────────────────────────────────────────────────────────────────────
# 3. OPENGL PRIMITIVES
# ──────────────────────────────────────────────────────────────────────────────

def gl_setup():
    glViewport(0, 0, W, H)
    glMatrixMode(GL_PROJECTION)
    glLoadIdentity()
    glOrtho(0, W, 0, H, -1, 1)
    glMatrixMode(GL_MODELVIEW)
    glLoadIdentity()
    glEnable(GL_BLEND)
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
    glDisable(GL_DEPTH_TEST)
    glClearColor(0.02, 0.02, 0.07, 1.0)


def draw_circle_filled(cx, cy, r, color, segs=52):
    r_, g_, b_, a_ = color
    glBegin(GL_TRIANGLE_FAN)
    glColor4f(r_, g_, b_, a_)
    glVertex2f(cx, cy)
    for i in range(segs + 1):
        ang = 2 * math.pi * i / segs
        glVertex2f(cx + math.cos(ang) * r, cy + math.sin(ang) * r)
    glEnd()


def draw_cell(cx, cy, r, color, pulse=0.0):
    rc, gc, bc, a = color
    pf = 1.0 + 0.06 * math.sin(pulse)
    # glow layers
    for layer in range(5, 0, -1):
        gr = r * pf * (1.0 + layer * 0.28)
        ga = a * 0.055 / layer
        draw_circle_filled(cx, cy, gr, (rc, gc, bc, ga))
    # core
    draw_circle_filled(cx, cy, r * pf, (rc, gc, bc, a))
    # specular highlight
    draw_circle_filled(cx - r * 0.22, cy + r * 0.22, r * 0.28,
                       (1.0, 1.0, 1.0, a * 0.22))


def draw_bond_line(x1, y1, x2, y2, color, alpha):
    rc, gc, bc = color[0], color[1], color[2]
    glBegin(GL_LINES)
    glColor4f(rc, gc, bc, alpha)
    glVertex2f(x1, y1)
    glVertex2f(x2, y2)
    glEnd()


def draw_rect(x, y, w, h, color):
    rc, gc, bc, a = color
    glBegin(GL_QUADS)
    glColor4f(rc, gc, bc, a)
    glVertex2f(x, y);     glVertex2f(x + w, y)
    glVertex2f(x + w, y + h); glVertex2f(x, y + h)
    glEnd()


# ──────────────────────────────────────────────────────────────────────────────
# 4. TEXT VIA PYGAME SURFACE → GL TEXTURE
# ──────────────────────────────────────────────────────────────────────────────

class TextRenderer:
    def __init__(self):
        self._cache = {}

    def _make(self, text, font, color):
        surf = font.render(text, True, color)
        w, h = surf.get_size()
        data = pygame.image.tostring(surf, "RGBA", True)
        tid  = glGenTextures(1)
        glBindTexture(GL_TEXTURE_2D, tid)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR)
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR)
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, data)
        return tid, w, h

    def render(self, text, font, x, y, color=(255, 255, 255), alpha=1.0):
        key = (text, id(font), color)
        if key not in self._cache:
            self._cache[key] = self._make(text, font, color)
        tid, tw, th = self._cache[key]

        from OpenGL.GL import (
            glEnable, glDisable, GL_TEXTURE_2D, glBindTexture,
            glBegin, glEnd, GL_QUADS, glColor4f,
            glTexCoord2f, glVertex2f,
        )
        glEnable(GL_TEXTURE_2D)
        glBindTexture(GL_TEXTURE_2D, tid)
        glColor4f(1, 1, 1, alpha)
        glBegin(GL_QUADS)
        glTexCoord2f(0, 0); glVertex2f(x,      y)
        glTexCoord2f(1, 0); glVertex2f(x + tw, y)
        glTexCoord2f(1, 1); glVertex2f(x + tw, y + th)
        glTexCoord2f(0, 1); glVertex2f(x,      y + th)
        glEnd()
        glDisable(GL_TEXTURE_2D)
        return tw, th

    def cleanup(self):
        for tid, _, _ in self._cache.values():
            glDeleteTextures(1, [tid])
        self._cache.clear()


# ──────────────────────────────────────────────────────────────────────────────
# 5. BACKGROUND NEBULA + STARS
# ──────────────────────────────────────────────────────────────────────────────

def gen_stars(n):
    return [
        (random.randint(0, W), random.randint(0, H),
         random.uniform(0.15, 1.0), random.uniform(0, 2 * math.pi))
        for _ in range(n)
    ]


def draw_stars(stars, t):
    glBegin(GL_POINTS)
    for sx, sy, br, ph in stars:
        b = br * (0.55 + 0.45 * math.sin(t * 0.6 + ph))
        glColor4f(b * 0.85, b * 0.90, b, b)
        glVertex2f(sx, sy)
    glEnd()


def draw_nebula(t):
    """Soft colored cloud in the background."""
    centers = [(W * 0.35, H * 0.55), (W * 0.65, H * 0.45), (W * 0.50, H * 0.30)]
    colors  = [(0.05, 0.0, 0.12), (0.0, 0.06, 0.14), (0.04, 0.03, 0.10)]
    for (cx, cy), (cr, cg, cb) in zip(centers, colors):
        for layer in range(6):
            rr = 180 + layer * 55 + 20 * math.sin(t * 0.12 + layer)
            aa = 0.03 - layer * 0.004
            if aa <= 0:
                continue
            draw_circle_filled(cx, cy, rr, (cr, cg, cb, aa), segs=32)


# ──────────────────────────────────────────────────────────────────────────────
# 6. EVOLUTION TIMELINE — built dynamically from genome data
# ──────────────────────────────────────────────────────────────────────────────

def build_evo_events(genes, cell_types):
    """
    Constrói eventos evolutivos dinamicamente a partir dos dados reais dos genes.
    Cada gene representa um marco evolutivo distinto.
    """
    INTROS = [
        ("Dia 0",         "Célula Progenitora Única surge no hospedeiro"),
        ("1ª Divisão",    "Mitose inaugural — células permanecem unidas"),
        ("4 Células",     "Mórula primitiva; gradientes químicos emergem"),
        ("16 Células",    "Blástula-análoga; polaridade axial estabelecida"),
    ]
    events = list(INTROS)
    for i, (ct, g) in enumerate(zip(cell_types, genes)):
        era  = f"Gen. {10 ** (i // 3):,}" if i > 0 else "Diferenciação I"
        desc = (f"{ct['name']} ativado — {ct['role']} "
                f"({ct['aa_len']} aa / {ct['dna_len']} bp)")
        events.append((era, desc))
    events.append(("Presente", "Vitisneuro Phagochimeris — organismo quimera completo"))
    return events


# ──────────────────────────────────────────────────────────────────────────────
# 7. MAIN LOOP
# ──────────────────────────────────────────────────────────────────────────────

PHASE_LABEL = [
    "Título",
    "Célula Progenitora",
    "Divisões Mitóticas",
    "Diferenciação Celular",
    "Multicelularidade Verdadeira",
    "Linha do Tempo Evolutiva",
]


def main():
    # ── Load genome data ─────────────────────────────────────────────────────
    try:
        genes      = load_cds_summary("Vitisneuro_CDS_Summary.txt")
        proteins   = load_proteins("Vitisneuro_Proteins.faa")
        cell_types = build_cell_types(genes, proteins)
        evo_events = build_evo_events(genes, cell_types)
        print(f"✅ Genoma carregado: {len(genes)} genes | "
              f"{sum(g['aa_len'] for g in genes):,} aa totais | "
              f"{sum(g['dna_len'] for g in genes):,} bp de CDS")
    except FileNotFoundError as err:
        print(f"❌  {err}")
        print("   → Execute gene.py primeiro para gerar os arquivos de dados.")
        sys.exit(1)

    # ── Pygame + OpenGL init ─────────────────────────────────────────────────
    pygame.init()
    pygame.display.set_mode((W, H), DOUBLEBUF | OPENGL)
    pygame.display.set_caption(
        "Vitisneuro Phagochimeris — Multicelularidade & Evolução | Pygame+OpenGL"
    )
    gl_setup()
    clock  = pygame.time.Clock()

    # Fonts
    f_huge   = pygame.font.SysFont("DejaVu Sans", 44, bold=True)
    f_large  = pygame.font.SysFont("DejaVu Sans", 28, bold=True)
    f_mid    = pygame.font.SysFont("DejaVu Sans", 20)
    f_small  = pygame.font.SysFont("DejaVu Sans", 15)
    f_mono   = pygame.font.SysFont("DejaVu Sans Mono", 13)

    tr     = TextRenderer()
    stars  = gen_stars(240)

    # ── Simulation state ─────────────────────────────────────────────────────
    org         = Organism(cell_types)
    org.spawn_progenitor(W // 2, H // 2)

    phase        = 0
    phase_timer  = 0.0
    div_timer    = 0.0
    div_count    = 0
    max_divs     = len(cell_types)
    evo_timer    = 0.0
    title_alpha  = 0.0

    # Phase auto-advance times (seconds); 0 = manual only
    PHASE_DUR = [4.5, 3.5, 0, 5.0, 6.0, 0]

    prev_t = time.time()
    running = True

    while running:
        now = time.time()
        dt  = min(now - prev_t, 0.05)
        prev_t = now
        phase_timer += dt

        # ── Events ───────────────────────────────────────────────────────────
        for ev in pygame.event.get():
            if ev.type == QUIT:
                running = False
            elif ev.type == KEYDOWN:
                if ev.key == K_ESCAPE:
                    running = False
                elif ev.key in (K_SPACE, K_RIGHT) and phase < 5:
                    phase += 1
                    phase_timer = 0.0

        # ── Phase transitions ────────────────────────────────────────────────
        if phase == 0:
            title_alpha = min(1.0, phase_timer / 1.8)
            if phase_timer > PHASE_DUR[0]:
                phase = 1; phase_timer = 0.0

        elif phase == 1:
            if phase_timer > PHASE_DUR[1]:
                phase = 2; phase_timer = 0.0; div_timer = 0.0

        elif phase == 2:
            div_timer += dt
            if div_count < max_divs and div_timer > 0.50:
                div_timer = 0.0
                parent_i  = random.randint(0, len(org.cells) - 1)
                org.divide(parent_i)
                div_count += 1
            if div_count >= max_divs:
                phase = 3; phase_timer = 0.0

        elif phase == 3:
            if phase_timer > PHASE_DUR[3]:
                phase = 4; phase_timer = 0.0

        elif phase == 4:
            if phase_timer > PHASE_DUR[4]:
                phase = 5; phase_timer = 0.0; evo_timer = 0.0

        elif phase == 5:
            evo_timer += dt

        # ── Physics ──────────────────────────────────────────────────────────
        org.update(dt, phase)

        # ── Render ───────────────────────────────────────────────────────────
        glClear(GL_COLOR_BUFFER_BIT)
        draw_nebula(now)
        draw_stars(stars, now)

        # ── Draw organism (phases 1-5) ────────────────────────────────────────
        if phase >= 1:
            cells = org.cells

            # Bonds
            for i, j in org.bonds:
                if i < len(cells) and j < len(cells):
                    ci, cj = cells[i], cells[j]
                    a = min(ci.alpha, cj.alpha) * 0.35
                    draw_bond_line(ci.x, ci.y, cj.x, cj.y, cj.ctype["color"], a)

            # Cells
            for c in cells:
                col = list(c.ctype["color"])
                col[3] *= c.alpha
                draw_cell(c.x, c.y, c.r, tuple(col), c.pulse)

        # ── PHASE 0: Title ────────────────────────────────────────────────────
        if phase == 0:
            a = title_alpha
            tr.render("VITISNEURO PHAGOCHIMERIS",
                      f_huge, W // 2 - 390, H // 2 + 90,
                      (70, 220, 120), a)
            tr.render("Evolução para a Multicelularidade Verdadeira",
                      f_large, W // 2 - 330, H // 2 + 40,
                      (140, 210, 170), a * 0.9)
            total_aa  = sum(g["aa_len"] for g in genes)
            total_bp  = sum(g["dna_len"] for g in genes)
            tr.render(
                f"Genoma: {len(genes)} genes  |  {total_aa:,} aminoácidos  |  {total_bp:,} bp de CDS",
                f_small, W // 2 - 240, H // 2 - 2, (100, 175, 140), a * 0.85,
            )
            tr.render("Dados carregados dinamicamente de gene.py",
                      f_small, W // 2 - 175, H // 2 - 22, (80, 140, 110), a * 0.75)
            tr.render("ESPAÇO → próxima fase   |   ESC → sair",
                      f_small, W // 2 - 150, H // 2 - 55, (70, 110, 90), a * 0.65)

        # ── PHASE 1: Progenitor ───────────────────────────────────────────────
        if phase == 1:
            a = min(1.0, phase_timer / 1.0)
            tr.render("CÉLULA PROGENITORA ÚNICA", f_large,
                      W // 2 - 220, H - 70, (80, 230, 130), a)
            tr.render("Uma única célula — origem de toda a linhagem Vitisneuro",
                      f_small, W // 2 - 240, H - 92, (120, 180, 140), a * 0.9)

        # ── PHASE 2: Division progress ────────────────────────────────────────
        if phase == 2:
            prog   = div_count / max(1, max_divs)
            bar_w  = int((W - 200) * prog)
            draw_rect(100, H - 42, bar_w, 22, (0.15, 0.75, 0.35, 0.75))
            draw_rect(100, H - 42, W - 200, 22, (0.3, 0.5, 0.4, 0.2))
            tr.render(
                f"Divisão mitótica  {div_count}/{max_divs}  —  {len(org.cells)} células formadas",
                f_small, 110, H - 40, (200, 255, 210),
            )
            tr.render("Células-filhas permanecem unidas após cada divisão (ligações visíveis)",
                      f_small, 30, H - 62, (140, 200, 160), 0.85)

        # ── PHASE 3: Differentiation panel ───────────────────────────────────
        if phase == 3:
            a = min(1.0, phase_timer / 1.2)
            tr.render("DIFERENCIAÇÃO CELULAR ATIVA", f_large,
                      W // 2 - 245, H - 58, (180, 255, 140), a)
            tr.render("Cada grupo assume função específica — interdependência emerge",
                      f_small, W // 2 - 270, H - 80, (140, 200, 150), a * 0.9)

            # Right-side legend derived from actual genome data
            panel_x = W - 310
            draw_rect(panel_x - 8, 5, 318, min(len(cell_types), 14) * 26 + 30,
                      (0.02, 0.08, 0.04, 0.65))
            tr.render("Tipos Celulares (dados do genoma)", f_small,
                      panel_x, min(len(cell_types), 14) * 26 + 24, (100, 200, 130), a)
            for idx, ct in enumerate(cell_types[:14]):
                yy   = min(len(cell_types), 14) * 26 - idx * 26 + 6
                rgb  = tuple(int(v * 255) for v in ct["color"][:3])
                draw_circle_filled(panel_x + 7, yy + 7, 6.5, ct["color"])
                tr.render(f"{ct['name']}  ({ct['aa_len']} aa)",
                          f_small, panel_x + 18, yy, rgb, a)

        # ── PHASE 4: Multicellularity achieved ───────────────────────────────
        if phase == 4:
            a = min(1.0, phase_timer / 1.5)

            # Top banner
            draw_rect(0, H - 65, W, 65, (0.0, 0.12, 0.04, 0.80))
            tr.render("✦  MULTICELULARIDADE VERDADEIRA ALCANÇADA  ✦",
                      f_large, W // 2 - 360, H - 42, (255, 230, 60), a)
            tr.render(
                "Células interdependentes — nenhuma sobrevive isolada — organismo unificado em movimento",
                f_small, W // 2 - 330, H - 62, (190, 230, 160), a * 0.9,
            )

            # Left stats panel from genome data
            total_aa  = sum(g["aa_len"] for g in genes)
            total_dna = sum(g["dna_len"] for g in genes)
            total_rna = sum(g.get("rna_len", 0) for g in genes)
            draw_rect(6, 6, 290, 130, (0.0, 0.08, 0.03, 0.80))
            tr.render("Estatísticas Genômicas", f_small, 14, 122, (100, 200, 130), a)
            tr.render(f"Genes ativos : {len(genes)}", f_small, 14, 100, (160, 230, 180), a)
            tr.render(f"Total AA     : {total_aa:,}", f_small, 14, 80,  (160, 230, 180), a)
            tr.render(f"Total CDS DNA: {total_dna:,} bp", f_small, 14, 60, (160, 230, 180), a)
            tr.render(f"Total mRNA   : {total_rna:,} nt", f_small, 14, 40, (160, 230, 180), a)
            tr.render(f"Células vivas: {len(org.cells)}", f_small, 14, 20, (120, 255, 160), a)

        # ── PHASE 5: Evolution timeline ───────────────────────────────────────
        if phase == 5:
            # Soft dark overlay so organism is visible but timeline is readable
            draw_rect(0, 0, W, H, (0.0, 0.0, 0.05, 0.55))

            # Header
            draw_rect(0, H - 52, W, 52, (0.0, 0.07, 0.15, 0.90))
            tr.render(
                "LINHA DO TEMPO EVOLUTIVA  —  VITISNEURO PHAGOCHIMERIS",
                f_large, W // 2 - 390, H - 36, (80, 210, 255),
            )
            tr.render(
                "Cada marco impulsionado pelos dados reais do genoma (gene.py)",
                f_small, W // 2 - 255, H - 52, (100, 160, 200), 0.85,
            )

            # Horizontal timeline bar
            draw_rect(40, H // 2 - 3, W - 80, 6, (0.15, 0.40, 0.65, 0.60))

            n_ev   = len(evo_events)
            spacing = (W - 100) // max(1, n_ev - 1)

            for i, (era, desc) in enumerate(evo_events):
                node_x = 50 + i * spacing
                node_y = H // 2

                # Stagger visibility: events appear one by one over time
                appear = min(1.0, max(0.0, evo_timer * 1.1 - i * 0.55))
                if appear <= 0.02:
                    continue

                # Node color from cell type (or default)
                if i < len(cell_types):
                    nc = cell_types[i]["color"]
                else:
                    nc = (0.4, 0.8, 1.0, 0.9)

                # Node circle
                draw_circle_filled(node_x, node_y, 11 * appear, nc)

                # Stem
                stem_h = 80
                glBegin(GL_LINES)
                glColor4f(nc[0], nc[1], nc[2], appear * 0.6)
                if i % 2 == 0:
                    glVertex2f(node_x, node_y + 11)
                    glVertex2f(node_x, node_y + stem_h)
                else:
                    glVertex2f(node_x, node_y - 11)
                    glVertex2f(node_x, node_y - stem_h)
                glEnd()

                rgb = tuple(int(v * 255) for v in nc[:3])
                # Era label
                if i % 2 == 0:
                    tr.render(era,   f_small, node_x - 28, node_y + stem_h + 2,  rgb, appear)
                    # Wrap description into two lines of ~22 chars
                    line1 = desc[:26]
                    line2 = desc[26:52] if len(desc) > 26 else ""
                    line3 = desc[52:78] if len(desc) > 52 else ""
                    tr.render(line1, f_mono, node_x - 50, node_y + stem_h + 20, (175, 200, 195), appear * 0.9)
                    if line2:
                        tr.render(line2, f_mono, node_x - 50, node_y + stem_h + 36, (175, 200, 195), appear * 0.85)
                    if line3:
                        tr.render(line3, f_mono, node_x - 50, node_y + stem_h + 52, (175, 200, 195), appear * 0.80)
                else:
                    tr.render(era,   f_small, node_x - 28, node_y - stem_h - 18, rgb, appear)
                    line1 = desc[:26]
                    line2 = desc[26:52] if len(desc) > 26 else ""
                    line3 = desc[52:78] if len(desc) > 52 else ""
                    tr.render(line1, f_mono, node_x - 50, node_y - stem_h - 36, (175, 200, 195), appear * 0.9)
                    if line2:
                        tr.render(line2, f_mono, node_x - 50, node_y - stem_h - 52, (175, 200, 195), appear * 0.85)
                    if line3:
                        tr.render(line3, f_mono, node_x - 50, node_y - stem_h - 68, (175, 200, 195), appear * 0.80)

            # Bottom stats bar
            draw_rect(0, 0, W, 32, (0.0, 0.05, 0.12, 0.90))
            total_aa  = sum(g["aa_len"]  for g in genes)
            total_dna = sum(g["dna_len"] for g in genes)
            tr.render(
                f"Genoma: {len(genes)} genes  |  {total_aa:,} aa  |  {total_dna:,} bp CDS  "
                f"|  {len(org.cells)} células ativas no organismo",
                f_small, 12, 10, (100, 190, 150),
            )
            tr.render("ESC → sair", f_small, W - 95, 10, (90, 130, 115))

        # ── Global HUD (phases 1–4) ───────────────────────────────────────────
        if 1 <= phase <= 4:
            tr.render(f"Fase {phase}/5: {PHASE_LABEL[phase]}", f_small, 8, H - 18, (80, 140, 100))
            tr.render("ESPAÇO → próxima fase", f_small, W - 180, H - 18, (70, 110, 90))

        pygame.display.flip()
        clock.tick(FPS)

    tr.cleanup()
    pygame.quit()
    sys.exit(0)


if __name__ == "__main__":
    main()
