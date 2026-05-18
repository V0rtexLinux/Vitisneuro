"""
G.E.S.M. v3.0 — Módulo de Interface OLED
Gerencia o display SSD1309/SSD1306 128x64 via I2C.
Dependências: luma.oled, luma.core, Pillow
  pip install luma.oled pillow
"""

import time
import threading
from typing import Optional
from collections import deque

from luma.core.interface.serial import i2c
from luma.oled.device import ssd1306
from PIL import Image, ImageDraw, ImageFont

import config

# ─────────────────────────────────────────────
# Fonte monoespaçada embutida (padrão Pillow)
# Para fonte melhor: ImageFont.truetype("DejaVuSansMono.ttf", 9)
# ─────────────────────────────────────────────
try:
    FONT_SM = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf", 8)
    FONT_MD = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf", 10)
    FONT_LG = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf", 13)
except IOError:
    FONT_SM = ImageFont.load_default()
    FONT_MD = ImageFont.load_default()
    FONT_LG = ImageFont.load_default()

W = config.OLED_WIDTH
H = config.OLED_HEIGHT


class OLEDController:
    """
    Controlador do display OLED. Thread-safe.
    Mantém um buffer de estado e redesenha em loop a taxa OLED_REFRESH_HZ.
    """

    def __init__(self):
        serial = i2c(port=1, address=config.OLED_I2C_ADDRESS)
        self.device = ssd1306(serial, width=W, height=H)
        self._lock = threading.Lock()
        self._running = False
        self._thread: Optional[threading.Thread] = None

        # Estado compartilhado — atualizado pelos outros módulos
        self.state = {
            # Modos: BOOT | USB_SCAN | VALIDATING | WAIT_START | USB_MENU
            #        SYNTHESIS | CULTIVATION | TRIGGER | ERROR
            "mode":        "BOOT",
            "od600":       0.000,
            "ph":          7.00,
            "o2":          8.0,             # mg/L
            "temp":        25.0,            # °C
            "cooler":      False,
            "heater":      False,
            "base_pump":   False,
            "synthesis_base":  0,           # base atual
            "synthesis_total": 0,           # total de bases
            "synthesis_nuc":   "-",         # nucleotídeo atual
            "synthesis_step":  "-",         # etapa atual (TCA, IOD…)
            "gc_content":  0.0,
            "error_msg":   "",
            "cycle":       0,
            # USB / validação
            "usb_files":      [],           # lista de nomes de arquivos no USB
            "usb_selected":   0,            # índice do arquivo selecionado no menu
            "usb_status":     "",           # mensagem de status do scan USB
            "validation_msg": "",           # resultado da validação do DNA
            "validation_ok":  False,        # True = validação passou
            "seq_id":         "",           # ID da sequência carregada
            "seq_bp":         0,            # comprimento em bp
            "seq_gc":         0.0,          # GC content %
            "seq_tm":         0.0,          # Tm °C
        }

        # Histórico OD600 para gráfico (últimos 64 pontos)
        self._od_history: deque = deque([0.0] * W, maxlen=W)

    # ──────────────────────────────────────────
    # API pública — chamada pelos outros módulos
    # ──────────────────────────────────────────

    def update(self, **kwargs):
        """Atualiza campos do estado de forma thread-safe."""
        with self._lock:
            for k, v in kwargs.items():
                if k in self.state:
                    self.state[k] = v
            if "od600" in kwargs:
                self._od_history.append(kwargs["od600"])

    def show_error(self, msg: str):
        with self._lock:
            self.state["mode"] = "ERROR"
            self.state["error_msg"] = msg

    def clear_error(self):
        with self._lock:
            self.state["error_msg"] = ""

    # ──────────────────────────────────────────
    # Loop de renderização
    # ──────────────────────────────────────────

    def start(self):
        self._running = True
        self._thread = threading.Thread(target=self._render_loop, daemon=True)
        self._thread.start()

    def stop(self):
        self._running = False
        if self._thread:
            self._thread.join(timeout=2)
        self.device.cleanup()

    def _render_loop(self):
        interval = 1.0 / config.OLED_REFRESH_HZ
        while self._running:
            t0 = time.monotonic()
            with self._lock:
                state_copy = dict(self.state)
                od_hist = list(self._od_history)
            self._draw_frame(state_copy, od_hist)
            elapsed = time.monotonic() - t0
            time.sleep(max(0, interval - elapsed))

    # ──────────────────────────────────────────
    # Renderização por modo
    # ──────────────────────────────────────────

    def _draw_frame(self, s: dict, od_hist: list):
        img = Image.new("1", (W, H), 0)
        draw = ImageDraw.Draw(img)

        mode = s["mode"]

        if mode == "ERROR":
            self._draw_error(draw, s)
        elif mode == "SYNTHESIS":
            self._draw_synthesis(draw, s)
        elif mode == "CULTIVATION":
            self._draw_cultivation(draw, s, od_hist)
        elif mode == "TRIGGER":
            self._draw_trigger(draw, s, od_hist)
        elif mode == "BOOT":
            self._draw_boot(draw, s)
        elif mode == "USB_SCAN":
            self._draw_usb_scan(draw, s)
        elif mode == "USB_MENU":
            self._draw_usb_menu(draw, s)
        elif mode == "VALIDATING":
            self._draw_validating(draw, s)
        elif mode == "WAIT_START":
            self._draw_wait_start(draw, s)
        else:
            self._draw_cultivation(draw, s, od_hist)

        self.device.display(img)

    # ── Tela BOOT ──────────────────────────────
    def _draw_boot(self, draw: ImageDraw.ImageDraw, s: dict):
        draw.text((2, 2),  "G.E.S.M. v3.0", font=FONT_LG, fill=1)
        draw.text((2, 18), "Vitisneuro", font=FONT_MD, fill=1)
        draw.text((2, 30), "Phagochimeris", font=FONT_MD, fill=1)
        draw.text((2, 46), "Inicializando...", font=FONT_SM, fill=1)
        # Barra de progresso animada
        cycle = s["cycle"] % W
        draw.rectangle([0, 60, cycle, 63], outline=1, fill=1)

    # ── Tela SYNTHESIS ─────────────────────────
    def _draw_synthesis(self, draw: ImageDraw.ImageDraw, s: dict):
        pct = 0.0
        if s["synthesis_total"] > 0:
            pct = s["synthesis_base"] / s["synthesis_total"] * 100

        # Cabeçalho
        draw.text((0, 0), "■ SINTESE DNA", font=FONT_MD, fill=1)
        draw.line([(0, 12), (W, 12)], fill=1)

        # Nucleotídeo e etapa atual
        draw.text((0, 14), f"NUC: {s['synthesis_nuc']}", font=FONT_MD, fill=1)
        draw.text((64, 14), f"STEP:{s['synthesis_step']}", font=FONT_SM, fill=1)

        # Contagem de bases
        base_str = f"{s['synthesis_base']:,}/{s['synthesis_total']:,} bp"
        draw.text((0, 26), base_str, font=FONT_SM, fill=1)

        # GC Content
        gc_str = f"GC:{s['gc_content']:.1f}%"
        draw.text((80, 26), gc_str, font=FONT_SM, fill=1)

        # Barra de progresso
        bar_y = 37
        bar_w = W - 2
        draw.rectangle([0, bar_y, bar_w, bar_y + 7], outline=1, fill=0)
        fill_w = int(bar_w * pct / 100)
        if fill_w > 0:
            draw.rectangle([0, bar_y, fill_w, bar_y + 7], fill=1)

        # Percentual
        draw.text((0, 47), f"{pct:.2f}%  T={s['temp']:.1f}C", font=FONT_SM, fill=1)

        # Status cooler/heater
        cooler_icon = "COOL:ON" if s["cooler"] else "COOL:--"
        draw.text((0, 56), cooler_icon, font=FONT_SM, fill=1)

    # ── Tela CULTIVATION ───────────────────────
    def _draw_cultivation(self, draw: ImageDraw.ImageDraw, s: dict, od_hist: list):
        # Cabeçalho
        draw.text((0, 0), "■ CULTIVO", font=FONT_MD, fill=1)
        draw.line([(0, 12), (W, 12)], fill=1)

        # Parâmetros — coluna esquerda
        draw.text((0, 14), f"pH  {s['ph']:.2f}", font=FONT_SM, fill=1)
        draw.text((0, 23), f"O2  {s['o2']:.1f}mg/L", font=FONT_SM, fill=1)
        draw.text((0, 32), f"T°  {s['temp']:.1f}C", font=FONT_SM, fill=1)
        draw.text((0, 41), f"OD  {s['od600']:.3f}", font=FONT_SM, fill=1)

        # Indicadores de atuadores
        c_str = "COOL" if s["cooler"] else "----"
        h_str = "HEAT" if s["heater"] else "----"
        b_str = "BASE" if s["base_pump"] else "----"
        draw.text((0, 50), f"{c_str} {h_str} {b_str}", font=FONT_SM, fill=1)

        # Gráfico OD600 — coluna direita (64×38 px)
        graph_x0 = 66
        graph_y0 = 13
        graph_w  = W - graph_x0 - 1
        graph_h  = 38

        draw.rectangle([graph_x0, graph_y0, graph_x0 + graph_w, graph_y0 + graph_h], outline=1, fill=0)

        # Linha de trigger OD600 = 1.2
        od_max = 2.0
        trigger_y = graph_y0 + graph_h - int(config.OD600_TRIGGER_VALUE / od_max * graph_h)
        draw.line([(graph_x0, trigger_y), (graph_x0 + graph_w, trigger_y)], fill=1)

        # Plot histórico
        recent = od_hist[-graph_w:]
        for i, od in enumerate(recent):
            px = graph_x0 + i
            py = graph_y0 + graph_h - int(min(od, od_max) / od_max * graph_h)
            py = max(graph_y0 + 1, min(graph_y0 + graph_h - 1, py))
            draw.point((px, py), fill=1)

        draw.text((graph_x0, graph_y0 + graph_h + 2), "OD600", font=FONT_SM, fill=1)

    # ── Tela TRIGGER ───────────────────────────
    def _draw_trigger(self, draw: ImageDraw.ImageDraw, s: dict, od_hist: list):
        draw.text((0, 0), "!! TRIGGER !!", font=FONT_LG, fill=1)
        draw.line([(0, 16), (W, 16)], fill=1)
        draw.text((0, 19), f"OD600 = {s['od600']:.3f}", font=FONT_MD, fill=1)
        draw.text((0, 31), "PURIFICACAO", font=FONT_MD, fill=1)
        draw.text((0, 43), "Resfriando -> 4C", font=FONT_SM, fill=1)
        draw.text((0, 52), f"T atual: {s['temp']:.1f}C", font=FONT_SM, fill=1)

    # ── Tela ERROR ─────────────────────────────
    def _draw_error(self, draw: ImageDraw.ImageDraw, s: dict):
        draw.text((0, 0), "!! CRITICAL !!", font=FONT_MD, fill=1)
        draw.line([(0, 13), (W, 13)], fill=1)
        msg = s["error_msg"]
        lines = [msg[i:i+21] for i in range(0, len(msg), 21)]
        for idx, line in enumerate(lines[:4]):
            draw.text((0, 16 + idx * 11), line, font=FONT_SM, fill=1)
        if s["cycle"] % 2 == 0:
            draw.rectangle([0, 0, W - 1, H - 1], outline=1, fill=0)

    # ── Tela USB_SCAN ───────────────────────────
    def _draw_usb_scan(self, draw: ImageDraw.ImageDraw, s: dict):
        """Exibida enquanto o sistema escaneia o pendrive."""
        draw.text((0, 0), "USB DETECTADO", font=FONT_MD, fill=1)
        draw.line([(0, 12), (W, 12)], fill=1)

        # Animação de spinner usando o cycle
        frames = ["|", "/", "-", "\\"]
        spinner = frames[s["cycle"] % 4]
        draw.text((0, 15), f"{spinner} Escaneando...", font=FONT_SM, fill=1)

        status = s.get("usb_status", "")
        if status:
            lines = [status[i:i+21] for i in range(0, len(status), 21)]
            for i, line in enumerate(lines[:3]):
                draw.text((0, 27 + i * 11), line, font=FONT_SM, fill=1)

        # Barra pulsante na base
        pulse = (s["cycle"] % 20) * (W // 20)
        draw.rectangle([0, 60, pulse, 63], fill=1)

    # ── Tela USB_MENU ───────────────────────────
    def _draw_usb_menu(self, draw: ImageDraw.ImageDraw, s: dict):
        """
        Menu de seleção de arquivo do USB.
        Exibe até 3 arquivos visíveis por vez com cursor de seleção.
        """
        files    = s.get("usb_files", [])
        selected = s.get("usb_selected", 0)
        n        = len(files)

        draw.text((0, 0), f"USB: {n} arquivo(s)", font=FONT_MD, fill=1)
        draw.line([(0, 12), (W, 12)], fill=1)

        if n == 0:
            draw.text((0, 18), "Nenhum arquivo", font=FONT_SM, fill=1)
            draw.text((0, 29), "de sequencia", font=FONT_SM, fill=1)
            draw.text((0, 40), "encontrado.", font=FONT_SM, fill=1)
            return

        # Janela de 3 itens em torno do selecionado
        win_start = max(0, min(selected - 1, n - 3))
        visible   = files[win_start:win_start + 3]

        for i, fname in enumerate(visible):
            real_idx = win_start + i
            y = 15 + i * 15

            if real_idx == selected:
                # Fundo preenchido para item selecionado
                draw.rectangle([0, y - 1, W - 1, y + 10], fill=1)
                draw.text((4, y), f">{fname[:19]}", font=FONT_SM, fill=0)
            else:
                draw.text((4, y), f" {fname[:19]}", font=FONT_SM, fill=1)

        # Rodapé: instrução de uso
        draw.line([(0, 58), (W, 58)], fill=1)
        draw.text((0, 59), "Hold START=selecionar", font=FONT_SM, fill=1)

    # ── Tela VALIDATING ─────────────────────────
    def _draw_validating(self, draw: ImageDraw.ImageDraw, s: dict):
        """Exibida durante análise Biopython + ML da sequência selecionada."""
        draw.text((0, 0), "VALIDANDO DNA", font=FONT_MD, fill=1)
        draw.line([(0, 12), (W, 12)], fill=1)

        seq_id = s.get("seq_id", "")
        if seq_id:
            draw.text((0, 15), seq_id[:21], font=FONT_SM, fill=1)

        # Animação de barras de análise
        cycle = s["cycle"]
        for bar_i in range(4):
            bar_x = bar_i * 32
            active = (cycle // 4) % 4 == bar_i
            label  = ["GC", "Tm", "ORF", "ML"][bar_i]
            bar_h  = 15 if active else 8
            bar_y  = 38 - bar_h
            draw.rectangle([bar_x + 2, bar_y, bar_x + 28, 38], fill=1 if active else 0, outline=1)
            draw.text((bar_x + 6, 40), label, font=FONT_SM, fill=1)

        msg = s.get("validation_msg", "")
        if msg:
            draw.text((0, 54), msg[:21], font=FONT_SM, fill=1)

    # ── Tela WAIT_START ─────────────────────────
    def _draw_wait_start(self, draw: ImageDraw.ImageDraw, s: dict):
        """
        Tela exibida após validação bem-sucedida do DNA.
        Mostra resumo da sequência e o botão START pulsante.
        Aparece SOMENTE se o scanner/Biopython validaram a sequência.
        """
        ok = s.get("validation_ok", False)

        if not ok:
            # Validação falhou — não exibe START
            draw.text((0, 0), "VALIDACAO FALHOU", font=FONT_MD, fill=1)
            draw.line([(0, 13), (W, 13)], fill=1)
            msg = s.get("validation_msg", "Erro desconhecido")
            lines = [msg[i:i+21] for i in range(0, len(msg), 21)]
            for i, line in enumerate(lines[:3]):
                draw.text((0, 16 + i * 13), line, font=FONT_SM, fill=1)
            draw.text((0, 55), "Insira novo USB", font=FONT_SM, fill=1)
            return

        # ── Validação OK — exibe resumo + START ──
        # Cabeçalho com check
        draw.text((0, 0), "DNA VALIDADO  OK", font=FONT_MD, fill=1)
        draw.line([(0, 12), (W, 12)], fill=1)

        # Resumo da sequência
        seq_id = s.get("seq_id", "?")
        seq_bp = s.get("seq_bp", 0)
        seq_gc = s.get("seq_gc", 0.0)
        seq_tm = s.get("seq_tm", 0.0)

        draw.text((0, 14), f"{seq_id[:16]}", font=FONT_SM, fill=1)
        draw.text((0, 23), f"{seq_bp:,} bp  GC={seq_gc:.1f}%", font=FONT_SM, fill=1)
        draw.text((0, 32), f"Tm={seq_tm:.1f}C", font=FONT_SM, fill=1)

        # Botão START pulsante — pisca com o cycle
        pulse_on = (s["cycle"] // 3) % 2 == 0
        btn_x0, btn_y0 = 20, 43
        btn_x1, btn_y1 = W - 20, 60

        if pulse_on:
            # Fundo preenchido (botão destacado)
            draw.rectangle([btn_x0, btn_y0, btn_x1, btn_y1], fill=1)
            draw.text((btn_x0 + 10, btn_y0 + 3), "[ START ]", font=FONT_MD, fill=0)
        else:
            # Apenas contorno
            draw.rectangle([btn_x0, btn_y0, btn_x1, btn_y1], outline=1, fill=0)
            draw.text((btn_x0 + 10, btn_y0 + 3), "[ START ]", font=FONT_MD, fill=1)

        # Instrução embaixo do botão
        draw.text((2, 61), "Segure o botao para iniciar", font=FONT_SM, fill=1)
