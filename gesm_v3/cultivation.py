"""
G.E.S.M. v3.0 — Módulo de Cultivo Bacteriano
Loop de monitoramento contínuo: pH, O2, temperatura e OD600.
Atua via bombas (correção de pH) e relés (controle térmico).
Dispara gatilho de purificação quando OD600 >= 1.2.
"""

import time
import logging
import threading
from enum import Enum, auto

import config

log = logging.getLogger("gesm.cultivation")


class CultivationState(Enum):
    IDLE        = auto()
    RUNNING     = auto()
    TRIGGERED   = auto()   # OD600 atingiu threshold
    PURIFYING   = auto()   # Resfriando para 4°C
    EXTRACTING  = auto()   # Injetando lisozima + filtração
    DONE        = auto()
    ERROR       = auto()


class CultivationController:
    """
    Máquina de estados para o cultivo bacteriano.
    Roda em thread separada para não bloquear o OLED.
    """

    # Intervalo de loop principal em segundos
    LOOP_INTERVAL_S     = 5.0
    # Intervalo de leitura OD600 (o laser consome energia — não ler rápido demais)
    OD600_INTERVAL_S    = float(config.OD600_CHECK_INTERVAL)
    # Temperatura alvo de purificação atingida quando diferença < 1°C
    PURIF_TEMP_REACHED  = config.TEMP_PURIFICATION + 1.0

    def __init__(self, sensors, pumps, thermal, oled):
        self._sensors  = sensors
        self._pumps    = pumps
        self._thermal  = thermal
        self._oled     = oled

        self._state    = CultivationState.IDLE
        self._running  = False
        self._thread: threading.Thread | None = None
        self._stop_event = threading.Event()

        self._last_od_check = 0.0

        log.info("CultivationController inicializado")

    # ──────────────────────────────────────────
    # Controle de ciclo de vida
    # ──────────────────────────────────────────

    def start(self):
        """Inicia o loop de cultivo em thread separada."""
        if self._running:
            log.warning("CultivationController já está rodando")
            return
        self._running = True
        self._stop_event.clear()
        self._state = CultivationState.RUNNING
        self._thermal.set_cultivation_mode()
        self._oled.update(mode="CULTIVATION")
        self._thread = threading.Thread(target=self._loop, daemon=True, name="gesm-cultivation")
        self._thread.start()
        log.info("Cultivo iniciado")

    def stop(self):
        """Para o loop de cultivo e aguarda a thread encerrar."""
        self._running = False
        self._stop_event.set()
        if self._thread and self._thread.is_alive():
            self._thread.join(timeout=10)
        log.info("Cultivo parado")

    @property
    def state(self) -> CultivationState:
        return self._state

    @property
    def is_done(self) -> bool:
        return self._state in (CultivationState.DONE, CultivationState.ERROR)

    # ──────────────────────────────────────────
    # Loop principal
    # ──────────────────────────────────────────

    def _loop(self):
        while self._running and not self._stop_event.is_set():
            try:
                self._tick()
            except Exception as e:
                msg = f"CULTIVO_ERR: {e}"
                log.exception(msg)
                self._oled.show_error(msg)
                self._state = CultivationState.ERROR
                self._running = False
                break

            self._stop_event.wait(timeout=self.LOOP_INTERVAL_S)

    def _tick(self):
        """Um ciclo de monitoramento e atuação."""
        state = self._state

        # ── Leitura de sensores ──
        data = self._sensors.read_all()
        ph   = data["ph"]
        o2   = data["o2"]
        temp = data["temp"]
        od   = data["od600"]

        # ── OD600: leitura periódica (controla o laser) ──
        now = time.monotonic()
        if now - self._last_od_check >= self.OD600_INTERVAL_S:
            self._last_od_check = now
            # Sensores.read_all() já leu OD600 — usa o valor atual
            log.info("OD600=%.3f | pH=%.2f | O2=%.1f mg/L | T=%.1f°C", od, ph, o2, temp)
        else:
            # Fora do intervalo: mantém último OD sem religar o laser
            od = None

        # ── Atualiza OLED com dados de sensores ──
        update_payload = {
            "ph":    ph,
            "o2":    o2,
            "temp":  temp,
        }
        if od is not None:
            update_payload["od600"] = od

        # ── Controle térmico (PID) ──
        thermal_state = self._thermal.update(temp)
        update_payload["cooler"]    = thermal_state["cooler"]
        update_payload["heater"]    = thermal_state["heater"]
        self._oled.update(**update_payload)

        # ── Máquina de estados ──
        if state == CultivationState.RUNNING:
            self._handle_running(ph, o2, temp, od)

        elif state == CultivationState.TRIGGERED:
            self._handle_triggered(temp)

        elif state == CultivationState.PURIFYING:
            self._handle_purifying(temp)

        elif state == CultivationState.EXTRACTING:
            self._handle_extracting()

    # ──────────────────────────────────────────
    # Handlers de estado
    # ──────────────────────────────────────────

    def _handle_running(self, ph: float, o2: float, temp: float, od: float | None):
        """Modo CULTIVO: monitora e corrige desvios."""

        # ── Alerta de hipóxia ──
        if o2 < config.O2_MINIMUM_MG_L:
            log.warning("HIPÓXIA: O2=%.1f mg/L < %.1f mg/L", o2, config.O2_MINIMUM_MG_L)
            self._oled.show_error(f"WARN: O2 BAIXO {o2:.1f}mg/L")
            # Aqui pode-se acionar aeração/agitador se existir

        # ── Correção de pH ──
        if ph < (config.PH_TARGET - config.PH_TOLERANCE):
            log.info("pH baixo (%.2f). Injetando solução base.", ph)
            self._oled.update(base_pump=True)
            self._pumps.inject_base_correction()
            self._oled.update(base_pump=False)

        elif ph > (config.PH_TARGET + config.PH_TOLERANCE):
            log.warning("pH alto (%.2f). Intervenção manual necessária.", ph)
            self._oled.show_error(f"WARN: pH ALTO {ph:.2f}")

        # ── Temperatura fora da faixa ──
        if temp > config.TEMP_CULTIVATION_MAX:
            log.warning("TEMPERATURA ALTA: %.1f°C > %.1f°C", temp, config.TEMP_CULTIVATION_MAX)
        elif temp < config.TEMP_CULTIVATION_MIN:
            log.warning("TEMPERATURA BAIXA: %.1f°C < %.1f°C", temp, config.TEMP_CULTIVATION_MIN)

        # ── Verificar gatilho OD600 ──
        if od is not None and od >= config.OD600_TRIGGER_VALUE:
            log.info("GATILHO OD600: %.3f >= %.3f — iniciando purificação", od, config.OD600_TRIGGER_VALUE)
            self._state = CultivationState.TRIGGERED
            self._oled.update(mode="TRIGGER", od600=od)

    def _handle_triggered(self, temp: float):
        """Estado TRIGGERED: inicia resfriamento para 4°C."""
        log.info("TRIGGERED — resfriando para %.1f°C (atual: %.1f°C)", config.TEMP_PURIFICATION, temp)
        self._thermal.set_purification_mode()
        self._state = CultivationState.PURIFYING

    def _handle_purifying(self, temp: float):
        """Estado PURIFYING: aguarda temperatura atingir 4°C."""
        log.info("PURIFICANDO — T=%.1f°C (alvo: %.1f°C)", temp, config.TEMP_PURIFICATION)
        if temp <= self.PURIF_TEMP_REACHED:
            log.info("Temperatura de purificação atingida: %.1f°C", temp)
            self._state = CultivationState.EXTRACTING

    def _handle_extracting(self):
        """Estado EXTRACTING: injeta lisozima e encerra cultivo."""
        log.info("EXTRAÇÃO — Injetando lisozima para lise celular")
        self._oled.show_error("LISE: LISOZIMA ON")
        self._pumps.inject_lysozyme()

        # Aguarda digestão pela lisozima (~90 segundos típico)
        log.info("Aguardando lise celular (90s)...")
        time.sleep(90.0)

        log.info("Extração concluída. Soro-Raiz pronto para filtragem 0.22µm")
        self._oled.update(mode="CULTIVATION")
        self._oled.show_error("PRONTO: FILTRAR 0.22um")
        self._state = CultivationState.DONE
        self._running = False
