"""
G.E.S.M. v3.0 — Módulo de Controle Térmico
Gerencia os relés de cooler (water cooling) e heater via GPIO.
Implementa controle PID simples para manter temperatura alvo.
Dependências: RPi.GPIO
"""

import time
import logging
import threading

import RPi.GPIO as GPIO

import config

log = logging.getLogger("gesm.thermal")


class ThermalController:
    """
    Controle PID de temperatura do biorreator.
    Atua sobre dois relés:
      - RELAY_COOLER_PIN: bomba d'água + radiador
      - RELAY_HEATER_PIN: resistência de aquecimento
    """

    def __init__(self):
        # GPIO já configurado pelo PumpController (setmode BCM)
        GPIO.setup(config.RELAY_COOLER_PIN, GPIO.OUT, initial=GPIO.LOW)
        GPIO.setup(config.RELAY_HEATER_PIN, GPIO.OUT, initial=GPIO.LOW)

        self._cooler_on = False
        self._heater_on = False
        self._lock = threading.Lock()

        # PID — parâmetros sintonizados para água em tanque pequeno (~2L)
        self._kp = 2.0
        self._ki = 0.1
        self._kd = 0.5
        self._integral = 0.0
        self._prev_error = 0.0
        self._last_time = time.monotonic()

        # Setpoint atual (pode mudar entre modos)
        self._setpoint = (config.TEMP_CULTIVATION_MIN + config.TEMP_CULTIVATION_MAX) / 2.0

        log.info("ThermalController inicializado. Setpoint=%s°C", self._setpoint)

    # ──────────────────────────────────────────
    # Setpoints
    # ──────────────────────────────────────────

    def set_cultivation_mode(self):
        """Setpoint para modo cultivo: centro da faixa 30-37°C."""
        self._setpoint = (config.TEMP_CULTIVATION_MIN + config.TEMP_CULTIVATION_MAX) / 2.0
        self._reset_pid()
        log.info("Modo CULTIVO: setpoint=%.1f°C", self._setpoint)

    def set_purification_mode(self):
        """Setpoint para modo purificação: 4°C (lise criogênica)."""
        self._setpoint = config.TEMP_PURIFICATION
        self._reset_pid()
        log.info("Modo PURIFICAÇÃO: setpoint=%.1f°C", self._setpoint)

    def set_synthesis_mode(self):
        """Síntese química: temperatura ambiente controlada ~25°C."""
        self._setpoint = 25.0
        self._reset_pid()
        log.info("Modo SÍNTESE: setpoint=%.1f°C", self._setpoint)

    # ──────────────────────────────────────────
    # Ciclo de controle PID
    # ──────────────────────────────────────────

    def update(self, current_temp: float) -> dict:
        """
        Executa um ciclo PID e atua nos relés.
        Retorna dicionário com estado dos atuadores para o OLED.
        """
        now = time.monotonic()
        dt = now - self._last_time
        self._last_time = now

        if dt <= 0:
            return {"cooler": self._cooler_on, "heater": self._heater_on}

        error = self._setpoint - current_temp

        # Anti-windup: limita integral
        self._integral += error * dt
        self._integral = max(-20.0, min(20.0, self._integral))

        derivative = (error - self._prev_error) / dt
        self._prev_error = error

        output = self._kp * error + self._ki * self._integral + self._kd * derivative

        with self._lock:
            if output < -config.TEMP_HYSTERESIS:
                # Precisa resfriar
                self._activate_cooler()
                self._deactivate_heater()
            elif output > config.TEMP_HYSTERESIS:
                # Precisa aquecer
                self._deactivate_cooler()
                self._activate_heater()
            else:
                # Dentro da faixa — desliga ambos
                self._deactivate_cooler()
                self._deactivate_heater()

        log.debug(
            "PID: T=%.2f°C | SP=%.2f°C | err=%.3f | out=%.3f | cool=%s | heat=%s",
            current_temp, self._setpoint, error, output,
            self._cooler_on, self._heater_on
        )

        return {"cooler": self._cooler_on, "heater": self._heater_on}

    # ──────────────────────────────────────────
    # Atuação direta nos relés
    # ──────────────────────────────────────────

    def force_cooler(self, on: bool):
        """Força ligamento/desligamento do cooler independente do PID."""
        with self._lock:
            if on:
                self._activate_cooler()
            else:
                self._deactivate_cooler()

    def force_heater(self, on: bool):
        """Força ligamento/desligamento do heater independente do PID."""
        with self._lock:
            if on:
                self._activate_heater()
            else:
                self._deactivate_heater()

    def emergency_stop(self):
        """Desliga tudo imediatamente."""
        with self._lock:
            self._deactivate_cooler()
            self._deactivate_heater()
        log.warning("ThermalController: EMERGENCY STOP")

    def cleanup(self):
        self.emergency_stop()
        log.info("ThermalController: GPIO liberado")

    # ──────────────────────────────────────────
    # Internos
    # ──────────────────────────────────────────

    def _activate_cooler(self):
        if not self._cooler_on:
            GPIO.output(config.RELAY_COOLER_PIN, GPIO.HIGH)
            self._cooler_on = True
            log.info("COOLER: LIGADO")

    def _deactivate_cooler(self):
        if self._cooler_on:
            GPIO.output(config.RELAY_COOLER_PIN, GPIO.LOW)
            self._cooler_on = False
            log.info("COOLER: DESLIGADO")

    def _activate_heater(self):
        if not self._heater_on:
            GPIO.output(config.RELAY_HEATER_PIN, GPIO.HIGH)
            self._heater_on = True
            log.info("HEATER: LIGADO")

    def _deactivate_heater(self):
        if self._heater_on:
            GPIO.output(config.RELAY_HEATER_PIN, GPIO.LOW)
            self._heater_on = False
            log.info("HEATER: DESLIGADO")

    def _reset_pid(self):
        self._integral = 0.0
        self._prev_error = 0.0
        self._last_time = time.monotonic()

    @property
    def cooler_on(self) -> bool:
        return self._cooler_on

    @property
    def heater_on(self) -> bool:
        return self._heater_on

    @property
    def setpoint(self) -> float:
        return self._setpoint
