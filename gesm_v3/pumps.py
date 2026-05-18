"""
G.E.S.M. v3.0 — Módulo de Controle de Bombas Peristálticas
Controla os drivers L298N via GPIO com suporte a PWM para controle de fluxo.
Dependências: RPi.GPIO
  pip install RPi.GPIO
"""

import time
import logging
import threading
from typing import Optional

import RPi.GPIO as GPIO

import config

log = logging.getLogger("gesm.pumps")


class PumpController:
    """
    Controla até N bombas peristálticas de micro-fluxo via drivers L298N.
    Cada bomba possui: IN1, IN2 (direção) e ENA (PWM de velocidade).
    """

    PWM_FREQUENCY = 1000  # Hz — frequência PWM para o pino ENA
    DEFAULT_DUTY  = 80    # % — duty cycle padrão (velocidade de fluxo)

    def __init__(self):
        GPIO.setmode(GPIO.BCM)
        GPIO.setwarnings(False)

        self._pwm: dict = {}         # nome → objeto PWM
        self._lock = threading.Lock()
        self._active: set = set()    # bombas atualmente ligadas

        for name, pins in config.PUMP_PINS.items():
            GPIO.setup(pins["IN1"], GPIO.OUT, initial=GPIO.LOW)
            GPIO.setup(pins["IN2"], GPIO.OUT, initial=GPIO.LOW)
            GPIO.setup(pins["ENA"], GPIO.OUT, initial=GPIO.LOW)
            pwm = GPIO.PWM(pins["ENA"], self.PWM_FREQUENCY)
            pwm.start(0)
            self._pwm[name] = pwm

        log.info("PumpController inicializado. Bombas: %s", list(config.PUMP_PINS.keys()))

    # ──────────────────────────────────────────
    # Controle individual
    # ──────────────────────────────────────────

    def activate(self, name: str, duty: int = DEFAULT_DUTY, direction: str = "FORWARD"):
        """
        Liga a bomba imediatamente.
        direction: "FORWARD" | "REVERSE"
        """
        if name not in config.PUMP_PINS:
            raise ValueError(f"Bomba desconhecida: {name}")
        pins = config.PUMP_PINS[name]
        with self._lock:
            if direction == "FORWARD":
                GPIO.output(pins["IN1"], GPIO.HIGH)
                GPIO.output(pins["IN2"], GPIO.LOW)
            else:
                GPIO.output(pins["IN1"], GPIO.LOW)
                GPIO.output(pins["IN2"], GPIO.HIGH)
            self._pwm[name].ChangeDutyCycle(duty)
            self._active.add(name)
        log.debug("Bomba %s LIGADA (duty=%d%%, dir=%s)", name, duty, direction)

    def deactivate(self, name: str):
        """Desliga a bomba imediatamente."""
        if name not in config.PUMP_PINS:
            raise ValueError(f"Bomba desconhecida: {name}")
        pins = config.PUMP_PINS[name]
        with self._lock:
            self._pwm[name].ChangeDutyCycle(0)
            GPIO.output(pins["IN1"], GPIO.LOW)
            GPIO.output(pins["IN2"], GPIO.LOW)
            self._active.discard(name)
        log.debug("Bomba %s DESLIGADA", name)

    def pulse(self, name: str, duration: Optional[float] = None, duty: int = DEFAULT_DUTY):
        """
        Liga a bomba por 'duration' segundos e desliga.
        Se duration=None, usa PUMP_PULSE_DURATION[name] do config.
        Operação síncrona — bloqueia a thread até terminar.
        """
        if duration is None:
            duration = config.PUMP_PULSE_DURATION.get(name, 0.10)
        self.activate(name, duty=duty)
        time.sleep(duration)
        self.deactivate(name)
        log.info("Bomba %s: pulso de %.3fs", name, duration)

    def pulse_async(self, name: str, duration: Optional[float] = None, duty: int = DEFAULT_DUTY):
        """Pulso em thread separada — não bloqueia."""
        t = threading.Thread(target=self.pulse, args=(name, duration, duty), daemon=True)
        t.start()
        return t

    def stop_all(self):
        """Para todas as bombas imediatamente. Usar em emergências."""
        with self._lock:
            for name in config.PUMP_PINS:
                pins = config.PUMP_PINS[name]
                self._pwm[name].ChangeDutyCycle(0)
                GPIO.output(pins["IN1"], GPIO.LOW)
                GPIO.output(pins["IN2"], GPIO.LOW)
            self._active.clear()
        log.warning("STOP_ALL — todas as bombas desligadas")

    def cleanup(self):
        """Para tudo e libera GPIO."""
        self.stop_all()
        for pwm in self._pwm.values():
            pwm.stop()
        GPIO.cleanup()
        log.info("PumpController: GPIO liberado")

    # ──────────────────────────────────────────
    # Sequência de síntese — ciclo por nucleotídeo
    # ──────────────────────────────────────────

    def run_synthesis_cycle(self, nucleotide: str, oled=None) -> None:
        """
        Executa o ciclo completo de acoplamento para um nucleotídeo:
          1. TCA   — Desprotegimento (remoção do grupo DMT)
          2. Nuc   — Acoplamento (Fosforamidita específica)
          3. CAP   — Cap (bloqueia sítios que não reagiram)
          4. IOD   — Oxidação (estabiliza a ligação fosfodiéster)

        oled: instância OLEDController para atualizar display em tempo real.
        """
        nuc = nucleotide.upper()
        if nuc not in ("A", "T", "C", "G"):
            raise ValueError(f"Nucleotídeo inválido: {nucleotide}")

        steps = [
            ("TCA", "DESBLOQUEAR"),
            (nuc,   "ACOPLAR"),
            ("CAP", "CAPEAR"),
            ("IOD", "OXIDAR"),
        ]

        for pump_name, step_label in steps:
            if oled:
                oled.update(synthesis_nuc=nuc, synthesis_step=step_label)
            log.info("Síntese | Nuc=%s | Etapa=%s | Bomba=%s", nuc, step_label, pump_name)
            self.pulse(pump_name)
            time.sleep(config.SYNTHESIS_STEP_DELAY)

    def inject_base_correction(self):
        """Injeta solução base para correção de pH."""
        log.info("Correção de pH: injetando solução base")
        self.pulse("BASE", duration=config.PH_CORRECTION_DOSE)

    def inject_lysozyme(self):
        """Injeta lisozima para lise celular na fase de extração."""
        log.info("Lise celular: injetando lisozima")
        self.pulse("LIS", duration=config.PUMP_PULSE_DURATION["LIS"])
