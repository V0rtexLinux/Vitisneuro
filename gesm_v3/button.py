"""
G.E.S.M. v3.0 — Módulo de Botão Físico GPIO
Gerencia o botão START (e outros botões de controle) com:
  - Debounce em software (50ms)
  - Callback assíncrono via threading
  - Estados: IDLE | WAITING_START | RUNNING | ABORTED
Dependências: RPi.GPIO
"""

import time
import threading
import logging
from typing import Callable, Optional
from enum import Enum, auto

import RPi.GPIO as GPIO
from loguru import logger

log = logging.getLogger("gesm.button")

# ──────────────────────────────────────────────
# Pinos (BCM) — ajuste conforme sua fiação
# ──────────────────────────────────────────────
PIN_BUTTON_START  = 34   # Botão START (pull-up interno)
PIN_BUTTON_ABORT  = 35   # Botão ABORT/PARAR
PIN_LED_READY     = 36   # LED verde — sistema pronto / DNA validado
PIN_LED_RUNNING   = 38   # LED azul  — síntese/cultivo em curso
PIN_LED_ERROR     = 40   # LED vermelho — erro / alerta

DEBOUNCE_MS  = 50     # ms — filtro de bounce mecânico
HOLD_TIME_MS = 800    # ms — segurar botão START para confirmar inicio


class ButtonState(Enum):
    IDLE           = auto()   # Aguardando DNA ser carregado/validado
    WAITING_START  = auto()   # DNA validado — exibe START, aguarda clique
    RUNNING        = auto()   # Pipeline em execução
    ABORTED        = auto()   # Abortado pelo operador


class ButtonController:
    """
    Controla os botões físicos e LEDs indicadores.
    Usa interrupção GPIO (edge detection) com debounce para o botão START.
    O clique confirma o início do pipeline após validação do DNA.
    """

    def __init__(self):
        # GPIO já configurado em BCM pelo PumpController
        GPIO.setup(PIN_BUTTON_START, GPIO.IN,  pull_up_down=GPIO.PUD_UP)
        GPIO.setup(PIN_BUTTON_ABORT, GPIO.IN,  pull_up_down=GPIO.PUD_UP)
        GPIO.setup(PIN_LED_READY,    GPIO.OUT, initial=GPIO.LOW)
        GPIO.setup(PIN_LED_RUNNING,  GPIO.OUT, initial=GPIO.LOW)
        GPIO.setup(PIN_LED_ERROR,    GPIO.OUT, initial=GPIO.LOW)

        self._state               = ButtonState.IDLE
        self._lock                = threading.Lock()
        self._start_event         = threading.Event()
        self._abort_event         = threading.Event()
        self._on_start_callback:  Optional[Callable] = None
        self._on_abort_callback:  Optional[Callable] = None
        self._last_press_time     = 0.0
        self._blink_thread:       Optional[threading.Thread] = None
        self._blink_stop          = threading.Event()

        # Registra interrupções
        GPIO.add_event_detect(
            PIN_BUTTON_START, GPIO.FALLING,
            callback=self._isr_start,
            bouncetime=DEBOUNCE_MS,
        )
        GPIO.add_event_detect(
            PIN_BUTTON_ABORT, GPIO.FALLING,
            callback=self._isr_abort,
            bouncetime=DEBOUNCE_MS,
        )
        logger.info("ButtonController inicializado. START=GPIO%d | ABORT=GPIO%d",
                    PIN_BUTTON_START, PIN_BUTTON_ABORT)

    # ──────────────────────────────────────────
    # Callbacks de interrupção (ISR)
    # ──────────────────────────────────────────

    def _isr_start(self, channel: int):
        """Interrupção do botão START — executa em thread do GPIO."""
        now = time.monotonic()
        # Debounce adicional em software
        if (now - self._last_press_time) < DEBOUNCE_MS / 1000.0:
            return
        self._last_press_time = now

        with self._lock:
            state = self._state

        if state == ButtonState.WAITING_START:
            # Verifica que o botão é mantido pressionado por HOLD_TIME_MS
            t_press = time.monotonic()
            while GPIO.input(PIN_BUTTON_START) == GPIO.LOW:
                if (time.monotonic() - t_press) * 1000 >= HOLD_TIME_MS:
                    logger.info("START confirmado (botão segurado %dms)", HOLD_TIME_MS)
                    self._start_event.set()
                    if self._on_start_callback:
                        threading.Thread(
                            target=self._on_start_callback,
                            daemon=True,
                            name="gesm-start-callback",
                        ).start()
                    break
                time.sleep(0.01)
        else:
            logger.debug("Botão START pressionado em estado %s — ignorado", state.name)

    def _isr_abort(self, channel: int):
        """Interrupção do botão ABORT."""
        now = time.monotonic()
        if (now - self._last_press_time) < DEBOUNCE_MS / 1000.0:
            return
        self._last_press_time = now

        with self._lock:
            state = self._state

        if state == ButtonState.RUNNING:
            logger.warning("ABORT pressionado — sinalizando parada")
            self._abort_event.set()
            with self._lock:
                self._state = ButtonState.ABORTED
            if self._on_abort_callback:
                threading.Thread(
                    target=self._on_abort_callback,
                    daemon=True,
                    name="gesm-abort-callback",
                ).start()

    # ──────────────────────────────────────────
    # API pública
    # ──────────────────────────────────────────

    def register_callbacks(self,
                           on_start: Optional[Callable] = None,
                           on_abort: Optional[Callable] = None):
        """Registra funções a chamar no START e no ABORT."""
        self._on_start_callback = on_start
        self._on_abort_callback = on_abort

    def set_state(self, state: ButtonState):
        with self._lock:
            self._state = state
        self._update_leds(state)
        logger.info("ButtonController: estado → %s", state.name)

    def wait_for_start(self, timeout: Optional[float] = None) -> bool:
        """
        Bloqueia até o botão START ser pressionado (ou timeout expirar).
        Retorna True se START foi pressionado, False se timeout.
        """
        self._start_event.clear()
        triggered = self._start_event.wait(timeout=timeout)
        if triggered:
            with self._lock:
                self._state = ButtonState.RUNNING
            self._update_leds(ButtonState.RUNNING)
        return triggered

    def wait_for_abort(self, timeout: Optional[float] = None) -> bool:
        """Retorna True se ABORT foi sinalizado."""
        return self._abort_event.wait(timeout=timeout)

    def reset(self):
        """Reseta eventos para novo ciclo."""
        self._start_event.clear()
        self._abort_event.clear()
        self.set_state(ButtonState.IDLE)

    @property
    def state(self) -> ButtonState:
        with self._lock:
            return self._state

    @property
    def abort_requested(self) -> bool:
        return self._abort_event.is_set()

    # ──────────────────────────────────────────
    # Controle de LEDs indicadores
    # ──────────────────────────────────────────

    def _update_leds(self, state: ButtonState):
        """Atualiza LEDs conforme o estado atual."""
        self._stop_blink()
        GPIO.output(PIN_LED_READY,   GPIO.LOW)
        GPIO.output(PIN_LED_RUNNING, GPIO.LOW)
        GPIO.output(PIN_LED_ERROR,   GPIO.LOW)

        if state == ButtonState.WAITING_START:
            # LED verde piscando: "pronto, aguardando START"
            self._start_blink(PIN_LED_READY, interval=0.5)
        elif state == ButtonState.RUNNING:
            # LED azul aceso fixo
            GPIO.output(PIN_LED_RUNNING, GPIO.HIGH)
        elif state == ButtonState.ABORTED:
            # LED vermelho piscando rápido
            self._start_blink(PIN_LED_ERROR, interval=0.2)
        # IDLE: todos apagados

    def _start_blink(self, pin: int, interval: float):
        self._blink_stop.clear()
        self._blink_thread = threading.Thread(
            target=self._blink_loop,
            args=(pin, interval),
            daemon=True,
        )
        self._blink_thread.start()

    def _stop_blink(self):
        self._blink_stop.set()
        if self._blink_thread and self._blink_thread.is_alive():
            self._blink_thread.join(timeout=1.0)

    def _blink_loop(self, pin: int, interval: float):
        state = GPIO.LOW
        while not self._blink_stop.is_set():
            state = GPIO.HIGH if state == GPIO.LOW else GPIO.LOW
            GPIO.output(pin, state)
            time.sleep(interval)
        GPIO.output(pin, GPIO.LOW)

    def cleanup(self):
        self._stop_blink()
        GPIO.output(PIN_LED_READY,   GPIO.LOW)
        GPIO.output(PIN_LED_RUNNING, GPIO.LOW)
        GPIO.output(PIN_LED_ERROR,   GPIO.LOW)
        GPIO.remove_event_detect(PIN_BUTTON_START)
        GPIO.remove_event_detect(PIN_BUTTON_ABORT)
        logger.info("ButtonController: GPIO liberado")
