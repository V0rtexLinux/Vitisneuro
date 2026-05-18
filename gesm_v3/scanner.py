"""
G.E.S.M. v3.0 — Scanner OD600 Real
Processamento de sinal do LDR com numpy/scipy:
filtro passa-baixa, detecção de baseline drift, cálculo de absorbância real.
"""

import time
import logging
from collections import deque
from typing import Optional

import numpy as np
from scipy.signal import butter, filtfilt, find_peaks
from scipy.stats import linregress
from tqdm import tqdm
from loguru import logger

import config

log = logging.getLogger("gesm.scanner")

# ──────────────────────────────────────────────
# Filtro Butterworth passa-baixa
# ──────────────────────────────────────────────

def butterworth_lowpass(data: np.ndarray, cutoff_hz: float = 0.1,
                        fs_hz: float = 1.0, order: int = 4) -> np.ndarray:
    """
    Filtro Butterworth passa-baixa para remover ruído eletrônico do LDR.
    cutoff_hz: frequência de corte (Hz)
    fs_hz:     frequência de amostragem do sensor (Hz)
    order:     ordem do filtro (mais alto = mais agressivo)
    """
    nyq = 0.5 * fs_hz
    norm_cutoff = cutoff_hz / nyq
    norm_cutoff = np.clip(norm_cutoff, 1e-6, 0.999)
    b, a = butter(order, norm_cutoff, btype="low", analog=False)
    if len(data) < max(len(a), len(b)) * 3:
        return data.copy()  # Janela muito pequena para filtrar
    return filtfilt(b, a, data)


# ──────────────────────────────────────────────
# Detector de baseline drift (ADS1115 térmico)
# ──────────────────────────────────────────────

def detect_baseline_drift(voltages: np.ndarray, threshold: float = 0.02) -> bool:
    """
    Detecta drift de baseline no LDR via regressão linear.
    Se a inclinação > threshold V/leitura, o sensor está drifting
    (causa comum: aquecimento do LED/laser ao longo do tempo).
    """
    if len(voltages) < 10:
        return False
    x = np.arange(len(voltages))
    slope, _, r_value, p_value, _ = linregress(x, voltages)
    drifting = abs(slope) > threshold and p_value < 0.05
    if drifting:
        log.warning(
            "Baseline drift detectado: slope=%.5f V/leitura, r²=%.3f",
            slope, r_value ** 2
        )
    return drifting


# ──────────────────────────────────────────────
# Classe principal do Scanner
# ──────────────────────────────────────────────

class OD600Scanner:
    """
    Scanner de densidade ótica (OD600) usando LDR + laser em vidro borossilicato.
    Mantém histórico de voltagens brutas e aplica processamento de sinal
    para calcular absorbância real com compensação de drift.

    Conectado ao canal ADC_CHANNEL_OD600 do ADS1115.
    """

    # Tamanho da janela de suavização (número de leituras)
    SMOOTHING_WINDOW = 30
    # Frequência de amostragem em Hz (1 leitura/s por padrão)
    SAMPLE_RATE_HZ   = 1.0
    # Máximo OD medível com esta geometria de cuvete
    OD_MAX           = 3.5

    def __init__(self, adc_channel, i0_volts: Optional[float] = None):
        """
        adc_channel: objeto AnalogIn do ADS1115
        i0_volts:    tensão de referência (branco). Se None, deve calibrar.
        """
        self._channel  = adc_channel
        self._i0_volts = i0_volts
        self._raw_history: deque  = deque(maxlen=500)
        self._od_history:  deque  = deque(maxlen=500)
        self._timestamps:  deque  = deque(maxlen=500)
        self._drift_correction    = 0.0   # Offset aditivo para compensar drift
        self._n_samples           = 0

        logger.info(f"OD600Scanner inicializado. I0={'%.4fV' % i0_volts if i0_volts else 'NÃO CALIBRADO'}")

    # ──────────────────────────────────────────
    # Calibração de branco
    # ──────────────────────────────────────────

    def calibrate_blank(self, n_readings: int = 50) -> float:
        """
        Calibra I0 (tensão de referência) com o tanque contendo APENAS meio puro.
        Faz n_readings leituras, aplica filtro e usa a mediana como I0.
        """
        logger.info(f"Calibrando branco OD600 ({n_readings} leituras)...")
        readings = []
        for _ in tqdm(range(n_readings), desc="Calibrando OD600", unit="leitura"):
            readings.append(self._channel.voltage)
            time.sleep(0.1)

        arr = np.array(readings, dtype=np.float64)
        # Mediana é mais robusta que média contra outliers
        i0 = float(np.median(arr))
        std = float(np.std(arr))
        self._i0_volts = i0
        self._drift_correction = 0.0
        logger.success(f"OD600 calibrado: I0={i0:.4f}V ± {std:.4f}V")
        return i0

    # ──────────────────────────────────────────
    # Leitura única com processamento de sinal
    # ──────────────────────────────────────────

    def read_raw_voltage(self) -> float:
        """Lê tensão bruta do ADS1115 (sem processamento)."""
        return self._channel.voltage

    def read_od600(self) -> float:
        """
        Lê OD600 com pipeline completo:
          1. Leitura bruta do ADS1115
          2. Armazena no histórico
          3. Aplica suavização Butterworth se há dados suficientes
          4. Calcula absorbância: OD = log10(I0 / I)
          5. Compensa drift de baseline se detectado
        """
        if self._i0_volts is None:
            raise RuntimeError("OD600Scanner não calibrado. Chame calibrate_blank() primeiro.")

        volts = self._channel.voltage
        now   = time.monotonic()

        self._raw_history.append(volts)
        self._timestamps.append(now)
        self._n_samples += 1

        # Suavização com janela suficiente de dados
        raw_arr = np.array(self._raw_history, dtype=np.float64)
        if len(raw_arr) >= self.SMOOTHING_WINDOW * 3:
            smoothed = butterworth_lowpass(
                raw_arr,
                cutoff_hz  = 0.05,
                fs_hz      = self.SAMPLE_RATE_HZ,
                order      = 4
            )
            volts_clean = float(smoothed[-1])
        else:
            # Janela insuficiente: média simples dos últimos N pontos
            volts_clean = float(np.mean(raw_arr[-self.SMOOTHING_WINDOW:]))

        # Detecção e compensação de drift (a cada 100 leituras)
        if self._n_samples % 100 == 0 and len(raw_arr) >= 100:
            self._compensate_drift(raw_arr[-100:])

        volts_corrected = volts_clean + self._drift_correction

        # Cálculo de absorbância (Beer-Lambert)
        i0 = self._i0_volts
        if volts_corrected <= 0.001:
            od = self.OD_MAX   # Saturado
        elif volts_corrected >= i0:
            od = 0.0           # Mais claro que o branco (sensor sem amostra)
        else:
            od = np.log10(i0 / volts_corrected)
            od = float(np.clip(od, 0.0, self.OD_MAX))

        self._od_history.append(od)
        log.debug("OD600=%.3f (V_bruto=%.4f, V_limpo=%.4f)", od, volts, volts_corrected)
        return round(od, 4)

    # ──────────────────────────────────────────
    # Compensação de drift
    # ──────────────────────────────────────────

    def _compensate_drift(self, recent_raw: np.ndarray):
        """
        Se drift detectado, calcula offset para compensar.
        Drift = variação lenta na tensão I0 devida a temperatura do LED/laser.
        """
        if detect_baseline_drift(recent_raw, threshold=0.005):
            x = np.arange(len(recent_raw))
            slope, intercept, *_ = linregress(x, recent_raw)
            # Corrige pela variação linear acumulada na janela
            correction = -slope * len(recent_raw)
            self._drift_correction += correction * 0.3  # suavizado
            log.info("Drift compensado: Δ=%.4f V", self._drift_correction)

    # ──────────────────────────────────────────
    # Análise da curva de crescimento
    # ──────────────────────────────────────────

    def growth_curve_analysis(self) -> dict:
        """
        Analisa a curva de crescimento armazenada no histórico.
        Retorna taxa de crescimento (µ), tempo de duplicação, fase atual.
        Usa regressão log-linear na fase exponencial (OD 0.1 – 0.8).
        """
        od_arr  = np.array(self._od_history, dtype=np.float64)
        t_arr   = np.array(self._timestamps, dtype=np.float64)

        if len(od_arr) < 10:
            return {"phase": "INSUFICIENTE", "mu": 0.0, "doubling_time_min": None}

        # Detecta fase exponencial: OD entre 0.1 e 0.8
        mask = (od_arr > 0.1) & (od_arr < 0.8)
        if mask.sum() < 5:
            phase = "LAG" if od_arr[-1] < 0.1 else "ESTACIONÁRIA"
            return {"phase": phase, "mu": 0.0, "doubling_time_min": None}

        od_exp = od_arr[mask]
        t_exp  = t_arr[mask] - t_arr[mask][0]  # Tempo relativo em segundos

        # Regressão linear em ln(OD) × tempo → inclinação = µ (taxa específica de crescimento)
        log_od = np.log(od_exp)
        slope, intercept, r_val, p_val, _ = linregress(t_exp / 60.0, log_od)  # µ em min⁻¹

        mu = max(0.0, float(slope))
        doubling_time = np.log(2) / mu if mu > 1e-6 else None

        return {
            "phase":               "EXPONENCIAL",
            "mu_per_min":          round(mu, 5),
            "doubling_time_min":   round(doubling_time, 2) if doubling_time else None,
            "r_squared":           round(r_val ** 2, 4),
            "od_current":          round(float(od_arr[-1]), 4),
            "n_points_exponential": int(mask.sum()),
        }

    def od_history_array(self) -> np.ndarray:
        """Retorna histórico completo de OD600 como array numpy."""
        return np.array(self._od_history, dtype=np.float64)

    def find_od_peaks(self) -> list:
        """
        Detecta picos no histórico de OD600 (útil para identificar oscilações
        do cultivo causadas por temperatura ou pH instável).
        """
        od_arr = self.od_history_array()
        if len(od_arr) < 20:
            return []
        peaks, props = find_peaks(od_arr, prominence=0.05, distance=10)
        return [{"index": int(i), "od": round(float(od_arr[i]), 4)} for i in peaks]
