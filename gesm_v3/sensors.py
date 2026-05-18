"""
G.E.S.M. v3.0 — Módulo de Sensores
Leitura do ADS1115 (pH, O2, Temperatura, OD600) e conversão para unidades físicas.
Dependências: adafruit-circuitpython-ads1x15, board, busio
  pip install adafruit-circuitpython-ads1x15
"""

import math
import time
import logging
from typing import Optional

import board
import busio
import adafruit_ads1x15.ads1115 as ADS
from adafruit_ads1x15.analog_in import AnalogIn

import config

log = logging.getLogger("gesm.sensors")


class SensorArray:
    """
    Encapsula todos os sensores analógicos via ADS1115.

    Canal 0 — Sonda de pH       (eletrodo 0-14 → tensão 0-3.3V)
    Canal 1 — Oxigênio Dissolvido (eletrodo galvânico → tensão 0-3.3V)
    Canal 2 — Termistor NTC     (divisor de tensão → temperatura °C)
    Canal 3 — LDR (OD600)       (resistência → tensão → absorbância)
    """

    def __init__(self):
        i2c = busio.I2C(board.SCL, board.SDA)
        self._ads = ADS.ADS1115(i2c, address=config.ADS1115_ADDRESS)
        self._ads.gain = 1   # ±4.096V full-scale

        self._ch_ph   = AnalogIn(self._ads, ADS.P0)
        self._ch_o2   = AnalogIn(self._ads, ADS.P1)
        self._ch_temp = AnalogIn(self._ads, ADS.P2)
        self._ch_ldr  = AnalogIn(self._ads, ADS.P3)

        # Calibração pH: dois pontos (tensão → pH)
        # Preencher com os valores reais do seu eletrodo após calibração
        self._ph_cal_v1 = 2.50   # Tensão no buffer pH 7.00
        self._ph_cal_v2 = 2.20   # Tensão no buffer pH 4.00
        self._ph_cal_p1 = 7.00
        self._ph_cal_p2 = 4.00

        # Calibração OD600: absorbância = k * ln(I0 / I)
        # I0 = tensão do LDR com cuvete vazia (meio puro)
        self._od_i0_volts: Optional[float] = None

        log.info("SensorArray inicializado. ADS1115 no endereço 0x%X", config.ADS1115_ADDRESS)

    # ──────────────────────────────────────────
    # pH
    # ──────────────────────────────────────────

    def read_ph(self) -> float:
        """
        Converte tensão do eletrodo em pH via interpolação linear de dois pontos.
        Retorna pH entre 0 e 14.
        """
        volts = self._ch_ph.voltage
        slope = (self._ph_cal_p2 - self._ph_cal_p1) / (self._ph_cal_v2 - self._ph_cal_v1)
        ph = self._ph_cal_p1 + slope * (volts - self._ph_cal_v1)
        ph = max(0.0, min(14.0, ph))
        log.debug("pH: %.2f (%.4fV)", ph, volts)
        return round(ph, 2)

    # ──────────────────────────────────────────
    # Oxigênio Dissolvido
    # ──────────────────────────────────────────

    def read_o2(self) -> float:
        """
        Eletrodo galvânico de Clark: tensão proporcional ao O2 dissolvido.
        Calibrado para 0V = 0 mg/L e 3.3V = 20 mg/L (saturação a 20°C).
        Retorna mg/L.
        """
        volts = self._ch_o2.voltage
        o2_mg_l = (volts / config.ADC_VCC) * 20.0
        o2_mg_l = max(0.0, o2_mg_l)
        log.debug("O2: %.2f mg/L (%.4fV)", o2_mg_l, volts)
        return round(o2_mg_l, 2)

    # ──────────────────────────────────────────
    # Temperatura (Termistor NTC)
    # ──────────────────────────────────────────

    def read_temperature(self) -> float:
        """
        Converte tensão do divisor resistivo (NTC + Rdiv) em °C.
        Usa equação de Steinhart-Hart simplificada (β-parameter model).
        """
        volts = self._ch_temp.voltage
        if volts <= 0.001 or volts >= config.ADC_VCC - 0.001:
            log.warning("Tensão do termistor fora de faixa: %.4fV", volts)
            return 25.0  # fallback seguro

        # Resistência do NTC a partir do divisor de tensão
        r_ntc = config.NTC_RDIV_OHM * volts / (config.ADC_VCC - volts)

        # Equação β: 1/T = 1/T25 + (1/B)*ln(R/R25)
        t25_kelvin = 298.15  # 25°C em Kelvin
        try:
            inv_t = (1.0 / t25_kelvin) + (1.0 / config.NTC_B_COEFFICIENT) * math.log(r_ntc / config.NTC_R25_OHM)
            temp_c = (1.0 / inv_t) - 273.15
        except (ValueError, ZeroDivisionError):
            temp_c = 25.0

        temp_c = max(-10.0, min(100.0, temp_c))
        log.debug("Temperatura: %.2f°C (R_NTC=%.0fΩ, %.4fV)", temp_c, r_ntc, volts)
        return round(temp_c, 2)

    # ──────────────────────────────────────────
    # OD600 — Densidade Ótica
    # ──────────────────────────────────────────

    def calibrate_od600_blank(self):
        """
        Deve ser chamado com o tanque contendo APENAS meio de cultivo puro
        (sem células). Registra I0 para cálculo da absorbância real.
        """
        # Média de 10 leituras para estabilizar
        readings = []
        for _ in range(10):
            readings.append(self._ch_ldr.voltage)
            time.sleep(0.05)
        self._od_i0_volts = sum(readings) / len(readings)
        log.info("OD600 calibrado. I0 = %.4fV", self._od_i0_volts)

    def read_od600(self) -> float:
        """
        OD600 = log10(I0 / I) onde:
          I0 = tensão do LDR no branco (meio puro)
          I  = tensão atual do LDR
        Se não calibrado, usa I0 default = 3.0V (tensão máxima típica do LDR no claro).
        """
        if self._od_i0_volts is None:
            log.warning("OD600 não calibrado — usando I0 default=3.0V")
            i0 = 3.0
        else:
            i0 = self._od_i0_volts

        volts = self._ch_ldr.voltage

        # Evitar log de zero ou negativo
        if volts <= 0.001:
            return 4.0   # saturação (cultura muito densa)
        if volts >= i0:
            return 0.0   # mais claro que o branco — erro ou cuvete vazia

        od = math.log10(i0 / volts)
        od = max(0.0, min(4.0, od))
        log.debug("OD600: %.3f (I=%.4fV, I0=%.4fV)", od, volts, i0)
        return round(od, 3)

    # ──────────────────────────────────────────
    # Leitura completa
    # ──────────────────────────────────────────

    def read_all(self) -> dict:
        """Retorna dicionário com todas as leituras do ciclo atual."""
        return {
            "ph":   self.read_ph(),
            "o2":   self.read_o2(),
            "temp": self.read_temperature(),
            "od600": self.read_od600(),
        }
