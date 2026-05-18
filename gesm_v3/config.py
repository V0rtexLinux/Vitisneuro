"""
G.E.S.M. v3.0 — Vitisneuro Phagochimeris
Configuração central de pinos GPIO, constantes e parâmetros do sistema.
"""

# ─────────────────────────────────────────────
# GPIO — Bombas Peristálticas (via L298N)
# Cada bomba tem IN1, IN2 e ENA (PWM)
# ─────────────────────────────────────────────
PUMP_PINS = {
    "A":   {"IN1": 5,  "IN2": 6,  "ENA": 12},  # Fosforamidita A (Adenina)
    "T":   {"IN1": 13, "IN2": 19, "ENA": 18},  # Fosforamidita T (Timina)
    "C":   {"IN1": 26, "IN2": 16, "ENA": 23},  # Fosforamidita C (Citosina)
    "G":   {"IN1": 20, "IN2": 21, "ENA": 24},  # Fosforamidita G (Guanina)
    "TCA": {"IN1": 17, "IN2": 27, "ENA": 25},  # Ácido Tricloroacético (desblock)
    "IOD": {"IN1": 22, "IN2": 10, "ENA": 8},   # Iodo (oxidação)
    "CAP": {"IN1": 9,  "IN2": 11, "ENA": 7},   # Cap A/B (terminação)
    "BASE":{"IN1": 0,  "IN2": 1,  "ENA": 4},   # Solução base (correção pH)
    "LIS": {"IN1": 14, "IN2": 15, "ENA": 3},   # Lisozima (lise celular)
}

# Duração de pulso por etapa em segundos (ajuste fino por volume real)
PUMP_PULSE_DURATION = {
    "A":    0.08,   # ~2 µL por pulso
    "T":    0.08,
    "C":    0.08,
    "G":    0.08,
    "TCA":  0.15,   # ~5 µL — lavagem
    "IOD":  0.10,   # ~3 µL
    "CAP":  0.12,
    "BASE": 0.20,   # correção pH — volume maior
    "LIS":  0.30,   # lise celular
}

# ─────────────────────────────────────────────
# GPIO — Relés e Atuadores
# ─────────────────────────────────────────────
RELAY_COOLER_PIN    = 2     # Relé 1: bomba d'água + radiador (water cooling)
RELAY_HEATER_PIN    = 3     # Relé 2: resistência de aquecimento (Peltier/fio)
LASER_POWER_PIN     = 40    # Controle do laser do scanner OD600
LDR_INTERRUPT_PIN   = 37    # Sinal do LDR (interrupção GPIO)

# ─────────────────────────────────────────────
# I2C — OLED 2.42" (SSD1309 / SSD1306 compatible)
# ─────────────────────────────────────────────
OLED_I2C_ADDRESS    = 0x3C
OLED_WIDTH          = 128
OLED_HEIGHT         = 64
OLED_REFRESH_HZ     = 4     # Frames por segundo na tela

# ─────────────────────────────────────────────
# I2C — ADS1115 (ADC 16-bit, 4 canais)
# ─────────────────────────────────────────────
ADS1115_ADDRESS     = 0x48
ADC_CHANNEL_PH      = 0     # Canal 0: Sonda de pH
ADC_CHANNEL_O2      = 1     # Canal 1: Eletrodo de oxigênio dissolvido
ADC_CHANNEL_TEMP    = 2     # Canal 2: Termistor NTC (biorreator)
ADC_CHANNEL_OD600   = 3     # Canal 3: LDR do scanner OD600

# ─────────────────────────────────────────────
# Parâmetros do Biorreator (Tanque Verde)
# ─────────────────────────────────────────────
TEMP_CULTIVATION_MIN    = 30.0   # °C — mínimo aceitável
TEMP_CULTIVATION_MAX    = 37.0   # °C — máximo aceitável
TEMP_PURIFICATION       = 4.0    # °C — gatilho de purificação criogênica
TEMP_HYSTERESIS         = 0.5    # °C — margem de controle PID

PH_TARGET               = 7.2    # pH ideal para crescimento bacteriano
PH_TOLERANCE            = 0.15   # Faixa aceitável ± 0.15
PH_CORRECTION_DOSE      = 0.20   # Segundos de bomba BASE por correção

O2_MINIMUM_MG_L         = 4.0    # mg/L — abaixo disso: alerta hipóxia

OD600_TRIGGER_VALUE     = 1.2    # Densidade ótica para iniciar purificação
OD600_CHECK_INTERVAL    = 60     # Segundos entre leituras do scanner

# ─────────────────────────────────────────────
# Parâmetros de Síntese de DNA
# ─────────────────────────────────────────────
SYNTHESIS_CYCLE_STEPS = ["TCA", "BASE", "IOD", "CAP"]
# Ordem padrão por nucleotídeo: Desbloqueio → Acoplamento → Oxidação → Cap
SYNTHESIS_STEP_DELAY    = 0.5    # Segundos entre etapas

# Limiar de conteúdo GC mínimo aceitável (%)
GC_CONTENT_MIN_PERCENT  = 40.0

# Arquivo FASTA de entrada (caminho no RPi)
FASTA_FILE_PATH         = "/home/pi/gesm/sequence.fasta"

# ─────────────────────────────────────────────
# Calibração do Termistor NTC (Steinhart-Hart)
# B = 3950, R25 = 10kΩ, Rdiv = 10kΩ
# ─────────────────────────────────────────────
NTC_B_COEFFICIENT       = 3950
NTC_R25_OHM             = 10000
NTC_RDIV_OHM            = 10000
ADC_VCC                 = 3.3    # Tensão de referência do ADS1115

# ─────────────────────────────────────────────
# Log
# ─────────────────────────────────────────────
LOG_FILE_PATH           = "/home/pi/gesm/logs/gesm_v3.log"
LOG_LEVEL               = "INFO"
