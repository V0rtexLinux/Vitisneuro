"""
G.E.S.M. v3.0 — Vitisneuro Phagochimeris
Script principal de orquestração. Roda no Raspberry Pi.

Uso:
  python main.py --mode synthesis   # Síntese de DNA a partir do FASTA
  python main.py --mode cultivation # Cultivo + monitoramento + purificação automática
  python main.py --mode full        # Síntese → Transformação → Cultivo → Purificação
  python main.py --mode calibrate   # Calibrar sensores (OD600 branco, pH)

Dependências (instalar no RPi):
  pip install RPi.GPIO luma.oled pillow adafruit-circuitpython-ads1x15 board busio
"""

import sys
import time
import signal
import logging
import argparse
from pathlib import Path

import config
from oled_display   import OLEDController
from sensors        import SensorArray
from pumps          import PumpController
from thermal        import ThermalController
from synthesis      import SynthesisEngine
from cultivation    import CultivationController, CultivationState

# ──────────────────────────────────────────────
# Logging
# ──────────────────────────────────────────────

Path(config.LOG_FILE_PATH).parent.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=getattr(logging, config.LOG_LEVEL, logging.INFO),
    format="%(asctime)s | %(name)-20s | %(levelname)-8s | %(message)s",
    handlers=[
        logging.FileHandler(config.LOG_FILE_PATH),
        logging.StreamHandler(sys.stdout),
    ],
)
log = logging.getLogger("gesm.main")


# ──────────────────────────────────────────────
# Orquestrador principal
# ──────────────────────────────────────────────

class GESM:
    """
    Classe raiz que inicializa todos os subsistemas e coordena os modos de operação.
    """

    def __init__(self):
        log.info("=" * 60)
        log.info("G.E.S.M. v3.0 — Inicializando subsistemas")
        log.info("=" * 60)

        self.oled     = OLEDController()
        self.sensors  = SensorArray()
        self.pumps    = PumpController()
        self.thermal  = ThermalController()

        self.synthesis    = SynthesisEngine(self.pumps, self.thermal, self.oled)
        self.cultivation  = CultivationController(self.sensors, self.pumps, self.thermal, self.oled)

        self._shutdown_requested = False

        # Captura SIGINT e SIGTERM para shutdown seguro
        signal.signal(signal.SIGINT,  self._handle_signal)
        signal.signal(signal.SIGTERM, self._handle_signal)

    def _handle_signal(self, signum, frame):
        log.warning("Sinal %s recebido — iniciando shutdown seguro", signum)
        self._shutdown_requested = True
        self.oled.show_error("SHUTDOWN SIGNAL")

    # ──────────────────────────────────────────
    # Boot
    # ──────────────────────────────────────────

    def boot(self):
        """Exibe tela de boot e verifica comunicação com sensores."""
        self.oled.start()
        self.oled.update(mode="BOOT", cycle=0)

        log.info("Verificando comunicação com ADS1115...")
        for i in range(20):
            if self._shutdown_requested:
                return False
            self.oled.update(cycle=i * 6)
            time.sleep(0.1)

        # Leitura inicial para verificar que os sensores respondem
        try:
            initial = self.sensors.read_all()
            log.info(
                "Sensores OK — pH=%.2f | O2=%.1f mg/L | T=%.1f°C | OD=%.3f",
                initial["ph"], initial["o2"], initial["temp"], initial["od600"]
            )
        except Exception as e:
            log.error("ERRO nos sensores: %s", e)
            self.oled.show_error(f"SENSOR_FAIL: {e}")
            time.sleep(5)
            return False

        log.info("Boot concluído. Sistema pronto.")
        return True

    # ──────────────────────────────────────────
    # Modo: CALIBRATE
    # ──────────────────────────────────────────

    def run_calibrate(self):
        """
        Calibra o sensor OD600 com o branco (meio puro sem células).
        Aguarda confirmação via STDIN para dar tempo ao operador de preparar o tanque.
        """
        log.info("MODO CALIBRAÇÃO")
        self.oled.update(mode="CULTIVATION")
        print("\n[CALIBRAÇÃO OD600]")
        print("Certifique-se de que o Tanque Verde contém SOMENTE meio de cultivo puro")
        print("(sem células, sem reagentes extras).")
        input("Pressione ENTER quando o tanque estiver preparado...\n")

        self.sensors.calibrate_od600_blank()
        log.info("OD600 calibrado com sucesso.")

        print("\n[CALIBRAÇÃO pH]")
        print("Mergulhe o eletrodo no buffer pH 7.00")
        input("Pressione ENTER quando estável...\n")
        v7 = self.sensors._ch_ph.voltage
        self.sensors._ph_cal_v1 = v7
        self.sensors._ph_cal_p1 = 7.00
        log.info("Ponto 1 pH calibrado: V=%.4f → pH 7.00", v7)

        print("Mergulhe o eletrodo no buffer pH 4.00")
        input("Pressione ENTER quando estável...\n")
        v4 = self.sensors._ch_ph.voltage
        self.sensors._ph_cal_v2 = v4
        self.sensors._ph_cal_p2 = 4.00
        log.info("Ponto 2 pH calibrado: V=%.4f → pH 4.00", v4)

        print("\nCalibração concluída.")
        log.info("Calibração completa.")

    # ──────────────────────────────────────────
    # Modo: SYNTHESIS
    # ──────────────────────────────────────────

    def run_synthesis(self, fasta_path: str = None) -> bool:
        """Executa síntese de DNA completa a partir do arquivo FASTA."""
        log.info("MODO SÍNTESE — FASTA: %s", fasta_path or config.FASTA_FILE_PATH)

        success = self.synthesis.run(fasta_path)

        if success:
            log.info("Síntese concluída com sucesso.")
            self.oled.update(mode="CULTIVATION")
        else:
            log.error("Síntese falhou. Verifique os logs.")

        return success

    # ──────────────────────────────────────────
    # Modo: CULTIVATION
    # ──────────────────────────────────────────

    def run_cultivation(self) -> bool:
        """
        Inicia o cultivo bacteriano.
        Bloqueia até purificação concluída ou erro.
        """
        log.info("MODO CULTIVO")
        self.cultivation.start()

        try:
            while not self.cultivation.is_done and not self._shutdown_requested:
                # Atualiza o ciclo do OLED para animações
                current_cycle = self.oled.state.get("cycle", 0)
                self.oled.update(cycle=current_cycle + 1)
                time.sleep(1.0)
        except KeyboardInterrupt:
            log.warning("Cultivo interrompido pelo operador")
        finally:
            self.cultivation.stop()

        final_state = self.cultivation.state
        log.info("Cultivo encerrado. Estado final: %s", final_state.name)
        return final_state == CultivationState.DONE

    # ──────────────────────────────────────────
    # Modo: FULL (síntese + cultivo + purificação)
    # ──────────────────────────────────────────

    def run_full(self, fasta_path: str = None) -> bool:
        """
        Pipeline completo:
          1. Síntese de DNA (Fosforamiditas → sequência FASTA)
          2. Cultivo bacteriano com monitoramento em tempo real
          3. Purificação automática ao atingir OD600 = 1.2
        """
        log.info("MODO COMPLETO — Pipeline G.E.S.M. v3.0")

        # Fase 1: Síntese
        log.info("─── Fase 1: Síntese de DNA ───")
        ok = self.run_synthesis(fasta_path)
        if not ok or self._shutdown_requested:
            return False

        # Pausa de 10s para estabilização antes do cultivo
        log.info("Aguardando 10s para estabilização pós-síntese...")
        time.sleep(10.0)

        # Fase 2: Cultivo + Purificação (automático)
        log.info("─── Fase 2: Cultivo + Purificação ───")
        ok = self.run_cultivation()
        if not ok:
            return False

        log.info("─── Pipeline G.E.S.M. v3.0 concluído ───")
        log.info("Soro-Raiz pronto. Proceder à filtragem 0.22µm e envasamento.")
        self.oled.show_error("DONE: ENVASAR 0.22um")
        return True

    # ──────────────────────────────────────────
    # Shutdown seguro
    # ──────────────────────────────────────────

    def shutdown(self):
        """Para todos os subsistemas de forma ordenada."""
        log.info("Iniciando shutdown seguro...")

        try:
            self.synthesis.abort()
        except Exception:
            pass

        try:
            self.cultivation.stop()
        except Exception:
            pass

        try:
            self.pumps.stop_all()
            self.pumps.cleanup()
        except Exception:
            pass

        try:
            self.thermal.emergency_stop()
            self.thermal.cleanup()
        except Exception:
            pass

        try:
            self.oled.stop()
        except Exception:
            pass

        log.info("Shutdown concluído. GPIO liberado.")


# ──────────────────────────────────────────────
# Entry point
# ──────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="G.E.S.M. v3.0 — Vitisneuro Phagochimeris"
    )
    parser.add_argument(
        "--mode",
        choices=["synthesis", "cultivation", "full", "calibrate"],
        default="full",
        help="Modo de operação (default: full)",
    )
    parser.add_argument(
        "--fasta",
        type=str,
        default=None,
        help=f"Caminho para o arquivo FASTA (default: {config.FASTA_FILE_PATH})",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    gesm = GESM()

    try:
        booted = gesm.boot()
        if not booted:
            log.error("Falha no boot. Encerrando.")
            sys.exit(1)

        if args.mode == "calibrate":
            gesm.run_calibrate()

        elif args.mode == "synthesis":
            ok = gesm.run_synthesis(args.fasta)
            sys.exit(0 if ok else 1)

        elif args.mode == "cultivation":
            ok = gesm.run_cultivation()
            sys.exit(0 if ok else 1)

        elif args.mode == "full":
            ok = gesm.run_full(args.fasta)
            sys.exit(0 if ok else 1)

    finally:
        gesm.shutdown()


if __name__ == "__main__":
    main()
