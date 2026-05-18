"""
G.E.S.M. v3.0 — Vitisneuro Phagochimeris
Orquestrador principal com integração completa:
Biopython + TensorFlow + AlphaFold3 + tqdm + Pandas + Matplotlib

Uso:
  python main.py --mode synthesis    # Síntese a partir do FASTA
  python main.py --mode cultivation  # Cultivo + monitoramento + purificação automática
  python main.py --mode full         # Pipeline completo
  python main.py --mode calibrate    # Calibrar sensores
  python main.py --mode analyze      # Apenas análise bioinformática (sem hardware)
  python main.py --mode alphafold    # Predição de estrutura 3D da proteína codificada
"""

import sys
import time
import signal
import logging
import argparse
from datetime import datetime
from pathlib import Path

import numpy as np
from loguru import logger
from rich.console import Console
from rich.table import Table
from rich.panel import Panel
from rich.progress import Progress, SpinnerColumn, TextColumn
from tqdm import tqdm

import config
from oled_display      import OLEDController
from sensors           import SensorArray
from pumps             import PumpController
from thermal           import ThermalController
from synthesis         import SynthesisEngine
from cultivation       import CultivationController, CultivationState
from bioinformatics    import load_fasta, SequenceAnalyzer, find_orfs
from ml_engine         import SynthesisQualityModel, CultivationAnomalyDetector
from alphafold_client  import StructurePredictor, dna_to_protein
from scanner           import OD600Scanner
from data_logger       import DataLogger

# ──────────────────────────────────────────────
# Configuração de logging (loguru + arquivo)
# ──────────────────────────────────────────────

LOG_FILE = Path(config.LOG_FILE_PATH)
LOG_FILE.parent.mkdir(parents=True, exist_ok=True)

logger.remove()
logger.add(sys.stdout, colorize=True, level="INFO",
           format="<green>{time:HH:mm:ss}</green> | <level>{level:<8}</level> | <cyan>{name}</cyan> | {message}")
logger.add(str(LOG_FILE), rotation="50 MB", retention="30 days",
           compression="gz", level="DEBUG",
           format="{time:YYYY-MM-DD HH:mm:ss.SSS} | {level:<8} | {name} | {message}")

console = Console()


# ──────────────────────────────────────────────
# Orquestrador G.E.S.M.
# ──────────────────────────────────────────────

class GESM:
    """
    Classe raiz que inicializa todos os subsistemas e coordena os modos de operação.
    Integra hardware GPIO, bioinformática, ML e AlphaFold3 em pipeline unificado.
    """

    def __init__(self):
        session_id = datetime.now().strftime("%Y%m%d_%H%M%S")
        logger.info("=" * 70)
        logger.info(f"G.E.S.M. v3.0 — Vitisneuro Phagochimeris | Sessão {session_id}")
        logger.info("=" * 70)

        # ── DataLogger (sempre primeiro — registra tudo) ──
        self.data_logger = DataLogger(session_id=session_id)

        # ── Hardware ──
        self.oled    = OLEDController()
        self.sensors = SensorArray()
        self.pumps   = PumpController()
        self.thermal = ThermalController()

        # ── Scanner OD600 avançado ──
        self.od_scanner = OD600Scanner(
            adc_channel=self.sensors._ch_ldr,
            i0_volts=None   # Calibrar antes do cultivo
        )

        # ── Machine Learning ──
        logger.info("Carregando modelos de ML...")
        self.ml_synthesis  = SynthesisQualityModel()
        self.ml_anomaly    = CultivationAnomalyDetector()

        # ── Motores de alto nível ──
        self.synthesis_engine = SynthesisEngine(
            pumps=self.pumps,
            thermal=self.thermal,
            oled=self.oled,
            data_logger=self.data_logger,
            ml_model=self.ml_synthesis,
        )
        self.cultivation = CultivationController(
            sensors=self.sensors,
            pumps=self.pumps,
            thermal=self.thermal,
            oled=self.oled,
        )

        # ── AlphaFold3 (predição de estrutura) ──
        self.structure_predictor = StructurePredictor()

        # ── Buffer de sensores para anomaly detection ──
        self._sensor_window = np.zeros((30, 4), dtype=np.float32)  # (30 leituras, 4 sensores)
        self._sensor_window_idx = 0

        self._shutdown_requested = False
        signal.signal(signal.SIGINT,  self._handle_signal)
        signal.signal(signal.SIGTERM, self._handle_signal)

        logger.success("Todos os subsistemas inicializados.")

    def _handle_signal(self, signum, frame):
        logger.warning(f"Sinal {signum} recebido — iniciando shutdown seguro")
        self._shutdown_requested = True
        self.oled.show_error("SHUTDOWN SIGNAL")

    # ──────────────────────────────────────────
    # Boot e diagnóstico
    # ──────────────────────────────────────────

    def boot(self) -> bool:
        self.oled.start()
        self.oled.update(mode="BOOT", cycle=0)

        console.print(Panel.fit(
            "[bold cyan]G.E.S.M. v3.0[/bold cyan] — [green]Vitisneuro Phagochimeris[/green]\n"
            "[dim]Verificando subsistemas...[/dim]",
            border_style="cyan"
        ))

        with Progress(SpinnerColumn(), TextColumn("[progress.description]{task.description}")) as prog:
            task = prog.add_task("Verificando sensores ADS1115...", total=None)
            try:
                initial = self.sensors.read_all()
                prog.update(task, description=f"[green]✓ Sensores OK[/green] — pH={initial['ph']} | T={initial['temp']}°C")
            except Exception as e:
                logger.error(f"FALHA nos sensores: {e}")
                self.oled.show_error(f"SENSOR_FAIL: {e}")
                return False

        table = Table(title="Estado Inicial dos Sensores", border_style="cyan")
        table.add_column("Sensor",  style="cyan")
        table.add_column("Valor",   style="green")
        table.add_column("Status",  style="bold")
        table.add_row("pH",       str(initial["ph"]),   "✓ OK" if 5 < initial["ph"] < 9 else "⚠ FORA DA FAIXA")
        table.add_row("O2",       f"{initial['o2']} mg/L", "✓ OK" if initial["o2"] > 2 else "⚠ BAIXO")
        table.add_row("Temp",     f"{initial['temp']}°C",  "✓ OK" if 10 < initial["temp"] < 45 else "⚠ ANORMAL")
        table.add_row("OD600",    str(initial["od600"]),   "✓ OK")
        console.print(table)

        for i in range(30):
            self.oled.update(cycle=i * 4)
            time.sleep(0.05)

        logger.success("Boot concluído.")
        return True

    # ──────────────────────────────────────────
    # Modo: ANALYZE (Biopython puro, sem hardware)
    # ──────────────────────────────────────────

    def run_analyze(self, fasta_path: str = None) -> dict:
        """
        Análise bioinformática completa sem acionar hardware.
        Útil para validar a sequência antes de iniciar a síntese.
        """
        if fasta_path is None:
            fasta_path = config.FASTA_FILE_PATH

        logger.info(f"MODO ANÁLISE — {fasta_path}")

        records = load_fasta(fasta_path)
        full_seq = "".join(str(r.seq).upper() for r in records)

        results = {}
        for rec in tqdm(records, desc="Analisando sequências", unit="seq"):
            analyzer = SequenceAnalyzer(rec)
            report   = analyzer.full_report()
            results[rec.id] = report

            # Exibe tabela para cada sequência
            t = Table(title=f"Análise: {rec.id}", border_style="green")
            t.add_column("Parâmetro", style="cyan")
            t.add_column("Valor",     style="white")
            t.add_row("Comprimento",      f"{report['length_bp']:,} bp")
            t.add_row("GC Content",       f"{report['gc_content']}%")
            t.add_row("Tm (NN)",          f"{report['melting_tm']}°C")
            t.add_row("Sítios restrição", str(list(report["restriction"].keys())))
            if report["protein"]:
                t.add_row("Proteína",     f"{report['protein']['length_aa']} aa")
                t.add_row("Peso mol.",    f"{report['protein']['molecular_weight']} Da")
                t.add_row("pI",           f"{report['protein']['isoelectric_point']}")
                t.add_row("Instabilidade",f"{report['protein']['instability_index']}")
            console.print(t)

        # ORFs
        orfs = find_orfs(full_seq, min_length=300)
        if orfs:
            orf_table = Table(title="Open Reading Frames (≥300 nt)", border_style="yellow")
            orf_table.add_column("Frame",  style="cyan")
            orf_table.add_column("Strand", style="cyan")
            orf_table.add_column("Start",  style="white")
            orf_table.add_column("End",    style="white")
            orf_table.add_column("Len (aa)", style="green")
            for orf in orfs[:10]:
                orf_table.add_row(
                    str(orf["frame"]), str(orf["strand"]),
                    str(orf["start_nt"]), str(orf["end_nt"]),
                    str(orf["length_aa"])
                )
            console.print(orf_table)

        # GC sliding window plot
        self.data_logger.plot_gc_sliding_window(full_seq, window=100)

        return results

    # ──────────────────────────────────────────
    # Modo: ALPHAFOLD (predição de estrutura 3D)
    # ──────────────────────────────────────────

    def run_alphafold(self, fasta_path: str = None) -> dict:
        """
        Traduz a sequência do FASTA e envia para AlphaFold3
        (local ou ColabFold API) para predição de estrutura 3D.
        """
        if fasta_path is None:
            fasta_path = config.FASTA_FILE_PATH

        logger.info("MODO ALPHAFOLD — Predição de estrutura 3D")

        records = load_fasta(fasta_path)
        full_dna = "".join(str(r.seq).upper() for r in records)

        protein = dna_to_protein(full_dna)
        if protein is None:
            logger.error("Tradução DNA→proteína falhou. Verifique a sequência.")
            return {"error": "Tradução falhou"}

        console.print(f"[cyan]Proteína ({len(protein)} aa):[/cyan] {protein[:60]}...")

        result = self.structure_predictor.predict_from_protein(protein)

        if result.get("plddt"):
            interpretation = self.structure_predictor.interpret_plddt(result["plddt"])
            console.print(Panel.fit(
                f"[bold]pLDDT:[/bold] {result['plddt']}\n"
                f"[bold]Interpretação:[/bold] {interpretation}\n"
                f"[bold]PDB:[/bold] {result.get('pdb_path', 'N/A')}",
                title="AlphaFold3 — Resultado",
                border_style="magenta"
            ))
            self.data_logger.log_event("INFO", "alphafold",
                f"pLDDT={result['plddt']} | {interpretation}")

        return result

    # ──────────────────────────────────────────
    # Modo: CALIBRATE
    # ──────────────────────────────────────────

    def run_calibrate(self):
        logger.info("MODO CALIBRAÇÃO")
        self.oled.update(mode="CULTIVATION")

        console.print("[bold yellow]CALIBRAÇÃO OD600[/bold yellow]")
        console.print("Coloque APENAS meio de cultivo puro no Tanque Verde (sem células).")
        input("Pressione ENTER quando pronto...\n")
        i0 = self.od_scanner.calibrate_blank(n_readings=50)
        console.print(f"[green]OD600 calibrado: I0={i0:.4f}V[/green]")

        console.print("\n[bold yellow]CALIBRAÇÃO pH — Ponto 1[/bold yellow]")
        console.print("Mergulhe o eletrodo no buffer pH 7.00")
        input("ENTER quando estável...\n")
        v7 = self.sensors._ch_ph.voltage
        self.sensors._ph_cal_v1 = v7
        self.sensors._ph_cal_p1 = 7.00
        console.print(f"[green]Ponto 1: V={v7:.4f}V → pH 7.00[/green]")

        console.print("\n[bold yellow]CALIBRAÇÃO pH — Ponto 2[/bold yellow]")
        console.print("Mergulhe o eletrodo no buffer pH 4.00")
        input("ENTER quando estável...\n")
        v4 = self.sensors._ch_ph.voltage
        self.sensors._ph_cal_v2 = v4
        self.sensors._ph_cal_p2 = 4.00
        console.print(f"[green]Ponto 2: V={v4:.4f}V → pH 4.00[/green]")

        logger.success("Calibração completa.")
        console.print("[bold green]✓ Calibração concluída.[/bold green]")

    # ──────────────────────────────────────────
    # Modo: SYNTHESIS
    # ──────────────────────────────────────────

    def run_synthesis(self, fasta_path: str = None) -> dict:
        logger.info(f"MODO SÍNTESE — {fasta_path or config.FASTA_FILE_PATH}")

        # Análise prévia antes de acionar o hardware
        self.run_analyze(fasta_path)

        result = self.synthesis_engine.run(fasta_path)

        if result["success"]:
            logger.success(
                f"Síntese OK: {result['total_bases']:,} bp | "
                f"GC={result['gc_content']}% | "
                f"{result['rate_bpm']} bp/min | "
                f"Posições de risco: {result['n_risk_positions']}"
            )
            # Gera plots
            self.data_logger.plot_coupling_heatmap()
        else:
            logger.error(f"Síntese falhou: {result.get('error')}")

        return result

    # ──────────────────────────────────────────
    # Modo: CULTIVATION (com anomaly detection ML)
    # ──────────────────────────────────────────

    def run_cultivation(self) -> bool:
        logger.info("MODO CULTIVO")

        # Calibra OD600 antes de iniciar
        console.print("[bold]Calibrando OD600 antes do cultivo...[/bold]")
        self.od_scanner.calibrate_blank(n_readings=20)

        self.cultivation.start()

        try:
            while not self.cultivation.is_done and not self._shutdown_requested:
                # Leitura de sensores
                data = self.sensors.read_all()
                od   = self.od_scanner.read_od600()
                data["od600"] = od

                # Registra no DataLogger
                thermal_state = {
                    "cooler": self.thermal.cooler_on,
                    "heater": self.thermal.heater_on,
                }
                self.data_logger.log_sensors(
                    ph=data["ph"], o2=data["o2"],
                    temp=data["temp"], od600=od,
                    cooler=thermal_state["cooler"],
                    heater=thermal_state["heater"],
                    base_pump=False,
                    mode=self.cultivation.state.name,
                )

                # Anomaly detection ML (a cada 30 leituras)
                self._sensor_window[self._sensor_window_idx % 30] = [
                    data["ph"], data["o2"], data["temp"], od
                ]
                self._sensor_window_idx += 1

                if self._sensor_window_idx % 30 == 0:
                    anomaly = self.ml_anomaly.predict_anomaly(self._sensor_window)
                    if anomaly["anomaly"]:
                        msg = f"ML_ANOMALIA: MSE={anomaly['mse']:.5f}"
                        logger.warning(msg)
                        self.oled.show_error(msg)
                        self.data_logger.log_event("WARNING", "ml_anomaly", msg)

                # Análise de curva de crescimento
                growth = self.od_scanner.growth_curve_analysis()
                if growth.get("phase") == "EXPONENCIAL":
                    logger.info(
                        f"Crescimento: µ={growth['mu_per_min']:.5f}/min | "
                        f"Td={growth.get('doubling_time_min')} min"
                    )

                # Atualiza OLED com OD do scanner avançado
                self.oled.update(od600=od, cycle=self._sensor_window_idx)

                time.sleep(1.0)

        except KeyboardInterrupt:
            logger.warning("Cultivo interrompido pelo operador")
        finally:
            self.cultivation.stop()

        # Gera plots após cultivo
        self.data_logger.flush_all()
        self.data_logger.plot_sensor_timeseries()
        self.data_logger.plot_od600_growth_curve()

        stats = self.data_logger.sensor_statistics()
        if stats is not None:
            console.print("[bold]Estatísticas do cultivo:[/bold]")
            console.print(stats.to_string())

        hdf5 = self.data_logger.export_hdf5()
        logger.success(f"Dados exportados: {hdf5}")

        return self.cultivation.state == CultivationState.DONE

    # ──────────────────────────────────────────
    # Modo: FULL
    # ──────────────────────────────────────────

    def run_full(self, fasta_path: str = None) -> bool:
        logger.info("MODO COMPLETO — Pipeline G.E.S.M. v3.0")

        # Fase 0: Análise + AlphaFold3 (em paralelo com aquecimento do hardware)
        console.print("\n[bold cyan]═══ FASE 0: Análise Bioinformática ═══[/bold cyan]")
        self.run_analyze(fasta_path)
        self.run_alphafold(fasta_path)

        if self._shutdown_requested:
            return False

        # Fase 1: Síntese de DNA
        console.print("\n[bold cyan]═══ FASE 1: Síntese de DNA ═══[/bold cyan]")
        synth_result = self.run_synthesis(fasta_path)
        if not synth_result.get("success") or self._shutdown_requested:
            return False

        # Pausa para estabilização
        logger.info("Aguardando 30s para estabilização pós-síntese...")
        time.sleep(30.0)

        # Fase 2: Cultivo + Purificação
        console.print("\n[bold cyan]═══ FASE 2: Cultivo Bacteriano ═══[/bold cyan]")
        ok = self.run_cultivation()

        if ok:
            console.print(Panel.fit(
                "[bold green]✓ Pipeline G.E.S.M. v3.0 concluído com sucesso![/bold green]\n"
                "Soro-Raiz pronto. Proceda à filtragem 0.22µm e envasamento.",
                border_style="green"
            ))
        return ok

    # ──────────────────────────────────────────
    # Shutdown seguro
    # ──────────────────────────────────────────

    def shutdown(self):
        logger.info("Iniciando shutdown seguro...")
        try: self.synthesis_engine.abort()
        except Exception: pass
        try: self.cultivation.stop()
        except Exception: pass
        try: self.pumps.stop_all(); self.pumps.cleanup()
        except Exception: pass
        try: self.thermal.emergency_stop(); self.thermal.cleanup()
        except Exception: pass
        try: self.data_logger.flush_all(); self.data_logger.export_hdf5()
        except Exception: pass
        try: self.oled.stop()
        except Exception: pass
        logger.info("Shutdown concluído.")


# ──────────────────────────────────────────────
# Entry point
# ──────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="G.E.S.M. v3.0 — Vitisneuro Phagochimeris",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Modos de operação:
  synthesis   — Síntese de DNA (Biopython + TF) a partir do FASTA
  cultivation — Cultivo + monitoramento ML + purificação automática
  full        — Pipeline completo (análise → síntese → cultivo → purificação)
  calibrate   — Calibrar sensores de OD600 e pH
  analyze     — Análise bioinformática (sem hardware)
  alphafold   — Predição de estrutura 3D da proteína codificada
        """
    )
    parser.add_argument(
        "--mode",
        choices=["synthesis", "cultivation", "full", "calibrate", "analyze", "alphafold"],
        default="full",
        help="Modo de operação (default: full)",
    )
    parser.add_argument(
        "--fasta",
        default=None,
        help=f"Caminho do arquivo FASTA (default: {config.FASTA_FILE_PATH})",
    )
    return parser.parse_args()


def main():
    args  = parse_args()
    gesm  = GESM()

    try:
        booted = gesm.boot()
        if not booted:
            logger.error("Falha no boot. Encerrando.")
            sys.exit(1)

        dispatch = {
            "analyze":     lambda: gesm.run_analyze(args.fasta),
            "alphafold":   lambda: gesm.run_alphafold(args.fasta),
            "calibrate":   lambda: gesm.run_calibrate(),
            "synthesis":   lambda: gesm.run_synthesis(args.fasta),
            "cultivation": lambda: gesm.run_cultivation(),
            "full":        lambda: gesm.run_full(args.fasta),
        }

        result = dispatch[args.mode]()
        sys.exit(0 if result else 1)

    finally:
        gesm.shutdown()


if __name__ == "__main__":
    main()
