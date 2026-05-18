"""
G.E.S.M. v3.0 — Vitisneuro Phagochimeris
Orquestrador principal com integração completa:
Biopython + TensorFlow + AlphaFold3 + tqdm + Pandas + Matplotlib
+ Botão START físico GPIO + Leitor USB de sequências

Uso:
  python main.py --mode synthesis    # Síntese a partir do FASTA
  python main.py --mode cultivation  # Cultivo + monitoramento + purificação automática
  python main.py --mode full         # Pipeline completo
  python main.py --mode calibrate    # Calibrar sensores
  python main.py --mode analyze      # Apenas análise bioinformática (sem hardware)
  python main.py --mode alphafold    # Predição de estrutura 3D da proteína codificada
  python main.py --mode standby      # Aguarda USB + validação + botão START (modo autônomo)

Fluxo do modo standby (autônomo):
  1. USB inserido → scan automático de arquivos de sequência
  2. Menu OLED para selecionar o arquivo
  3. Validação com Biopython + ML
  4. Se OK: exibe tela WAIT_START com botão [ START ] pulsante
  5. Operador segura o botão físico → executa pipeline completo automaticamente
"""

import sys
import time
import signal
import logging
import argparse
import threading
from datetime import datetime
from pathlib import Path
from typing import Optional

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
from bioinformatics    import load_fasta, SequenceAnalyzer, find_orfs, validate_dna_sequence
from ml_engine         import SynthesisQualityModel, CultivationAnomalyDetector
from alphafold_client  import StructurePredictor, dna_to_protein
from scanner           import OD600Scanner
from data_logger       import DataLogger
from button            import ButtonController, ButtonState
from usb_loader        import USBMonitor, probe_sequence_file, import_sequence_file

# ──────────────────────────────────────────────
# Logging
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
# Validação rápida de sequência para o display
# ──────────────────────────────────────────────

def validate_for_display(fasta_path: str) -> dict:
    """
    Valida um arquivo FASTA com Biopython e retorna dados para o OLED.
    Retorna dicionário com: ok, msg, seq_id, seq_bp, seq_gc, seq_tm.
    """
    try:
        from Bio.Seq import Seq
        from Bio.SeqUtils import gc_fraction
        from Bio.SeqUtils import MeltingTemp as MT

        records = load_fasta(fasta_path)
        full_seq = "".join(str(r.seq).upper() for r in records)

        ok, reason = validate_dna_sequence(Seq(full_seq))
        if not ok:
            return {"ok": False, "msg": reason,
                    "seq_id": "", "seq_bp": 0, "seq_gc": 0.0, "seq_tm": 0.0}

        gc  = round(gc_fraction(Seq(full_seq)) * 100.0, 2)
        try:
            tm = round(float(MT.Tm_NN(Seq(full_seq[:500]), nn_table=MT.DNA_NN4)), 1)
        except Exception:
            tm = 0.0

        return {
            "ok":     True,
            "msg":    f"OK {len(full_seq):,} bp",
            "seq_id": records[0].id[:16],
            "seq_bp": len(full_seq),
            "seq_gc": gc,
            "seq_tm": tm,
        }

    except Exception as e:
        return {"ok": False, "msg": str(e)[:40],
                "seq_id": "", "seq_bp": 0, "seq_gc": 0.0, "seq_tm": 0.0}


# ──────────────────────────────────────────────
# Orquestrador G.E.S.M.
# ──────────────────────────────────────────────

class GESM:
    """
    Classe raiz que inicializa todos os subsistemas e coordena os modos de operação.
    """

    def __init__(self):
        session_id = datetime.now().strftime("%Y%m%d_%H%M%S")
        logger.info("=" * 70)
        logger.info(f"G.E.S.M. v3.0 — Vitisneuro Phagochimeris | Sessão {session_id}")
        logger.info("=" * 70)

        # ── DataLogger ──
        self.data_logger = DataLogger(session_id=session_id)

        # ── Hardware ──
        self.oled    = OLEDController()
        self.sensors = SensorArray()
        self.pumps   = PumpController()
        self.thermal = ThermalController()

        # ── Scanner OD600 avançado ──
        self.od_scanner = OD600Scanner(
            adc_channel=self.sensors._ch_ldr,
            i0_volts=None
        )

        # ── Botão e LEDs ──
        self.button = ButtonController()
        self.button.register_callbacks(
            on_abort=self._on_abort_pressed,
        )

        # ── USB Monitor ──
        self._imported_files: list[Path] = []
        self._usb_lock = threading.Lock()
        self.usb_monitor = USBMonitor(
            on_sequences_found=self._on_usb_sequences_found,
            on_usb_removed=self._on_usb_removed,
        )

        # ── Machine Learning ──
        logger.info("Carregando modelos de ML...")
        self.ml_synthesis = SynthesisQualityModel()
        self.ml_anomaly   = CultivationAnomalyDetector()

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

        # ── AlphaFold3 ──
        self.structure_predictor = StructurePredictor()

        # ── Buffer sensores para anomaly detection ──
        self._sensor_window     = np.zeros((30, 4), dtype=np.float32)
        self._sensor_window_idx = 0

        self._shutdown_requested = False
        signal.signal(signal.SIGINT,  self._handle_signal)
        signal.signal(signal.SIGTERM, self._handle_signal)

        logger.success("Todos os subsistemas inicializados.")

    # ──────────────────────────────────────────
    # Callbacks do botão e USB
    # ──────────────────────────────────────────

    def _on_abort_pressed(self):
        logger.warning("Botão ABORT pressionado")
        self.synthesis_engine.abort()
        self.cultivation.stop()
        self.pumps.stop_all()
        self.thermal.emergency_stop()
        self.oled.show_error("ABORTADO PELO OPERADOR")

    def _on_usb_sequences_found(self, imported: list[Path]):
        """Chamado automaticamente quando USB é inserido e arquivos são encontrados."""
        with self._usb_lock:
            self._imported_files = imported
        n = len(imported)
        logger.info(f"USB: {n} arquivo(s) de sequência importado(s)")
        # Atualiza OLED com lista de arquivos
        names = [p.name for p in imported]
        self.oled.update(
            mode="USB_MENU",
            usb_files=names,
            usb_selected=0,
            usb_status=f"{n} arquivo(s) encontrado(s)",
        )

    def _on_usb_removed(self):
        logger.info("USB removido")
        with self._usb_lock:
            self._imported_files.clear()
        self.oled.update(usb_files=[], usb_status="USB removido")

    def _handle_signal(self, signum, frame):
        logger.warning(f"Sinal {signum} recebido — shutdown seguro")
        self._shutdown_requested = True
        self.oled.show_error("SHUTDOWN SIGNAL")

    # ──────────────────────────────────────────
    # Boot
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
                prog.update(task, description=f"[green]✓ Sensores OK[/green]")
            except Exception as e:
                logger.error(f"FALHA nos sensores: {e}")
                self.oled.show_error(f"SENSOR_FAIL: {e}")
                return False

        table = Table(title="Estado Inicial", border_style="cyan")
        table.add_column("Sensor",  style="cyan")
        table.add_column("Valor",   style="green")
        table.add_column("Status",  style="bold")
        table.add_row("pH",    str(initial["ph"]),         "✓ OK" if 5 < initial["ph"] < 9 else "⚠")
        table.add_row("O2",    f"{initial['o2']} mg/L",    "✓ OK" if initial["o2"] > 2  else "⚠ BAIXO")
        table.add_row("Temp",  f"{initial['temp']}°C",     "✓ OK" if 10 < initial["temp"] < 45 else "⚠")
        table.add_row("OD600", str(initial["od600"]),      "✓ OK")
        console.print(table)

        for i in range(30):
            self.oled.update(cycle=i * 4)
            time.sleep(0.05)

        # Inicia monitor USB (detecta pen drives já inseridos também)
        self.usb_monitor.start()
        already = USBMonitor.scan_now()
        if already:
            self._on_usb_sequences_found(already)

        logger.success("Boot concluído.")
        return True

    # ──────────────────────────────────────────
    # Modo STANDBY — fluxo autônomo completo
    # USB → Menu → Validação → START → Pipeline
    # ──────────────────────────────────────────

    def run_standby(self):
        """
        Modo autônomo: aguarda USB, exibe menu, valida DNA, exibe START,
        executa pipeline completo quando operador segura o botão.
        """
        logger.info("MODO STANDBY — aguardando USB com sequência de DNA")
        self.oled.update(mode="USB_SCAN", usb_status="Insira o pendrive...")
        self.button.set_state(ButtonState.IDLE)

        while not self._shutdown_requested:
            # ── Fase 1: Aguardar USB com arquivos ──
            with self._usb_lock:
                files = list(self._imported_files)

            if not files:
                # Exibe tela de espera USB com spinner
                cycle = self.oled.state.get("cycle", 0)
                self.oled.update(
                    mode="USB_SCAN",
                    cycle=cycle + 1,
                    usb_status="Insira o pendrive...",
                )
                time.sleep(0.25)
                continue

            # ── Fase 2: Menu de seleção de arquivo ──
            selected_path = self._run_usb_menu(files)
            if selected_path is None:
                # Usuário cancelou ou USB foi removido
                continue

            # ── Fase 3: Validação com Biopython ──
            selected_fasta = self._run_validation(selected_path)
            if selected_fasta is None:
                # Validação falhou — volta ao standby
                time.sleep(3.0)
                self.oled.update(
                    mode="USB_SCAN",
                    usb_status="Insira novo USB...",
                    validation_ok=False,
                )
                continue

            # ── Fase 4: Exibe tela WAIT_START e aguarda botão ──
            logger.info("Aguardando botão START do operador...")
            self.button.set_state(ButtonState.WAITING_START)

            # O botão dispara _on_start que apenas seta o evento interno
            # wait_for_start() bloqueia até o operador segurar o botão
            pressed = self.button.wait_for_start(timeout=300.0)  # 5 min timeout

            if not pressed:
                logger.warning("Timeout aguardando START — voltando ao standby")
                self.oled.update(mode="USB_SCAN", usb_status="Timeout. Reinsira USB.")
                self.button.set_state(ButtonState.IDLE)
                continue

            if self._shutdown_requested:
                break

            # ── Fase 5: Executa pipeline completo ──
            logger.info("START confirmado — executando pipeline completo")
            self.button.set_state(ButtonState.RUNNING)
            self._run_full_pipeline(selected_fasta)

            # Após concluir, volta ao standby para novo ciclo
            self.button.reset()
            with self._usb_lock:
                self._imported_files.clear()

    def _run_usb_menu(self, files: list[Path]) -> Optional[Path]:
        """
        Exibe menu de seleção de arquivo no OLED.
        Navega com cliques curtos no botão START (muda seleção).
        Confirma com clique longo (HOLD_TIME_MS).
        Retorna o Path do arquivo selecionado ou None se cancelado/USB removido.
        """
        names = [p.name for p in files]
        selected_idx = 0

        self.oled.update(
            mode="USB_MENU",
            usb_files=names,
            usb_selected=selected_idx,
        )

        # Registra callback de navegação: clique CURTO avança no menu
        _nav_lock = threading.Lock()
        _confirmed = threading.Event()
        _cancelled = threading.Event()

        def on_short_press(channel):
            nonlocal selected_idx
            with _nav_lock:
                selected_idx = (selected_idx + 1) % len(files)
            self.oled.update(usb_selected=selected_idx)

        import RPi.GPIO as GPIO
        from button import PIN_BUTTON_START, DEBOUNCE_MS, HOLD_TIME_MS

        # Substitui temporariamente o callback do START por navegação
        GPIO.remove_event_detect(PIN_BUTTON_START)

        def _menu_isr(channel):
            t0 = time.monotonic()
            while GPIO.input(PIN_BUTTON_START) == GPIO.LOW:
                held_ms = (time.monotonic() - t0) * 1000
                if held_ms >= HOLD_TIME_MS:
                    _confirmed.set()
                    return
                time.sleep(0.01)
            # Clique curto: navega
            on_short_press(channel)

        GPIO.add_event_detect(
            PIN_BUTTON_START, GPIO.FALLING,
            callback=_menu_isr,
            bouncetime=DEBOUNCE_MS,
        )

        # Aguarda confirmação, cancelamento ou remoção do USB (timeout 60s)
        deadline = time.monotonic() + 60.0
        while time.monotonic() < deadline and not self._shutdown_requested:
            # Verifica se USB ainda está presente
            with self._usb_lock:
                current = list(self._imported_files)
            if not current:
                _cancelled.set()
                break
            if _confirmed.is_set():
                break
            time.sleep(0.1)

        # Restaura ISR original do botão START
        GPIO.remove_event_detect(PIN_BUTTON_START)
        from button import PIN_BUTTON_START as _PIN
        GPIO.add_event_detect(
            _PIN, GPIO.FALLING,
            callback=self.button._isr_start,
            bouncetime=DEBOUNCE_MS,
        )

        if _confirmed.is_set():
            chosen = files[selected_idx]
            logger.info(f"Arquivo selecionado: {chosen.name}")
            return chosen

        logger.info("Seleção cancelada ou USB removido")
        return None

    def _run_validation(self, fasta_path: Path) -> Optional[Path]:
        """
        Valida o arquivo FASTA selecionado com Biopython + ML.
        Atualiza o OLED com animação de validação.
        Retorna o caminho do FASTA importado se válido, None se inválido.
        """
        logger.info(f"Validando: {fasta_path.name}")
        self.oled.update(
            mode="VALIDATING",
            seq_id=fasta_path.stem,
            validation_msg="Analisando...",
        )

        # Validação em thread para não bloquear o OLED
        result: dict = {}
        done_event = threading.Event()

        def do_validation():
            # Verifica se já é FASTA ou precisa converter
            if fasta_path.suffix.lower() not in (".fasta", ".fa"):
                try:
                    from usb_loader import SUPPORTED_EXTENSIONS
                    fmt = SUPPORTED_EXTENSIONS.get(fasta_path.suffix.lower(), "fasta")
                    converted = import_sequence_file(str(fasta_path), fmt)
                except Exception as e:
                    result.update({"ok": False, "msg": f"CONV: {e}", "path": None,
                                   "seq_id": "", "seq_bp": 0, "seq_gc": 0.0, "seq_tm": 0.0})
                    done_event.set()
                    return
            else:
                converted = fasta_path

            r = validate_for_display(str(converted))
            r["path"] = converted
            result.update(r)
            done_event.set()

        val_thread = threading.Thread(target=do_validation, daemon=True)
        val_thread.start()

        # Anima o OLED enquanto valida
        cycle = 0
        while not done_event.is_set():
            self.oled.update(
                mode="VALIDATING",
                cycle=cycle,
                validation_msg="Analisando...",
            )
            cycle += 1
            time.sleep(0.2)

        val_thread.join()

        # Exibe resultado no OLED
        ok = result.get("ok", False)
        self.oled.update(
            mode="WAIT_START",
            validation_ok=ok,
            validation_msg=result.get("msg", ""),
            seq_id=result.get("seq_id", ""),
            seq_bp=result.get("seq_bp", 0),
            seq_gc=result.get("seq_gc", 0.0),
            seq_tm=result.get("seq_tm", 0.0),
        )

        if ok:
            logger.success(
                f"Validação OK: {result['seq_bp']:,} bp | "
                f"GC={result['seq_gc']}% | Tm={result['seq_tm']}°C"
            )
            return result.get("path")
        else:
            logger.error(f"Validação FALHOU: {result.get('msg')}")
            self.data_logger.log_event("ERROR", "validation", result.get("msg", ""))
            return None

    def _run_full_pipeline(self, fasta_path: Path):
        """
        Executa o pipeline completo após confirmação do botão START:
          pip install -r requirements.txt
          python main.py --mode calibrate
          python main.py --mode full --fasta <arquivo>
        Tudo internamente — sem chamar subprocess.
        """
        logger.info(f"Pipeline completo iniciado: {fasta_path}")
        self.data_logger.log_event("INFO", "pipeline", f"START confirmado: {fasta_path.name}")

        # ── Calibração automática de sensores ──
        logger.info("Calibração automática antes do pipeline...")
        self.oled.update(
            mode="USB_SCAN",
            usb_status="Calibrando sensores...",
        )
        self.od_scanner.calibrate_blank(n_readings=30)

        # ── Análise bioinformática ──
        logger.info("Análise bioinformática da sequência...")
        self.oled.update(mode="VALIDATING", validation_msg="Analisando ORFs...")
        try:
            self.run_analyze(str(fasta_path))
        except Exception as e:
            logger.warning(f"Análise bioinformática falhou (não crítico): {e}")

        if self._shutdown_requested or self.button.abort_requested:
            return

        # ── Predição AlphaFold3 ──
        logger.info("Predição de estrutura proteica (AlphaFold3)...")
        try:
            self.run_alphafold(str(fasta_path))
        except Exception as e:
            logger.warning(f"AlphaFold3 falhou (não crítico): {e}")

        if self._shutdown_requested or self.button.abort_requested:
            return

        # ── Síntese de DNA ──
        logger.info("Iniciando síntese de DNA...")
        synth_result = self.run_synthesis(str(fasta_path))
        if not synth_result.get("success"):
            logger.error("Síntese falhou. Pipeline interrompido.")
            self.oled.show_error("SINTESE FALHOU")
            self.button.set_state(ButtonState.ABORTED)
            return

        if self._shutdown_requested or self.button.abort_requested:
            return

        # ── Pausa de estabilização ──
        logger.info("Aguardando 30s para estabilização pós-síntese...")
        self.oled.update(mode="USB_SCAN", usb_status="Estabilizando 30s...")
        time.sleep(30.0)

        if self._shutdown_requested or self.button.abort_requested:
            return

        # ── Cultivo + Purificação ──
        logger.info("Iniciando cultivo bacteriano...")
        ok = self.run_cultivation()

        if ok:
            logger.success("Pipeline G.E.S.M. v3.0 concluído.")
            self.oled.show_error("PRONTO: FILTRAR 0.22um")
            console.print(Panel.fit(
                "[bold green]✓ Pipeline concluído![/bold green]\n"
                "Soro-Raiz pronto. Filtrar 0.22µm e envasar.",
                border_style="green"
            ))
        else:
            logger.error("Cultivo falhou ou foi abortado.")
            self.oled.show_error("CULTIVO FALHOU")

    # ──────────────────────────────────────────
    # Modo ANALYZE
    # ──────────────────────────────────────────

    def run_analyze(self, fasta_path: str = None) -> dict:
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

            t = Table(title=f"Análise: {rec.id}", border_style="green")
            t.add_column("Parâmetro", style="cyan")
            t.add_column("Valor",     style="white")
            t.add_row("Comprimento",  f"{report['length_bp']:,} bp")
            t.add_row("GC Content",   f"{report['gc_content']}%")
            t.add_row("Tm (NN)",      f"{report['melting_tm']}°C")
            t.add_row("Restrição",    str(list(report["restriction"].keys())))
            if report["protein"]:
                t.add_row("Proteína", f"{report['protein']['length_aa']} aa")
                t.add_row("MW",       f"{report['protein']['molecular_weight']} Da")
                t.add_row("pI",       f"{report['protein']['isoelectric_point']}")
            console.print(t)

        orfs = find_orfs(full_seq, min_length=300)
        if orfs:
            orf_t = Table(title="ORFs (≥300 nt)", border_style="yellow")
            orf_t.add_column("Frame");  orf_t.add_column("Strand")
            orf_t.add_column("Start");  orf_t.add_column("End")
            orf_t.add_column("Len aa", style="green")
            for o in orfs[:10]:
                orf_t.add_row(str(o["frame"]), str(o["strand"]),
                              str(o["start_nt"]), str(o["end_nt"]),
                              str(o["length_aa"]))
            console.print(orf_t)

        self.data_logger.plot_gc_sliding_window(full_seq, window=100)
        return results

    # ──────────────────────────────────────────
    # Modo ALPHAFOLD
    # ──────────────────────────────────────────

    def run_alphafold(self, fasta_path: str = None) -> dict:
        if fasta_path is None:
            fasta_path = config.FASTA_FILE_PATH

        logger.info("MODO ALPHAFOLD — Predição 3D")
        records = load_fasta(fasta_path)
        full_dna = "".join(str(r.seq).upper() for r in records)
        protein  = dna_to_protein(full_dna)
        if protein is None:
            logger.error("Tradução falhou")
            return {"error": "Tradução falhou"}

        result = self.structure_predictor.predict_from_protein(protein)
        if result.get("plddt"):
            interp = self.structure_predictor.interpret_plddt(result["plddt"])
            console.print(Panel.fit(
                f"[bold]pLDDT:[/bold] {result['plddt']}\n"
                f"[bold]Interpretação:[/bold] {interp}\n"
                f"[bold]PDB:[/bold] {result.get('pdb_path', 'N/A')}",
                title="AlphaFold3", border_style="magenta"
            ))
            self.data_logger.log_event("INFO", "alphafold",
                f"pLDDT={result['plddt']} | {interp}")
        return result

    # ──────────────────────────────────────────
    # Modo CALIBRATE
    # ──────────────────────────────────────────

    def run_calibrate(self):
        logger.info("MODO CALIBRAÇÃO")
        self.oled.update(mode="CULTIVATION")

        console.print("[bold yellow]CALIBRAÇÃO OD600[/bold yellow]")
        console.print("Coloque APENAS meio de cultivo puro no tanque.")
        input("ENTER quando pronto...\n")
        i0 = self.od_scanner.calibrate_blank(n_readings=50)
        console.print(f"[green]OD600: I0={i0:.4f}V[/green]")

        console.print("\n[bold yellow]pH — Buffer 7.00[/bold yellow]")
        input("ENTER quando estável...\n")
        v7 = self.sensors._ch_ph.voltage
        self.sensors._ph_cal_v1 = v7
        self.sensors._ph_cal_p1 = 7.00

        console.print("[bold yellow]pH — Buffer 4.00[/bold yellow]")
        input("ENTER quando estável...\n")
        v4 = self.sensors._ch_ph.voltage
        self.sensors._ph_cal_v2 = v4
        self.sensors._ph_cal_p2 = 4.00

        logger.success("Calibração completa.")
        console.print("[bold green]✓ Calibração concluída.[/bold green]")

    # ──────────────────────────────────────────
    # Modo SYNTHESIS
    # ──────────────────────────────────────────

    def run_synthesis(self, fasta_path: str = None) -> dict:
        logger.info(f"MODO SÍNTESE — {fasta_path or config.FASTA_FILE_PATH}")
        result = self.synthesis_engine.run(fasta_path)
        if result["success"]:
            logger.success(
                f"Síntese OK: {result['total_bases']:,} bp | "
                f"GC={result['gc_content']}% | {result['rate_bpm']} bp/min"
            )
            self.data_logger.plot_coupling_heatmap()
        else:
            logger.error(f"Síntese falhou: {result.get('error')}")
        return result

    # ──────────────────────────────────────────
    # Modo CULTIVATION
    # ──────────────────────────────────────────

    def run_cultivation(self) -> bool:
        logger.info("MODO CULTIVO")
        self.od_scanner.calibrate_blank(n_readings=20)
        self.cultivation.start()

        try:
            while not self.cultivation.is_done and not self._shutdown_requested:
                if self.button.abort_requested:
                    logger.warning("ABORT durante cultivo")
                    break

                data = self.sensors.read_all()
                od   = self.od_scanner.read_od600()
                data["od600"] = od

                self.data_logger.log_sensors(
                    ph=data["ph"], o2=data["o2"],
                    temp=data["temp"], od600=od,
                    cooler=self.thermal.cooler_on,
                    heater=self.thermal.heater_on,
                    base_pump=False,
                    mode=self.cultivation.state.name,
                )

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

                growth = self.od_scanner.growth_curve_analysis()
                if growth.get("phase") == "EXPONENCIAL":
                    logger.info(
                        f"µ={growth['mu_per_min']:.5f}/min | "
                        f"Td={growth.get('doubling_time_min')} min"
                    )

                self.oled.update(od600=od, cycle=self._sensor_window_idx)
                time.sleep(1.0)

        except KeyboardInterrupt:
            logger.warning("Cultivo interrompido")
        finally:
            self.cultivation.stop()

        self.data_logger.flush_all()
        self.data_logger.plot_sensor_timeseries()
        self.data_logger.plot_od600_growth_curve()
        self.data_logger.export_hdf5()

        return self.cultivation.state == CultivationState.DONE

    # ──────────────────────────────────────────
    # Modo FULL (CLI direto com --fasta)
    # ──────────────────────────────────────────

    def run_full(self, fasta_path: str = None) -> bool:
        logger.info("MODO COMPLETO — Pipeline G.E.S.M. v3.0")
        p = Path(fasta_path) if fasta_path else Path(config.FASTA_FILE_PATH)
        self._run_full_pipeline(p)
        return not self.button.abort_requested and not self._shutdown_requested

    # ──────────────────────────────────────────
    # Shutdown
    # ──────────────────────────────────────────

    def shutdown(self):
        logger.info("Iniciando shutdown seguro...")
        for fn in [
            self.synthesis_engine.abort,
            self.cultivation.stop,
            lambda: self.pumps.stop_all() or self.pumps.cleanup(),
            lambda: self.thermal.emergency_stop() or self.thermal.cleanup(),
            self.button.cleanup,
            self.usb_monitor.stop,
            lambda: self.data_logger.flush_all() or self.data_logger.export_hdf5(),
            self.oled.stop,
        ]:
            try:
                fn()
            except Exception:
                pass
        logger.info("Shutdown concluído.")


# ──────────────────────────────────────────────
# Entry point
# ──────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="G.E.S.M. v3.0 — Vitisneuro Phagochimeris",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Modos:
  standby     — Autônomo: USB → menu → validação → botão START → pipeline
  synthesis   — Síntese de DNA (Biopython + TF)
  cultivation — Cultivo + ML + purificação automática
  full        — Pipeline completo via CLI
  calibrate   — Calibrar sensores
  analyze     — Análise bioinformática (sem hardware)
  alphafold   — Predição de estrutura 3D
        """
    )
    parser.add_argument(
        "--mode",
        choices=["standby", "synthesis", "cultivation", "full",
                 "calibrate", "analyze", "alphafold"],
        default="standby",
        help="Modo de operação (default: standby)",
    )
    parser.add_argument(
        "--fasta",
        default=None,
        help=f"Arquivo FASTA (default: {config.FASTA_FILE_PATH})",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    gesm = GESM()

    try:
        booted = gesm.boot()
        if not booted:
            logger.error("Falha no boot.")
            sys.exit(1)

        dispatch = {
            "standby":     gesm.run_standby,
            "analyze":     lambda: gesm.run_analyze(args.fasta),
            "alphafold":   lambda: gesm.run_alphafold(args.fasta),
            "calibrate":   gesm.run_calibrate,
            "synthesis":   lambda: gesm.run_synthesis(args.fasta),
            "cultivation": gesm.run_cultivation,
            "full":        lambda: gesm.run_full(args.fasta),
        }

        result = dispatch[args.mode]()
        sys.exit(0 if result is not False else 1)

    finally:
        gesm.shutdown()


if __name__ == "__main__":
    main()
