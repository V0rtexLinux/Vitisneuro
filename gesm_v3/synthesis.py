"""
G.E.S.M. v3.0 — Motor de Síntese de DNA Real
Integração completa: Biopython + TensorFlow (qualidade de acoplamento)
+ tqdm (progresso) + DataLogger (persistência).
"""

import time
import logging
from pathlib import Path
from typing import Optional

import numpy as np
from tqdm import tqdm
from loguru import logger
from Bio.SeqUtils import gc_fraction

import config
from bioinformatics import (
    load_fasta,
    validate_dna_sequence,
    SequenceAnalyzer,
    find_orfs,
    gc_sliding_window,
)
from ml_engine import SynthesisQualityModel, extract_features

log = logging.getLogger("gesm.synthesis")


class SynthesisEngine:
    """
    Executa a síntese base a base de uma sequência FASTA real.

    Pipeline por nucleotídeo:
      1. Predição de coupling probability via TensorFlow (contexto ±10 nt)
      2. Se prob < 0.70 → aborta e registra posição de risco
      3. Aciona PumpController com ciclo: TCA → Nuc → CAP → IOD
      4. Registra tudo no DataLogger (CSV + HDF5)
      5. Atualiza OLED em tempo real
    """

    # Coupling probability mínima para continuar síntese
    COUPLING_PROB_MIN    = 0.70
    # Coupling probability que dispara alerta (mas não aborta)
    COUPLING_PROB_WARN   = 0.80
    # Contexto de sequência usado pelo modelo ML (nt antes + depois)
    ML_CONTEXT_WINDOW    = 20
    # Intervalo de log de progresso (bases)
    LOG_INTERVAL         = 10_000
    # Pausa de segurança entre ciclos (evita superaquecimento dos drivers)
    INTER_CYCLE_DELAY    = 0.05   # s

    def __init__(self, pumps, thermal, oled, data_logger=None, ml_model=None):
        self._pumps       = pumps
        self._thermal     = thermal
        self._oled        = oled
        self._logger      = data_logger
        self._aborted     = False
        self._risk_positions: list[dict] = []

        # Modelo ML de qualidade — carrega ou treina na primeira execução
        if ml_model is not None:
            self._ml = ml_model
        else:
            logger.info("Carregando SynthesisQualityModel...")
            self._ml = SynthesisQualityModel()

    def abort(self):
        self._aborted = True
        logger.warning("SynthesisEngine: sinal de aborto recebido")

    # ──────────────────────────────────────────
    # Pipeline principal
    # ──────────────────────────────────────────

    def run(self, fasta_path: str = None) -> dict:
        """
        Executa síntese completa.
        Retorna dicionário com resultado, estatísticas e posições de risco.
        """
        if fasta_path is None:
            fasta_path = config.FASTA_FILE_PATH

        self._aborted = False
        self._risk_positions.clear()

        self._oled.update(mode="SYNTHESIS")
        self._thermal.set_synthesis_mode()

        # ── 1. Carregar FASTA com Biopython ──
        logger.info(f"Carregando FASTA: {fasta_path}")
        try:
            records = load_fasta(fasta_path)
        except (FileNotFoundError, ValueError) as e:
            msg = f"FASTA_ERROR: {e}"
            logger.error(msg)
            self._oled.show_error(msg)
            return {"success": False, "error": msg}

        # Concatena todas as sequências
        full_sequence = "".join(str(r.seq).upper() for r in records)
        total_bases   = len(full_sequence)

        # ── 2. Validação com Biopython ──
        from Bio.Seq import Seq
        ok, reason = validate_dna_sequence(Seq(full_sequence))
        if not ok:
            logger.error(f"CRITICAL: {reason}")
            self._oled.show_error(f"CRITICAL: {reason}")
            return {"success": False, "error": reason}

        gc = round(gc_fraction(Seq(full_sequence)) * 100.0, 2)
        logger.success(f"Sequência validada: {total_bases:,} bp | GC={gc}%")

        # ── 3. Análise prévia completa ──
        primary_record = records[0]
        analyzer = SequenceAnalyzer(primary_record)
        logger.info("Executando análise prévia de sequência...")
        pre_report = {
            "gc_content":   gc,
            "melting_tm":   analyzer.melting_temperature(),
            "restriction":  analyzer.restriction_sites(),
            "orfs":         find_orfs(full_sequence, min_length=300)[:5],
            "primers":      analyzer.design_primers_primer3() or analyzer.design_primers(),
        }
        logger.info(f"Tm={pre_report['melting_tm']}°C | "
                    f"ORFs={len(pre_report['orfs'])} | "
                    f"Sítios de restrição={list(pre_report['restriction'].keys())}")

        # Atualiza OLED com parâmetros iniciais
        self._oled.update(
            synthesis_total=total_bases,
            synthesis_base=0,
            gc_content=gc,
        )

        # ── 4. Pré-computação de coupling probabilities em batch ──
        logger.info("Pré-computando coupling probabilities (ML)...")
        contexts = []
        for i in range(total_bases):
            start = max(0, i - self.ML_CONTEXT_WINDOW // 2)
            end   = min(total_bases, i + self.ML_CONTEXT_WINDOW // 2)
            contexts.append(full_sequence[start:end])

        # Batch prediction (muito mais rápido que uma a uma)
        BATCH = 4096
        all_probs = np.zeros(total_bases, dtype=np.float32)
        for b_start in tqdm(
            range(0, total_bases, BATCH),
            desc="Predição ML",
            unit="batch",
            leave=True,
        ):
            b_end   = min(b_start + BATCH, total_bases)
            batch   = contexts[b_start:b_end]
            probs   = self._ml.predict_batch(batch)
            all_probs[b_start:b_end] = probs

        n_risk = int((all_probs < self.COUPLING_PROB_WARN).sum())
        logger.info(f"Predição ML concluída. Posições de risco (<{self.COUPLING_PROB_WARN}): {n_risk}")

        # ── 5. Loop principal de síntese ──
        t_start   = time.monotonic()
        gc_window = 50   # Cálculo de GC em janela deslizante durante síntese

        with tqdm(
            total=total_bases,
            desc="Síntese DNA",
            unit="bp",
            dynamic_ncols=True,
            bar_format="{l_bar}{bar}| {n_fmt}/{total_fmt} bp [{elapsed}<{remaining}, {rate_fmt}]",
        ) as pbar:

            for idx, nuc in enumerate(full_sequence):
                if self._aborted:
                    logger.warning(f"Síntese abortada na base {idx:,}")
                    self._oled.show_error(f"ABORTADO em {idx:,} bp")
                    return {
                        "success":        False,
                        "error":          "Abortado pelo operador",
                        "bases_completed": idx,
                        "risk_positions": self._risk_positions,
                    }

                coupling_prob = float(all_probs[idx])

                # Verifica risco de acoplamento antes de acionar bomba
                if coupling_prob < self.COUPLING_PROB_MIN:
                    risk_entry = {
                        "position":      idx,
                        "nucleotide":    nuc,
                        "coupling_prob": round(coupling_prob, 4),
                        "context":       full_sequence[max(0, idx-5):idx+5],
                    }
                    self._risk_positions.append(risk_entry)
                    logger.error(
                        f"RISCO CRÍTICO na base {idx:,}: {nuc} | P={coupling_prob:.3f} < {self.COUPLING_PROB_MIN}"
                    )
                    self._oled.show_error(f"RISCO p{idx} P={coupling_prob:.2f}")
                    # Para síntese e aguarda intervenção
                    self._pumps.stop_all()
                    time.sleep(5.0)   # Pausa para operador verificar
                    self._oled.clear_error()

                elif coupling_prob < self.COUPLING_PROB_WARN:
                    logger.warning(
                        f"Atenção base {idx:,}: {nuc} | P={coupling_prob:.3f}"
                    )

                # GC content em janela deslizante
                win_start = max(0, idx - gc_window)
                gc_live   = round(gc_fraction(full_sequence[win_start:idx+1]) * 100.0, 2)

                # Atualiza OLED
                self._oled.update(
                    synthesis_base=idx,
                    synthesis_nuc=nuc,
                    gc_content=gc_live,
                    cycle=idx,
                )

                # Registra no DataLogger
                if self._logger:
                    self._logger.log_synthesis_step(
                        base_index=idx,
                        total_bases=total_bases,
                        nucleotide=nuc,
                        step="CICLO",
                        coupling_prob=coupling_prob,
                        gc_content=gc_live,
                    )

                # Executa ciclo de acoplamento físico
                try:
                    self._pumps.run_synthesis_cycle(nuc, oled=self._oled)
                except Exception as e:
                    msg = f"PUMP_ERROR base {idx}: {e}"
                    logger.exception(msg)
                    self._oled.show_error(msg)
                    self._pumps.stop_all()
                    return {
                        "success":        False,
                        "error":          msg,
                        "bases_completed": idx,
                    }

                time.sleep(self.INTER_CYCLE_DELAY)
                pbar.update(1)

                # Log de progresso periódico
                if (idx + 1) % self.LOG_INTERVAL == 0:
                    elapsed_min = (time.monotonic() - t_start) / 60.0
                    rate_bpm    = (idx + 1) / max(elapsed_min, 0.001)
                    eta_min     = (total_bases - idx - 1) / max(rate_bpm, 0.001)
                    logger.info(
                        f"Progresso: {idx+1:,}/{total_bases:,} bp "
                        f"({(idx+1)/total_bases*100:.2f}%) | "
                        f"{rate_bpm:.1f} bp/min | ETA {eta_min:.0f} min"
                    )

        # ── 6. Síntese concluída ──
        elapsed_total = time.monotonic() - t_start
        self._oled.update(synthesis_base=total_bases)

        result = {
            "success":            True,
            "total_bases":        total_bases,
            "gc_content":         gc,
            "elapsed_min":        round(elapsed_total / 60.0, 2),
            "rate_bpm":           round(total_bases / max(elapsed_total / 60.0, 0.001), 2),
            "risk_positions":     self._risk_positions,
            "n_risk_positions":   len(self._risk_positions),
            "pre_analysis":       pre_report,
            "mean_coupling_prob": round(float(np.mean(all_probs)), 4),
        }

        logger.success(
            f"Síntese concluída: {total_bases:,} bp | "
            f"GC={gc}% | {result['rate_bpm']} bp/min | "
            f"Posições de risco: {len(self._risk_positions)}"
        )

        if self._logger:
            self._logger.flush_all()

        return result

    @property
    def risk_positions(self) -> list[dict]:
        return self._risk_positions.copy()
