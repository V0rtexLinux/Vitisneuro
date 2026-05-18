"""
G.E.S.M. v3.0 — Módulo de Síntese de DNA
Lê sequência FASTA, valida conteúdo GC e executa síntese base a base
controlando as bombas via PumpController.
"""

import re
import time
import logging
from pathlib import Path
from typing import Iterator

import config

log = logging.getLogger("gesm.synthesis")


# ──────────────────────────────────────────────
# Parser FASTA
# ──────────────────────────────────────────────

def parse_fasta(filepath: str) -> list[tuple[str, str]]:
    """
    Parseia um arquivo FASTA e retorna lista de (header, sequência).
    Suporta múltiplas sequências no mesmo arquivo.
    Lança FileNotFoundError ou ValueError em caso de formato inválido.
    """
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Arquivo FASTA não encontrado: {filepath}")

    sequences = []
    header = None
    seq_lines = []

    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    sequences.append((header, "".join(seq_lines).upper()))
                    seq_lines = []
                header = line[1:].strip()
            else:
                # Valida que só há ATCG (permite espaços e números de posição)
                cleaned = re.sub(r"[^ATCGatcg]", "", line)
                seq_lines.append(cleaned)

    if header is not None:
        sequences.append((header, "".join(seq_lines).upper()))

    if not sequences:
        raise ValueError("Arquivo FASTA vazio ou inválido")

    log.info("FASTA carregado: %d sequência(s)", len(sequences))
    for h, s in sequences:
        log.info("  >%s  [%d bp]", h, len(s))

    return sequences


# ──────────────────────────────────────────────
# Análise de sequência
# ──────────────────────────────────────────────

def calculate_gc_content(sequence: str) -> float:
    """Retorna % de GC na sequência (0.0 a 100.0)."""
    if not sequence:
        return 0.0
    gc = sequence.count("G") + sequence.count("C")
    return round(gc / len(sequence) * 100.0, 2)


def validate_sequence(sequence: str) -> tuple[bool, str]:
    """
    Valida a sequência antes da síntese.
    Retorna (válida, motivo_de_erro).
    """
    if not sequence:
        return False, "Sequência vazia"

    invalid = set(sequence) - {"A", "T", "C", "G"}
    if invalid:
        return False, f"Caracteres inválidos: {invalid}"

    gc = calculate_gc_content(sequence)
    if gc < config.GC_CONTENT_MIN_PERCENT:
        return False, f"GC_CONTENT_LOW: {gc:.1f}% < mínimo {config.GC_CONTENT_MIN_PERCENT}%"

    return True, ""


def sequence_chunks(sequence: str, chunk_size: int = 1000) -> Iterator[str]:
    """Divide a sequência em blocos menores para síntese segmentada."""
    for i in range(0, len(sequence), chunk_size):
        yield sequence[i:i + chunk_size]


# ──────────────────────────────────────────────
# Motor de Síntese
# ──────────────────────────────────────────────

class SynthesisEngine:
    """
    Executa a síntese base a base a partir de uma sequência FASTA.
    Chama pumps.run_synthesis_cycle() para cada nucleotídeo.
    Atualiza o OLED em tempo real.
    """

    def __init__(self, pumps, thermal, oled):
        self._pumps   = pumps
        self._thermal = thermal
        self._oled    = oled
        self._aborted = False

    def abort(self):
        """Aborta a síntese na próxima iteração."""
        self._aborted = True
        log.warning("SynthesisEngine: sinal de aborto recebido")

    def run(self, fasta_path: str = None) -> bool:
        """
        Executa síntese completa.
        Retorna True se concluída com sucesso, False se abortada ou erro.
        """
        if fasta_path is None:
            fasta_path = config.FASTA_FILE_PATH

        self._aborted = False
        self._oled.update(mode="SYNTHESIS")
        self._thermal.set_synthesis_mode()

        # ── Carregar e validar sequência ──
        try:
            sequences = parse_fasta(fasta_path)
        except (FileNotFoundError, ValueError) as e:
            msg = f"FASTA_ERROR: {e}"
            log.error(msg)
            self._oled.show_error(msg)
            return False

        # Concatena todas as sequências do arquivo em uma só
        full_sequence = "".join(seq for _, seq in sequences)
        total_bases = len(full_sequence)

        # ── Validar ──
        ok, reason = validate_sequence(full_sequence)
        if not ok:
            log.error("CRITICAL: %s", reason)
            self._oled.show_error(f"CRITICAL: {reason}")
            return False

        gc = calculate_gc_content(full_sequence)
        log.info("Síntese iniciada: %d bp | GC=%.1f%%", total_bases, gc)

        self._oled.update(
            synthesis_total=total_bases,
            synthesis_base=0,
            gc_content=gc,
        )

        # ── Loop principal de síntese ──
        for base_index, nucleotide in enumerate(full_sequence):
            if self._aborted:
                log.warning("Síntese abortada na base %d", base_index)
                self._oled.show_error(f"ABORTADO base {base_index}")
                return False

            # Atualiza OLED com progresso
            self._oled.update(
                synthesis_base=base_index,
                synthesis_nuc=nucleotide,
                gc_content=calculate_gc_content(full_sequence[:base_index + 1]),
            )

            # Executa ciclo de acoplamento
            try:
                self._pumps.run_synthesis_cycle(nucleotide, oled=self._oled)
            except Exception as e:
                msg = f"PUMP_ERROR b{base_index}: {e}"
                log.exception(msg)
                self._oled.show_error(msg)
                self._pumps.stop_all()
                return False

            # Log de progresso a cada 10.000 bases
            if (base_index + 1) % 10_000 == 0:
                pct = (base_index + 1) / total_bases * 100
                log.info("Síntese: %d/%d bp (%.2f%%)", base_index + 1, total_bases, pct)

        # ── Síntese concluída ──
        self._oled.update(synthesis_base=total_bases)
        log.info("Síntese concluída: %d bp | GC=%.1f%%", total_bases, gc)
        return True
