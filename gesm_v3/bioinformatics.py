"""
G.E.S.M. v3.0 — Módulo de Bioinformática Real
Integração completa com Biopython: análise de sequência, restrição enzimática,
tradução, BLAST local, análise de primers e muito mais.
"""

import io
import logging
from pathlib import Path
from typing import Optional

import numpy as np
from tqdm import tqdm
from loguru import logger

from Bio import SeqIO, Entrez
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction, MeltingTemp as MT
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.Restriction import (
    RestrictionBatch, Analysis,
    EcoRI, BamHI, HindIII, NcoI, XhoI, NotI, SalI, PstI, SphI, KpnI
)
from Bio.Blast import NCBIWWW, NCBIXML
from Bio.Align import PairwiseAligner

import config

log = logging.getLogger("gesm.bioinformatics")

# Enzimas de restrição para análise padrão de clonagem
STANDARD_ENZYMES = RestrictionBatch([
    EcoRI, BamHI, HindIII, NcoI, XhoI, NotI, SalI, PstI, SphI, KpnI
])


# ──────────────────────────────────────────────
# Parser e validação FASTA real (Biopython)
# ──────────────────────────────────────────────

def load_fasta(filepath: str) -> list[SeqRecord]:
    """
    Carrega e valida arquivo FASTA com Biopython SeqIO.
    Retorna lista de SeqRecord com sequências verificadas.
    """
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Arquivo FASTA não encontrado: {filepath}")

    records = list(SeqIO.parse(str(path), "fasta"))
    if not records:
        raise ValueError("Arquivo FASTA vazio ou inválido")

    logger.info(f"FASTA carregado: {len(records)} sequência(s) de '{filepath}'")
    for rec in records:
        logger.info(f"  >{rec.id}  [{len(rec.seq)} bp]")

    return records


def validate_dna_sequence(seq: Seq) -> tuple[bool, str]:
    """
    Validação rigorosa da sequência de DNA:
    - Apenas bases ATCG (sem ambiguidade para síntese)
    - GC content dentro do limite configurado
    - Sem runs de homopolímero > 12 nt (causa falha na síntese)
    - Sem sequências de baixa complexidade (AAAAAAA... etc.)
    """
    seq_str = str(seq).upper()

    # Bases inválidas
    invalid = set(seq_str) - {"A", "T", "C", "G"}
    if invalid:
        return False, f"Bases inválidas para síntese: {invalid}"

    # GC content
    gc = gc_fraction(seq) * 100.0
    if gc < config.GC_CONTENT_MIN_PERCENT:
        return False, f"GC_CONTENT_LOW: {gc:.1f}% < mínimo {config.GC_CONTENT_MIN_PERCENT}%"
    if gc > 70.0:
        return False, f"GC_CONTENT_HIGH: {gc:.1f}% > 70% (risco de estrutura secundária)"

    # Homopolímeros
    import re
    for base in "ATCG":
        match = re.search(f"{base}{{13,}}", seq_str)
        if match:
            return False, f"HOMOPOLYMER: run de {base} ×{len(match.group())} (máximo 12)"

    # Comprimento mínimo
    if len(seq_str) < 20:
        return False, "Sequência muito curta (< 20 bp)"

    return True, ""


# ──────────────────────────────────────────────
# Análise completa de sequência
# ──────────────────────────────────────────────

class SequenceAnalyzer:
    """
    Análise bioinformática completa de uma sequência de DNA.
    Usa Biopython para todas as operações reais.
    """

    def __init__(self, record: SeqRecord):
        self.record = record
        self.seq    = record.seq
        self.seq_str = str(self.seq).upper()
        self._analysis_cache: dict = {}

    # ── Propriedades básicas ──────────────────

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def gc_content(self) -> float:
        return round(gc_fraction(self.seq) * 100.0, 2)

    @property
    def at_content(self) -> float:
        return round(100.0 - self.gc_content, 2)

    # ── Composição de nucleotídeos ────────────

    def nucleotide_composition(self) -> dict:
        total = len(self.seq_str)
        return {
            "A": self.seq_str.count("A") / total * 100,
            "T": self.seq_str.count("T") / total * 100,
            "C": self.seq_str.count("C") / total * 100,
            "G": self.seq_str.count("G") / total * 100,
        }

    # ── Temperatura de melting (Tm) ───────────

    def melting_temperature(self, method: str = "Tm_NN") -> float:
        """
        Calcula Tm usando modelo nearest-neighbor (mais preciso para síntese).
        Métodos: 'Tm_NN', 'Tm_Wallace', 'Tm_GC'
        """
        try:
            if method == "Tm_NN":
                tm = MT.Tm_NN(self.seq, nn_table=MT.DNA_NN4)
            elif method == "Tm_Wallace":
                tm = MT.Tm_Wallace(self.seq)
            else:
                tm = MT.Tm_GC(self.seq)
            return round(float(tm), 2)
        except Exception as e:
            log.warning("Erro ao calcular Tm: %s", e)
            return 0.0

    # ── Análise de sítios de restrição ────────

    def restriction_sites(self) -> dict:
        """
        Mapeia todos os sítios de restrição das enzimas padrão de clonagem.
        Retorna dicionário {enzima: [posições]}.
        """
        rb = Analysis(STANDARD_ENZYMES, self.seq, linear=True)
        results = rb.full()
        # Filtra apenas enzimas que cortam
        cuts = {str(enz): positions for enz, positions in results.items() if positions}
        log.info("Sítios de restrição encontrados: %s", list(cuts.keys()))
        return cuts

    # ── Tradução e análise de proteína ────────

    def translate_and_analyze(self, table: int = 11) -> Optional[dict]:
        """
        Traduz a sequência (tabela 11 = bactérias) e analisa a proteína.
        Retorna análise ProteinAnalysis do Biopython.
        """
        try:
            protein_seq = self.seq.translate(table=table, to_stop=True)
            if len(protein_seq) < 10:
                return None

            protein_str = str(protein_seq)
            pa = ProteinAnalysis(protein_str)

            result = {
                "protein_seq":       protein_str,
                "length_aa":         len(protein_str),
                "molecular_weight":  round(pa.molecular_weight(), 2),
                "isoelectric_point": round(pa.isoelectric_point(), 2),
                "instability_index": round(pa.instability_index(), 2),
                "gravy":             round(pa.gravy(), 4),
                "aromaticity":       round(pa.aromaticity(), 4),
                "amino_acid_percent": pa.get_amino_acids_percent(),
                "secondary_structure_fraction": pa.secondary_structure_fraction(),
            }

            log.info(
                "Proteína: %d aa | MW=%.0f Da | pI=%.2f | Instabilidade=%.1f",
                result["length_aa"],
                result["molecular_weight"],
                result["isoelectric_point"],
                result["instability_index"],
            )
            return result

        except Exception as e:
            log.warning("Tradução falhou: %s", e)
            return None

    # ── Análise de codon usage ────────────────

    def codon_usage(self) -> dict:
        """
        Calcula frequência de cada códon na sequência.
        Útil para detectar códons raros que causam baixa expressão em E. coli.
        """
        codon_count: dict = {}
        for i in range(0, len(self.seq_str) - 2, 3):
            codon = self.seq_str[i:i+3]
            if len(codon) == 3:
                codon_count[codon] = codon_count.get(codon, 0) + 1
        total = sum(codon_count.values())
        return {c: round(n / total * 100, 3) for c, n in sorted(codon_count.items())}

    # ── Design de primers ─────────────────────

    def design_primers(self, primer_len: int = 20) -> dict:
        """
        Gera primers forward e reverse básicos com cálculo de Tm real.
        Para design avançado, usar primer3-py (veja design_primers_primer3).
        """
        fwd_seq = self.seq[:primer_len]
        rev_seq = self.seq[-primer_len:].reverse_complement()

        return {
            "forward": {
                "sequence": str(fwd_seq),
                "tm":       self.melting_temperature.__func__(
                                type("_", (), {"seq": fwd_seq, "seq_str": str(fwd_seq)})(),
                                method="Tm_NN"
                            ) if False else round(float(MT.Tm_NN(fwd_seq, nn_table=MT.DNA_NN4)), 2),
                "gc":       round(gc_fraction(fwd_seq) * 100, 2),
            },
            "reverse": {
                "sequence": str(rev_seq),
                "tm":       round(float(MT.Tm_NN(rev_seq, nn_table=MT.DNA_NN4)), 2),
                "gc":       round(gc_fraction(rev_seq) * 100, 2),
            },
        }

    # ── Design de primers com Primer3 ─────────

    def design_primers_primer3(self, product_size_min: int = 500, product_size_max: int = 1500) -> Optional[dict]:
        """
        Design de primers via primer3-py (wrapper nativo do Primer3).
        Retorna os melhores primers com Tm, GC e penalty score.
        """
        try:
            import primer3
            seq_str = self.seq_str
            result = primer3.design_primers(
                {
                    "SEQUENCE_ID":       self.record.id,
                    "SEQUENCE_TEMPLATE": seq_str,
                },
                {
                    "PRIMER_OPT_SIZE":           20,
                    "PRIMER_MIN_SIZE":           18,
                    "PRIMER_MAX_SIZE":           25,
                    "PRIMER_OPT_TM":             60.0,
                    "PRIMER_MIN_TM":             57.0,
                    "PRIMER_MAX_TM":             63.0,
                    "PRIMER_MIN_GC":             40.0,
                    "PRIMER_MAX_GC":             60.0,
                    "PRIMER_PRODUCT_SIZE_RANGE": [[product_size_min, product_size_max]],
                    "PRIMER_NUM_RETURN":         3,
                },
            )
            return result
        except ImportError:
            log.warning("primer3-py não instalado. Usando design básico.")
            return None
        except Exception as e:
            log.error("primer3 falhou: %s", e)
            return None

    # ── Alinhamento por pares ─────────────────

    def align_to(self, other_seq: str, mode: str = "global") -> dict:
        """
        Alinha esta sequência a outra via PairwiseAligner (Biopython).
        mode: 'global' (Needleman-Wunsch) | 'local' (Smith-Waterman)
        """
        aligner = PairwiseAligner()
        aligner.mode = mode
        aligner.match_score   = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score  = -2
        aligner.extend_gap_score = -0.5

        alignments = aligner.align(self.seq_str, other_seq.upper())
        best = next(iter(alignments), None)
        if best is None:
            return {"score": 0.0, "alignment": ""}

        return {
            "score":     round(best.score, 2),
            "identity":  round(best.score / (2 * max(len(self.seq_str), len(other_seq))) * 100, 2),
            "alignment": str(best),
        }

    # ── BLAST online ──────────────────────────

    def blast_online(self, database: str = "nt", hitlist: int = 5,
                     email: str = "gesm@vitisneuro.lab") -> list[dict]:
        """
        Executa BLAST online contra NCBI (requer internet no RPi).
        Retorna os melhores hits com e-value, identidade e descrição.
        """
        Entrez.email = email
        log.info("Executando BLAST online (db=%s)... aguarde.", database)

        handle = NCBIWWW.qblast("blastn", database, str(self.seq))
        blast_records = list(NCBIXML.parse(handle))

        hits = []
        for blast_record in blast_records:
            for alignment in blast_record.alignments[:hitlist]:
                hsp = alignment.hsps[0]
                hits.append({
                    "title":       alignment.title[:80],
                    "e_value":     hsp.expect,
                    "identity":    round(hsp.identities / hsp.align_length * 100, 2),
                    "score":       hsp.score,
                    "align_length": hsp.align_length,
                })
        log.info("BLAST: %d hits retornados", len(hits))
        return hits

    # ── Relatório completo ────────────────────

    def full_report(self) -> dict:
        """Executa todas as análises e retorna relatório consolidado."""
        logger.info(f"Gerando relatório completo para '{self.record.id}'...")
        report = {
            "id":           self.record.id,
            "length_bp":    self.length,
            "gc_content":   self.gc_content,
            "at_content":   self.at_content,
            "melting_tm":   self.melting_temperature(),
            "composition":  self.nucleotide_composition(),
            "restriction":  self.restriction_sites(),
            "codon_usage":  self.codon_usage(),
            "primers":      self.design_primers(),
            "primer3":      self.design_primers_primer3(),
            "protein":      self.translate_and_analyze(),
        }
        logger.success(f"Relatório pronto: {self.record.id} ({self.length} bp, GC={self.gc_content}%)")
        return report


# ──────────────────────────────────────────────
# Utilitários de sequência
# ──────────────────────────────────────────────

def gc_sliding_window(sequence: str, window: int = 100) -> np.ndarray:
    """
    Calcula GC content em janela deslizante ao longo da sequência.
    Retorna array numpy com % GC por posição — útil para detectar ilhas CpG.
    """
    seq = sequence.upper()
    n = len(seq)
    gc_array = np.zeros(n)
    for i in tqdm(range(n - window + 1), desc="GC sliding window", unit="nt", leave=False):
        window_seq = seq[i:i + window]
        gc_array[i] = (window_seq.count("G") + window_seq.count("C")) / window * 100.0
    return gc_array


def find_orfs(sequence: str, min_length: int = 100) -> list[dict]:
    """
    Encontra todos os Open Reading Frames (ORFs) na sequência e nos 5 outros frames.
    min_length: comprimento mínimo em nucleotídeos.
    """
    seq = Seq(sequence.upper())
    orfs = []

    for strand, nuc_seq in [(+1, seq), (-1, seq.reverse_complement())]:
        for frame in range(3):
            trans = nuc_seq[frame:].translate(table=11)
            trans_str = str(trans)
            start = 0
            while True:
                m_start = trans_str.find("M", start)
                if m_start == -1:
                    break
                stop = trans_str.find("*", m_start)
                if stop == -1:
                    break
                orf_len_nt = (stop - m_start) * 3
                if orf_len_nt >= min_length:
                    orfs.append({
                        "strand":    strand,
                        "frame":     frame + 1,
                        "start_nt":  m_start * 3 + frame,
                        "end_nt":    stop * 3 + frame,
                        "length_aa": stop - m_start,
                        "sequence":  trans_str[m_start:stop],
                    })
                start = m_start + 1

    orfs.sort(key=lambda x: x["length_aa"], reverse=True)
    log.info("ORFs encontrados: %d (min=%d nt)", len(orfs), min_length)
    return orfs
