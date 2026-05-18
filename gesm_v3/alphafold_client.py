"""
G.E.S.M. v3.0 — Integração AlphaFold3
Predição de estrutura proteica a partir da sequência traduzida.
Suporta dois modos:
  1. API REST do Google DeepMind AlphaFold Server (requer internet)
  2. AlphaFold3 local (requer instalação do repositório google-deepmind/alphafold3)
"""

import json
import time
import logging
import hashlib
from pathlib import Path
from typing import Optional

import numpy as np
import requests
from tqdm import tqdm
from loguru import logger

MODEL_DIR = Path("/home/pi/gesm/alphafold")
MODEL_DIR.mkdir(parents=True, exist_ok=True)

CACHE_DIR = MODEL_DIR / "cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

log = logging.getLogger("gesm.alphafold")

# AlphaFold Server REST API (público, sem chave para sequências < 2000 aa)
AF_SERVER_URL = "https://api.predictioncenter.org/alphafold"
# Endpoint alternativo — Google DeepMind ColabFold
COLABFOLD_API = "https://api.colabfold.com"


# ──────────────────────────────────────────────
# Conversor DNA → Proteína
# ──────────────────────────────────────────────

def dna_to_protein(dna_sequence: str, table: int = 11) -> Optional[str]:
    """
    Traduz DNA para proteína usando Biopython (tabela 11 = bactérias).
    Retorna None se a tradução não produz proteína válida.
    """
    from Bio.Seq import Seq
    seq = Seq(dna_sequence.upper())
    try:
        protein = str(seq.translate(table=table, to_stop=True))
        if len(protein) < 10:
            return None
        return protein
    except Exception as e:
        log.error("Tradução DNA→Proteína falhou: %s", e)
        return None


# ──────────────────────────────────────────────
# Cache em disco (evita re-predizer a mesma seq)
# ──────────────────────────────────────────────

def _cache_key(protein_seq: str) -> str:
    return hashlib.sha256(protein_seq.encode()).hexdigest()[:16]


def _load_from_cache(protein_seq: str) -> Optional[dict]:
    key = _cache_key(protein_seq)
    cache_file = CACHE_DIR / f"{key}.json"
    if cache_file.exists():
        with open(cache_file) as f:
            data = json.load(f)
        logger.info(f"AlphaFold: resultado em cache ({key})")
        return data
    return None


def _save_to_cache(protein_seq: str, result: dict):
    key = _cache_key(protein_seq)
    cache_file = CACHE_DIR / f"{key}.json"
    with open(cache_file, "w") as f:
        json.dump(result, f, indent=2)
    logger.info(f"AlphaFold: resultado salvo em cache ({key})")


# ──────────────────────────────────────────────
# Cliente ColabFold (API REST pública)
# ──────────────────────────────────────────────

class ColabFoldClient:
    """
    Envia sequência proteica para a API REST do ColabFold
    (servidor público baseado em AlphaFold2/MMseqs2).
    Suporta polling com barra de progresso até o resultado ficar pronto.
    """

    SUBMIT_URL  = "https://api.colabfold.com/ticket/msa"
    POLL_URL    = "https://api.colabfold.com/ticket/{job_id}"
    RESULT_URL  = "https://api.colabfold.com/result/download/{job_id}"
    TIMEOUT_S   = 1800   # 30 minutos
    POLL_INTERVAL = 15   # segundos

    def __init__(self, email: str = "gesm@vitisneuro.lab"):
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": f"GESM-v3.0 ({email})"})

    def predict(self, protein_sequence: str, job_name: str = "gesm_prediction") -> dict:
        """
        Submete sequência proteica e aguarda resultado.
        Retorna dicionário com pLDDT médio e path para arquivo PDB/CIF.
        """
        # Verifica cache
        cached = _load_from_cache(protein_sequence)
        if cached:
            return cached

        logger.info(f"Submetendo sequência ({len(protein_sequence)} aa) ao ColabFold...")

        # Submissão
        payload = {
            "q":    protein_sequence,
            "mode": "alphafold2-ptm",
        }
        try:
            resp = self.session.post(self.SUBMIT_URL, json=payload, timeout=30)
            resp.raise_for_status()
            job_id = resp.json().get("id")
            if not job_id:
                raise ValueError(f"Resposta inválida do servidor: {resp.text}")
        except requests.RequestException as e:
            log.error("ColabFold submit falhou: %s", e)
            return {"error": str(e), "plddt": None, "pdb_path": None}

        logger.info(f"Job submetido: ID={job_id}")

        # Polling com tqdm
        elapsed = 0
        result = None
        with tqdm(total=self.TIMEOUT_S, desc="Aguardando AlphaFold", unit="s") as pbar:
            while elapsed < self.TIMEOUT_S:
                time.sleep(self.POLL_INTERVAL)
                elapsed += self.POLL_INTERVAL
                pbar.update(self.POLL_INTERVAL)

                try:
                    poll_resp = self.session.get(
                        self.POLL_URL.format(job_id=job_id), timeout=15
                    )
                    poll_data = poll_resp.json()
                    status = poll_data.get("status", "UNKNOWN")
                    logger.debug(f"ColabFold status: {status} (t={elapsed}s)")

                    if status == "COMPLETE":
                        result = poll_data
                        break
                    elif status in ("ERROR", "FAILED"):
                        log.error("ColabFold job falhou: %s", poll_data)
                        return {"error": f"Job {status}", "plddt": None, "pdb_path": None}

                except requests.RequestException as e:
                    log.warning("Erro ao fazer polling: %s", e)

        if result is None:
            return {"error": "TIMEOUT", "plddt": None, "pdb_path": None}

        # Download do resultado CIF/PDB
        pdb_path = self._download_result(job_id, protein_sequence[:8])
        plddt    = self._extract_plddt(result)

        output = {
            "job_id":   job_id,
            "plddt":    plddt,
            "pdb_path": str(pdb_path) if pdb_path else None,
            "status":   "COMPLETE",
            "length_aa": len(protein_sequence),
        }
        _save_to_cache(protein_sequence, output)

        logger.success(f"AlphaFold concluído: pLDDT={plddt:.1f} | PDB={pdb_path}")
        return output

    def _download_result(self, job_id: str, prefix: str) -> Optional[Path]:
        """Baixa o arquivo PDB do resultado."""
        try:
            url = self.RESULT_URL.format(job_id=job_id)
            resp = self.session.get(url, timeout=60, stream=True)
            resp.raise_for_status()
            out_path = MODEL_DIR / f"{prefix}_{job_id}.pdb"
            with open(out_path, "wb") as f:
                for chunk in resp.iter_content(chunk_size=8192):
                    f.write(chunk)
            return out_path
        except Exception as e:
            log.error("Download PDB falhou: %s", e)
            return None

    def _extract_plddt(self, result: dict) -> float:
        """Extrai pLDDT médio do resultado (confiança da predição, 0-100)."""
        try:
            plddt_values = result.get("plddt", [])
            if isinstance(plddt_values, list) and plddt_values:
                return round(float(np.mean(plddt_values)), 2)
        except Exception:
            pass
        return 0.0


# ──────────────────────────────────────────────
# Cliente AlphaFold3 Local
# ──────────────────────────────────────────────

class AlphaFold3Local:
    """
    Roda AlphaFold3 localmente se o repositório estiver instalado no RPi.
    Requer GPU/TPU para performance adequada. Em RPi sem GPU, usar ColabFold.
    Instalação: git clone https://github.com/google-deepmind/alphafold3.git
                cd alphafold3 && pip install -e .
    """

    def __init__(self, af3_dir: str = "/home/pi/alphafold3"):
        self.af3_dir = Path(af3_dir)
        self._available = (self.af3_dir / "run_alphafold.py").exists()
        if self._available:
            logger.success("AlphaFold3 local encontrado.")
        else:
            logger.warning(f"AlphaFold3 local NÃO encontrado em {af3_dir}. Usando ColabFold API.")

    @property
    def is_available(self) -> bool:
        return self._available

    def predict(self, protein_sequence: str, output_dir: Optional[Path] = None) -> dict:
        """
        Roda AlphaFold3 local via subprocess.
        Gera arquivo CIF com estrutura e pLDDT por resíduo.
        """
        if not self._available:
            return {"error": "AlphaFold3 local não instalado", "plddt": None}

        import subprocess, tempfile

        if output_dir is None:
            output_dir = MODEL_DIR / "predictions"
        output_dir.mkdir(parents=True, exist_ok=True)

        # Escreve FASTA temporário
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as tmp:
            tmp.write(f">gesm_prediction\n{protein_sequence}\n")
            fasta_path = tmp.name

        cmd = [
            "python", str(self.af3_dir / "run_alphafold.py"),
            "--fasta_paths", fasta_path,
            "--output_dir", str(output_dir),
            "--model_preset", "monomer",
            "--max_template_date", "2024-01-01",
        ]

        logger.info("Rodando AlphaFold3 local...")
        try:
            proc = subprocess.run(
                cmd, capture_output=True, text=True,
                cwd=str(self.af3_dir), timeout=7200
            )
            if proc.returncode != 0:
                log.error("AlphaFold3 local falhou:\n%s", proc.stderr[-2000:])
                return {"error": proc.stderr[-500:], "plddt": None}

            # Procura arquivo de resultado
            cif_files = list(output_dir.glob("**/*.cif"))
            plddt = self._parse_plddt_from_cif(cif_files[0]) if cif_files else None

            result = {
                "pdb_path":  str(cif_files[0]) if cif_files else None,
                "plddt":     plddt,
                "status":    "COMPLETE",
                "length_aa": len(protein_sequence),
            }
            _save_to_cache(protein_sequence, result)
            logger.success(f"AlphaFold3 local concluído: pLDDT={plddt}")
            return result

        except subprocess.TimeoutExpired:
            return {"error": "TIMEOUT (2h)", "plddt": None}
        except Exception as e:
            return {"error": str(e), "plddt": None}

    def _parse_plddt_from_cif(self, cif_path: Path) -> Optional[float]:
        """Extrai pLDDT médio do arquivo CIF (coluna B-factor)."""
        try:
            values = []
            with open(cif_path) as f:
                for line in f:
                    if line.startswith("ATOM"):
                        parts = line.split()
                        if len(parts) > 14:
                            try:
                                values.append(float(parts[14]))
                            except ValueError:
                                pass
            return round(float(np.mean(values)), 2) if values else None
        except Exception:
            return None


# ──────────────────────────────────────────────
# Interface unificada
# ──────────────────────────────────────────────

class StructurePredictor:
    """
    Fachada unificada: tenta AlphaFold3 local primeiro,
    cai para ColabFold API se não disponível.
    """

    def __init__(self):
        self._local   = AlphaFold3Local()
        self._colabfold = ColabFoldClient()

    def predict_from_dna(self, dna_sequence: str) -> dict:
        """
        Pipeline completo: DNA → Proteína → Estrutura 3D.
        Retorna resultado da predição com pLDDT e caminho do PDB.
        """
        protein = dna_to_protein(dna_sequence)
        if protein is None:
            return {"error": "Tradução DNA→Proteína falhou ou proteína muito curta"}

        logger.info(f"Proteína: {len(protein)} aa — iniciando predição de estrutura...")

        if self._local.is_available:
            return self._local.predict(protein)
        else:
            return self._colabfold.predict(protein)

    def predict_from_protein(self, protein_sequence: str) -> dict:
        """Aceita diretamente sequência de aminoácidos."""
        if self._local.is_available:
            return self._local.predict(protein_sequence)
        else:
            return self._colabfold.predict(protein_sequence)

    def interpret_plddt(self, plddt: float) -> str:
        """Interpreta o score pLDDT para o operador."""
        if plddt >= 90:
            return "ALTA CONFIANÇA — estrutura muito confiável"
        elif plddt >= 70:
            return "BOA CONFIANÇA — backbone correto, loops incertos"
        elif plddt >= 50:
            return "BAIXA CONFIANÇA — usar com cautela"
        else:
            return "MUITO BAIXA — região desordenada ou erro de sequência"
